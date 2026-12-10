"""Callable regions read from a gVCF. Made-up records only."""

import gzip
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from genomemo import cli, config
from genomemo.config import Sample
from genomemo.ingest import gvcf as g
from genomemo.ingest import sample as ingest_sample
from genomemo.reads import callable as reads_callable

needs_awk = pytest.mark.skipif(shutil.which("awk") is None, reason="awk not installed")
needs_bcftools = pytest.mark.skipif(
    shutil.which("bcftools") is None or shutil.which("awk") is None or shutil.which("bash") is None,
    reason="bcftools, awk and bash are needed",
)


# --- spans --------------------------------------------------------------------------------------


def test_spans_that_touch_or_overlap_are_joined():
    assert list(g.merge_spans([(0, 10), (10, 20), (15, 18), (30, 40), (40, 40)])) == [(0, 20), (30, 40)]


def test_two_sorted_streams_become_one():
    assert list(g.merge_spans(g.union_sorted([(0, 10), (50, 60)], [(10, 11), (20, 30)]))) == [(0, 11), (20, 30), (50, 60)]


def test_holes_are_cut_out():
    spans = [(0, 100), (200, 300)]
    assert list(g.subtract(spans, [])) == spans
    assert list(g.subtract(spans, [(10, 20), (90, 210), (299, 400)])) == [(0, 10), (20, 90), (210, 299)]
    assert list(g.subtract(spans, [(0, 100)])) == [(200, 300)]
    assert list(g.subtract([(0, 10), (20, 30), (40, 50)], [(5, 45)])) == [(0, 5), (45, 50)]


def test_common_parts_of_two_span_lists():
    assert g.intersect([(0, 10), (20, 30), (40, 50)], [(5, 25), (28, 45)]) == [(5, 10), (20, 25), (28, 30), (40, 45)]
    assert g.intersect([(0, 10)], []) == [] and g.intersect([(0, 10)], [(10, 20)]) == []


def test_dosage_counts_alleles_that_are_not_the_reference():
    assert [g.dosage(x) for x in ("0/0", "0/1", "1|1", "1/2", "./.", "0", "1", "./1")] == [0, 1, 2, 2, 0, 0, 1, 1]


# --- is it the same person and run? -------------------------------------------------------------


def test_same_run_needs_shared_records_and_equal_genotypes():
    assert g.same_run(1000, 990, 989)[0] is True
    assert g.same_run(1000, 600, 600)[0] is False  # another person: many of the gVCF's variants are not in the VCF
    assert g.same_run(1000, 990, 700)[0] is False  # a relative: the positions are shared, the genotypes are not
    verdict, text = g.same_run(12, 3, 1)
    assert verdict is None and "too few" in text


# --- the header ---------------------------------------------------------------------------------

HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowGQ,Description="low genotype quality">
##FILTER=<ID=LowQual,Description="low quality">
##ALT=<ID=NON_REF,Description="any other allele">
##INFO=<ID=END,Number=1,Type=Integer,Description="End of the block">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Lowest depth of the block">
##contig=<ID=chr20,length=64444167>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
"""


def test_a_plain_vcf_is_not_a_gvcf():
    plain = "\n".join(line for line in HEADER.splitlines() if "NON_REF" not in line and "MIN_DP" not in line) + "\n"
    with pytest.raises(g.NotAGvcf, match="does not look like a gVCF"):
        g.check_layout(plain)
    assert {"GT", "GQ", "DP", "MIN_DP"} <= g.check_layout(HEADER)


def test_a_gvcf_without_genotype_quality_is_refused():
    with pytest.raises(g.NotAGvcf, match="FORMAT/GQ"):
        g.check_layout("\n".join(line for line in HEADER.splitlines() if "ID=GQ" not in line) + "\n")


def test_a_gvcf_of_several_samples_is_refused():
    with pytest.raises(g.NotAGvcf, match="single-sample"):
        g.check_layout(HEADER.rstrip("\n") + "\tS2\n")


def test_contig_names_follow_the_project(tmp_path):
    header = "##contig=<ID=1,length=248956422>\n##contig=<ID=MT,length=16569>\n##contig=<ID=chrUn_x,length=5>\n##contig=<ID=X>\n"
    assert g.header_contigs(header) == {"chr1": ("1", 248956422), "chrM": ("MT", 16569), "chrX": ("X", None)}


def test_another_reference_is_refused(tmp_path):
    fasta = tmp_path / "ref.fa.gz"
    Path(str(fasta) + ".fai").write_text("chr1\t248956422\t0\t60\t61\nchr2\t242193529\t0\t60\t61\n")
    g.check_reference({"chr1": ("chr1", 248956422), "chr2": ("chr2", None)}, fasta)
    with pytest.raises(g.NotAGvcf, match="different reference"):
        g.check_reference({"chr1": ("1", 249250621)}, fasta)  # GRCh37's chromosome 1


def test_median_depth_is_over_bases(tmp_path):
    hist = tmp_path / "h"
    hist.write_text("30\t500\n10\t100\n31\t450\n")
    assert g.median_depth(hist) == 30.0
    hist.write_text("")
    assert g.median_depth(hist) == 0.0


# --- the per-record rules (awk) -----------------------------------------------------------------


def classify(tmp_path, rows, sex="male", expected_depth=30.0, chrom="chrX"):
    """Run the record classifier on lines shaped like `bcftools query` output:
    contig, start0, end, ALT, FILTER, GT, GQ, DP, MIN_DP."""
    out = tmp_path / "out"
    out.mkdir(parents=True, exist_ok=True)
    (tmp_path / "classify.awk").write_text(g.AWK_CLASSIFY)
    text = "".join("\t".join(str(x) for x in r) + "\n" for r in rows)
    awk = ["awk", "-v", f"OUT={out}", "-v", "CHROMS=" + ",".join(config.CHROMS), *g._awk_vars(sex, chrom, expected_depth),
           "-f", str(tmp_path / "classify.awk")]  # fmt: skip
    subprocess.run(awk, input=text, text=True, check=True)
    result = {}
    for stats in sorted(out.glob("*.stats")):
        c = stats.name.removesuffix(".stats")
        result[c] = {
            "ref": [tuple(int(x) for x in line.split("\t")[1:]) for line in (out / f"{c}.ref.bed").read_text().splitlines()],
            "var": [tuple(line.split("\t")) for line in (out / f"{c}.var.tsv").read_text().splitlines()],
            "dp": [tuple(int(x) for x in line.split("\t")[1:]) for line in (out / f"{c}.dp.bed").read_text().splitlines()],
            "lq": [tuple(int(x) for x in line.split("\t")[1:]) for line in (out / f"{c}.lq.bed").read_text().splitlines()],
            "stats": dict(line.split("\t") for line in stats.read_text().splitlines()),
        }
    return result


@needs_awk
def test_a_reference_block_needs_filter_genotype_quality_and_depth(tmp_path):
    r = classify(tmp_path, [
        ("chr1", 1000, 2000, "<NON_REF>", "PASS", "0/0", 99, 30, 28),
        ("chr1", 2000, 2100, "<NON_REF>", "LowGQ", "0/0", 0, 30, 30),   # filtered
        ("chr1", 2100, 2200, "<NON_REF>", "PASS", "./.", 50, 30, 30),   # no genotype
        ("chr1", 2200, 2300, "<NON_REF>", "PASS", "0/0", 19, 30, 30),   # genotype quality below 20
        ("chr1", 2300, 2400, "<NON_REF>", "PASS", "0/0", 99, 30, 9),    # one position of the block has 9 reads
        ("chr1", 2400, 2500, "<NON_REF>", "PASS", "0/0", 99, 61, 40),   # more than twice the expected depth
        ("chr1", 2500, 2600, "<NON_REF>", "PASS", "0|0", 20, 10, 10),   # exactly at the floors
    ])["chr1"]  # fmt: skip
    assert r["ref"] == [(1000, 2000), (2500, 2600)]
    assert r["stats"]["callable_reference_bp"] == "1100"
    assert {k: r["stats"][f"not_callable_bp:{k}"] for k in ("filter", "no_call", "low_gq", "low_depth", "high_depth")} == {
        "filter": "100", "no_call": "100", "low_gq": "100", "low_depth": "100", "high_depth": "100"}  # fmt: skip


@needs_awk
def test_neighbouring_blocks_are_merged_and_other_contigs_skipped(tmp_path):
    r = classify(tmp_path, [
        ("chr1", 0, 500, "<NON_REF>", "PASS", "0/0", 99, 30, 30),
        ("chr1", 500, 900, "<NON_REF>", "PASS", "0/0", 60, 31, 30),
        ("chr1", 1000, 1200, "<NON_REF>", "PASS", "0/0", 60, 31, 30),
        ("chr1_KI270706v1_random", 0, 500, "<NON_REF>", "PASS", "0/0", 99, 30, 30),
        ("HLA-A*01:01:01:01", 0, 500, "<NON_REF>", "PASS", "0/0", 99, 30, 30),
    ])  # fmt: skip
    assert list(r) == ["chr1"]
    assert r["chr1"]["ref"] == [(0, 900), (1000, 1200)]
    assert r["chr1"]["stats"]["records"] == "3"


@needs_awk
def test_one_copy_in_a_man_needs_fewer_reads(tmp_path):
    rows = [
        ("chrX", 5_000_000, 5_000_100, "<NON_REF>", "PASS", "0", 60, 6, 6),            # outside the PARs: one copy
        ("chrX", 1_000_000, 1_000_100, "<NON_REF>", "PASS", "0/0", 60, 6, 6),          # inside PAR1: two copies
        ("chrX", 2_781_400, 2_781_600, "<NON_REF>", "PASS", "0/0", 60, 6, 6),          # across the boundary: the stricter floor
        ("chrX", 6_000_000, 6_000_100, "<NON_REF>", "PASS", "0", 60, 31, 20),          # twice the depth of one copy
        ("chrY", 5_000_000, 5_000_100, "<NON_REF>", "PASS", "0", 60, 6, 6),
    ]  # fmt: skip
    man = classify(tmp_path / "m", rows, sex="male")
    assert man["chrX"]["ref"] == [(5_000_000, 5_000_100)]
    assert man["chrX"]["stats"]["not_callable_bp:high_depth"] == "100"
    assert man["chrY"]["ref"] == [(5_000_000, 5_000_100)]
    assert man["chrX"]["dp"] == [] and man["chrY"]["dp"] == []
    # A woman has two copies of chrX: 6 reads are too few, and 31 are no longer too many. She has no chrY.
    woman = classify(tmp_path / "w", rows, sex="female")
    assert woman["chrX"]["ref"] == [(6_000_000, 6_000_100)] and woman["chrY"]["ref"] == []
    assert woman["chrY"]["stats"]["not_callable_bp:no_copy"] == "100"
    unknown = classify(tmp_path / "u", rows, sex=None)  # no registered sex: the two-copy floor everywhere
    assert unknown["chrX"]["ref"] == [(6_000_000, 6_000_100)] and unknown["chrY"]["ref"] == []


@needs_awk
def test_one_copy_blocks_that_fail_on_depth_alone_are_kept_apart(tmp_path):
    rows = [
        ("chrX", 5_000_000, 5_001_000, "<NON_REF>", "PASS", "0", 60, 16, 4),     # sure of it; one dip to 4 reads
        ("chrX", 5_001_000, 5_002_000, "<NON_REF>", "PASS", "0", 10, 16, 4),     # not sure of it: not for the reads to settle
        ("chrX", 5_002_000, 5_003_000, "<NON_REF>", "LowGQ", "0", 60, 16, 4),
        ("chrX", 5_003_000, 5_004_000, "<NON_REF>", "PASS", "0", 60, 40, 4),     # far too deep as well
        ("chrX", 1_000_000, 1_001_000, "<NON_REF>", "PASS", "0/0", 60, 30, 8),   # PAR: two copies
        ("chrY", 5_000_000, 5_001_000, "<NON_REF>", "PASS", "0", 60, 14, 3),
        ("chr1", 5_000_000, 5_001_000, "<NON_REF>", "PASS", "0/0", 60, 30, 8),   # two copies: stays out for good
    ]  # fmt: skip
    man = classify(tmp_path / "m", rows, sex="male")
    assert man["chrX"]["dp"] == [(5_000_000, 5_001_000)] and man["chrX"]["ref"] == []
    assert man["chrY"]["dp"] == [(5_000_000, 5_001_000)]
    assert man["chr1"]["dp"] == []
    assert man["chrX"]["stats"]["not_callable_bp:low_depth"] == "3000"  # they still count as not callable here
    woman = classify(tmp_path / "w", rows, sex="female")
    assert woman["chrX"]["dp"] == [] and woman["chrY"]["dp"] == []


@needs_awk
def test_blocks_that_fail_on_genotype_quality_alone_are_kept_apart(tmp_path):
    rows = [
        ("chr1", 1000, 1001, "<NON_REF>", "LowGQ", "0/0", 0, 30, 30),      # DRAGEN's name for GQ 0, nothing else wrong
        ("chr1", 1001, 1100, "<NON_REF>", "PASS", "0/0", 12, 30, 30),      # GQ below 20, FILTER passed
        ("chr1", 1100, 1200, "<NON_REF>", ".", "0/0", 5, 30, 30),          # no FILTER written (GATK, DeepVariant)
        ("chr1", 2000, 2100, "<NON_REF>", "PASS", "0/0", 99, 30, 30),      # passes everything: callable, not this class
        ("chr1", 3000, 3100, "<NON_REF>", "LowGQ", "0/0", 0, 30, 9),       # too few reads as well
        ("chr1", 3100, 3200, "<NON_REF>", "LowGQ", "0/0", 0, 61, 40),      # far too deep as well
        ("chr1", 3200, 3300, "<NON_REF>", "LowGQ", "./.", 0, 30, 30),      # no genotype
        ("chr1", 3300, 3400, "<NON_REF>", "LowGQ;LowDepth", "0/0", 0, 30, 30),  # another filter beside it
        ("chr1", 3400, 3500, "<NON_REF>", "base_quality", "0/0", 10, 30, 30),   # a filter that is not about GQ
        ("chr1", 3500, 3600, "<NON_REF>", "PASS", "0/0", ".", 30, 30),     # no GQ at all: nothing to go by
        ("chrX", 5_000_000, 5_000_100, "<NON_REF>", "LowGQ", "0", 0, 8, 6),    # one copy in a man: the floor is 5
        ("chrX", 6_000_000, 6_000_100, "<NON_REF>", "LowGQ", "0", 0, 8, 4),
        ("chrM", 0, 100, "<NON_REF>", "LowGQ", "0/0", 0, 9000, 8000),      # never chrM
    ]  # fmt: skip
    r = classify(tmp_path, rows, sex="male")
    assert r["chr1"]["lq"] == [(1000, 1001), (1001, 1100), (1100, 1200)]
    assert r["chr1"]["stats"]["low_gq_only_bp"] == "200"
    assert r["chr1"]["ref"] == [(2000, 2100)]  # the regions themselves are what they were
    assert r["chrX"]["lq"] == [(5_000_000, 5_000_100)] and r["chrM"]["lq"] == []
    # every such block is still counted as not callable, under the rule it failed first
    assert r["chr1"]["stats"]["not_callable_bp:filter"] == str(1 + 400)  # the one without a genotype is no_call
    assert r["chr1"]["stats"]["not_callable_bp:low_gq"] == str(99 + 100 + 100)


def test_low_gq_blocks_are_a_hint_only_where_the_reads_hold_them(tmp_path, monkeypatch):
    monkeypatch.setattr(g, "RESULTS", tmp_path / "from_gvcf")
    reads = _write_bed(tmp_path / "reads.bed.gz", [("chr1", 0, 150), ("chr1", 180, 400), ("chr2", 0, 50), ("chrM", 0, 100)])
    assert list(g.low_gq_held_by_reads("S1", reads)) == []  # the gVCF step never wrote the file
    _write_bed(g.low_gq_bed("S1"), [("chr1", 100, 101), ("chr1", 101, 120), ("chr1", 140, 200), ("chr1", 500, 600),
                                    ("chr3", 10, 20), ("chrM", 10, 20)])  # fmt: skip
    # touching blocks are joined, each is cut to what the reads hold; chr3 has no reads, chrM is never taken
    assert list(g.low_gq_held_by_reads("S1", reads)) == [("chr1", 100, 120), ("chr1", 140, 150), ("chr1", 180, 200)]
    assert list(g.low_gq_held_by_reads("S1", tmp_path / "no_reads.bed.gz")) == []


@needs_awk
def test_mitochondrial_dna_needs_deep_coverage_and_no_genotype_quality(tmp_path):
    r = classify(tmp_path, [
        ("chrM", 0, 100, "<NON_REF>", "PASS", "0/0", ".", 9000, 8000),    # DRAGEN writes no GQ on chrM
        ("chrM", 100, 200, "<NON_REF>", "weak_evidence", "0/0", ".", 9000, 8000),
        ("chrM", 200, 300, "<NON_REF>", "PASS", "0/0", ".", 9000, 99),
        ("chr1", 0, 100, "<NON_REF>", "PASS", "0/0", ".", 30, 30),        # anywhere else a block without GQ is not judged
    ])  # fmt: skip
    assert r["chrM"]["ref"] == [(0, 100)]
    assert r["chr1"]["ref"] == [] and r["chr1"]["stats"]["not_callable_bp:low_gq"] == "100"


@needs_awk
def test_other_callers_layouts(tmp_path):
    r = classify(tmp_path, [
        ("1", 0, 100, "<NON_REF>", ".", "0/0", 50, 30, 30),                 # GATK: empty FILTER, contigs without chr
        ("1", 100, 101, "T,<NON_REF>", ".", "0/0", 50, 30, "."),            # GATK: variant-shaped, genotyped reference
        ("1", 101, 200, "<*>", ".", "0/0", 50, ".", 30),                    # DeepVariant: <*>, no DP in a block
        ("1", 200, 201, "T,<*>", "RefCall", "0/0", 50, 30, "."),            # DeepVariant: a candidate it called reference
        ("1", 201, 300, "<*>", ".", "./.", 0, ".", 30),                     # DeepVariant: a block it would not call
        ("MT", 0, 100, "<NON_REF>", ".", "0/0", 99, 5000, 5000),
    ], expected_depth=None)  # fmt: skip
    assert r["chr1"]["ref"] == [(0, 100), (101, 200)]
    assert r["chr1"]["var"] == [("100", "101", "0", "0/0"), ("200", "201", "0", "0/0")]  # not passing: they become holes
    assert r["chrM"]["ref"] == [(0, 100)]


@needs_awk
def test_a_variant_record_passes_on_filter_quality_depth_and_genotype(tmp_path):
    r = classify(tmp_path, [
        ("chr1", 100, 101, "G,<NON_REF>", "PASS", "0/1", 60, 30, "."),
        ("chr1", 200, 201, "G,<NON_REF>", "LowQual", "0/1", 60, 30, "."),
        ("chr1", 300, 301, "G,<NON_REF>", "PASS", "0/1", 10, 30, "."),
        ("chr1", 400, 401, "G,<NON_REF>", "PASS", "1/1", 60, 9, "."),
        ("chr1", 500, 504, "G,<NON_REF>", "PASS", "1|1", 60, 30, "."),
    ])["chr1"]  # fmt: skip
    assert [(v[0], v[2]) for v in r["var"]] == [("100", "1"), ("200", "0"), ("300", "0"), ("400", "0"), ("500", "1")]
    assert r["stats"]["variant_records"] == "5"


# --- one chromosome: blocks, variants and the VCF -----------------------------------------------


def records(rows):
    import numpy as np

    starts = np.array([r[0] for r in rows], dtype=np.int64)
    ends = np.array([r[1] for r in rows], dtype=np.int64)
    return {"starts": starts, "ends": ends, "reach": np.maximum.accumulate(ends) if len(rows) else ends,
            "dosage": np.array([r[2] for r in rows], dtype=np.int8), "passed": np.array([r[3] for r in rows], dtype=bool)}  # fmt: skip


def assemble(tmp_path, blocks, variants, vcf_rows):
    ref, var = tmp_path / "c.ref.bed", tmp_path / "c.var.tsv"
    ref.write_text("".join(f"chr1\t{s}\t{e}\n" for s, e in blocks))
    var.write_text("".join(f"{s}\t{e}\t{ok}\t{gt}\n" for s, e, ok, gt in variants))
    spans, counts = g.assemble_chrom(ref, var, records(vcf_rows) if vcf_rows is not None else None)
    return list(spans), counts


def test_a_variant_the_vcf_also_reports_joins_its_neighbours(tmp_path):
    spans, counts = assemble(tmp_path, [(0, 100), (101, 200)], [(100, 101, 1, "0/1")], [(100, 101, 1, True)])
    assert spans == [(0, 200)]
    assert counts["variant_records_kept"] == 1 and counts["passing_same_genotype_in_vcf"] == 1


def test_a_variant_the_vcf_does_not_report_is_cut_out(tmp_path):
    # The caller saw an allele here and the VCF is silent: "no record" must not read as reference.
    spans, counts = assemble(tmp_path, [(0, 100), (101, 200)], [(100, 101, 1, "0/1")], [(500, 501, 1, True)])
    assert spans == [(0, 100), (101, 200)]
    assert counts["passing_not_in_vcf"] == 1 and counts["variant_records_kept"] == 0


def test_a_variant_that_fails_the_rules_is_cut_out_even_under_a_block(tmp_path):
    # A long filtered deletion, and a reference block the caller wrote over part of it.
    spans, _ = assemble(tmp_path, [(0, 100), (104, 200)], [(100, 110, 0, "0/1")], [(100, 110, 1, False)])
    assert spans == [(0, 100), (110, 200)]


def test_only_what_the_vcf_record_covers_of_a_longer_gvcf_record_is_kept(tmp_path):
    # The gVCF record lists three alleles over 10 bases; the VCF kept the one the genotype uses, 1 base long.
    # The other 9 bases have no VCF record and the caller was not sure of them: they are cut out.
    spans, counts = assemble(tmp_path, [(0, 100), (110, 200)], [(100, 110, 1, "0/2")], [(100, 101, 1, True)])
    assert spans == [(0, 101), (110, 200)]
    assert counts["variant_records_kept"] == 1


def test_a_filtered_vcf_record_still_counts_as_reported(tmp_path):
    spans, _ = assemble(tmp_path, [(0, 100), (101, 200)], [(100, 101, 1, "0/1")], [(100, 101, 1, False)])
    assert spans == [(0, 200)]


def test_without_a_vcf_no_variant_is_kept(tmp_path):
    spans, counts = assemble(tmp_path, [(0, 100), (101, 200)], [(100, 101, 1, "0/1")], None)
    assert spans == [(0, 100), (101, 200)] and counts["variant_records_passing"] == 1


def test_calls_inside_reference_blocks_are_counted(tmp_path):
    _, counts = assemble(tmp_path, [(0, 100), (101, 200)], [], [(50, 51, 1, True), (150, 151, 0, True), (160, 161, 2, False)])
    assert counts["vcf_calls_inside_reference_blocks"] == 1  # the carried, passing one


def test_depth_only_blocks_lose_what_a_variant_record_spans(tmp_path):
    dp, var = tmp_path / "c.dp.bed", tmp_path / "c.var.tsv"
    dp.write_text("chrX\t100\t200\nchrX\t200\t300\nchrX\t500\t600\n")
    var.write_text("250\t260\t0\t1\n150\t151\t1\t1\n")  # not sorted: a long record can start earlier
    assert g.depth_only_spans(dp, var) == [(100, 150), (151, 250), (260, 300), (500, 600)]
    dp.write_text("")
    assert g.depth_only_spans(dp, var) == []
    assert g.depth_only_spans(tmp_path / "none.bed", var) == []


def test_the_reads_settle_depth_only_blocks_base_by_base(tmp_path, monkeypatch):
    monkeypatch.setattr(g, "RESULTS", tmp_path / "from_gvcf")
    _write_bed(g.built_bed("S1"), [("chr1", 0, 1000), ("chrX", 0, 100), ("chrX", 300, 400), ("chrY", 50, 60)])
    _write_bed(g.depth_only_bed("S1"), [("chrX", 100, 300), ("chrX", 400, 450)])
    reads = _write_bed(tmp_path / "reads.bed.gz", [("chr1", 0, 5000), ("chrX", 90, 180), ("chrX", 200, 300), ("chrX", 420, 900)])
    out = tmp_path / "work" / "refined.bed"
    assert g.refine_with_reads("S1", reads, out) == {"chrX": 80 + 100 + 30}
    # only chrX is rewritten; what the reads hold outside a depth-only block (450-900) is not taken
    assert out.read_text().splitlines() == ["chrX\t0\t180", "chrX\t200\t400", "chrX\t420\t450"]
    # nothing to settle: no file of such blocks, an empty one, or no reads
    assert g.refine_with_reads("S1", tmp_path / "no_reads.bed.gz", tmp_path / "x.bed") == {}
    _write_bed(g.depth_only_bed("S1"), [])
    assert g.refine_with_reads("S1", reads, tmp_path / "x.bed") == {} and not (tmp_path / "x.bed").exists()


# --- the whole step, with bcftools --------------------------------------------------------------


def block(chrom, start, end, gt="0/0", gq=60, dp=30, min_dp=None, filt="PASS"):
    return f"{chrom}\t{start}\t.\tA\t<NON_REF>\t.\t{filt}\tEND={end}\tGT:GQ:DP:MIN_DP\t{gt}:{gq}:{dp}:{min_dp or dp}"


def variant(chrom, pos, alt="G", gt="0/1", gq=60, dp=30, filt="PASS", non_ref=True):
    return f"{chrom}\t{pos}\t.\tA\t{alt}{',<NON_REF>' if non_ref else ''}\t50\t{filt}\t.\tGT:GQ:DP\t{gt}:{gq}:{dp}"


GVCF_ROWS = [
    block("chr20", 1001, 2000),
    variant("chr20", 2001),                               # in the VCF too
    block("chr20", 2002, 3000),
    block("chr20", 3001, 3100, gq=0, filt="LowGQ"),
    block("chr20", 3101, 4000),
    variant("chr20", 4001, alt="T"),                      # passes, but the VCF does not report it
    block("chr20", 4002, 5000),
    variant("chr20", 5001, alt="C", filt="LowQual"),      # filtered
    block("chr20", 5002, 6000),
    block("chr20", 6001, 6100, dp=200),                   # far too deep
    block("chr20", 6101, 7000, min_dp=4),
    block("chrX", 3_000_001, 3_001_000, gt="0", dp=15),   # a man: one copy, half the depth
    block("chrX", 3_001_001, 3_002_000, gt="0", dp=15, min_dp=4),  # sure of it, but one dip to 4 reads
    variant("chrX", 3_001_501, gt="1", filt="LowQual"),            # a filtered record inside that block
    block("chrY", 3_000_001, 3_001_000, gt="0", dp=14),
    block("chrM", 1, 1000, dp=5000),
]  # fmt: skip
VCF_ROWS = [variant("chr20", 2001, non_ref=False), variant("chr20", 5001, alt="C", filt="LowQual", non_ref=False),
            variant("chrX", 3_001_501, gt="1", filt="LowQual", non_ref=False)]  # fmt: skip


def write_vcf(path: Path, rows: list[str], index: bool = True) -> Path:
    plain = path.with_suffix(".txt")
    plain.write_text(HEADER + "\n".join(rows) + "\n")
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), str(plain)], check=True, capture_output=True)
    if index:
        subprocess.run(["bcftools", "index", "-f", "-t", str(path)], check=True, capture_output=True)
    return path


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    recorded = []
    monkeypatch.setattr(g, "RESULTS", tmp_path / "results")
    monkeypatch.setattr(g, "TMP", tmp_path / "tmp")
    monkeypatch.setattr(g.db, "record_source", lambda *a, **k: recorded.append((a, k)))
    return tmp_path, recorded


def a_sample(tmp_path, gvcf_rows=GVCF_ROWS, vcf_rows=VCF_ROWS, sex="male", index=True, **kw) -> Sample:
    return Sample(id="S1", label="S1", sex=sex, role="test", vcf=write_vcf(tmp_path / "s.vcf.gz", vcf_rows),
                  callable_bed=None, mother=None, father=None, notes=None,
                  gvcf=write_vcf(tmp_path / "s.g.vcf.gz", gvcf_rows, index=index), **kw)  # fmt: skip


def bed_rows(path: Path) -> list[tuple[str, int, int]]:
    with gzip.open(path, "rt") as f:
        return [(c, int(s), int(e)) for c, s, e in (line.split("\t") for line in f.read().splitlines())]


EXPECTED = [("chr20", 1000, 3000), ("chr20", 3100, 4000), ("chr20", 4001, 5000), ("chr20", 5001, 6000),
            ("chrX", 3_000_000, 3_001_000), ("chrY", 3_000_000, 3_001_000), ("chrM", 0, 1000)]  # fmt: skip


@needs_bcftools
def test_the_step_end_to_end(workspace):
    tmp_path, recorded = workspace
    summary = g.build_callable(a_sample(tmp_path))
    assert bed_rows(g.built_bed("S1")) == EXPECTED
    assert summary["callable_bp"] == sum(e - s for _, s, e in EXPECTED)
    assert summary["chromosomes"] == ["chr20", "chrX", "chrY", "chrM"]
    assert "chr1" in summary["chromosomes_without_records"]
    assert summary["not_callable_reference_bp"] == {"filter": 100, "high_depth": 100, "low_depth": 1900}
    assert summary["variant_records"] == 4 and summary["variant_records_kept"] == 1 and summary["passing_not_in_vcf"] == 1
    # the one-copy block that fails on its lowest depth alone waits for the reads, less the variant record in it
    assert bed_rows(g.depth_only_bed("S1")) == [("chrX", 3_001_000, 3_001_500), ("chrX", 3_001_501, 3_002_000)]
    assert summary["depth_only_bp"] == 999
    assert summary["sex"] == {"registered": "male", "from_gvcf": "male", "used": "male"}
    assert summary["depth"]["autosome"] == "chr20" and summary["depth"]["x_ratio"] == 0.5
    assert summary["same_run"]["verdict"] is None  # three records: too few to judge
    assert json.loads(g.summary_path("S1").read_text())["intervals"] == len(EXPECTED)
    assert g.built_chroms("S1") == ["chr20", "chrX", "chrY", "chrM"]
    assert recorded and recorded[0][0][0] == "callable_gvcf_S1"
    assert not (tmp_path / "tmp" / "gvcf_S1").exists()  # the work files are removed


@needs_bcftools
def test_a_gvcf_without_an_index_is_indexed_outside_the_raw_folder(workspace):
    tmp_path, _ = workspace
    sample = a_sample(tmp_path, index=False)
    g.build_callable(sample)
    assert bed_rows(g.built_bed("S1")) == EXPECTED
    assert g.index_of(sample.gvcf) is None  # nothing was written beside the file


@needs_bcftools
def test_an_index_without_record_counts_is_asked_chromosome_by_chromosome(workspace, monkeypatch):
    # htsjdk (GATK, Picard) writes a .tbi without record counts, which `bcftools index -s` refuses.
    tmp_path, _ = workspace
    sample = a_sample(tmp_path)
    real = shutil.which("bcftools")
    fake = tmp_path / "bin" / "bcftools"
    fake.parent.mkdir()
    fake.write_text(f"""#!/bin/sh
if [ "$1" = "index" ] && [ "$2" = "-s" ]; then
  echo "index of $3 does not contain any count metadata. Please re-index with a newer version of bcftools or tabix." >&2
  exit 1
fi
exec {real} "$@"
""")
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake.parent}:{os.environ['PATH']}")
    assert g.contigs_with_records(str(sample.gvcf)) == {"chr20": "chr20", "chrX": "chrX", "chrY": "chrY", "chrM": "chrM"}
    summary = g.build_callable(sample)
    assert bed_rows(g.built_bed("S1")) == EXPECTED and summary["chromosomes"] == ["chr20", "chrX", "chrY", "chrM"]


def test_the_caller_is_named_from_the_header():
    assert g.caller_of("##source=DRAGEN_SNV\n##source=DRAGEN_TARGETED\n") == "DRAGEN_SNV"
    assert g.caller_of("##DeepVariant_version=1.10.0\n") == "DeepVariant 1.10.0"
    gatk3 = '##GATKCommandLine.HaplotypeCaller=<ID=HaplotypeCaller,Version=3.5-0-g36282e4,Date="x",Epoch=1>\n'
    assert g.caller_of(gatk3) == "GATK HaplotypeCaller 3.5-0-g36282e4"
    assert g.caller_of("##fileformat=VCFv4.2\n") is None


@needs_bcftools
def test_a_gvcf_of_someone_else_is_refused(workspace, monkeypatch):
    tmp_path, _ = workspace
    monkeypatch.setattr(g, "SAME_RUN_MIN_RECORDS", 3)
    gvcf_rows = [block("chr20", 1, 1000)] + [variant("chr20", 1001 + 10 * i) for i in range(10)]
    same = [variant("chr20", 1001 + 10 * i, non_ref=False) for i in range(10)]
    assert g.build_callable(a_sample(tmp_path, gvcf_rows, same, sex=None))["same_run"]["verdict"] is True
    g.built_bed("S1").unlink()
    g.depth_only_bed("S1").unlink()
    relative = [variant("chr20", 1001 + 10 * i, gt="1/1" if i % 2 else "0/1", non_ref=False) for i in range(10)]
    with pytest.raises(g.DifferentRun, match="one person and one run"):
        g.build_callable(a_sample(tmp_path, gvcf_rows, relative, sex=None))
    stranger = [variant("chr20", 1001 + 10 * i, non_ref=False) for i in range(5)]
    with pytest.raises(g.DifferentRun):
        g.build_callable(a_sample(tmp_path, gvcf_rows, stranger, sex=None))
    assert not g.built_bed("S1").exists() and not g.depth_only_bed("S1").exists()
    assert not list((tmp_path / "results" / "S1").glob("*.tmp.gz"))


@needs_bcftools
def test_the_registered_sex_must_agree_with_the_gvcf(workspace):
    tmp_path, _ = workspace
    with pytest.raises(reads_callable.SexMismatch, match="the gVCF looks male"):
        g.build_callable(a_sample(tmp_path, sex="female"))
    assert not g.built_bed("S1").exists()


@needs_bcftools
def test_a_man_whose_chrx_has_two_copies_is_refused(workspace):
    # A woman's gVCF: chrX at the autosomal depth, and a little chrY where reads of similar sequences land
    # (0.15 of the autosomal depth in a real DRAGEN file), so the depths alone settle on no sex.
    tmp_path, _ = workspace
    rows = [block("chr20", 1001, 7000), block("chrX", 3_000_001, 3_006_000), block("chrY", 3_000_001, 3_001_000, dp=5)]
    with pytest.raises(reads_callable.SexMismatch, match="two copies"):
        g.build_callable(a_sample(tmp_path, rows, VCF_ROWS, sex="male"))
    assert not g.built_bed("S1").exists()
    summary = g.build_callable(a_sample(tmp_path, rows, VCF_ROWS, sex="female"))
    assert summary["sex"] == {"registered": "female", "from_gvcf": None, "used": "female"}
    assert ("chrX", 3_000_000, 3_006_000) in bed_rows(g.built_bed("S1"))


@needs_bcftools
def test_a_plain_vcf_registered_as_gvcf_is_refused(workspace):
    tmp_path, _ = workspace
    sample = a_sample(tmp_path)
    with pytest.raises(g.NotAGvcf):
        g.build_callable(_with_plain_gvcf(sample, tmp_path))


def _with_plain_gvcf(sample: Sample, tmp_path: Path) -> Sample:
    import dataclasses

    plain = tmp_path / "plain.vcf"
    plain.write_text("\n".join(line for line in HEADER.splitlines() if "NON_REF" not in line and "MIN_DP" not in line)
                     + "\n" + "\n".join(VCF_ROWS) + "\n")  # fmt: skip
    return dataclasses.replace(sample, gvcf=plain)


# --- which regions the sample ingest loads ------------------------------------------------------


def _write_bed(path: Path, rows) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as f:
        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in rows)
    return path


def _plain_sample(tmp_path, **kw) -> Sample:
    base = {"id": "S1", "label": "S1", "sex": "male", "role": "test", "vcf": tmp_path / "s.vcf.gz", "callable_bed": None,
            "mother": None, "father": None, "notes": None}  # fmt: skip
    return Sample(**{**base, **kw})


@pytest.fixture
def beds(tmp_path, monkeypatch):
    monkeypatch.setattr(g, "RESULTS", tmp_path / "from_gvcf")
    monkeypatch.setattr(reads_callable, "RESULTS", tmp_path / "from_reads")
    monkeypatch.setattr(ingest_sample, "LAKE", tmp_path / "lake")
    monkeypatch.setattr(ingest_sample, "TMP", tmp_path / "tmp")

    def gvcf_built(chroms, rows):
        _write_bed(g.built_bed("S1"), rows)
        g.summary_path("S1").write_text(json.dumps({"chromosomes": chroms}))

    def reads_built(rows):
        _write_bed(reads_callable.built_bed("S1"), rows)

    return tmp_path, gvcf_built, reads_built


def test_a_bed_that_came_with_the_vcf_comes_first(beds):
    tmp_path, gvcf_built, reads_built = beds
    gvcf_built(config.CHROMS, [("chr1", 0, 10)])
    reads_built([("chr1", 0, 5)])
    found = ingest_sample.callable_sources(_plain_sample(tmp_path, callable_bed=tmp_path / "given.bed", gvcf=tmp_path / "s.g.vcf.gz"))
    assert [(p.name, chroms) for p, _, chroms in found] == [("given.bed", None)]


def test_a_gvcf_comes_before_the_reads(beds):
    tmp_path, gvcf_built, reads_built = beds
    reads_built([("chr1", 0, 5)])
    assert [origin for _, origin, _ in ingest_sample.callable_sources(_plain_sample(tmp_path))] == [ingest_sample.READS_ORIGIN]
    gvcf_built(config.CHROMS, [("chr1", 0, 10)])
    found = ingest_sample.callable_sources(_plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz"))
    assert [(origin, chroms) for _, origin, chroms in found] == [(g.ORIGIN, config.CHROMS)]
    # the built file of a gVCF that is no longer registered is not used
    assert [origin for _, origin, _ in ingest_sample.callable_sources(_plain_sample(tmp_path))] == [ingest_sample.READS_ORIGIN]


def test_a_registered_gvcf_that_was_never_read_is_an_error(beds):
    tmp_path, _, reads_built = beds
    reads_built([("chr1", 0, 5)])
    with pytest.raises(RuntimeError, match="genomemo ingest gvcf S1"):
        ingest_sample.callable_sources(_plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz"))


def test_the_reads_fill_in_the_chromosomes_a_gvcf_lacks(beds):
    tmp_path, gvcf_built, reads_built = beds
    have = [c for c in config.CHROMS if c != "chrM"]
    gvcf_built(have, [("chr1", 0, 10), ("chr2", 5, 9)])
    sample = _plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz")
    assert [c for _, _, c in ingest_sample.callable_sources(sample)] == [have]  # no reads: chrM stays without regions
    reads_built([("chr1", 0, 99), ("chrM", 0, 16569)])
    found = ingest_sample.callable_sources(sample)
    assert [c for _, _, c in found] == [have, ["chrM"]]
    stats = ingest_sample.ingest_callable(sample)
    assert stats["n_intervals"] == 3 and stats["callable_bp"] == 10 + 4 + 16569  # chr1 of the reads is not taken
    assert g.ORIGIN in stats["source"] and "chromosomes the gVCF has no record on" in stats["source"]
    import duckdb

    rows = duckdb.connect().execute(
        f"SELECT chrom, start_pos, end_pos FROM read_parquet('{tmp_path}/lake/callable/sample=S1/callable.parquet')").fetchall()
    assert rows == [("chr1", 1, 10), ("chr2", 6, 9), ("chrM", 1, 16569)]


def test_chrm_comes_from_the_reads_beside_a_gvcf(beds):
    """A chrM result is a share of reads: the read-based regions answer whether a base at 10% or more went
    unreported, a gVCF's blocks do not. Every other chromosome stays with the gVCF."""
    tmp_path, gvcf_built, reads_built = beds
    gvcf_built(config.CHROMS, [("chr1", 0, 10), ("chrM", 0, 100), ("chrM", 120, 16569)])
    sample = _plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz")
    assert ingest_sample.ingest_callable(sample)["origin_by_chrom"] == {"chr1": "gvcf", "chrM": "gvcf"}  # no reads
    reads_built([("chr1", 0, 99)])  # reads that were not measured on chrM leave it with the gVCF
    assert [c for _, _, c in ingest_sample.callable_sources(sample)] == [config.CHROMS]
    reads_built([("chr1", 0, 99), ("chrM", 0, 16569)])
    found = ingest_sample.callable_sources(sample)
    assert [c for _, _, c in found] == [[c for c in config.CHROMS if c != "chrM"], ["chrM"]]
    stats = ingest_sample.ingest_callable(sample)
    assert stats["origin_by_chrom"] == {"chr1": "gvcf", "chrM": "reads"}
    assert "chrM" in stats["source"] and g.ORIGIN in stats["source"]
    import duckdb

    rows = duckdb.connect().execute(
        f"SELECT chrom, start_pos, end_pos FROM read_parquet('{tmp_path}/lake/callable/sample=S1/callable.parquet')").fetchall()
    assert rows == [("chr1", 1, 10), ("chrM", 1, 16569)]  # chr1 of the reads is not taken, chrM of the gVCF neither


def test_where_a_chromosomes_regions_came_from_is_recorded_and_read_back(beds):
    import duckdb

    tmp_path, gvcf_built, reads_built = beds
    gvcf_built(config.CHROMS, [("chr1", 0, 10), ("chrX", 0, 100), ("chrX", 300, 400), ("chrM", 0, 50)])
    _write_bed(g.depth_only_bed("S1"), [("chrX", 100, 300)])
    reads_built([("chr1", 0, 99), ("chrX", 50, 250), ("chrM", 0, 16569)])
    stats = ingest_sample.ingest_callable(_plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz"))
    assert stats["origin_by_chrom"] == {"chr1": "gvcf", "chrX": "gvcf+reads", "chrM": "reads"}

    con = duckdb.connect()
    assert ingest_sample.callable_origin(con, "S1", "chrM") is None  # no `sources` at all
    con.execute("CREATE TABLE sources (name VARCHAR, details JSON)")
    assert ingest_sample.callable_origin(con, "S1", "chrM") is None  # no row for the sample
    con.execute("INSERT INTO sources VALUES ('sample_S1', ?)", [json.dumps({"callable": stats})])
    assert [ingest_sample.callable_origin(con, "S1", c) for c in ("chr1", "chrX", "chrM", "chr2")] == [
        "gvcf", "gvcf+reads", "reads", None]  # fmt: skip
    # an ingest made before the origin was recorded: one source for every chromosome is still clear, a mix is not
    for name, source, want in (("sample_OLD1", ingest_sample.READS_ORIGIN, "reads"),
                               ("sample_OLD2", ingest_sample.BED_ORIGIN, "bed"),
                               ("sample_OLD3", g.ORIGIN, None),
                               ("sample_OLD4", None, None)):  # fmt: skip
        con.execute("INSERT INTO sources VALUES (?, ?)", [name, json.dumps({"callable": {"source": source}})])
        assert ingest_sample.callable_origin(con, name.removeprefix("sample_"), "chrM") == want
    con.execute("INSERT INTO sources VALUES ('sample_NONE', ?)", [json.dumps({"label": "no regions"})])
    assert ingest_sample.callable_origin(con, "NONE", "chrM") is None
    # a BED that came with the VCF
    given = _write_bed(tmp_path / "given.bed.gz", [("chr1", 0, 10), ("chrM", 0, 16569)])
    stats = ingest_sample.ingest_callable(_plain_sample(tmp_path, callable_bed=given))
    assert stats["origin_by_chrom"] == {"chr1": "bed", "chrM": "bed"}


# --- the pipeline -------------------------------------------------------------------------------


def test_the_pipeline_reads_the_gvcf_before_the_sample(beds, monkeypatch):
    tmp_path, gvcf_built, reads_built = beds
    monkeypatch.setattr(cli, "MOUNTED", ["reads"])
    gvcf_file, cram = tmp_path / "s.g.vcf.gz", tmp_path / "s.cram"  # the gVCF does not exist: its index cannot be asked

    def steps(**kw) -> list[str]:
        return [" ".join(args) for _, args in cli._callable_steps(_plain_sample(tmp_path, **kw))]

    # beside a gVCF the reads are read whenever there is a CRAM, for a woman as for a man: chrM comes from
    # them, and a man's chrX and chrY are settled by them
    for sex in ("female", "male"):
        assert steps(gvcf=gvcf_file, cram=cram, sex=sex) == ["ingest gvcf S1", "reads callable S1"]
        assert steps(gvcf=gvcf_file, sex=sex) == ["ingest gvcf S1"]  # no reads: the gVCF answers alone
    gvcf_built(config.CHROMS, [("chr1", 0, 10)])
    for sex in ("female", "male"):
        assert steps(gvcf=gvcf_file, cram=cram, sex=sex) == ["reads callable S1"]
        assert steps(gvcf=gvcf_file, sex=sex) == []
    monkeypatch.setattr(cli, "MOUNTED", [])  # the reads commands are not installed: nothing to run them with
    assert steps(gvcf=gvcf_file, cram=cram) == []
    monkeypatch.setattr(cli, "MOUNTED", ["reads"])
    reads_built([("chr1", 0, 5)])
    assert steps(gvcf=gvcf_file, cram=cram) == []
    # no gVCF: as before
    assert steps(cram=cram) == []
    reads_callable.built_bed("S1").unlink()
    assert steps(cram=cram) == ["reads callable S1"]
    assert steps(callable_bed=tmp_path / "given.bed", gvcf=gvcf_file, cram=cram) == []


def test_the_reads_settle_one_copy_blocks_at_ingest(beds):
    tmp_path, gvcf_built, reads_built = beds
    gvcf_built(config.CHROMS, [("chr1", 0, 10), ("chrX", 0, 100), ("chrX", 300, 400), ("chrM", 0, 50)])
    _write_bed(g.depth_only_bed("S1"), [("chrX", 100, 300)])
    sample = _plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz")
    assert ingest_sample.ingest_callable(sample)["callable_bp"] == 10 + 200 + 50  # no reads: the blocks stay out
    reads_built([("chr1", 0, 99), ("chrX", 50, 250)])
    stats = ingest_sample.ingest_callable(sample)
    assert stats["one_copy_bp_settled_by_reads"] == {"chrX": 150}
    assert g.REFINED_ORIGIN in stats["source"]
    import duckdb

    rows = duckdb.connect().execute(
        f"SELECT chrom, start_pos, end_pos FROM read_parquet('{tmp_path}/lake/callable/sample=S1/callable.parquet')").fetchall()
    # chrX comes out as merged intervals (a REF span must lie inside one of them); chr1 of the reads is not taken
    assert rows == [("chr1", 1, 10), ("chrX", 1, 250), ("chrX", 301, 400), ("chrM", 1, 50)]
    assert not list((tmp_path / "tmp").glob("*one_copy*"))


def _weak_rows(tmp_path):
    import duckdb

    f = tmp_path / "lake" / "callable_weak" / "sample=S1" / "callable_weak.parquet"
    if not f.exists():
        return None
    return duckdb.connect().execute(f"SELECT chrom, start_pos, end_pos, reason FROM read_parquet('{f}')").fetchall()


def test_the_hint_table_is_written_from_the_gvcf_and_the_reads_together(beds):
    tmp_path, gvcf_built, reads_built = beds
    gvcf_built(config.CHROMS, [("chr1", 0, 100), ("chr1", 101, 200), ("chr2", 0, 50)])
    _write_bed(g.low_gq_bed("S1"), [("chr1", 100, 101), ("chr2", 60, 70), ("chr2", 90, 95)])
    sample = _plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz")
    assert ingest_sample.ingest_callable_weak(sample) is None and _weak_rows(tmp_path) is None  # no reads: no hint
    reads_built([("chr1", 0, 300), ("chr2", 0, 65)])
    stats = ingest_sample.ingest_callable_weak(sample)
    assert stats == {"n_intervals": 2, "bp": 6, "by_reason": {"low_gq": 6}}
    assert _weak_rows(tmp_path) == [("chr1", 101, 101, "low_gq"), ("chr2", 61, 65, "low_gq")]  # 1-based, closed
    assert not list((tmp_path / "tmp").glob("*callable_weak*"))


def test_the_hint_table_goes_when_the_regions_are_made_another_way(beds):
    tmp_path, gvcf_built, reads_built = beds
    gvcf_built(config.CHROMS, [("chr1", 0, 100)])
    _write_bed(g.low_gq_bed("S1"), [("chr1", 100, 101)])
    reads_built([("chr1", 0, 300)])
    sample = _plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz")
    assert ingest_sample.ingest_callable_weak(sample) is not None and _weak_rows(tmp_path)
    # a BED that came with the VCF now decides the regions: the earlier run's hints must not stand beside it
    bed = tmp_path / "given.bed"
    bed.write_text("chr1\t0\t100\n")
    assert ingest_sample.ingest_callable_weak(_plain_sample(tmp_path, gvcf=tmp_path / "s.g.vcf.gz", callable_bed=bed)) is None
    assert _weak_rows(tmp_path) is None
    assert ingest_sample.ingest_callable_weak(sample) is not None
    assert ingest_sample.ingest_callable_weak(_plain_sample(tmp_path)) is None and _weak_rows(tmp_path) is None  # no gVCF
