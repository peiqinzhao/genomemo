"""Structural-variant and copy-number import (ingest/sv.py). Made-up records only: no real genotype."""

from __future__ import annotations

from pathlib import Path

import duckdb
import pytest

from genomemo.ingest import sv

HEADER_SV = """##fileformat=VCFv4.2
##source=TEST_SV
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">
##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="t">
##INFO=<ID=END,Number=1,Type=Integer,Description="t">
##FORMAT=<ID=GT,Number=1,Type=String,Description="t">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
"""

HEADER_CNV = """##fileformat=VCFv4.2
##source=TEST_CNV
##FORMAT=<ID=GT,Number=1,Type=String,Description="t">
##FORMAT=<ID=CN,Number=1,Type=Integer,Description="t">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
"""


def vcf(tmp_path: Path, name: str, header: str, lines: list[str]) -> Path:
    p = tmp_path / name
    p.write_text(header + "".join(line + "\n" for line in lines))
    return p


def by_id(rows):
    return {r["sv_id"]: r for r in rows}


def test_coordinates_are_one_based_closed_and_lengths_positive(tmp_path):
    seq_del_ref = "A" + "C" * 50
    lines = [
        "chr1\t1000\tdel_sym\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL;SVLEN=-2000;END=3000\tGT:GQ\t0/1:60",
        f"chr1\t5000\tdel_seq\t{seq_del_ref}\tA\t50\tPASS\tSVTYPE=DEL;SVLEN=-50;END=5050\tGT:GQ\t1/1:60",
        f"chr1\t6000\tdel_noend\t{seq_del_ref}\tA\t50\tPASS\t.\tGT:GQ\t0/1:60",  # SVTYPE and END inferred
        "chr1\t7000\tins_seq\tG\tG" + "T" * 60 + "\t50\tPASS\tSVTYPE=INS;END=7000\tGT:GQ\t0/1:60",
        "chr1\t8000\tins_sym\tG\t<INS>\t50\tPASS\tSVTYPE=INS;SVLEN=300;END=8000\tGT:GQ\t0/1:60",
        "chr1\t9000\tins_open\tG\t<INS>\t50\tPASS\tSVTYPE=INS;END=9000;LEFT_SVINSSEQ=ACGT;RIGHT_SVINSSEQ=TT\tGT:GQ\t0/1:60",
        "chr1\t9500\tins_dup\tG\t<INS>\t50\tPASS\tSVTYPE=INS;SVLEN=52;END=9500;DUPSVLEN=42\tGT:GQ\t0/1:60",
        "chr1\t10000\tdup\tA\t<DUP:TANDEM>\t50\tPASS\tSVTYPE=DUP;SVLEN=500;END=10500\tGT:GQ\t0/1:60",
    ]  # fmt: skip
    rows, stats = sv.parse_sv_vcf(vcf(tmp_path, "a.vcf", HEADER_SV, lines), sex="female")
    r = by_id(rows)
    assert (r["del_sym"]["start_pos"], r["del_sym"]["end_pos"], r["del_sym"]["svlen"]) == (1001, 3000, 2000)
    assert (r["del_seq"]["start_pos"], r["del_seq"]["end_pos"], r["del_seq"]["svlen"]) == (5001, 5050, 50)
    assert (r["del_noend"]["svtype"], r["del_noend"]["end_pos"], r["del_noend"]["svlen"]) == ("DEL", 6050, 50)
    assert (r["ins_seq"]["start_pos"], r["ins_seq"]["end_pos"], r["ins_seq"]["ins_len"]) == (7000, 7000, 60)
    assert r["ins_seq"]["ins_kind"] == "sequence" and r["ins_seq"]["svlen"] == 60
    assert r["ins_sym"]["ins_len"] == 300
    assert (r["ins_open"]["ins_len"], r["ins_open"]["ins_len_min"], r["ins_open"]["ins_kind"]) == (None, 6, "unknown_length")
    assert r["ins_open"]["svlen"] is None  # unknown, never 0
    assert (r["ins_dup"]["ins_kind"], r["ins_dup"]["dup_len"], r["ins_dup"]["ins_len"]) == ("tandem_duplication", 42, 52)
    assert (r["dup"]["svtype"], r["dup"]["start_pos"], r["dup"]["end_pos"], r["dup"]["svlen"]) == ("DUP", 10001, 10500, 500)
    assert r["del_seq"]["zygosity"] == "hom" and r["del_sym"]["zygosity"] == "het"
    assert stats["caller"] == "TEST_SV" and stats["n_records"] == 8


def test_records_not_carried_are_counted_and_filtered_ones_kept(tmp_path):
    lines = [
        "1\t1000\tref_call\tN\t<DEL>\t10\tHomRef\tSVTYPE=DEL;END=3000\tGT:FT:GQ\t0/0:HomRef:30",
        "1\t5000\tlowq\tN\t<DEL>\t10\tMinQUAL\tSVTYPE=DEL;END=6000\tGT:FT:GQ\t0/1:PASS:30",
        "1\t7000\tlowgq\tN\t<DEL>\t90\tPASS\tSVTYPE=DEL;END=8000\tGT:FT:GQ\t0/1:PASS:12",
        "chrUn_x\t10\toff\tN\t<DEL>\t90\tPASS\tSVTYPE=DEL;END=900\tGT\t0/1",
    ]  # fmt: skip
    rows, stats = sv.parse_sv_vcf(vcf(tmp_path, "a.vcf", HEADER_SV, lines), sex="female")
    assert set(by_id(rows)) == {"lowq", "lowgq"}
    assert rows[0]["chrom"] == "chr1"  # contig names gain the chr prefix
    assert stats["n_not_carried"] == 1 and stats["n_off_contig"] == 1
    sv.merge_callers(rows)
    reasons = {r["sv_id"]: sv.confidence(r) for r in rows}
    assert reasons["lowq"] == ["filter:MinQUAL"]
    assert reasons["lowgq"] == ["low_gq"]


@pytest.mark.parametrize(
    "alt, pos, join, kind",
    [
        ("C[chr1:5000[", 1000, "t[p[", "deletion_like"),
        ("]chr1:1000]T", 5000, "]p]t", "deletion_like"),
        ("C[chr1:500[", 1000, "t[p[", "duplication_like"),
        ("C]chr1:5000]", 1000, "t]p]", "inversion_like"),
        ("[chr1:5000[C", 1000, "[p[t", "inversion_like"),
        ("CA[chr7:200[", 1000, "t[p[", "inter_chromosomal"),
    ],
)
def test_breakend_join_and_kind(alt, pos, join, kind):
    mate_chrom, mate_pos, j = sv.parse_bnd(alt)
    assert j == join
    assert sv.bnd_kind("chr1", pos, mate_chrom, mate_pos, j) == kind


def test_a_breakend_pair_is_one_adjacency(tmp_path):
    lines = [
        "chr2\t5000\tb_1\tT\t]chr1:1000]T\t80\tPASS\tSVTYPE=BND;MATEID=b_0\tGT\t0/1",
        "chr1\t1000\tb_0\tC\tC[chr2:5000[\t80\tPASS\tSVTYPE=BND;MATEID=b_1\tGT\t0/1",
        "chr3\t100\tlone\tC\tC[chrUn_x:50[\t80\tPASS\tSVTYPE=BND\tGT\t0/1",
    ]  # fmt: skip
    rows, stats = sv.parse_sv_vcf(vcf(tmp_path, "a.vcf", HEADER_SV, lines), sex="female")
    r = by_id(rows)
    assert set(r) == {"b_0", "lone"}  # the record first in karyotype order stands for the pair
    assert (r["b_0"]["mate_chrom"], r["b_0"]["mate_pos"], r["b_0"]["mate_id"]) == ("chr2", 5000, "b_1")
    assert r["b_0"]["bnd_kind"] == "inter_chromosomal" and r["b_0"]["svlen"] is None
    assert "mate_off_primary_contigs" in r["lone"]["flags"]
    assert stats["n_bnd_mates_folded"] == 1


def test_one_copy_chromosomes_follow_the_registered_sex(tmp_path):
    lines = [
        "chrX\t5000000\thom_x\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=5001000\tGT:GQ\t1/1:60",
        "chrX\t6000000\thet_x\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=6001000\tGT:GQ\t0/1:60",
        "chrX\t100000\tpar_x\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=101000\tGT:GQ\t0/1:60",
        "chrY\t9000000\ty\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=9001000\tGT:GQ\t0/1:60",
    ]  # fmt: skip
    path = vcf(tmp_path, "a.vcf", HEADER_SV, lines)
    man = by_id(sv.parse_sv_vcf(path, sex="male")[0])
    assert (man["hom_x"]["zygosity"], man["hom_x"]["copies"]) == ("hemi", 1)
    assert man["het_x"]["zygosity"] == "het" and "het_on_one_copy" in man["het_x"]["flags"]
    assert (man["par_x"]["zygosity"], man["par_x"]["copies"]) == ("het", 2)
    assert "het_on_one_copy" in man["y"]["flags"]
    woman = by_id(sv.parse_sv_vcf(path, sex="female")[0])
    assert (woman["hom_x"]["zygosity"], woman["hom_x"]["copies"]) == ("hom", 2)
    assert "on_absent_chromosome" in woman["y"]["flags"]
    unknown = by_id(sv.parse_sv_vcf(path, sex=None)[0])
    assert unknown["hom_x"]["copies"] is None
    rows = list(man.values())
    sv.merge_callers(rows)
    assert "het_on_one_copy" in sv.confidence(man["het_x"])


def test_depth_caller_events_and_reference_segments(tmp_path):
    lines = [
        "chr1\t1000\tREF:a\tN\t.\t50\tPASS\tEND=50000\tGT:CN\t./.:2",
        "chr1\t50000\tLOSS:b\tN\t<DEL>\t50\tPASS\tSVTYPE=CNV;SVLEN=-20000;END=70000\tGT:CN\t0/1:1",
        "chr1\t80000\tLOSS:c\tN\t<DEL>\t50\tPASS\tSVTYPE=CNV;END=90000\tGT:CN\t1/1:0",
        "chr1\t100000\tGAIN:d\tN\t<DUP>\t50\tPASS\tSVTYPE=CNV;END=120000\tGT:CN\t./1:3",
        "chr1\t130000\tGAIN:e\tN\t<DUP>\t50\tPASS\tSVTYPE=CNV;END=150000\tGT:CN\t./1:4",
        "chr1\t160000\tCNV:f\tN\t<CNV>\t50\tPASS\tSVTYPE=CNV;END=180000\tGT:CN\t./1:1",
        "chr1\t190000\tLOSS:g\tN\t<DEL>\t5\tcnvLength\tSVTYPE=CNV;END=193000\tGT:CN\t0/1:1",
        "chrX\t5000000\tLOSS:h\tN\t<DEL>\t50\tPASS\tSVTYPE=CNV;END=5020000\tGT:CN\t1:0",
        "chrX\t6000000\tREF:i\tN\t.\t50\tPASS\tEND=7000000\tGT:CN\t0:1",
    ]  # fmt: skip
    rows, segs, stats = sv.parse_cnv_vcf(vcf(tmp_path, "c.vcf", HEADER_CNV, lines), sex="male")
    r = by_id(rows)
    assert (r["LOSS:b"]["start_pos"], r["LOSS:b"]["end_pos"], r["LOSS:b"]["svlen"]) == (50001, 70000, 20000)
    assert (r["LOSS:b"]["zygosity"], r["LOSS:b"]["copy_number"]) == ("het", 1)
    assert r["LOSS:c"]["zygosity"] == "hom"
    assert r["GAIN:d"]["zygosity"] == "het"  # one extra copy
    assert r["GAIN:e"]["zygosity"] == "unknown"  # two extra copies: one chromosome or both
    assert r["CNV:f"]["svtype"] == "DEL"  # <CNV> typed by its copy number
    assert r["LOSS:h"]["zygosity"] == "hemi" and r["LOSS:h"]["copies"] == 1
    assert r["LOSS:g"]["filter"] == "cnvLength"
    # Reference segments: POS is the first base (no padding base), and they are not events.
    assert [(s["start_pos"], s["end_pos"], s["copy_number"], s["copies"], s["cn_matches_expected"]) for s in segs] == [
        (1000, 50000, 2, 2, True), (6000000, 7000000, 1, 1, True)]  # fmt: skip
    assert not any(row["sv_id"].startswith("REF") for row in rows)
    assert stats["n_ref_segments"] == 2


def _row(**kw):
    base = {"source": "sv", "caller": "TEST_SV", "chrom": "chr1", "svtype": "DEL", "filter": "PASS",
            "sample_filter": "PASS", "gq": 60, "copies": 2, "zygosity": "het", "flags": [], "copy_number": None,
            "copy_ratio": None, "bins": None, "mate_chrom": None, "mate_pos": None}  # fmt: skip
    base.update(kw)
    base["svlen"] = base["end_pos"] - base["start_pos"] + 1
    return base


def test_an_event_both_callers_report_is_represented_once():
    rows = [
        _row(sv_id="sv1", start_pos=100_001, end_pos=130_000),
        _row(sv_id="cnv1", source="cnv", caller="TEST_CNV", start_pos=101_001, end_pos=131_000, copy_number=1),
        _row(sv_id="sv2", start_pos=200_001, end_pos=230_000, filter="MinQUAL"),
        _row(sv_id="cnv2", source="cnv", caller="TEST_CNV", start_pos=200_001, end_pos=231_000, copy_number=1),
        _row(sv_id="sv3", start_pos=300_001, end_pos=310_000),  # overlap too small
        _row(sv_id="cnv3", source="cnv", caller="TEST_CNV", start_pos=300_001, end_pos=340_000, copy_number=1),
        _row(sv_id="dup4", svtype="DUP", start_pos=400_001, end_pos=430_000),  # another type
        _row(sv_id="cnv4", source="cnv", caller="TEST_CNV", start_pos=400_001, end_pos=430_000, copy_number=1),
    ]  # fmt: skip
    stats = sv.merge_callers(rows)
    r = by_id(rows)
    assert stats["n_merged_pairs"] == 2
    assert r["sv1"]["merged_with"] == "cnv1" and r["cnv1"]["merged_with"] == "sv1"
    assert r["sv1"]["is_representative"] and not r["cnv1"]["is_representative"]
    assert (r["sv1"]["copy_number"], r["sv1"]["copy_number_from"]) == (1, "cnv_match")
    assert r["sv1"]["also_called_by"] == ["TEST_CNV"] and r["sv1"]["support"] == "both_callers"
    # The breakpoint call failed its filters, the depth call passed: the depth call stands for the event.
    assert r["cnv2"]["is_representative"] and not r["sv2"]["is_representative"]
    assert r["sv3"]["merged_with"] is None and r["cnv3"]["support"] == "depth_only"
    assert r["dup4"]["merged_with"] is None
    assert sum(x["is_representative"] for x in rows) == 6


def test_large_events_need_both_callers_and_depth_can_contradict():
    rows = [
        _row(sv_id="big_sv_only", start_pos=1_000_001, end_pos=1_050_000),
        _row(sv_id="small_sv_only", start_pos=2_000_001, end_pos=2_005_000),
        _row(sv_id="big_both", start_pos=3_000_001, end_pos=3_050_000),
        _row(sv_id="cnv_big", source="cnv", caller="TEST_CNV", start_pos=3_000_001, end_pos=3_050_000, copy_number=1),
    ]  # fmt: skip
    segs = [{"chrom": "chr1", "start_pos": 900_000, "end_pos": 1_100_000, "filter": "PASS", "cn_matches_expected": True}]
    sv.merge_callers(rows)
    sv.depth_reference_share(rows, segs)
    r = by_id(rows)
    assert r["big_sv_only"]["depth_ref_share"] == 1.0 and "depth_contradicts" in r["big_sv_only"]["flags"]
    assert r["small_sv_only"]["depth_ref_share"] is None  # below the depth caller's size class
    assert sv.confidence(r["big_sv_only"]) == ["single_caller", "depth_contradicts"]
    assert sv.confidence(r["big_sv_only"], both_files=False)[0] == "second_caller_not_read"
    assert sv.confidence(r["small_sv_only"]) == []
    assert sv.confidence(r["big_both"]) == [] and sv.confidence(r["cnv_big"]) == []


# A + strand gene on chr1: transcript 1,000-10,000; exons 1,000-1,200 (CDS from 1,101), 3,000-3,029 (coding, 30 bp),
# 5,000-5,031 (coding, 32 bp), 9,000-10,000 (CDS to 9,100). A - strand gene on chr2 for the start/stop mapping.
def gene_con():
    con = duckdb.connect()
    con.execute("CREATE TEMP TABLE tx (gene_id VARCHAR, symbol VARCHAR, biotype VARCHAR, strand VARCHAR, chrom VARCHAR, "
                "transcript_id VARCHAR, tx_start INTEGER, tx_end INTEGER)")
    con.execute("INSERT INTO tx VALUES ('G1', 'GENEA', 'protein_coding', '+', 'chr1', 'T1', 1000, 10000), "
                "('G2', 'GENEB', 'protein_coding', '-', 'chr2', 'T2', 1000, 2000)")
    con.execute("CREATE TEMP TABLE ex (transcript_id VARCHAR, start_pos INTEGER, end_pos INTEGER, rank INTEGER)")
    con.execute("INSERT INTO ex VALUES ('T1', 1000, 1200, 1), ('T1', 3000, 3029, 2), ('T1', 5000, 5031, 3), "
                "('T1', 9000, 10000, 4), ('T2', 1000, 2000, 1)")
    con.execute("CREATE TEMP TABLE cd (transcript_id VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    con.execute("INSERT INTO cd VALUES ('T1', 1101, 1200), ('T1', 3000, 3029), ('T1', 5000, 5031), ('T1', 9000, 9100), "
                "('T2', 1100, 1900)")
    return con


def hits(events):
    con = gene_con()
    sv.load_rows(con, "ev", events, [("sv_id", "VARCHAR"), ("chrom", "VARCHAR"), ("start_pos", "INTEGER"),
                                    ("end_pos", "INTEGER"), ("svtype", "VARCHAR"), ("ins_len", "INTEGER"),
                                    ("mate_chrom", "VARCHAR"), ("mate_pos", "INTEGER")])  # fmt: skip
    out = {}
    for h in sv.gene_hits(con):
        out.setdefault(h["sv_id"], []).append(h)
    return out


def ev(sv_id, start, end, svtype="DEL", chrom="chr1", **kw):
    return {"sv_id": sv_id, "chrom": chrom, "start_pos": start, "end_pos": end, "svtype": svtype, **kw}


def test_how_a_deletion_hits_a_gene():
    h = hits([
        ev("whole", 500, 12000),
        ev("exon2_in_frame", 2500, 3500),  # removes the 30 bp coding exon, breakpoints in introns
        ev("exon3_frameshift", 4500, 5500),  # removes the 32 bp coding exon
        ev("inside_exon", 3001, 3006),  # 6 bp inside one coding stretch
        ev("splice", 3010, 3500),  # a breakpoint inside an exon: the frame cannot be told
        ev("intron", 6000, 7000),
        ev("utr5", 1000, 1050),
        ev("first_coding", 1050, 3500),  # takes the start codon (CDS begins at 1,101)
        ev("far", 20000, 30000),
    ])  # fmt: skip
    one = {k: v[0] for k, v in h.items()}
    assert "far" not in one  # a gene that is not hit gets no row at all
    assert one["whole"]["hit"] == "whole_gene" and one["whole"]["breakpoints_in_transcript"] == 0
    assert one["whole"]["frame"] is None and one["whole"]["cds_share"] == 1.0
    assert (one["exon2_in_frame"]["hit"], one["exon2_in_frame"]["frame"]) == ("coding", "in_frame")
    assert one["exon2_in_frame"]["exons_hit"] == [2] and one["exon2_in_frame"]["cds_bp_hit"] == 30
    assert one["exon2_in_frame"]["breakpoints_in_transcript"] == 2
    assert one["exon3_frameshift"]["frame"] == "frameshift"
    assert one["inside_exon"]["frame"] == "in_frame"
    assert one["splice"]["frame"] == "unknown"
    assert (one["intron"]["hit"], one["intron"]["n_exons_hit"]) == ("intronic", 0)
    assert one["utr5"]["hit"] == "utr"
    assert one["first_coding"]["cds_ends_hit"] == ["start"] and one["first_coding"]["frame"] == "unknown"


def test_insertions_breakends_and_strand():
    h = hits([
        ev("ins_cds", 3010, 3010, "INS", ins_len=3),
        ev("ins_cds_fs", 3010, 3010, "INS", ins_len=100),
        ev("ins_open", 3010, 3010, "INS", ins_len=None),
        ev("ins_intron", 4000, 4000, "INS", ins_len=300),
        ev("bnd", 4000, 4000, "BND", mate_chrom="chr2", mate_pos=1500),
        ev("minus_start", 1800, 2500, chrom="chr2"),
    ])  # fmt: skip
    assert (h["ins_cds"][0]["hit"], h["ins_cds"][0]["frame"]) == ("coding", "in_frame")
    assert h["ins_cds_fs"][0]["frame"] == "frameshift"
    assert h["ins_open"][0]["frame"] == "unknown"
    assert h["ins_intron"][0]["hit"] == "intronic"
    bnd = {x["breakend"]: x for x in h["bnd"]}
    assert (bnd[1]["symbol"], bnd[1]["hit"], bnd[1]["via"]) == ("GENEA", "intronic", "breakend")
    assert (bnd[2]["symbol"], bnd[2]["hit"]) == ("GENEB", "coding")
    # On the minus strand the highest coding base is the start codon.
    assert h["minus_start"][0]["cds_ends_hit"] == ["start"]


def pop_con(events, sites):
    con = duckdb.connect()
    sv.load_rows(con, "ev", events, [("sv_id", "VARCHAR"), ("chrom", "VARCHAR"), ("start_pos", "INTEGER"),
                                    ("end_pos", "INTEGER"), ("svtype", "VARCHAR"), ("ins_len", "INTEGER"),
                                    ("dup_len", "INTEGER")])  # fmt: skip
    sv.load_rows(con, "pop", sites, [("source", "VARCHAR"), ("site_id", "VARCHAR"), ("chrom", "VARCHAR"),
                                    ("start_pos", "INTEGER"), ("end_pos", "INTEGER"), ("svtype", "VARCHAR"),
                                    ("svlen", "INTEGER"), ("filter", "VARCHAR"), ("af", "DOUBLE"),
                                    ("af_eas", "DOUBLE"), ("an_eas", "INTEGER"), ("nhomalt", "INTEGER")])  # fmt: skip
    return con


def site(site_id, start, end, svtype="DEL", af=0.01, filt="PASS", svlen=None, source="gnomad_sv_v4.1"):
    return {"source": source, "site_id": site_id, "chrom": "chr1", "start_pos": start, "end_pos": end,
            "svtype": svtype, "svlen": svlen if svlen is not None else end - start + 1, "filter": filt, "af": af,
            "af_eas": af, "an_eas": 4000, "nhomalt": 0}  # fmt: skip


def test_frequency_matching_rules():
    events = [
        ev("del_ro", 10_001, 20_000),
        ev("del_shifted", 30_001, 30_060),  # the same repeat-unit deletion one unit over
        ev("del_none", 50_001, 60_000),
        ev("ins_near", 70_000, 70_000, "INS", ins_len=300),
        ev("ins_open", 80_000, 80_000, "INS", ins_len=None),
        ev("ins_tdup", 90_000, 90_000, "INS", ins_len=200, dup_len=200),
        ev("ins_toolong", 95_000, 95_000, "INS", ins_len=5000),
        {**ev("bnd", 100_000, 100_000, "BND")},
        ev("chrm", 100, 200, chrom="chrM"),
    ]  # fmt: skip
    sites = [
        site("s_ro", 12_001, 21_000, af=0.2),  # RO 0.8
        site("s_ro_low", 10_001, 13_000, af=0.5),  # RO 0.3: no
        site("s_shift", 30_061, 30_120),
        site("s_fail", 50_001, 60_000, filt="HIGH_NCR"),  # a site gnomAD itself does not trust
        site("s_ins", 70_100, 70_100, "INS", svlen=280),
        site("s_ins2", 80_200, 80_200, "INS", svlen=1000),
        site("s_dup", 90_050, 90_250, "DUP"),
        site("s_short", 95_010, 95_010, "INS", svlen=100),
    ]  # fmt: skip
    con = pop_con(events, sites)
    m = sv.match_frequencies(con)
    rows = [{"sv_id": e["sv_id"], "chrom": e["chrom"], "svtype": e["svtype"]} for e in events]
    sv.apply_frequencies(rows, m, {"gnomad_sv_v4.1"})
    r = by_id(rows)
    assert (r["del_ro"]["gnomad_match"], r["del_ro"]["gnomad_site_id"], r["del_ro"]["gnomad_af"]) == ("matched", "s_ro", 0.2)
    assert r["del_ro"]["gnomad_overlap"] == pytest.approx(0.8)
    assert (r["del_shifted"]["gnomad_match"], r["del_shifted"]["gnomad_overlap"]) == ("matched", 0.0)
    # No site met the rule: "no_match", and no frequency is written - never a frequency of 0.
    assert r["del_none"]["gnomad_match"] == "no_match" and r["del_none"]["gnomad_af"] is None
    assert (r["ins_near"]["gnomad_site_id"], r["ins_near"]["gnomad_dist"]) == ("s_ins", 100)
    assert r["ins_open"]["gnomad_site_id"] == "s_ins2"  # unknown length: position only
    assert r["ins_tdup"]["gnomad_site_id"] == "s_dup"  # a tandem duplication written as an insertion
    assert r["ins_toolong"]["gnomad_match"] == "no_match"
    assert r["bnd"]["gnomad_match"] == "not_assessed" and r["chrm"]["gnomad_match"] == "not_assessed"
    # A source that was not built is not assessed, whatever the event.
    assert r["del_ro"]["kg_match"] == "not_assessed"


CLINGEN = """#ClinGen Region Curation Results
#07 Dec,2026
#ISCA ID\tISCA Region Name\tcytoBand\tGenomic Location\tHaploinsufficiency Score\tHaploinsufficiency Description\tHaploinsufficiency PMID1\tTriplosensitivity Score\tTriplosensitivity Description\tTriplosensitivity PMID1\tDate Last Evaluated\tHaploinsufficiency Disease ID\tTriplosensitivity Disease ID
ISCA-1\tregion one\t1p36\tchr1:1000-50000\t3\tSufficient\t111\t0\tNo evidence\t\t2026-01-01\tMONDO:1\t
ISCA-2\tregion two\t2q\ttbd\t1\tLittle\t\t1\tLittle\t\t2026-01-01\t\t
"""


def test_clingen_regions_parse(tmp_path):
    p = tmp_path / "regions.tsv"
    p.write_text(CLINGEN)
    rows, stats = sv.clingen_regions_rows(p)
    assert len(rows) == 1 and stats["n_without_grch38_location"] == 1 and stats["list_date"] == "07 Dec,2026"
    r = rows[0]
    assert (r["chrom"], r["start_pos"], r["end_pos"], r["hi_score"], r["ts_score"]) == ("chr1", 1000, 50000, 3, 0)
    assert r["hi_pmids"] == ["111"] and r["hi_disease_id"] == "MONDO:1"


def test_build_sv_end_to_end_on_a_synthetic_lake(tmp_path):
    ref = tmp_path / "ref"
    con = duckdb.connect()
    for name, sql in {
        "genes": "SELECT 'G1' AS gene_id, 'GENEA' AS symbol, 'protein_coding' AS biotype, 'chr1' AS chrom, "
                 "1000 AS start_pos, 10000 AS end_pos, '+' AS strand, 'T1' AS canonical_transcript",
        "transcripts": "SELECT 'T1' AS transcript_id, 'G1' AS gene_id, 'chr1' AS chrom, 1000 AS start_pos, 10000 AS end_pos",
        "cds": "SELECT 'GENEA' AS symbol, 'G1' AS gene_id, 'T1' AS transcript_id, 'chr1' AS chrom, 3000 AS start_pos, "
               "3029 AS end_pos",
    }.items():  # fmt: skip
        (ref / name).mkdir(parents=True)
        con.execute(f"COPY ({sql}) TO '{ref / name / (name + '.parquet')}' (FORMAT parquet)")
    (ref / "_sv").mkdir()
    con.execute(f"COPY (SELECT 'T1' AS transcript_id, 'chr1' AS chrom, 3000 AS start_pos, 3029 AS end_pos, 1 AS rank) "
                f"TO '{ref / '_sv' / 'canonical_exons.parquet'}' (FORMAT parquet)")
    (ref / "sv_popfreq" / "source=gnomad_sv_v4.1").mkdir(parents=True)
    sv.load_rows(con, "p", [site("s1", 2501, 3500, af=0.3)], [
        ("site_id", "VARCHAR"), ("chrom", "VARCHAR"), ("start_pos", "INTEGER"), ("end_pos", "INTEGER"),
        ("svtype", "VARCHAR"), ("svlen", "INTEGER"), ("filter", "VARCHAR"), ("af", "DOUBLE"), ("af_eas", "DOUBLE"),
        ("an_eas", "INTEGER"), ("nhomalt", "INTEGER")])  # fmt: skip
    con.execute(f"COPY p TO '{ref / 'sv_popfreq' / 'source=gnomad_sv_v4.1' / 'sv_popfreq.parquet'}' (FORMAT parquet)")
    sv_lines = ["chr1\t2500\td1\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=3500\tGT:GQ\t0/1:60",
                "chr1\t40000\td2\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=60000\tGT:GQ\t0/1:60"]  # fmt: skip
    cnv_lines = ["chr1\t1\tREF:x\tN\t.\t50\tPASS\tEND=39000\tGT:CN\t./.:2",
                 "chr1\t40000\tLOSS:y\tN\t<DEL>\t50\tPASS\tSVTYPE=CNV;END=60500\tGT:CN\t0/1:1"]  # fmt: skip
    out = tmp_path / "out"
    stats = sv.build_sv("S1", vcf(tmp_path, "s.vcf", HEADER_SV, sv_lines), vcf(tmp_path, "c.vcf", HEADER_CNV, cnv_lines),
                        sex="female", out_lake=out, ref_lake=ref, record=False)  # fmt: skip
    assert stats["n_rows"] == 3 and stats["n_events"] == 2 and stats["population_sources"] == ["gnomad_sv_v4.1"]
    rows = {r[0]: r[1:] for r in con.execute(
        f"SELECT sv_id, gnomad_match, gnomad_af, support, confident FROM read_parquet('{out}/sv/sample=S1/sv.parquet')"
    ).fetchall()}  # fmt: skip
    assert rows["d1"] == ("matched", 0.3, "breakpoints_only", True)
    assert rows["d2"][0] == "no_match" and rows["d2"][2] == "both_callers" and rows["d2"][3]
    genes = con.execute(f"SELECT sv_id, symbol, hit, frame FROM read_parquet('{out}/sv_genes/sample=S1/*.parquet')").fetchall()
    assert genes == [("d1", "GENEA", "coding", None)]  # every coding base gone: no frame to keep
    segs = con.execute(f"SELECT start_pos, end_pos FROM read_parquet('{out}/cnv_ref_segments/sample=S1/*.parquet')").fetchall()
    assert segs == [(1, 39000)]
    # Only a breakpoint file: no reference segments, so nothing anywhere can be read as "assessed, no change".
    sv.build_sv("S2", vcf(tmp_path, "s.vcf", HEADER_SV, sv_lines), None, sex="female", out_lake=out, ref_lake=ref,
                record=False)  # fmt: skip
    assert con.execute(f"SELECT count(*) FROM read_parquet('{out}/cnv_ref_segments/sample=S2/*.parquet')").fetchone() == (0,)
    reasons = con.execute(
        f"SELECT not_confident FROM read_parquet('{out}/sv/sample=S2/sv.parquet') WHERE sv_id = 'd2'").fetchone()[0]
    assert reasons == ["second_caller_not_read"]


def test_nothing_returns_a_negative():
    # The module offers no "is there no SV here?" function: absence below the depth caller's size class is never a
    # result, and above it the reference segments are data for later code, not an answer.
    public = [n for n in dir(sv) if not n.startswith("_") and callable(getattr(sv, n))]
    assert not [n for n in public if any(w in n.lower() for w in ("absent", "negative", "no_sv", "is_normal", "clear"))]


def test_cross_check_reports_both_sides_and_never_merges():
    loci = {"GENEA": ("chr1", 100_001, 110_000), "GENEB": ("chr1", 500_001, 510_000), "GENEC": ("chr1", 900_001, 910_000),
            "HBA1": ("chr16", 176_000, 177_000), "HBA2": ("chr16", 172_000, 173_000)}  # fmt: skip
    rows = [
        _row(sv_id="sv_a", start_pos=95_001, end_pos=120_000, zygosity="het"),
        _row(sv_id="cnv_a", source="cnv", caller="TEST_CNV", start_pos=95_001, end_pos=121_000, copy_number=1),
        _row(sv_id="cnv_c", source="cnv", caller="TEST_CNV", start_pos=890_001, end_pos=920_000, copy_number=1),
    ]  # fmt: skip
    segs = [{"chrom": "chr1", "start_pos": 400_000, "end_pos": 600_000, "filter": "PASS", "copy_number": 2,
             "cn_matches_expected": True}]  # fmt: skip
    sv.merge_callers(rows)
    sv.depth_reference_share(rows, segs)
    for r in rows:
        r["not_confident"] = sv.confidence(r)
        r["confident"] = not r["not_confident"]
    readouts = {"gene_copies": [("GENEA", "called", 1), ("GENEB", "called", 2), ("GENEC", "called", 2),
                                ("GENED", "called", 1)], "hba": ("called", 3)}  # fmt: skip
    out = {r["gene"]: r for r in sv.cross_check(rows, segs, loci, readouts, sex="female")}
    assert (out["GENEA"]["files_copies"], out["GENEA"]["files_basis"], out["GENEA"]["agreement"]) == (1, "deletion", "agree")
    assert out["GENEA"]["files_support"] == ["both_callers"]
    # A reference segment is the depth caller's "no change of 10 kb or more here", read as the expected copies.
    assert (out["GENEB"]["files_copies"], out["GENEB"]["files_basis"]) == (2, "reference_segment")
    # A depth-only call is not confident: the confident side cannot compare, the pass side disagrees.
    assert out["GENEC"]["agreement"] == "not_comparable" and out["GENEC"]["pass_agreement"] == "files_lower"
    assert out["GENED"]["agreement"] == "not_comparable"  # not on the primary assembly
    # The reads see an alpha-globin deletion the files do not: "missed", never "the files say no deletion".
    assert out["HBA1/HBA2"]["agreement"] == "files_missed" and out["HBA1/HBA2"]["files_deletion"] is False
    assert len(rows) == 3  # nothing was added to or merged into the events


def test_segmental_duplication_share_and_ends(tmp_path):
    ref = tmp_path / "ref"
    (ref / "hard_to_map").mkdir(parents=True)
    con = duckdb.connect()
    con.execute(f"COPY (SELECT * FROM (VALUES ('chr1', 10_001, 20_000, 'segdup'), ('chr1', 60_001, 70_000, 'segdup'), "
                f"('chr1', 30_001, 40_000, 'nonunique_100')) t(chrom, start_pos, end_pos, kind)) "
                f"TO '{ref / 'hard_to_map' / 'hard_to_map.parquet'}' (FORMAT parquet)")  # fmt: skip
    rows = [
        _row(sv_id="nahr", start_pos=19_001, end_pos=61_000),  # both ends inside the two duplicated stretches
        _row(sv_id="near", start_pos=21_500, end_pos=58_500),  # ends 1.5 kb outside each: within the slack
        _row(sv_id="plain", start_pos=30_001, end_pos=39_000),  # low mappability is not a segmental duplication
        {**_row(sv_id="ins", start_pos=15_000, end_pos=15_000), "svtype": "INS"},
    ]  # fmt: skip
    assert sv.segdup_overlap(con, rows, ref)
    r = by_id(rows)
    assert r["nahr"]["ends_in_segdup"] == 2 and r["nahr"]["segdup_share"] == pytest.approx(2000 / 42000, abs=1e-4)
    assert r["near"]["ends_in_segdup"] == 2 and r["near"]["segdup_share"] == 0
    assert (r["plain"]["ends_in_segdup"], r["plain"]["segdup_share"]) == (0, 0)
    assert (r["ins"]["ends_in_segdup"], r["ins"]["segdup_share"]) == (1, None)
    # Without the table nothing is claimed either way.
    assert not sv.segdup_overlap(con, rows, tmp_path / "empty")
    assert r["nahr"]["ends_in_segdup"] is None
