"""Read-backed phase: turning WhatsHap's output into the `phase` table, and answering cis / trans from it.
Synthetic rows only; no sample's genotype appears here."""

from __future__ import annotations

import duckdb
import pytest

from genomemo import phasing
from genomemo.reads import phase as m


def test_block_n50_is_the_span_that_holds_half_of_the_phased_alleles():
    assert m.block_n50([]) is None
    assert m.block_n50([(1000, 2), (50, 2)]) == 1000
    assert m.block_n50([(5000, 2), (300, 10), (20, 8)]) == 300  # the long set holds few alleles
    assert m.block_n50([(1, 1)]) == 1


ROWS = [  # chrom, pos, ref, alt, gt, ps: as bcftools writes them after the split
    ("chr1", 100, "A", "G", "0|1", "100"),
    ("chr1", 150, "C", "T", "1|0", "100"),
    ("chr1", 300, "G", "A", "0/1", "."),      # heterozygous, not phased
    ("chr1", 400, "T", "C", "1|1", "100"),    # homozygous: nothing to phase
    ("chr1", 500, "T", "C", "1|.", "500"),    # two ALT alleles at one site, split in two rows
    ("chr1", 500, "T", "G", ".|1", "500"),
    ("chr1", 600, "A", "<DEL>", "0|1", "600"),  # not a small variant
    ("chr1", 700, "A", "*", "0|1", "600"),
    ("chr1", 800, "A", "G", "0|1", "."),      # written with a bar but no phase set: not usable
]  # fmt: skip


@pytest.fixture
def written(tmp_path, monkeypatch):
    monkeypatch.setattr(m, "LAKE", tmp_path / "lake")
    tsv = tmp_path / "chr1.tsv"
    tsv.write_text("".join("\t".join(map(str, r)) + "\n" for r in ROWS))
    row = m.write_tables("S", [tsv], {"status": "ok", "reasons": [], "chromosomes": ["chr1"], "tool": m.TOOL,
                                      "tool_version": "2.8", "seconds": 1.0})  # fmt: skip
    con = duckdb.connect()
    for table in (m.TABLE, m.SUMMARY):
        con.execute(f"CREATE VIEW {table} AS SELECT 'S' AS sample, * FROM read_parquet('{tmp_path}/lake/{table}/sample=S/*.parquet')"
                    if table == m.TABLE else
                    f"CREATE VIEW {table} AS SELECT * FROM read_parquet('{tmp_path}/lake/{table}/sample=S/*.parquet')")  # fmt: skip
    return row, con


def test_only_phased_heterozygous_small_variants_become_rows(written):
    row, con = written
    got = con.execute("SELECT pos, alt, hap, ps FROM phase ORDER BY pos, alt").fetchall()
    assert got == [(100, "G", 1, 100), (150, "T", 0, 100), (500, "C", 0, 500), (500, "G", 1, 500)]
    assert (row["n_het"], row["n_phased"], row["n_sets"], row["block_n50"]) == (6, 4, 2, 51)
    assert row["share_phased"] == round(4 / 6, 4) and row["status"] == "ok"
    assert con.execute("SELECT status, chromosomes, tool_version FROM phase_summary").fetchone() == ("ok", ["chr1"], "2.8")


def test_nothing_phased_still_leaves_a_summary(tmp_path, monkeypatch):
    monkeypatch.setattr(m, "LAKE", tmp_path / "lake")
    row = m.write_tables("S", [], {"status": "failed", "reasons": ["chr1: boom"], "chromosomes": [], "tool": m.TOOL,
                                   "tool_version": "2.8", "seconds": 1.0})  # fmt: skip
    assert (row["n_phased"], row["share_phased"], row["block_n50"]) == (0, None, None)
    assert not (tmp_path / "lake" / m.TABLE / "sample=S").exists()  # no table: every relation stays unknown
    assert (tmp_path / "lake" / m.SUMMARY / "sample=S").exists()


def _a(pos, alt="G", **over):
    return {"chrom": "chr1", "pos": pos, "ref": "A", "alt": alt, "zygosity": "het", "gt": "0/1", "phased": False, "ps": None,
            **over}  # fmt: skip


def test_cis_trans_and_unknown_from_the_read_backed_table(written):
    _, con = written
    a, b, c, d = _a(100), _a(150, "T", ref="C"), _a(300, "A", ref="G"), _a(500, "C", ref="T")
    phasing.attach(con, "S", [a, b, c, d])
    assert (a["read_hap"], a["read_set"], a["vcf_hap"]) == (1, 100, None)
    assert phasing.relation(a, b) == "trans" and phasing.source_text(a, b) == "reads"
    assert phasing.relation(a, dict(a, pos=120)) == "cis"
    assert phasing.relation(a, c) == "unknown" and phasing.hint(a, c) is None  # c was not phased
    assert phasing.relation(a, d) == "unknown" and phasing.hint(a, d) is None  # another phase set


def _r(pos, hap, ref="A", alt="G", **over):
    """An allele phased by the reads only, in one set."""
    return {**_a(pos, alt, ref=ref), "read_hap": hap, "read_set": 1, "vcf_hap": None, "vcf_set": None, **over}


def test_read_backed_phase_is_relied_on_only_for_snvs_close_together():
    near = phasing.STRONG_REACH - 1
    assert phasing.relation(_r(1000, 0), _r(1000 + near, 1)) == "trans"
    assert phasing.relation(_r(1000, 0), _r(1000 + near, 0)) == "cis"
    far = (_r(1000, 0), _r(1000 + phasing.STRONG_REACH, 1))
    assert phasing.relation(*far) == "unknown" and phasing.hint(*far) == "trans"
    for indel in (_r(1100, 0, ref="AT", alt="A"), _r(1100, 0, ref="A", alt="ATT")):
        assert phasing.relation(_r(1000, 0), indel) == "unknown" and phasing.hint(_r(1000, 0), indel) == "cis"
    assert phasing.hint(_r(1000, 0), _r(1100, 1)) is None  # a strong answer is not also a hint


def test_the_vcf_s_own_phase_answers_and_a_conflict_with_the_reads_answers_nothing():
    def both(pos, vcf_hap, read_hap, **over):
        return {**_a(pos, **over), "vcf_hap": vcf_hap, "vcf_set": 7, "read_hap": read_hap, "read_set": 1}

    indel = {"ref": "AT", "alt": "A"}
    assert phasing.relation(both(1000, 0, None), both(9000, 1, None, **indel)) == "trans"  # the VCF alone, any kind of pair
    assert phasing.relation(both(1000, 0, 1), both(1100, 1, 0)) == "trans"  # the same arrangement, copies named the other way
    clash = (both(1000, 0, 0), both(1100, 1, 0))
    assert phasing.relation(*clash) == "unknown" and phasing.hint(*clash) is None
    assert phasing.source_text(both(1000, 0, 1), both(1100, 1, 0)) == "vcf"
    three = phasing.together([both(1000, 0, 0), both(1100, 1, 1), both(1200, 0, 0)])
    assert three == {"copies": [0, 1, 0], "source": "vcf+reads", "strength": "strong"}
    assert phasing.together([both(1000, 0, 0)]) is None and phasing.together([_a(1), _a(2, chrom="chr2")]) is None


def test_a_failed_run_leaves_the_vcf_s_phase_in_use(tmp_path, monkeypatch):
    monkeypatch.setattr(m, "LAKE", tmp_path / "lake")
    m.write_tables("S", [], {"status": "failed", "reasons": ["x"], "chromosomes": [], "tool": m.TOOL, "tool_version": "2.8",
                             "seconds": 1.0})  # fmt: skip
    con = duckdb.connect()
    con.execute(f"CREATE VIEW phase_summary AS SELECT * FROM read_parquet('{tmp_path}/lake/{m.SUMMARY}/sample=S/*.parquet')")
    assert phasing.read_phased_chromosomes(con, "S") == set()
    a, b = _a(100, gt="0|1", phased=True, ps=9), _a(200, gt="1|0", phased=True, ps=9)
    phasing.attach(con, "S", [a, b])
    assert (a["vcf_hap"], a["read_hap"]) == (1, None) and phasing.relation(a, b) == "trans"


def test_rows_that_were_never_attached_are_read_by_the_vcf_s_phase():
    a, b = _a(100, gt="0|1", phased=True, ps=7), _a(200, gt="1|0", phased=True, ps=7)
    assert phasing.relation(a, b) == "trans" and phasing.relation(a, {**b, "gt": "0|1"}) == "cis"
    assert phasing.relation(a, {**b, "ps": 8}) == "unknown"
    assert phasing.relation({**a, "ps": None}, {**b, "ps": None}) == "trans"  # no PS: one set per chromosome
    assert phasing.relation(a, {**b, "chrom": "chr2"}) == "unknown"
    assert phasing.relation(a, {**b, "gt": "0/1", "phased": False}) == "unknown"
    two = [{**_a(100, "C"), "zygosity": "het_alt"}, {**_a(100, "T"), "zygosity": "het_alt"}]
    assert phasing.relation(*two) == "trans"  # two different ALT alleles at one site
    assert phasing.haplotype_of_gt("1|.") == 0 and phasing.haplotype_of_gt(".|1") == 1 and phasing.haplotype_of_gt("1|1") is None


def test_lookup_gives_both_sources_for_alleles_alone(written):
    _, con = written
    con.execute("""CREATE TABLE calls AS SELECT * FROM (VALUES
        ('S', 'chr2', 10, 'A', 'G', '0|1', true, 5::BIGINT), ('S', 'chr2', 20, 'A', 'G', '0/1', false, NULL),
        ('S', 'chr1', 100, 'A', 'G', '1|0', true, 1::BIGINT)) t(sample, chrom, pos, ref, alt, gt, phased, ps)""")
    keys = [("chr1", 100, "A", "G"), ("chr2", 10, "A", "G"), ("chr2", 20, "A", "G"), ("chr3", 5, "A", "G")]
    got = phasing.lookup(con, "S", keys)
    assert list(got) == keys  # every key has a row, phased or not
    pick = lambda k: tuple(got[k][f] for f in ("vcf_hap", "vcf_set", "read_hap", "read_set"))
    assert pick(keys[0]) == (0, 1, 1, 100)  # both sources, kept apart
    assert pick(keys[1]) == (1, 5, None, None)
    assert pick(keys[2]) == pick(keys[3]) == (None, None, None, None)


@pytest.fixture
def stubbed_run(tmp_path, monkeypatch):
    """`build_phase` with the outside world replaced: the tool, the files and the per-chromosome work."""
    from genomemo.config import Sample

    monkeypatch.setattr(m, "LAKE", tmp_path / "lake")
    monkeypatch.setattr(m, "RESULTS", tmp_path / "results")
    monkeypatch.setattr(m, "require", lambda tool: tool)
    monkeypatch.setattr(m, "find_tool", lambda: tmp_path / "whatshap")
    monkeypatch.setattr(m, "tool_version", lambda tool: "2.8")
    monkeypatch.setattr(m, "vcf_header", lambda vcf: "")
    monkeypatch.setattr(m, "header_samples", lambda header: ["S"])
    monkeypatch.setattr(m, "alignment_header", lambda cram: "")
    monkeypatch.setattr(m, "reference_checksums", dict)
    monkeypatch.setattr(m, "check_reference", lambda header, sums: ["chr1", "chr2", "chrX", "chrY"])
    monkeypatch.setattr(m.db, "record_source", lambda *a, **k: None)
    failing: set[str] = set()

    def one(tool, vcf, reads, chrom, work):
        if chrom in failing:
            return {"chrom": chrom, "ok": False, "seconds": 0.1, "error": "boom\nlast line of the tool"}
        (work / f"{chrom}.tsv").write_text(f"{chrom}\t100\tA\tG\t0|1\t100\n{chrom}\t150\tC\tT\t1|0\t100\n")
        return {"chrom": chrom, "ok": True, "seconds": 0.1, "error": None}

    monkeypatch.setattr(m, "phase_chromosome", one)
    sample = Sample(id="S", label="S", sex="male", role=None, vcf=tmp_path / "s.vcf.gz", callable_bed=None, mother=None,
                    father=None, notes=None, cram=tmp_path / "s.cram")  # fmt: skip
    return sample, failing


def test_a_whole_run_is_ok_and_leaves_out_what_has_one_copy(stubbed_run):
    sample, _ = stubbed_run
    s = m.build_phase(sample)
    assert (s["status"], s["chromosomes"], s["reasons"], s["n_phased"]) == ("ok", ["chr1", "chr2"], [], 4)  # a man: no chrX


def test_a_trial_run_on_some_chromosomes_is_partial_and_says_so(stubbed_run):
    sample, _ = stubbed_run
    s = m.build_phase(sample, only=["chr2"])
    assert (s["status"], s["chromosomes"]) == ("partial", ["chr2"])
    assert s["reasons"] == ["not run on 1 of 2 chromosomes (only chr2 asked for)"]


def test_a_chromosome_that_fails_makes_the_run_partial_and_all_of_them_failed(stubbed_run):
    sample, failing = stubbed_run
    failing.add("chr1")
    s = m.build_phase(sample)
    assert (s["status"], s["chromosomes"], s["reasons"]) == ("partial", ["chr2"], ["chr1: last line of the tool"])
    failing.add("chr2")
    s = m.build_phase(sample)
    assert (s["status"], s["chromosomes"], s["n_phased"]) == ("failed", [], 0)


def test_no_reads_or_an_old_tool_is_an_error_not_an_empty_result(stubbed_run, monkeypatch):
    sample, _ = stubbed_run
    monkeypatch.setattr(m, "tool_version", lambda tool: "1.7")
    with pytest.raises(m.ToolMissing, match="older than 2.0"):
        m.build_phase(sample)
    from dataclasses import replace

    with pytest.raises(ValueError, match="no `cram`"):
        m.build_phase(replace(sample, cram=None))
