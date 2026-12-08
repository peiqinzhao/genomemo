"""HLA typing from the reads: T1K output parsing, the status rules and the PharmCAT outside calls.

Synthetic data only: the allele combinations below are made up and belong to nobody.
"""

from __future__ import annotations

import hashlib

import duckdb
import pytest

from genomemo.pgx import outside
from genomemo.pgx.outside import OutsideCall
from genomemo.pgx.parse import _gene_row
from genomemo.reads import hla

# Every classical gene typed, heterozygous, with good support (T1K's genotype table, no header).
ROWS = {
    "HLA-A": "HLA-A\t2\tHLA-A*01:01:01\t50.0\t30\tHLA-A*03:01:01\t45.0\t28\t",
    "HLA-B": "HLA-B\t2\tHLA-B*07:02:01\t40.0\t25\tHLA-B*08:01:01\t38.0\t24\t",
    "HLA-C": "HLA-C\t2\tHLA-C*07:01:01\t44.0\t27\tHLA-C*07:02:01\t41.0\t25\t",
    "HLA-DRB1": "HLA-DRB1\t2\tHLA-DRB1*03:01:01\t30.0\t20\tHLA-DRB1*15:01:01\t28.0\t19\t",
    "HLA-DQA1": "HLA-DQA1\t2\tHLA-DQA1*05:01:01\t42.0\t26\tHLA-DQA1*01:02:01\t40.0\t25\t",
    "HLA-DQB1": "HLA-DQB1\t2\tHLA-DQB1*02:01:01\t45.0\t30\tHLA-DQB1*06:02:01\t43.0\t28\t",
    "HLA-DPA1": "HLA-DPA1\t2\tHLA-DPA1*01:03:01\t50.0\t35\tHLA-DPA1*02:01:01\t47.0\t33\t",
    "HLA-DPB1": "HLA-DPB1\t2\tHLA-DPB1*04:01:01\t40.0\t27\tHLA-DPB1*02:01:02\t37.0\t26\t",
}  # fmt: skip


def table(**changes: str) -> str:
    rows = {**ROWS, **{k.replace("_", "-"): v for k, v in changes.items()}}
    lines = [v for v in rows.values() if v]
    lines.insert(3, "HLA-H\t1\tHLA-H*01:01:01\t101.8\t60\t.\t0\t-1\t")  # a pseudogene: not reported
    return "\n".join(lines) + "\n"


def by_gene(text: str) -> dict[str, dict]:
    return {r["gene"]: r for r in hla.assess(hla.parse_genotype(text))}


# --- parsing --------------------------------------------------------------------------------------


def test_parse_genotype_reads_alleles_missing_slots_and_secondaries() -> None:
    text = (
        "HLA-A\t2\tHLA-A*01:01:01\t50.5\t30\tHLA-A*03:01:01,HLA-A*03:01:02\t45.0\t28\tHLA-A*03:02;12.0;9|HLA-A*11:01;3;0\n"
        "HLA-J\t1\tHLA-J*01:01:01\t101.8\t60\t.\t0\t-1\t\n"
        "HLA-R\t0\t.\t0\t-1\t.\t0\t-1\n"
        "not a T1K line\n"
    )  # fmt: skip
    g = hla.parse_genotype(text)
    assert set(g) == {"HLA-A", "HLA-J", "HLA-R"}
    a = g["HLA-A"]
    assert a.n_alleles == 2
    assert a.alleles[0] == hla.T1KAllele(("HLA-A*01:01:01",), 50.5, 30)
    assert a.alleles[1].names == ("HLA-A*03:01:01", "HLA-A*03:01:02")
    assert [s.names[0] for s in a.secondary] == ["HLA-A*03:02", "HLA-A*11:01"]
    assert a.secondary[0].quality == 9
    assert len(g["HLA-J"].alleles) == 1
    assert g["HLA-R"].alleles == ()


def test_two_field_names() -> None:
    assert hla.two_field("HLA-B*07:02:01") == "HLA-B*07:02"
    assert hla.two_field("DRB1*04:01:01:02") == "HLA-DRB1*04:01"
    assert hla.two_field("HLA-A*24:09N") == "HLA-A*24:09N"
    # A null allele must never be shortened into the expressed one.
    assert hla.two_field("HLA-A*01:01:01:02N") == "HLA-A*01:01N"
    with pytest.raises(ValueError):
        hla.two_field("HLA-A")


# --- status rules ---------------------------------------------------------------------------------


def test_all_classical_genes_typed_and_pseudogenes_left_out() -> None:
    rows = hla.assess(hla.parse_genotype(table()))
    assert [r["gene"] for r in rows] == hla.GENES
    assert all(r["status"] == "typed" for r in rows), [r["reasons"] for r in rows]
    b = rows[1]
    assert (b["allele1"], b["allele2"], b["zygosity"]) == ("HLA-B*07:02", "HLA-B*08:01", "het")
    assert b["allele1_tool"] == "HLA-B*07:02:01" and b["quality1"] == 25
    assert b["alternatives"] == [] and b["reasons"] == []


def test_homozygous_with_full_depth_is_two_copies() -> None:
    r = by_gene(table(HLA_A="HLA-A\t1\tHLA-A*01:01:01\t95.0\t60\t.\t0\t-1\t"))["HLA-A"]
    assert r["status"] == "typed"
    assert (r["allele1"], r["allele2"], r["zygosity"]) == ("HLA-A*01:01", "HLA-A*01:01", "hom")
    assert r["quality2"] is None


def test_homozygous_with_half_the_depth_may_have_lost_an_allele() -> None:
    r = by_gene(table(HLA_A="HLA-A\t1\tHLA-A*01:01:01\t30.0\t40\t.\t0\t-1\t"))["HLA-A"]
    assert r["status"] == "low_confidence"
    assert r["depth_ratio"] < hla.HOM_MIN_DEPTH
    assert any("second allele may have been missed" in x for x in r["reasons"])


def test_alleles_differing_past_two_fields_are_homozygous_at_two_fields() -> None:
    r = by_gene(table(HLA_C="HLA-C\t2\tHLA-C*07:02:01\t44.0\t27\tHLA-C*07:02:10\t41.0\t25\t"))["HLA-C"]
    assert r["status"] == "typed" and r["zygosity"] == "hom"
    assert r["allele1"] == r["allele2"] == "HLA-C*07:02"


def test_low_quality_is_low_confidence() -> None:
    r = by_gene(table(HLA_DRB1="HLA-DRB1\t2\tHLA-DRB1*03:01:01\t30.0\t20\tHLA-DRB1*15:01:01\t9.0\t7\t"))["HLA-DRB1"]
    assert r["status"] == "low_confidence"
    assert any("quality 7" in x for x in r["reasons"])


def test_equivalent_alleles_that_differ_at_two_fields_are_low_confidence() -> None:
    r = by_gene(table(HLA_B="HLA-B\t2\tHLA-B*07:02:01,HLA-B*07:61\t40.0\t25\tHLA-B*08:01:01\t38.0\t24\t"))["HLA-B"]
    assert r["status"] == "low_confidence"
    assert r["alternatives"] == ["HLA-B*07:61"]


def test_a_strong_secondary_allele_is_an_alternative_a_weak_one_is_not() -> None:
    strong = "HLA-B\t2\tHLA-B*07:02:01\t40.0\t25\tHLA-B*08:01:01\t38.0\t24\tHLA-B*08:02;30.0;20"
    weak = "HLA-B\t2\tHLA-B*07:02:01\t40.0\t25\tHLA-B*08:01:01\t38.0\t24\tHLA-B*08:02;5.0;2"
    r = by_gene(table(HLA_B=strong))["HLA-B"]
    assert r["status"] == "low_confidence" and r["alternatives"] == ["HLA-B*08:02"]
    assert by_gene(table(HLA_B=weak))["HLA-B"]["status"] == "typed"


def test_an_unsupported_second_allele_is_low_confidence() -> None:
    r = by_gene(table(HLA_DQB1="HLA-DQB1\t2\tHLA-DQB1*02:01:01\t80.0\t40\tHLA-DQB1*06:02:01\t1.0\t0\t"))["HLA-DQB1"]
    assert r["status"] == "low_confidence"
    assert r["zygosity"] == "hom"  # what was supported
    assert any("no support" in x for x in r["reasons"])


def test_missing_or_unsupported_genes_are_not_typed() -> None:
    rows = by_gene(table(HLA_DPB1="", HLA_DPA1="HLA-DPA1\t1\tHLA-DPA1*01:03:01\t0.5\t0\t.\t0\t-1\t"))
    for g in ("HLA-DPA1", "HLA-DPB1"):
        assert rows[g]["status"] == "not_typed"
        assert rows[g]["allele1"] is None and rows[g]["zygosity"] is None
    assert rows["HLA-A"]["status"] == "typed"


def test_expression_variants_are_low_confidence() -> None:
    r = by_gene(table(HLA_A="HLA-A\t2\tHLA-A*01:01:01\t50.0\t30\tHLA-A*24:09N\t45.0\t28\t"))["HLA-A"]
    assert r["allele2"] == "HLA-A*24:09N"
    assert r["status"] == "low_confidence"


# --- reads and tools ------------------------------------------------------------------------------


def test_target_regions() -> None:
    header = {"chr6": (170_805_979, "x"), "chr1": (248_956_422, "y"), "HLA-A*01:01:01:01": (3503, "z"),
              "chr6_GL000250v2_alt": (4_672_374, "w"), "chr1_KI270706v1_random": (175_055, "v"),
              "chrUn_JTFH01000001v1_decoy": (25_139, "u")}  # fmt: skip
    assert hla.target_regions(header, extra_contigs=False) == [hla.MHC]
    regions = hla.target_regions(header, extra_contigs=True)
    assert regions == [hla.MHC, ("HLA-A*01:01:01:01", 1, 3503), ("chr6_GL000250v2_alt", 1, 4_672_374)]


def test_samtools_env_uses_the_registry_only_when_online() -> None:
    online = hla.samtools_env(offline_mode=False)
    offline = hla.samtools_env(offline_mode=True)
    assert online["REF_PATH"].endswith(hla.EBI_CRAM_REFS)
    assert "ebi.ac.uk" not in offline["REF_PATH"]
    assert online["REF_CACHE"] == offline["REF_CACHE"]


def test_samtools_fastq_counts() -> None:
    err = "[M::bam2fq_mainloop] discarded 120 singletons\n[M::bam2fq_mainloop] processed 1000120 reads\n"
    assert hla._bam2fq_counts(err) == (1_000_120, 120)


def test_md5_check(tmp_path) -> None:
    f = tmp_path / "hla.dat.zip"
    f.write_bytes(b"made-up content")
    digest = hashlib.md5(b"made-up content").hexdigest()
    hla.check_md5(f, f"MD5 (other.txt) = {'0' * 32}\nMD5 (hla.dat.zip) = {digest}\n")
    with pytest.raises(RuntimeError, match="differs"):
        hla.check_md5(f, f"MD5 (hla.dat.zip) = {'0' * 32}\n")
    with pytest.raises(RuntimeError, match="not in"):
        hla.check_md5(f, "")


def test_find_t1k_explains_how_to_install(monkeypatch, tmp_path) -> None:
    monkeypatch.setenv("GENOMEMO_T1K", str(tmp_path / "nowhere"))
    with pytest.raises(RuntimeError, match="bioconda"):
        hla.find_t1k()
    (tmp_path / "run-t1k").write_text("#!/usr/bin/env perl\n")
    monkeypatch.setenv("GENOMEMO_T1K", str(tmp_path))
    with pytest.raises(RuntimeError, match="not built"):
        hla.find_t1k()
    for b in ("fastq-extractor", "genotyper", "analyzer"):
        (tmp_path / b).write_text("")
    assert hla.find_t1k() == (tmp_path / "run-t1k").resolve()


# --- PharmCAT outside calls -----------------------------------------------------------------------


def _row(gene: str, status: str, a1: str | None, a2: str | None, reasons: list[str] | None = None) -> dict:
    return {"gene": gene, "status": status, "allele1": a1, "allele2": a2, "reasons": reasons or [],
            "tool_version": "1.0.10", "database_version": "3.66.0"}  # fmt: skip


def test_only_a_typed_gene_reaches_pharmcat() -> None:
    typed = hla.outside_call(_row("HLA-B", "typed", "HLA-B*07:02", "HLA-B*08:01"))
    assert typed.usable and typed.diplotype == "*07:02/*08:01"
    assert typed.tsv_line() == "HLA-B\t*07:02/*08:01"
    assert "T1K 1.0.10" in typed.tool and "IPD-IMGT/HLA 3.66.0" in typed.tool
    hom = hla.outside_call(_row("HLA-A", "typed", "HLA-A*01:01", "HLA-A*01:01"))
    assert hom.diplotype == "*01:01/*01:01"
    for status in ("low_confidence", "not_typed"):
        c = hla.outside_call(_row("HLA-B", status, "HLA-B*07:02", None, ["quality 7 is below 10"]))
        assert not c.usable and c.diplotype is None
        # Never "negative": the reason must say the risk allele is unknown.
        assert "unknown, not ruled out" in c.reason


def test_assess_marks_calls_whose_only_doubt_is_which_allele() -> None:
    equiv = "HLA-B\t2\tHLA-B*07:02:01,HLA-B*07:61\t40.0\t25\tHLA-B*08:01:01\t38.0\t24\t"
    r = by_gene(table(HLA_B=equiv))["HLA-B"]
    assert r["status"] == "low_confidence" and r["ambiguity_only"]
    weak_too = "HLA-B\t2\tHLA-B*07:02:01,HLA-B*07:61\t40.0\t25\tHLA-B*08:01:01\t9.0\t7\t"
    assert not by_gene(table(HLA_B=weak_too))["HLA-B"]["ambiguity_only"]  # a quality doubt as well
    assert not by_gene(table())["HLA-B"]["ambiguity_only"]
    assert not by_gene(table(HLA_DPB1=""))["HLA-DPB1"]["ambiguity_only"]


def test_an_ambiguity_that_cannot_touch_a_drug_allele_reaches_pharmcat() -> None:
    row = {**_row("HLA-B", "low_confidence", "HLA-B*07:02", "HLA-B*08:01", ["T1K cannot tell them apart"]),
           "ambiguity_only": True, "alternatives": ["HLA-B*07:61"]}  # fmt: skip
    c = hla.outside_call(row)
    assert c.usable and c.diplotype == "*07:02/*08:01"
    assert "HLA-B*07:61" in c.note and "same for each" in c.note
    # A candidate PharmCAT looks up (a null form counts too): the answer would depend on which it is.
    for alternatives in (["HLA-B*15:02"], ["HLA-B*58:01N"]):
        c = hla.outside_call({**row, "alternatives": alternatives})
        assert not c.usable and "unknown, not ruled out" in c.reason
    assert not hla.outside_call({**row, "allele1": "HLA-B*57:01"}).usable
    # A doubt about quality, depth or expression is never waived.
    assert not hla.outside_call({**row, "ambiguity_only": False}).usable
    # Passed on with the doubt marked: the report words a call like this as a hint only.
    assert hla.outside_call(row).doubt and not hla.outside_call({**row, "status": "typed"}).doubt
    # HLA-A: only A*31:01 is looked up.
    a = {**row, "gene": "HLA-A", "allele1": "HLA-A*02:01", "allele2": "HLA-A*24:02", "alternatives": ["HLA-A*31:01"]}
    assert not hla.outside_call(a).usable
    assert hla.outside_call({**a, "alternatives": ["HLA-A*02:06"]}).usable


def test_outside_file_lines(tmp_path) -> None:
    calls = [
        OutsideCall("HLA-B", "t", diplotype="*07:02/*08:01"),
        OutsideCall("HLA-A", "t", reason="low confidence"),
        OutsideCall("CYP2D6", "u", phenotype="Poor Metabolizer"),
        OutsideCall("CYP2C9", "u", activity_score="2.0"),
    ]
    path = outside.write_file(calls, tmp_path / "s.outside_calls.tsv")
    lines = [x for x in path.read_text(encoding="utf-8").splitlines() if not x.startswith("#")]
    assert lines == ["HLA-B\t*07:02/*08:01", "CYP2D6\t\tPoor Metabolizer", "CYP2C9\t\t\t2.0"]
    assert outside.write_file([OutsideCall("HLA-A", "t", reason="x")], path) is None
    assert not path.exists()
    with pytest.raises(ValueError):
        OutsideCall("HLA-B", "t", diplotype="*07:02\t*08:01").tsv_line()


def test_two_sources_for_one_gene_is_an_error() -> None:
    def a(con, s):
        return [OutsideCall("HLA-B", "tool one", diplotype="*07:02/*08:01")]

    def b(con, s):
        return [OutsideCall("HLA-B", "tool two", reason="x")]

    assert len(outside.collect(None, "S", [a])) == 1
    with pytest.raises(RuntimeError, match="two outside sources"):
        outside.collect(None, "S", [a, b])


def test_provider_reads_the_lake_table(monkeypatch) -> None:
    con = duckdb.connect()
    con.execute("CREATE TABLE hla_rows (sample VARCHAR, gene VARCHAR, status VARCHAR, allele1 VARCHAR, allele2 VARCHAR, "
                "reasons VARCHAR[], tool_version VARCHAR, database_version VARCHAR)")  # fmt: skip
    con.executemany("INSERT INTO hla_rows VALUES (?, ?, ?, ?, ?, ?, '1.0.10', '3.66.0')", [
        ("S1", "HLA-A", "low_confidence", "HLA-A*01:01", "HLA-A*01:01", ["a reason"]),
        ("S1", "HLA-B", "typed", "HLA-B*07:02", "HLA-B*08:01", []),
        ("S1", "HLA-C", "typed", "HLA-C*07:01", "HLA-C*07:02", []),
        ("S2", "HLA-B", "typed", "HLA-B*44:02", "HLA-B*44:03", []),
    ])  # fmt: skip
    con.execute("CREATE VIEW hla_types AS SELECT * FROM hla_rows")
    monkeypatch.setattr(hla.db, "lake_datasets", lambda: {"hla_types": "x"})
    calls = {c.gene: c for c in hla.pharmcat_outside_calls(con, "S1")}
    assert set(calls) == {"HLA-A", "HLA-B"}  # HLA-C is no PharmCAT gene
    assert calls["HLA-B"].diplotype == "*07:02/*08:01"
    assert not calls["HLA-A"].usable
    assert hla.pharmcat_outside_calls(con, "S3") == []  # not typed: no call, and no reason either
    monkeypatch.setattr(hla.db, "lake_datasets", dict)
    assert hla.pharmcat_outside_calls(con, "S1") == []


def test_outside_gene_status_ignores_vcf_positions() -> None:
    dip = {"allele1": {"name": "*07:02"}, "allele2": {"name": "*08:01"}, "label": "*07:02/*08:01",
           "phenotypes": ["*57:01 negative"], "activityScore": None, "matchScore": None}  # fmt: skip
    gene = {"geneSymbol": "CYP2D6", "chr": "chr22", "callSource": "OUTSIDE", "sourceDiplotypes": [dip],
            "recommendationDiplotypes": [dip], "matcherComponentHaplotypes": [], "messages": [], "relatedDrugs": [],
            "matcherHomozygousComponentHaplotypes": [], "uncalledHaplotypes": [], "phased": False,
            "effectivelyPhased": False}  # fmt: skip
    pos = {"CYP2D6": {"n_positions": 5, "input_missing": ["rs1", "rs2"]}}
    row = _gene_row(gene, {}, pos, "x")
    assert row[3] == "called" and row[17] == 0  # status, n_missing


def test_annotate_marks_where_each_call_came_from() -> None:
    con = duckdb.connect()
    con.execute("CREATE TEMP TABLE pgx_genes_out (gene VARCHAR, call_source VARCHAR, status VARCHAR, "
                "not_called_reason VARCHAR, pharmcat_version VARCHAR)")  # fmt: skip
    con.execute("""INSERT INTO pgx_genes_out VALUES
        ('HLA-A', 'NONE', 'not_called', 'HLA types cannot be called from a small-variant VCF', '3.4.0'),
        ('HLA-B', 'OUTSIDE', 'called', NULL, '3.4.0'),
        ('CYP2C19', 'MATCHER', 'called', NULL, '3.4.0'),
        ('CYP2D6', 'NONE', 'not_called', 'PharmCAT does not call CYP2D6 from a VCF', '3.4.0')""")
    con.execute("CREATE TEMP TABLE pgx_drugs_out (drug VARCHAR, matched BOOLEAN, genes VARCHAR[], notes VARCHAR)")
    con.execute("""INSERT INTO pgx_drugs_out VALUES
        ('abacavir', true, ['HLA-B'], NULL),
        ('phenytoin', true, ['CYP2C9', 'HLA-B'], 'partial: x'),
        ('clopidogrel', true, ['CYP2C19'], NULL),
        ('carbamazepine', false, ['HLA-A', 'HLA-B'], 'no recommendation')""")
    calls = [OutsideCall("HLA-B", "T1K 1.0.10", diplotype="*07:02/*08:01", note="inferred"),
             OutsideCall("HLA-A", "T1K 1.0.10", reason="low confidence; unknown, not ruled out")]  # fmt: skip
    outside.annotate(con, calls)
    genes = {r[0]: r[1:] for r in con.execute(
        "SELECT gene, call_from, call_tool, call_note, not_called_reason FROM pgx_genes_out").fetchall()}  # fmt: skip
    assert genes["HLA-B"][:3] == ("reads", "T1K 1.0.10", "inferred")
    doubts = dict(con.execute("SELECT gene, call_doubt FROM pgx_genes_out").fetchall())
    assert doubts == {"HLA-B": False, "HLA-A": None, "CYP2C19": None, "CYP2D6": None}  # set only for an outside call
    assert genes["CYP2C19"][:2] == ("vcf", "PharmCAT 3.4.0 from the VCF")
    assert genes["HLA-A"] == (None, None, None, "low confidence; unknown, not ruled out")
    assert genes["CYP2D6"] == (None, None, None, "PharmCAT does not call CYP2D6 from a VCF")
    drugs = {r[0]: r[1:] for r in con.execute("SELECT drug, outside_genes, notes FROM pgx_drugs_out").fetchall()}
    assert drugs["abacavir"][0] == ["HLA-B"] and drugs["abacavir"][1].startswith("inferred: HLA-B typed from the reads by T1K")
    assert drugs["phenytoin"][0] == ["HLA-B"] and drugs["phenytoin"][1].endswith("| partial: x")
    assert drugs["clopidogrel"] == ([], None)
    assert drugs["carbamazepine"] == ([], "no recommendation")


def test_annotate_names_the_mitochondrial_module_for_mt_rnr1() -> None:
    con = duckdb.connect()
    con.execute("CREATE TEMP TABLE pgx_genes_out (gene VARCHAR, call_source VARCHAR, status VARCHAR, "
                "not_called_reason VARCHAR, pharmcat_version VARCHAR)")  # fmt: skip
    con.execute("""INSERT INTO pgx_genes_out VALUES
        ('MT-RNR1', 'OUTSIDE', 'called', NULL, '3.4.0'), ('HLA-B', 'OUTSIDE', 'called', NULL, '3.4.0')""")
    con.execute("CREATE TEMP TABLE pgx_drugs_out (drug VARCHAR, matched BOOLEAN, genes VARCHAR[], notes VARCHAR)")
    con.execute("INSERT INTO pgx_drugs_out VALUES ('gentamicin', true, ['MT-RNR1'], NULL), ('abacavir', true, ['HLA-B'], NULL)")
    outside.annotate(con, [OutsideCall("MT-RNR1", "genomemo mito (chrM calls)", diplotype="Reference", origin="mito"),
                           OutsideCall("HLA-B", "T1K 1.0.10", diplotype="*07:02/*08:01")])  # fmt: skip
    assert dict(con.execute("SELECT gene, call_from FROM pgx_genes_out").fetchall()) == {"MT-RNR1": "mito", "HLA-B": "reads"}
    notes = dict(con.execute("SELECT drug, notes FROM pgx_drugs_out").fetchall())
    assert notes["gentamicin"].startswith("inferred: MT-RNR1 read from the mitochondrial calls by genomemo mito")
    assert notes["abacavir"].startswith("inferred: HLA-B typed from the reads by T1K")


def test_a_mitochondrial_no_call_leaves_mt_rnr1_not_called_with_its_reason() -> None:
    con = duckdb.connect()
    con.execute("CREATE TEMP TABLE pgx_genes_out AS SELECT 'MT-RNR1' AS gene, 'NONE' AS call_source, 'not_called' AS status, "
                "'PharmCAT takes MT-RNR1 only as an outside call' AS not_called_reason, '3.4.0' AS pharmcat_version")
    con.execute("CREATE TEMP TABLE pgx_drugs_out AS SELECT 'gentamicin' AS drug, false AS matched, ['MT-RNR1'] AS genes, "
                "'no recommendation' AS notes")
    outside.annotate(con, [OutsideCall("MT-RNR1", "genomemo mito (chrM calls)", reason="seen in 6% of reads", origin="mito")])
    assert con.execute("SELECT call_from, not_called_reason FROM pgx_genes_out").fetchone() == (None, "seen in 6% of reads")


def test_annotate_without_outside_calls_keeps_everything() -> None:
    con = duckdb.connect()
    con.execute("CREATE TEMP TABLE pgx_genes_out AS SELECT 'HLA-B' AS gene, 'NONE' AS call_source, 'not_called' AS status, "
                "'cannot be called' AS not_called_reason, '3.4.0' AS pharmcat_version")  # fmt: skip
    con.execute("CREATE TEMP TABLE pgx_drugs_out AS SELECT 'abacavir' AS drug, false AS matched, ['HLA-B'] AS genes, "
                "'no recommendation' AS notes")  # fmt: skip
    outside.annotate(con, [])
    assert con.execute("SELECT call_from, not_called_reason FROM pgx_genes_out").fetchone() == (None, "cannot be called")
    assert con.execute("SELECT outside_genes, notes FROM pgx_drugs_out").fetchone() == ([], "no recommendation")
