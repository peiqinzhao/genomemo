"""Carrier screening gene by gene (genomemo.carrier, genomemo.carrier_plain) on synthetic data only.

Every gene, position and genotype here is made up. The list itself (panels/carrier_screening.yaml) is
sample-independent and is checked as it is.
"""

from __future__ import annotations

import json
from pathlib import Path

import duckdb
import pytest

from genomemo import carrier, cli, config, db, tools
from genomemo.carrier import (
    Gene,
    PanelError,
    check_acmg,
    check_against_genes,
    classify_gene,
    load_panel,
)

GOOD = {"cds_callable_share": 1.0, "plp2_sites": 4, "plp2_sites_assessable": 4, "plp_sites": 6, "plp_sites_assessable": 6,
        "has_callable": True, "chrom_has_callable": True, "cds_bp": 100, "cds_hard_to_map_share": 0.0}  # fmt: skip


def g(symbol="GENEA", inheritance="AR", table=None) -> Gene:
    return Gene(symbol=symbol, paper_symbol=symbol, table=table or (6 if inheritance == "XL" else 1),
                inheritance=inheritance, omim_gene=None, omim_phenotypes=(), conditions=("Synthetic disease",),
                condition_zh="合成疾病")  # fmt: skip


def f(**over) -> dict:
    base = {"chrom": "chr1", "pos": 1010, "ref": "A", "alt": "G", "gene": "GENEA", "sig": "P", "tier": "carrier",
            "pattern": "carrier", "zygosity": "het", "af_max": 0.001, "rsid": None, "_confidence": "solid"}  # fmt: skip
    return {**base, **over}


def classify(gene: Gene, sex="female", findings=(), module=None, row=None, cov=None, leads=(), **kw) -> dict:
    return classify_gene(gene, sex=sex, findings=list(findings), module=module, module_row=row, cov=cov or GOOD,
                         leads=list(leads), **kw)  # fmt: skip


# --------------------------------------------------------------------------- the list


def test_the_published_list_is_97_recessive_and_16_x_linked_genes_each_once():
    panel = load_panel()
    check_acmg(panel)
    assert panel.counts == {"autosomal_recessive": 97, "x_linked": 16, "total": 113}
    assert len({x.symbol for x in panel.genes}) == 113
    assert all((x.inheritance == "XL") == (x.table == 6) for x in panel.genes)
    assert panel.source["pmid"] == 34285390
    renamed = {x.paper_symbol: x.symbol for x in panel.genes if x.paper_symbol != x.symbol}
    assert renamed == {"GBA": "GBA1", "G6PC": "G6PC1"}
    # every gene a read module answers is on the list under the name the module uses
    assert set(carrier.MODULE_OF) <= {x.symbol for x in panel.genes}


def _panel_yaml(genes: list[dict], counts: dict | None = None) -> str:
    ar = sum(x["inheritance"] == "AR" for x in genes)
    counts = counts or {"autosomal_recessive": ar, "x_linked": len(genes) - ar, "total": len(genes)}
    body = "\n".join(
        f"  - {{symbol: {x['symbol']}, table: {x['table']}, inheritance: {x['inheritance']}, "
        f"conditions: [\"Synthetic {x['symbol']}\"], condition_zh: \"合成{x['symbol']}\"}}" for x in genes)
    return (f"schema: 1\nversion: test\nsource: {{pmid: 1}}\ncounts: {{autosomal_recessive: {counts['autosomal_recessive']}, "
            f"x_linked: {counts['x_linked']}, total: {counts['total']}}}\ngenes:\n{body}\n")


def test_the_loader_refuses_wrong_counts_duplicates_and_a_table_that_contradicts_the_inheritance(tmp_path):
    p = tmp_path / "panel.yaml"
    ok = [{"symbol": "GENEA", "table": 1, "inheritance": "AR"}, {"symbol": "GENEX", "table": 6, "inheritance": "XL"}]
    p.write_text(_panel_yaml(ok))
    assert load_panel(p).counts == {"autosomal_recessive": 1, "x_linked": 1, "total": 2}
    with pytest.raises(PanelError, match="ACMG Tier 3"):
        check_acmg(load_panel(p))
    p.write_text(_panel_yaml(ok, {"autosomal_recessive": 2, "x_linked": 1, "total": 3}))
    with pytest.raises(PanelError, match="states"):
        load_panel(p)
    p.write_text(_panel_yaml([*ok, {"symbol": "GENEA", "table": 2, "inheritance": "AR"}]))
    with pytest.raises(PanelError, match="more than once"):
        load_panel(p)
    p.write_text(_panel_yaml([{"symbol": "GENEA", "table": 6, "inheritance": "AR"}]))
    with pytest.raises(PanelError, match="Tables 1-5 are AR"):
        load_panel(p)


def test_every_gene_must_resolve_in_the_genes_table_on_the_right_chromosome(tmp_path):
    p = tmp_path / "panel.yaml"
    p.write_text(_panel_yaml([{"symbol": "GENEA", "table": 1, "inheritance": "AR"},
                              {"symbol": "GENEX", "table": 6, "inheritance": "XL"},
                              {"symbol": "GONE", "table": 1, "inheritance": "AR"}]))  # fmt: skip
    con = duckdb.connect()
    con.execute("CREATE TABLE genes AS SELECT * FROM (VALUES ('GENEA', 'chr1', 'T1'), ('GENEX', 'chr7', 'T2')) "
                "t(symbol, chrom, canonical_transcript)")  # fmt: skip
    con.execute("CREATE TABLE cds AS SELECT * FROM (VALUES ('T1', 'chr1', 1, 10), ('T2', 'chr7', 1, 10)) "
                "t(transcript_id, chrom, start_pos, end_pos)")  # fmt: skip
    problems = check_against_genes(con, load_panel(p))
    assert problems == ["GENEX: XL but on chr7", "GONE: not in the genes table"]


# --------------------------------------------------------------------------- one gene, every status


def test_one_trusted_pathogenic_copy_in_a_recessive_gene_is_carrier():
    r = classify(g(), findings=[f()])
    assert (r["status"], r["pattern"], r["confidence"]) == ("carrier", "carrier", "solid")
    assert r["evidence"][0]["role"] == "carrier"


@pytest.mark.parametrize("pattern,zyg", [("biallelic", "hom"), ("two_variants_phase_unknown", "het"),
                                         ("two_variants_in_trans", "het"), ("dominant_or_recessive", "het"),
                                         ("dominant", "het")])
def test_an_affected_pattern_is_not_a_carrier_result_and_points_to_the_findings(pattern, zyg):
    r = classify(g(), findings=[f(tier="act" if pattern != "dominant_or_recessive" else "look", pattern=pattern, zygosity=zyg)])
    assert r["status"] == "see_findings" and r["pattern"] == pattern


def test_two_variants_on_the_same_copy_are_one_affected_copy():
    assert classify(g(), findings=[f(pattern="two_variants_in_cis")])["status"] == "carrier"


def test_a_low_quality_call_is_unclear_and_a_disputed_record_only_a_note():
    r = classify(g(), findings=[f(tier="check")])
    assert (r["status"], r["pattern"], r["confidence"]) == ("unclear", "low_quality_call", "hint")
    r = classify(g(), findings=[f(tier="review", sig="conflicting", pattern="conflicting")])
    assert r["status"] == "none_found" and r["evidence"][0]["role"] == "note"
    common = classify(g(), findings=[f(tier="review", sig="P", pattern="carrier", af_max=0.2)])
    assert common["evidence"] == []  # a common "pathogenic" record is not even a note
    risk = classify(g(), findings=[f(tier="info", sig="risk", pattern="risk")])
    assert risk["status"] == "none_found" and risk["evidence"] == []


def test_nothing_found_rests_on_coverage_and_never_on_too_little_of_it():
    r = classify(g())
    assert (r["status"], r["coverage_level"], r["confidence"]) == ("none_found", "good", "fairly")
    partial = classify(g(), cov={**GOOD, "cds_callable_share": 0.7})
    assert (partial["status"], partial["coverage_level"], partial["confidence"]) == ("none_found", "partial", "hint")
    few_sites = classify(g(), cov={**GOOD, "plp2_sites_assessable": 2})
    assert few_sites["coverage_level"] == "partial"
    poor = classify(g(), cov={**GOOD, "cds_callable_share": 0.3})
    assert (poor["status"], poor["pattern"]) == ("not_assessable", "low_coverage")
    nothing = classify(g(), cov={**GOOD, "has_callable": False, "cds_callable_share": None})
    assert (nothing["status"], nothing["pattern"]) == ("not_assessable", "no_callable")
    other_chrom = classify(g(), cov={**GOOD, "chrom_has_callable": False})
    assert (other_chrom["status"], other_chrom["pattern"]) == ("not_assessable", "no_data_on_chromosome")
    not_screened = classify(g(), findings_ran=False)
    assert (not_screened["status"], not_screened["pattern"]) == ("not_assessable", "screen_not_run")


def test_leads_are_notes_and_never_make_a_gene_carrier():
    lead = {"source": "candidates", "ref": "chr1:1050 C>T", "tier": "lead", "pattern": "carrier", "kind": "lof",
            "zygosity": "het"}  # fmt: skip
    r = classify(g(), leads=[lead])
    assert r["status"] == "none_found" and r["n_leads"] == 1 and r["evidence"][0]["role"] == "lead"


# --------------------------------------------------------------------------- X-linked genes follow the registered sex


def test_x_linked_genes_follow_the_registered_sex():
    xl = g("GENEX", "XL")
    woman = classify(xl, sex="female", findings=[f(gene="GENEX", chrom="chrX", tier="act", pattern="dominant")])
    assert (woman["status"], woman["pattern"], woman["copies"]) == ("carrier", "x_linked_carrier", 2)
    both = classify(xl, sex="female", findings=[f(gene="GENEX", chrom="chrX", tier="act", pattern="dominant", zygosity="hom")])
    assert both["status"] == "see_findings"
    man = classify(xl, sex="male", findings=[f(gene="GENEX", chrom="chrX", tier="act", pattern="dominant", zygosity="hemi")])
    assert (man["status"], man["pattern"], man["copies"]) == ("see_findings", "hemizygous", 1)
    unknown = classify(xl, sex=None, findings=[f(gene="GENEX", chrom="chrX", tier="act", pattern="dominant")])
    assert (unknown["status"], unknown["pattern"]) == ("unclear", "sex_unknown")
    quiet = classify(xl, sex=None)
    assert quiet["status"] == "none_found" and quiet["confidence"] == "hint" and "sex_unknown" in quiet["not_seen"]
    assert "one_x_copy" in classify(xl, sex="male")["reasons"]


# --------------------------------------------------------------------------- genes a read module answers


def _smn(**over) -> dict:
    return {"status": "called", "smn1_copies": 2, "smn2_copies": 2, "flags": [], "reasons": [], "g27134tg_copies": 0,
            "tool": "SMNCopyNumberCaller", "tool_version": "1.1.2", **over}  # fmt: skip


def test_smn1_takes_its_status_from_the_reads_and_never_from_the_vcf_alone():
    s = g("SMN1")
    assert classify(s, module="smn")["status"] == "not_assessable"  # module never ran
    assert classify(s, module="smn")["pattern"] == "module_not_run"
    assert classify(s, module="smn", row=_smn(smn1_copies=1))["status"] == "carrier"
    two = classify(s, module="smn", row=_smn())
    assert (two["status"], two["pattern"], two["confidence"]) == ("none_found", "smn1_two_or_more", "fairly")
    assert classify(s, module="smn", row=_smn(smn1_copies=0))["status"] == "see_findings"
    no_call = classify(s, module="smn", row=_smn(status="no_call", smn1_copies=None))
    assert (no_call["status"], no_call["pattern"]) == ("not_assessable", "module_no_call")
    # a small-variant call in SMN1 rests on reads that may belong to SMN2: unclear without the module
    vcf = f(gene="SMN1", chrom="chr5", pos=70_951_000)
    assert classify(s, module="smn", findings=[vcf])["status"] == "unclear"
    assert classify(s, module="smn", row=_smn(), findings=[vcf])["status"] == "none_found"  # the module decides


def _hba(gt="-α3.7/αα", genes=3, a0=0, plus=1, trip=0, **over) -> dict:
    return {"status": "called", "genotype": gt, "alpha_genes": genes, "alpha0_chromosomes": a0,
            "alpha_plus_chromosomes": plus, "triplication_chromosomes": trip, "reasons": [], "method": "genomemo hba",
            "method_version": "1", **over}  # fmt: skip


def test_both_alpha_globin_genes_take_the_cluster_result():
    for sym in ("HBA1", "HBA2"):
        gene = g(sym)
        assert classify(gene, module="hba", row=_hba())["status"] == "carrier"
        assert classify(gene, module="hba", row=_hba("--SEA/αα", 2, 1, 0))["status"] == "carrier"
        assert classify(gene, module="hba", row=_hba("--SEA/-α3.7", 1, 1, 1))["status"] == "see_findings"
        clear = classify(gene, module="hba", row=_hba("αα/αα", 4, 0, 0))
        assert (clear["status"], clear["pattern"]) == ("none_found", "no_deletion_found")
        assert "rare_deletions" in clear["not_seen"]
        assert classify(gene, module="hba")["status"] == "not_assessable"
    # a point variant read as one copy opposite a single-gene deletion: carrier, to be read with the deletion
    over = f(gene="HBA2", chrom="chr16", pos=173_000, pattern="over_alpha_plus_deletion", zygosity="hemi")
    r = classify(g("HBA2"), module="hba", row=_hba(), findings=[over])
    assert r["status"] == "carrier" and "read_together" in r["reasons"]
    over0 = f(gene="HBA2", chrom="chr16", pos=173_000, tier="act", pattern="over_alpha0_deletion", zygosity="hemi")
    assert classify(g("HBA2"), module="hba", row=_hba("--SEA/αα", 2, 1, 0), findings=[over0])["status"] == "see_findings"


def _gba1(gaucher="none_found", **over) -> dict:
    return {"status": "called", "gaucher": gaucher, "variants": [], "legacy_names": [], "variant_classes": [],
            "gbap1_variants": [], "flags": [], "reasons": [], "total_cn": 4, "cnv": "none", "tool": "Gauchian",
            "tool_version": "1.0.2", **over}  # fmt: skip


def test_gba1_takes_its_status_from_the_reads_and_a_vcf_call_in_exons_9_to_11_needs_them():
    gba = g("GBA1")
    carrier_row = _gba1("carrier", variants=["L483P"], legacy_names=["L444P"], variant_classes=["gaucher_pathogenic"])
    assert classify(gba, module="gba1", row=carrier_row)["status"] == "carrier"
    assert classify(gba, module="gba1", row=_gba1())["status"] == "none_found"
    assert classify(gba, module="gba1", row=_gba1("biallelic"))["status"] == "see_findings"
    assert classify(gba, module="gba1")["status"] == "not_assessable"
    in_paralog = f(gene="GBA1", chrom="chr1", pos=155_235_000)
    assert classify(gba, module="gba1", findings=[in_paralog])["status"] == "unclear"
    assert classify(gba, module="gba1", row=_gba1(), findings=[in_paralog])["evidence"][0]["role"] == "note"
    elsewhere = f(gene="GBA1", chrom="chr1", pos=155_238_000)
    assert classify(gba, module="gba1", row=_gba1(), findings=[elsewhere])["status"] == "carrier"


def _repeat(locus="FMR1", finding="none", **over) -> dict:
    base = {"locus": locus, "gene": locus, "status": "called", "finding": finding, "sizing": ["exact", "exact"],
            "repeats": [30, 31], "repeat_min": [30, 31], "repeat_max": [30, 31], "allele_class": ["normal", "normal"],
            "class_terms": ["normal", "normal"], "possible_classes": [["normal"], ["normal"]], "expanded_alleles": 0,
            "copies": 2, "inheritance": "XL" if locus == "FMR1" else "AR", "sensitive": locus == "FMR1",
            "reasons": [], "ranges": "", "tool": "ExpansionHunter", "tool_version": "5.0.0"}  # fmt: skip
    return {**base, **over}


def test_fmr1_is_sized_only_from_the_reads_and_its_row_is_sensitive():
    fmr1 = g("FMR1", "XL")
    clear = classify(fmr1, module="repeats", row=_repeat(), repeat_sized=True)
    assert (clear["status"], clear["sensitive"]) == ("none_found", True)
    unsized = _repeat(status="low_confidence", finding="uncertain_size", sizing=["exact", "at_least"],
                      allele_class=["normal", "uncertain_size"], repeat_min=[30, 50], repeat_max=[30, 64],
                      class_terms=["normal", "intermediate (gray zone) or premutation or full mutation"],
                      possible_classes=[["normal"], ["intermediate", "intermediate", "full"]], expanded_alleles=1)  # fmt: skip
    assert classify(fmr1, module="repeats", row=unsized)["status"] == "unclear"
    premutation = _repeat(status="low_confidence", finding="intermediate", allele_class=["normal", "intermediate"],
                          repeats=[30, 80], repeat_min=[30, 80], repeat_max=[30, 80], class_terms=["normal", "premutation"],
                          possible_classes=[["normal"], ["intermediate"]], expanded_alleles=1)  # fmt: skip
    assert classify(fmr1, sex="female", module="repeats", row=premutation)["pattern"] == "premutation"
    assert classify(fmr1, sex="female", module="repeats", row=premutation)["status"] == "carrier"
    man = classify(fmr1, sex="male", module="repeats", row={**premutation, "copies": 1, "sizing": ["exact"],
                                                            "repeats": [80], "repeat_min": [80], "repeat_max": [80],
                                                            "allele_class": ["intermediate"], "class_terms": ["premutation"],
                                                            "possible_classes": [["intermediate"]]})  # fmt: skip
    assert man["status"] == "see_findings"
    not_run = classify(fmr1, module="repeats", repeat_sized=True)
    assert (not_run["status"], not_run["sensitive"]) == ("not_assessable", False)  # nothing to give away
    assert "repeat_expansion" in not_run["not_seen"]


def test_fxn_one_expanded_allele_is_carrier_two_are_not():
    fxn = g("FXN")
    one = _repeat("FXN", "full", allele_class=["normal", "full"], class_terms=["normal", "full"], repeats=[9, 300],
                  repeat_min=[9, 300], repeat_max=[9, 300], expanded_alleles=1, sizing=["exact", "exact"])  # fmt: skip
    assert classify(fxn, module="repeats", row=one)["status"] == "carrier"
    two = {**one, "allele_class": ["full", "full"], "class_terms": ["full", "full"], "expanded_alleles": 2}
    assert classify(fxn, module="repeats", row=two)["status"] == "see_findings"
    # an expanded allele beside a pathogenic small variant: phase unknown, not carrier
    mixed = classify(fxn, module="repeats", row=one, findings=[f(gene="FXN", chrom="chr9", pos=69_037_000)])
    assert (mixed["status"], mixed["pattern"]) == ("see_findings", "repeat_and_small_variant")


AFF2_RANGES = ("normal <=30 (normal); intermediate 31-60 (intermediate (grey zone)); intermediate 61-200 (premutation); "
               "full >=201 (full mutation)")


def _aff2(**over) -> dict:
    """An AFF2 row shaped like the real catalogue's (two intermediate ranges: grey zone, premutation); sizes made up."""
    return _repeat("AFF2", **{"inheritance": "XL", "sensitive": False, "repeats": [15, 18], "repeat_min": [15, 18],
                              "repeat_max": [15, 18], "ranges": AFF2_RANGES, **over})  # fmt: skip


AFF2_PRE = {"status": "low_confidence", "finding": "intermediate", "allele_class": ["normal", "intermediate"],
            "repeats": [15, 70], "repeat_min": [15, 70], "repeat_max": [15, 70], "class_terms": ["normal", "premutation"],
            "possible_classes": [["normal"], ["intermediate"]], "expanded_alleles": 1,
            "reasons": ["expansion_not_validated"]}  # fmt: skip
AFF2_MAN = {"copies": 1, "sizing": ["exact"], "repeats": [70], "repeat_min": [70], "repeat_max": [70],
            "allele_class": ["intermediate"], "class_terms": ["premutation"], "possible_classes": [["intermediate"]]}


def test_aff2_reads_the_fraxe_repeat_like_fmr1_but_is_not_sensitive():
    aff2 = g("AFF2", "XL")
    clear = classify(aff2, module="repeats", row=_aff2(), repeat_sized=True)
    assert (clear["status"], clear["pattern"], clear["sensitive"]) == ("none_found", "no_expansion_seen", False)
    assert "repeat_sizing" in clear["not_seen"] and "repeat_not_assessed" not in clear["not_seen"]
    man_clear = classify(aff2, sex="male", module="repeats", row=_aff2(copies=1, sizing=["exact"], repeats=[15],
                                                                     repeat_min=[15], repeat_max=[15]))  # fmt: skip
    assert man_clear["status"] == "none_found" and "one_x_copy" in man_clear["reasons"]
    # a sized premutation (61-200): a woman's is carrier status, a man's one X copy is not
    woman = classify(aff2, module="repeats", row=_aff2(**AFF2_PRE))
    assert (woman["status"], woman["pattern"], woman["basis"], woman["sensitive"]) == ("carrier", "premutation", "repeats", False)
    man = classify(aff2, sex="male", module="repeats", row=_aff2(**{**AFF2_PRE, **AFF2_MAN}))
    assert (man["status"], man["pattern"]) == ("see_findings", "hemizygous")
    # the grey zone (31-60) is information, never carrier status
    grey = classify(aff2, module="repeats", row=_aff2(**{**AFF2_PRE, "repeats": [15, 35], "repeat_min": [15, 35],
                                                          "repeat_max": [15, 35], "class_terms": ["normal", "intermediate (grey zone)"]}))  # fmt: skip
    assert (grey["status"], grey["pattern"]) == ("none_found", "intermediate_allele")
    # an allele longer than the reads may be anything from the grey zone up: unclear
    unsized = _aff2(status="low_confidence", finding="uncertain_size", sizing=["exact", "at_least"],
                    allele_class=["normal", "uncertain_size"], repeats=[15, None], repeat_min=[15, 40], repeat_max=[15, 52],
                    class_terms=["normal", "intermediate (grey zone) or premutation or full mutation"],
                    possible_classes=[["normal"], ["intermediate", "full"]], expanded_alleles=1)  # fmt: skip
    assert classify(aff2, module="repeats", row=unsized)["status"] == "unclear"


def test_aff2_small_variants_still_count_and_without_the_repeat_step_the_gene_is_never_a_negative():
    aff2 = g("AFF2", "XL")
    small = f(gene="AFF2", chrom="chrX", pos=148_700_000, tier="act", pattern="dominant")
    vcf = classify(aff2, module="repeats", row=_aff2(), findings=[small], repeat_sized=True)
    assert (vcf["status"], vcf["pattern"], vcf["basis"]) == ("carrier", "x_linked_carrier", "findings")
    # a premutation and a pathogenic small variant on a woman's two X chromosomes or one: phase unknown
    both = classify(aff2, module="repeats", row=_aff2(**AFF2_PRE), findings=[small])
    assert (both["status"], both["pattern"]) == ("see_findings", "repeat_and_small_variant")
    assert "phase_unknown" in both["reasons"]
    # `reads repeats` not run: the repeat is not assessed and the gene is not_assessable, as for FXN ...
    not_run = classify(aff2, module="repeats", repeat_sized=True)
    assert (not_run["status"], not_run["pattern"]) == ("not_assessable", "module_not_run")
    assert "repeat_expansion" in not_run["not_seen"] and not_run["confidence"] == "unknown"
    # ... while a result from the VCF still stands
    assert classify(aff2, module="repeats", findings=[small], repeat_sized=True)["status"] == "carrier"
    # a `repeats` run made before AFF2 was in the catalogue: run it again, never "not run" alone
    from genomemo.carrier_plain import gene_note

    stale = classify(aff2, module="repeats", repeat_sized=True, locus_not_in_run=True)
    assert stale["status"] == "not_assessable" and "locus_not_in_run" in stale["reasons"]
    assert "重新运行" in gene_note(stale, "uv run genomemo carrier run F1")
    assert "还没有运行" in gene_note(not_run, "uv run genomemo carrier run F1")


def test_cyp21a2_has_no_caller_and_a_call_there_is_unclear():
    cyp = g("CYP21A2")
    r = classify(cyp)
    assert (r["status"], r["pattern"]) == ("not_assessable", "no_caller")
    call = classify(cyp, findings=[f(gene="CYP21A2", chrom="chr6", pos=32_039_000)])
    assert (call["status"], call["pattern"]) == ("unclear", "near_identical_copy_call")
    assert "near_identical_copy" in r["not_seen"]


def test_dmd_says_what_the_small_variant_data_cannot_see_and_what_the_sv_files_add():
    plain = classify(g("DMD", "XL"), sex="female")
    assert "exon_cnv_dmd" in plain["not_seen"] and "copy_number" in plain["not_seen"]
    with_sv = classify(g("DMD", "XL"), sex="female", sv_state="ok")
    assert "copy_number_partly" in with_sv["not_seen"] and "copy_number" not in with_sv["not_seen"]
    assert "repeat_not_assessed" in classify(g("GENEX", "XL"), repeat_skipped=True)["not_seen"]


# --------------------------------------------------------------------------- end to end on a small lake

SAMPLES = """\
[F1]
sex = "female"
vcf = "raw/F1.vcf.gz"
callable_bed = "raw/F1.bed"

[M1]
sex = "male"
vcf = "raw/M1.vcf.gz"
callable_bed = "raw/M1.bed"

[U1]
vcf = "raw/U1.vcf.gz"
callable_bed = "raw/U1.bed"

[N1]
sex = "female"
vcf = "raw/N1.vcf.gz"
"""
GENES = [("GENEA", "chr1", 1000, "AR", 1), ("GENEB", "chr2", 1000, "AR", 1), ("GENEX", "chrX", 5_000_000, "XL", 6),
         ("SMN1", "chr5", 70_951_000, "AR", 5), ("CYP21A2", "chr6", 32_039_000, "AR", 2),
         ("FMR1", "chrX", 147_912_000, "XL", 6), ("AFF2", "chrX", 148_500_000, "XL", 6)]  # fmt: skip


def _write(con, lake: Path, table: str, sql: str, per_sample: bool = False) -> None:
    target = lake / table
    if per_sample:
        con.execute(f"COPY ({sql}) TO '{target}' (FORMAT parquet, PARTITION_BY (sample))")
    else:
        target.mkdir(parents=True)
        con.execute(f"COPY ({sql}) TO '{target / 'part.parquet'}' (FORMAT parquet)")


def _values(rows: list[tuple]) -> str:
    return ", ".join("(" + ", ".join("NULL" if v is None else repr(v) if not isinstance(v, bool) else str(v).lower()
                                     for v in r) + ")" for r in rows)


@pytest.fixture
def lake(tmp_path, monkeypatch):
    root = tmp_path / "data"
    lake = root / "lake"
    lake.mkdir(parents=True)
    for mod in (config, db):
        if hasattr(mod, "LAKE"):
            monkeypatch.setattr(mod, "LAKE", lake)
        monkeypatch.setattr(mod, "TMP", root / "tmp")
    monkeypatch.setattr(config, "DATA", root)
    monkeypatch.setattr(config, "SAMPLES_TOML", root / "samples.toml")
    monkeypatch.setattr(db, "META_DIR", lake / "_meta")
    (root / "samples.toml").write_text(SAMPLES)
    panel = tmp_path / "panel.yaml"
    panel.write_text(_panel_yaml([{"symbol": s, "table": t, "inheritance": i} for s, _, _, i, t in GENES]))
    monkeypatch.setattr(carrier, "PANEL_PATH", panel)
    con = duckdb.connect()
    _write(con, lake, "genes", "SELECT * FROM (VALUES " + _values(
        [(s, c, f"T{s}", p, p + 99) for s, c, p, _, _ in GENES]) + ") t(symbol, chrom, canonical_transcript, start_pos, end_pos)")
    _write(con, lake, "cds", "SELECT * FROM (VALUES " + _values(
        [(f"T{s}", c, p, p + 99) for s, c, p, _, _ in GENES]) + ") t(transcript_id, chrom, start_pos, end_pos)")
    _write(con, lake, "clinvar", "SELECT * FROM (VALUES " + _values(
        [(s, c, p + 10, "A", "G", True, 2) for s, c, p, _, _ in GENES]) + ") t(gene, chrom, pos, ref, alt, is_plp, stars)")
    callable_rows = [(s, c, 1, 200_000_000) for s in ("F1", "M1", "U1") for c in ("chr1", "chr2", "chr5", "chr6", "chrX")]
    _write(con, lake, "callable", "SELECT * FROM (VALUES " + _values(callable_rows) + ") t(sample, chrom, start_pos, end_pos)",
           per_sample=True)
    calls = [("F1", "chr1", 1010, "A", "G", "het", "0/1"), ("F1", "chrX", 5_000_010, "A", "G", "het", "0/1"),
             ("M1", "chrX", 5_000_010, "A", "G", "hemi", "1"), ("U1", "chrX", 5_000_010, "A", "G", "het", "0/1"),
             ("N1", "chr1", 1010, "A", "G", "het", "0/1")]  # fmt: skip
    _write(con, lake, "calls", "SELECT *, 'PASS' AS filter, 99 AS gq, 30 AS dp, true AS in_callable, 1 AS dosage, "
           "false AS phased, 0.5 AS vaf, NULL::BIGINT AS ps FROM (VALUES "
           + _values(calls) + ") t(sample, chrom, pos, ref, alt, zygosity, gt)", per_sample=True)
    fnd = [("F1", "GENEA", "chr1", 1010, "het", "carrier", "carrier"), ("F1", "GENEX", "chrX", 5_000_010, "het", "act", "dominant"),
           ("M1", "GENEX", "chrX", 5_000_010, "hemi", "act", "dominant"), ("U1", "GENEX", "chrX", 5_000_010, "het", "act", "dominant"),
           ("N1", "GENEA", "chr1", 1010, "het", "carrier", "carrier")]
    _write(con, lake, "findings", "SELECT *, 'A' AS ref, 'G' AS alt, 'P' AS sig, 2 AS stars, 'Synthetic disease' AS conditions, "
           "true AS trusted_call, 1 AS n_plp_in_gene, 0.0001 AS af_max, NULL::VARCHAR AS rsid, ['x'] AS reasons FROM (VALUES "
           + _values(fnd) + ") t(sample, gene, chrom, pos, zygosity, tier, pattern)", per_sample=True)
    _write(con, lake, "smn", "SELECT 'M1' AS sample, 'called' AS status, 1 AS smn1_copies, 2 AS smn2_copies, "
           "[]::VARCHAR[] AS flags, []::VARCHAR[] AS reasons, 0 AS g27134tg_copies", per_sample=True)
    r = _repeat()
    _write(con, lake, "repeats", "SELECT 'F1' AS sample, 'FMR1' AS locus, 'FMR1' AS gene, 'called' AS status, 'none' AS finding, "
           "['exact', 'exact'] AS sizing, [30, 31] AS repeats, [30, 31] AS repeat_min, [30, 31] AS repeat_max, "
           "['normal', 'normal'] AS allele_class, ['normal', 'normal'] AS class_terms, 0 AS expanded_alleles, 2 AS copies, "
           "'XL' AS inheritance, true AS sensitive, []::VARCHAR[] AS reasons", per_sample=True)  # fmt: skip
    assert r["sensitive"]
    con.close()
    meta = lake / "_meta"
    meta.mkdir()
    for s in ("F1", "M1", "U1", "N1"):
        (meta / f"findings_{s}.json").write_text(json.dumps({"name": f"findings_{s}", "kind": "analysis", "version": "t",
                                                             "details": {}}))  # fmt: skip
    return root


def _run(sample: str) -> dict:
    return {r["gene"]: r for r in _stored(sample)}


def _stored(sample: str) -> list[dict]:
    carrier.run_carrier(sample, panel=load_panel())
    got = carrier.stored(db.connect(), sample)
    assert got is not None
    return got[0]


def test_a_run_writes_one_row_per_gene_and_records_itself(lake):
    rows = _run("F1")
    assert set(rows) == {s for s, *_ in GENES}
    assert {k: v["status"] for k, v in rows.items()} == {
        "GENEA": "carrier", "GENEB": "none_found", "GENEX": "carrier", "SMN1": "not_assessable",
        "CYP21A2": "not_assessable", "FMR1": "none_found", "AFF2": "not_assessable"}
    # `repeats` ran for F1, but its rows hold no AFF2 locus (a run made before AFF2 was in the catalogue)
    assert rows["AFF2"]["pattern"] == "module_not_run" and "locus_not_in_run" in rows["AFF2"]["reasons"]
    assert rows["FMR1"]["sensitive"] and not rows["GENEA"]["sensitive"]
    assert rows["GENEA"]["plp2_sites"] == 1 and rows["GENEA"]["plp2_sites_assessable"] == 1
    assert rows["GENEB"]["cds_callable_share"] == 1.0
    con = db.connect()
    details = json.loads(con.execute("SELECT details FROM sources WHERE name = 'carrier_screen_F1'").fetchone()[0])
    assert details["by_status"]["none_found"] == 1  # GENEB; the sensitive FMR1 row is never counted
    assert details["n_sensitive"] == 1


def test_a_man_and_a_sample_without_a_registered_sex(lake):
    m = _run("M1")
    assert (m["GENEX"]["status"], m["GENEX"]["pattern"]) == ("see_findings", "hemizygous")
    assert m["SMN1"]["status"] == "carrier"
    assert m["FMR1"]["status"] == "not_assessable" and not m["FMR1"]["sensitive"]
    assert m["AFF2"]["pattern"] == "module_not_run" and "locus_not_in_run" not in m["AFF2"]["reasons"]
    genes = {x["gene"]: x for x in carrier.view(db.connect(), "M1")["genes"]}
    assert genes["GENEX"]["link"]["to"] == "/findings#tier-act"  # worded there, not here
    assert genes["SMN1"]["link"] is None and genes["GENEA"]["link"] is None
    u = _run("U1")
    assert (u["GENEX"]["status"], u["GENEX"]["pattern"]) == ("unclear", "sex_unknown")
    assert u["FMR1"]["status"] == "not_assessable"


def test_a_sample_without_callable_regions_is_never_nothing_found(lake):
    n = _run("N1")
    assert n["GENEA"]["status"] == "carrier"  # a direct call still counts
    assert n["GENEB"]["status"] == "not_assessable" and n["GENEB"]["pattern"] == "no_callable"


def test_the_view_hides_nothing_it_counts_and_counts_nothing_it_hides(lake):
    _run("F1")
    v = carrier.view(db.connect(), "F1")
    assert v["available"] and v["summary"]["counts"]["none_found"] == 1 and v["summary"]["hidden_genes"] == ["FMR1"]
    assert "默认隐藏" in v["summary"]["hidden_note"]
    assert v["off_list_note"] is None  # every carrier row of the screen is in a listed gene
    fmr1 = next(x for x in v["genes"] if x["gene"] == "FMR1")
    assert fmr1["sensitive"]
    ids = [c["id"] for c in v["cards"]]
    assert ids == ["carrier:findings:chr1:1010 A>G", "carrier:findings:chrX:5000010 A>G"]
    xl = v["cards"][1]
    assert "儿子" in xl["what"] and "临床发现" in xl["what"] and xl["section"] == "carrier"
    text = json.dumps(v, ensure_ascii=False)
    assert "不是临床的携带者筛查" in text and "不能排除" in text
    assert "帕金森" not in text
    smn1 = next(x for x in v["genes"] if x["gene"] == "SMN1")
    assert "genomemo reads smn F1" in smn1["note"] and "不是“没有”" in smn1["note"]


def test_the_papers_carrier_frequency_is_worded_as_one_in_n_and_stays_the_papers():
    from genomemo.carrier_plain import _paper_frequency

    text = _paper_frequency({"value": "0.119837", "kind": "max_gnomad"})
    assert "约每 8 人中 1 人" in text and "0.119837" in text and "不一定是东亚人" in text
    assert _paper_frequency({"value": "1/32", "kind": "published", "population": "AJ"}) == "1/32（德系犹太人）"
    assert _paper_frequency({"value": "U", "kind": "published"}) == "论文没有给出美国一般人群的数字"
    assert _paper_frequency(None) is None  # Table 6 gives no frequency


def test_a_sample_the_step_never_ran_for_says_so_with_the_command(lake):
    v = carrier.view(db.connect(), "M1")
    assert v == {"sample": "M1", "available": False, "command": "uv run genomemo carrier run M1"}


def test_the_tool_withholds_fmr1_unless_it_is_asked_for_by_name(lake, monkeypatch):
    monkeypatch.delenv("GENOMEMO_DEFAULT_SAMPLE", raising=False)
    out = tools.call_tool("carrier_screening", {"sample": "F1"})
    assert out["available"] is False and "not a result" in out["reason"]
    _run("F1")
    out = tools.call_tool("carrier_screening", {"sample": "F1"})
    fmr1 = next(r for r in out["rows"] if r["gene"] == "FMR1")
    assert fmr1["status"] == "withheld_sensitive" and "FMR1" not in out.get("none_found_compact", {})
    assert out["counts_by_status"]["none_found"] == 1
    asked = tools.call_tool("carrier_screening", {"sample": "F1", "gene": "FMR1"})
    assert asked["rows"][0]["status"] == "none_found"
    # a status filter must not show the withheld row only where its status matches: that would give the result away
    for status in carrier.STATUSES:
        got = tools.call_tool("carrier_screening", {"sample": "F1", "status": status})
        assert all(r["gene"] != "FMR1" for r in got["rows"]) and "FMR1" not in got.get("none_found_compact", {})
        assert any("FMR1" in n and "withheld" in n for n in got["notes"])
    # INSTRUCTIONS has no room left (4,096 characters with the default-sample line): the tool's description carries it
    assert "am I a carrier" in tools.TOOLS["carrier_screening"].description


def test_the_pipeline_runs_the_carrier_screen_after_everything_it_reads(tmp_path, monkeypatch):
    if "carrier" not in cli.MOUNTED or "candidates" not in cli.MOUNTED:
        pytest.skip("modules not mounted")
    sample = config.Sample(id="S1", label="S1", sex=None, role=None, vcf=tmp_path / "s.vcf.gz", callable_bed=None,
                           mother=None, father=None, notes=None, cram=tmp_path / "s.cram", sv_vcf=tmp_path / "s.sv.vcf.gz")  # fmt: skip
    monkeypatch.setattr(cli, "get_sample", lambda _id: sample)
    monkeypatch.setattr(cli, "_read_callers", lambda _id: [("SMN1", ["reads", "smn", "S1"])])
    ran: list[str] = []
    monkeypatch.setattr(cli, "_run_steps", lambda steps: ran.extend(" ".join(args) for _, args in steps))
    monkeypatch.setattr("genomemo.reads.callable.built_bed", lambda _id: tmp_path / "exists")
    (tmp_path / "exists").write_text("")
    cli.pipeline("S1", skip_shared=True)
    i = ran.index("carrier run S1")
    assert max(ran.index("screen -s S1"), ran.index("reads smn S1"), ran.index("candidates run S1"),
               ran.index("candidates sv S1")) < i


# --------------------------------------------------------------------------- two languages


def _strings(x):
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield from _strings(k)
            yield from _strings(v)
    elif isinstance(x, list | tuple):
        for v in x:
            yield from _strings(v)


def _chinese(x) -> list[str]:
    from genomemo.i18n import has_cjk

    return [s for s in _strings(x) if has_cjk(s)]


def _english_panel(panel_path: Path, genes: list[str], extra: str = "") -> None:
    (panel_path.parent / "en").mkdir(exist_ok=True)
    body = "\n".join(f"  - {{symbol: {s}, condition_zh: \"{s} disease (English)\"}}" for s in genes)
    (panel_path.parent / "en" / panel_path.name).write_text(f"genes:\n{body}\n{extra}")


def test_the_carrier_panel_in_english(tmp_path):
    from genomemo.i18n import use_lang

    p = tmp_path / "panel.yaml"
    p.write_text(_panel_yaml([{"symbol": "GENEA", "table": 1, "inheritance": "AR"},
                              {"symbol": "GENEX", "table": 6, "inheritance": "XL"}]))  # fmt: skip
    assert load_panel(p, lang="en").by_symbol()["GENEA"].condition_zh == "合成GENEA"  # no English file: Chinese
    _english_panel(p, ["GENEX"])  # GENEA has no English name yet: its Chinese one stands
    en = load_panel(p, lang="en").by_symbol()
    assert en["GENEX"].condition_zh == "GENEX disease (English)" and en["GENEA"].condition_zh == "合成GENEA"
    assert en["GENEX"].inheritance == "XL" and en["GENEX"].conditions == ("Synthetic GENEX",)
    assert load_panel(p, lang="zh").by_symbol()["GENEX"].condition_zh == "合成GENEX"
    with use_lang("en"):  # the default follows the request, read afresh each time
        assert load_panel(p).by_symbol()["GENEX"].condition_zh == "GENEX disease (English)"
    assert load_panel(p).by_symbol()["GENEX"].condition_zh == "合成GENEX"
    # the English file may change the words only
    (p.parent / "en" / p.name).write_text("genes:\n  - {symbol: GENEX, condition_zh: X, inheritance: AR, table: 1}\n")
    assert load_panel(p, lang="en").by_symbol()["GENEX"].inheritance == "XL"
    _english_panel(p, ["GENEX", "GENEZ"])
    with pytest.raises(PanelError, match=r"\[GENEZ\]: not in the Chinese file"):
        load_panel(p, lang="en")
    _english_panel(p, ["GENEX"], extra="schema: 2\nnotes: x\n")
    with pytest.raises(PanelError, match="notes: not in the Chinese file"):
        load_panel(p, lang="en")
    assert load_panel(p, lang="zh").counts["total"] == 2  # Chinese readers are not affected


def test_shipped_english_carrier_panel_is_complete():
    from genomemo.i18n import panel_problems

    assert panel_problems(carrier.PANEL_PATH) == []


def test_the_run_stores_the_chinese_name_whatever_the_language(lake, monkeypatch):
    from genomemo.i18n import use_lang

    _english_panel(carrier.PANEL_PATH, [s for s, *_ in GENES])
    monkeypatch.setattr(carrier, "check_acmg", lambda panel: None)  # the test list is not the ACMG one
    monkeypatch.setenv("GENOMEMO_LANG", "en")
    with use_lang("en"):
        carrier.run_carrier("F1")  # the default panel: read in Chinese
    rows = {r["gene"]: r for r in carrier.stored(db.connect(), "F1")[0]}
    assert rows["GENEA"]["condition_zh"] == "合成GENEA"


def _view(sample: str, lang: str | None) -> dict:
    from genomemo.i18n import use_lang

    if lang is None:
        return carrier.view(db.connect(), sample)
    with use_lang(lang):
        return carrier.view(db.connect(), sample)


def test_chinese_view_is_the_same_with_and_without_a_language_set(lake, monkeypatch):
    monkeypatch.delenv("GENOMEMO_LANG", raising=False)
    _english_panel(carrier.PANEL_PATH, [s for s, *_ in GENES])  # an English file changes nothing in Chinese
    for s in ("F1", "M1", "U1", "N1"):
        carrier.run_carrier(s, panel=load_panel(lang="zh"))
        plain = _view(s, None)
        assert plain == _view(s, "zh")
        assert next(x for x in plain["genes"] if x["gene"] == "GENEA")["condition_zh"] == "合成GENEA"


def test_english_view_has_no_chinese(lake):
    _english_panel(carrier.PANEL_PATH, [s for s, *_ in GENES])
    for s in ("F1", "M1", "U1", "N1"):
        carrier.run_carrier(s, panel=load_panel(lang="zh"))
        v = _view(s, "en")
        # the cards' variant and read-module wording is report.py's own (translated there); the rest is this module's
        mine = {k: x for k, x in v.items() if k != "cards"}
        assert _chinese(mine) == [], (s, _chinese(mine)[:3])
        genes = {x["gene"]: x for x in v["genes"]}
        assert genes["GENEA"]["condition_zh"] == "GENEA disease (English)"
        for c in v["cards"]:  # the fields this module writes itself
            own = ("title", "sure", "todo") if c["kind"] == "carrier_unclear" else (
                ("title", "what", "todo") if c["id"].endswith("chrX:5000010 A>G") and s == "F1" else ())
            assert _chinese({k: c[k] for k in own}) == [], c["id"]


def test_without_an_english_name_the_paper_name_is_used(lake):
    carrier.run_carrier("F1", panel=load_panel(lang="zh"))  # no English file beside the test panel
    genes = {x["gene"]: x for x in _view("F1", "en")["genes"]}
    assert genes["GENEA"]["condition_zh"] == "Synthetic GENEA"


def test_every_gene_note_and_sentence_in_english_has_no_chinese():
    import itertools

    from genomemo import carrier_plain as cp
    from genomemo.i18n import use_lang

    statuses = ["carrier", "see_findings", "unclear", "none_found", "not_assessable"]
    patterns = ["x_linked_carrier", "carrier", "hemizygous", "two_variants_phase_unknown", "dominant_or_recessive",
                "dominant", "repeat_and_small_variant", "biallelic", "low_quality_call", "near_identical_copy_call",
                "sex_unknown", "unsized_allele", "other", "smn1_two_or_more", "no_deletion_found", "gba1_none_found",
                "no_expansion_seen", "intermediate_allele", "nothing_found", "module_not_run", "module_no_call",
                "no_caller", "no_callable", "no_data_on_chromosome", "low_coverage", "screen_not_run", None]  # fmt: skip
    rows = [{"gene": "GENEA", "status": st, "pattern": pat, "basis": basis, "coverage_level": level,
             "reasons": reasons, "module": "smn" if basis == "smn" else None, "cds_callable_share": 0.37,
             "inheritance": "AR", "condition_zh": "Synthetic disease", "not_seen": list(cp.NOT_SEEN_ZH),
             "evidence": [{"role": "lead", "source": "candidates", "ref": "r", "tier": "lead"},
                          {"role": "note", "source": "findings", "ref": "r2", "pattern": "review"}]}
            for st, pat, basis, level, reasons in itertools.product(
                statuses, patterns, [None, "smn", "findings", "repeats"], [None, "good", "partial"],
                [[], ["small_variants_not_assessed"], ["sex_unknown"], ["near_identical_copy:GENEB"]])]  # fmt: skip
    pf = [None, {}, {"value": "U"}, {"value": "0.119837", "kind": "max_gnomad"}, {"value": "1/32", "kind": "published",
          "population": "AJ"}, {"value": "1/32", "kind": "published", "population": "SEA and others"}]  # fmt: skip
    counted = [{"gene": f"G{i}", "status": s, "sensitive": i in (3, 8)} for i, s in enumerate(statuses * 2)]
    with use_lang("en"):
        out = {"notes": [cp.gene_note(r, "uv run genomemo carrier run S1") for r in rows],
               "rows": cp.gene_rows(rows, "uv run genomemo carrier run S1", {"GENEA": pf[3]}),
               "freq": [cp._paper_frequency(x) for x in pf], "summary": cp.summary(counted),
               "one": cp.summary([{"gene": "A", "status": "carrier"}, {"gene": "FMR1", "status": "none_found", "sensitive": True}]),
               "line": [cp.report_line(counted), cp.report_line(counted, ["ZZZ"]), cp.report_line(counted, ["ZZZ", "YYY"])],
               "xl": cp._xl_carrier({"id": "x", "caveats": []}, "GENEX", "Fabry disease"),
               "unclear": cp._unclear_card(rows[0] | {"status": "unclear"}, "uv run genomemo carrier run S1")}  # fmt: skip
    assert _chinese(out) == []
    assert out["one"]["sentence"].startswith("1 gene in which you were found to be a carrier")
    assert "Fabry disease" in out["xl"]["title"] and "Fabry disease" in out["xl"]["what"]
