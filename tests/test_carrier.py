"""Carrier screening gene by gene (genomemo.carrier, genomemo.carrier_plain) on synthetic data only.

Every gene, position and genotype here is made up. The list itself (panels/carrier_screening.yaml) is
sample-independent and is checked as it is.
"""

from __future__ import annotations

import json
import re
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
    # the screen now sets such a call aside (tier check): the reading is the same, and it is not "low quality"
    set_aside = f(gene="GBA1", chrom="chr1", pos=155_235_000, tier="check")
    alone = classify(gba, module="gba1", findings=[set_aside])
    assert (alone["status"], alone["pattern"]) == ("unclear", "near_identical_copy_call")
    with_reads = classify(gba, module="gba1", row=_gba1(), findings=[set_aside])
    assert with_reads["status"] == "none_found" and with_reads["evidence"][0]["role"] == "note"
    # a call set aside outside the stretch is set aside for its quality
    poor = classify(gba, module="gba1", row=_gba1(), findings=[f(gene="GBA1", chrom="chr1", pos=155_238_000, tier="check")])
    assert (poor["status"], poor["pattern"]) == ("unclear", "low_quality_call")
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


def _note(row: dict) -> str:
    from genomemo.carrier_plain import gene_note

    return gene_note(row, "uv run genomemo carrier run F1")


def _cyp21(**over) -> dict:
    return {"status": "called", "finding": "none_seen", "reasons": [], "flags": [], "copies": 4, "gene_like_copies": 2,
            "variants": [], "legacy_names": [], "variant_classes": [], "method": "genomemo cyp21a2", **over}  # fmt: skip


def test_cyp21a2_is_read_by_its_module_and_a_vcf_call_there_stays_unclear():
    cyp = g("CYP21A2")
    assert carrier.MODULE_OF["CYP21A2"] == "cyp21a2" and not carrier.NO_CALLER
    r = classify(cyp, module="cyp21a2")  # the step never ran
    assert (r["status"], r["pattern"]) == ("not_assessable", "module_not_run")
    assert "near_identical_copy" in r["not_seen"] and "cyp21a2_limits" not in r["not_seen"]
    assert "genomemo reads cyp21a2" in _note(r)
    # a VCF call in the gene may rest on the pseudogene's reads: unclear whether or not the module ran, and
    # whether the row is as an older screen wrote it (tier carrier) or as the screen now sets it aside (tier check)
    for tier in ("carrier", "check"):
        vcf = f(gene="CYP21A2", chrom="chr6", pos=32_039_000, tier=tier)
        for row in (None, _cyp21()):
            call = classify(cyp, module="cyp21a2", row=row, findings=[vcf])
            assert (call["status"], call["pattern"]) == ("unclear", "near_identical_copy_call")


def test_cyp21a2_nothing_seen_is_never_more_than_fairly_certain_and_says_what_it_cannot_see():
    cyp = g("CYP21A2")
    clear = classify(cyp, module="cyp21a2", row=_cyp21())
    assert (clear["status"], clear["pattern"], clear["confidence"]) == ("none_found", "cyp21a2_none_seen", "fairly")
    assert "cyp21a2_limits" in clear["not_seen"] and "copy_number" not in clear["not_seen"]
    weak = classify(cyp, module="cyp21a2", row=_cyp21(status="low_confidence", reasons=["weak_dip"]))
    assert (weak["status"], weak["confidence"]) == ("none_found", "hint")
    assert "不等于不是携带者" in _note(clear)


def test_a_cyp21a2_carrier_pattern_is_a_lead_and_never_a_carrier_result():
    cyp = g("CYP21A2")
    one = classify(cyp, module="cyp21a2", row=_cyp21(finding="carrier_pattern", variants=["c.518T>A"],
                                                     legacy_names=["I172N"], variant_classes=["classic"]))  # fmt: skip
    assert (one["status"], one["pattern"], one["confidence"], one["basis"]) == (
        "unclear", "cyp21a2_carrier_pattern", "hint", "cyp21a2")
    assert "may_affect_person" not in one["reasons"]
    assert "只能给线索" in _note(one)
    both = classify(cyp, module="cyp21a2", row=_cyp21(status="low_confidence", finding="no_intact_copy_pattern",
                                                      reasons=["no_intact_copy_pattern"], variants=["c.844G>T"],
                                                      legacy_names=["V281L"], variant_classes=["non_classic"]))  # fmt: skip
    assert (both["status"], both["pattern"], both["confidence"]) == ("unclear", "cyp21a2_no_intact_copy", "hint")
    assert both["reasons"].count("may_affect_person") == 1
    # beside a VCF call the module's own reading names the row
    vcf = f(gene="CYP21A2", chrom="chr6", pos=32_039_000)
    assert classify(cyp, module="cyp21a2", row=_cyp21(finding="carrier_pattern"), findings=[vcf])["pattern"] == (
        "cyp21a2_carrier_pattern")


def test_cyp21a2_cannot_tell_and_no_call_are_no_verdict():
    cyp = g("CYP21A2")
    ct = classify(cyp, module="cyp21a2", row=_cyp21(status="low_confidence", finding="cannot_tell",
                                                    reasons=["variant_unplaced"]))  # fmt: skip
    assert (ct["status"], ct["pattern"], ct["confidence"]) == ("not_assessable", "module_cannot_tell", "unknown")
    assert "module_cannot_tell:cyp21a2" in ct["reasons"]
    note = _note(ct)
    assert "既不是“携带者”，也不是“没有”" in note
    nc = classify(cyp, module="cyp21a2", row=_cyp21(status="no_call", finding=None, copies=None, gene_like_copies=None,
                                                    reasons=["flank_depth_low"]))  # fmt: skip
    assert (nc["status"], nc["pattern"]) == ("not_assessable", "module_no_call")
    # a row written before the module existed says how to refresh it, and never "no tool"
    old = {**ct, "pattern": "no_caller", "module": None}
    assert "genomemo reads cyp21a2" in _note(old)


def test_f8_and_rpgr_say_what_this_data_cannot_see_with_their_own_sentence():
    from genomemo import carrier_plain as cp
    from genomemo.i18n import use_lang

    f8_row = classify(g("F8", "XL"))
    assert "f8_inversions" in f8_row["not_seen"]
    # the most common cause of the severe form is out of sight: nothing found is a hint, however good the coverage
    assert (f8_row["status"], f8_row["coverage_level"], f8_row["confidence"]) == ("none_found", "good", "hint")
    assert "main_cause_not_seen" in f8_row["reasons"] and "倒位" in _note(f8_row) and "线索" in _note(f8_row)
    assert classify(g("GENEX", "XL"))["confidence"] == "fairly"
    assert "rpgr_orf15" in classify(g("RPGR", "XL"))["not_seen"]
    other = classify(g("GENEX", "XL"))["not_seen"]
    assert "f8_inversions" not in other and "rpgr_orf15" not in other
    for lang, nothing, record in (("zh", "没有发现", "没有记录"), ("en", "nothing found", "no record")):
        with use_lang(lang):
            f8, rpgr = cp._not_seen("f8_inversions"), cp._not_seen("rpgr_orf15")
        # a negative says nothing about the inversions, and the stretch is never read as reference
        assert nothing in f8 and "PMID 8275087" in f8 and "PMID 33245802" in f8 and "167" in f8
        assert record in rpgr and "ORF15" in rpgr and "PMID 38219857" in rpgr and "1,279" in rpgr


def test_a_call_in_the_middle_of_orf15_is_unclear_and_the_rest_of_the_exon_reads_as_usual():
    rpgr = g("RPGR", "XL")
    inside = classify(rpgr, findings=[f(gene="RPGR", chrom="chrX", pos=38_286_000)])
    assert (inside["status"], inside["pattern"], inside["confidence"]) == ("unclear", "misread_stretch_call", "hint")
    assert "misread_stretch" in inside["reasons"]
    man = classify(rpgr, sex="male", findings=[f(gene="RPGR", chrom="chrX", pos=38_286_000, zygosity="hemi")])
    assert (man["status"], man["pattern"]) == ("unclear", "misread_stretch_call")
    outside = classify(rpgr, findings=[f(gene="RPGR", chrom="chrX", pos=38_287_200)])  # ORF15, beside the stretch
    assert (outside["status"], outside["pattern"]) == ("carrier", "x_linked_carrier")
    assert "专门检测 ORF15" in _note(inside) and "不一样" in _note(inside)
    set_aside = classify(rpgr, findings=[f(gene="RPGR", chrom="chrX", pos=38_286_000, tier="check")])  # as the screen writes it
    assert (set_aside["status"], set_aside["pattern"]) == ("unclear", "misread_stretch_call")


def test_coverage_never_counts_the_middle_of_orf15_as_callable():
    con = duckdb.connect()
    con.execute("CREATE TABLE genes AS SELECT 'RPGR' AS symbol, 'chrX' AS chrom, 'T1' AS canonical_transcript")
    con.execute("""CREATE TABLE cds AS SELECT * FROM (VALUES ('T1', 'chrX', 38285540, 38287245),
                   ('T1', 'chrX', 38287861, 38288041)) t(transcript_id, chrom, start_pos, end_pos)""")
    con.execute("""CREATE TABLE callable AS SELECT * FROM (VALUES ('S1', 'chrX', 38280000, 38286500),
                   ('S1', 'chrX', 38287000, 38290000), ('S2', 'chr1', 1, 1000)) t(sample, chrom, start_pos, end_pos)""")
    con.execute("""CREATE TABLE clinvar AS SELECT * FROM (VALUES ('RPGR', 'chrX', 38286000, 'A', 'G', true, 2),
                   ('RPGR', 'chrX', 38285560, 'A', 'G', true, 2), ('RPGR', 'chrX', 38288000, 'A', 'G', true, 1))
                   t(gene, chrom, pos, ref, alt, is_plp, stars)""")
    con.execute("""CREATE TABLE calls (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gt VARCHAR,
                   zygosity VARCHAR, dosage TINYINT, phased BOOLEAN, dp INTEGER, gq INTEGER, vaf FLOAT, filter VARCHAR)""")
    cov = carrier.coverage(con, "S1", ["RPGR"])["RPGR"]
    # coding bases 1,706 + 181; callable 961 + 246 + 181, less the 891 callable bases of the stretch
    assert cov["cds_bp"] == 1887 and cov["cds_callable_bp"] == 961 + 246 + 181 - 891
    assert cov["cds_callable_share"] == round(497 / 1887, 4)
    assert (cov["plp_sites"], cov["plp_sites_assessable"]) == (3, 2)  # the site in the stretch is unknown
    assert (cov["plp2_sites"], cov["plp2_sites_assessable"]) == (2, 1)
    nothing = carrier.coverage(con, "S2", ["RPGR"])["RPGR"]  # no callable data on chrX: nothing to take off
    assert nothing["cds_callable_bp"] == 0 and not nothing["chrom_has_callable"]


def test_dmd_says_what_the_small_variant_data_cannot_see_and_what_the_sv_files_add():
    plain = classify(g("DMD", "XL"), sex="female")
    assert "exon_cnv_dmd" in plain["not_seen"] and "copy_number" in plain["not_seen"]
    with_sv = classify(g("DMD", "XL"), sex="female", sv_state="ok")
    assert "copy_number_partly" in with_sv["not_seen"] and "copy_number" not in with_sv["not_seen"]
    assert "repeat_not_assessed" in classify(g("GENEX", "XL"), repeat_skipped=True)["not_seen"]


# --------------------------------------------------------------------------- whole exons (exon_copies, sv_leads)


def _exon_row(status="called", segments=(), n=10, ratios=None, reasons=()) -> dict:
    return {"status": status, "segments": list(segments), "n_read": n if status != "no_call" else 0, "n_exons": n,
            "exon_ranks": list(range(1, n + 1)), "exon_ratios": ratios or [1.0] * n, "reasons": list(reasons)}  # fmt: skip


def _seg(kind="deletion", level="confident", first=3, last=5, copies=1, expected=2, whole=False) -> dict:
    return {"kind": kind, "level": level, "first_rank": first, "last_rank": last, "n_exons": last - first + 1,
            "ranks": list(range(first, last + 1)), "copies": copies, "expected": expected, "whole_gene": whole}  # fmt: skip


def _sv(ranks=(4, 5), tier="look", kind="DEL", lost="one") -> dict:
    return {"source": "sv_leads", "ref": "sv1", "tier": tier, "pattern": "one_copy_deleted", "kind": kind,
            "zygosity": "het", "copies_lost": lost, "exon_ranks": list(ranks), "whole_gene": False}  # fmt: skip


def test_a_confident_exon_deletion_makes_the_gene_unclear_and_says_how_a_carrier_looks():
    from genomemo.carrier_plain import gene_note

    r = classify(g(), exon_row=_exon_row(segments=[_seg()]), exon_ran=True)
    assert (r["status"], r["pattern"], r["basis"], r["confidence"]) == ("unclear", "exon_deletion_seen", "exon_copies", "hint")
    assert "exon_deletion_depth" in r["reasons"] and "may_affect_person" not in r["reasons"]
    assert (r["exon_status"], r["exons_read"], r["exons_total"]) == ("called", 10, 10)
    assert r["exon_events"][0]["source"] == "exon_copies" and r["exon_events"][0]["ranks"] == [3, 4, 5]
    assert "copy_number_exons" in r["not_seen"] and "copy_number" not in r["not_seen"]
    note = gene_note(r, "uv run genomemo carrier run S1")
    assert "一份 GENEA 少了第 3-5 个编码外显子" in note and "携带者的样子" in note and "MLPA" in note
    # a weak or duplicated stretch alone never does
    weak = classify(g(), exon_row=_exon_row("low_confidence", [_seg(level="weak", first=2, last=2)]), exon_ran=True)
    assert weak["status"] == "none_found" and "exon_weak_note" in weak["reasons"]


def test_no_copy_left_may_affect_the_person_not_only_children():
    from genomemo.carrier_plain import gene_note

    both = classify(g(), exon_row=_exon_row(segments=[_seg(copies=0)]), exon_ran=True)
    assert both["status"] == "unclear" and "may_affect_person" in both["reasons"]
    assert "两份 GENEA 都少了" in gene_note(both, "c S1") and "影响你本人" in gene_note(both, "c S1")
    man = classify(g("GENEX", "XL"), sex="male", exon_row=_exon_row(segments=[_seg(copies=0, expected=1)]), exon_ran=True)
    assert man["status"] == "unclear" and "may_affect_person" in man["reasons"]
    assert "唯一的一份 GENEX" in gene_note(man, "c S1")


def test_a_carrier_variant_and_an_exon_deletion_in_one_gene_are_unclear_with_phase_unknown():
    from genomemo.carrier_plain import gene_note

    r = classify(g(), findings=[f()], exon_row=_exon_row(segments=[_seg()]), exon_ran=True)
    assert (r["status"], r["pattern"]) == ("unclear", "exon_deletion_and_variant") and "phase_unknown" in r["reasons"]
    assert "可能影响你本人" in gene_note(r, "c S1")
    affected = classify(g(), findings=[f(pattern="biallelic", zygosity="hom")], exon_row=_exon_row(segments=[_seg()]),
                        exon_ran=True)  # fmt: skip
    assert affected["status"] == "see_findings" and "exon_deletion_too" in affected["reasons"]


def test_duplications_are_notes_with_a_sentence_of_their_own_for_dmd():
    from genomemo.carrier_plain import exon_note

    r = classify(g("DMD", "XL"), exon_row=_exon_row(segments=[_seg("duplication", copies=3, first=45, last=50)], n=79),
                 exon_ran=True)  # fmt: skip
    assert r["status"] == "none_found" and "exon_duplication_note" in r["reasons"]
    assert all(e["role"] == "note" for e in r["evidence"] if e["source"] == "exon_copies")
    assert "exon_cnv_dmd_read" in r["not_seen"] and "exon_cnv_dmd" not in r["not_seen"]
    note = exon_note(r)
    assert "第 45-50 个编码外显子多了 1 份" in note and "仅次于缺失" in note and "仅是线索" in note


def test_an_sv_deletion_that_removes_a_whole_coding_exon_now_makes_the_gene_unclear():
    r = classify(g(), leads=[_sv()], sv_state="ok")
    assert (r["status"], r["pattern"], r["basis"]) == ("unclear", "exon_deletion_seen", "sv_leads")
    assert "exon_deletion_sv" in r["reasons"] and r["exon_events"][0]["source"] == "sv_leads"
    assert r["exon_status"] == "not_run"
    # an SV lead that removes no whole coding exon, or is not a deletion, stays a note
    assert classify(g(), leads=[_sv(ranks=())])["status"] == "none_found"
    assert classify(g(), leads=[_sv(kind="DUP")])["status"] == "none_found"
    lost = classify(g(), leads=[_sv(lost="both")])
    assert "may_affect_person" in lost["reasons"]


def test_both_routes_seeing_the_same_exons_and_depth_seeing_two_copies_are_both_said():
    from genomemo.carrier_plain import gene_note

    both = classify(g(), leads=[_sv()], exon_row=_exon_row(segments=[_seg()]), exon_ran=True)
    assert "both_routes_agree" in both["reasons"] and both["basis"] == "exon_copies"
    assert "都显示" in gene_note(both, "c S1")
    two = classify(g(), leads=[_sv()], exon_row=_exon_row(), exon_ran=True)
    assert two["status"] == "unclear" and "depth_saw_two_copies" in two["reasons"]  # the SV row stays
    assert "两种方法不一致" in gene_note(two, "c S1")


def test_the_exon_line_says_what_was_read_and_never_a_negative_for_a_no_call_or_a_step_not_run():
    from genomemo.carrier_plain import exon_line

    read = classify(g(), exon_row=_exon_row(n=12), exon_ran=True)
    assert "12/12" in exon_line(read, "S1") and "没有看到拷贝数变化" in exon_line(read, "S1")
    nc = classify(g(), exon_row=_exon_row("no_call", reasons=["large_scale_change"]), exon_ran=True)
    assert nc["exon_status"] == "no_call" and "无法判断" in exon_line(nc, "S1") and "大范围" in exon_line(nc, "S1")
    assert "genomemo reads exons S1" in exon_line(classify(g()), "S1")
    smn = classify(g("SMN1"), module="smn", row=_smn(), exon_ran=True)
    assert smn["exon_status"] == "not_read" and exon_line(smn, "S1") is None


def test_fmr1_is_sensitive_once_the_exon_step_ran_even_without_the_repeat_step():
    r = classify(g("FMR1", "XL"), module="repeats", exon_row=_exon_row(segments=[_seg()]), exon_ran=True,
                 sensitive_locus=True)  # fmt: skip
    assert r["sensitive"]
    assert not classify(g("FMR1", "XL"), module="repeats", sensitive_locus=True)["sensitive"]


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


def test_a_cyp21a2_carrier_pattern_reaches_the_view_as_a_hint_and_never_as_a_carrier(lake):
    con = duckdb.connect()
    _write(con, lake / "lake", "cyp21a2", "SELECT 'M1' AS sample, 'called' AS status, 'carrier_pattern' AS finding, "
           "[]::VARCHAR[] AS reasons, []::VARCHAR[] AS flags, 4 AS copies, 2 AS gene_like_copies, ['c.518T>A'] AS variants, "
           "['I172N'] AS legacy_names, ['classic'] AS variant_classes, 'genomemo cyp21a2' AS method", per_sample=True)  # fmt: skip
    con.close()
    row = _run("M1")["CYP21A2"]
    assert (row["status"], row["pattern"], row["confidence"], row["basis"]) == (
        "unclear", "cyp21a2_carrier_pattern", "hint", "cyp21a2")
    v = carrier.view(db.connect(), "M1")
    assert v["summary"]["counts"]["unclear"] == 1 and "CYP21A2" not in str(v["summary"]["counts"].get("carrier"))
    card = next(c for c in v["cards"] if c["id"] == "carrier:cyp21a2:cyp21a2")
    assert card["confidence"] == "hint" and "如果属实" in card["what"] and "MLPA" in card["todo"]
    gene = next(x for x in v["genes"] if x["gene"] == "CYP21A2")
    assert "只能给线索" in gene["note"] and gene["link"]["to"] == "/#carrier"
    assert "uv run genomemo reads cyp21a2 M1" not in v["missing_steps"]  # the step ran for this sample
    _run("F1")
    assert "uv run genomemo reads cyp21a2 F1" in carrier.view(db.connect(), "F1")["missing_steps"]
    with_tool = tools.run_tool("carrier_screening", {"sample": "M1", "gene": "CYP21A2"})
    assert "carrier_pattern" in json.dumps(with_tool, ensure_ascii=False) and "unclear" in json.dumps(with_tool)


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


def _exon_copies(lake_root: Path, sample: str, rows: list[tuple[str, str, list[dict]]]) -> None:
    """Write `exon_copies` rows (gene, status, segments) and the step's `sources` row for one sample."""
    from genomemo.reads import exoncnv

    out = []
    for gene, status, segs in rows:
        out.append({"gene": gene, "chrom": "chrX" if gene in ("GENEX", "FMR1", "AFF2") else "chr1", "transcript_id": "T",
                    "expected_copies": 2, "status": status, "finding": None if status == "no_call" else
                    ("deletion" if segs else "none"), "segments": [s | {"score": 12.0, "ratio": 0.5, "start_pos": 1000,
                                                                     "end_pos": 1099} for s in segs],
                    "n_exons": 10, "n_read": 0 if status == "no_call" else 10, "exon_ranks": list(range(1, 11)),
                    "exon_ratios": [None if status == "no_call" else 1.0] * 10, "unread_ranks": [], "unread_reasons": [],
                    "reasons": ["noisy_sample"] if status == "no_call" else [], "flags": [], "not_assessed": [],
                    "noise": 0.1, "size_factor": 1.0, "aligner": "DRAGEN", "method": "m", "method_version": "1",
                    "calibration": "c"})  # fmt: skip
    import genomemo.reads.exoncnv as mod

    old = mod.LAKE
    mod.LAKE = lake_root / "lake"
    try:
        exoncnv.write_table(sample, out)
    finally:
        mod.LAKE = old
    (lake_root / "lake" / "_meta" / f"exon_copies_{sample}.json").write_text(json.dumps(
        {"name": f"exon_copies_{sample}", "kind": "exon_copies", "version": "t", "details": {}}))


def test_an_exon_deletion_reaches_the_view_and_the_tool_and_fmr1_leaks_through_nothing(lake, monkeypatch):
    monkeypatch.delenv("GENOMEMO_DEFAULT_SAMPLE", raising=False)
    _exon_copies(lake, "F1", [("GENEB", "called", [_seg()]), ("FMR1", "called", [_seg(first=2, last=6)]),
                              ("GENEA", "called", []), ("GENEX", "no_call", []), ("AFF2", "called", [])])
    rows = _run("F1")
    assert (rows["GENEB"]["status"], rows["GENEB"]["pattern"]) == ("unclear", "exon_deletion_seen")
    assert rows["FMR1"]["sensitive"] and rows["FMR1"]["status"] == "unclear"  # hidden as a whole row
    assert rows["SMN1"]["exon_status"] == "not_read" and rows["GENEA"]["exon_status"] == "called"
    v = carrier.view(db.connect(), "F1")
    assert v["summary"]["counts"]["unclear"] == 1 and v["summary"]["hidden_genes"] == ["FMR1"]
    assert v["exons"]["ran"] and [e["gene"] for e in v["exons"]["events"]] == ["GENEB"]
    assert "FMR1" not in json.dumps(v["exons"], ensure_ascii=False)
    assert "genomemo reads exons F1" not in json.dumps(v["missing_steps"])
    unclear_cards = [c for c in v["cards"] if c["kind"] == "carrier_unclear"]
    assert [c["id"] for c in unclear_cards if not c["sensitive"]] == ["carrier:GENEB:unclear"]
    out = tools.call_tool("carrier_screening", {"sample": "F1"})
    geneb = next(r for r in out["rows"] if r["gene"] == "GENEB")
    assert geneb["exon_status"] == "called" and geneb["exon_events"][0]["first_rank"] == 3
    assert next(r for r in out["rows"] if r["gene"] == "FMR1")["status"] == "withheld_sensitive"
    assert out["counts_by_status"]["unclear"] == 1
    for status in carrier.STATUSES:
        got = tools.call_tool("carrier_screening", {"sample": "F1", "status": status})
        assert all(r["gene"] != "FMR1" for r in got["rows"]) and "FMR1" not in got.get("none_found_compact", {})
    details = json.loads(db.connect().execute("SELECT details FROM sources WHERE name = 'carrier_screen_F1'").fetchone()[0])
    assert details["by_status"]["unclear"] == 1 and details["inputs_present"]["exon_copies"]
    _exon_copies(lake, "M1", [("GENEA", "called", []), ("GENEB", "no_call", [])])
    _run("M1")
    compact = tools.call_tool("carrier_screening", {"sample": "M1"})["none_found_compact"]
    assert "exons read 10/10, no copy change seen" in compact["GENEA"] and "exon copy number no_call" in compact["GENEB"]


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
                "misread_stretch_call",
                "sex_unknown", "unsized_allele", "other", "smn1_two_or_more", "no_deletion_found", "gba1_none_found",
                "no_expansion_seen", "intermediate_allele", "nothing_found", "module_not_run", "module_no_call",
                "no_caller", "no_callable", "no_data_on_chromosome", "low_coverage", "screen_not_run",
                "cyp21a2_carrier_pattern", "cyp21a2_no_intact_copy", "cyp21a2_none_seen", "module_cannot_tell",
                None]  # fmt: skip
    rows = [{"gene": "GENEA", "status": st, "pattern": pat, "basis": basis, "coverage_level": level,
             "reasons": reasons, "module": "smn" if basis == "smn" else None, "cds_callable_share": 0.37,
             "inheritance": "AR", "condition_zh": "Synthetic disease", "not_seen": list(cp.NOT_SEEN_ZH),
             "evidence": [{"role": "lead", "source": "candidates", "ref": "r", "tier": "lead"},
                          {"role": "note", "source": "findings", "ref": "r2", "pattern": "review"}]}
            for st, pat, basis, level, reasons in itertools.product(
                statuses, patterns, [None, "smn", "findings", "repeats"], [None, "good", "partial"],
                [[], ["small_variants_not_assessed"], ["sex_unknown"], ["near_identical_copy:GENEB"],
                 ["main_cause_not_seen"]])]  # fmt: skip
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


def test_the_exon_wording_in_english_has_no_chinese_and_keeps_the_numbers():
    from genomemo import carrier_plain as cp
    from genomemo.i18n import use_lang

    cases = [classify(g(), exon_row=_exon_row(segments=[_seg()]), exon_ran=True),
             classify(g(), exon_row=_exon_row(segments=[_seg(copies=0)]), exon_ran=True),
             classify(g("GENEX", "XL"), sex="male", exon_row=_exon_row(segments=[_seg(copies=0, expected=1)]), exon_ran=True),
             classify(g(), findings=[f()], exon_row=_exon_row(segments=[_seg()]), exon_ran=True),
             classify(g(), leads=[_sv()], exon_row=_exon_row(segments=[_seg()]), exon_ran=True),
             classify(g(), leads=[_sv()], exon_row=_exon_row(), exon_ran=True),
             classify(g("DMD", "XL"), exon_row=_exon_row(segments=[_seg("duplication", copies=3, whole=True),
                                                                   _seg(level="weak", first=7, last=7)]), exon_ran=True),
             classify(g(), exon_row=_exon_row("no_call", reasons=list(cp.EXON_NO_CALL_ZH)), exon_ran=True),
             classify(g(), exon_row=_exon_row(), exon_ran=True), classify(g())]  # fmt: skip
    with use_lang("en"):
        cases = [c | {"condition_zh": "Synthetic disease"} for c in cases]
        out = {"notes": [cp.gene_note(c, "uv run genomemo carrier run S1") for c in cases],
               "lines": [cp.exon_line(c, "S1") for c in cases], "exon_notes": [cp.exon_note(c) for c in cases],
               "block": cp.exon_block(cases, {"inputs_present": {"exon_copies": True}}, "S1"),
               "not_run": cp.exon_block(cases, {"inputs_present": {}}, "S1"), "limits": cp.exon_limits(),
               "not_seen": [cp._not_seen(k) for k in ("copy_number_exons", "exon_cnv_dmd_read")]}  # fmt: skip
    assert _chinese(out) == []
    assert all(t not in ("copy_number_exons", "exon_cnv_dmd_read") for t in out["not_seen"])  # every key has a text
    from genomemo import carrier as cr

    assert set(cr.NOT_SEEN) <= set(cp.NOT_SEEN_ZH)
    assert "coding exons 3-5" in out["notes"][0] and "MLPA" in out["notes"][0]
    assert "after deletions" in out["exon_notes"][6]
    with use_lang("zh"):
        zh = cp.exon_limits()
    assert re.findall(r"\d+%?", zh) == re.findall(r"\d+%?", out["limits"])


# --------------------------------------------------------------------------- listed mild alleles


def test_one_copy_of_a_listed_mild_allele_is_carrier_with_a_reason_and_its_own_sentence():
    r = classify(g("GJB2"), findings=[f(gene="GJB2", mild_allele="gjb2_v37i", mild_case="one_copy")])
    assert (r["status"], r["pattern"]) == ("carrier", "carrier") and "mild_allele" in r["reasons"]
    assert "轻型" in _note(r) and "不同于通常的携带者结果" in _note(r)
    assert "mild_allele" not in classify(g(), findings=[f()])["reasons"]


@pytest.mark.parametrize("over", [
    {"pattern": "biallelic", "zygosity": "hom", "mild_allele": "gjb2_v37i", "mild_case": "two_copies"},
    {"pattern": "two_variants_phase_unknown", "mild_partner": "gjb2_v37i", "mild_case": "with_another"},
])  # fmt: skip
def test_two_copies_or_a_pair_with_a_listed_mild_allele_point_to_the_findings_and_say_it_is_not_the_classic_genotype(over):
    r = classify(g("GJB2"), findings=[f(gene="GJB2", tier="look", **over)])
    assert r["status"] == "see_findings" and "mild_allele" in r["reasons"]
    note = _note(r)
    assert note.startswith("不是携带者结果") and "轻型" in note and "不是典型的致病基因型" in note


# --------------------------------------------------------------------------- CFTR's 5T tract counted in the reads


def test_a_5t_row_whose_two_readings_differ_makes_cftr_unclear_and_not_a_low_quality_call():
    row = f(gene="CFTR", chrom="chr7", pos=117548630, ref="T", alt="G", tier="check", mild_allele="cftr_tg12_5t",
            mild_case="one_copy", mild_evidence="differ")  # fmt: skip
    r = classify(g("CFTR"), findings=[row])
    assert (r["status"], r["pattern"]) == ("unclear", "tract_routes_differ") and "tract_routes_differ" in r["reasons"]
    assert "两者都不采信" in _note(r) and "检测质量不足" not in _note(r)
    # the same row read from the VCF alone, or with the reads agreeing, is carrier as before
    for how in ("vcf", "vcf+reads", "reads"):
        ok = classify(g("CFTR"), findings=[{**row, "tier": "carrier", "mild_evidence": how}])
        assert (ok["status"], ok["pattern"]) == ("carrier", "carrier")


@pytest.mark.parametrize(("state", "words"), [
    ("none_listed", "没有看到清单上的 5T"), ("listed", "读到清单上的 5T"), ("no_call", "不等于“没有 5T”"),
    ("not_run", "uv run genomemo reads cftr-tract F1"),
])  # fmt: skip
def test_cftr_s_row_says_whether_its_5t_tract_was_counted_in_the_reads_and_changes_no_status(state, words):
    from genomemo.carrier_plain import tract_note

    r = classify(g("CFTR"), tract=state)
    assert r["status"] == "none_found"  # nothing else changes
    (e,) = [e for e in r["evidence"] if e["source"] == "cftr_tract"]
    assert (e["role"], e["pattern"]) == ("note", f"tract_{state}")
    assert words in tract_note(r, "F1")
    assert tract_note(classify(g("CFTR")), "F1") is None and tract_note(classify(g()), "F1") is None


def test_the_tract_state_is_read_from_the_table():
    from genomemo.carrier import tract_state

    con = duckdb.connect()
    assert tract_state(con, "S") == "not_run"
    con.execute("CREATE TABLE cftr_tract (sample VARCHAR, status VARCHAR, listed STRUCT(entry VARCHAR, allele VARCHAR, copies INTEGER)[])")
    con.execute("""INSERT INTO cftr_tract VALUES ('A', 'called', []), ('B', 'called', [{'entry': 'cftr_tg12_5t', 'allele':
                   'TG12-T5', 'copies': 1}]), ('C', 'no_call', [])""")
    assert [tract_state(con, s) for s in "ABCD"] == ["none_listed", "listed", "no_call", "not_run"]
