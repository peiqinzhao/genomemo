"""Tier assignment of the clinical screen, on synthetic rows."""

from genomemo.screen import _classify


def row(**over):
    base = {
        "chrom": "chr1", "pos": 1, "ref": "A", "alt": "G", "vtype": "snv", "zygosity": "het", "gt": "0/1", "phased": False, "dp": 30, "gq": 99,
        "vaf": 0.5, "filter": "PASS", "in_callable": True, "gene": "GENE1", "genes": ["GENE1"], "rsid": None, "variation_id": 1, "sig": "P",
        "is_plp": True, "conflicting_with_plp": False, "low_penetrance": False, "stars": 2, "clnsig": "Pathogenic", "clnsigconf": None,
        "review_status": "x", "conditions": "c", "clinvar_consequence": "missense_variant", "af_max_legacy": None,
        "af_gnomad": None, "af_gnomad_eas": None, "af_wbbc": None, "consequence": "missense", "impact": "MODERATE",
        "aa_change": "1A>1G", "dna_change": None, "transcript_id": "T", "moi_set": ["AR"], "in_acmg_sf": False, "acmg_rules": None,
        "acmg_conditions": None, "moi_condition": None,
    }  # fmt: skip
    return {**base, **over}


def tier(n_in_gene=1, **over):
    f = _classify(row(**over), n_in_gene)
    return f["tier"], f["pattern"]


def test_het_in_recessive_gene_is_carrier():
    assert tier() == ("carrier", "carrier")


def test_hom_in_recessive_gene_is_act():
    assert tier(zygosity="hom") == ("act", "biallelic")


def test_two_hets_in_recessive_gene_do_not_claim_compound_het():
    assert tier(n_in_gene=2) == ("look", "two_variants_phase_unknown")


def test_dominant_needs_two_stars_for_act():
    assert tier(moi_set=["AD"]) == ("act", "dominant")
    assert tier(moi_set=["AD"], stars=1) == ("look", "dominant")


def test_condition_level_inheritance_overrides_gene_level():
    assert tier(moi_set=["AD", "AR"], moi_condition=["AR"]) == ("carrier", "carrier")


def test_mixed_inheritance_single_copy_is_not_act():
    assert tier(moi_set=["AD", "AR"]) == ("look", "dominant_or_recessive")


def test_common_allele_goes_to_review():
    assert tier(moi_set=["AD"], af_gnomad=0.05)[0] == "review"


def test_recessive_founder_allele_stays_a_carrier_finding():
    # e.g. SERPINB7 R266* at ~1.2% in East Asians
    assert tier(af_gnomad_eas=0.012) == ("carrier", "carrier")
    assert tier(af_gnomad_eas=0.08)[0] == "review"


def test_frequency_too_high_for_dominant_demotes():
    assert tier(moi_set=["AD"], af_gnomad=5e-4)[0] == "look"


def test_low_quality_call_goes_to_check():
    assert tier(gq=5)[0] == "check"
    assert tier(in_callable=False)[0] == "check"


def test_zero_star_plp_goes_to_review():
    assert tier(stars=0)[0] == "review"


def test_acmg_gene_any_rule_is_act():
    assert tier(moi_set=["AD"], in_acmg_sf=True, acmg_rules=["any"], stars=1)[0] == "act"


def test_acmg_biallelic_rule_not_met_by_one_het():
    assert tier(in_acmg_sf=True, acmg_rules=["biallelic"]) == ("carrier", "carrier")


def test_zero_star_risk_entries_are_weak_whatever_the_quality():
    assert tier(is_plp=False, sig="risk", stars=0, in_callable=False)[0] == "weak"
    assert tier(is_plp=False, sig="drug_response", stars=3)[0] == "info"


def test_conflicting_goes_to_review():
    assert tier(is_plp=False, conflicting_with_plp=True, sig="conflicting", clnsigconf="Pathogenic(1)|Benign(1)")[0] == "review"
