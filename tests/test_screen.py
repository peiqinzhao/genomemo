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


def test_an_allele_with_two_consequences_is_one_finding():
    """A frameshift that also touches a splice region has two rows in `csq`; the screen must not
    list the finding twice, and must describe it by the more severe consequence."""
    import duckdb

    from genomemo.screen import _candidates

    con = duckdb.connect()
    con.execute("CREATE MACRO chrom_rank(c) AS 1")
    con.execute("""CREATE TABLE calls AS SELECT 'S1' AS sample, 'chr1' AS chrom, 100 AS pos, 'A' AS ref, 'AT' AS alt,
        'ins' AS vtype, 'het' AS zygosity, '0/1' AS gt, false AS phased, 30 AS dp, 99 AS gq, 0.5 AS vaf,
        'PASS' AS filter, true AS in_callable""")
    con.execute("""CREATE TABLE clinvar AS SELECT 'chr1' AS chrom, 100 AS pos, 'A' AS ref, 'AT' AS alt, 'GENEA' AS gene,
        ['GENEA'] AS genes, 'rs1' AS rsid, 1 AS variation_id, 'P' AS sig, true AS is_plp,
        false AS conflicting_with_plp, false AS low_penetrance, 2 AS stars, 'Pathogenic' AS clnsig,
        NULL::VARCHAR AS clnsigconf, 'x' AS review_status, 'A condition' AS conditions,
        'frameshift_variant' AS consequence, NULL::DOUBLE AS af_max_legacy, NULL::VARCHAR AS disease_ids""")
    con.execute("""CREATE TABLE csq AS SELECT * FROM (VALUES
        ('chr1', 100, 'A', 'AT', 'GENEA', 'T1', 'splice_region', 'LOW', NULL, NULL),
        ('chr1', 100, 'A', 'AT', 'GENEA', 'T1', 'frameshift', 'HIGH', '10K>10KX', '100A>AT'))
        t(chrom, pos, ref, alt, gene, transcript_id, consequence, impact, aa_change, dna_change)""")
    con.execute("""CREATE TABLE gene_moi AS SELECT 'GENEA' AS gene, ['AR'] AS moi_set, false AS in_acmg_sf,
        NULL::VARCHAR[] AS acmg_rules, NULL::VARCHAR AS acmg_conditions""")
    con.execute("""CREATE TABLE gene_disease AS SELECT 'GENEA' AS gene, 'AR' AS moi, 'Definitive' AS classification,
        'MONDO:1' AS disease_id""")
    rows = _candidates(con, "S1")
    assert [(r["consequence"], r["impact"]) for r in rows] == [("frameshift", "HIGH")]


def test_mitochondrial_calls_are_left_to_the_mitochondrial_module():
    """A chrM call is a share of reads: zygosity and inheritance rules do not apply, so the screen skips chrM."""
    import duckdb

    from genomemo.screen import _candidates

    con = duckdb.connect()
    con.execute("CREATE MACRO chrom_rank(c) AS 1")
    con.execute("""CREATE TABLE calls AS SELECT * FROM (VALUES
        ('S1', 'chr1', 100, 'A', 'G', 'snv', 'het', '0/1', false, 30, 99, 0.5, 'PASS', true),
        ('S1', 'chrM', 3243, 'A', 'G', 'snv', 'het', '0/1', false, 5000, 99, 0.3, 'PASS', true))
        t(sample, chrom, pos, ref, alt, vtype, zygosity, gt, phased, dp, gq, vaf, filter, in_callable)""")
    con.execute("""CREATE TABLE clinvar AS SELECT * FROM (VALUES
        ('chr1', 100, 'A', 'G', 'GENEA'), ('chrM', 3243, 'A', 'G', 'MT-TL1')) t(chrom, pos, ref, alt, gene),
        (SELECT ['G'] AS genes, 'rs1' AS rsid, 1 AS variation_id, 'P' AS sig, true AS is_plp,
                false AS conflicting_with_plp, false AS low_penetrance, 3 AS stars, 'Pathogenic' AS clnsig,
                NULL::VARCHAR AS clnsigconf, 'x' AS review_status, 'A condition' AS conditions,
                'missense_variant' AS consequence, NULL::DOUBLE AS af_max_legacy, NULL::VARCHAR AS disease_ids)""")
    con.execute("""CREATE TABLE csq AS SELECT 'chr1' AS chrom, 100 AS pos, 'A' AS ref, 'G' AS alt, 'GENEA' AS gene,
        'T1' AS transcript_id, 'missense' AS consequence, 'MODERATE' AS impact, '1K>1R' AS aa_change, '100A>G' AS dna_change""")
    con.execute("""CREATE TABLE gene_moi AS SELECT 'GENEA' AS gene, ['AR'] AS moi_set, false AS in_acmg_sf,
        NULL::VARCHAR[] AS acmg_rules, NULL::VARCHAR AS acmg_conditions""")
    con.execute("""CREATE TABLE gene_disease AS SELECT 'GENEA' AS gene, 'AR' AS moi, 'Definitive' AS classification,
        'MONDO:1' AS disease_id""")
    assert [r["chrom"] for r in _candidates(con, "S1")] == ["chr1"]


def test_one_copy_needs_fewer_reads_and_cannot_be_heterozygous():
    """A man's chrX outside the pseudo-autosomal regions: one copy."""
    # Seven reads are enough to trust a call on one copy, and too few on two.
    assert tier(zygosity="hemi", gt="1", dp=7, copies=1, moi_set=["XL"])[0] != "check"
    assert tier(zygosity="hom", gt="1/1", dp=7, copies=2)[0] == "check"
    assert tier(zygosity="hemi", gt="1", dp=3, copies=1, moi_set=["XL"])[0] == "check"
    # Two alleles reported where there is one copy: listed, never trusted, and the reason says why.
    f = _classify(row(zygosity="het", gt="0/1", dp=40, gq=99, copies=1), 1)
    assert f["tier"] == "check"
    assert f["reasons"] == ["heterozygous call where this sample has one copy (possible artefact)"]
    f = _classify(row(chrom="chrY", zygosity="hemi", gt="1", copies=0), 1)
    assert (f["tier"], f["reasons"]) == ("check", ["call on chrY in a female sample (possible artefact)"])
    # No copy number given (sex unknown): judged as before.
    assert tier(zygosity="het", dp=40, copies=None)[0] != "check"
