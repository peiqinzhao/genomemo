"""Tier assignment of the clinical screen, on synthetic rows."""

import pytest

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
        'ins' AS vtype, 'het' AS zygosity, '0/1' AS gt, false AS phased, NULL::BIGINT AS ps, 30 AS dp, 99 AS gq, 0.5 AS vaf,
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
        ('S1', 'chr1', 100, 'A', 'G', 'snv', 'het', '0/1', false, NULL::BIGINT, 30, 99, 0.5, 'PASS', true),
        ('S1', 'chrM', 3243, 'A', 'G', 'snv', 'het', '0/1', false, NULL::BIGINT, 5000, 99, 0.3, 'PASS', true))
        t(sample, chrom, pos, ref, alt, vtype, zygosity, gt, phased, ps, dp, gq, vaf, filter, in_callable)""")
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


# --- a variant opposite an alpha-globin deletion (table hba)

def hba_finding(haplotypes, status="called", zygosity="hom", **over):
    """What the screen makes of one HBA2 variant, given the `hba` row of the sample."""
    import duckdb

    from genomemo.screen import _alpha_globin

    con = duckdb.connect()
    con.execute("CREATE TABLE hba (sample VARCHAR, status VARCHAR, genotype VARCHAR, haplotypes VARCHAR[])")
    con.execute("INSERT INTO hba VALUES ('S', ?, ?, ?)", [status, "/".join(haplotypes), haplotypes])
    r = row(chrom="chr16", pos=173_598, ref="T", alt="C", gene="HBA2", zygosity=zygosity,
            gt="1/1" if zygosity == "hom" else "0/1", moi_set=["AD", "AR"], copies=2, **over)
    _alpha_globin(con, "S", [r])
    return _classify(r, 1)


def test_a_variant_opposite_a_two_gene_deletion_is_one_copy_and_three_genes_out():
    f = hba_finding(["--SEA", "αα"])
    assert (f["tier"], f["pattern"], f["zygosity"]) == ("act", "over_alpha0_deletion", "hemi")
    assert "--SEA" in f["reasons"][0] and "both alpha-globin genes deleted" in f["reasons"][0]


@pytest.mark.parametrize("deletion", ["-α3.7", "-α4.2"])
def test_a_variant_opposite_a_single_gene_deletion_is_one_copy_and_not_a_disease_genotype(deletion):
    f = hba_finding([deletion, "αα"])
    assert (f["tier"], f["pattern"], f["zygosity"]) == ("carrier", "over_alpha_plus_deletion", "hemi")
    assert deletion in f["reasons"][0] and "single-gene deletion" in f["reasons"][0]


def test_without_a_deletion_a_homozygous_variant_stays_two_copies():
    f = hba_finding(["αα", "αα"])
    assert (f["tier"], f["pattern"], f["zygosity"]) == ("act", "biallelic", "hom")


def test_a_low_confidence_deletion_changes_nothing_and_says_so():
    f = hba_finding(["-α3.7", "αα"], status="low_confidence")
    assert (f["tier"], f["pattern"], f["zygosity"]) == ("act", "biallelic", "hom")
    assert any("may be one copy" in r and "low confidence" in r for r in f["reasons"])


def test_a_heterozygous_call_opposite_a_deletion_is_not_trusted():
    f = hba_finding(["--SEA", "αα"], zygosity="het")
    assert f["tier"] == "check"
    assert f["reasons"] == ["heterozygous call where this sample has one copy (possible artefact)"]


def test_a_call_where_both_chromosomes_lack_the_stretch_is_not_trusted():
    f = hba_finding(["-α3.7", "--SEA"])
    assert f["tier"] == "check"
    assert f["reasons"] == ["call where the read-based check finds no copy of this stretch (possible artefact)"]


def test_the_usual_quality_and_frequency_rules_still_come_first_opposite_a_deletion():
    assert hba_finding(["--SEA", "αα"], gq=5)["tier"] == "check"
    assert hba_finding(["--SEA", "αα"], stars=0)["tier"] == "review"
    assert hba_finding(["--SEA", "αα"], af_gnomad_eas=0.2)["tier"] == "review"


# --- two variants in one recessive gene: same copy or not (table phase, or the VCF's own phase)

def _pair(con=None, **second):
    """Two heterozygous P/LP alleles 300 bases apart in one recessive gene, after the phase pre-pass."""
    import duckdb

    from genomemo.screen import _phase_pairs

    con = con or duckdb.connect()
    a = row(pos=1000, phased=False, ps=None)
    b = row(**{"pos": 1300, "ref": "C", "alt": "T", "phased": False, "ps": None, **second})
    _phase_pairs(con, "S", [a, b])
    return _classify(a, 2), _classify(b, 2)


def _read_phase(haps, chromosomes=("chr1",)):
    import duckdb

    con = duckdb.connect()
    con.execute("CREATE TABLE phase_summary (sample VARCHAR, status VARCHAR, chromosomes VARCHAR[])")
    con.execute("INSERT INTO phase_summary VALUES ('S', 'ok', ?)", [list(chromosomes)])
    con.execute("CREATE TABLE phase (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, hap TINYINT, ps BIGINT)")
    for (pos, ref, alt), (hap, ps) in haps.items():
        con.execute("INSERT INTO phase VALUES ('S', 'chr1', ?, ?, ?, ?, ?)", [pos, ref, alt, hap, ps])
    return con


def test_two_variants_the_reads_put_on_different_copies_are_a_disease_genotype():
    a, b = _pair(_read_phase({(1000, "A", "G"): (0, 1000), (1300, "C", "T"): (1, 1000)}))
    assert (a["tier"], a["pattern"], a["phase"], a["phase_source"]) == ("act", "two_variants_in_trans", "in_trans", "reads")
    assert a["phase_partner"] == "chr1:1300 C>T" and b["phase_partner"] == "chr1:1000 A>G"
    assert a["reasons"] == [("two P/LP variants on different copies of a recessive gene (phase from the reads); "
                            "the other is chr1:1300 C>T")]


def test_two_variants_on_the_same_copy_are_carrier_status():
    a, b = _pair(_read_phase({(1000, "A", "G"): (1, 1000), (1300, "C", "T"): (1, 1000)}))
    assert (a["tier"], a["pattern"]) == ("carrier", "two_variants_in_cis") == (b["tier"], b["pattern"])
    assert "on the same copy" in a["reasons"][0] and "phase from the reads" in a["reasons"][0]


@pytest.mark.parametrize("haps", [
    {(1000, "A", "G"): (0, 1000), (1300, "C", "T"): (1, 1300)},  # two phase sets: not comparable
    {(1000, "A", "G"): (0, 1000)},                              # one allele was not phased
    {},
])  # fmt: skip
def test_what_the_reads_do_not_span_stays_unknown(haps):
    a, _ = _pair(_read_phase(haps))
    assert (a["tier"], a["pattern"], a["phase"], a["phase_partner"]) == ("look", "two_variants_phase_unknown", "unknown", None)
    assert a["phase_hint"] is None and not any("the reads suggest" in r for r in a["reasons"])


def test_the_vcf_s_own_phase_answers_with_or_without_read_backed_phase():
    import duckdb

    from genomemo.screen import _phase_pairs

    for con in (duckdb.connect(), _read_phase({}), _read_phase({}, chromosomes=("chr2",)),
                _read_phase({(1000, "A", "G"): (1, 1000), (1300, "C", "T"): (0, 1000)})):  # the reads agree  # fmt: skip
        a, b = row(pos=1000, gt="0|1", phased=True, ps=7), row(pos=1300, ref="C", alt="T", gt="1|0", phased=True, ps=7)
        _phase_pairs(con, "S", [a, b])
        f = _classify(a, 2)
        assert (f["pattern"], f["phase_source"]) == ("two_variants_in_trans", "vcf")
        assert "phase from the VCF's phased genotypes" in f["reasons"][0]
    # the reads phase the same two alleles the other way round: no answer, and no hint either
    con = _read_phase({(1000, "A", "G"): (1, 1000), (1300, "C", "T"): (1, 1000)})
    a, b = row(pos=1000, gt="0|1", phased=True, ps=7), row(pos=1300, ref="C", alt="T", gt="1|0", phased=True, ps=7)
    _phase_pairs(con, "S", [a, b])
    f = _classify(a, 2)
    assert (f["pattern"], f["phase"], f["phase_hint"], f["phase_partner"]) == ("two_variants_phase_unknown", "unknown", None, None)


@pytest.mark.parametrize(("second", "haps", "hint", "words"), [
    ({"ref": "CT", "alt": "C", "vtype": "del"}, (0, 1), "trans", "on different copies"),  # a deletion
    ({"ref": "C", "alt": "CTT", "vtype": "ins"}, (1, 1), "cis", "on the same copy"),      # an insertion
    ({"pos": 1600}, (0, 1), "trans", "on different copies"),                              # 600 bases apart
])  # fmt: skip
def test_read_backed_phase_of_a_pair_it_often_gets_wrong_is_a_hint_only(second, haps, hint, words):
    """Measured against a trio: WhatsHap misplaces an indel, or one of two SNVs 500 bases or more apart,
    often enough that the pair is not called a disease genotype or carrier status on it."""
    other = {"pos": 1300, "ref": "C", "alt": "T", **second}
    con = _read_phase({(1000, "A", "G"): (haps[0], 1000), (other["pos"], other["ref"], other["alt"]): (haps[1], 1000)})
    a, b = _pair(con, **second)
    assert (a["tier"], a["pattern"], a["phase"], a["phase_hint"]) == ("look", "two_variants_phase_unknown", "unknown", hint)
    assert a["phase_partner"] == f"chr1:{other['pos']} {other['ref']}>{other['alt']}" and a["phase_source"] == "reads"
    assert any(f"the reads suggest the two P/LP variants are {words}" in r and "still unknown" in r for r in a["reasons"])
    assert b["phase_hint"] == hint


@pytest.mark.parametrize("second", [{"gq": 5}, {"stars": 0}, {"af_gnomad_eas": 0.2}])
def test_a_second_variant_that_would_not_stand_makes_no_disease_genotype(second):
    a, _ = _pair(_read_phase({(1000, "A", "G"): (0, 1000), (1300, "C", "T"): (1, 1000)}), **second)
    assert (a["tier"], a["pattern"]) == ("look", "two_variants_phase_unknown")
    assert a["phase_hint"] is None  # a partner that would not stand gives no hint either


def test_the_acmg_both_copies_rule_follows_the_phase():
    acmg = {"in_acmg_sf": True, "acmg_rules": ["biallelic"]}
    assert _classify(row(**acmg, phase="in_trans", phase_partner="x", phase_source="reads"), 2)["acmg_rule_met"] is True
    cis = _classify(row(**acmg, phase="in_cis", phase_partner="x", phase_source="reads"), 2)
    assert (cis["acmg_rule_met"], cis["tier"]) == (False, "carrier")
    unknown = _classify(row(**acmg), 2)
    assert unknown["acmg_rule_met"] is True and any("phase is not determined" in r for r in unknown["reasons"])


# --------------------------------------------------------------------------- where short reads cannot be relied on

GBA1_EXON10 = {"chrom": "chr1", "pos": 155_235_000, "gene": "GBA1", "genes": ["GBA1"]}
PMS2_EXON12 = {"chrom": "chr7", "pos": 5_980_000, "gene": "PMS2", "genes": ["PMS2"]}
ORF15_MIDDLE = {"chrom": "chrX", "pos": 38_286_000, "gene": "RPGR", "genes": ["RPGR"], "moi_set": ["XL"]}


def test_a_sound_call_next_to_a_near_identical_copy_is_not_relied_on():
    f = _classify(row(**GBA1_EXON10), 1)
    assert (f["tier"], f["pattern"], f["trusted_call"]) == ("check", "carrier", False)
    assert f["reasons"][0].startswith("call where GBA1 is nearly identical to GBAP1")
    outside = _classify(row(**{**GBA1_EXON10, "pos": 155_230_000}), 1)  # the same gene, outside the stretch
    assert (outside["tier"], outside["trusted_call"]) == ("carrier", True)
    assert not any("nearly identical" in r for r in outside["reasons"])


def test_a_call_in_such_a_stretch_of_an_acmg_gene_does_not_reach_the_top_level():
    acmg = {"in_acmg_sf": True, "acmg_rules": ["any"], "moi_set": ["AD"]}
    f = _classify(row(**PMS2_EXON12, **acmg), 1)
    assert (f["tier"], f["acmg_rule_met"], f["trusted_call"]) == ("check", True, False)
    assert "PMS2CL" in f["reasons"][0]
    between = _classify(row(**{**PMS2_EXON12, "pos": 5_990_000}, **acmg), 1)  # between the two PMS2 stretches
    assert (between["tier"], between["trusted_call"]) == ("act", True)


def test_a_call_in_the_middle_of_orf15_is_not_relied_on_either():
    man = {"zygosity": "hemi", "gt": "1", "copies": 1}
    f = _classify(row(**ORF15_MIDDLE, **man), 1)
    assert f["tier"] == "check" and f["trusted_call"] is False
    assert "exon ORF15 of RPGR" in f["reasons"][0] and "another sequence than the person has" in f["reasons"][0]
    edge = _classify(row(**{**ORF15_MIDDLE, "pos": 38_287_100}, **man), 1)  # the same exon, outside its middle
    assert (edge["tier"], edge["trusted_call"]) == ("act", True)


def test_where_a_call_lies_never_lifts_it_and_the_other_levels_keep_their_place():
    common = _classify(row(**GBA1_EXON10, af_gnomad=0.2), 1)  # too common: still a review row, and it says where it lies
    assert common["tier"] == "review" and common["trusted_call"] is False
    assert any("nearly identical" in r for r in common["reasons"])
    low = _classify(row(**GBA1_EXON10, gq=5), 1)  # a low-quality call is set aside for its quality first
    assert low["tier"] == "check" and low["reasons"][0].startswith("call quality")
    assert any("nearly identical" in r for r in low["reasons"])
    risk = _classify(row(**GBA1_EXON10, sig="risk", is_plp=False), 1)
    assert risk["tier"] == "info" and any("nearly identical" in r for r in risk["reasons"])


def test_a_partner_in_such_a_stretch_is_no_second_hit():
    from genomemo.screen import _phase_pairs

    # two heterozygous alleles 200 bases apart that the reads put on different copies; the second lies in the stretch
    con = _read_phase({(155_234_500, "A", "G"): (0, 155_234_500), (155_234_700, "C", "T"): (1, 155_234_500)})
    a = row(pos=155_234_500, phased=False, ps=None)
    b = row(pos=155_234_700, ref="C", alt="T", phased=False, ps=None)
    _phase_pairs(con, "S", [a, b])
    first, second = _classify(a, 2), _classify(b, 2)
    assert (first["tier"], first["pattern"]) == ("look", "two_variants_phase_unknown")  # not a disease genotype
    assert second["tier"] == "check"
