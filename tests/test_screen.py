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


def _splice_con(rows):
    """An in-memory lake with the given `splice_pred` rows: (chrom, pos, ref, alt, gene, transcript, score, kind,
    region, in_cds, status)."""
    import duckdb

    con = duckdb.connect()
    con.execute("""CREATE TABLE splice_pred (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gene VARCHAR,
                   transcript_id VARCHAR, ds_max DOUBLE, ds_max_kind VARCHAR, region VARCHAR, in_cds BOOLEAN,
                   status VARCHAR, tool VARCHAR, tool_version VARCHAR)""")
    for r in rows:
        con.execute("INSERT INTO splice_pred VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'SpliceAI', '1.3.1')", r)
    return con


def test_a_pathogenic_record_that_leaves_the_protein_unchanged_says_what_the_splice_prediction_shows():
    """A synonymous or intronic P/LP record shows nothing that makes it pathogenic: the row takes the local splice
    prediction and one reason. The level, the pattern and every other reason stay as they were."""
    from genomemo.screen import _splice_notes, protein_unchanged

    quiet = {"impact": "LOW", "consequence": "synonymous", "clinvar_consequence": "synonymous_variant", "moi_set": ["AD"]}
    rows = [row(**quiet, pos=10),                                   # scored high
            row(**quiet, pos=20),                                   # scored low
            row(**quiet, pos=30),                                   # no prediction
            row(pos=40, moi_set=["AD"]),                            # a missense: scored, nothing said
            row(**quiet, pos=50, sig="VUS", is_plp=False),          # not read as pathogenic: nothing said
            row(**quiet, pos=60),                                   # scored, but outside what is read (a UTR exon)
            row(**quiet, pos=70, gene="GENE2", transcript_id="T2")]  # an allele in two genes: its own gene's score
    before = [_classify(r, 1) for r in rows]
    found = [_classify(r, 1) for r in rows]
    con = _splice_con([("chr1", 10, "A", "G", "GENE1", "T", 0.73, "donor_loss", "exon", True, "scored"),
                       ("chr1", 20, "A", "G", "GENE1", "T", 0.03, "acceptor_gain", "exon", True, "scored"),
                       ("chr1", 30, "A", "G", "GENE1", "T", None, None, "exon", True, "not_scored"),
                       ("chr1", 40, "A", "G", "GENE1", "T", 0.55, "donor_gain", "donor_region", False, "scored"),
                       ("chr1", 50, "A", "G", "GENE1", "T", 0.90, "donor_loss", "exon", True, "scored"),
                       ("chr1", 60, "A", "G", "GENE1", "T", 0.80, "donor_loss", "exon", False, "scored"),
                       ("chr1", 70, "A", "G", "GENE1", "T", 0.05, "donor_loss", "exon", True, "scored"),
                       ("chr1", 70, "A", "G", "GENE2", "T2", 0.41, "acceptor_loss", "acceptor_region", False, "scored")])
    details = _splice_notes(con, found)
    by = {f["pos"]: f for f in found}
    assert by[10]["reasons"][-1] == "protein unchanged, splice prediction 0.73 (donor_loss)"
    assert (by[10]["splice_score"], by[10]["splice_change"], by[10]["splice_region"], by[10]["splice_tool"]) == \
        (0.73, "donor_loss", "exon", "SpliceAI 1.3.1")
    assert by[20]["reasons"][-1] == "protein unchanged, no predicted splice effect (0.03)"
    assert by[30]["reasons"][-1] == "protein unchanged, no splice prediction" and by[30]["splice_score"] is None
    assert by[40]["splice_score"] == 0.55 and not any(r.startswith("protein unchanged") for r in by[40]["reasons"])
    assert by[50]["splice_score"] == 0.90 and not any(r.startswith("protein unchanged") for r in by[50]["reasons"])
    assert by[60]["splice_score"] is None and by[60]["reasons"][-1] == "protein unchanged, no splice prediction"
    assert by[70]["splice_score"] == 0.41 and by[70]["reasons"][-1] == "protein unchanged, splice prediction 0.41 (acceptor_loss)"
    assert details == {"table": True, "min_score": 0.2, "rows_scored": 5, "protein_unchanged": 5, "predicted": 2,
                       "no_predicted_effect": 1, "not_assessed": 2}
    for b, f in zip(before, found, strict=True):
        assert (b["tier"], b["pattern"]) == (f["tier"], f["pattern"])
        assert f["reasons"][: len(b["reasons"])] == b["reasons"]
    # what counts as "leaves the protein as it is": both descriptions must agree, and no description is not a yes
    assert protein_unchanged({"impact": "MODIFIER", "consequence": "intron", "clinvar_consequence": "intron_variant"})
    assert protein_unchanged({"impact": None, "consequence": "intron_variant", "clinvar_consequence": "intron_variant"})
    assert not protein_unchanged({"impact": "LOW", "consequence": "synonymous", "clinvar_consequence": "missense_variant"})
    assert not protein_unchanged({"impact": "HIGH", "consequence": "synonymous&splice_donor", "clinvar_consequence": None})
    assert not protein_unchanged({"impact": None, "consequence": "splice_donor_variant", "clinvar_consequence": "splice_donor_variant"})
    assert not protein_unchanged({"impact": None, "consequence": None, "clinvar_consequence": ""})


def test_without_splice_predictions_the_row_says_none_was_made_and_a_mild_allele_is_left_alone():
    import duckdb

    from genomemo.screen import _splice_notes

    quiet = {"impact": "MODIFIER", "consequence": "intron", "clinvar_consequence": "intron_variant"}
    found = [_classify(row(**quiet), 1), {**_classify(row(**quiet, pos=2), 1), "mild_allele": "an_entry"}]
    details = _splice_notes(duckdb.connect(), found)
    assert details["table"] is False and details["not_assessed"] == 1 and details["protein_unchanged"] == 1
    assert found[0]["reasons"][-1] == "protein unchanged, no splice prediction"
    assert not any(r.startswith("protein unchanged") for r in found[1]["reasons"])
    assert all(f["splice_score"] is None and "splice_tool" in f for f in found)


X = {"chrom": "chrX", "pos": 30_000_000, "moi_set": ["XL"]}


def test_an_x_linked_reading_is_named_by_how_many_copies_carry_the_variant():
    """X-linked is not "dominant": a woman with one copy may be a carrier only, a man has no second copy. The
    pattern says which case it is; the level is the one the dominant rules give, as before."""
    woman = _classify(row(**X, copies=2), 1)
    assert (woman["tier"], woman["pattern"], woman["moi"]) == ("act", "x_linked_het", "XL")
    assert woman["reasons"][0].startswith("X-linked condition, one of two copies")
    man = _classify(row(**X, zygosity="hemi", gt="1", copies=1), 1)
    assert (man["tier"], man["pattern"]) == ("act", "hemizygous")
    assert man["reasons"][0].startswith("X-linked condition, and there is one copy of the X chromosome here")
    both = _classify(row(**X, zygosity="hom", gt="1/1", copies=2), 1)
    assert (both["tier"], both["pattern"]) == ("act", "x_linked_hom")
    assert both["reasons"][0] == "X-linked condition, and both copies carry the variant"
    # a caller that writes a man's chrX with two alleles: still his one copy
    assert tier(**X, zygosity="hom", gt="1/1", copies=1) == ("act", "hemizygous")
    # the sex is not registered: a heterozygous call has two copies to show; "1/1" may be a woman's two or a man's one
    assert tier(**X, copies=None) == ("act", "x_linked_het")
    assert tier(**X, zygosity="hom", gt="1/1", copies=None) == ("act", "x_linked_hom")
    # the same level rules as a dominant reading
    assert tier(**X, copies=2, stars=1) == ("look", "x_linked_het")
    assert tier(**X, copies=2, low_penetrance=True) == ("look", "x_linked_het")
    common = _classify(row(**X, copies=2, af_gnomad=0.002), 1)
    assert (common["tier"], common["pattern"]) == ("look", "x_linked_het")
    assert "population frequency 0.002 is high for a fully penetrant X-linked condition" in common["reasons"]
    # a man's heterozygous call there is an artefact whatever the gene
    assert tier(**X, copies=1) == ("check", "x_linked_het")


def test_only_a_purely_x_linked_mode_takes_the_x_linked_patterns():
    # a gene with a dominant condition beside the X-linked one: one copy has an effect either way
    assert tier(**{**X, "moi_set": ["AD", "XL"]}, copies=2) == ("act", "dominant")
    # with a recessive one beside it, the reading stays open for one copy and is the disease genotype for none left
    assert tier(**{**X, "moi_set": ["AR", "XL"]}, copies=2) == ("look", "dominant_or_recessive")
    assert tier(**{**X, "moi_set": ["AR", "XL"]}, zygosity="hemi", gt="1", copies=1) == ("act", "biallelic")
    # the record's own condition decides before the gene
    assert tier(**{**X, "moi_set": ["AD", "XL"]}, moi_condition=["XL"], copies=2) == ("act", "x_linked_het")


def test_condition_level_inheritance_overrides_gene_level():
    assert tier(moi_set=["AD", "AR"], moi_condition=["AR"]) == ("carrier", "carrier")


def test_mixed_inheritance_single_copy_is_not_act():
    assert tier(moi_set=["AD", "AR"]) == ("look", "dominant_or_recessive")


TWO_MODE = {"moi_set": ["AD", "AR"], "moi_condition": ["AR"]}  # the record names a recessive condition only


@pytest.mark.parametrize(("guard", "words"), [
    ("haploinsufficient", "ClinGen scores this gene as haploinsufficient"),
    ("dominant_lof_records", "this is a loss-of-function variant, and ClinVar holds another one"),
    ("dominant_other_records", "another variant of this gene that is not a loss of function"),
])
def test_one_copy_is_not_carrier_status_only_where_one_copy_may_not_be_harmless(guard, words):
    assert tier(**TWO_MODE) == ("carrier", "carrier")  # without a guard: as the record's conditions say
    f = _classify(row(**TWO_MODE, moi_guard=guard), 1)
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"], f["moi_guard"]) == (
        "look", "dominant_or_recessive", "AD,AR", "gene", guard)
    assert any(r.startswith("one copy found; the record names a recessive condition only, but") and words in r
               and r.endswith("not read as carrier status only") for r in f["reasons"])


def test_the_guard_only_lifts_a_carrier_reading():
    guard = {**TWO_MODE, "moi_guard": "haploinsufficient"}
    # both copies, and two variants of unknown phase or on different copies, keep their reading
    for over, expect in [({"zygosity": "hom"}, ("act", "biallelic")),
                         ({"phase": "in_trans"}, ("act", "two_variants_in_trans")),
                         ({}, ("look", "two_variants_phase_unknown"))]:
        f = _classify(row(**guard, **over), 1 if "zygosity" in over else 2)
        assert (f["tier"], f["pattern"], f["moi_guard"], f["moi_source"]) == (*expect, None, "condition")
    # two variants on one copy are one affected copy: lifted like a single one, and the reason says which
    f = _classify(row(**guard, phase="in_cis"), 2)
    assert (f["tier"], f["pattern"], f["moi_guard"]) == ("look", "dominant_or_recessive", "haploinsufficient")
    assert any(r.startswith("two variants on the same copy, so one affected copy; the record names") for r in f["reasons"])
    # a gene with recessive conditions only is never guarded, and a guard does not undo the other rules
    assert tier(moi_guard="haploinsufficient", moi_condition=["AR"]) == ("carrier", "carrier")
    assert _classify(row(**guard, gq=5), 1)["tier"] == "check"
    assert _classify(row(**guard, stars=0), 1)["tier"] == "review"
    # a recessive founder allele at a few per cent is not "too common" because of the guard
    assert _classify(row(**guard, af_gnomad_eas=0.02), 1)["tier"] == "look"
    assert tier(moi_set=["AD", "AR"], af_gnomad_eas=0.02) == ("review", "dominant_or_recessive")  # the gene-level reading


def _guard_lake(records, dosage=None):
    """A lake for `_recessive_guard`: ClinVar records of gene G (stars, consequence, ref, alt, MONDO ids), GenCC
    with one recessive and one dominant disease of G, and ClinGen scores when `dosage` is given."""
    import duckdb

    con = duckdb.connect()
    con.execute("""CREATE TABLE clinvar (gene VARCHAR, is_plp BOOLEAN, stars INTEGER, consequence VARCHAR, ref VARCHAR,
        alt VARCHAR, disease_ids VARCHAR)""")
    for stars, consequence, ref, alt, ids in records:
        con.execute("INSERT INTO clinvar VALUES ('G', true, ?, ?, ?, ?, ?)",
                    [stars, consequence, ref, alt, "|".join(f"MONDO:MONDO:{i},MedGen:C{i}" for i in ids)])
    con.execute("CREATE TABLE gene_disease (gene VARCHAR, moi VARCHAR, classification VARCHAR, disease_id VARCHAR)")
    con.execute("INSERT INTO gene_disease VALUES ('G', 'AR', 'Definitive', 'MONDO:0000001'), ('G', 'AD', 'Strong', 'MONDO:0000002')")
    if dosage is not None:
        con.execute("CREATE TABLE gene_dosage (gene VARCHAR, hi_score INTEGER)")
        con.execute("INSERT INTO gene_dosage VALUES ('G', ?)", [dosage])
    return con


def _guarded(records, dosage=None, **over):
    from genomemo.screen import _recessive_guard

    r = row(gene="G", **{**TWO_MODE, **over})
    details = _recessive_guard(_guard_lake(records, dosage), [r])
    return r.get("moi_guard"), details


LOF_DOMINANT = (1, "frameshift_variant", "AG", "A", ["0000002"])  # a loss of function under the dominant disease only
MISSENSE_DOMINANT = (2, "missense_variant", "A", "G", ["0000002"])


def test_a_record_of_the_same_kind_under_a_dominant_condition_only_sets_the_carrier_reading_aside():
    lof, missense = {"clinvar_lof": True}, {"clinvar_lof": False}
    assert _guarded([LOF_DOMINANT], **lof)[0] == "dominant_lof_records"
    assert _guarded([MISSENSE_DOMINANT], **missense)[0] == "dominant_other_records"
    # the kind must be the same: a dominant missense says nothing about a loss of function, and the reverse
    assert _guarded([MISSENSE_DOMINANT], **lof)[0] is None and _guarded([LOF_DOMINANT], **missense)[0] is None
    # this project's own consequence counts where ClinVar gives none
    assert _guarded([LOF_DOMINANT], clinvar_lof=False, impact="HIGH")[0] == "dominant_lof_records"
    # a record without a star, one that names the recessive disease too, and one whose condition GenCC does not
    # hold for the gene are no evidence
    for record in [(0, "nonsense", "A", "T", ["0000002"]), (2, "nonsense", "A", "T", ["0000001", "0000002"]),
                   (2, "nonsense", "A", "T", ["0000009"])]:
        assert _guarded([record], **lof) == (None, {"dosage": False, "checked": 1, "guarded": 0, "by": {}})
    # where ClinVar gives no consequence, a change of length that shifts the frame is a loss of function
    assert _guarded([(1, "", "AG", "A", ["0000002"])], **lof)[0] == "dominant_lof_records"
    assert _guarded([(1, "", "AGGT", "A", ["0000002"])], **lof)[0] is None


def test_a_gene_clingen_scores_as_haploinsufficient_is_never_read_as_carrier_status_only():
    assert _guarded([], dosage=3, clinvar_lof=False) == (
        "haploinsufficient", {"dosage": True, "checked": 1, "guarded": 1, "by": {"haploinsufficient": 1}})
    assert _guarded([], dosage=30, clinvar_lof=True)[0] is None  # "associated with a recessive phenotype" is no guard
    # without the scores in the lake the rule is not applied, and the run says so
    assert _guarded([], clinvar_lof=True) == (None, {"dosage": False, "checked": 1, "guarded": 0, "by": {}})


def test_the_guard_looks_only_at_rows_it_could_change():
    from genomemo.screen import _recessive_guard

    con = _guard_lake([LOF_DOMINANT, MISSENSE_DOMINANT], dosage=3)
    rows = [row(gene="G", moi_set=["AR"], moi_condition=["AR"]),             # a gene with recessive conditions only
            row(gene="G", moi_set=["AD", "AR"], moi_condition=["AD", "AR"]),  # the record names both
            row(gene="G", moi_set=["AD", "AR"], moi_condition=None),          # no condition matched: the gene's reading
            row(gene="G", **TWO_MODE, is_plp=False, sig="conflicting"),
            row(gene="G", **TWO_MODE, mild=object())]                         # a listed mild allele is read by its entry
    assert _recessive_guard(con, rows)["checked"] == 0
    assert not any("moi_guard" in r for r in rows)


def _condition_modes(gencc, *ids, gene="G"):
    """The modes the screen reads for a ClinVar record of `gene` that names the MONDO ids `ids`, from GenCC rows
    given as (gene, mode, classification, MONDO id); None when no row is read."""
    import duckdb

    from genomemo.screen import MOI_CONDITION_SQL

    con = duckdb.connect()
    con.execute("CREATE TABLE gene_disease (gene VARCHAR, moi VARCHAR, classification VARCHAR, disease_id VARCHAR)")
    con.executemany("INSERT INTO gene_disease VALUES (?, ?, ?, ?)", [(g, m, c, f"MONDO:{d}") for g, m, c, d in gencc])
    con.execute("CREATE TABLE v AS SELECT ? AS gene, ? AS disease_ids",
                [gene, "|".join(f"MONDO:MONDO:{i},MedGen:C{i}" for i in ids)])
    return con.execute(f"SELECT {MOI_CONDITION_SQL.format(a='v')} FROM v").fetchone()[0]


GROUP_AD = ("G", "AD", "Supportive", "0000005")  # a disease group's mode, given to each of the group's genes


def test_a_supportive_row_cannot_tell_a_gene_curated_as_recessive_that_one_copy_has_an_effect():
    gencc = [("G", "AR", "Definitive", "0000001"), GROUP_AD]
    assert _condition_modes(gencc, "0000005") is None  # nothing read: the gene's own modes follow, and they are recessive
    assert _condition_modes(gencc, "0000001", "0000005") == ["AR"]
    assert _condition_modes([("G", "AR", "Definitive", "0000001"), ("G", "SD", "Supportive", "0000005")], "0000005") is None
    # end to end: one copy in such a gene is carrier status, read from the gene
    assert tier(moi_set=["AR"], moi_condition=_condition_modes(gencc, "0000005")) == ("carrier", "carrier")


def test_a_recessive_supportive_row_for_another_disease_is_read_as_it_is():
    """It claims nothing more than the curated rows do, and the disease can be a second, recessive one of the gene:
    leaving it out would read the record by the gene's dominant disease."""
    gencc = [("G", "AD", "Strong", "0000002"), ("G", "AR", "Supportive", "0000005")]
    assert _condition_modes(gencc, "0000005") == ["AR"]
    assert _condition_modes(gencc, "0000002", "0000005") == ["AD", "AR"]
    assert _condition_modes([("G", "XL", "Definitive", "0000001"), ("G", "AR", "Supportive", "0000005")], "0000005") == ["AR"]


def test_a_supportive_row_is_read_with_a_kind_of_inheritance_the_curated_rows_give_the_gene():
    gencc = [("G", "AR", "Definitive", "0000001"), ("G", "AD", "Moderate", "0000002"), GROUP_AD]
    assert _condition_modes(gencc, "0000005") == ["AD"]
    assert _condition_modes(gencc, "0000001", "0000005") == ["AD", "AR"]
    # dominant and semidominant are one kind: in both, one copy has an effect
    assert _condition_modes([("G", "AR", "Definitive", "0000001"), ("G", "SD", "Strong", "0000002"), GROUP_AD], "0000005") == ["AD"]
    # X-linked is a kind of its own
    assert _condition_modes([("G", "XL", "Definitive", "0000001"), GROUP_AD], "0000005") is None
    assert _condition_modes([("G", "XL", "Definitive", "0000001"), ("G", "XL", "Supportive", "0000005")], "0000005") == ["XL"]


def test_a_supportive_row_is_read_in_a_gene_without_a_curated_row():
    assert _condition_modes([GROUP_AD], "0000005") == ["AD"]
    # a Limited row is no curated row: it gives no mode and does not silence the Supportive one
    assert _condition_modes([GROUP_AD, ("G", "AR", "Limited", "0000001")], "0000005") == ["AD"]
    assert _condition_modes([("G", "AR", "Limited", "0000001")], "0000001") is None
    # another gene's curated rows say nothing about this gene
    assert _condition_modes([GROUP_AD, ("H", "AR", "Definitive", "0000001")], "0000005") == ["AD"]
    assert _condition_modes([GROUP_AD, ("H", "AR", "Definitive", "0000005")], "0000005") == ["AD"]


def test_where_curated_rows_name_the_disease_a_supportive_row_that_contradicts_them_is_not_read():
    # the gene has a dominant disease too, but for this disease the curated rows say recessive
    gencc = [("G", "AR", "Definitive", "0000001"), ("G", "AD", "Strong", "0000002"), ("G", "AD", "Supportive", "0000001")]
    assert _condition_modes(gencc, "0000001") == ["AR"]
    assert _condition_modes(gencc, "0000001", "0000002") == ["AD", "AR"]
    # one that says the same about one copy is read: nothing is lowered where the sources agree
    agree = [("G", "SD", "Strong", "0000001"), ("G", "AD", "Supportive", "0000001")]
    assert _condition_modes(agree, "0000001") == ["AD", "SD"]
    assert tier(moi_set=["SD"], moi_condition=_condition_modes(agree, "0000001")) == ("act", "dominant")
    # curated rows that differ among themselves are all read, and the Supportive row beside the one it agrees with
    assert _condition_modes([*gencc, ("G", "SD", "Moderate", "0000001")], "0000001") == ["AD", "AR", "SD"]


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


# --- listed mild alleles (panels/mild_alleles.yaml): read by their entry, not by the general rules

GJB2 = {"chrom": "chr13", "gene": "GJB2", "genes": ["GJB2"], "moi_set": ["AD", "AR"], "moi_condition": ["AD", "AR"]}
CFTR = {"chrom": "chr7", "gene": "CFTR", "genes": ["CFTR"], "moi_set": ["AR"]}
DISPUTED = {"sig": "conflicting", "is_plp": False, "conflicting_with_plp": True, "stars": 1, "vtype": "ins",
            "clnsigconf": "Pathogenic(1)|Uncertain_significance(2)"}  # fmt: skip
V37I = {**GJB2, "pos": 20189473, "ref": "C", "alt": "T", "variation_id": 17023, "stars": 3}
M34T = {**GJB2, "pos": 20189481, "ref": "A", "alt": "G", "variation_id": 17000, "stars": 3}
GJB2_SEVERE = {**GJB2, "pos": 20189346, "ref": "AG", "alt": "A", "variation_id": 500, "vtype": "del"}  # not on the list
TG12 = {**CFTR, "pos": 117548630, "ref": "T", "alt": "G", "variation_id": 178713}
TG11 = {**CFTR, "pos": 117548628, "ref": "GTT", "alt": "G", "variation_id": 242535, "vtype": "del"}
TG13_A = {**CFTR, **DISPUTED, "pos": 117548629, "ref": "T", "alt": "TG", "variation_id": 439049}
TG13_B = {**CFTR, **DISPUTED, "pos": 117548630, "ref": "T", "alt": "TG", "variation_id": 802357}
TG13_OWN = {**CFTR, "pos": 117548630, "ref": "T", "alt": "GTG", "variation_id": 818605}  # ClinVar's record of TG13-5T
CFTR_SEVERE = {**CFTR, "pos": 117559590, "ref": "ATCT", "alt": "A", "variation_id": 501, "vtype": "del"}  # not on the list


def _screened(*carried, clinvar_only=(TG13_OWN,), phase=None, tract=None):
    """The screen's findings for a sample that carries `carried`, keyed 'pos ref>alt', and the details of the
    mild-allele pass. The lake holds the calls and one ClinVar record per row (plus `clinvar_only`); `phase`:
    {(pos, ref, alt): (hap, set)} as read-backed phase; `tract`: the sample's `cftr_tract` row (status, alleles,
    counts {allele: n}), CFTR's 5T tract counted in the reads."""
    import duckdb

    from genomemo.screen import _findings

    con = duckdb.connect()
    con.execute("CREATE TABLE calls (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, zygosity VARCHAR)")
    con.execute("""CREATE TABLE clinvar (variation_id INTEGER, rsid VARCHAR, gene VARCHAR, sig VARCHAR, is_plp BOOLEAN,
        stars INTEGER, clnsig VARCHAR, clnsigconf VARCHAR, review_status VARCHAR, conditions VARCHAR, chrom VARCHAR,
        pos INTEGER, ref VARCHAR, alt VARCHAR, genes VARCHAR[], conflicting_with_plp BOOLEAN, low_penetrance BOOLEAN,
        consequence VARCHAR, af_max_legacy DOUBLE, disease_ids VARCHAR)""")
    rows = [row(**r) for r in carried]
    for r in rows:
        con.execute("INSERT INTO calls VALUES ('S', ?, ?, ?, ?, ?)", [r["chrom"], r["pos"], r["ref"], r["alt"], r["zygosity"]])
    for r in [*rows, *(row(**r) for r in clinvar_only)]:
        con.execute("INSERT INTO clinvar VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, NULL)", [
            r["variation_id"], r["rsid"], r["gene"], r["sig"], r["is_plp"], r["stars"], r["clnsig"], r["clnsigconf"],
            r["review_status"], r["conditions"], r["chrom"], r["pos"], r["ref"], r["alt"], r["genes"],
            r["conflicting_with_plp"], r["low_penetrance"], r["clinvar_consequence"], r["af_max_legacy"]])  # fmt: skip
    if tract is not None:  # what a row made from the reads alone is annotated with
        con.execute("""CREATE TABLE csq (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gene VARCHAR,
            consequence VARCHAR, impact VARCHAR, aa_change VARCHAR, dna_change VARCHAR, transcript_id VARCHAR)""")
        con.execute("""CREATE TABLE gene_moi (gene VARCHAR, moi_set VARCHAR[], in_acmg_sf BOOLEAN, acmg_rules VARCHAR[],
            acmg_conditions VARCHAR)""")
        con.execute("INSERT INTO gene_moi VALUES ('CFTR', ['AR'], false, NULL, NULL), ('GJB2', ['AD', 'AR'], false, NULL, NULL)")
        con.execute("CREATE TABLE gene_disease (gene VARCHAR, moi VARCHAR, classification VARCHAR, disease_id VARCHAR)")
        con.execute("""CREATE TABLE cftr_tract (sample VARCHAR, status VARCHAR, alleles VARCHAR[],
            counts STRUCT(allele VARCHAR, n INTEGER)[], n_fragments INTEGER)""")
        counts = [{"allele": a, "n": n} for a, n in (tract.get("counts") or {}).items()]
        con.execute("INSERT INTO cftr_tract VALUES ('S', ?, ?, ?, ?)",
                    [tract["status"], tract.get("alleles") or [], counts, sum(c["n"] for c in counts)])  # fmt: skip
    if phase:
        con.execute("CREATE TABLE phase_summary (sample VARCHAR, status VARCHAR, chromosomes VARCHAR[])")
        con.execute("INSERT INTO phase_summary VALUES ('S', 'ok', ?)", [sorted({r["chrom"] for r in rows})])
        con.execute("CREATE TABLE phase (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, hap TINYINT, ps BIGINT)")
        for r in rows:
            if (r["pos"], r["ref"], r["alt"]) in phase:
                hap, ps = phase[(r["pos"], r["ref"], r["alt"])]
                con.execute("INSERT INTO phase VALUES ('S', ?, ?, ?, ?, ?, ?)", [r["chrom"], r["pos"], r["ref"], r["alt"], hap, ps])
    findings, details, _ = _findings(con, "S", rows)
    return {f"{f['pos']} {f['ref']}>{f['alt']}": f for f in findings}, details


def _one(*carried, **kw):
    findings, _ = _screened(*carried, **kw)
    assert len(findings) == 1
    return next(iter(findings.values()))


def test_one_copy_of_a_listed_mild_allele_is_carrier_status_whatever_its_frequency_and_the_gene_s_other_modes():
    common = {**V37I, "af_gnomad_eas": 0.045, "af_gnomad": 0.09}  # the second: a made-up source above every cut-off
    f = _one(common)
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"]) == ("carrier", "carrier", "AR", "mild_allele_list")
    assert (f["mild_allele"], f["mild_case"], f["mild_partner"], f["common"]) == ("gjb2_v37i", "one_copy", None, False)
    assert f["reasons"][0].startswith("listed mild allele (p.Val37Ile)")
    # the general rules, which the entry replaces: the gene's dominant conditions and the frequency
    general = _classify(row(**common), 1)
    assert (general["tier"], general["pattern"], general["common"]) == ("review", "dominant_or_recessive", True)
    assert _classify(row(**{**V37I, "af_gnomad_eas": 0.045}), 1)["tier"] == "review"  # at 1%, as the gene is two-mode


def test_both_copies_of_a_listed_mild_allele_are_worth_a_look_and_never_the_classic_genotype():
    f = _one({**V37I, "zygosity": "hom", "gt": "1/1"})
    assert (f["tier"], f["pattern"], f["mild_case"]) == ("look", "biallelic", "two_copies")
    assert any("usually a mild one" in r for r in f["reasons"])
    f = _one({**TG12, "zygosity": "hom", "gt": "1/1"})
    assert (f["tier"], f["pattern"], f["mild_allele"]) == ("look", "biallelic", "cftr_tg12_5t")
    assert _classify(row(**{**TG12, "zygosity": "hom"}), 1)["tier"] == "act"  # what the general rule made of it


def test_one_copy_of_every_5t_allele_is_listed_at_the_carrier_level():
    f = _one(TG11)
    assert (f["tier"], f["pattern"], f["mild_allele"], f["mild_case"]) == ("carrier", "carrier", "cftr_tg11_5t", "one_copy")
    assert _one(TG12)["tier"] == "carrier"
    f = _one({**TG11, "zygosity": "hom", "gt": "1/1"})
    assert (f["tier"], f["mild_case"]) == ("look", "two_copies")


def test_an_allele_the_caller_spells_in_two_records_is_one_row_that_shows_the_allele_s_own_clinvar_record():
    findings, details = _screened(TG13_A, TG13_B)
    assert list(findings) == ["117548630 T>TG"] and details["merged_records"] == 1 and details["matched"] == ["cftr_tg13_5t"]
    f = findings["117548630 T>TG"]
    assert (f["tier"], f["pattern"], f["mild_allele"], f["mild_case"]) == ("carrier", "carrier", "cftr_tg13_5t", "one_copy")
    assert (f["variation_id"], f["sig"], f["stars"], f["clnsigconf"]) == (818605, "P", 2, None)
    assert any("chr7:117548629 T>TG + chr7:117548630 T>TG" in r for r in f["reasons"])
    # ClinVar's own spelling of the allele is read the same way, with nothing to merge
    f = _one(TG13_OWN, clinvar_only=())
    assert (f["tier"], f["mild_allele"], f["variation_id"]) == ("carrier", "cftr_tg13_5t", 818605)


def test_one_record_of_the_two_alone_is_not_the_allele():
    findings, details = _screened(TG13_A)  # the repeat with twelve TG and six T: no listed allele
    f = findings["117548629 T>TG"]
    assert (f["tier"], f["pattern"], f["mild_allele"]) == ("review", "conflicting", None) and details["matched"] == []
    # two copies of the first record, one of the second: one copy of the allele, and the first record stays
    findings, details = _screened({**TG13_A, "zygosity": "hom", "gt": "1/1"}, TG13_B)
    assert details["merged_records"] == 0
    assert (findings["117548630 T>TG"]["tier"], findings["117548630 T>TG"]["mild_case"]) == ("carrier", "one_copy")
    kept = findings["117548629 T>TG"]
    assert kept["tier"] == "review" and any("part of the listed mild allele TG13-5T" in r for r in kept["reasons"])


def test_a_listed_mild_allele_beside_another_pathogenic_variant_is_a_pair_worth_a_look_never_act():
    findings, _ = _screened(TG12, CFTR_SEVERE)
    mild_row, other = findings["117548630 T>G"], findings["117559590 ATCT>A"]
    assert (mild_row["tier"], mild_row["pattern"], mild_row["mild_case"]) == ("look", "two_variants_phase_unknown", "with_another")
    assert (other["tier"], other["pattern"]) == ("look", "two_variants_phase_unknown")
    assert (other["mild_allele"], other["mild_partner"], other["mild_case"]) == (None, "cftr_tg12_5t", "with_another")
    assert any("listed mild allele (TG12-5T)" in r for r in other["reasons"])
    # a gene that also has dominant conditions: the other variant is read as one of a pair, not on its own
    findings, _ = _screened(V37I, GJB2_SEVERE)
    other = findings["20189346 AG>A"]
    assert (other["tier"], other["pattern"], other["mild_partner"]) == ("look", "two_variants_phase_unknown", "gjb2_v37i")
    assert findings["20189473 C>T"]["tier"] == "look"
    assert _classify(row(**GJB2_SEVERE), 2)["pattern"] == "dominant_or_recessive"  # without a listed partner


def test_in_trans_with_a_listed_mild_allele_is_not_the_classic_disease_genotype():
    snv = {**GJB2, "pos": 20189600, "ref": "G", "alt": "A", "variation_id": 502}  # not on the list, 127 bases away
    trans = {(20189473, "C", "T"): (0, 1), (20189600, "G", "A"): (1, 1)}
    findings, _ = _screened(V37I, snv, phase=trans)
    for f in findings.values():
        assert (f["tier"], f["pattern"], f["phase"]) == ("look", "two_variants_in_trans", "in_trans")
    # on the same copy: one affected copy
    findings, _ = _screened(V37I, snv, phase={(20189473, "C", "T"): (1, 1), (20189600, "G", "A"): (1, 1)})
    assert {(f["tier"], f["pattern"]) for f in findings.values()} == {("carrier", "two_variants_in_cis")}
    # two variants that are not on the list keep their reading with a listed allele beside them
    third = {**GJB2, "pos": 20189700, "ref": "C", "alt": "A", "variation_id": 503}
    findings, _ = _screened(V37I, snv, third, phase={**trans, (20189700, "C", "A"): (0, 1)})
    assert (findings["20189600 G>A"]["tier"], findings["20189700 C>A"]["tier"]) == ("act", "act")
    assert findings["20189473 C>T"]["tier"] == "look"


def test_two_different_listed_alleles_are_their_own_case():
    findings, _ = _screened(V37I, M34T)
    assert {f["mild_case"] for f in findings.values()} == {"with_mild"}
    assert {f["tier"] for f in findings.values()} == {"look"}
    assert {f["mild_allele"] for f in findings.values()} == {"gjb2_v37i", "gjb2_m34t"}


def test_an_entry_clinvar_no_longer_calls_pathogenic_is_not_applied_and_is_named():
    downgraded = {**V37I, "sig": "VUS", "is_plp": False, "conflicting_with_plp": True, "af_gnomad_eas": 0.045}
    findings, details = _screened(downgraded)
    f = findings["20189473 C>T"]
    assert (f["mild_allele"], f["pattern"], f["tier"]) == (None, "conflicting", "review")
    assert "gjb2_v37i" in details["inactive"] and details["matched"] == []


def test_a_listed_allele_still_needs_a_sound_call():
    f = _one({**V37I, "gq": 10})
    assert (f["tier"], f["mild_allele"]) == ("check", "gjb2_v37i")


# --- CFTR's 5T tract counted in the reads (`cftr_tract`): a second reading of the three CFTR entries

OWN_5T = (TG13_OWN, TG12, TG11)  # each entry's own ClinVar record, so that every entry applies


def _tract(*alleles, n=10, status="called"):
    """A `cftr_tract` row: the two alleles, each counted in `n` fragments."""
    counts: dict[str, int] = {}
    for a in alleles:
        counts[a] = counts.get(a, 0) + n
    return {"status": status, "alleles": list(alleles) if status == "called" else [], "counts": counts}


def test_without_a_count_in_the_reads_a_5t_row_is_read_as_before_and_says_so():
    findings, details = _screened(TG12, clinvar_only=OWN_5T)
    f = findings["117548630 T>G"]
    assert (f["tier"], f["mild_allele"], f["mild_evidence"], f["trusted_call"]) == ("carrier", "cftr_tg12_5t", "vcf", True)
    assert details["tract"] == "not_run"
    findings, details = _screened(TG12, clinvar_only=OWN_5T, tract=_tract(n=3, status="no_call"))
    f = findings["117548630 T>G"]
    assert (f["tier"], f["mild_evidence"], f["tract_fragments"]) == ("carrier", "vcf", None) and details["tract"] == "no_call"
    assert not any("cftr_tract" in r for r in f["reasons"])
    # a GJB2 entry has no second route: nothing changes there
    findings, _ = _screened(V37I, clinvar_only=OWN_5T, tract=_tract("TG11-T7", "TG12-T5"))
    assert findings["20189473 C>T"]["mild_evidence"] is None


def test_two_readings_that_agree_keep_the_row_and_name_the_count_without_calling_it_confirmed():
    findings, details = _screened(TG12, clinvar_only=OWN_5T, tract=_tract("TG11-T7", "TG12-T5", n=9))
    f = findings["117548630 T>G"]
    assert (f["tier"], f["mild_case"], f["mild_evidence"], f["trusted_call"]) == ("carrier", "one_copy", "vcf+reads", True)
    assert (f["tract_fragments"], f["tract_allele_fragments"]) == (18, 9)
    assert any(r.startswith("counted directly in the reads over the repeat") and "not a second test" in r for r in f["reasons"])
    assert not any("confirm" in r for r in f["reasons"])
    assert details["tract"] == "called" and details["evidence"] == {"cftr_tg12_5t": "vcf+reads"}
    two = _screened({**TG12, "zygosity": "hom", "gt": "1/1"}, clinvar_only=OWN_5T, tract=_tract("TG12-T5", "TG12-T5"))[0]
    assert (two["117548630 T>G"]["tier"], two["117548630 T>G"]["mild_evidence"]) == ("look", "vcf+reads")


def test_two_readings_that_differ_are_not_relied_on_and_are_no_second_hit():
    findings, details = _screened(TG12, CFTR_SEVERE, clinvar_only=OWN_5T, tract=_tract("TG11-T7", "TG11-T7"))
    f, other = findings["117548630 T>G"], findings["117559590 ATCT>A"]
    assert (f["tier"], f["trusted_call"], f["mild_evidence"]) == ("check", False, "differ")
    assert any("TG12-5T x1" in r and "TG11-T7/TG11-T7" in r and "neither is relied on" in r for r in f["reasons"])
    # as for a call set aside for where it lies: the other variant is not read alone, and no pair is read as one on
    # each copy (the 5T row takes no part in phase)
    assert (other["tier"], other["pattern"], other["phase"]) == ("look", "two_variants_phase_unknown", "unknown")
    assert details["evidence"] == {"cftr_tg12_5t": "differ"}
    # the same allele in another number of copies differs too
    findings, _ = _screened({**TG12, "zygosity": "hom", "gt": "1/1"}, clinvar_only=OWN_5T, tract=_tract("TG11-T7", "TG12-T5"))
    assert (findings["117548630 T>G"]["tier"], findings["117548630 T>G"]["mild_evidence"]) == ("check", "differ")


def test_a_listed_allele_counted_in_the_reads_alone_is_a_row_from_its_own_record_without_vcf_fields():
    findings, details = _screened(clinvar_only=OWN_5T, tract=_tract("TG11-T7", "TG12-T5", n=11))
    assert list(findings) == ["117548630 T>G"] and details["reads_rows"] == 1
    f = findings["117548630 T>G"]
    assert (f["tier"], f["pattern"], f["mild_allele"], f["mild_case"]) == ("carrier", "carrier", "cftr_tg12_5t", "one_copy")
    assert (f["mild_evidence"], f["trusted_call"], f["zygosity"], f["variation_id"]) == ("reads", True, "het", 178713)
    assert (f["gq"], f["filter"], f["gt"], f["dp"], f["vaf"]) == (None, None, None, 22, 0.5)
    assert (f["tract_fragments"], f["tract_allele_fragments"]) == (22, 11)
    assert any(r.startswith("counted in the reads over the repeat (table cftr_tract: TG11-T7/TG12-T5, 11 of 22") for r in f["reasons"])
    assert any("can read as reference" in r for r in f["reasons"])
    # both copies
    f = _screened(clinvar_only=OWN_5T, tract=_tract("TG11-T5", "TG11-T5"))[0]["117548628 GTT>G"]
    assert (f["tier"], f["pattern"], f["mild_case"], f["zygosity"]) == ("look", "biallelic", "two_copies", "hom")


def test_a_row_from_the_reads_pairs_like_a_vcf_row():
    findings, _ = _screened(CFTR_SEVERE, clinvar_only=OWN_5T, tract=_tract("TG11-T7", "TG12-T5"))
    f, other = findings["117548630 T>G"], findings["117559590 ATCT>A"]
    assert (f["tier"], f["pattern"], f["mild_case"], f["mild_evidence"]) == ("look", "two_variants_phase_unknown", "with_another", "reads")
    assert (other["tier"], other["mild_partner"]) == ("look", "cftr_tg12_5t")
    # two listed alleles, one spelled by the VCF and one counted in the reads alone
    findings, details = _screened(TG12, clinvar_only=OWN_5T, tract=_tract("TG11-T5", "TG12-T5"))
    assert {k: (f["mild_case"], f["mild_evidence"], f["tier"]) for k, f in findings.items()} == {
        "117548630 T>G": ("with_mild", "vcf+reads", "look"), "117548628 GTT>G": ("with_mild", "reads", "look")}
    assert details["evidence"] == {"cftr_tg12_5t": "vcf+reads", "cftr_tg11_5t": "reads"}
    # two versions of one repeat cannot share a copy: one on each, never "phase unknown"
    for f in findings.values():
        assert (f["pattern"], f["phase"], f["phase_source"]) == ("two_variants_in_trans", "in_trans", "same_repeat")
        assert any(r.startswith("two different listed alleles of the one repeat") for r in f["reasons"])
    # the row made from the reads says what the other copy is: another version of the repeat, not the reference
    assert findings["117548628 GTT>G"]["zygosity"] == "het_alt"
    plain = _screened(clinvar_only=OWN_5T, tract=_tract("TG10-T7", "TG12-T5"))[0]["117548630 T>G"]
    assert (plain["zygosity"], plain["tier"], plain["mild_case"]) == ("het_alt", "carrier", "one_copy")
    # a listed allele of another gene beside a 5T allele is no such pair (GJB2's two entries are two positions)
    two = _screened(V37I, M34T)[0]
    assert {f["phase_source"] for f in two.values()} != {"same_repeat"}


def test_another_caller_s_spelling_leaves_its_record_and_the_reads_make_the_row():
    findings, _ = _screened(TG13_A, clinvar_only=OWN_5T, tract=_tract("TG12-T5", "TG12-T6"))
    assert findings["117548629 T>TG"]["tier"] == "review"  # the record the list does not hold keeps its reading
    f = findings["117548630 T>G"]
    assert (f["mild_evidence"], f["tier"]) == ("reads", "carrier")
    assert any("which spell no allele of the list: chr7:117548629 T>TG" in r for r in f["reasons"])


def test_a_count_with_no_listed_allele_adds_nothing():
    findings, details = _screened(clinvar_only=OWN_5T, tract=_tract("TG11-T7", "TG12-T7"))
    assert findings == {} and details["tract"] == "called" and details["reads_rows"] == 0
    findings, _ = _screened(clinvar_only=OWN_5T, tract=_tract("TG10-T5", "TG11-T7"))  # a short T tract the list lacks
    assert findings == {}


# --- the mode an expert panel states for the variant itself (table panel_moi, ingest/erepo.py)

def said(moi, gene="GENE1", text=None, panel="Synthetic VCEP", disease="synthetic disease"):
    """One statement of `panel_moi`, as `_candidates` attaches it to a row (`panel_calls`)."""
    words = {"AR": "Autosomal recessive inheritance", "AD": "Autosomal dominant inheritance",
             "XL": "X-linked inheritance", "SD": "Semidominant inheritance", "MT": "Mitochondrial inheritance",
             "other": "Undetermined mode of inheritance"}  # fmt: skip
    return {"gene": gene, "moi": moi, "panel": panel, "disease": disease, "moi_text": text or words[moi]}


BOTH = {"moi_set": ["AD", "AR"]}  # a gene with a dominant and a recessive disease


def test_a_panel_stated_mode_comes_before_the_record_s_conditions_and_the_gene():
    for conditions in (["AD", "AR"], ["AD"], None):  # the record names both, a dominant one only, or none matched
        f = _classify(row(**BOTH, moi_condition=conditions, panel_calls=[said("AR")]), 1)
        assert (f["tier"], f["pattern"], f["moi"], f["moi_source"]) == ("carrier", "carrier", "AR", "expert_panel")
        assert (f["panel"], f["panel_disease"]) == ("Synthetic VCEP", "synthetic disease")
        assert f["reasons"][0] == ("inheritance as the expert panel states it for this variant: Synthetic VCEP, "
                                   "synthetic disease, Autosomal recessive inheritance")
    # without the statement: as before
    assert tier(**BOTH, moi_condition=["AD", "AR"]) == ("look", "dominant_or_recessive")
    assert _classify(row(**BOTH, moi_condition=["AD"]), 1)["pattern"] == "dominant"
    # the other way round: a record that names a recessive condition only, which the panel classified as dominant
    f = _classify(row(**BOTH, moi_condition=["AR"], panel_calls=[said("AD")]), 1)
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"]) == ("act", "dominant", "AD", "expert_panel")
    # X-linked follows its own pattern, at the level it had
    assert tier(moi_set=["XL"], zygosity="hemi", gt="1", copies=1, panel_calls=[said("XL")]) == ("act", "hemizygous")
    assert tier(**BOTH, zygosity="hom", panel_calls=[said("AR")]) == ("act", "biallelic")


def test_a_listed_mild_allele_is_read_by_its_entry_whatever_the_panel_says():
    f = _one({**V37I, "panel_calls": [said("AD", gene="GJB2")]})
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"]) == ("carrier", "carrier", "AR", "mild_allele_list")
    assert (f["panel"], f["panel_disease"]) == (None, None) and not any("expert panel" in r for r in f["reasons"])
    # the gene's other P/LP allele beside it takes the panel's statement for itself
    findings, _ = _screened(V37I, {**GJB2_SEVERE, "panel_calls": [said("AR", gene="GJB2")]})
    other = findings["20189346 AG>A"]
    assert (other["tier"], other["pattern"], other["moi_source"]) == ("look", "two_variants_phase_unknown", "expert_panel")


@pytest.mark.parametrize("calls", [
    [said("AR"), said("AD", panel="Another VCEP", disease="another disease")],  # two panels, two modes
    [said("MT")], [said("other")],                                              # a mode the screen does not read
    [said("AR", gene="OVERLAPPING")],                                           # a statement under another gene
    [],
])  # fmt: skip
def test_a_statement_is_read_only_when_it_gives_one_mode_the_screen_reads_for_the_row_s_gene(calls):
    from genomemo.screen import stated_mode

    r = row(**BOTH, moi_condition=["AD", "AR"], panel_calls=calls)
    assert stated_mode(r) is None
    f = _classify(r, 1)
    assert (f["pattern"], f["moi_source"], f["panel"]) == ("dominant_or_recessive", "condition", None)
    assert not any("expert panel" in x for x in f["reasons"])


def test_two_statements_of_one_mode_are_read_and_both_named():
    calls = [said("AD", panel="B VCEP", disease="disease b"), said("AD", panel="A VCEP", disease="disease a")]
    f = _classify(row(**BOTH, panel_calls=calls), 1)
    assert (f["pattern"], f["panel"], f["panel_disease"]) == ("dominant", "A VCEP; B VCEP", "disease a; disease b")
    assert f["reasons"][0].endswith("A VCEP, disease a, Autosomal dominant inheritance; B VCEP, disease b, "
                                    "Autosomal dominant inheritance")


def test_a_statement_is_not_read_for_a_record_clinvar_does_not_hold_as_pathogenic():
    f = _classify(row(**BOTH, is_plp=False, sig="conflicting", conflicting_with_plp=True, clnsigconf="P(1)|VUS(1)",
                      panel_calls=[said("AR")]), 1)  # fmt: skip
    assert (f["tier"], f["pattern"], f["panel"]) == ("review", "conflicting", None)


def test_a_dominant_statement_keeps_the_star_frequency_and_penetrance_rules():
    stated = {**BOTH, "moi_condition": ["AR"], "panel_calls": [said("AD")]}
    assert tier(**stated) == ("act", "dominant")
    assert tier(**stated, stars=1) == ("look", "dominant")
    assert tier(**stated, low_penetrance=True) == ("look", "dominant")
    assert tier(**stated, af_gnomad_eas=5e-4) == ("look", "dominant")
    assert tier(**stated, af_gnomad=0.02)[0] == "review"
    assert tier(**stated, stars=0)[0] == "review"
    assert tier(**stated, gq=5)[0] == "check"


def test_a_panel_stated_semidominant_allele_follows_the_dominant_level_rules():
    # the panel classified this very variant for a condition in which one copy has an effect
    stated = {**BOTH, "panel_calls": [said("SD")]}
    f = _classify(row(**stated), 1)
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"]) == ("act", "semidominant", "SD", "expert_panel")
    assert f["reasons"] == [
        ("inheritance as the expert panel states it for this variant: Synthetic VCEP, synthetic disease, "
         "Semidominant inheritance"),
        "semidominant condition: one copy gives a milder form, two copies the full condition"]
    assert tier(**stated, stars=1) == ("look", "semidominant")
    assert tier(**stated, low_penetrance=True) == ("look", "semidominant")
    assert tier(**stated, af_gnomad_eas=5e-4) == ("look", "semidominant")
    assert tier(**stated, zygosity="hom") == ("act", "biallelic")
    # a gene that is semidominant by its curation says nothing of this allele: as before
    f = _classify(row(moi_set=["SD"]), 1)
    assert (f["tier"], f["pattern"]) == ("look", "semidominant")
    assert f["reasons"] == ["semidominant gene: one copy may give a milder form, two copies the full condition"]


def test_a_recessive_statement_against_everything_curated_for_the_gene_is_not_read():
    from genomemo.screen import stated_mode

    # a gene curated with dominant conditions only: the statement would lower the reading, and it is set aside
    r = row(moi_set=["AD"], moi_condition=["AD"], panel_calls=[said("AR")])
    assert stated_mode(r) is None
    f = _classify(r, 1)
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"], f["panel"]) == ("act", "dominant", "AD", "condition", None)
    assert f["reasons"] == [
        ("an expert panel states recessive inheritance for this variant (Synthetic VCEP, synthetic disease, Autosomal "
         "recessive inheritance), but no recessive condition is curated for this gene: the statement is not read")]
    # nothing curated for the gene: the statement is all there is, and it is read
    f = _classify(row(moi_set=None, moi_condition=None, panel_calls=[said("AR")]), 1)
    assert (f["tier"], f["pattern"], f["moi_source"]) == ("carrier", "carrier", "expert_panel")
    # the other way round, a dominant statement in a gene curated as recessive, raises the reading and is read
    f = _classify(row(moi_set=["AR"], moi_condition=["AR"], panel_calls=[said("AD")]), 1)
    assert (f["tier"], f["pattern"], f["moi_source"]) == ("act", "dominant", "expert_panel")


LOF_RECESSIVE = (1, "frameshift_variant", "AG", "A", ["0000001"])  # a loss of function under the recessive disease


def test_a_panel_stated_loss_of_function_is_set_aside_where_the_gene_s_losses_of_function_are_mostly_dominant():
    from genomemo.screen import _recessive_guard

    stated = {"panel_calls": [said("AR", gene="G")], "clinvar_lof": True}
    # 3 of the gene's 4 loss-of-function records name the dominant disease only: one broken copy does what they do
    records = [LOF_DOMINANT] * 3 + [LOF_RECESSIVE]
    guard, details = _guarded(records, **stated)
    assert guard == "dominant_lof_records" and details["by"] == {"dominant_lof_records": 1}
    r = row(gene="G", **{**TWO_MODE, **stated})
    _recessive_guard(_guard_lake(records), [r])
    f = _classify(r, 1)
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"], f["moi_guard"]) == (
        "look", "dominant_or_recessive", "AD,AR", "gene", "dominant_lof_records")
    assert f["reasons"] == [("one copy found; the expert panel states recessive inheritance for this variant (Synthetic "
                             "VCEP, synthetic disease, Autosomal recessive inheritance), but this is a loss-of-function "
                             "variant, and ClinVar holds another one of this gene under a dominant condition only: not "
                             "read as carrier status only")]
    # fewer than three such records, or fewer than a quarter of the gene's: the panel's statement stands
    assert _guarded([LOF_DOMINANT] * 2, **stated)[0] is None
    assert _guarded([LOF_DOMINANT] * 3 + [LOF_RECESSIVE] * 10, **stated)[0] is None
    assert _guarded([LOF_DOMINANT] * 3 + [LOF_RECESSIVE] * 9, **stated)[0] == "dominant_lof_records"
    # never for an allele that is no loss of function: what other alleles do is no argument against the statement
    assert _guarded([MISSENSE_DOMINANT] * 5, **{**stated, "clinvar_lof": False})[0] is None
    # without a statement, one such record is enough, as before
    assert _guarded([LOF_DOMINANT] + [LOF_RECESSIVE] * 10, clinvar_lof=True)[0] == "dominant_lof_records"


def test_a_panel_stated_recessive_allele_is_not_held_to_one_other_record_of_the_gene():
    stated = {"panel_calls": [said("AR", gene="G")]}
    # rule (b), records of the same kind under a dominant condition only: not applied, the panel speaks for this one
    assert _guarded([LOF_DOMINANT], clinvar_lof=True, **stated) == (
        None, {"dosage": False, "checked": 1, "guarded": 0, "by": {}})
    assert _guarded([MISSENSE_DOMINANT], clinvar_lof=False, **stated)[0] is None
    r = row(gene="G", **{**TWO_MODE, **stated, "clinvar_lof": True})
    from genomemo.screen import _recessive_guard

    _recessive_guard(_guard_lake([LOF_DOMINANT]), [r])
    f = _classify(r, 1)
    assert (f["tier"], f["pattern"], f["moi_source"], f["moi_guard"]) == ("carrier", "carrier", "expert_panel", None)
    # rule (a), a gene ClinGen scores as haploinsufficient: one copy is still not read as carrier status only
    guard, details = _guarded([], dosage=3, clinvar_lof=False, **stated)
    assert guard == "haploinsufficient" and details["guarded"] == 1
    r = row(gene="G", **{**TWO_MODE, **stated})
    _recessive_guard(_guard_lake([], dosage=3), [r])
    f = _classify(r, 1)
    assert (f["tier"], f["pattern"], f["moi"], f["moi_source"], f["moi_guard"]) == (
        "look", "dominant_or_recessive", "AD,AR", "gene", "haploinsufficient")
    assert f["panel"] == "Synthetic VCEP"  # whose statement was set aside, and why: both in one reason
    assert f["reasons"] == [("one copy found; the expert panel states recessive inheritance for this variant (Synthetic "
                             "VCEP, synthetic disease, Autosomal recessive inheritance), but ClinGen scores this gene as "
                             "haploinsufficient (one working copy can be too little): not read as carrier status only")]
    # the half of rule (b) that is about alleles of another kind is never acted on for a panel-stated row
    assert tier(**TWO_MODE, panel_calls=[said("AR")], moi_guard="dominant_other_records") == ("carrier", "carrier")
    # both copies keep their reading
    assert _classify(row(**{**TWO_MODE, **stated, "gene": "G", "zygosity": "hom"}, moi_guard="haploinsufficient"),
                     1)["pattern"] == "biallelic"


def _panel_lake(with_table=True):
    import duckdb

    con = duckdb.connect()
    con.execute("CREATE MACRO chrom_rank(c) AS 1")
    con.execute("""CREATE TABLE calls AS SELECT * FROM (VALUES
        ('S1', 'chr1', 100, 'A', 'G', 'snv', 'het', '0/1', false, NULL::BIGINT, 30, 99, 0.5, 'PASS', true),
        ('S1', 'chr1', 200, 'C', 'T', 'snv', 'het', '0/1', false, NULL::BIGINT, 30, 99, 0.5, 'PASS', true))
        t(sample, chrom, pos, ref, alt, vtype, zygosity, gt, phased, ps, dp, gq, vaf, filter, in_callable)""")
    con.execute("""CREATE TABLE clinvar AS SELECT * FROM (VALUES ('chr1', 100, 'A', 'G', 1, 'GENEA', ['GENEA']),
        ('chr1', 200, 'C', 'T', 2, 'GENEB', ['GENEB'])) t(chrom, pos, ref, alt, variation_id, gene, genes),
        (SELECT 'rs1' AS rsid, 'P' AS sig, true AS is_plp,
                false AS conflicting_with_plp, false AS low_penetrance, 3 AS stars, 'Pathogenic' AS clnsig,
                NULL::VARCHAR AS clnsigconf, 'x' AS review_status, 'A condition' AS conditions,
                'missense_variant' AS consequence, NULL::DOUBLE AS af_max_legacy, 'MONDO:MONDO:0000001' AS disease_ids)""")
    con.execute("""CREATE TABLE csq (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gene VARCHAR,
        transcript_id VARCHAR, consequence VARCHAR, impact VARCHAR, aa_change VARCHAR, dna_change VARCHAR)""")
    con.execute("""CREATE TABLE gene_moi AS SELECT gene, ['AD', 'AR'] AS moi_set, false AS in_acmg_sf,
        NULL::VARCHAR[] AS acmg_rules, NULL::VARCHAR AS acmg_conditions FROM (VALUES ('GENEA'), ('GENEB')) t(gene)""")
    con.execute("""CREATE TABLE gene_disease AS SELECT * FROM (VALUES ('GENEA', 'AR', 'Definitive', 'MONDO:0000001'),
        ('GENEA', 'AD', 'Definitive', 'MONDO:0000002'), ('GENEB', 'AR', 'Definitive', 'MONDO:0000001'),
        ('GENEB', 'AD', 'Definitive', 'MONDO:0000002')) t(gene, moi, classification, disease_id)""")
    if with_table:
        con.execute("""CREATE TABLE panel_moi AS SELECT * FROM (VALUES
            (2, 'GENEB', 'disease b', 'AD', 'Autosomal dominant inheritance', 'B VCEP'),
            (2, 'GENEB', 'disease b', 'AD', 'Autosomal dominant inheritance', 'B VCEP'),
            (3, 'GENEA', 'disease c', 'AR', 'Autosomal recessive inheritance', 'C VCEP'))
            t(variation_id, gene, disease, moi, moi_text, panel)""")
    return con


def test_the_screen_attaches_each_variant_s_statements_and_says_when_the_table_is_missing():
    from genomemo.screen import _candidates, _findings, _panel_details

    rows = _candidates(_panel_lake(), "S1")
    assert [r["panel_calls"] for r in rows] == [None, [{"gene": "GENEB", "moi": "AD", "panel": "B VCEP",
                                                        "disease": "disease b",
                                                        "moi_text": "Autosomal dominant inheritance"}]]
    con = _panel_lake()
    rows = _candidates(con, "S1")
    for r in rows:
        r["copies"] = 2
    findings, _, _ = _findings(con, "S1", rows)
    by_pos = {f["pos"]: f for f in findings}
    assert (by_pos[100]["moi_source"], by_pos[100]["pattern"]) == ("condition", "carrier")  # the record's condition
    assert (by_pos[200]["moi_source"], by_pos[200]["pattern"], by_pos[200]["tier"]) == ("expert_panel", "dominant", "act")
    details = _panel_details(con, rows, findings)
    assert details == {"table": True, "version": None, "rows_matched": 1, "rows_read": 1, "by_mode": {"AD": 1},
                       "not_read": {}, "set_aside": 0}  # fmt: skip
    # no table: no statement, every mode as before, and the details say the table was missing
    con = _panel_lake(with_table=False)
    rows = _candidates(con, "S1")
    assert [r["panel_calls"] for r in rows] == [None, None]
    for r in rows:
        r["copies"] = 2
    findings, _, _ = _findings(con, "S1", rows)
    assert {f["pos"]: (f["moi_source"], f["pattern"], f["panel"]) for f in findings} == {
        100: ("condition", "carrier", None), 200: ("condition", "carrier", None)}
    details = _panel_details(con, rows, findings)
    assert details["table"] is False and "genomemo ingest erepo" in details["note"]
