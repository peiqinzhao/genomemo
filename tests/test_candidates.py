"""Rare predicted-damaging variant leads (genomemo.candidates), on synthetic rows and a synthetic lake."""

from __future__ import annotations

import gzip
import json
import shutil

import duckdb
import pytest
import synthetic_lake

from genomemo import candidates
from genomemo.candidates import classify, evaluate, exclusion, phase_relation


def row(**over):
    """One allele-gene row as `gather` returns it: a trusted het stop-gain on the canonical transcript of
    a dominant gene where loss of one copy is an established cause, absent from every population table."""
    base = {
        "chrom": "chr1", "pos": 1000, "ref": "C", "alt": "T", "vtype": "snv", "gene": "GENE1", "gene_id": "ENSG1", "rsid": None,
        "zygosity": "het", "gt": "0/1", "phased": False, "ps": None, "dp": 30, "gq": 99, "vaf": 0.5, "filter": "PASS", "in_callable": True,
        "any_lof": True, "lof_on_canonical": True, "n_tx_lof": 2, "n_coding_tx_spanning": 2, "lof_transcripts": ["T1", "T2"],
        "any_missense": False, "consequence_canonical": "stop_gained",
        "lof_or_mis": {"transcript_id": "T1", "consequence": "stop_gained", "aa_change": "10Q>10*", "exon_rank": 2,
                    "n_exons": 10, "nmd_escape": None, "protein_pos": 10, "protein_length": 500, "is_main": True},
        "mis_row": None, "am_score": None, "am_transcript_matched": False,
        "af_gnomad": None, "af_gnomad_eas": None, "an_gnomad_eas": None, "af_wbbc": None, "nhomalt_gnomad": None,
        "gnomad_filter_exomes": None, "gnomad_filter_genomes": None,
        "clinvar_sig": None, "clinvar_stars": None, "clinvar_review_status": None, "clinvar_variation_id": None,
        "clinvar_conditions": None, "clinvar_clnsigconf": None, "clinvar_is_plp": False, "clinvar_conflicting_with_plp": False,
        "moi_set": ["AD"], "in_acmg_sf": False, "hi_score": 3, "ts_score": None, "loeuf": 0.2, "pli": 1.0, "mis_z": 1.0,
        "diseases": ["Synthetic syndrome"],
    }  # fmt: skip
    return {**base, **over}


def missense(**over):
    mis = {"transcript_id": "T1", "consequence": "missense", "aa_change": "10A>10V", "exon_rank": 2, "n_exons": 10,
           "nmd_escape": None, "protein_pos": 10, "protein_length": 500, "is_main": True}  # fmt: skip
    return row(**{"any_lof": False, "lof_on_canonical": False, "n_tx_lof": 0, "lof_transcripts": [], "any_missense": True,
                  "lof_or_mis": mis, "mis_row": mis, "am_score": 0.95, "am_transcript_matched": True, **over})  # fmt: skip


def hit(**over):
    return {"chrom": "chr1", "pos": 2000, "ref": "G", "alt": "A", "zygosity": "het", "gt": "0/1", "phased": False,
            "ps": None, "source": "candidate", **over}  # fmt: skip


def tier(others=(), **over):
    c = classify(row(**over), list(others))
    return (c["tier"], c["pattern"]) if c else None


# --------------------------------------------------------------------------- mechanism in dominant genes


def test_dominant_lof_needs_an_established_mechanism_for_lead():
    assert tier() == ("lead", "dominant")
    assert "lof_mechanism_established" in classify(row(), [])["reasons"]
    assert tier(hi_score=2) == ("look", "dominant")
    assert tier(hi_score=40) == ("weak", "dominant")  # dosage sensitivity unlikely
    assert tier(hi_score=30) == ("weak", "dominant")  # one copy is not enough


def test_constraint_supports_but_never_establishes_the_mechanism():
    assert tier(hi_score=None, loeuf=0.3) == ("look", "dominant")
    assert tier(hi_score=None, loeuf=0.8) == ("weak", "dominant")
    assert tier(hi_score=None, loeuf=None) == ("weak", "dominant")
    c = classify(row(hi_score=0, loeuf=0.3), [])
    assert c["tier"] == "look" and "clingen_hi_little_or_no_evidence:hi=0" in c["reasons"]


def test_dominant_missense_is_at_most_look():
    c = classify(missense(mis_z=4.0), [])
    assert (c["tier"], c["kind"]) == ("look", "missense")
    assert "missense_constrained_gene:mis_z=4.0" in c["reasons"]


# --------------------------------------------------------------------------- frequency by inheritance


def test_frequency_cut_off_depends_on_the_pattern():
    assert tier(af_gnomad=2e-4) is None  # too common for a dominant condition
    assert tier(moi_set=["AR"], af_wbbc=0.008) == ("carrier", "carrier")
    assert tier(moi_set=["AR"], af_wbbc=0.02) is None
    # East Asian frequency from too few chromosomes is not used by the SQL; here it is already filtered
    assert tier(moi_set=["AR"], af_gnomad_eas=0.009, af_gnomad=1e-5) == ("carrier", "carrier")


def test_gene_with_dominant_and_recessive_conditions():
    assert tier(moi_set=["AD", "AR"]) == ("look", "dominant_or_carrier")
    c = classify(row(moi_set=["AD", "AR"], hi_score=30), [])
    assert (c["tier"], c["pattern"]) == ("carrier", "dominant_or_carrier")
    assert "dominant_reading_not_supported" in c["reasons"]
    c = classify(row(moi_set=["AD", "AR"], af_gnomad=5e-4), [])
    assert (c["tier"], c["pattern"]) == ("carrier", "carrier")
    assert "too_common_for_dominant_reading" in c["reasons"]
    assert tier(moi_set=["AD", "AR"], zygosity="hom", gt="1/1", vaf=1.0, af_gnomad=5e-4) == ("lead", "biallelic")


# --------------------------------------------------------------------------- zygosity, second hits and phase


def test_x_linked_and_semidominant_patterns():
    x = {"chrom": "chrX", "moi_set": ["XL"]}
    assert tier(**x, zygosity="hemi", gt="1", vaf=1.0) == ("lead", "hemizygous")
    assert tier(**x) == ("look", "x_linked_het")
    assert tier(**x, af_gnomad=5e-4) is None  # X-linked readings use the dominant cut-off
    assert tier(moi_set=["XL"]) == ("lead", "dominant")  # XL gene annotated off chrX: read as dominant
    assert tier(moi_set=["SD"], hi_score=None, loeuf=None) == ("look", "semidominant")
    assert tier(moi_set=["SD"], zygosity="hom", gt="1/1", vaf=1.0, af_wbbc=0.005) == ("lead", "biallelic")
    assert tier(moi_set=["SD"], af_wbbc=0.005) is None


def test_recessive_gene_single_het_is_carrier_and_hom_is_lead():
    assert tier(moi_set=["AR"]) == ("carrier", "carrier")
    assert tier(moi_set=["AR"], zygosity="hom", gt="1/1", vaf=1.0) == ("lead", "biallelic")
    hom_mis = classify(missense(moi_set=["AR"], zygosity="hom", gt="1/1", vaf=1.0), [])
    assert (hom_mis["tier"], hom_mis["pattern"]) == ("look", "biallelic")


def test_two_hets_are_never_called_compound_heterozygous_without_phase():
    c = classify(row(moi_set=["AR"]), [hit()])
    assert (c["tier"], c["pattern"], c["phase"]) == ("look", "two_hits_phase_unknown", "unknown")
    assert "second_hit:chr1:2000 G>A" in c["reasons"] and c["n_hits_in_gene"] == 2
    c = classify(row(moi_set=["AR"]), [hit(source="clinvar_plp")])
    assert "second_hit_is_clinvar_plp" in c["reasons"] and "second_hit_is_mild_allele" not in c["reasons"]
    # the other variant is on the list of mild alleles (panels/mild_alleles.yaml): the lead says so
    c = classify(row(moi_set=["AR"]), [hit(source="clinvar_plp", mild_allele="gjb2_v37i")])
    assert c["pattern"] == "two_hits_phase_unknown" and "second_hit_is_mild_allele" in c["reasons"]


def test_phase_from_the_vcf_decides_trans_or_cis():
    me = {"moi_set": ["AR"], "phased": True, "gt": "0|1"}
    assert tier([hit(phased=True, gt="1|0")], **me) == ("lead", "biallelic")
    assert tier([hit(phased=True, gt="0|1")], **me) == ("carrier", "carrier")
    # different phase sets cannot be compared
    assert tier([hit(phased=True, gt="1|0", ps=7)], **{**me, "ps": 9}) == ("look", "two_hits_phase_unknown")
    # one unphased genotype: unknown
    assert tier([hit(gt="0/1")], **me) == ("look", "two_hits_phase_unknown")


def test_read_backed_phase_decides_only_where_it_is_relied_on():
    """Two SNVs less than 500 bases apart: an answer. An indel, or further apart: a reason, still unknown."""
    reads = {"read_set": 1, "vcf_hap": None, "vcf_set": None}
    me = {"moi_set": ["AR"], "pos": 1800, "read_hap": 0, **reads}
    near = classify(row(**me), [hit(read_hap=1, **reads)])  # hit() sits at chr1:2000, an SNV
    assert (near["pattern"], near["phase"]) == ("biallelic", "in_trans") and "phase_from_reads" in near["reasons"]
    far = classify(row(**{**me, "pos": 1400}), [hit(read_hap=1, **reads)])
    assert (far["tier"], far["pattern"], far["phase"]) == ("look", "two_hits_phase_unknown", "unknown")
    assert "reads_suggest_trans:chr1:2000 G>A" in far["reasons"] and "phase_from_reads" not in far["reasons"]
    indel = classify(row(**me), [hit(read_hap=0, ref="GT", alt="G", **reads)])
    assert (indel["pattern"], indel["phase"]) == ("two_hits_phase_unknown", "unknown") and "reads_suggest_cis" in indel["reasons"]
    unphased = classify(row(**me), [hit(read_hap=None, **{**reads, "read_set": None})])
    assert not any(r.startswith("reads_suggest") for r in unphased["reasons"])


def test_two_alt_alleles_at_one_site_are_in_trans():
    a = {"chrom": "chr1", "pos": 5, "zygosity": "het_alt", "gt": "1/.", "phased": False, "ps": None}
    b = {**a, "gt": "./1"}
    assert phase_relation(a, b) == "trans"
    assert phase_relation({**a, "zygosity": "het"}, b) == "unknown"


# --------------------------------------------------------------------------- loss-of-function caveats


def test_nmd_escape_and_late_truncation_demote_one_level():
    lof = row()["lof_or_mis"]
    c = classify(row(lof_or_mis={**lof, "nmd_escape": "last_exon"}), [])
    assert c["tier"] == "look" and "nmd_escape:last_exon" in c["reasons"]
    c = classify(row(lof_or_mis={**lof, "protein_pos": 490}), [])
    assert c["tier"] == "look" and "late_truncation:98%" in c["reasons"]
    both = classify(row(lof_or_mis={**lof, "nmd_escape": "last_exon", "protein_pos": 490}), [])
    assert both["tier"] == "look"  # one caveat class, one demotion


def test_lof_only_on_a_minor_transcript_is_demoted():
    c = classify(row(lof_on_canonical=False, n_tx_lof=1, n_coding_tx_spanning=8), [])
    assert c["tier"] == "look" and "lof_non_canonical_only:1/8" in c["reasons"]
    lof = row()["lof_or_mis"]
    c = classify(row(lof_on_canonical=False, lof_or_mis={**lof, "nmd_escape": "last_exon"}), [])
    assert c["tier"] == "weak"


def test_lof_on_a_minor_transcript_with_a_pathogenic_missense_reads_as_missense():
    mis = missense()["mis_row"]
    c = classify(row(lof_on_canonical=False, any_missense=True, am_score=0.9, am_transcript_matched=True, mis_row=mis),
                 [])  # fmt: skip
    assert c["kind"] == "missense" and c["consequence"] == "missense"


def test_start_lost_is_demoted():
    lof = row()["lof_or_mis"]
    c = classify(row(lof_or_mis={**lof, "consequence": "start_lost", "aa_change": "1M>1?"}), [])
    assert c["tier"] == "look" and "start_lost" in c["reasons"]


def test_carrier_with_any_caveat_becomes_weak():
    lof = row()["lof_or_mis"]
    assert tier(moi_set=["AR"], lof_or_mis={**lof, "nmd_escape": "last_exon"}) == ("weak", "carrier")


def test_population_evidence_against_demotes():
    hom = {"moi_set": ["AR"], "zygosity": "hom", "gt": "1/1", "vaf": 1.0, "af_gnomad": 0.001}
    c = classify(row(**hom, nhomalt_gnomad=4.0), [])
    assert c["tier"] == "look" and "gnomad_homozygotes:4" in c["reasons"]
    c = classify(row(gnomad_filter_exomes="AC0;AS_VQSR", gnomad_filter_genomes=None), [])
    assert c["tier"] == "look" and "gnomad_site_filtered:AC0;AS_VQSR" in c["reasons"]
    assert tier(gnomad_filter_exomes="AC0", gnomad_filter_genomes="PASS") == ("lead", "dominant")
    assert tier(gene="PMS2") == ("look", "dominant")  # near-identical pseudogene


def test_a_lead_where_reads_cannot_be_placed_loses_one_level_and_only_one():
    c = classify(row(hard_to_map=["nonunique_100", "segdup"]), [])
    assert c["tier"] == "look" and "hard_to_map:nonunique_100+segdup" in c["reasons"]
    c = classify(row(gene="PMS2", hard_to_map=["segdup"]), [])  # the gene rule already took the level off
    assert c["tier"] == "look" and {"pseudogene_or_cnv_gene", "hard_to_map:segdup"} <= set(c["reasons"])
    assert tier(moi_set=["AR"], hard_to_map=["segdup"]) == ("weak", "carrier")
    for nothing in (None, []):  # outside every stretch, or the table was never built
        c = classify(row(hard_to_map=nothing), [])
        assert c["tier"] == "lead" and not any(r.startswith("hard_to_map") for r in c["reasons"])


# --------------------------------------------------------------------------- quality


@pytest.mark.parametrize("bad", [{"gq": 12}, {"dp": 5}, {"filter": "LowQual"}, {"in_callable": False},
                                 {"vaf": 0.15}, {"zygosity": "hom", "gt": "1/1", "vaf": 0.6}])  # fmt: skip
def test_low_quality_calls_go_to_check(bad):
    c = classify(row(**bad), [])
    assert c["tier"] == "check" and c["trusted_call"] is False


# --------------------------------------------------------------------------- ClinVar and gene filters


def test_what_the_screen_lists_or_clinvar_calls_benign_is_not_a_candidate():
    assert exclusion(row(clinvar_is_plp=True, clinvar_sig="P", clinvar_stars=2)) == "in_clinical_screen"
    assert exclusion(row(clinvar_conflicting_with_plp=True, clinvar_sig="conflicting")) == "in_clinical_screen"
    assert exclusion(row(clinvar_sig="risk", clinvar_stars=0)) == "in_clinical_screen"
    assert exclusion(row(clinvar_sig="LB", clinvar_stars=1)) == "clinvar_benign"
    assert exclusion(row(moi_set=[])) == "no_disease_gene" and exclusion(row(moi_set=None)) == "no_disease_gene"
    assert exclusion(row(clinvar_sig="VUS", clinvar_stars=1)) is None
    c = classify(row(clinvar_sig="B", clinvar_stars=0), [])
    assert c["tier"] == "look" and "clinvar_benign_no_criteria" in c["reasons"]
    assert "clinvar_vus" in classify(row(clinvar_sig="VUS"), [])["reasons"]


def test_evaluate_counts_exclusions_and_pairs_hits_within_a_gene():
    rows = [
        row(moi_set=["AR"], gene="GR", pos=10),
        row(moi_set=["AR"], gene="GR", pos=20),
        row(moi_set=["AR"], gene="GR", pos=30, af_wbbc=0.03),  # too common, not a second hit either
        row(gene="GX", moi_set=None),
        row(gene="GP", clinvar_is_plp=True, clinvar_sig="P"),
        row(gene="GD", pos=40, af_gnomad=5e-4),
    ]
    out, excluded = evaluate(rows, [{"chrom": "chr9", "pos": 1, "ref": "A", "alt": "T", "gene": "GS", "zygosity": "het",
                                     "gt": "0/1", "phased": False, "ps": None}])  # fmt: skip
    assert excluded == {"no_disease_gene": 1, "in_clinical_screen": 1, "too_common": 2}
    assert [(c["pos"], c["pattern"], c["n_hits_in_gene"]) for c in out] == [
        (10, "two_hits_phase_unknown", 2), (20, "two_hits_phase_unknown", 2)]


def test_screen_plp_counts_as_a_second_hit():
    out, _ = evaluate([row(moi_set=["AR"], gene="GS")], [hit(gene="GS", pos=99)])
    (c,) = out
    assert c["pattern"] == "two_hits_phase_unknown" and "second_hit_is_clinvar_plp" in c["reasons"]


# --------------------------------------------------------------------------- end to end on a synthetic lake


def _copy(con, lake, table, sql, per_sample=False):
    if per_sample:
        con.execute(f"COPY ({sql}) TO '{lake / table}' (FORMAT parquet, PARTITION_BY (sample))")
    else:
        (lake / table).mkdir(parents=True, exist_ok=True)
        con.execute(f"COPY ({sql}) TO '{lake / table / 'part.parquet'}' (FORMAT parquet)")


@pytest.fixture
def lake(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    monkeypatch.setattr(candidates, "LAKE", root / "lake")
    lk = root / "lake"
    con = duckdb.connect()
    # S1 also carries: a stop-gain in a haploinsufficient dominant gene (lead), a stop-gain in a gene with
    # no disease (counted only), a missense AlphaMissense calls pathogenic in a recessive gene.
    con.execute(f"""
        CREATE TABLE allc AS
        SELECT * EXCLUDE (sample), sample FROM read_parquet('{lk}/calls/*/*.parquet', hive_partitioning=true)
        UNION ALL BY NAME
        SELECT * FROM (VALUES
          ('chr1', 600, 'C', 'T', 'snv', '0/1', 'het', 1::TINYINT, false, NULL::BIGINT, 50.0::FLOAT, 'PASS', 30, 99, 15, 15, 0.5::FLOAT, NULL, true, 'S1'),
          ('chr1', 700, 'G', 'A', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1'),
          ('chr1', 800, 'A', 'C', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1'),
          ('chrM', 900, 'G', 'A', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 5000, 99, 4700, 300, 0.06, NULL, true, 'S1')
        ) t(chrom, pos, ref, alt, vtype, gt, zygosity, dosage, phased, ps, qual, filter, dp, gq, ad_ref, ad_alt, vaf, vcf_id, in_callable, sample)
        """)  # fmt: skip
    shutil.rmtree(lk / "calls")
    con.execute(f"COPY (SELECT * FROM allc) TO '{lk / 'calls'}' (FORMAT parquet, PARTITION_BY (sample))")
    _copy(con, lk, "csq_all", """
        SELECT * FROM (VALUES
          ('chr1', 600, 'C', 'T', 'GENEH', 'ENSGH', 'TH1', 'protein_coding', '+', 'stop_gained', 'HIGH', '10Q>10*', NULL,
           true, true, false, true, false, 1::TINYINT, 2, 10, NULL, 10, 500, 1),
          ('chr1', 700, 'G', 'A', 'GENEN', 'ENSGN', 'TN1', 'protein_coding', '+', 'stop_gained', 'HIGH', '5R>5*', NULL,
           true, true, false, true, false, 1, 1, 3, NULL, 5, 100, 1),
          ('chr1', 800, 'A', 'C', 'GENEA', 'ENSGSYN1', 'ENSTSYN1', 'protein_coding', '+', 'missense', 'MODERATE', '7K>7T', NULL,
           true, true, false, true, false, 1, 3, 4, NULL, 7, 300, 1),
          -- a low-share chrM allele that would be a stop-gain lead in the dominant gene, were chrM not left out
          ('chrM', 900, 'G', 'A', 'GENEH', 'ENSGH', 'TH1', 'protein_coding', '+', 'stop_gained', 'HIGH', '20W>20*', NULL,
           true, true, false, true, false, 1, 2, 10, NULL, 20, 500, 1)
        ) t(chrom, pos, ref, alt, gene, gene_id, transcript_id, biotype, strand, consequence, impact, aa_change, dna_change,
            is_canonical, is_mane_select, is_mane_plus_clinical, is_basic, is_readthrough, tsl, exon_rank, n_exons,
            nmd_escape, protein_pos, protein_length, n_coding_tx_spanning)
        """)  # fmt: skip
    _copy(con, lk, "alphamissense", """
        SELECT 'chr1' AS chrom, 800 AS pos, 'A' AS ref, 'C' AS alt, 'ENSTSYN1' AS transcript_id, 'P0' AS uniprot_id,
               'K7T' AS protein_variant, 0.91::FLOAT AS am_pathogenicity, 'likely_pathogenic' AS am_class
        """)  # fmt: skip
    _copy(con, lk, "gene_dosage", "SELECT 'GENEH' AS gene, 3 AS hi_score, 0 AS ts_score")
    _copy(con, lk, "gene_constraint", "SELECT 'ENSGH' AS gene_id, 0.1 AS loeuf, 1.0 AS pli, 3.0 AS mis_z")
    # GENEH: dominant disease gene (GENEA, recessive, is already in the synthetic gene_moi)
    shutil.rmtree(lk / "gene_moi")
    _copy(con, lk, "gene_moi", """
        SELECT * FROM (VALUES ('GENEA', ['AR'], 1, false, []::VARCHAR[], []::VARCHAR[], NULL::VARCHAR),
                              ('GENEH', ['AD'], 1, false, []::VARCHAR[], []::VARCHAR[], NULL::VARCHAR))
        t(gene, moi_set, n_diseases, in_acmg_sf, acmg_inheritance, acmg_rules, acmg_conditions)
        """)  # fmt: skip
    con.close()
    return root


def test_run_on_a_synthetic_lake(lake):
    out = candidates.run_candidates("S1")
    assert out["by_tier"]["lead"] == 1 and out["by_tier"]["look"] == 1  # the chrM stop-gain is not a second lead
    assert duckdb.connect().execute(
        f"SELECT count(*) FROM read_parquet('{lake}/lake/candidates/*/*.parquet') WHERE chrom = 'chrM'").fetchone()[0] == 0
    assert out["excluded"]["no_disease_gene"] == 1
    con = duckdb.connect()
    rows = con.execute(f"""SELECT gene, tier, pattern, kind, reasons FROM read_parquet('{lake}/lake/candidates/*/*.parquet')
                           ORDER BY gene""").fetchall()  # fmt: skip
    by_gene = {r[0]: r for r in rows}
    assert by_gene["GENEH"][1:4] == ("lead", "dominant", "lof")
    # GENEA: the screen already holds a P/LP het (chr1:100) for S1, so the missense is a possible second hit
    assert by_gene["GENEA"][1:4] == ("look", "two_hits_phase_unknown", "missense")
    assert "second_hit_is_clinvar_plp" in by_gene["GENEA"][4]
    meta = json.loads((lake / "lake" / "_meta" / "candidates_S1.json").read_text())
    assert meta["details"]["gene_set_coverage"]["disease_genes"]["n_genes"] == 2
    assert meta["details"]["n_lof_alleles_any_transcript"] == 2


@pytest.mark.parametrize("interval, tier_", [((590, 600), "look"), ((600, 650), "look"), ((601, 650), "lead"), ((550, 599), "lead")])
def test_the_hard_to_map_table_is_read_with_closed_intervals(lake, interval, tier_):
    """GENEH's stop-gain sits at chr1:600; a stretch that ends or starts exactly there contains it."""
    lk = lake / "lake"
    _copy(duckdb.connect(), lk, "hard_to_map",
          f"SELECT 'chr1' AS chrom, {interval[0]} AS start_pos, {interval[1]} AS end_pos, 'segdup' AS kind "
          "UNION ALL SELECT 'chr2', 600, 600, 'nonunique_100'")  # the same position on another chromosome is not it
    out = candidates.run_candidates("S1")
    assert out["inputs_present"]["hard_to_map"] is True
    t, reasons = duckdb.connect().execute(
        f"SELECT tier, reasons FROM read_parquet('{lk}/candidates/*/*.parquet') WHERE gene = 'GENEH'").fetchone()
    assert t == tier_ and ("hard_to_map:segdup" in reasons) == (tier_ == "look")


def test_without_the_hard_to_map_table_the_run_says_so(lake):
    assert candidates.run_candidates("S1")["inputs_present"]["hard_to_map"] is False


def test_tool_and_api_read_the_run(lake):
    from fastapi.testclient import TestClient

    from genomemo import api, tools

    before = tools.call_tool("rare_candidates", {"sample": "S1"})
    assert before["available"] is False and "genomemo candidates run S1" in before["reason"]
    web = TestClient(api.app, base_url="http://127.0.0.1:8765")
    assert web.get("/api/samples/S1/candidates").json() == {"rows": [], "available": False, "run": None}

    candidates.run_candidates("S1")
    out = tools.call_tool("rare_candidates", {"sample": "S1"})
    assert out["counts_by_tier"] == {"lead": 1, "look": 1, "carrier": 0, "check": 0, "weak": 0}
    assert [r["gene"] for r in out["rows"]] == ["GENEH", "GENEA"] and out["rows"][0]["tier"] == "lead"
    assert out["run"]["gene_set_coverage"]["disease_genes"]["n_genes"] == 2
    assert any("not diagnoses" in n for n in out["notes"])
    assert tools.call_tool("rare_candidates", {"sample": "S1", "gene": "genea"})["total"] == 1
    paged = tools.call_tool("rare_candidates", {"sample": "S1", "limit": 1})
    assert paged["truncated"] is True and len(paged["rows"]) == 1

    got = web.get("/api/samples/S1/candidates").json()
    assert got["available"] is True and [r["gene"] for r in got["rows"]] == ["GENEH", "GENEA"]
    assert got["run"]["by_tier"]["lead"] == 1 and got["run"]["version"] == "candidates v1"
    assert [r["gene"] for r in web.get("/api/samples/S1/candidates?tier=look").json()["rows"]] == ["GENEA"]
    assert web.get("/api/samples/S9/candidates").status_code == 404


def test_missing_inputs_are_named(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    with pytest.raises(RuntimeError, match="csq_all"):
        candidates.run_candidates("S1")
    assert not (root / "lake" / "candidates").exists()


# --------------------------------------------------------------------------- csq_all on a synthetic GFF


GFF = """\
chr1\tt\tgene\t1000\t5000\t.\t+\t.\tID=gene:G1;Name=GENEP;biotype=protein_coding
chr1\tt\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;biotype=protein_coding;tag=gencode_basic,Ensembl_canonical,MANE_Select;transcript_support_level=1
chr1\tt\texon\t1000\t1100\t.\t+\t.\tParent=transcript:T1;rank=1
chr1\tt\texon\t2000\t2100\t.\t+\t.\tParent=transcript:T1;rank=2
chr1\tt\texon\t3000\t3100\t.\t+\t.\tParent=transcript:T1;rank=3
chr1\tt\texon\t4000\t5000\t.\t+\t.\tParent=transcript:T1;rank=4
chr1\tt\tCDS\t1050\t1100\t.\t+\t0\tParent=transcript:T1
chr1\tt\tCDS\t2000\t2100\t.\t+\t0\tParent=transcript:T1
chr1\tt\tCDS\t3000\t3100\t.\t+\t0\tParent=transcript:T1
chr1\tt\tCDS\t4000\t4100\t.\t+\t0\tParent=transcript:T1
chr1\tt\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:T2;Parent=gene:G1;biotype=protein_coding;tag=gencode_basic
chr1\tt\texon\t1000\t1100\t.\t+\t.\tParent=transcript:T2;rank=1
chr1\tt\texon\t3000\t3100\t.\t+\t.\tParent=transcript:T2;rank=2
chr1\tt\texon\t4000\t5000\t.\t+\t.\tParent=transcript:T2;rank=3
chr1\tt\tgene\t10000\t15000\t.\t-\t.\tID=gene:G2;Name=GENEM;biotype=protein_coding
chr1\tt\tmRNA\t10000\t15000\t.\t-\t.\tID=transcript:T3;Parent=gene:G2;biotype=protein_coding;tag=gencode_basic,Ensembl_canonical
chr1\tt\texon\t14000\t15000\t.\t-\t.\tParent=transcript:T3;rank=1
chr1\tt\texon\t12000\t12100\t.\t-\t.\tParent=transcript:T3;rank=2
chr1\tt\texon\t10000\t10100\t.\t-\t.\tParent=transcript:T3;rank=3
"""
BCSQ = """\
chr1\t500\tA\tG\tnon_coding|LNC1||lncRNA
chr1\t2050\tC\tT\tmissense|GENEP|T1|protein_coding|+|20A>20V|2050C>T,intron|GENEP||protein_coding
chr1\t3010\tC\tT\tstop_gained|GENEP|T1|protein_coding|+|60Q>60*|3010C>T,stop_gained|GENEP|T2|protein_coding|+|30Q>30*|3010C>T
chr1\t3080\tC\tT\tstop_gained|GENEP|T1|protein_coding|+|80Q>80*|3080C>T,stop_gained|GENEP|T2|protein_coding|+|50Q>50*|3080C>T
chr1\t4050\tC\tT\tstop_gained|GENEP|T1|protein_coding|+|100Q>100*|4050C>T,stop_gained|GENEP|T2|protein_coding|+|70Q>70*|4050C>T
chr1\t12010\tG\tA\tstop_gained|GENEM|T3|protein_coding|-|50R>50*|12010G>A
chr1\t12090\tG\tA\tstop_gained|GENEM|T3|protein_coding|-|20R>20*|12090G>A
"""


def test_csq_all_table_flags_transcripts_and_nmd_escape(tmp_path, monkeypatch):
    from genomemo import db
    from genomemo.ingest import csq_all

    gff = tmp_path / "all.gff3.gz"
    with gzip.open(gff, "wt") as f:
        f.write(GFF)
    tsv = tmp_path / "bcsq.tsv"
    tsv.write_text(BCSQ)
    monkeypatch.setattr(csq_all, "ALL_GFF", gff)
    monkeypatch.setattr(csq_all, "LAKE", tmp_path / "lake")
    monkeypatch.setattr(db, "META_DIR", tmp_path / "lake" / "_meta")
    monkeypatch.setattr(csq_all, "latest_gff", lambda: (gff, "synthetic"))
    stats = csq_all.build_table(tsv, 7)
    assert stats["n_rows"] == 9 and stats["by_impact"] == {"HIGH": 8, "MODERATE": 1}  # MODIFIER rows dropped
    con = duckdb.connect()
    got = {(r[0], r[1]): r[2:] for r in con.execute(f"""
        SELECT pos, transcript_id, is_canonical, is_mane_select, exon_rank, n_exons, nmd_escape, protein_length,
               n_coding_tx_spanning, tsl
        FROM read_parquet('{tmp_path}/lake/csq_all/csq_all.parquet')""").fetchall()}  # fmt: skip
    assert got[(2050, "T1")] == (True, True, 2, 4, None, 117, 2, 1)  # missense: no NMD field; CDS 354 bp
    assert got[(3010, "T1")][4] is None  # penultimate exon but 90 bp from the junction
    assert got[(3080, "T1")][2:5] == (3, 4, "penultimate_exon_last_50bp")
    assert got[(3080, "T2")][2:5] == (2, 3, "penultimate_exon_last_50bp")
    assert got[(4050, "T1")][4] == "last_exon" and got[(4050, "T2")][0] is False
    # minus strand: rank 2 of 3, the exon's 3' end is its lowest coordinate
    assert got[(12010, "T3")][2:5] == (2, 3, "penultimate_exon_last_50bp")
    assert got[(12090, "T3")][4] is None


def test_calls_that_contradict_the_copy_number_go_to_check():
    """A man has one copy of chrX outside the pseudo-autosomal regions and of chrY."""
    from genomemo.candidates import quality

    assert quality(row(zygosity="het", copies=1)) == ["one_copy_het"]
    assert quality(row(chrom="chrY", zygosity="hemi", gt="1", vaf=1.0, copies=0)) == ["no_copy"]
    # Fewer reads are enough on one copy.
    assert quality(row(zygosity="hemi", gt="1", vaf=1.0, dp=6, copies=1)) == []
    assert quality(row(zygosity="hom", gt="1/1", vaf=1.0, dp=6, copies=2)) == ["low_dp:6"]
    assert quality(row(zygosity="het", copies=None)) == []


# --------------------------------------------------------------------------- splice predictions (kind splice)


def splice_row(**over):
    """A splice row as `gather_splice` returns it: an intronic allele SpliceAI scores above the cut-off, with no LoF or
    AlphaMissense reading of its own (stand-in scores; SpliceAI is never run in tests)."""
    return row(**{"is_splice": True, "pos": 1500, "any_lof": False, "lof_on_canonical": False, "n_tx_lof": None,
                  "lof_transcripts": None, "lof_or_mis": None, "consequence_canonical": "intron",
                  "splice_transcript": "T1", "splice_score": 0.62, "splice_change": "donor_loss", "splice_change_pos": 1497,
                  "splice_score_masked": 0.62, "splice_region": "donor_region", "splice_junction_distance": 4,
                  "splice_junction_side": "donor", "splice_tool": "SpliceAI 9.9.9, window 50", "splice_ds_ag": 0.0,
                  "splice_ds_al": 0.0, "splice_ds_dg": 0.01, "splice_ds_dl": 0.62, **over})  # fmt: skip


def test_a_splice_prediction_alone_never_reaches_lead():
    c = classify(splice_row(), [])
    assert (c["kind"], c["tier"], c["pattern"]) == ("splice", "look", "dominant")  # HI 3 would make a LoF a lead
    assert "lof_mechanism_established" in c["reasons"] and "splice_score:0.62" in c["reasons"]
    assert "splice_change:donor_loss" in c["reasons"] and "splice_region:donor_region" in c["reasons"]
    assert (c["splice_score"], c["transcript_id"], c["consequence"]) == (0.62, "T1", "intron")
    assert c["nmd_escape"] is None and c["am_score"] is None


def test_a_splice_row_follows_the_other_rules():
    assert tier(**{**splice_row(), "moi_set": ["AR"]}) == ("carrier", "carrier")
    assert tier(**{**splice_row(), "moi_set": ["AR"], "zygosity": "hom", "gt": "1/1", "vaf": 1.0}) == ("look", "biallelic")
    assert tier(**{**splice_row(), "hi_score": None, "loeuf": 0.9}) == ("weak", "dominant")  # no mechanism: weak
    assert tier(**{**splice_row(), "hard_to_map": ["segdup"]}) == ("weak", "dominant")  # one level off, as for the others
    assert tier(**{**splice_row(), "af_gnomad": 0.001}) is None  # too common for a dominant reading
    assert tier(**{**splice_row(), "gq": 5})[0] == "check"


def test_lof_and_missense_rows_keep_their_own_kind_and_never_take_a_splice_row_as_second_hit():
    lof = row(moi_set=["AR"], gene="GR")
    sp = splice_row(moi_set=["AR"], gene="GR", pos=3000)
    splice_excluded: dict[str, int] = {}
    out, excluded = evaluate([lof, sp, splice_row(gene="GX", pos=4000, moi_set=[])], [], splice_excluded)
    by_kind = {c["kind"]: c for c in out}
    assert (by_kind["lof"]["pattern"], by_kind["lof"]["n_hits_in_gene"]) == ("carrier", 1)  # unchanged by the splice row
    assert by_kind["splice"]["pattern"] == "two_hits_phase_unknown"  # the splice row does see the LoF in its gene
    assert excluded == {} and splice_excluded == {"no_disease_gene": 1}  # the other kinds' counts stay as they were
    same_tier, _ = evaluate([splice_row(gene="G1", pos=10), missense(gene="G2", pos=20), row(gene="G3", pos=30, hi_score=2)], [])
    assert [(c["tier"], c["kind"]) for c in same_tier] == [("look", "lof"), ("look", "missense"), ("look", "splice")]


def test_splice_rows_on_a_synthetic_lake_leave_the_other_rows_as_they_were(lake):
    lk = lake / "lake"
    con = duckdb.connect()
    base = candidates.run_candidates("S1")
    assert base["splice"]["assessed"] is False
    before = con.execute(f"SELECT * EXCLUDE (splice_score, splice_change, splice_change_pos, splice_score_masked, "
                         f"splice_region, splice_junction_distance, splice_junction_side, splice_tool, splice_ds_ag, "
                         f"splice_ds_al, splice_ds_dg, splice_ds_dl) FROM read_parquet('{lk}/candidates/*/*.parquet') "
                         "ORDER BY pos").fetchall()  # fmt: skip
    # GENEH (dominant, HI 3): chr1:600 is already a stop-gain; chr1:200 (synonymous in GENEA, recessive, hom) and a
    # low score at chr1:300 (filtered call) round it off. Two high scores outside the scope (a deep intronic row and an
    # exonic row outside the coding sequence, as an older, wider rule would have written them) must never be read.
    _copy(con, lk, "splice_pred", """
        SELECT *, greatest(ds_ag, ds_al, ds_dg, ds_dl) AS ds_max, 'SpliceAI' AS tool, '9.9.9' AS tool_version,
               50 AS max_distance
        FROM (VALUES
          ('chr1', 600, 'C', 'T', 'GENEH', 'ENSGH', 'TH1', 'scored', NULL, 0.0, 0.0, 0.0, 0.9, 590, 'donor_loss', 0.9, 'exon', 5, 'donor', true, true),
          ('chr1', 200, 'C', 'T', 'GENEA', 'ENSGSYN1', 'ENSTSYN1', 'scored', NULL, 0.0, 0.0, 0.45, 0.0, 205, 'donor_gain', 0.45, 'exon', 11, 'acceptor', true, true),
          ('chr1', 300, 'G', 'A', 'GENEA', 'ENSGSYN1', 'ENSTSYN1', 'scored', NULL, 0.05, 0.0, 0.0, 0.0, 310, 'acceptor_gain', 0.05, 'intron_near', 30, 'acceptor', false, false),
          ('chr1', 5000, 'A', 'T', 'GENEH', 'ENSGH', 'TH1', 'scored', NULL, 0.95, 0.0, 0.0, 0.0, 5010, 'acceptor_gain', 0.95, 'intron_far', 400, 'acceptor', false, false),
          ('chr1', 700, 'G', 'A', 'GENEH', 'ENSGH', 'TH1', 'scored', NULL, 0.0, 0.8, 0.0, 0.0, 690, 'acceptor_loss', 0.8, 'exon', 10, 'acceptor', true, false)
        ) t(chrom, pos, ref, alt, gene, gene_id, transcript_id, status, not_scored_reason, ds_ag, ds_al, ds_dg, ds_dl,
            ds_max_pos, ds_max_kind, ds_max_masked, region, junction_distance, junction_side, in_exon, in_cds)
        """)  # fmt: skip
    out = candidates.run_candidates("S1")
    after = con.execute(f"SELECT * EXCLUDE (splice_score, splice_change, splice_change_pos, splice_score_masked, "
                        f"splice_region, splice_junction_distance, splice_junction_side, splice_tool, splice_ds_ag, "
                        f"splice_ds_al, splice_ds_dg, splice_ds_dl) FROM read_parquet('{lk}/candidates/*/*.parquet') "
                        "WHERE kind <> 'splice' ORDER BY pos").fetchall()  # fmt: skip
    assert after == before
    assert out["excluded"] == base["excluded"]
    sp = con.execute(f"""SELECT pos, gene, tier, pattern, splice_score, splice_change FROM read_parquet('{lk}/candidates/*/*.parquet')
                         WHERE kind = 'splice'""").fetchall()  # fmt: skip
    assert sp == [(200, "GENEA", "look", "biallelic", pytest.approx(0.45), "donor_gain")]  # 5000 and 700 never read
    assert out["splice"]["assessed"] is True and out["splice"]["n_alleles_at_or_above"] == 2
    assert out["splice"]["n_scored"] == 3 and out["splice"]["excluded"] == {}  # the out-of-scope rows count nowhere
    assert out["splice"]["scored_regions"] == ["donor_region", "acceptor_region", "exon", "intron_near"]
    assert out["splice"]["n_left_to_other_kind"] == 1 and out["splice"]["by_tier"]["look"] == 1
    assert out["splice"]["n_rare_alleles_in_disease_genes"] is None  # no gene models in this lake: not counted
    assert out["inputs_present"]["splice_pred"] is True

    from genomemo import tools

    rows = tools.call_tool("rare_candidates", {"sample": "S1"})["rows"]
    spl = next(r for r in rows if r["kind"] == "splice")
    assert spl["splice_score"] == pytest.approx(0.45) and "splice_score" not in rows[0]


# --------------------------------------------------------------------------- in-frame length changes (kind inframe)


def inframe_row(**over):
    """An in-frame row as `gather_inframe` returns it: a trusted het deletion of one amino acid on the canonical
    transcript, mid-protein, outside every repeat stretch, in the dominant, haploinsufficient gene of `row`."""
    shown = {"transcript_id": "T1", "consequence": "inframe_deletion", "aa_change": "100QE>100Q", "dna_change": None,
             "exon_rank": 4, "n_exons": 10, "protein_pos": 100, "protein_length": 500, "is_main": True}
    shown.update(over.pop("shown", {}))
    return row(**{"is_inframe": True, "pos": 1600, "ref": "CAGG", "alt": "C", "vtype": "del", "any_lof": False,
                  "lof_on_canonical": None, "n_tx_lof": None, "lof_transcripts": None, "lof_or_mis": None,
                  "consequence_canonical": "inframe_deletion", "inframe_row": shown, "inframe_on_canonical": True,
                  "n_tx_inframe": 2, "in_tandem_repeat": False, **over})  # fmt: skip


def test_an_inframe_change_alone_never_reaches_lead():
    c = classify(inframe_row(), [])
    assert (c["kind"], c["tier"], c["pattern"]) == ("inframe", "look", "dominant")  # HI 3 would make a LoF a lead
    assert [r for r in c["reasons"] if r != "not_in_population_databases"] == ["inframe_change:deletion:1"]
    # (the LoF mechanism rule is not read for this kind)
    assert (c["inframe_change"], c["inframe_aa"], c["in_tandem_repeat"]) == ("deletion", 1, False)
    assert (c["consequence"], c["transcript_id"], c["aa_change"], c["protein_pos"]) == ("inframe_deletion", "T1",
                                                                                       "100QE>100Q", 100)
    assert c["on_canonical_transcript"] is True and c["nmd_escape"] is None and c["splice_score"] is None
    # the other kinds carry no in-frame fields
    assert {k: classify(row(), [])[k] for k in candidates.INFRAME_FIELDS} == dict.fromkeys(candidates.INFRAME_FIELDS)


@pytest.mark.parametrize("over, reason", [
    ({"in_tandem_repeat": True}, "inframe_repeat"),
    ({"in_tandem_repeat": None}, "inframe_repeat_unknown"),  # no `tandem_repeats` table: a repeat is not ruled out
    ({"shown": {"exon_rank": 10}}, "inframe_terminal:last_exon"),
    ({"shown": {"protein_pos": 20}}, "inframe_terminal:start:4%"),
    ({"ref": "C", "alt": "CAGG", "vtype": "ins"}, "inframe_insertion"),
    ({"inframe_on_canonical": False, "n_tx_inframe": 1, "n_coding_tx_spanning": 3}, "inframe_non_canonical_only:1/3"),
])  # fmt: skip
def test_each_inframe_demotion_takes_one_level(over, reason):
    c = classify(inframe_row(**over), [])
    assert c["tier"] == "weak" and reason in c["reasons"]
    assert sum(r.split(":")[0].startswith("inframe_") and r.split(":")[0] != "inframe_change" for r in c["reasons"]) == 1


def test_inframe_demotions_add_up_but_never_below_weak():
    c = classify(inframe_row(ref="C", alt="CAGG", vtype="ins", in_tandem_repeat=True, shown={"exon_rank": 10}), [])
    assert c["tier"] == "weak" and c["inframe_change"] == "insertion"
    assert {"inframe_repeat", "inframe_insertion", "inframe_terminal:last_exon"} <= set(c["reasons"])


def test_the_position_rule_reads_the_shown_transcript():
    assert tier(**inframe_row(shown={"exon_rank": 1, "n_exons": 1})) == ("look", "dominant")  # one exon: no last-exon rule
    assert tier(**inframe_row(shown={"protein_pos": 50})) == ("look", "dominant")  # 10% is not "the first 10%"
    assert tier(**inframe_row(shown={"protein_pos": 495})) == ("look", "dominant")  # the far end was measured: no rule


def test_a_stop_loss_takes_neither_the_repeat_nor_the_position_rule():
    stop = {"ref": "A", "alt": "G", "vtype": "snv", "in_tandem_repeat": True,
            "shown": {"consequence": "stop_lost", "aa_change": "501*>501W", "exon_rank": 10, "protein_pos": 501}}
    c = classify(inframe_row(**stop), [])
    assert (c["tier"], c["inframe_change"], c["inframe_aa"]) == ("look", "stop_lost", None)
    assert [r for r in c["reasons"] if r != "not_in_population_databases"] == ["inframe_change:stop_lost"]
    # an insertion or deletion that also loses the stop codon does take the repeat rule
    assert "inframe_repeat" in classify(inframe_row(**{**stop, "ref": "ATAA", "alt": "A", "vtype": "del"}), [])["reasons"]
    assert tier(**inframe_row(**stop, inframe_on_canonical=False)) == ("weak", "dominant")


def test_an_inframe_row_follows_the_other_rules():
    assert tier(**inframe_row(moi_set=["AR"])) == ("carrier", "carrier")
    assert tier(**inframe_row(moi_set=["AR"], in_tandem_repeat=True)) == ("weak", "carrier")  # a carrier with a caveat
    assert tier(**inframe_row(moi_set=["AR"], zygosity="hom", gt="1/1", vaf=1.0)) == ("look", "biallelic")
    assert tier(**inframe_row(hi_score=None, loeuf=0.9)) == ("look", "dominant")  # mechanism not read: like missense
    assert tier(**inframe_row(hard_to_map=["segdup"])) == ("weak", "dominant")
    assert tier(**inframe_row(af_gnomad=0.001)) is None  # too common for a dominant reading
    assert tier(**inframe_row(gq=5))[0] == "check"
    assert exclusion(inframe_row(clinvar_sig="B", clinvar_stars=2)) == "clinvar_benign"


def test_inframe_changes_and_reasons_by_allele():
    assert candidates.inframe_change(inframe_row(ref="CAGGAGG", alt="C")) == ("deletion", 2)
    assert candidates.inframe_change(inframe_row(ref="C", alt="CAGG")) == ("insertion", 1)
    assert candidates.inframe_change(inframe_row(ref="CA", alt="C")) == ("other", None)
    assert candidates.inframe_reasons(inframe_row(ref="C", alt="CAGGAGG")) == ["inframe_change:insertion:2"]


def test_earlier_kinds_never_take_an_inframe_row_as_second_hit():
    lof = row(moi_set=["AR"], gene="GR")
    sp = splice_row(moi_set=["AR"], gene="GR", pos=3000)
    inf = inframe_row(moi_set=["AR"], gene="GR", pos=4000)
    splice_excluded: dict[str, int] = {}
    inframe_excluded: dict[str, int] = {}
    out, excluded = evaluate([lof, sp, inf, inframe_row(gene="GX", pos=5000, moi_set=[])], [], splice_excluded,
                             inframe_excluded)  # fmt: skip
    by_kind = {c["kind"]: c for c in out}
    assert (by_kind["lof"]["pattern"], by_kind["lof"]["n_hits_in_gene"]) == ("carrier", 1)
    assert (by_kind["splice"]["pattern"], by_kind["splice"]["n_hits_in_gene"]) == ("two_hits_phase_unknown", 2)
    assert (by_kind["inframe"]["pattern"], by_kind["inframe"]["n_hits_in_gene"]) == ("two_hits_phase_unknown", 3)
    assert excluded == {} and splice_excluded == {} and inframe_excluded == {"no_disease_gene": 1}
    # two in-frame rows of one recessive gene see each other
    pair, _ = evaluate([inframe_row(moi_set=["AR"], gene="GQ", pos=10), inframe_row(moi_set=["AR"], gene="GQ", pos=20)], [])
    assert [c["pattern"] for c in pair] == ["two_hits_phase_unknown"] * 2
    same_tier, _ = evaluate([inframe_row(gene="G0", pos=5), splice_row(gene="G1", pos=10), row(gene="G3", pos=30, hi_score=2)], [])
    assert [(c["tier"], c["kind"]) for c in same_tier] == [("look", "lof"), ("look", "splice"), ("look", "inframe")]


def _add_calls_and_csq(lk, calls_sql: str, csq_sql: str) -> None:
    con = duckdb.connect()
    con.execute(f"""CREATE TABLE allc AS SELECT * EXCLUDE (sample), sample
                    FROM read_parquet('{lk}/calls/*/*.parquet', hive_partitioning=true)
                    UNION ALL BY NAME SELECT * FROM ({calls_sql})""")
    con.execute(f"CREATE TABLE allq AS SELECT * FROM read_parquet('{lk}/csq_all/*.parquet') UNION ALL BY NAME {csq_sql}")
    shutil.rmtree(lk / "calls")
    shutil.rmtree(lk / "csq_all")
    con.execute(f"COPY (SELECT * FROM allc) TO '{lk / 'calls'}' (FORMAT parquet, PARTITION_BY (sample))")
    _copy(con, lk, "csq_all", "SELECT * FROM allq")
    con.close()


INFRAME_CALLS = """
    SELECT * FROM (VALUES
      ('chr1', 610, 'CAGG', 'C', 'del', '0/1', 'het', 1::TINYINT, false, NULL::BIGINT, 50.0::FLOAT, 'PASS', 30, 99, 15, 15, 0.5::FLOAT, NULL, true, 'S1'),
      ('chr1', 620, 'C', 'CAAA', 'ins', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1'),
      ('chr1', 630, 'A', 'G', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1')
    ) t(chrom, pos, ref, alt, vtype, gt, zygosity, dosage, phased, ps, qual, filter, dp, gq, ad_ref, ad_alt, vaf, vcf_id, in_callable, sample)
"""  # fmt: skip
# GENEH (dominant, HI 3): a deletion of one amino acid, a stop loss, and the stop-gain at chr1:600, which is also a stop
# loss on a minor transcript (it stays a LoF row; its row keeps the fixture's count of coding transcripts, so that
# only what the in-frame rule does can change the LoF row); GENEA (recessive): an insertion, next to the screen's P/LP
# het.
INFRAME_CSQ = """
    SELECT * FROM (VALUES
      ('chr1', 610, 'CAGG', 'C', 'GENEH', 'ENSGH', 'TH1', 'protein_coding', '+', 'inframe_deletion', 'MODERATE', '204QE>204Q', NULL,
       true, true, false, true, false, 1::TINYINT, 3, 10, NULL, 204, 500, 2),
      ('chr1', 620, 'C', 'CAAA', 'GENEA', 'ENSGSYN1', 'ENSTSYN1', 'protein_coding', '+', 'inframe_insertion', 'MODERATE', '150E>150EK', NULL,
       true, true, false, true, false, 1, 2, 4, NULL, 150, 300, 1),
      ('chr1', 630, 'A', 'G', 'GENEH', 'ENSGH', 'TH1', 'protein_coding', '+', 'stop_lost', 'HIGH', '501*>501W', NULL,
       true, true, false, true, false, 1, 10, 10, NULL, 501, 500, 2),
      ('chr1', 600, 'C', 'T', 'GENEH', 'ENSGH', 'TH2', 'protein_coding', '+', 'stop_lost', 'HIGH', '400*>400W', NULL,
       false, false, false, true, false, 2, 8, 8, NULL, 400, 399, 1)
    ) t(chrom, pos, ref, alt, gene, gene_id, transcript_id, biotype, strand, consequence, impact, aa_change, dna_change,
        is_canonical, is_mane_select, is_mane_plus_clinical, is_basic, is_readthrough, tsl, exon_rank, n_exons,
        nmd_escape, protein_pos, protein_length, n_coding_tx_spanning)
"""  # fmt: skip
INFRAME_COLS = "inframe_change, inframe_aa, in_tandem_repeat"


def test_inframe_rows_on_a_synthetic_lake_leave_the_other_rows_as_they_were(lake):
    lk = lake / "lake"
    con = duckdb.connect()
    base = candidates.run_candidates("S1")
    before = con.execute(f"SELECT * FROM read_parquet('{lk}/candidates/*/*.parquet') ORDER BY pos").fetchall()
    assert base["inframe"]["n_alleles"] == 0 and base["inframe"]["tandem_repeats_present"] is False
    _add_calls_and_csq(lk, INFRAME_CALLS, INFRAME_CSQ)

    out = candidates.run_candidates("S1")  # no `tandem_repeats` table: every indel loses a level
    q = f"SELECT pos, gene, tier, pattern, reasons, {INFRAME_COLS} FROM read_parquet('{lk}/candidates/*/*.parquet')"
    after = con.execute(f"SELECT * FROM read_parquet('{lk}/candidates/*/*.parquet') WHERE kind <> 'inframe' ORDER BY pos").fetchall()
    for x, y in zip(before, after):
        assert x == y, [(i, a, b) for i, (a, b) in enumerate(zip(x, y)) if a != b]
    assert len(after) == len(before) and out["excluded"] == base["excluded"] and out["splice"] == base["splice"]
    got = {r[0]: r[1:] for r in con.execute(q + " WHERE kind = 'inframe'").fetchall()}
    assert set(got) == {610, 620, 630}  # 600 stays the stop-gain (LoF) row it was
    assert got[610][1:3] == ("weak", "dominant") and "inframe_repeat_unknown" in got[610][3]
    assert got[630][1:3] == ("look", "dominant") and got[630][4:] == ("stop_lost", None, None)  # one base: no repeat rule
    assert got[620][1:3] == ("weak", "two_hits_phase_unknown") and "second_hit_is_clinvar_plp" in got[620][3]
    assert {"inframe_insertion", "inframe_repeat_unknown"} <= set(got[620][3])
    inf = out["inframe"]
    assert inf["assessed"] is True and inf["tandem_repeats_present"] is False and out["inputs_present"]["tandem_repeats"] is False
    assert (inf["n_alleles"], inf["n_left_to_other_kind"], inf["excluded"]) == (4, 1, {})
    assert inf["by_tier"] == {"lead": 0, "look": 1, "carrier": 0, "check": 0, "weak": 2}
    assert inf["n_delins_not_assessed"] is None  # no gene models in this lake: not counted
    assert inf["max_tier"] == "look" and out["rules"]["inframe_start_fraction"] == 0.1

    # with the table: a stretch that ends on the base after the deletion (614) holds it, one that starts after does not
    for interval, tier_ in (((900, 950), "look"), ((613, 619), "weak"), ((615, 619), "look")):
        _copy(con, lk, "tandem_repeats", f"SELECT 'chr1' AS chrom, {interval[0]} AS start_pos, {interval[1]} AS end_pos "
                                         "UNION ALL SELECT 'chr2', 600, 700")  # fmt: skip
        out = candidates.run_candidates("S1")
        t, reasons, rep = con.execute(f"SELECT tier, reasons, in_tandem_repeat FROM read_parquet('{lk}/candidates/*/*.parquet') "
                                      "WHERE pos = 610").fetchone()  # fmt: skip
        assert (t, rep, "inframe_repeat" in reasons) == (tier_, tier_ == "weak", tier_ == "weak")
        assert "inframe_repeat_unknown" not in reasons and out["inframe"]["tandem_repeats_present"] is True

    from genomemo import tools

    rows = tools.call_tool("rare_candidates", {"sample": "S1"})["rows"]
    assert [(r["gene"], r["kind"]) for r in rows if r["tier"] == "look"][-1] == ("GENEH", "inframe")
    assert all("inframe_change" not in r for r in rows if r["kind"] != "inframe")


# --------------------------------------------------------------------------- upstream start codons in the 5' UTR (kind uorf)


def uorf_row(**over):
    """A uorf row as `gather_uorf` returns it: a 5' UTR allele that creates an ATG with a strong Kozak whose frame runs
    into the coding sequence out of frame, on the canonical transcript of `row`'s dominant, haploinsufficient gene."""
    return row(**{"is_uorf": True, "pos": 900, "ref": "C", "alt": "A", "any_lof": False, "lof_on_canonical": None,
                  "n_tx_lof": None, "lof_transcripts": None, "lof_or_mis": None, "n_coding_tx_spanning": None,
                  "consequence_canonical": "5_prime_utr", "uorf_transcript": "T1", "uorf_effect": "uaug_oorf",
                  "uorf_kozak": "strong", "uorf_distance": 40, "uorf_existing_oorf": False, **over})  # fmt: skip


def test_an_upstream_start_alone_never_reaches_lead():
    c = classify(uorf_row(), [])
    assert (c["kind"], c["tier"], c["pattern"]) == ("uorf", "look", "dominant")  # HI 3 would make a LoF a lead
    assert "lof_mechanism_established" in c["reasons"]  # the dominant reading takes the LoF mechanism rule
    assert {"uorf_effect:uaug_oorf", "uorf_kozak:strong", "uorf_distance:40"} <= set(c["reasons"])
    assert not any(r.startswith("uorf_") and r.split(":")[0] not in ("uorf_effect", "uorf_kozak", "uorf_distance")
                   for r in c["reasons"])  # no demotion  # fmt: skip
    assert (c["uorf_effect"], c["uorf_kozak"], c["uorf_distance"]) == ("uaug_oorf", "strong", 40)
    assert (c["transcript_id"], c["consequence"], c["on_canonical_transcript"]) == ("T1", "5_prime_utr", True)
    assert c["nmd_escape"] is None and c["splice_score"] is None and c["inframe_change"] is None
    # the other kinds carry no uorf fields
    for other in (row(), missense(), splice_row(), inframe_row()):
        assert {k: classify(other, [])[k] for k in candidates.UORF_FIELDS} == dict.fromkeys(candidates.UORF_FIELDS)


@pytest.mark.parametrize("hi, loeuf, tier_", [(3, 0.2, "look"), (2, 0.9, "look"), (None, 0.2, "look"), (None, 0.9, "weak")])
def test_the_dominant_reading_takes_the_lof_mechanism_rule_under_the_cap(hi, loeuf, tier_):
    assert tier(**uorf_row(hi_score=hi, loeuf=loeuf)) == (tier_, "dominant")


@pytest.mark.parametrize("over, reason", [
    ({"uorf_effect": "uaug_extension"}, "uorf_n_terminal_extension"),
    ({"uorf_effect": "ustop_extension"}, "uorf_n_terminal_extension"),
    ({"uorf_existing_oorf": True}, "uorf_existing_oorf"),
])  # fmt: skip
def test_each_uorf_demotion_takes_a_look_row_to_weak(over, reason):
    c = classify(uorf_row(**over), [])
    assert (c["tier"], c["pattern"]) == ("weak", "dominant") and reason in c["reasons"]
    assert sum(r in ("uorf_n_terminal_extension", "uorf_existing_oorf", "uorf_carrier_only") for r in c["reasons"]) == 1


def test_a_lost_upstream_stop_out_of_frame_is_read_like_a_gained_start():
    c = classify(uorf_row(uorf_effect="ustop_oorf", uorf_kozak="moderate", uorf_distance=75), [])
    assert c["tier"] == "look" and {"uorf_effect:ustop_oorf", "uorf_kozak:moderate", "uorf_distance:75"} <= set(c["reasons"])


def test_one_copy_in_a_recessive_gene_is_weak_and_two_copies_stay_look():
    c = classify(uorf_row(moi_set=["AR"]), [])
    assert (c["tier"], c["pattern"]) == ("weak", "carrier") and "uorf_carrier_only" in c["reasons"]
    hom = classify(uorf_row(moi_set=["AR"], zygosity="hom", gt="1/1", vaf=1.0), [])
    assert (hom["tier"], hom["pattern"]) == ("look", "biallelic") and "uorf_carrier_only" not in hom["reasons"]
    # dominant and recessive conditions, no established mechanism: read as carrier, so the same demotion
    both = classify(uorf_row(moi_set=["AD", "AR"], hi_score=None, loeuf=0.9), [])
    assert (both["tier"], both["pattern"]) == ("weak", "dominant_or_carrier") and "uorf_carrier_only" in both["reasons"]
    # two copies, in frame: one level off
    ext = classify(uorf_row(moi_set=["AR"], zygosity="hom", gt="1/1", vaf=1.0, uorf_effect="uaug_extension"), [])
    assert ext["tier"] == "weak" and ext["reasons"].count("uorf_carrier_only") == 0


def test_a_uorf_row_follows_the_frequency_and_quality_rules():
    assert tier(**uorf_row(af_gnomad=0.0001)) == ("look", "dominant")  # 1e-4 is still rare for a dominant reading
    assert tier(**uorf_row(af_gnomad=0.0002)) is None  # too common for a dominant reading
    assert tier(**uorf_row(moi_set=["AR"], af_gnomad=0.01)) == ("weak", "carrier")  # 1% for a recessive reading
    assert tier(**uorf_row(moi_set=["AR"], af_gnomad=0.011)) is None
    assert tier(**uorf_row(gq=5))[0] == "check"
    assert tier(**uorf_row(hard_to_map=["segdup"])) == ("weak", "dominant")
    assert exclusion(uorf_row(clinvar_sig="B", clinvar_stars=2)) == "clinvar_benign"
    assert exclusion(uorf_row(clinvar_sig="P", clinvar_stars=2, clinvar_is_plp=True)) is not None  # the screen's


def test_a_uorf_row_takes_every_other_kind_as_second_hit_and_no_other_row_takes_it():
    lof = row(moi_set=["AR"], gene="GR")
    sp = splice_row(moi_set=["AR"], gene="GR", pos=3000)
    inf = inframe_row(moi_set=["AR"], gene="GR", pos=4000)
    up = uorf_row(moi_set=["AR"], gene="GR", pos=5000)
    splice_excluded: dict[str, int] = {}
    inframe_excluded: dict[str, int] = {}
    uorf_excluded: dict[str, int] = {}
    out, excluded = evaluate([lof, sp, inf, up, uorf_row(gene="GX", pos=6000, moi_set=[])], [], splice_excluded,
                             inframe_excluded, uorf_excluded)  # fmt: skip
    by_kind = {c["kind"]: c for c in out}
    assert (by_kind["lof"]["pattern"], by_kind["lof"]["n_hits_in_gene"]) == ("carrier", 1)
    assert (by_kind["splice"]["pattern"], by_kind["splice"]["n_hits_in_gene"]) == ("two_hits_phase_unknown", 2)
    assert (by_kind["inframe"]["pattern"], by_kind["inframe"]["n_hits_in_gene"]) == ("two_hits_phase_unknown", 3)
    assert (by_kind["uorf"]["pattern"], by_kind["uorf"]["n_hits_in_gene"]) == ("two_hits_phase_unknown", 4)
    assert by_kind["uorf"]["tier"] == "look" and "uorf_carrier_only" not in by_kind["uorf"]["reasons"]
    assert excluded == {} and splice_excluded == {} and inframe_excluded == {} and uorf_excluded == {"no_disease_gene": 1}
    # the screen's P/LP allele is a second hit too; two uorf rows of one recessive gene see each other
    with_screen, _ = evaluate([uorf_row(moi_set=["AR"], gene="GS")], [hit(gene="GS")])
    assert with_screen[0]["pattern"] == "two_hits_phase_unknown" and "second_hit_is_clinvar_plp" in with_screen[0]["reasons"]
    pair, _ = evaluate([uorf_row(moi_set=["AR"], gene="GQ", pos=10), uorf_row(moi_set=["AR"], gene="GQ", pos=20)], [])
    assert [c["pattern"] for c in pair] == ["two_hits_phase_unknown"] * 2
    # within a tier the uorf rows come last
    same_tier, _ = evaluate([uorf_row(gene="G0", pos=5), inframe_row(gene="G1", pos=10), row(gene="G3", pos=30, hi_score=2)], [])
    assert [(c["tier"], c["kind"]) for c in same_tier] == [("look", "lof"), ("look", "inframe"), ("look", "uorf")]


def _utr_model(transcript_id: str, gene: str, gene_id: str, start: int, seq: str):
    from genomemo import utr5

    return utr5.Utr5(transcript_id, gene, gene_id, "chr1", "+", ((start, start + len(seq) - 1),), seq, "ATG",
                     utr5._existing_oorf(seq, "ATG"))  # fmt: skip


# GENEH (dominant, HI 3), UTR chr1:589-604 "ACCCTGGACCACGGCC": C>A at 592 makes ATG at index 3 (A at -3, G at +4: strong;
# 13 bases to the CDS: out of frame); C>T at 600 makes ATG at index 10, but chr1:600 C>T is already the stop-gain (LoF)
# row; a deletion at 604 runs past the UTR's last base. GENEA (recessive), UTR chr1:60-82
# "TCCCTGCACCCTGGCCCCCCCCC": C>A at 63 makes an ATG with a weak Kozak (set aside), C>A at 70 one with a strong Kozak.
UORF_CALLS = """
    SELECT * FROM (VALUES
      ('chr1', 592, 'C', 'A', 'snv', '0/1', 'het', 1::TINYINT, false, NULL::BIGINT, 50.0::FLOAT, 'PASS', 30, 99, 15, 15, 0.5::FLOAT, NULL, true, 'S1'),
      ('chr1', 604, 'CC', 'C', 'del', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1'),
      ('chr1', 63, 'C', 'A', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1'),
      ('chr1', 70, 'C', 'A', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1')
    ) t(chrom, pos, ref, alt, vtype, gt, zygosity, dosage, phased, ps, qual, filter, dp, gq, ad_ref, ad_alt, vaf, vcf_id, in_callable, sample)
"""  # fmt: skip


def test_uorf_rows_on_a_synthetic_lake_leave_the_other_rows_as_they_were(lake, monkeypatch):
    from genomemo import utr5

    lk = lake / "lake"
    con = duckdb.connect()
    base = candidates.run_candidates("S1")  # no gene models in this lake: the class is not assessed
    assert base["uorf"]["assessed"] is False and "transcripts" in base["uorf"]["reason"]
    before = con.execute(f"SELECT * FROM read_parquet('{lk}/candidates/*/*.parquet') ORDER BY pos").fetchall()
    assert all(r is None for r in con.execute(f"SELECT uorf_effect, uorf_kozak, uorf_distance FROM "
                                              f"read_parquet('{lk}/candidates/*/*.parquet')").fetchall()[0])  # fmt: skip

    _add_calls_and_csq(lk, UORF_CALLS, f"SELECT * FROM read_parquet('{lk}/csq_all/*.parquet') WHERE false")
    models = [_utr_model("TH1", "GENEH", "ENSGH", 589, "ACCCTGGACCACGGCC"),
              _utr_model("ENSTSYN1", "GENEA", "ENSGSYN1", 60, "TCCCTGCACCCTGGCCCCCCCCC")]
    monkeypatch.setattr(utr5, "missing_inputs", lambda con: None)
    monkeypatch.setattr(utr5, "load_models", lambda con, genes=None: models)
    out = candidates.run_candidates("S1")

    after = con.execute(f"SELECT * FROM read_parquet('{lk}/candidates/*/*.parquet') WHERE kind <> 'uorf' ORDER BY pos").fetchall()
    for x, y in zip(before, after):
        assert x == y, [(i, a, b) for i, (a, b) in enumerate(zip(x, y)) if a != b]
    assert len(after) == len(before) and out["excluded"] == base["excluded"]
    assert out["splice"] == base["splice"] and out["inframe"] == base["inframe"]
    got = {r[0]: r[1:] for r in con.execute(f"""
        SELECT pos, gene, tier, pattern, reasons, uorf_effect, uorf_kozak, uorf_distance, transcript_id
        FROM read_parquet('{lk}/candidates/*/*.parquet') WHERE kind = 'uorf'""").fetchall()}  # fmt: skip
    assert set(got) == {592, 70}  # 600 stays the stop-gain (LoF) row it was; 63 (weak Kozak) and 604 are not rows
    assert got[592][:3] == ("GENEH", "look", "dominant") and got[592][4:] == ("uaug_oorf", "strong", 13, "TH1")
    assert "lof_mechanism_established" in got[592][3]
    # GENEA: the screen's P/LP het and the missense lead are second hits of the uorf row, never the other way round
    assert got[70][:3] == ("GENEA", "look", "two_hits_phase_unknown") and "second_hit_is_clinvar_plp" in got[70][3]
    assert got[70][4:] == ("uaug_oorf", "strong", 13, "ENSTSYN1")
    up = out["uorf"]
    assert (up["assessed"], up["max_tier"], up["kozak_read"]) == (True, "look", ["strong", "moderate"])
    assert (up["n_transcripts"], up["utr_bases"], up["n_alleles"], up["n_rare"], up["n_rare_assessed"]) == (2, 39, 5, 5, 4)
    assert up["rare_not_assessed"] == {"crosses_utr_boundary": 1} and up["rare_set_aside"] == {"kozak_weak": 1}
    assert (up["n_rare_no_event"], up["n_rare_gathered"], up["n_gathered"], up["n_left_to_other_kind"]) == (0, 3, 3, 1)
    assert up["excluded"] == {} and up["by_tier"] == {"lead": 0, "look": 2, "carrier": 0, "check": 0, "weak": 0}
    meta = json.loads((lk / "_meta" / "candidates_S1.json").read_text())
    assert meta["details"]["uorf"]["n_gathered"] == 3

    from fastapi.testclient import TestClient

    from genomemo import api, tools

    rows = tools.call_tool("rare_candidates", {"sample": "S1"})["rows"]
    assert {(r["gene"], r.get("uorf_effect")) for r in rows if r["kind"] == "uorf"} == {("GENEH", "uaug_oorf"),
                                                                                       ("GENEA", "uaug_oorf")}
    assert all("uorf_effect" not in r for r in rows if r["kind"] != "uorf")
    web = TestClient(api.app, base_url="http://127.0.0.1:8765")
    got_api = web.get("/api/samples/S1/candidates").json()
    assert got_api["run"]["uorf"]["by_tier"]["look"] == 2
    assert [r["kind"] for r in got_api["rows"] if r["tier"] == "look"][-2:] == ["uorf", "uorf"]


def test_readers_cope_with_a_table_written_before_the_uorf_columns(lake):
    """A `candidates` table and a run written before the kind existed: no uorf column, no `details.uorf`."""
    from fastapi.testclient import TestClient

    from genomemo import api, tools

    lk = lake / "lake"
    candidates.run_candidates("S1")
    con = duckdb.connect()
    part = next((lk / "candidates").glob("*/*.parquet"))
    con.execute(f"COPY (SELECT * EXCLUDE (uorf_effect, uorf_kozak, uorf_distance) FROM read_parquet('{part}')) "
                f"TO '{part}.new' (FORMAT parquet)")  # fmt: skip
    part.with_name(part.name + ".new").replace(part)
    meta_path = lk / "_meta" / "candidates_S1.json"
    meta = json.loads(meta_path.read_text())
    del meta["details"]["uorf"]
    meta_path.write_text(json.dumps(meta))
    out = tools.call_tool("rare_candidates", {"sample": "S1"})
    assert out["run"]["uorf"]["assessed"] is False and len(out["rows"]) == 2
    web = TestClient(api.app, base_url="http://127.0.0.1:8765")
    got = web.get("/api/samples/S1/candidates").json()
    assert got["available"] is True and "uorf_effect" not in got["rows"][0]
