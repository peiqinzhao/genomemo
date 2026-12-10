"""Structural-variant leads (genomemo.sv_leads) on synthetic events only: no real genotype or call."""

from __future__ import annotations

from dataclasses import replace

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import synthetic_lake

from genomemo import sv_leads as L

R = L.Rules()


def ev(**over) -> dict:
    base = {
        "sv_id": "E1", "source": "sv", "chrom": "chr1", "start_pos": 1000, "end_pos": 5999, "svtype": "DEL",
        "svlen": 5000, "ins_len": None, "ins_kind": None, "dup_len": None, "zygosity": "het", "copies": 2,
        "copy_number": None, "gq": 99, "qual": 50.0, "filter": "PASS", "support": "both_callers", "confident": True,
        "not_confident": [], "flags": [], "segdup_share": 0.0, "ends_in_segdup": 0, "merged_with": None,
        "gnomad_match": "matched", "gnomad_site_id": "g1", "gnomad_af": 1e-5, "gnomad_af_max": 1e-5,
        "gnomad_af_eas": None, "gnomad_an_eas": None, "gnomad_nhomalt": 0,
        "kg_match": "no_match", "kg_site_id": None, "kg_af": None, "kg_af_max": None, "kg_af_eas": None,
        "kg_an_eas": None, "kg_nhomalt": None,
    }  # fmt: skip
    return {**base, **over}


def gene(**over) -> dict:
    base = {
        "sv_id": "E1", "symbol": "GENED", "gene_id": "ENSGSYN9", "biotype": "protein_coding", "hit": "whole_gene",
        "n_exons": 10, "n_coding_exons": 9, "n_exons_hit": 10, "exons_hit": list(range(1, 11)), "coding_exons_hit": 9,
        "cds_bp": 1000, "cds_bp_hit": 1000, "cds_share": 1.0, "breakpoints_in_transcript": 0,
        "cds_ends_hit": ["start", "stop"], "frame": None, "hi_score": 3, "ts_score": None, "loeuf": 0.2, "pli": 1.0,
        "moi_set": ["AD"], "in_acmg_sf": False, "n_diseases": 1,
    }  # fmt: skip
    return {**base, **over}


def region(**over) -> dict:
    base = {"sv_id": "E1", "isca_id": "ISCA-SYN-1", "region_name": "Synthetic region", "region_start": 1100,
            "region_end": 5900, "region_cover": 1.0, "event_cover": 0.96, "hi_score": 3, "ts_score": None}  # fmt: skip
    return {**base, **over}


def run(events, genes=(), regions=(), hits=(), rules=R, common=None, trace=None):
    g: dict[str, list] = {}
    for x in genes:
        g.setdefault(x["sv_id"], []).append(x)
    r: dict[str, list] = {}
    for x in regions:
        r.setdefault(x["sv_id"], []).append(x)
    data = {"events": list(events), "genes": g, "regions": r, "hits": list(hits), "inputs": {}}
    return L.evaluate(data, rules, common, {"GENED": ["Synthetic disease D"]}, trace)


def one(*a, **k) -> dict:
    rows, _ = run(*a, **k)
    assert len(rows) == 1, rows
    return rows[0]


# --------------------------------------------------------------------------- patterns and tiers


def test_a_rare_deletion_of_a_gene_where_one_copy_lost_causes_disease_is_a_lead():
    r = one([ev()], [gene()])
    assert (r["tier"], r["pattern"], r["mechanism"]) == ("lead", "dominant", "lof_mechanism_established")
    assert r["copies_lost"] == "one" and r["effect"] == "whole_gene" and r["diseases"] == ["Synthetic disease D"]
    assert (r["chrom"], r["start_pos"], r["end_pos"], r["svlen"]) == ("chr1", 1000, 5999, 5000)


@pytest.mark.parametrize("hi, loeuf, tier, reason", [
    (2, 1.0, "look", "lof_mechanism_some_evidence"),
    (None, 0.3, "look", "lof_constrained_gene:loeuf=0.30"),
    (30, 0.2, "weak", "lof_mechanism_unlikely:hi=30"),
    (None, 1.2, "weak", "lof_mechanism_not_established"),
    (1, 1.2, "weak", "clingen_hi_little_or_no_evidence:hi=1"),
])  # fmt: skip
def test_the_mechanism_rule_is_the_one_the_small_variant_leads_use(hi, loeuf, tier, reason):
    r = one([ev()], [gene(hi_score=hi, loeuf=loeuf)])
    assert r["tier"] == tier and reason in r["reasons"]


def test_both_copies_of_a_recessive_gene_is_a_lead_one_copy_is_carrier_status():
    r = one([ev(zygosity="hom")], [gene(moi_set=["AR"])])
    assert (r["tier"], r["pattern"], r["copies_lost"]) == ("lead", "biallelic", "both")
    r = one([ev()], [gene(moi_set=["AR"])])
    assert (r["tier"], r["pattern"]) == ("carrier", "carrier") and "small_variants_on_other_copy" in r["not_assessed"]
    r = one([ev(zygosity="hom", gnomad_nhomalt=3)], [gene(moi_set=["AR"])])
    assert r["tier"] == "look" and "population_homozygotes:3" in r["reasons"]


def test_the_only_copy_of_a_mans_chrx_and_one_of_a_womans_two():
    r = one([ev(chrom="chrX", zygosity="hemi", copies=1)], [gene(moi_set=["XL"])])
    assert (r["tier"], r["pattern"], r["copies_lost"]) == ("lead", "hemizygous", "only")
    r = one([ev(chrom="chrX")], [gene(moi_set=["XL"])])
    assert (r["tier"], r["pattern"]) == ("look", "x_linked_het")
    r = one([ev(chrom="chrX", zygosity="hemi", copies=1)], [gene(moi_set=["AR"])])
    assert r["pattern"] == "hemizygous"


def test_a_gene_with_dominant_and_recessive_conditions_is_look_at_most():
    r = one([ev()], [gene(moi_set=["AD", "AR"])])
    assert (r["tier"], r["pattern"]) == ("look", "dominant_or_carrier")
    r = one([ev(gnomad_af_max=0.01, gnomad_af=0.01)], [gene(moi_set=["AD", "AR"])])
    assert (r["tier"], r["pattern"]) == ("carrier", "carrier") and "too_common_for_dominant_reading" in r["reasons"]
    r = one([ev()], [gene(moi_set=["AD", "AR"], hi_score=30)])
    assert r["tier"] == "carrier" and "dominant_reading_not_supported" in r["reasons"]


def test_one_deleted_copy_and_a_small_variant_in_the_same_recessive_gene_is_phase_unknown():
    hit = {"chrom": "chr1", "pos": 900, "ref": "A", "alt": "G", "gene": "GENED", "zygosity": "het", "source": "candidate"}
    r = one([ev()], [gene(moi_set=["AR"])], hits=[hit])
    assert (r["tier"], r["pattern"]) == ("look", "two_hits_phase_unknown")
    assert "second_hit:chr1:900 A>G" in r["reasons"] and not any("compound" in x or "trans" in x for x in r["reasons"])
    plp = {**hit, "source": "clinvar_plp"}
    r = one([ev()], [gene(moi_set=["AR"])], hits=[plp])
    assert "second_hit_is_clinvar_plp" in r["reasons"] and "second_hit_is_mild_allele" not in r["reasons"]
    assert "second_hit_is_mild_allele" in one([ev()], [gene(moi_set=["AR"])], hits=[{**plp, "mild_allele": "x"}])["reasons"]


def test_a_small_variant_written_homozygous_inside_a_deleted_stretch_is_flagged_as_one_copy():
    inside = {"chrom": "chr1", "pos": 2000, "ref": "C", "alt": "T", "gene": "GENED", "zygosity": "hom",
              "source": "candidate"}  # fmt: skip
    r = one([ev()], [gene(moi_set=["AR"])], hits=[inside])
    assert r["pattern"] == "two_hits_phase_unknown"  # still phase unknown: the brief keeps genotype_sites unchanged
    assert "second_hit_inside_deletion:chr1:2000 C>T" in r["reasons"]
    assert "small_variant_inside_deletion:chr1:2000 C>T" in r["reasons"] and r["inside_deletion"] == ["chr1:2000 C>T"]
    other_gene = {**inside, "gene": "GENEZ"}  # inside, but another gene: flagged on the event, no second hit
    r = one([ev()], [gene()], hits=[other_gene])
    assert r["pattern"] == "dominant" and r["inside_deletion"] == ["chr1:2000 C>T"]


def test_a_whole_extra_copy_counts_only_where_clingen_says_an_extra_copy_causes_disease():
    dup = ev(svtype="DUP")
    r = one([dup], [gene(ts_score=3)])
    assert (r["tier"], r["pattern"], r["effect"]) == ("lead", "triplosensitive", "whole_gene_duplicated")
    assert "position_of_extra_copy" in r["not_assessed"]
    assert one([dup], [gene(ts_score=2)])["tier"] == "look"
    trace: dict[str, str] = {}
    rows, s = run([dup], [gene(ts_score=None)], trace=trace)
    assert rows == [] and trace == {"E1": "duplication_not_triplosensitive"}
    rows, s = run([dup], [gene(ts_score=3, hit="coding")])
    assert rows == [] and s["excluded"]["partial_duplication"] == 1


def test_most_of_a_clingen_region_is_read_and_a_common_one_is_reduced_penetrance():
    r = one([ev(svlen=4900)], [], [region()])
    assert (r["tier"], r["pattern"], r["mechanism"]) == ("lead", "region_deletion", "haploinsufficient_region")
    assert r["region"] == "Synthetic region" and "clingen_region:ISCA-SYN-1:hi=3" in r["reasons"]
    r = one([ev(gnomad_af_max=0.003, gnomad_af=0.003)], [], [region()])
    assert r["tier"] == "look" and "region_seen_in_population:0.30%" in r["reasons"]
    rows, s = run([ev(gnomad_af_max=0.02, gnomad_af=0.02)], [], [region()])
    assert rows == [] and s["excluded"]["too_common_for_reading"] == 1
    r = one([ev(svtype="DUP")], [], [region(hi_score=None, ts_score=3)])
    assert r["pattern"] == "region_duplication" and r["tier"] == "lead"
    assert L.REGION_MIN_COVER == 0.7  # what gather asks for; a region covered less is not read


def test_the_effect_on_the_gene_sets_how_much_a_deletion_counts():
    part = {"hit": "coding", "cds_share": 0.2, "cds_ends_hit": [], "exons_hit": [4], "coding_exons_hit": 1}
    assert one([ev()], [gene(**part, frame="frameshift")])["tier"] == "lead"
    r = one([ev()], [gene(**part, frame="in_frame")])
    assert r["tier"] == "look" and "in_frame:one_exon" in r["reasons"]
    r = one([ev()], [gene(**{**part, "exons_hit": [10]}, frame="frameshift")])
    assert r["tier"] == "look" and "last_exon_only" in r["reasons"]
    r = one([ev()], [gene(**{**part, "cds_ends_hit": ["stop"]}, frame="unknown")])
    assert r["tier"] == "look" and "cds_end_removed" in r["reasons"]
    r = one([ev()], [gene(**part, frame="unknown")])
    assert "frame_unknown" in r["reasons"] and "reading_frame" in r["not_assessed"]
    assert one([ev()], [gene(**{**part, "cds_ends_hit": ["start"]}, frame="unknown")])["effect"] == "cds_start_removed"
    assert one([ev()], [gene(**{**part, "cds_share": 0.6}, frame="unknown")])["effect"] == "most_of_coding"


def test_an_insertion_in_coding_sequence_counts_one_level_less_and_its_zygosity_is_doubted():
    ins = ev(svtype="INS", svlen=None, ins_len=800, end_pos=1000)
    r = one([ins], [gene(hit="coding")])
    assert (r["tier"], r["effect"], r["svlen"]) == ("look", "insertion", 800)
    assert "insertion_effect_uncertain" in r["reasons"]
    r = one([{**ins, "zygosity": "hom"}], [gene(hit="coding", moi_set=["AR"])])
    assert r["tier"] == "weak" and "insertion_zygosity_uncertain" in r["reasons"]


def test_a_gene_with_a_near_identical_copy_no_module_reads_is_demoted():
    r = one([ev(zygosity="hom")], [gene(symbol="PMS2", moi_set=["AR"])])
    assert r["tier"] == "look" and "pseudogene_or_cnv_gene" in r["reasons"]


def test_unknown_zygosity_is_read_as_one_copy_and_says_so():
    r = one([ev(zygosity="unknown")], [gene(moi_set=["AR"])])
    assert r["copies_lost"] == "one" and r["pattern"] == "carrier" and r["tier"] == "carrier"
    assert "zygosity_unknown" in r["reasons"]


# --------------------------------------------------------------------------- frequency


def test_an_event_in_neither_population_set_is_not_taken_as_rare():
    unmatched = {"gnomad_match": "no_match", "gnomad_af": None, "gnomad_af_max": None}
    r = one([ev(**unmatched, support="breakpoints_only")], [gene()])
    assert r["tier"] == "look" and r["freq_basis"] == "unmatched" and r["af_max"] is None
    assert "not_in_population_sets" in r["reasons"]
    r = one([ev(**unmatched)], [gene()])  # both callers: precision 99% in the validation, no demotion
    assert r["tier"] == "lead" and "not_in_population_sets" in r["reasons"]
    assert one([ev(**unmatched, support="breakpoints_only")], [gene()], rules=replace(R, unmatched="rare"))["tier"] == "lead"
    assert one([ev(**unmatched)], [gene()], rules=replace(R, unmatched="cap_look"))["tier"] == "look"
    assert one([ev(**unmatched)], [gene()], rules=replace(R, unmatched="demote_all"))["tier"] == "look"


def test_a_common_site_next_to_an_unmatched_event_demotes_it_and_a_matched_one_is_left_alone():
    common = {"E1": {"site_id": "s", "source": "gnomad", "af": 0.04}}
    unmatched = {"gnomad_match": "no_match", "gnomad_af": None, "gnomad_af_max": None}
    r = one([ev(**unmatched)], [gene()], common=common)
    assert r["tier"] == "look" and "common_site_nearby:4.00%" in r["reasons"]
    r = one([ev()], [gene()], common=common)
    assert r["tier"] == "lead" and not any(x.startswith("common_site") for x in r["reasons"])


def test_frequency_takes_the_highest_matched_value_and_east_asian_only_with_enough_alleles():
    assert L.frequency(ev(gnomad_af_eas=0.02, gnomad_an_eas=4000)) == (0.02, "matched")
    assert L.frequency(ev(gnomad_af_eas=0.02, gnomad_an_eas=1000)) == (1e-5, "matched")
    assert L.frequency(ev(kg_match="matched", kg_af=0.001, kg_af_max=0.002, kg_af_eas=0.05, kg_an_eas=1166)) == (0.002, "matched")
    assert L.frequency(ev(gnomad_match="no_match")) == (None, "unmatched")
    assert L.frequency(ev(gnomad_af=None, gnomad_af_max=None)) == (None, "matched_without_frequency")


def test_the_recessive_line_keeps_east_asian_founder_deletions_at_carrier_level():
    """The two-gene alpha-globin deletion is at 1.4-1.9% in East Asians: a 1% line would drop it."""
    founder = ev(gnomad_af=0.0007, gnomad_af_max=0.0007, gnomad_af_eas=0.0143, gnomad_an_eas=4054)
    g = gene(moi_set=["AD", "AR", "SD"], hi_score=30, symbol="GENEH")
    r = one([founder], [g])
    assert (r["tier"], r["pattern"]) == ("carrier", "carrier") and r["af_max"] == 0.0143
    rows, s = run([founder], [g], rules=replace(R, recessive_limit=0.01))
    assert rows == [] and s["excluded"]["common"] == 1
    rows, s = run([ev(gnomad_af_max=0.06, gnomad_af=0.06)], [gene(moi_set=["AR"])])
    assert rows == [] and s["excluded"]["common"] == 1


def test_low_quality_breakpoint_only_calls_are_demoted():
    assert one([ev(support="breakpoints_only", gq=30)], [gene()])["tier"] == "look"
    assert "low_gq:30" in one([ev(support="breakpoints_only", gq=30)], [gene()])["reasons"]
    assert one([ev(gq=30)], [gene()])["tier"] == "lead"  # both callers: 98-99% whatever the GQ
    r = one([ev(support="breakpoints_only", ends_in_segdup=2)], [gene()])
    assert r["tier"] == "look" and "ends_in_segdup" in r["reasons"]


# --------------------------------------------------------------------------- exclusions, one row per event


def test_every_exclusion_is_counted_once_and_the_counts_add_up():
    events = [
        ev(sv_id="bnd", svtype="BND", svlen=None),
        ev(sv_id="inv", svtype="INV"),
        ev(sv_id="nc", confident=False),
        ev(sv_id="ig", flags=["ig_tr_locus"]),
        ev(sv_id="small", svlen=200),
        ev(sv_id="insx", svtype="INS", svlen=None, ins_len=None, dup_len=None),
        ev(sv_id="nogene"),
        ev(sv_id="common", gnomad_af=0.2, gnomad_af_max=0.2),
        ev(sv_id="hba"),
        ev(sv_id="nodis"),
        ev(sv_id="pdup", svtype="DUP"),
        ev(sv_id="dupnots", svtype="DUP"),
        ev(sv_id="tcr", gnomad_af=0.001, gnomad_af_max=0.001),
        ev(sv_id="kept"),
    ]  # fmt: skip
    genes = [gene(sv_id=i) for i in ("bnd", "inv", "nc", "ig", "small", "insx", "common", "kept")]
    genes += [gene(sv_id="hba", symbol="HBA1", moi_set=["AD", "AR"]), gene(sv_id="hba", symbol="HBA2", moi_set=["AR"]),
              gene(sv_id="nodis", moi_set=[]), gene(sv_id="pdup", ts_score=3, hit="coding"),
              gene(sv_id="dupnots", ts_score=1), gene(sv_id="tcr")]  # fmt: skip
    trace: dict[str, str] = {}
    rows, s = run(events, genes, trace=trace)
    assert [r["sv_id"] for r in rows] == ["kept"]
    assert trace == {"bnd": "breakend_or_inversion", "inv": "breakend_or_inversion", "nc": "not_confident",
                     "ig": "ig_tr_locus", "small": "under_300", "insx": "unknown_length", "nogene": "no_coding_hit",
                     "common": "common", "hba": "read_module_gene", "nodis": "no_disease_gene",
                     "pdup": "partial_duplication", "dupnots": "duplication_not_triplosensitive",
                     "tcr": "too_common_for_reading"}  # fmt: skip
    assert sum(s["excluded"].values()) + s["n_rows"] == s["n_events"] == len(events)
    assert s["read_module_pointers"] == {"hba": 1} and s["by_tier"]["lead"] == 1
    assert set(s["excluded"]) == set(L.EXCLUSIONS)


def test_genes_a_read_based_module_answers_are_left_to_it_unless_switched_off_for_validation():
    hba = [gene(symbol="HBA1", moi_set=["AD", "AR", "SD"], hi_score=30), gene(symbol="HBA2", moi_set=["AD", "AR"])]
    founder = ev(gnomad_af=0.0007, gnomad_af_max=0.0007, gnomad_af_eas=0.0143, gnomad_an_eas=4054, svlen=19300)
    rows, s = run([founder], hba)
    assert rows == [] and s["excluded"]["read_module_gene"] == 1
    r = one([founder], hba, rules=replace(R, exclude_read_module_genes=False))
    assert r["tier"] == "carrier" and r["genes"] == ["HBA1", "HBA2"]  # the positive control's shape
    r = one([ev()], [gene(), gene(symbol="SMN1", moi_set=["AR"])])
    assert r["gene"] == "GENED" and "read_module_gene:SMN1->smn" in r["reasons"]
    assert {"CYP2A6", "GSTM1", "GSTT1", "UGT2B17", "CYP2D6", "SMN1", "SMN2", "GBA1", "HBA1", "HBA2"} <= set(L.READ_MODULES)


def test_one_row_per_event_that_lists_every_disease_gene_with_the_strongest_reading_first():
    genes = [gene(symbol="GENEA", moi_set=["AR"]), gene(symbol="GENED"), gene(symbol="GENEN", moi_set=[])]
    r = one([ev()], genes)
    assert r["gene"] == "GENED" and r["genes"] == ["GENED", "GENEA"] and r["n_genes"] == 2
    assert [c["gene"] for c in r["gene_calls"]] == ["GENED", "GENEA"]
    assert [c["tier"] for c in r["gene_calls"]] == ["lead", "carrier"]
    assert r["other_genes"] == ["GENEN"]


def test_the_row_matches_the_table_schema():
    rows, _ = run([ev(), ev(sv_id="E2", svtype="DUP")], [gene(), gene(sv_id="E2", ts_score=3)], [region(sv_id="E2")])
    table = pa.Table.from_pylist(rows, schema=L.SCHEMA)
    assert table.num_rows == 2 and set(rows[0]) == set(L.SCHEMA.names)


# --------------------------------------------------------------------------- end to end on a synthetic lake


def _write(lake, table: str, sample: str, rows: list[dict]) -> None:
    out = lake / table / f"sample={sample}"
    out.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows), out / "part.parquet")


@pytest.fixture
def lake(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    lk = root / "lake"
    flags = {"is_representative": True}
    _write(lk, "sv", "S1", [
        {**ev(sv_id="E1", chrom="chr1", start_pos=50, end_pos=400, svlen=351), **flags},  # over GENEA (AR)
        {**ev(sv_id="E2", svtype="BND", svlen=None), **flags},
        {**ev(sv_id="E3", confident=False), **flags},
    ])  # fmt: skip
    _write(lk, "sv_genes", "S1", [{**gene(sv_id="E1", symbol="GENEA", moi_set=["AR"]), "via": "span"}])
    _write(lk, "sv_regions", "S1", [{**region(sv_id="E9"), "via": "span"}])
    return root


def test_the_run_writes_the_table_records_the_counts_and_refuses_a_sample_without_imported_events(lake):
    from genomemo import db

    stats = L.run_sv_leads("S1")
    assert stats["n_events"] == 3 and stats["n_rows"] == 1
    assert stats["excluded"]["breakend_or_inversion"] == 1 and stats["excluded"]["not_confident"] == 1
    con = db.connect()
    (row,) = con.execute("SELECT tier, pattern, genes, reasons FROM sv_leads WHERE sample = 'S1'").fetchall()
    # the synthetic screen holds a P allele of GENEA at chr1:100, inside the deleted stretch, written het
    assert row[0] == "look" and row[1] == "two_hits_phase_unknown" and row[2] == ["GENEA"]
    assert "second_hit_is_clinvar_plp" in row[3]
    src = con.execute("SELECT version, n_rows FROM sources WHERE name = 'sv_leads_S1'").fetchone()
    assert src == (L.METHOD_VERSION, 1)
    with pytest.raises(RuntimeError, match="No imported structural variants"):
        L.run_sv_leads("S2")


def test_an_empty_run_still_writes_every_column(lake, tmp_path):
    L.write("S9", [], lake=tmp_path / "out")
    t = pq.read_table(tmp_path / "out" / "sv_leads" / "sample=S9" / "sv_leads.parquet")
    assert t.num_rows == 0 and t.schema.names == L.SCHEMA.names


def test_the_api_and_the_tool_tell_not_run_from_none_found(lake):
    from fastapi.testclient import TestClient

    from genomemo import api, tools

    web = TestClient(api.app, base_url="http://127.0.0.1:8765")
    before = web.get("/api/samples/S1/sv_leads").json()
    assert before["available"] is False and before["imported"] is True and before["files_registered"] is False
    assert tools.run_tool("structural_variant_leads", {"sample": "S1"})[0]["available"] is False
    L.run_sv_leads("S1")
    api_out = web.get("/api/samples/S1/sv_leads").json()
    assert api_out["available"] is True and len(api_out["rows"]) == 1
    assert api_out["run"]["excluded"]["breakend_or_inversion"] == 1
    out, err = tools.run_tool("structural_variant_leads", {"sample": "S1"})
    assert not err and out["counts_by_tier"]["look"] == 1 and out["rows"][0]["genes"] == ["GENEA"]
    assert tools.run_tool("structural_variant_leads", {"sample": "S1", "gene": "genea"})[0]["total"] == 1
    assert tools.run_tool("structural_variant_leads", {"sample": "S1", "gene": "OTHER"})[0]["total"] == 0
    s2 = web.get("/api/samples/S2/sv_leads").json()
    assert s2["available"] is False and s2["imported"] is False
    rep = web.get("/api/samples/S1/report").json()
    assert rep["sv_leads"]["status"] == "ok" and len(rep["sv_leads"]["items"]) == 1
    assert rep["sv_leads"]["items"][0]["confidence"] == "hint"
