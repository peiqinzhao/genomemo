"""The provider-neutral tool layer (genomemo.tools) on a synthetic lake.

No real genotype is used: the lake is built by tests/synthetic_lake.py. Ensembl is never
called (GENOMEMO_OFFLINE=1, and the lookup is replaced where a test needs to see what it would send).
"""

from __future__ import annotations

import datetime as dt
import inspect
import json
import math
import re
import sys
import types
from decimal import Decimal

import jsonschema
import pytest
import synthetic_lake

from genomemo import rsid as rsid_mod
from genomemo import tools
from genomemo.genotype import Site
from genomemo.tools import ToolError, call_tool, run_tool


@pytest.fixture
def lake(tmp_path, monkeypatch):
    return synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)


@pytest.fixture
def s1(lake, monkeypatch):
    monkeypatch.setenv("GENOMEMO_DEFAULT_SAMPLE", "S1")
    return lake


# --- definitions ------------------------------------------------------------------------------


@pytest.mark.parametrize("spec", list(tools.TOOLS.values()), ids=list(tools.TOOLS))
def test_definition_is_well_formed(spec):
    assert re.fullmatch(r"[a-zA-Z0-9_-]{1,64}", spec.name)
    assert 100 < len(spec.description) < 4096  # Claude Code cuts longer descriptions
    schema = spec.input_schema
    jsonschema.Draft202012Validator.check_schema(schema)
    assert schema["type"] == "object" and schema["additionalProperties"] is False
    assert set(schema["required"]) <= set(schema["properties"])
    params = inspect.signature(spec.func).parameters
    assert set(params) == set(schema["properties"]), "function parameters must match the schema"
    for name, prop in schema["properties"].items():
        assert prop.get("description") or prop.get("enum"), f"{spec.name}.{name} needs a description"
        if name in schema["required"]:
            assert params[name].default is inspect.Parameter.empty
        else:
            assert params[name].default is not inspect.Parameter.empty
            if "default" in prop:
                assert prop["default"] == params[name].default, f"{spec.name}.{name}: schema/function default differ"


def test_anthropic_definitions_shape():
    defs = tools.anthropic_tools()
    assert [d["name"] for d in defs] == list(tools.TOOLS)
    for d in defs:
        assert set(d) == {"name", "description", "input_schema"}
    json.dumps(defs)
    defs[0]["input_schema"]["properties"]["injected"] = {}
    assert "injected" not in tools.TOOLS[defs[0]["name"]].input_schema["properties"]


def test_instructions_carry_the_rules(monkeypatch):
    monkeypatch.setenv("GENOMEMO_DEFAULT_SAMPLE", "S1")
    text = tools.instructions()
    assert len(text) < 4096  # Claude Code cuts server instructions past 4096 characters
    for phrase in ("not a clinical test", "Absence is not a result", "model provider", "Ensembl",
                   "unknown", "plain fact", "Default sample: S1"):  # fmt: skip
        assert phrase in text


def test_every_tool_except_the_lookup_is_closed_world():
    assert [s.name for s in tools.TOOLS.values() if s.open_world] == ["genotype_rsid"]


# --- input validation -------------------------------------------------------------------------

CASES = [
    ("genotype_site", {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G"}, True),
    ("genotype_site", {"chrom": "chr1", "pos": 100, "ref": "A"}, False),  # missing alt
    ("genotype_site", {"chrom": "chr1", "pos": "100", "ref": "A", "alt": "G"}, False),  # string pos
    ("genotype_site", {"chrom": "chr1", "pos": True, "ref": "A", "alt": "G"}, False),  # bool is not an integer
    ("genotype_site", {"chrom": "chr1", "pos": 0, "ref": "A", "alt": "G"}, False),  # below minimum
    ("genotype_site", {"chrom": "chrZ", "pos": 1, "ref": "A", "alt": "G"}, False),  # pattern
    ("genotype_site", {"chrom": "chr1", "pos": 1, "ref": "A", "alt": "G", "x": 1}, False),  # unknown key
    ("genotype_rsid", {"rsid": "rs671"}, True),
    ("genotype_rsid", {"rsid": "671"}, False),
    ("clinical_findings", {"tier": "act"}, True),
    ("clinical_findings", {"tier": "urgent"}, False),  # enum
    ("find_variants", {"impact": ["HIGH", "LOW"]}, True),
    ("find_variants", {"impact": ["MODIFIER"]}, False),  # enum inside items
    ("find_variants", {"max_af": 2}, False),
    ("run_sql", {"query": ""}, False),
    ("run_sql", {"query": "SELECT 1", "max_rows": 5000}, False),
    ("notebook_read", {"slug": "../secret"}, False),
]


@pytest.mark.parametrize(("name", "args", "ok"), CASES)
def test_validation_agrees_with_jsonschema(name, args, ok):
    schema = tools.TOOLS[name].input_schema
    assert jsonschema.Draft202012Validator(schema).is_valid(args) is ok
    if ok:
        tools.validate(schema, args)
    else:
        with pytest.raises(ToolError):
            tools.validate(schema, args)


def test_validation_drops_null_optionals_and_takes_integral_floats():
    schema = tools.TOOLS["clinical_findings"].input_schema
    assert tools.validate(schema, {"tier": None, "limit": 5.0}) == {"limit": 5}
    with pytest.raises(ToolError, match="rsid: expected string"):
        tools.validate(tools.TOOLS["genotype_rsid"].input_schema, {"rsid": None})
    with pytest.raises(ToolError, match="Missing required"):
        tools.validate(tools.TOOLS["genotype_rsid"].input_schema, {})


# --- result shaping ---------------------------------------------------------------------------


def test_jsonable_handles_lake_types():
    out = tools.jsonable({"a": float("nan"), "b": Decimal("0.5"), "c": dt.date(2026, 1, 2), "d": b"xy",
                          "e": (1, 2), "f": 0.4500000178813934, "g": 2512345678.0, "h": 1.234567891e-06})  # fmt: skip
    assert out == {"a": None, "b": 0.5, "c": "2026-01-02", "d": "<2 bytes>", "e": [1, 2], "f": 0.45,
                   "g": 2512345678.0, "h": 1.234568e-06}  # fmt: skip
    json.dumps(out, allow_nan=False)


def test_fit_caps_any_payload():
    huge = {"rows": [{"text": "x" * 2000, "n": i} for i in range(500)], "other": list(range(5000))}
    out = tools.fit(huge)
    assert len(tools.to_json(out)) <= tools.MAX_RESULT_CHARS
    assert out["truncated"] is True and any("size limit" in n for n in out["notes"])
    assert tools.clip("y" * 50, 10).startswith("y" * 10) and "cut: 50 chars" in tools.clip("y" * 50, 10)


def test_run_tool_reports_unexpected_errors(monkeypatch):
    def boom() -> dict:
        raise RuntimeError("disk on fire")

    spec = tools.ToolSpec("boom", "d", {"type": "object", "properties": {}, "required": [],
                                        "additionalProperties": False}, boom)  # fmt: skip
    monkeypatch.setitem(tools.TOOLS, "boom", spec)
    payload, is_error = run_tool("boom", {})
    assert is_error and "disk on fire" in payload["error"]
    payload, is_error = run_tool("no_such_tool", {})
    assert is_error and "boom" in payload["tools"]


# --- samples ----------------------------------------------------------------------------------


def test_sample_is_required_without_a_default(lake):
    payload, is_error = run_tool("genotype_rsid", {"rsid": "rs1001"})
    assert is_error and payload["samples"] == ["S1", "S2"] and "GENOMEMO_DEFAULT_SAMPLE" in payload["error"]
    payload, is_error = run_tool("genotype_rsid", {"rsid": "rs1001", "sample": "S9"})
    assert is_error and payload["samples"] == ["S1", "S2"]


def test_default_sample_is_used_and_checked(lake, monkeypatch):
    monkeypatch.setenv("GENOMEMO_DEFAULT_SAMPLE", "S1")
    assert call_tool("genotype_rsid", {"rsid": "rs1001"})["sample"] == "S1"
    monkeypatch.setenv("GENOMEMO_DEFAULT_SAMPLE", "S9")
    with pytest.raises(ToolError, match="GENOMEMO_DEFAULT_SAMPLE"):
        call_tool("genotype_rsid", {"rsid": "rs1001"})


def test_list_samples(lake):
    out = call_tool("list_samples")
    by_id = {s["id"]: s for s in out["samples"]}
    assert by_id["S1"]["callable_chromosomes"] == ["chr1"] and by_id["S2"]["callable_chromosomes"] == []
    assert by_id["S1"]["analyses"]["clinical_screen"]["run"] is True
    assert by_id["S2"]["analyses"]["clinical_screen"]["run"] is False
    assert out["default_sample"] is None and out["rsid_lookup_offline"] is True


def test_tables(lake):
    out = call_tool("list_tables")
    names = {t["table"] for t in out["tables"]}
    assert {"calls", "callable", "clinvar", "findings", "sources"} <= names
    calls = next(t for t in out["tables"] if t["table"] == "calls")
    assert "only the alleles the sample carries" in calls["note"]
    assert {s["name"]: s["version"] for s in out["sources"]} == {"clinvar": "synthetic-1", "findings_S1": "screen synthetic"}
    desc = call_tool("describe_table", {"table": "calls"})
    assert desc["rows_by_sample"] == {"S1": 4, "S2": 1}
    assert {"column": "zygosity", "type": "VARCHAR"} in desc["columns"]
    with pytest.raises(ToolError, match="No table"):
        call_tool("describe_table", {"table": "nope"})


# --- genotypes --------------------------------------------------------------------------------


def _one(out):
    assert len(out["alleles"]) == 1
    return out["alleles"][0]


def test_genotype_rsid_direct_call_with_context(s1):
    a = _one(call_tool("genotype_rsid", {"rsid": "RS1001"}))
    assert (a["status"], a["known_by"], a["genotype"], a["confident"]) == ("het", "direct_call", "A/G", True)
    assert a["gq"] == 99 and a["dp"] == 30 and a["filter"] == "PASS"
    assert a["clinvar"][0]["sig"] == "P" and a["clinvar"][0]["stars"] == 2
    assert a["consequences"][0]["impact"] == "MODERATE" and a["consequences_computed"] is True
    assert a["frequency"]["af_wbbc"] == 0.03


def test_genotype_rsid_callable_reference_and_unknown(s1):
    ref = _one(call_tool("genotype_rsid", {"rsid": "rs1002"}))
    assert (ref["status"], ref["known_by"], ref["genotype"]) == ("hom_ref", "callable_reference", "G/G")
    assert ref["consequences_computed"] is False and ref["frequency"] is None
    unk = _one(call_tool("genotype_rsid", {"rsid": "rs1003"}))
    assert (unk["status"], unk["known_by"], unk["genotype"], unk["confident"]) == ("unknown", "unknown", None, False)
    assert "Never report this as absent" in unk["meaning"]
    no_callable = _one(call_tool("genotype_rsid", {"rsid": "rs1002", "sample": "S2"}))
    assert no_callable["status"] == "unknown" and "no callable-region information" in no_callable["notes"][0]


def test_genotype_rsid_not_found(s1):
    with pytest.raises(ToolError, match="no GRCh38 mapping"):
        call_tool("genotype_rsid", {"rsid": "rs424242"})


def test_lg_offline_blocks_the_lookup(s1, monkeypatch):
    def forbidden(rsid):
        raise AssertionError("Ensembl must not be called when GENOMEMO_OFFLINE=1")

    monkeypatch.setattr(rsid_mod, "_from_ensembl", forbidden)
    assert call_tool("genotype_rsid", {"rsid": "rs1001", "offline": False})["resolved_via"] == "clinvar"


def test_online_lookup_sends_only_the_rsid(s1, monkeypatch):
    sent = []
    monkeypatch.delenv("GENOMEMO_OFFLINE")
    monkeypatch.setattr(rsid_mod, "_from_ensembl", lambda rsid: sent.append(rsid) or [])
    out = call_tool("genotype_rsid", {"rsid": "rs1001"})
    assert sent == ["rs1001"] and out["alleles"][0]["status"] == "het"


def test_genotype_site(s1, monkeypatch):
    monkeypatch.setattr(rsid_mod, "normalise", lambda sites: sites)
    a = _one(call_tool("genotype_site", {"chrom": "1", "pos": 100, "ref": "a", "alt": "g"}))
    assert (a["chrom"], a["status"], a["known_by"]) == ("chr1", "het", "direct_call")
    low = _one(call_tool("genotype_site", {"chrom": "chr1", "pos": 300, "ref": "G", "alt": "A"}))
    assert low["status"] == "het" and low["confident"] is False
    assert any("FILTER" in n for n in low["notes"]) and any("GQ" in n for n in low["notes"])
    other = _one(call_tool("genotype_site", {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "T"}))
    assert (other["status"], other["known_by"]) == ("other_allele", "direct_call")


def test_genotype_site_reports_reference_mismatch(s1, monkeypatch):
    def bad(sites: list[Site]) -> list[Site]:
        raise ValueError("Alleles do not match the GRCh38 reference: REF mismatch")

    monkeypatch.setattr(rsid_mod, "normalise", bad)
    with pytest.raises(ToolError, match="ref must be the reference"):
        call_tool("genotype_site", {"chrom": "chr1", "pos": 100, "ref": "C", "alt": "G"})


# --- genes, variants, analyses ----------------------------------------------------------------


def test_gene_report(s1):
    out = call_tool("gene_report", {"gene": "genea"})
    assert out["gene"]["symbol"] == "GENEA" and out["cds_callable_pct"] == 100.0
    assert out["plp_known"] == 3 and out["plp_assessable"] == 2
    assert out["n_variants_in_gene"] == 3  # pos 300 is carried but neither annotated nor ClinVar-noted
    assert [v["pos"] for v in out["variants"]] == [100, 200]
    assert out["inheritance"]["moi_set"] == ["AR"] and out["diseases"][0]["classification"] == "Definitive"
    cut = call_tool("gene_report", {"gene": "GENEA", "limit": 1})
    assert len(cut["variants"]) == 1 and cut["truncated"] is True
    with pytest.raises(ToolError) as e:
        call_tool("gene_report", {"gene": "GENEZ"})
    assert e.value.details["similar_symbols"] == ["GENEA"]


def test_gene_report_without_callable_data(lake):
    out = call_tool("gene_report", {"gene": "GENEA", "sample": "S2"})
    assert out["cds_callable_pct"] is None and any("no callable-region data" in n for n in out["notes"])


def test_find_variants(s1):
    assert call_tool("find_variants", {"impact": ["HIGH"]})["total"] == 0
    assert [r["pos"] for r in call_tool("find_variants", {})["rows"]] == [100, 200]
    # pos 100 is common in WBBC (0.03); pos 200 was never observed and counts as 0
    assert [r["pos"] for r in call_tool("find_variants", {"max_af": 0.01})["rows"]] == [200]
    assert [r["pos"] for r in call_tool("find_variants", {"clinvar_sig": ["P"]})["rows"]] == [100]
    paged = call_tool("find_variants", {"limit": 1})
    assert paged["truncated"] is True and "offset" in paged["notes"][-1]


def test_clinical_findings(s1):
    out = call_tool("clinical_findings", {})
    assert out["counts_by_tier"]["carrier"] == 1 and out["counts_by_tier"]["weak"] == 1
    assert [r["tier"] for r in out["rows"]] == ["carrier"]  # weak is left out by default
    assert out["rows"][0]["reasons"] == ["het P/LP in a recessive gene"]
    assert [r["tier"] for r in call_tool("clinical_findings", {"tier": "weak"})["rows"]] == ["weak"]
    none = call_tool("clinical_findings", {"sample": "S2"})
    assert none["rows"] == [] and "genomemo screen -s S2" in none["notes"][0]


def test_pharmacogenomics(s1):
    genes = call_tool("pharmacogenomics_genes", {})
    assert {g["gene"]: g["status"] for g in genes["genes"]} == {"GENEP": "called", "GENEQ": "not_called"}
    compact = call_tool("pharmacogenomics_drugs", {})
    assert compact["detail"] == "compact" and "recommendation" not in compact["rows"][0]
    assert {r["drug"]: r["matched"] for r in compact["rows"]} == {"drugalpha": True, "drugbeta": False}
    full = call_tool("pharmacogenomics_drugs", {"drug": "ALPHA"})
    rec = full["rows"][0]["recommendation"]
    assert full["detail"] == "full" and len(rec) < 900 and "cut:" in rec
    unmatched = call_tool("pharmacogenomics_drugs", {"gene": "geneq"})["rows"][0]
    assert unmatched["matched"] is False and unmatched["notes"] == "GENEQ not called"
    assert call_tool("pharmacogenomics_genes", {"sample": "S2"})["available"] is False


def test_traits_flag_sensitive_rows(s1):
    compact = call_tool("traits", {})
    assert compact["detail"] == "compact" and "explanation" not in compact["rows"][0]
    assert {r["entry_id"]: r["sensitive"] for r in compact["rows"]} == {"t_plain": False, "t_sensitive": True}
    full = call_tool("traits", {"category": "cat_b"})
    assert full["rows"][0]["explanation"] == "Explanation B." and full["rows"][0]["sensitive"] is True
    assert call_tool("traits", {"sample": "S2"})["available"] is False


def test_report_unavailable_when_module_missing(s1, monkeypatch):
    monkeypatch.setitem(sys.modules, "genomemo.report", None)  # import raises ModuleNotFoundError
    out = call_tool("plain_language_report", {})
    assert out["available"] is False and "not available" in out["reason"]


def test_report_is_returned_when_present(s1, monkeypatch):
    fake = types.ModuleType("genomemo.report")
    fake.build_report = lambda con, sample: {"sample": sample, "sections": ["x" * 5000] * 50}
    monkeypatch.setitem(sys.modules, "genomemo.report", fake)
    out = call_tool("plain_language_report", {})
    assert out["available"] is True and out["report"]["sample"] == "S1"
    assert len(tools.to_json(out)) <= tools.MAX_RESULT_CHARS and out["truncated"] is True


def test_notebook(lake):
    listing = call_tool("notebook_list")
    assert listing["entries"][0]["slug"] == "2026-01-01-synthetic"
    assert listing["entries"][0]["date"] == "2026-01-01" and "body" not in listing["entries"][0]
    page = call_tool("notebook_read", {"slug": "2026-01-01-synthetic", "max_chars": 500})
    assert page["title"] == "Synthetic question" and len(page["body"]) == 500
    assert page["truncated"] is True and page["next_offset"] == 500
    rest = call_tool("notebook_read", {"slug": "2026-01-01-synthetic", "offset": 500, "max_chars": 20_000})
    whole = call_tool("notebook_read", {"slug": "2026-01-01-synthetic", "max_chars": 20_000})
    assert "truncated" not in rest and page["body"] + rest["body"] == whole["body"]
    with pytest.raises(ToolError, match="No notebook entry"):
        call_tool("notebook_read", {"slug": "secret"})


def test_every_result_is_bounded_json(s1, monkeypatch):
    monkeypatch.setattr(rsid_mod, "normalise", lambda sites: sites)
    monkeypatch.setitem(sys.modules, "genomemo.report", None)
    calls = {"list_samples": {}, "list_tables": {}, "describe_table": {"table": "findings"},
             "genotype_rsid": {"rsid": "rs1001"}, "genotype_site": {"chrom": "chr1", "pos": 1, "ref": "A", "alt": "C"},
             "gene_report": {"gene": "GENEA"}, "find_variants": {}, "clinical_findings": {}, "rare_candidates": {},
             "structural_variant_leads": {}, "ancestry": {},
             "haplogroups": {}, "mitochondrial_dna": {}, "carrier_screening": {},
             "polygenic_scores": {},
             "pharmacogenomics_genes": {}, "pharmacogenomics_drugs": {}, "traits": {}, "plain_language_report": {},
             "notebook_list": {}, "notebook_read": {"slug": "2026-01-01-synthetic"},
             "run_sql": {"query": "SELECT * FROM findings"}}  # fmt: skip
    assert set(calls) == set(tools.TOOLS)
    for name, args in calls.items():
        payload, is_error = run_tool(name, args)
        assert not is_error, (name, payload)
        text = tools.to_json(payload)
        assert len(text) <= tools.MAX_RESULT_CHARS
        json.loads(text, parse_constant=lambda c: math.nan)


# --- maternal and paternal lines ---------------------------------------------------------------


def test_haplogroups_tool_says_not_run_then_returns_both_lines_with_their_limits(s1, monkeypatch):
    from genomemo.ancestry import haplogroups as hg

    out = call_tool("haplogroups", {})
    assert out["available"] is False and "not a result" in out["reason"]
    monkeypatch.setattr(hg, "LAKE", s1 / "lake")
    hg.write_table("S1", [
        hg.empty_row("maternal") | {"status": "called", "haplogroup": "R1", "clade": "R", "path": ["N", "R", "R1"],
                                    "depth": 3, "tool": "Haplogrep 3", "tree": "Test tree 1"},
        hg.empty_row("paternal") | {"status": "no_data", "reasons": ["the data has no Y chromosome"],
                                    "defining_markers": [f"M{i}" for i in range(40)]},
    ])  # fmt: skip
    out = call_tool("haplogroups", {})
    mt, y = out["lines"]
    assert (mt["line"], mt["status"], mt["haplogroup"], mt["path"]) == ("maternal", "called", "R1", ["N", "R", "R1"])
    assert (y["status"], y["haplogroup"]) == ("no_data", None) and len(y["defining_markers"]) == 13  # capped
    notes = " ".join(out["notes"])
    assert "one line of ancestors" in notes and "cannot tell" in notes and "place of" in notes
    assert len(tools.to_json(out)) < tools.MAX_RESULT_CHARS
    assert "haplogroups" in tools.INSTRUCTIONS and len(tools.INSTRUCTIONS) <= 4096


# --- mitochondrial DNA --------------------------------------------------------------------------


def test_mitochondrial_tool_says_not_run_then_returns_shares_with_their_limits(s1, monkeypatch):
    from genomemo import mito

    out = call_tool("mitochondrial_dna", {})
    assert out["available"] is False and "not a result" in out["reason"]
    monkeypatch.setattr(mito, "LAKE", s1 / "lake")
    summary = {c: ([] if t.endswith("[]") else None) for c, t in mito.SUMMARY_SCHEMA}
    summary.update(status="ok", input="vcf", mt_rnr1_status="no_call", mt_rnr1_reason="position not readable",
                   n_heteroplasmy=1, mixture_suspected=False)
    mito._write(mito.TABLE, mito.SUMMARY_SCHEMA, "S1", [summary])
    rows = []
    for pos, kinds, tier, share in ((4000, ["heteroplasmy"], None, 0.3), (3243, ["disease", "heteroplasmy"], "act", 0.2),
                                    (5000, ["disease"], "check", 0.04)):
        row = {c: ([] if t.endswith("[]") else None) for c, t in mito.VARIANT_SCHEMA}
        row.update(pos=pos, ref="A", alt="G", kinds=kinds, tier=tier, share=share, state="heteroplasmic",
                   flags=[f"f{i}" for i in range(20)])
        rows.append(row)
    mito._write(mito.TABLE_VARIANTS, mito.VARIANT_SCHEMA, "S1", rows)
    out = call_tool("mitochondrial_dna", {})
    assert out["available"] and out["summary"]["mt_rnr1_status"] == "no_call" and out["n_variants"] == 3
    assert [v["pos"] for v in out["variants"]] == [3243, 5000, 4000]  # disease rows first, by tier
    assert len(out["variants"][0]["flags"]) == 9  # capped, with a marker
    notes = " ".join(out["notes"])
    assert "share of reads" in notes and "neither confirms nor excludes" in notes and "never normal" in notes
    assert len(tools.to_json(out)) < tools.MAX_RESULT_CHARS
    assert "mitochondrial_dna" in tools.INSTRUCTIONS and len(tools.INSTRUCTIONS) <= 4096


def test_models_are_told_how_to_read_repeat_sizes_and_to_keep_sensitive_loci_unprompted():
    note = tools.TABLE_NOTES["repeats"]
    assert "never 'normal'" in note and "not that there is none" in note and "lead only" in note
    assert "never mention their result unprompted" in note and "genetic counselling" in note
    assert "repeats" in tools.INSTRUCTIONS and "sensitive rows only if asked" in tools.INSTRUCTIONS
    assert len(tools.INSTRUCTIONS) <= 4096
    assert "table repeats" in tools.BLIND_SPOT_GENES["HTT"] and "table repeats" in tools.BLIND_SPOT_GENES["FMR1"]


def test_the_sv_table_notes_say_import_only_and_keep_absence_and_no_match_from_being_misread() -> None:
    note = tools.TABLE_NOTES["sv"]
    assert "IMPORT ONLY" in note and "is_representative" in note and "no_match is NOT rare" in note
    assert "no row never means no deletion" in note and "Never a clinical result" in note
    assert "Never 'no deletion'" in tools.TABLE_NOTES["cnv_ref_segments"]
    assert "confident first" in tools.TABLE_NOTES["sv_genes"]


def test_a_finding_row_names_the_expert_panel_whose_mode_it_was_read_by():
    row = {"tier": "carrier", "pattern": "carrier", "gene": "GENEA", "moi": "AR", "moi_source": "expert_panel",
           "panel": "Synthetic VCEP", "panel_disease": "synthetic disease", "reasons": ["x"]}
    out = tools._finding_row(row, [row])
    assert (out["moi_source"], out["panel"], out["panel_disease"]) == ("expert_panel", "Synthetic VCEP", "synthetic disease")
    assert "expert_panel" in tools.TABLE_NOTES["findings"] and "panel_disease" in tools.TABLE_NOTES["findings"]
    assert "not a statement that one copy is harmless" in tools.TABLE_NOTES["panel_moi"]
