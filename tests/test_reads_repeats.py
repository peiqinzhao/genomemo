"""Repeat expansions from the reads (genomemo.reads.repeats). Synthetic data only: a made-up two-locus catalogue
and made-up tool output; no real sample, no network, ExpansionHunter itself is never run."""

from __future__ import annotations

import dataclasses
import gzip
import json
import os
import re
import stat
from pathlib import Path

import pytest

from genomemo.reads import repeats as m

PANEL = """
schema: 1
version: "test"
loci:
  - id: AAA
    gene: GENEA
    disease: a made-up dominant disease
    inheritance: AD
    chrom: chr4
    structure: "(CAG)*CAACAG(CCG)*"
    components:
      - {id: AAA, start: 1001, end: 1060, motif: CAG}
      - {id: AAA_CCG, start: 1067, end: 1093, motif: CCG}
    classify: AAA
    gene_motif: CAG
    count_note: the CAG tract only
    classes:
      - {class: normal, max: 26, term: normal}
      - {class: intermediate, min: 27, max: 35, term: mutable normal}
      - {class: reduced_penetrance, min: 36, max: 39, term: reduced penetrance}
      - {class: full, min: 40, term: full penetrance}
    short_reads: spanned up to about 40
    sensitive: true
    sensitive_why: adult onset, no treatment
    evidence: strong
    sources: ["a made-up source"]
  - id: XXX
    gene: GENEX
    disease: a made-up X-linked disease
    inheritance: XL
    chrom: chrX
    structure: "(CGG)*"
    components:
      - {id: XXX, start: 5001, end: 5060, motif: CGG}
    classify: XXX
    gene_motif: CGG
    count_offset: 2
    count_uncertainty: 1
    count_note: two triplets outside the region are counted by the ranges
    classes:
      - {class: normal, max: 44, term: normal}
      - {class: intermediate, min: 45, max: 200, term: premutation}
      - {class: full, min: 201, term: full mutation}
    rare_repeat: true
    short_reads: from 45 on only a lower bound
    sensitive: false
    sensitive_why: a made-up reason
    evidence: moderate
    notes: ["a note"]
    sources: ["another made-up source"]
not_assessed:
  - {id: OTHER, why: another motif, sources: ["a third made-up source"]}
"""


@pytest.fixture
def panel(tmp_path) -> m.Panel:
    path = tmp_path / "repeats.yaml"
    path.write_text(PANEL)
    return m.load_panel(path)


def locus(panel: m.Panel, lid: str) -> m.Locus:
    return next(x for x in panel.loci if x.id == lid)


def result(genotype: str | None, ci: str | None, *, spanning="", flanking="", inrepeat="", coverage=30.0,
           read_length=150, vid="AAA", others=None) -> dict:  # fmt: skip
    """One locus of parsed tool output, as parse_output returns it."""
    variants = {vid: {"genotype": genotype, "ci": ci, "alleles": m.parse_genotype(genotype, ci),
                      "spanning": m.parse_counts(spanning), "flanking": m.parse_counts(flanking),
                      "inrepeat": m.parse_counts(inrepeat), "unit": None, "region": None}}  # fmt: skip
    variants.update(others or {})
    return {"coverage": coverage, "read_length": read_length, "fragment_length": 400, "allele_count": 2,
            "variants": variants}  # fmt: skip


def assess(panel, lid, res, copies=2, mapq0=0.0, flags=()):
    return m.assess_locus(locus(panel, lid), res, copies=copies, mapq0_share=mapq0, flags=list(flags),
                          version="5.0.0", panel_version=panel.version)  # fmt: skip


# --- the catalogue --------------------------------------------------------------------------------


def test_the_real_catalogue_loads_and_every_locus_is_documented():
    p = m.load_panel()
    assert len(p.loci) >= 20
    assert len({x.id for x in p.loci}) == len(p.loci)
    for x in p.loci:
        assert x.sources and x.sensitive_why and x.short_reads and x.evidence in m.EVIDENCE, x.id
        assert x.classes[0].name == "normal" and x.classes[-1].high is None, x.id
        assert x.chrom.startswith("chr")
        for c in x.components:
            assert (c.end - c.start + 1) % len(c.motif) == 0, (x.id, c.id)
        if x.count_offset or x.count_uncertainty:
            assert x.count_note, x.id
    for item in p.not_assessed:
        assert item["id"] and item["why"] and item["sources"]
    by_id = {x.id: x for x in p.loci}
    # adult-onset neurodegeneration without treatment is hidden by default; care-changing loci are not
    for lid in ("HTT", "C9orf72", "ATXN1", "ATXN2", "ATXN3", "ATN1"):
        assert by_id[lid].sensitive, lid
    for lid in ("DMPK", "FXN", "PABPN1", "PHOX2B", "AFF2"):
        assert not by_id[lid].sensitive, lid
    assert {"RFC1", "FGF14"} <= {x["id"] for x in p.not_assessed}
    # the tool's own catalogue loci without usable ranges stay out, each with its own reason and sources
    skipped = {x["id"]: x for x in p.not_assessed}
    for lid in ("CBL", "DIP2B", "GIPC1", "GLS", "NIPA1"):
        assert skipped[lid]["gene"] == lid and lid not in by_id, lid
    assert all("AFF2" not in str(x.get("gene")) for x in p.not_assessed)  # AFF2 is assessed


def test_aff2_counts_the_pure_gcc_run_of_the_sources():
    """GRCh38 reads GCC GCT (GCC)15 GCT GCC GCC over the tool's 20-unit region; the sources count the run (15)."""
    aff2 = locus(m.load_panel(), "AFF2")
    assert (aff2.chrom, aff2.target.start, aff2.target.end, aff2.target.motif) == ("chrX", 148500632, 148500691, "GCC")
    assert aff2.count_offset == -5 and aff2.count_note
    assert (aff2.size_class(30).name, aff2.size_class(31).term, aff2.size_class(61).term, aff2.size_class(201).name) == (
        "normal", "intermediate (grey zone)", "premutation", "full")
    # a tool count of 20 (the reference) is 15; an allele longer than 150-bp reads is never exact
    a = m.size_allele(aff2, 20, 20, 20, [(20, 12)], 150)
    assert (a.estimate, a.sizing, a.size_class) == (15, "exact", "normal")
    long_ = m.size_allele(aff2, 44, 40, 60, [], 150)
    assert long_.sizing == "at_least" and long_.size_class == "uncertain_size"


def test_the_catalogue_holds_no_sample_and_no_allele_size_of_a_person():
    text = m.PANEL_PATH.read_text()
    assert not re.search(r"\b(HG|NA|GM)\d{5}\b", text)  # no sample id of a public resource
    assert "sample=" not in text


def test_the_synthetic_catalogue(panel):
    a = locus(panel, "AAA")
    assert a.target.id == "AAA" and a.size_class(26).name == "normal" and a.size_class(40).name == "full"
    assert [c.name for c in a.classes_from(30, 37)] == ["intermediate", "reduced_penetrance"]
    assert [c.name for c in a.classes_from(38, None)] == ["reduced_penetrance", "full"]
    x = locus(panel, "XXX")
    assert x.count_offset == 2 and x.count_uncertainty == 1 and x.rare_repeat and x.notes == ("a note",)
    assert panel.not_assessed[0]["id"] == "OTHER"


@pytest.mark.parametrize(("old", "new", "message"), [
    ("{class: intermediate, min: 27, max: 35", "{class: intermediate, min: 28, max: 35", "no gaps"),
    ("{class: intermediate, min: 27, max: 35", "{class: intermediate, min: 26, max: 35", "no gaps"),
    ("{class: reduced_penetrance, min: 36, max: 39, term: reduced penetrance}",
     "{class: reduced_penetrance, min: 36, max: 39}", "needs `term`"),
    ("{class: full, min: 40, term: full penetrance}", "{class: full, min: 40, max: 50, term: full}", "open range"),
    ("{class: intermediate, min: 27, max: 35, term: mutable normal}",
     "{class: full, min: 27, max: 35, term: mutable normal}", "out of order"),
    ("    gene_motif: CAG\n", "    gene_motif: CAG\n    colour: red\n", "unknown fields"),
    ("{id: AAA_CCG, start: 1067, end: 1093, motif: CCG}", "{id: AAA_CCG, start: 1067, end: 1093, motif: GCC}",
     "differ from the structure"),
    ("{id: AAA, start: 1001, end: 1060, motif: CAG}", "{id: AAA, start: 1001, end: 1061, motif: CAG}",
     "whole number"),
    ("    classify: AAA\n", "    classify: BBB\n", "names no component"),
    ("    evidence: strong\n", "    evidence: certain\n", "evidence must be"),
    ('    sources: ["a made-up source"]\n', "", "sources"),
    ("    sensitive: true\n", "", "sensitive"),
    ("    count_note: two triplets outside the region are counted by the ranges\n", "", "count_note"),
    ("    count_uncertainty: 1\n", "    count_uncertainty: -1\n", "count_uncertainty"),
    ("  - {id: OTHER, why: another motif, sources: [\"a third made-up source\"]}", "  - {id: OTHER}", "needs id, why"),
])  # fmt: skip
def test_the_loader_refuses_a_catalogue_that_breaks_the_schema(tmp_path, old, new, message):
    assert old in PANEL
    path = tmp_path / "bad.yaml"
    path.write_text(PANEL.replace(old, new, 1))
    with pytest.raises(m.PanelError, match=message):
        m.load_panel(path)


def test_structure_units():
    assert m.structure_units("(CAG)*CAACAG(CCG)*") == ["CAG", "CCG"]
    assert m.structure_units("(GCN)*") == ["GCN"]
    with pytest.raises(m.PanelError):
        m.structure_units("CAG")
    with pytest.raises(m.PanelError):
        m.structure_units("(CAG)*x")


def test_the_tool_catalogue_is_zero_based_half_open(panel):
    cat = m.tool_catalog(panel.loci, {"XXX": ["chr1:100-200"], "AAA": ["chr2:1-2"]})
    a, x = cat
    assert a["ReferenceRegion"] == ["chr4:1000-1060", "chr4:1066-1093"]
    assert a["VariantId"] == ["AAA", "AAA_CCG"] and a["VariantType"] == ["Repeat", "Repeat"]
    assert "OfftargetRegions" not in a  # only rare repeats recruit reads from elsewhere
    assert x["ReferenceRegion"] == "chrX:5000-5060"
    assert x["VariantType"] == "RareRepeat" and x["OfftargetRegions"] == ["chr1:100-200"]
    assert "OfftargetRegions" not in m.tool_catalog(panel.loci)[1]


# --- the tool's output ----------------------------------------------------------------------------


def test_parse_counts_and_genotypes():
    assert m.parse_counts("(16, 2), (17, 21)") == [(16, 2), (17, 21)]
    assert m.parse_counts("()") == [] and m.parse_counts(None) == []
    assert m.parse_genotype("17/19", "17-17/18-21") == [(17, 17, 17), (19, 18, 21)]
    assert m.parse_genotype("23", "22-24") == [(23, 22, 24)]
    for gt, ci in (("./.", "./."), ("17/19", "17-17"), (None, None), ("17/19", "17-17/x")):
        assert m.parse_genotype(gt, ci) == []


def test_parse_output_reads_the_tools_json():
    data = {"LocusResults": {"AAA": {
        "AlleleCount": 2, "Coverage": 31.5, "ReadLength": 150, "FragmentLength": 410, "LocusId": "AAA",
        "Variants": {"AAA": {"Genotype": "17/19", "GenotypeConfidenceInterval": "17-17/19-19",
                             "CountsOfSpanningReads": "(17, 12), (19, 9)", "CountsOfFlankingReads": "(5, 1)",
                             "CountsOfInrepeatReads": "()", "RepeatUnit": "CAG",
                             "ReferenceRegion": "chr4:1000-1060"}}}}}  # fmt: skip
    out = m.parse_output(data)["AAA"]
    assert out["coverage"] == 31.5 and out["read_length"] == 150 and out["allele_count"] == 2
    v = out["variants"]["AAA"]
    assert v["alleles"] == [(17, 17, 17), (19, 19, 19)] and v["spanning"] == [(17, 12), (19, 9)]
    assert m.parse_output({}) == {}


# --- sizes, classes and status --------------------------------------------------------------------


def test_spanned_normal_alleles_are_called(panel):
    row = assess(panel, "AAA", result("17/19", "17-17/19-19", spanning="(17, 12), (19, 9)"))
    assert row["status"] == "called" and row["reasons"] == []
    assert row["repeats"] == [17, 19] and row["sizing"] == ["exact", "exact"]
    assert row["allele_class"] == ["normal", "normal"] and row["finding"] == "none" and row["expanded_alleles"] == 0
    assert row["reads_spanning"] == 21 and row["copies"] == 2 and row["sensitive"] is True
    assert set(row) == {c for c, _ in m.SCHEMA}


def test_an_allele_longer_than_a_read_is_a_lower_bound_never_a_number(panel):
    # 60 CAG = 180 bases: longer than a 150-base read
    row = assess(panel, "AAA", result("19/60", "19-19/45-80", spanning="(19, 14)", flanking="(30, 8)",
                                      inrepeat="(50, 3)"))  # fmt: skip
    assert row["status"] == "low_confidence"
    assert "allele_longer_than_reads" in row["reasons"] and "expansion_not_validated" in row["reasons"]
    assert row["repeats"] == [19, None] and row["sizing"] == ["exact", "at_least"]
    assert row["repeat_min"][1] == 45 and row["repeat_max"][1] == 80
    # judged on [45, infinity): only full penetrance is reachable from 45
    assert row["allele_class"] == ["normal", "full"] and row["finding"] == "full"
    row = assess(panel, "AAA", result("19/50", "19-19/38-70", spanning="(19, 14)", flanking="(30, 8)"))
    assert row["allele_class"][1] == "uncertain_size"
    assert row["possible_classes"][1] == ["reduced_penetrance", "full"]
    assert row["class_terms"][1] == "reduced penetrance or full penetrance"
    assert row["finding"] == "uncertain_size"


def test_two_ranges_of_one_name_are_one_class_with_both_terms(panel):
    x = dataclasses.replace(locus(panel, "XXX"), classes=(
        m.SizeClass("normal", 0, 44, "normal"), m.SizeClass("intermediate", 45, 54, "gray zone"),
        m.SizeClass("intermediate", 55, 200, "premutation"), m.SizeClass("full", 201, None, "full mutation")))
    res = result("40", "40-40", spanning="(40, 1)", vid="XXX", read_length=100)
    a = m.size_allele(x, 48, 46, 60, [], 100)  # longer than a 100-base read: judged on [48, infinity)
    assert a.sizing == "at_least" and a.size_class == "uncertain_size"
    a = m.size_allele(x, 47, 46, 56, [(47, 1)], 200)  # spannable, weak: [48, 58]
    assert a.sizing == "weak" and a.size_class == "intermediate"
    row = m.assess_locus(x, {**res, "variants": {"XXX": {**res["variants"]["XXX"],
                         "alleles": [(47, 46, 56)], "spanning": [(47, 1)]}}, "read_length": 200}, copies=1,
                         mapq0_share=0.0, flags=[], version="5.0.0", panel_version="t")  # fmt: skip
    assert row["allele_class"] == ["intermediate"] and row["possible_classes"] == [["intermediate"]]
    assert row["class_terms"] == ["gray zone or premutation"]


def test_a_short_allele_without_spanning_support_is_weak(panel):
    row = assess(panel, "AAA", result("19/30", "19-19/26-33", spanning="(19, 14), (30, 1)"))
    assert row["status"] == "low_confidence" and "few_spanning_reads" in row["reasons"]
    assert row["sizing"] == ["exact", "weak"] and row["repeats"] == [19, None]
    assert row["possible_classes"][1] == ["normal", "intermediate"]


def test_a_short_estimate_no_read_spans_is_a_lower_bound(panel):
    # the tool puts the second allele at 26-33 from flanking reads alone: no read spans it, so it may be far longer
    # (seen in the validation: a slice without mates, an allele that long reads put in the full-penetrance range)
    row = assess(panel, "AAA", result("19/30", "19-19/26-33", spanning="(19, 14)", flanking="(20, 3), (30, 2)"))
    assert row["sizing"] == ["exact", "at_least"] and row["repeats"] == [19, None]
    assert "allele_not_spanned" in row["reasons"] and "allele_longer_than_reads" not in row["reasons"]
    assert row["possible_classes"][1] == ["normal", "intermediate", "reduced_penetrance", "full"]
    assert row["allele_class"][1] == "uncertain_size" and row["status"] == "low_confidence"
    # a spanning read outside the interval does not count
    row = assess(panel, "AAA", result("19/30", "19-19/26-33", spanning="(19, 14), (40, 1)"))
    assert row["sizing"][1] == "at_least"


def test_an_exact_expansion_is_still_low_confidence(panel):
    row = assess(panel, "AAA", result("19/42", "19-19/42-42", spanning="(19, 10), (42, 4)"))
    assert row["status"] == "low_confidence" and row["reasons"] == ["expansion_not_validated"]
    assert row["repeats"] == [19, 42] and row["allele_class"] == ["normal", "full"] and row["expanded_alleles"] == 1


@pytest.mark.parametrize(("res", "reason"), [
    (None, "tool_gave_no_genotype"),
    (result("./.", "./."), "tool_gave_no_genotype"),
    (result("17/19", "17-17/19-19", spanning="(17, 2), (19, 2)", coverage=6.0), "low_coverage"),
    (result("17", "17-17", spanning="(17, 12)"), "tool_gave_no_genotype"),  # one allele where two are expected
])  # fmt: skip
def test_no_call_carries_no_size_and_is_never_normal(panel, res, reason):
    row = assess(panel, "AAA", res)
    assert row["status"] == "no_call" and reason in row["reasons"]
    for col in ("repeats", "repeat_min", "repeat_max", "sizing", "allele_class", "possible_classes",
                "class_terms", "tool_genotype", "tool_interval", "allele_count"):  # fmt: skip
        assert row[col] is None, col
    assert row["finding"] is None and row["expanded_alleles"] is None


def test_chrx_in_a_man_has_one_allele_and_a_lower_depth_floor(panel):
    res = result("28", "28-28", spanning="(28, 6)", coverage=7.0, vid="XXX")
    row = assess(panel, "XXX", res, copies=1)
    assert row["status"] == "called" and row["copies"] == 1 and "one_copy" in row["flags"]
    assert row["repeats"] == [30]  # the tool's 28 plus the catalogue's offset of 2
    assert row["tool_genotype"] == "28"  # the tool's own count is kept as it was
    assert assess(panel, "XXX", res, copies=2)["status"] == "no_call"  # one allele where two are expected
    two = result("28/30", "28-28/30-30", spanning="(28, 6), (30, 5)", vid="XXX")
    assert assess(panel, "XXX", two, copies=1)["status"] == "no_call"


def test_chrx_without_a_registered_sex_is_no_call(panel):
    res = result("28/30", "28-28/30-30", spanning="(28, 6), (30, 5)", vid="XXX")
    row = assess(panel, "XXX", res, copies=None)
    assert row["status"] == "no_call" and "sex_unknown" in row["reasons"] and row["repeats"] is None


def test_the_count_offset_moves_the_class_and_the_uncertainty_guards_the_boundary(panel):
    # tool 42 + offset 2 = 44: normal; one unit fewer is still normal
    row = assess(panel, "XXX", result("42/30", "42-42/30-30", spanning="(42, 3), (30, 4)", vid="XXX"))
    assert row["repeats"] == [44, 32] and row["status"] == "called"
    # tool 43 + 2 = 45: premutation by this count, normal if the one uncertain unit is not counted by the ranges
    row = assess(panel, "XXX", result("43/30", "43-43/30-30", spanning="(43, 3), (30, 4)", vid="XXX"))
    assert row["repeats"] == [45, 32] and row["allele_class"] == ["intermediate", "normal"]
    assert row["status"] == "low_confidence"
    assert row["reasons"] == ["count_convention_uncertain", "expansion_not_validated"]


def test_ambiguous_mapping_and_the_locus_ceiling_lower_the_status(panel):
    res = result("17/19", "17-17/19-19", spanning="(17, 12), (19, 9)")
    row = assess(panel, "AAA", res, mapq0=0.8)
    assert row["status"] == "low_confidence" and row["reasons"] == ["reads_ambiguously_mapped"]
    capped = dataclasses.replace(locus(panel, "AAA"), ceiling="low_confidence")
    row = m.assess_locus(capped, res, copies=2, mapq0_share=0.0, flags=[], version="5.0.0", panel_version="t")
    assert row["status"] == "low_confidence" and row["reasons"] == ["locus_ceiling"]


def test_other_components_are_reported_but_not_classified(panel):
    other = {"AAA_CCG": {"genotype": "7/10", "ci": "7-7/10-10"}}
    row = assess(panel, "AAA", result("17/19", "17-17/19-19", spanning="(17, 12), (19, 9)", others=other))
    assert row["other_components"] == ["AAA_CCG (CCG): 7/10 [7-7/10-10]"]
    assert assess(panel, "AAA", result(None, None, others=other))["other_components"] == []


def test_every_reason_flag_and_status_is_explained(panel):
    rows = [
        assess(panel, "AAA", None), assess(panel, "XXX", None, copies=None),
        assess(panel, "AAA", result("17/19", "17-17/19-19", spanning="(17, 2), (19, 2)", coverage=3.0)),
        assess(panel, "AAA", result("19/60", "19-19/45-80", spanning="(19, 14)"), mapq0=0.9,
               flags=["input_sliced", "mates_not_fetched", "no_offtarget_regions"]),
        assess(panel, "AAA", result("19/30", "19-19/26-33", spanning="(19, 14)")),
        assess(panel, "AAA", result("19/30", "19-19/26-33", spanning="(19, 14), (30, 1)")),
        assess(panel, "XXX", result("43", "43-43", spanning="(43, 5)", vid="XXX"), copies=1),
    ]
    for row in rows:
        assert row["status"] in m.STATUSES
        assert set(row["reasons"]) <= set(m.REASONS), row["reasons"]
        assert set(row["flags"]) <= set(m.FLAGS), row["flags"]
    seen = {r for row in rows for r in row["reasons"]}
    assert seen | {"locus_ceiling"} == set(m.REASONS)


def test_finding_picks_the_most_notable_class():
    n = m.SizeClass("normal", 0, 26, "normal")
    i = m.SizeClass("intermediate", 27, 35, "i")
    f = m.SizeClass("full", 40, None, "f")
    assert m._finding([m.Allele(17, 17, 17, "exact", 5, [n])] * 2) == ("none", 0)
    assert m._finding([m.Allele(17, 17, 17, "exact", 5, [n]), m.Allele(30, 30, 30, "exact", 5, [i])]) == (
        "intermediate", 1)
    assert m._finding([m.Allele(30, 28, 50, "at_least", 0, [i, f]), m.Allele(17, 17, 17, "exact", 5, [n])]) == (
        "uncertain_size", 1)
    assert m._finding([m.Allele(45, 45, 45, "exact", 5, [f]), m.Allele(30, 28, 50, "at_least", 0, [i, f])]) == (
        "full", 2)


# --- finding and running the tool -----------------------------------------------------------------


def fake_binary(folder: Path, text: str = "Starting ExpansionHunter v5.0.0") -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / m.BINARY
    path.write_text(f"#!/bin/sh\necho '{text}'\n")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def test_missing_tool_names_the_install_commands(monkeypatch, tmp_path):
    monkeypatch.delenv(m.ENV_TOOL, raising=False)
    monkeypatch.setattr(m, "TOOLS", tmp_path / "nowhere")
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError, match="v5.0.0"):
        m.find_tool()
    monkeypatch.setenv(m.ENV_TOOL, str(tmp_path / "nowhere"))
    with pytest.raises(RuntimeError, match=m.ENV_TOOL):
        m.find_tool()


def test_tool_found_through_the_environment_data_tools_and_path(monkeypatch, tmp_path):
    release = tmp_path / "ExpansionHunter-v5.0.0-macOS"
    binary = fake_binary(release / "bin")
    monkeypatch.setenv(m.ENV_TOOL, str(release))  # the release folder is enough
    assert m.find_tool() == binary.resolve()
    monkeypatch.delenv(m.ENV_TOOL)
    monkeypatch.setattr(m, "TOOLS", tmp_path)
    newer = fake_binary(tmp_path / "ExpansionHunter-v5.1.0-macOS" / "bin")
    assert m.find_tool() == newer.resolve()
    monkeypatch.setattr(m, "TOOLS", tmp_path / "nowhere")
    on_path = fake_binary(tmp_path / "path")
    monkeypatch.setenv("PATH", str(tmp_path / "path"))
    assert m.find_tool() == on_path.resolve()


def test_version_and_licence_of_the_installed_copy(tmp_path):
    binary = fake_binary(tmp_path / "rel" / "bin")
    assert m.tool_version(binary) == "5.0.0"
    assert m.tool_licence(binary, "5.0.0").startswith("Apache-2.0")  # the release ships no licence file
    assert m.tool_licence(binary, "9.9.9").startswith("unknown")
    (tmp_path / "rel" / "LICENSE.txt").write_text("PolyForm Strict License 1.0.0\n...")
    assert m.tool_licence(binary, "5.0.0") == "PolyForm Strict 1.0.0"
    (tmp_path / "rel" / "LICENSE.txt").write_text("Apache License\nVersion 2.0, January 2004\n")
    assert m.tool_licence(binary, "9.9.9") == "Apache-2.0"
    broken = fake_binary(tmp_path / "other" / "bin", "something else")
    with pytest.raises(RuntimeError, match="--version failed"):
        m.tool_version(broken)


def test_off_target_regions_come_from_the_tools_own_catalogue_only_for_the_same_region(panel, tmp_path):
    binary = fake_binary(tmp_path / "rel" / "bin")
    assert m.offtarget_regions(binary, panel.loci) == {}
    cat = tmp_path / "rel" / "variant_catalog" / "hg38"
    cat.mkdir(parents=True)
    theirs = [{"LocusId": "XXX", "ReferenceRegion": "chrX:5000-5060", "OfftargetRegions": ["chr1:10-20", "bad"]},
              {"LocusId": "AAA", "ReferenceRegion": "chr4:1000-1060", "OfftargetRegions": ["chr2:10-20"]}]
    (cat / "variant_catalog.json").write_text(json.dumps(theirs))
    assert m.offtarget_regions(binary, panel.loci) == {"XXX": ["chr1:10-20"]}  # AAA is no rare repeat
    theirs[0]["ReferenceRegion"] = "chrX:4999-5060"  # a different region: not ours, not used
    (cat / "variant_catalog.json").write_text(json.dumps(theirs))
    assert m.offtarget_regions(binary, panel.loci) == {}


# --- the input file -------------------------------------------------------------------------------


def test_which_files_the_tool_can_read_itself(tmp_path):
    cram30, cram31, bam = tmp_path / "a.cram", tmp_path / "b.cram", tmp_path / "c.bam"
    cram30.write_bytes(b"CRAM\x03\x00" + b"\x00" * 20)
    cram31.write_bytes(b"CRAM\x03\x01" + b"\x00" * 20)
    with gzip.open(bam, "wb") as fh:
        fh.write(b"BAM\x01")
    assert m.cram_version(cram30) == (3, 0) and m.cram_version(cram31) == (3, 1) and m.cram_version(bam) is None
    assert m.direct_readable(str(cram30)) and m.direct_readable(str(bam))
    assert not m.direct_readable(str(cram31))
    assert not m.direct_readable("https://example.org/x.cram")


def test_slice_regions_pad_and_merge(panel):
    regions = m.slice_regions(panel.loci, {"XXX": ["chrX:9000-9100", "chrX:9200-9300"], "AAA": []})
    assert regions[0] == ("chr4", max(0, 1000 - m.SLICE_PAD), 1093 + m.SLICE_PAD)  # never below 0
    # the two off-target regions overlap after padding, and the locus +- SLICE_PAD reaches them
    assert regions[1] == ("chrX", max(0, 5000 - m.SLICE_PAD), 9300 + m.OFFTARGET_PAD)
    assert len(regions) == 2


def test_htslib_asks_the_ebi_registry_only_for_a_slice_and_never_offline(monkeypatch, tmp_path):
    monkeypatch.setattr(m, "CRAM_CACHE", tmp_path / "cache")
    monkeypatch.delenv("GENOMEMO_OFFLINE", raising=False)
    monkeypatch.setenv("REF_PATH", "https://example.org/%s")
    assert "://" not in m._env(remote_refs=False)["REF_PATH"]
    assert m._env(remote_refs=True)["REF_PATH"].endswith(m.EBI_CRAM_REFS)
    monkeypatch.setenv("GENOMEMO_OFFLINE", "1")
    assert "://" not in m._env(remote_refs=True)["REF_PATH"]
    assert "VIRTUAL_ENV" not in m._env(remote_refs=False)


def test_run_tool_reports_a_failure_with_the_log(panel, tmp_path):
    binary = fake_binary(tmp_path / "rel" / "bin", "Failed to decode slice")
    with pytest.raises(RuntimeError, match="could not be decoded"):
        m.run_tool(binary, tmp_path / "x.bam", m.tool_catalog(panel.loci), tmp_path / "out", "female",
                   remote_refs=False)  # fmt: skip
    assert json.loads((tmp_path / "out" / "catalog.json").read_text())[0]["LocusId"] == "AAA"


# --- the lake -------------------------------------------------------------------------------------


def test_the_rows_round_trip_through_parquet(monkeypatch, panel, tmp_path):
    import duckdb

    monkeypatch.setattr(m, "LAKE", tmp_path)
    rows = [
        assess(panel, "AAA", result("17/60", "17-17/45-80", spanning="(17, 9)")),
        assess(panel, "XXX", None, copies=1),
    ]
    out = m.write_table("SYNTH", rows)
    back = duckdb.connect().execute(
        f"SELECT locus, status, repeats, repeat_min, possible_classes, notes FROM '{out}' ORDER BY locus"
    ).fetchall()
    assert back[0][:4] == ("AAA", "low_confidence", [17, None], [17, 45])
    assert back[0][4] == [["normal"], ["full"]]
    assert back[1][1] == "no_call" and back[1][2] is None and back[1][3] is None and back[1][5] == ["a note"]


def test_a_sample_without_reads_is_refused(tmp_path):
    from genomemo.config import Sample

    sample = Sample(id="SYNTH", label="synthetic", sex="male", role=None, vcf=tmp_path / "x.vcf.gz",
                    callable_bed=None, mother=None, father=None, notes=None, cram=None)  # fmt: skip
    with pytest.raises(ValueError, match="no `cram`"):
        m.build_repeats(sample)


def test_nothing_runs_without_the_tool(monkeypatch, tmp_path, panel):
    monkeypatch.delenv(m.ENV_TOOL, raising=False)
    monkeypatch.setattr(m, "TOOLS", tmp_path / "nowhere")
    monkeypatch.setenv("PATH", os.pathsep.join(p for p in os.environ.get("PATH", "").split(os.pathsep)
                                               if not (Path(p) / m.BINARY).exists()))  # fmt: skip
    with pytest.raises(RuntimeError, match="not found"):
        m.call_reads(tmp_path / "x.bam", tmp_path / "out", "female", panel)
    assert not (tmp_path / "out").exists()  # no output, no row


def test_the_command_prints_counts_and_no_locus_result(monkeypatch):
    """Most loci are sensitive: the terminal shows how many were called, never which locus gave what."""
    from typer.testing import CliRunner

    from genomemo import config
    from genomemo.reads import cli as reads_cli

    summary = {"sample": "S1", "status_counts": {"called": 1, "low_confidence": 1}, "tool": "ExpansionHunter",
               "tool_version": "5.0.0", "licence": "x", "input": "direct", "seconds": 1.0, "not_assessed": [],
               "loci": [{"locus": "HTT", "status": "low_confidence", "reasons": [], "flags": [], "finding": "full",
                         "allele_class": ["normal", "full"], "sizing": ["exact", "at_least"]}]}  # fmt: skip
    monkeypatch.setattr(config, "get_sample", lambda sample_id: object())
    monkeypatch.setattr(m, "build_repeats", lambda sample: summary)
    result = CliRunner().invoke(reads_cli.app, ["repeats", "S1"])
    assert result.exit_code == 0 and '"called": 1' in result.output
    assert "HTT" not in result.output and "full" not in result.output
    monkeypatch.setattr(m, "build_repeats", lambda sample: (_ for _ in ()).throw(RuntimeError("ExpansionHunter not found")))
    result = CliRunner().invoke(reads_cli.app, ["repeats", "S1"])
    assert result.exit_code == 1 and "not found" in result.output
