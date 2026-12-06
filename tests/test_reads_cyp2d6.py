"""CYP2D6 from the reads: parsing of the tools' output, the status rules and PharmCAT's names.
Synthetic outputs only; no sample's genotype appears here."""

from __future__ import annotations

import pytest

from genomemo.reads import cyp2d6 as m

# A few of PharmCAT's CYP2D6 names (CPIC's function table), as the release spells them.
KNOWN = {"*1", "*2", "*4", "*5", "*10", "*36", "*41", "*68", "*1x2", "*1x≥3", "*2x2", "*2x≥3", "*4x2",
         "*10x2", "*36x2", "*36 + *10", "*36x2 + *10", "*36 + *10x2", "*13 + *2", "*68 + *4"}  # fmt: skip
# CPIC's diplotype -> (phenotype, activity score) table, keyed like pharmcat_phenotypes() keys it.
TABLE = {
    frozenset({"*1": 1, "*36 + *10": 1}.items()): ("Normal Metabolizer", "1.25"),
    frozenset({"*1": 1, "*10": 1}.items()): ("Normal Metabolizer", "1.25"),
    frozenset({"*1": 1, "*2": 1}.items()): ("Normal Metabolizer", "2.0"),
    frozenset({"*1": 1, "*4": 1}.items()): ("Intermediate Metabolizer", "1.0"),
    frozenset({"*4": 1, "*5": 1}.items()): ("Poor Metabolizer", "0.0"),
    frozenset({"*10": 2}.items()): ("Intermediate Metabolizer", "0.5"),
    frozenset({"*1": 1, "*36x2 + *10": 1}.items()): ("Normal Metabolizer", "1.25"),
}


def cyrius_json(**over) -> dict:
    call = {
        "Coverage_MAD": 0.05, "Median_depth": 35.0, "Total_CN": 5, "Spacer_CN": 3, "Total_CN_raw": 5.02,
        "Spacer_CN_raw": 3.1, "Variants_called": ["g.42126611C>G", "exon9gc"], "CNV_group": "exon9hyb",
        "Genotype": "*1/*36+*10", "Filter": "PASS", "Raw_star_allele": ["*1_*10_*36"], "Call_info": "unique_match",
        "Exon9_CN": 2, "CNV_consensus": "2,3", "d67_snp_call": "", "d67_snp_raw": "", "Variant_raw_count": {},
    }  # fmt: skip
    call.update(over)
    return {"SYNTH.final": call}


def classify(**over):
    return m.classify(m.parse_cyrius(cyrius_json(**over)))


# --- Cyrius output and the status rules ------------------------------------------------------


def test_parse_cyrius_reads_one_sample():
    p = m.parse_cyrius(cyrius_json())
    assert p["genotype"] == "*1/*36+*10" and p["filter"] == "PASS"
    assert p["total_cn"] == 5 and p["spacer_cn"] == 3 and p["coverage_mad"] == 0.05
    assert p["raw_star_alleles"] == ["*1_*10_*36"]
    with pytest.raises(ValueError):
        m.parse_cyrius({"a": {}, "b": {}})


def test_a_passing_call_is_called():
    status, cands, flags, reason = classify()
    assert (status, cands, flags, reason) == ("called", ["*1/*36+*10"], [], None)


def test_two_possible_genotypes_are_ambiguous():
    status, cands, _, reason = classify(Genotype="*1/*46;*43/*45", Filter="More_than_one_possible_genotype")
    assert status == "ambiguous" and cands == ["*1/*46", "*43/*45"]
    assert "*1/*46 or *43/*45" in reason


def test_alleles_not_assigned_to_haplotypes_are_ambiguous():
    status, cands, _, reason = classify(Genotype="*1_*2_*68", Filter="Not_assigned_to_haplotypes")
    assert status == "ambiguous" and cands == ["*1_*2_*68"]
    assert "two chromosomes" in reason


def test_tool_flags_and_poor_coverage_lower_the_status():
    assert classify(Filter="LowQ_high_CN")[0] == "low_confidence"
    assert classify(Filter="LowQ_high_CN")[2] == ["LowQ_high_CN"]
    status, _, flags, reason = classify(Coverage_MAD=0.2)  # Cyrius's own threshold is 0.11
    assert status == "low_confidence" and flags == ["uneven_coverage"] and "uneven" in reason
    status, _, flags, _ = classify(Median_depth=12.0)
    assert status == "low_confidence" and flags == ["low_depth"]


@pytest.mark.parametrize(
    ("over", "words"),
    [
        ({"Genotype": None, "Filter": None, "Total_CN": None, "Total_CN_raw": None}, "normalised"),
        ({"Genotype": None, "Filter": None, "Total_CN": None, "Total_CN_raw": 4.6}, "copy number could not"),
        ({"Genotype": None, "Filter": None, "CNV_group": None, "Call_info": None}, "copy-number pattern"),
        ({"Genotype": None, "Filter": None, "Call_info": "no_match"}, "no star-allele combination"),
    ],
)
def test_no_genotype_is_no_call_with_the_reason(over, words):
    status, cands, _, reason = classify(**over)
    assert status == "no_call" and cands == [] and words in reason


def test_cyrius_none_strings_count_as_missing():
    assert classify(Genotype="None", Filter="None", Call_info="no_match")[0] == "no_call"


# --- notation ---------------------------------------------------------------------------------


def test_haplotype_units_and_copy_number():
    assert m.haplotype_units("*36+*36+*10") == ["*36", "*36", "*10"]
    assert m.haplotype_units("*2x2") == ["*2", "*2"]
    assert m.haplotype_units("*1x≥3") == ["*1", "*1", "*1"]
    assert m.haplotype_units("*4.013+*4") == ["*4.013", "*4"]
    with pytest.raises(ValueError):
        m.haplotype_units("*2xN")
    with pytest.raises(ValueError):
        m.haplotype_units("CYP2D6*1")
    d = m.describe("*5/*36+*10")
    assert d == {"copies": [0, 2], "copy_number": 2, "structural_alleles": ["*5", "*36"]}
    assert m.describe("*2x2/*4")["copies"] == [2, 1]


def test_pharmcat_names():
    assert m.to_pharmcat("*1/*36+*10", KNOWN) == ("*1/*36 + *10", None)
    assert m.to_pharmcat("*1/*36+*36+*10", KNOWN) == ("*1/*36x2 + *10", None)
    assert m.to_pharmcat("*1/*10+*36", KNOWN) == ("*1/*36 + *10", None)  # another order only if PharmCAT knows it
    assert m.to_pharmcat("*1x3/*4", KNOWN) == ("*1x≥3/*4", None)  # CPIC bins three or more copies
    assert m.to_pharmcat("*2x2/*4", KNOWN) == ("*2x2/*4", None)
    assert m.to_pharmcat("*4.013+*4/*5", KNOWN) == ("*4x2/*5", None)  # suballele cut to its main allele
    name, why = m.to_pharmcat("*1/*999", KNOWN)
    assert name is None and "*999" in why
    name, why = m.to_pharmcat("*1_*2_*68", KNOWN)
    assert name is None


def test_canonical_ignores_notation_only():
    assert m.canonical("*10+*36/*1") == m.canonical("*1/*36+*10")
    assert m.canonical("*36x2+*10/*1") == m.canonical("*1/*36+*36+*10")
    assert m.canonical("*36+*10/*10") != m.canonical("*36/*10x2")  # same alleles, other arrangement
    assert m.canonical("*1_*2_*68") is None


def test_compare_two_tools():
    assert m.compare("*1/*36+*10", "*36+*10/*1", KNOWN, TABLE) == "same"
    assert m.compare("*1/*36+*10", "*1/*10", KNOWN, TABLE) == "same_activity_score"
    assert m.compare("*1/*36+*10", "*1/*2", KNOWN, TABLE) == "same_phenotype"  # same phenotype, another score
    assert m.compare("*1/*36+*10", "*1/*4", KNOWN, TABLE) == "different"
    assert m.compare("*1/*36+*10", "*1/*999", KNOWN, TABLE) == "different"  # unknown to CPIC: not "same"
    assert m.compare("*1/*36+*10", None, KNOWN, TABLE) == "second_no_call"
    assert m.compare("*1/*36+*10", "*1/*4", set(), {}) == "not_compared"  # no PharmCAT: never "different"
    assert m.compare("*1/*36+*10", "*36+*10/*1", set(), {}) == "same"


def test_phenotype_lookup():
    assert m.phenotype_of("*10/*10", TABLE) == "Intermediate Metabolizer"
    assert m.phenotype_of("*36 + *10/*1", TABLE) == "Normal Metabolizer"
    assert m.phenotype_of("*1/*999", TABLE) is None
    assert m.activity_of("*10/*10", TABLE) == "0.5" and m.activity_of("*1/*999", TABLE) is None


# --- PyPGx output -----------------------------------------------------------------------------


def test_parse_pypgx_results():
    text = ("\tGenotype\tPhenotype\tHaplotype1\tHaplotype2\tAlternativePhase\tVariantData\tCNV\n"
            "SYNTH\t*1/*36+*10\tNormal Metabolizer\t*1;\t*10;\t;\t*10:x:1.0;\tTandem2B\n")  # fmt: skip
    assert m.parse_pypgx(text) == {"genotype": "*1/*36+*10", "phenotype": "Normal Metabolizer", "cnv": "Tandem2B",
                                   "alternative_phase": ";"}  # fmt: skip
    text = text.replace("*1/*36+*10\tNormal Metabolizer", "Indeterminate\tIndeterminate")
    assert m.parse_pypgx(text)["genotype"] is None


def test_scikit_learn_version_warning_is_kept():
    log = ("UserWarning\nInconsistentVersionWarning: Trying to unpickle estimator SVC from version 0.1.2 when "
           "using version 3.4.5. This might lead to breaking code or invalid results.\n")  # fmt: skip
    assert "saved with scikit-learn 0.1.2 and ran under 3.4.5;" in m.sklearn_mismatch(log)
    assert m.sklearn_mismatch("all fine") is None


# --- the row ----------------------------------------------------------------------------------


def second(genotype, note=None, failed=False):
    return {"tool_version": "9.9", "genotype": genotype, "phenotype": None, "cnv": None, "note": note,
            "failed": failed}


def test_row_for_a_called_sample():
    row = m.build_row(m.parse_cyrius(cyrius_json()), "1.1.1", KNOWN, TABLE, second("*36+*10/*1"))
    assert row["status"] == "called" and row["agreement"] == "same"
    assert row["pharmcat_diplotype"] == "*1/*36 + *10" and row["phenotype"] == "Normal Metabolizer"
    assert row["activity_score"] == "1.25"
    assert row["copy_number"] == 3 and row["copies"] == [1, 2] and row["structural_alleles"] == ["*36"]
    assert set(row) == {c for c, _ in m.SCHEMA}


def test_a_contradicting_second_tool_flags_the_call_and_never_removes_it():
    row = m.build_row(m.parse_cyrius(cyrius_json()), "1.1.1", KNOWN, TABLE, second("*1/*4"))
    assert row["status"] == "called" and row["agreement"] == "different"
    assert "second_tool_differs" in row["flags"] and "disagree" in row["reason"]
    assert row["candidates"] == ["*1/*36+*10"] and row["pharmcat_diplotype"] == "*1/*36 + *10"
    # The note that travels with every PharmCAT row built on the call names the disagreement.
    name, note, why = m.outside_call_parts({**row, "second_tool": "PyPGx"}, KNOWN)
    assert name == "*1/*36 + *10" and why is None
    assert "DISAGREEMENT" in note and "*1/*4" in note


def test_a_second_tool_that_agrees_on_the_phenotype_keeps_the_call():
    row = m.build_row(m.parse_cyrius(cyrius_json()), "1.1.1", KNOWN, TABLE, second("*1/*10"))
    assert row["status"] == "called" and row["agreement"] == "same_activity_score"
    row = m.build_row(m.parse_cyrius(cyrius_json()), "1.1.1", KNOWN, TABLE, second("*1/*2"))
    assert row["status"] == "called" and row["agreement"] == "same_phenotype"
    name, note, _ = m.outside_call_parts(row, KNOWN)
    assert name == "*1/*36 + *10" and "another activity score" in note


def test_a_missing_or_failed_second_tool_changes_nothing():
    parsed = m.parse_cyrius(cyrius_json())
    assert m.build_row(parsed, "1.1.1", KNOWN, TABLE, None)["agreement"] == "not_run"
    failed = m.build_row(parsed, "1.1.1", KNOWN, TABLE, second(None, note="PyPGx failed: x", failed=True))
    assert failed["status"] == "called" and failed["agreement"] == "not_run"
    assert m.build_row(parsed, "1.1.1", KNOWN, TABLE, second(None))["agreement"] == "second_no_call"
    warned = second(None, note="scikit-learn warns")  # a warning is not a failure
    assert m.build_row(parsed, "1.1.1", KNOWN, TABLE, warned)["agreement"] == "second_no_call"


def test_row_for_an_ambiguous_call_keeps_the_options():
    parsed = m.parse_cyrius(cyrius_json(Genotype="*1/*46;*43/*45", Filter="More_than_one_possible_genotype"))
    row = m.build_row(parsed, "1.1.1", KNOWN, TABLE, second("*1/*46"))
    assert row["status"] == "ambiguous" and row["diplotype"] == "*1/*46 OR *43/*45"
    assert row["copy_number"] == 2 and row["agreement"] == "not_compared"
    assert row["pharmcat_diplotype"] is None and row["pharmcat_note"].startswith("not passed")


# --- what PharmCAT gets -----------------------------------------------------------------------


def test_outside_call_parts():
    row = m.build_row(m.parse_cyrius(cyrius_json()), "1.1.1", KNOWN, TABLE, second("*1/*36+*10"))
    name, note, reason = m.outside_call_parts(row, KNOWN)
    assert name == "*1/*36 + *10" and reason is None
    assert "inferred from the reads by Cyrius 1.1.1" in note and "calls the same diplotype" in note

    amb = m.build_row(m.parse_cyrius(cyrius_json(Genotype="*1_*2_*68", Filter="Not_assigned_to_haplotypes")),
                      "1.1.1", KNOWN, TABLE, None)  # fmt: skip
    name, note, reason = m.outside_call_parts(amb, KNOWN)
    assert name is None and note is None and reason.startswith("CYP2D6 from the reads (Cyrius 1.1.1): ambiguous")

    odd = {**row, "diplotype": "*1/*999"}
    name, _, reason = m.outside_call_parts(odd, KNOWN)
    assert name is None and "no CPIC function for *999" in reason


def test_outside_call_file_line():
    from genomemo.pgx.outside import OutsideCall

    row = m.build_row(m.parse_cyrius(cyrius_json()), "1.1.1", KNOWN, TABLE, None)
    name, note, _ = m.outside_call_parts(row, KNOWN)
    call = OutsideCall(gene="CYP2D6", tool="Cyrius 1.1.1", diplotype=name, note=note)
    assert call.tsv_line() == "CYP2D6\t*1/*36 + *10"


def test_outside_call_file_is_utf8_with_the_binned_copy_number(tmp_path):
    from genomemo.pgx.outside import OutsideCall, write_file

    name, _ = m.to_pharmcat("*1x4/*4", KNOWN)
    path = write_file([OutsideCall(gene="CYP2D6", tool="t", diplotype=name)], tmp_path / "oc.tsv")
    assert path.read_text(encoding="utf-8").splitlines()[-1] == "CYP2D6\t*1x≥3/*4"
    assert write_file([OutsideCall(gene="CYP2D6", tool="t", reason="ambiguous")], tmp_path / "none.tsv") is None


# --- finding the tools ------------------------------------------------------------------------


def test_missing_cyrius_names_the_install_command(monkeypatch, tmp_path):
    monkeypatch.setenv("GENOMEMO_CYRIUS", str(tmp_path / "nowhere"))
    monkeypatch.setattr(m, "DEFAULT_CYRIUS", tmp_path / "nowhere")
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError, match="uv pip install"):
        m.cyrius_bin()


def test_tools_found_through_the_environment(monkeypatch, tmp_path):
    exe = tmp_path / "cyrius"
    exe.write_text("#!/bin/sh\n")
    monkeypatch.setenv("GENOMEMO_CYRIUS", str(exe))
    assert m.cyrius_bin() == exe
    assert m._package_version(exe, "cyrius") == "unknown"  # no Python behind it
    monkeypatch.setenv("GENOMEMO_PYPGX", str(tmp_path / "nowhere"))
    monkeypatch.setattr(m, "DEFAULT_PYPGX", tmp_path / "nowhere")
    monkeypatch.setenv("PATH", str(tmp_path))
    assert m.pypgx_bin() is None


def test_bundle_must_match_the_version(monkeypatch, tmp_path):
    b = tmp_path / "bundle"
    (b / "1kgp").mkdir(parents=True)
    (b / "VERSION").write_text("1.0.0\n")
    monkeypatch.setenv("PYPGX_BUNDLE", str(b))
    monkeypatch.setattr(m, "DATA", tmp_path)
    monkeypatch.setattr(m.Path, "home", lambda: tmp_path)
    assert m.pypgx_bundle("1.0.0") == b
    assert m.pypgx_bundle("2.0.0") is None


def test_htslib_never_looks_a_reference_up_online(monkeypatch):
    monkeypatch.setenv("REF_PATH", "https://example.org/%s")
    env = m._local_env()
    assert "://" not in env["REF_PATH"] and env["REF_PATH"] == env["REF_CACHE"]
