"""SMN1/SMN2 copy number from the reads: parsing of the tool's output, the read checks and the status rules.
Synthetic outputs only; the numbers below are made up and belong to nobody."""

from __future__ import annotations

import pytest

from genomemo.reads import smn as m

GOOD_CHECKS = {"smn_reads": 15000, "mapq0_share": 0.84, "alt_contig": False, "alt_reads": None, "alt_share": None}


def tool_json(**over) -> dict:
    """The tool's JSON for one made-up sample with three SMN1 and one SMN2 copy."""
    call = {
        "Coverage_MAD": 0.07, "Median_depth": 36.5, "Full_length_CN_raw": 4.02, "Total_CN_raw": 4.05,
        "SMN1_read_support": [30] * 16, "SMN2_read_support": [10] * 16, "SMN1_fraction": [0.75] * 16,
        "g27134TG_REF_count": [50], "g27134TG_ALT_count": [0],
        "SMN1": 3, "SMN2": 1, "SMN2delta78": 0, "isCarrier": False, "isSMA": False,
        "SMN1_CN_raw": [3.0] * 16, "Info": "PASS:Majority", "Confidence": [[3]] * 16,
        "g27134TG_raw": 0.0, "g27134TG_CN": 0,
    }  # fmt: skip
    call.update(over)
    return {"SYNTH.final": call}


def row(checks=None, **over) -> dict:
    return m.build_row(m.parse_output(tool_json(**over)), checks or GOOD_CHECKS, "1.1.2")


# --- the tool's output ------------------------------------------------------------------------


def test_parse_output_reads_one_sample():
    p = m.parse_output(tool_json())
    assert (p["smn1"], p["smn2"], p["smn2_d78"]) == (3, 1, 0)
    assert p["is_carrier"] is False and p["is_sma"] is False and p["info"] == "PASS:Majority"
    assert p["g27134tg_reads"] == [50, 0] and p["g27134tg_copies"] == 0
    with pytest.raises(ValueError):
        m.parse_output({"a": {}, "b": {}})


def test_none_strings_and_ranges_are_not_numbers():
    p = m.parse_output(tool_json(SMN1=None, SMN2=None, SMN2delta78=None, isCarrier=None, Info="Ambiguous"))
    assert p["smn1"] is None and p["smn2"] is None and p["smn2_range"] is None and p["is_carrier"] is None
    p = m.parse_output(tool_json(SMN1=0, SMN2="3-4", Info="FLCNnoCall"))
    assert p["smn1"] == 0 and p["smn2"] is None and p["smn2_range"] == "3-4"


# --- the status rules -------------------------------------------------------------------------


def test_a_passing_call_is_called():
    r = row()
    assert r["status"] == "called" and r["reasons"] == [] and r["flags"] == []
    assert (r["smn1_copies"], r["smn2_copies"], r["smn2_d78_copies"]) == (3, 1, 0)
    assert r["c840_reads"] == [30, 10]
    assert set(r) == {c for c, _ in m.SCHEMA}


@pytest.mark.parametrize("info", ["Ambiguous", "SpliceDisagree", "FLCNnoCall"])
def test_no_smn1_copy_number_is_no_call_and_never_two_copies(info):
    r = row(SMN1=None, SMN2=None, SMN2delta78=1, isCarrier=None, isSMA=False, Info=info)
    assert r["status"] == "no_call" and r["reasons"] == [m.INFO_MEANING[info]]
    # Unsettled carries no copy number and no verdict: never "2 copies" or "not a carrier".
    assert r["smn1_copies"] is None and r["smn2_copies"] is None and r["smn2_d78_copies"] is None
    assert r["tool_carrier"] is None and r["tool_sma"] is None and r["g27134tg_copies"] is None
    assert r["tool_filter"] == info  # the tool's own words stay


def test_tool_flags_and_poor_coverage_lower_the_status():
    r = row(Coverage_MAD=0.2)
    assert r["status"] == "low_confidence" and r["flags"] == ["uneven_coverage"] and "uneven" in r["reasons"][0]
    r = row(Median_depth=22.0)
    assert r["status"] == "low_confidence" and r["flags"] == ["low_depth"]
    assert r["smn1_copies"] == 3  # a low-confidence row keeps its numbers
    r = row(SMN1=1, isCarrier=None)
    assert r["status"] == "low_confidence" and "c840_disagrees" in r["flags"]


def test_zero_copies_without_a_full_length_count_is_low_confidence():
    r = row(SMN1=0, SMN2="3-4", SMN2delta78=None, isCarrier=False, isSMA=True, Info="FLCNnoCall")
    assert r["status"] == "low_confidence" and r["smn1_copies"] == 0 and r["smn2_copies"] is None
    assert any("3-4" in x for x in r["reasons"]) and "full_length_not_called" in r["flags"]
    assert "smn2_d78_unknown" in r["flags"]


def test_unknown_d78_is_flagged_but_does_not_lower_the_status():
    r = row(SMN2delta78=None)
    assert r["status"] == "called" and r["smn2_d78_copies"] is None and r["flags"] == ["smn2_d78_unknown"]


def test_every_flag_and_status_is_explained():
    cases = [{}, {"Coverage_MAD": 0.3, "Median_depth": 10.0, "isSMA": None},
             {"SMN1": 0, "SMN2": "3-4", "SMN2delta78": None, "Info": "FLCNnoCall"},
             {"SMN1": None, "SMN2": None, "Info": "SpliceDisagree"}]  # fmt: skip
    seen_flags, seen_status = set(), set()
    for over in cases:
        r = row(**over)
        seen_flags |= set(r["flags"])
        seen_status.add(r["status"])
    r = row({**GOOD_CHECKS, "mapq0_share": 0.0})
    seen_flags |= set(r["flags"])
    seen_status.add(r["status"])
    assert seen_flags <= set(m.FLAGS) and seen_status == set(m.STATUSES)


# --- the read checks --------------------------------------------------------------------------


def test_removed_ambiguous_reads_make_it_no_call():
    checks = {**GOOD_CHECKS, "mapq0_share": 0.02}
    r = row(checks)
    assert r["status"] == "no_call" and "read_check_failed" in r["flags"]
    assert "mapping quality 0" in r["reasons"][0] and r["smn1_copies"] is None


def test_reads_split_onto_the_alt_copy_make_it_no_call():
    checks = {**GOOD_CHECKS, "alt_contig": True, "alt_reads": 6000, "alt_share": 0.29}
    r = row(checks)
    assert r["status"] == "no_call" and m.ALT_CONTIG[0] in r["reasons"][0]
    ok = {**GOOD_CHECKS, "alt_contig": True, "alt_reads": 5, "alt_share": 0.0003}  # an ALT-aware aligner
    assert row(ok)["status"] == "called"


def test_no_reads_at_all_is_no_call():
    assert m.check_problems({"smn_reads": 0}) == ["there are no reads in SMN1 or SMN2"]
    assert m.check_problems(GOOD_CHECKS) == []


def test_read_checks_counts(monkeypatch):
    counts = iter([1000, 150, 4])
    monkeypatch.setattr(m, "_count", lambda reads, regions, *extra: next(counts))
    header = {"chr5": (181_538_259, "x"), m.ALT_CONTIG[0]: (m.ALT_CONTIG[1], "y")}
    c = m.read_checks(m.Path("x.cram"), header)
    assert c == {"smn_reads": 1000, "mapq0_share": 0.85, "alt_contig": True, "alt_reads": 4, "alt_share": 0.00398}
    counts = iter([1000, 150])
    c = m.read_checks(m.Path("x.cram"), {"chr5": (181_538_259, "x")})  # no ALT contig in this reference
    assert c["alt_reads"] is None and c["alt_share"] is None


def test_regions_are_the_tools_counting_regions():
    # data/SMN_region_38.bed of v1.1.2 lists them 0-based, half-open.
    bed = [("chr5", 70049522, 70071755), ("chr5", 70072855, 70078755), ("chr5", 70924940, 70947173),
           ("chr5", 70948273, 70954173)]  # fmt: skip
    assert [(c, s + 1, e) for c, s, e in bed] == m.SMN_REGIONS
    # The ALT copy has the same lengths, give or take a few bases of alignment gaps.
    for (_, s, e), (_, a, b) in zip(m.SMN_REGIONS, m.ALT_REGIONS, strict=True):
        assert abs((e - s) - (b - a)) < 50


# --- finding the tool -------------------------------------------------------------------------


def test_missing_tool_names_the_install_commands(monkeypatch, tmp_path):
    monkeypatch.delenv(m.ENV_TOOL, raising=False)
    monkeypatch.setattr(m, "TOOLS", tmp_path / "nowhere")
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError, match="git clone .*v1.1.2"):
        m.find_tool()
    monkeypatch.setenv(m.ENV_TOOL, str(tmp_path / "nowhere"))
    with pytest.raises(RuntimeError, match="holds no smn_caller.py"):
        m.find_script()


def test_tool_found_through_the_environment_with_its_venv(monkeypatch, tmp_path):
    checkout = tmp_path / "v1.1.2"
    checkout.mkdir()
    (checkout / "smn_caller.py").write_text("")
    python = tmp_path / "venv" / "bin" / "python"
    python.parent.mkdir(parents=True)
    python.write_text("")
    monkeypatch.delenv(m.ENV_PYTHON, raising=False)
    monkeypatch.setenv(m.ENV_TOOL, str(checkout))  # the folder is enough
    assert m.find_tool() == (python, (checkout / "smn_caller.py").resolve())
    other = tmp_path / "py"
    other.write_text("")
    monkeypatch.setenv(m.ENV_PYTHON, str(other))
    assert m.find_python(checkout / "smn_caller.py") == other


def test_newest_checkout_under_data_tools(monkeypatch, tmp_path):
    for v in ("v1.1.2", "v1.0", "v1.1.10"):
        (tmp_path / v).mkdir()
        (tmp_path / v / "smn_caller.py").write_text("")
    monkeypatch.delenv(m.ENV_TOOL, raising=False)
    monkeypatch.setattr(m, "TOOLS", tmp_path)
    assert m.find_script().parent.name == "v1.1.10"


def test_version_and_licence_of_the_installed_copy(tmp_path):
    release = tmp_path / "SMNCopyNumberCaller-1.1.2"
    release.mkdir()
    script = release / "smn_caller.py"
    script.write_text("")
    assert m.tool_version(script) == "1.1.2"
    assert m.tool_licence(script).startswith("unknown")
    (release / "LICENSE.txt").write_text("        Apache License\n   Version 2.0, January 2004\n")
    assert m.tool_licence(script) == "Apache-2.0"
    (release / "LICENSE.txt").write_text("# PolyForm Strict License 1.0.0\n")
    assert m.tool_licence(script) == "PolyForm Strict 1.0.0"
    plain = tmp_path / "smn"
    plain.mkdir()
    (plain / "smn_caller.py").write_text("")
    assert m.tool_version(plain / "smn_caller.py") == "unknown"


def test_htslib_never_looks_a_reference_up_online(monkeypatch):
    monkeypatch.setenv("REF_PATH", "https://example.org/%s")
    env = m._local_env()
    assert "://" not in env["REF_PATH"] and env["REF_PATH"] == env["REF_CACHE"]
