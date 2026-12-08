"""GBA1 from the reads: parsing of the tool's output, the read checks, the Gaucher verdict and the status rules.
Synthetic outputs only; the numbers below are made up and belong to nobody."""

from __future__ import annotations

import pytest

from genomemo.reads import gba1 as m

GOOD_CHECKS = {"homology_reads": 1200, "mapq0_share": 0.31, "alt_contig": False, "alt_reads": None, "alt_share": None}
L483P = "L483P"
N409S = "c.1226A>G(p.Asn409Ser)"
E365K = "c.1093G>A(p.Glu365Lys)"
R502C = "c.1504C>T(p.Arg502Cys)"  # one of the variants the tool counts over GBA1 and GBAP1 together
POSITIONS = {N409S: "chr1:155235843:T:C", E365K: "chr1:155236376:C:T"}


def tool_json(*, haps: dict | None = None, no_haps: bool = False, **over) -> dict:
    """The tool's JSON for one made-up sample: four copies of GBA1+GBAP1, nothing found."""
    h = {
        "total_cn": 4, "is_biallelic": False, "is_carrier": False, "depth_per_site": "2_2_2_2_2_2_2_2_2_2",
        "deletion_bp_in_gene": None,
        "full_haplotypes": {"full_haplotypes": ["1111111111", "2222222222"], "hap_5p": [], "hap_3p": []},
        "variants_allele1": [], "variants_allele2": [], "variant_details": [],
    }  # fmt: skip
    h.update(haps or {})
    call = {
        "Coverage_MAD": 0.07, "Median_depth": 36.0, "deletion_CN": 2, "deletion_CN_raw": 2.04,
        "GBAP1_like_variant_exon9_11": "", "other_variants": "",
        "variant_raw_count": {N409S: "0,30", E365K: "0,28", "c.1604G>A(p.Arg535His)": "0,40"},
        "snp_call": "2,2,2,gene,2", "snp_raw": "2.1,1.9,2.0,gene,2.0", "haplotypes": None if no_haps else h,
    }  # fmt: skip
    call.update(over)
    return {"SYNTH.final": call}


def row(checks=None, placed=None, **over) -> dict:
    return m.build_row(m.parse_output(tool_json(**over)), checks or GOOD_CHECKS, "1.0.2", "GPL-3.0", POSITIONS, placed)


def placement(verdict: str) -> dict:
    counts = {"gba1": (14, 0), "gbap1": (0, 16), "both": (9, 8), "unplaced": (1, 1)}[verdict]
    return {"gba1": counts[0], "gbap1": counts[1], "untyped": 3, "verdict": verdict, "sites": 4}


# --- the tool's output ------------------------------------------------------------------------


def test_parse_output_reads_one_sample():
    p = m.parse_output(tool_json())
    assert (p["deletion_cn"], p["total_cn"], p["is_carrier"], p["is_biallelic"]) == (2, 4, False, False)
    assert p["alleles"] == [] and p["exon9_11_seen"] == [] and p["other_variants"] == []
    assert p["raw_counts"][N409S] == (0, 30) and p["haplotypes"] == ["1111111111", "2222222222"]
    with pytest.raises(ValueError):
        m.parse_output({"a": {}, "b": {}})


def test_nothing_found_is_called_with_four_copies():
    r = row()
    assert r["status"] == "called" and r["reasons"] == [] and r["flags"] == []
    assert r["gaucher"] == "none_found" and r["gaucher_alleles"] == 0 and r["pd_risk_variant"] is False
    assert (r["total_cn"], r["cnv"], r["cnv_copies"], r["deletion_in_gene"]) == (4, "none", 0, None)
    assert r["variants"] == [] and r["not_assessed"] == list(m.NOT_ASSESSED)
    assert set(r) == {c for c, _ in m.SCHEMA}


# --- the Gaucher verdict ----------------------------------------------------------------------


def test_a_phased_exon_9_11_allele_is_carrier_status():
    r = row(GBAP1_like_variant_exon9_11="L483P/",
            haps={"is_carrier": True, "variants_allele1": [L483P], "full_haplotypes": {
                "full_haplotypes": ["1111111111", "1112111111", "2222222222"]}})  # fmt: skip
    assert r["status"] == "called" and r["gaucher"] == "carrier" and r["gaucher_alleles"] == 1
    assert r["variants"] == [L483P] and r["legacy_names"] == ["L444P"]
    assert r["variant_classes"] == ["gaucher_pathogenic"] and r["variant_ids"] == ["chr1:155235252:A:G"]
    assert r["exon9_11_alleles"] == [L483P] and r["tool_carrier"] is True and r["pd_risk_variant"] is True


def test_two_phased_alleles_are_biallelic():
    r = row(GBAP1_like_variant_exon9_11="L483P/RecNciI",
            haps={"is_biallelic": True, "variants_allele1": [L483P], "variants_allele2": ["RecNciI"]})
    assert r["gaucher"] == "biallelic" and r["gaucher_alleles"] == 2
    assert r["variants"] == [L483P, "RecNciI"] and r["variant_ids"][1] == "chr1:155235217:C:G;chr1:155235252:A:G"


def test_unphased_variants_never_make_a_compound_heterozygote():
    # an exon 9-11 allele plus an unphased variant elsewhere: their chromosomes are unknown
    r = row(GBAP1_like_variant_exon9_11="L483P/", other_variants=N409S,
            haps={"is_carrier": True, "variants_allele1": [L483P]})
    assert r["gaucher"] == "phase_unknown" and r["gaucher_alleles"] == 2
    assert r["variant_ids"] == ["chr1:155235252:A:G", "chr1:155235843:T:C"]
    # two different unphased variants: the same
    assert row(other_variants=f"{N409S},c.1604G>A(p.Arg535His)")["gaucher"] == "phase_unknown"
    # one variant listed once per copy, twice: on both chromosomes
    r = row(other_variants=f"{N409S},{N409S}")
    assert r["gaucher"] == "biallelic" and r["variants"] == [N409S, N409S] and r["legacy_names"] == ["p.Asn370Ser"] * 2


def test_a_parkinson_risk_only_variant_is_not_gaucher_carrier_status():
    r = row(other_variants=E365K, variant_raw_count={E365K: "14,16"})
    assert r["status"] == "called" and r["gaucher"] == "none_found" and r["gaucher_alleles"] == 0
    assert r["variant_classes"] == ["pd_risk_only"] and r["pd_risk_variant"] is True
    assert "pd_risk_only_variant" in r["flags"] and r["variant_reads"] == [f"{E365K}: 14,16"]
    r = row(other_variants=f"{E365K},{N409S}")
    assert r["gaucher"] == "carrier" and r["variant_classes"] == ["pd_risk_only", "gaucher_pathogenic"]


def test_gbap1_like_stretch_on_an_extra_copy_is_flagged_not_called():
    r = row(deletion_CN=3, haps={"total_cn": 5, "variants_allele1": [L483P]})
    assert r["status"] == "called" and r["gaucher"] == "none_found" and r["variants"] == []
    assert r["exon9_11_seen"] == [L483P] and "gbap1_like_not_called" in r["flags"]
    assert (r["cnv"], r["cnv_copies"]) == ("gain", 1)


# --- copy number ------------------------------------------------------------------------------


def test_a_loss_says_whether_the_fusion_point_is_in_the_gene():
    r = row(deletion_CN=1, haps={"total_cn": 3, "deletion_bp_in_gene": False})
    assert (r["total_cn"], r["cnv"], r["cnv_copies"], r["deletion_in_gene"]) == (3, "loss", -1, False)
    assert r["gaucher"] == "none_found"
    r = row(deletion_CN=1, GBAP1_like_variant_exon9_11="RecNciI/",
            haps={"total_cn": 3, "deletion_bp_in_gene": True, "is_carrier": True, "variants_allele1": ["RecNciI"]})
    assert r["deletion_in_gene"] is True and r["gaucher"] == "carrier" and r["variants"] == ["RecNciI"]


def test_a_large_gain_is_flagged_but_keeps_its_call():
    r = row(deletion_CN=5, haps={"total_cn": 7})
    assert r["status"] == "called" and (r["cnv"], r["cnv_copies"]) == ("gain", 3) and r["deletion_in_gene"] is None
    assert r["flags"] == ["high_copy_gain"]


def test_no_copy_number_is_no_call_and_never_four_copies():
    for over in ({"deletion_CN": None, "no_haps": True}, {"deletion_CN": 5, "no_haps": True}):
        r = row(**over, GBAP1_like_variant_exon9_11=None, other_variants=None)
        assert r["status"] == "no_call" and r["reasons"] and r["flags"] == []
        # unsettled carries no verdict: never "none found" or "four copies"
        assert r["gaucher"] is None and r["total_cn"] is None and r["cnv"] is None and r["variants"] == []
        assert r["tool_carrier"] is None and r["deletion_in_gene"] is None
        assert r["not_assessed"] == list(m.NOT_ASSESSED)


# --- the status rules -------------------------------------------------------------------------


def test_uneven_or_shallow_coverage_lowers_the_status_and_keeps_the_numbers():
    r = row(Coverage_MAD=0.2)
    assert r["status"] == "low_confidence" and r["flags"] == ["uneven_coverage"] and "uneven" in r["reasons"][0]
    r = row(Median_depth=22.0)
    assert r["status"] == "low_confidence" and r["flags"] == ["low_depth"] and r["total_cn"] == 4


def test_reads_at_a_variant_the_tool_left_out_lower_the_status():
    r = row(variant_raw_count={N409S: "6,20"})
    assert r["status"] == "low_confidence" and r["flags"] == ["uncalled_evidence"]
    assert N409S in r["reasons"][0] and "6 of 26 reads" in r["reasons"][0]
    assert row(variant_raw_count={N409S: "1,30"})["status"] == "called"  # a stray read is noise
    assert row(variant_raw_count={N409S: "4,40"})["status"] == "called"  # under a fifth of the reads
    assert row(other_variants=N409S, variant_raw_count={N409S: "12,14"})["flags"] == []  # called, so not uncalled


def test_an_unresolved_gba1_like_stretch_with_a_gbap1_base_lowers_the_status():
    parts = {"full_haplotypes": ["1111111111", "2222222222"], "hap_5p": ["111121xxxx", "222221xxxx"],
             "hap_3p": ["xx21211111"]}  # fmt: skip
    r = row(haps={"full_haplotypes": parts})
    assert r["status"] == "low_confidence" and r["flags"] == ["unresolved_gbap1_like"]
    assert "xx21211111" in r["reasons"][0] and r["gaucher"] == "none_found"
    # a GBAP1-like stretch with one GBA1 base (a conversion into the pseudogene, an extra hybrid copy) is not
    parts = {"full_haplotypes": ["1111111111", "2212222222"], "hap_5p": [], "hap_3p": ["xx12222222"]}
    assert row(haps={"full_haplotypes": parts})["status"] == "called"
    # a GBAP1 base at a site that names no allele is not either
    parts = {"full_haplotypes": ["1111211111", "2222222222"], "hap_5p": [], "hap_3p": []}
    assert row(haps={"full_haplotypes": parts})["status"] == "called"
    # once the tool calls an allele, its stretches are explained
    parts = {"full_haplotypes": ["1112111111", "2222222222"], "hap_5p": [], "hap_3p": []}
    r = row(GBAP1_like_variant_exon9_11="L483P/", haps={"is_carrier": True, "full_haplotypes": parts})
    assert r["status"] == "called" and r["gaucher"] == "carrier"
    # a piece that fits an assembled stretch is judged on that stretch: here a pseudogene copy with GBA1 bases
    parts = {"full_haplotypes": ["1111111111", "2222211111", "2222222222", "1111211111"], "hap_5p": ["222221xxxx"],
             "hap_3p": ["xx22211111"]}  # fmt: skip
    assert row(haps={"full_haplotypes": parts})["status"] == "called"


def test_a_hybrid_stretch_the_extra_copies_of_a_gain_explain_keeps_the_status():
    parts = {"full_haplotypes": ["1111111111", "2222222222", "1111112222"], "hap_5p": ["11111122xx"],
             "hap_3p": ["xxxx112222"]}  # fmt: skip
    r = row(deletion_CN=3, haps={"total_cn": 5, "full_haplotypes": parts})
    assert r["status"] == "called" and r["flags"] == ["hybrid_stretch_in_gain"] and r["gaucher"] == "none_found"
    # the same stretch without a gain is unexplained
    r = row(haps={"full_haplotypes": parts})
    assert r["status"] == "low_confidence" and r["flags"] == ["unresolved_gbap1_like"]
    # two such copies but only one extra copy: one is unexplained
    two = {**parts, "full_haplotypes": parts["full_haplotypes"] + ["1111111222"]}
    r = row(deletion_CN=3, haps={"total_cn": 5, "full_haplotypes": two})
    assert r["status"] == "low_confidence" and "1 extra copy" in r["reasons"][0]


def test_stretch_molecules_counts_a_5p_and_a_3p_piece_as_possibly_one_copy():
    assert m.stretch_molecules([]) == 0
    assert m.stretch_molecules(["1111112222"]) == 1
    assert m.stretch_molecules(["111121xxxx", "xx21211111"]) == 1
    assert m.stretch_molecules(["1111112222", "111121xxxx", "11112xxxxx", "xx21211111"]) == 3


def test_every_flag_status_and_verdict_is_explained():
    cases = [
        {}, {"Coverage_MAD": 0.3, "Median_depth": 10.0, "variant_raw_count": {N409S: "9,9"}},
        {"deletion_CN": 6, "haps": {"total_cn": 8, "variants_allele1": [L483P]}, "other_variants": E365K},
        {"GBAP1_like_variant_exon9_11": "L483P/", "haps": {"is_carrier": True}},
        {"GBAP1_like_variant_exon9_11": "L483P/A495P", "haps": {"is_biallelic": True}},
        {"GBAP1_like_variant_exon9_11": "L483P/", "haps": {"is_carrier": True}, "other_variants": N409S},
        {"deletion_CN": None, "no_haps": True},
        {"haps": {"full_haplotypes": {"full_haplotypes": ["1112111111", "2222222222"], "hap_5p": [], "hap_3p": []}}},
        {"deletion_CN": 3, "haps": {"total_cn": 5, "full_haplotypes": {
            "full_haplotypes": ["1111111111", "2222222222", "1111112222"], "hap_5p": [], "hap_3p": []}}},
        {"other_variants": R502C, "placed": {R502C: placement("gbap1")}},
        {"other_variants": R502C, "placed": {R502C: placement("unplaced")}},
    ]  # fmt: skip
    flags, statuses, verdicts = set(), set(), set()
    for over in cases:
        r = row(**over)
        flags |= set(r["flags"])
        statuses.add(r["status"])
        verdicts.add(r["gaucher"])
    r = row({**GOOD_CHECKS, "mapq0_share": 0.0})
    flags |= set(r["flags"])
    assert flags == set(m.FLAGS) and statuses == set(m.STATUSES) and verdicts - {None} == set(m.GAUCHER)


# --- the read checks --------------------------------------------------------------------------


def test_removed_ambiguous_reads_make_it_no_call():
    r = row({**GOOD_CHECKS, "mapq0_share": 0.01})
    assert r["status"] == "no_call" and r["flags"] == ["read_check_failed"]
    assert "mapping quality 0" in r["reasons"][0] and r["gaucher"] is None and r["total_cn"] is None


def test_reads_split_onto_the_alt_copy_make_it_no_call():
    r = row({**GOOD_CHECKS, "alt_contig": True, "alt_reads": 9000, "alt_share": 0.4})
    assert r["status"] == "no_call" and m.ALT_CONTIG[0] in r["reasons"][0]
    ok = {**GOOD_CHECKS, "alt_contig": True, "alt_reads": 0, "alt_share": 0.0}  # an ALT-aware aligner
    assert row(ok)["status"] == "called"


def test_no_reads_at_all_is_no_call():
    assert m.check_problems({"homology_reads": 0}) == ["there are no reads over exons 9-11 of GBA1 or GBAP1"]
    assert m.check_problems(GOOD_CHECKS) == []


def test_read_checks_counts(monkeypatch):
    counts = iter([1000, 700, 3, 29997])
    monkeypatch.setattr(m, "_count", lambda reads, regions, *extra: next(counts))
    header = {"chr1": (248_956_422, "x"), m.ALT_CONTIG[0]: (m.ALT_CONTIG[1], "y")}
    c = m.read_checks(m.Path("x.cram"), header)
    assert c == {"homology_reads": 1000, "mapq0_share": 0.3, "alt_contig": True, "alt_reads": 3, "alt_share": 0.0001}
    counts = iter([1000, 700])
    c = m.read_checks(m.Path("x.cram"), {"chr1": (248_956_422, "x")})  # no ALT contig in this reference
    assert c["alt_reads"] is None and c["alt_share"] is None and c["mapq0_share"] == 0.3


def test_regions_pair_gba1_with_gbap1():
    (_, s1, e1), (_, s2, e2) = m.HOMOLOGY_REGIONS
    assert e1 - s1 == e2 - s2 and s1 - s2 == 20_627  # the offset of the tool's paired sites
    # every allele the tool names lies in the GBA1 stretch
    for ids in m.RECOMBINANT_SITES.values():
        for vid in ids:
            chrom, pos = vid.split(":")[:2]
            assert chrom == m.CHROM and s1 <= int(pos) <= e1


# --- names ------------------------------------------------------------------------------------


@pytest.mark.parametrize(("name", "legacy"), [
    ("L483P", "L444P"), ("A495P", "A456P"), ("D448H", "D409H"), (N409S, "p.Asn370Ser"), (E365K, "p.Glu326Lys"),
    ("c.1029del(p.Lys342Tyr343insTer)", "p.Lys303Tyr304insTer"), ("c.1388+2T>C", ""), ("RecNciI", ""),
    ("c.84dupG(p.Leu29Alafs*18)", ""),  # inside the signal peptide: no legacy number
])  # fmt: skip
def test_legacy_names(name, legacy):
    assert m.legacy_name(name) == legacy


def test_parse_target_lists():
    text = (
        "chr1    155235205\tG\tGBAP\tC\tc.1495G>C(p.Val499Leu)\n"
        "chr1\t155236439\tCT\tGBAP\tCAT\tc.1029del(p.Lys342Tyr343insTer)\n"
        "chr1    155235252       C       155214625       A,G       c.1448T>G(p.Leu483Arg)\n"
        "# a comment\n\n"
    )
    assert m.parse_target_list(text) == [
        ("c.1495G>C(p.Val499Leu)", "chr1", 155235205, "C", "G"),
        ("c.1029del(p.Lys342Tyr343insTer)", "chr1", 155236439, "CAT", "CT"),
        ("c.1448T>G(p.Leu483Arg)", "chr1", 155235252, "A", "C"),
    ]


# --- finding the tool -------------------------------------------------------------------------


def _checkout(folder):
    (folder / "gauchian").mkdir(parents=True)
    (folder / "gauchian" / "gauchian.py").write_text("")
    return folder


def test_missing_tool_names_the_install_commands(monkeypatch, tmp_path):
    monkeypatch.delenv(m.ENV_TOOL, raising=False)
    monkeypatch.setattr(m, "TOOLS", tmp_path / "nowhere")
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError, match="git clone .*v1.0.2"):
        m.find_tool()
    monkeypatch.setenv(m.ENV_TOOL, str(tmp_path / "nowhere"))
    with pytest.raises(RuntimeError, match="holds no"):
        m.find_tool()


def test_tool_found_through_the_environment_with_its_venv(monkeypatch, tmp_path):
    checkout = _checkout(tmp_path / "v1.0.2")
    python = tmp_path / "venv" / "bin" / "python"
    python.parent.mkdir(parents=True)
    python.write_text("")
    monkeypatch.delenv(m.ENV_PYTHON, raising=False)
    monkeypatch.setenv(m.ENV_TOOL, str(checkout))
    assert m.find_tool() == (python, checkout.resolve())
    monkeypatch.setenv(m.ENV_TOOL, str(checkout / "gauchian"))  # the package folder works too
    assert m.find_tool() == (python, checkout.resolve())
    other = tmp_path / "py"
    other.write_text("")
    monkeypatch.setenv(m.ENV_PYTHON, str(other))
    assert m.find_python(checkout) == other


def test_newest_checkout_under_data_tools(monkeypatch, tmp_path):
    for v in ("v1.0.2", "v1.0", "v1.0.10"):
        _checkout(tmp_path / v)
    monkeypatch.delenv(m.ENV_TOOL, raising=False)
    monkeypatch.setattr(m, "TOOLS", tmp_path)
    assert m.find_tool()[1].name == "v1.0.10"


def test_version_from_the_tag_or_the_folder(tmp_path):
    checkout = _checkout(tmp_path / "gauchian-src")
    package = checkout / "gauchian"
    assert m.tool_version(checkout, package) == "unknown"
    assert m.tool_version(_checkout(tmp_path / "v1.0.2"), tmp_path / "v1.0.2" / "gauchian") == "1.0.2"
    git = checkout / ".git"
    git.mkdir()
    head = "ab" * 20
    (git / "HEAD").write_text(head + "\n")
    (git / "packed-refs").write_text(f"# pack-refs with: peeled\n{head} refs/tags/v1.0.2\n{'cd' * 20} refs/tags/v1.0\n")
    assert m.tool_version(checkout, package) == "1.0.2"
    (git / "packed-refs").write_text(f"{'ef' * 20} refs/tags/v1.0.3\n^{head}\n")  # an annotated tag
    assert m.tool_version(checkout, package) == "1.0.3"
    (git / "HEAD").write_text("ref: refs/heads/master\n")  # a branch is not a release
    assert m.tool_version(checkout, package) == "unknown"


def test_licence_of_the_installed_copy(tmp_path):
    checkout = _checkout(tmp_path / "v1.0.2")
    package = checkout / "gauchian"
    assert m.tool_licence(checkout, package).startswith("unknown")
    (checkout / "LICENSE.txt").write_text("                    GNU GENERAL PUBLIC LICENSE\n   Version 3, 29 June 2007\n")
    assert m.tool_licence(checkout, package) == "GPL-3.0"
    (checkout / "LICENSE.txt").write_text("# PolyForm Strict License 1.0.0\n")
    assert m.tool_licence(checkout, package) == "PolyForm Strict 1.0.0"
    (checkout / "LICENSE.txt").write_text("Some other terms\n")
    assert m.tool_licence(checkout, package) == "see LICENSE.txt"


def test_the_tool_is_started_from_its_checkout_in_isolation():
    code = m._bootstrap(m.Path("/opt/tools/gauchian/v1.0.2"))
    assert "sys.path.insert(0, '/opt/tools/gauchian/v1.0.2')" in code and code.endswith("run()")
    assert "sys.path" not in m._bootstrap(None)


def test_htslib_never_looks_a_reference_up_online(monkeypatch):
    monkeypatch.setenv("REF_PATH", "https://example.org/%s")
    env = m._local_env()
    assert "://" not in env["REF_PATH"] and env["REF_PATH"] == env["REF_CACHE"] and "VIRTUAL_ENV" not in env


# --- the table --------------------------------------------------------------------------------


def test_write_table_round_trip(monkeypatch, tmp_path):
    import duckdb

    monkeypatch.setattr(m, "LAKE", tmp_path)
    r = row(GBAP1_like_variant_exon9_11="L483P/", haps={"is_carrier": True, "variants_allele1": [L483P]})
    out = m.write_table("SYNTH", r)
    assert out == tmp_path / m.TABLE / "sample=SYNTH" / f"{m.TABLE}.parquet"
    got = duckdb.connect().execute(f"SELECT status, gaucher, variants, total_cn, not_assessed FROM '{out}'").fetchall()
    assert got == [("called", "carrier", [L483P], 4, list(m.NOT_ASSESSED))]


# --- variants the tool counts over GBA1 and GBAP1 together -------------------------------------


def test_the_pooled_list_gives_both_positions():
    text = ("chr1    155235196       A       155214569       G       c.1504C>T(p.Arg502Cys)\n"
            "chr1    155235252       C       155214625       A,G     c.1448T>G(p.Leu483Arg)\n"
            "chr1\t155235843\tC\tGBAP\tT\tc.1226A>G(p.Asn409Ser)\n")  # the last is not pooled: no GBAP1 position
    assert m.parse_pooled_list(text) == {R502C: (155235196, 155214569, "A"),
                                         "c.1448T>G(p.Leu483Arg)": (155235252, 155214625, "C")}  # fmt: skip


def test_differing_sites_stop_where_the_copies_no_longer_line_up():
    gba1 = "ACGTACGTAC" * 6
    gbap1 = list(gba1)
    gbap1[5], gbap1[41] = "T", "G"  # two single differences
    for i in (50, 52, 54, 56):  # then the stretches fall apart (as at the 55-bp gap of GBAP1)
        gbap1[i] = "N"
    sites = m.differing_sites(gba1, "".join(gbap1), 1000, 1020)
    assert sites == {1005: ("C", "T"), 1041: ("C", "G")}  # nothing from 1050 on, where they stop lining up


def test_bases_are_read_through_insertions_deletions_and_clips():
    #            ref 100..104 M5, 2 inserted, 105..107 deleted, 108..112 M5; 3 soft-clipped first
    seq = "NNN" + "ACGTA" + "TT" + "CCCCC"
    got = m._bases_at(100, "3S5M2I3D5M", seq, {100, 104, 105, 107, 108, 112, 113})
    assert got == {100: "A", 104: "A", 108: "C", 112: "C"}


def sam(name, pos, seq, cigar=None):
    return "\t".join([name, "99", "chr1", str(pos), "60", cigar or f"{len(seq)}M", "=", "1", "0", seq, "*"])


def test_read_pairs_put_both_copies_on_gba1_coordinates():
    shift, wanted = 20627, {155235196, 155235252}
    on_gba1 = sam("p1", 155235190, "CCCCCCACCC")  # base 7 = position 155235196
    mate = sam("p1", 155235250, "TTGTT")  # its mate reaches 155235252
    on_gbap1 = sam("p2", 155235190 - shift, "CCCCCCGCCC")  # the same place on the pseudogene
    far = sam("p3", 1000, "ACGT")
    pairs = m.read_pairs(f"{on_gba1}\n{mate}\n{on_gbap1}\n{far}\n", shift, wanted)
    assert pairs["p1"] == {155235196: {"A"}, 155235252: {"G"}} and pairs["p2"] == {155235196: {"G"}}
    assert "p3" not in pairs


def _pairs(n, alt, bases):
    return {f"q{alt}{bases}{i}": {100: {alt}, **{200 + j: {b} for j, b in enumerate(bases)}} for i in range(n)}


SITES = {200: ("A", "G"), 201: ("C", "T")}  # GBA1 base, GBAP1 base


def test_reads_with_the_variant_are_placed_by_the_bases_next_to_it():
    on_gbap1 = m.place({**_pairs(12, "T", "GT"), **_pairs(20, "C", "AC")}, 100, "T", SITES)
    assert on_gbap1 == {"gba1": 0, "gbap1": 12, "untyped": 0, "verdict": "gbap1"}
    assert m.place(_pairs(9, "T", "AC"), 100, "T", SITES)["verdict"] == "gba1"
    assert m.place({**_pairs(6, "T", "AC"), **_pairs(7, "T", "GT")}, 100, "T", SITES)["verdict"] == "both"
    few = m.place({**_pairs(3, "T", "GT"), **_pairs(30, "T", "")}, 100, "T", SITES)  # most pairs reach no such base
    assert few == {"gba1": 0, "gbap1": 3, "untyped": 30, "verdict": "unplaced"}
    assert m.place(_pairs(8, "T", "AT"), 100, "T", SITES)["verdict"] == "unplaced"  # one base each way: a tie


def test_a_variant_whose_reads_lie_on_the_pseudogene_is_not_a_gaucher_allele():
    r = row(other_variants=f"{R502C},{R502C}", placed={R502C: placement("gbap1")},  # the tool: two copies
            variant_raw_count={R502C: "40,42"})  # its reads are explained: not "a variant the tool left out"
    assert r["status"] == "called" and r["gaucher"] == "none_found" and r["gaucher_alleles"] == 0
    assert r["variants"] == [] and r["gbap1_variants"] == [R502C] and r["pd_risk_variant"] is False
    assert "variant_on_gbap1" in r["flags"] and "0 read pairs on GBA1, 16 on GBAP1" in r["placement"][0]


def test_a_variant_whose_reads_lie_on_gba1_is_kept():
    r = row(other_variants=R502C, placed={R502C: placement("gba1")})
    assert r["status"] == "called" and r["gaucher"] == "carrier" and r["variants"] == [R502C]
    assert r["gbap1_variants"] == [] and not {"variant_on_gbap1", "variant_copy_unplaced"} & set(r["flags"])
    twice = row(other_variants=f"{R502C},{R502C}", placed={R502C: placement("gba1")})
    assert twice["gaucher"] == "biallelic"


def test_two_copies_with_reads_on_both_keep_one():
    r = row(other_variants=f"{R502C},{R502C}", placed={R502C: placement("both")})
    assert r["gaucher"] == "carrier" and r["variants"] == [R502C] and r["gbap1_variants"] == [R502C]
    one = row(other_variants=R502C, placed={R502C: placement("both")})  # one copy cannot be on both: not placed
    assert one["status"] == "low_confidence" and "variant_copy_unplaced" in one["flags"]


def test_a_variant_the_reads_cannot_place_lowers_the_status_and_stays():
    r = row(other_variants=R502C, placed={R502C: placement("unplaced")})
    assert r["status"] == "low_confidence" and r["gaucher"] == "carrier" and r["variants"] == [R502C]
    assert "variant_copy_unplaced" in r["flags"] and "do not tell which copy" in r["reasons"][0]


def test_next_to_a_called_conversion_nothing_is_moved_to_the_pseudogene():
    """GBAP1 bases beside the variant may then be the conversion on GBA1 itself."""
    r = row(GBAP1_like_variant_exon9_11="L483P/", haps={"is_carrier": True}, other_variants=R502C,
            placed={R502C: placement("gbap1")})  # fmt: skip
    assert r["status"] == "low_confidence" and R502C in r["variants"] and r["gbap1_variants"] == []
    assert r["gaucher"] == "phase_unknown"


def test_a_variant_outside_the_pooled_list_is_never_placed(monkeypatch):
    monkeypatch.setattr(m.subprocess, "run", lambda *a, **k: pytest.fail("no reads are needed"))
    assert m.place_pooled_variants(None, [N409S, E365K], {R502C: (155235196, 155214569, "A")}) == {}
