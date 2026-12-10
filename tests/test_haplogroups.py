"""Maternal and paternal lines: notation, ranges, the profile rules, marker states and the status rules.
Synthetic data only: made-up positions, trees and read counts; no sample's haplogroup or genotype appears here."""

from __future__ import annotations

from pathlib import Path

import duckdb
import pytest

from genomemo.ancestry import haplogroups as h
from genomemo.config import Sample

# --- maternal: notation and rules ----------------------------------------------------------------


def test_notation_follows_haplogrep():
    assert h.haplogrep_notation(73, "A", "G") == ["73G"]
    assert h.haplogrep_notation(100, "AC", "GT") == ["100G", "101T"]
    assert h.haplogrep_notation(100, "AC", "AT") == ["101T"]
    assert h.haplogrep_notation(302, "A", "ACC") == ["302.1CC"]
    assert h.haplogrep_notation(247, "GA", "G") == ["248d"]
    assert h.haplogrep_notation(513, "GCA", "G") == ["514d", "515d"]
    assert h.haplogrep_notation(500, "AC", "GTT") is None  # a combined change has no single notation
    assert h.haplogrep_notation(500, "A", "A") is None


def test_alignment_rules_rewrite_left_aligned_indels(tmp_path):
    rules_file = tmp_path / "rules.csv"
    rules_file.write_text("error,expected\n248d,249d\n514d 515d,523d 524d\n302.1C,309.1C\n")
    rules = h.read_rules(rules_file)
    assert h.apply_rules(["73G", "248d", "514d", "515d"], rules) == ["73G", "249d", "523d", "524d"]
    # every poly of a rule must be present
    assert h.apply_rules(["514d"], rules) == ["514d"]
    assert h.apply_rules([], rules) == []
    assert h.read_rules(tmp_path / "missing.csv") == []


def test_ranges_subtract_and_print():
    assert h.subtract([(1, 100)], [(10, 20), (50, 50)]) == [(1, 9), (21, 49), (51, 100)]
    assert h.subtract([(1, 10), (12, 20)], [(5, 15)]) == [(1, 4), (16, 20)]
    assert h.subtract([(1, 10)], []) == [(1, 10)]
    assert h.range_string([(1, 9), (21, 21), (30, 40)]) == "1-9;21;30-40;"
    assert h.range_bp([(1, 9), (21, 21)]) == 10
    assert h.in_range(21, [(1, 9), (21, 21)]) and not h.in_range(10, [(1, 9), (21, 21)])
    assert h.poly_position("16519C") == 16519 and h.poly_position("309.1C") == 309


def call(pos, ref, alt, vaf, flt="PASS", zyg="hom"):
    return h.MtCall(pos, ref, alt, vaf, flt, zyg)


FULL = [(1, h.MT_LENGTH)]


# A made-up reference: "A" everywhere, a run of seven C after position 1000, an "AC" repeat after 3000.
REFSEQ = list("A" * h.MT_LENGTH)
REFSEQ[1000:1007] = "CCCCCCC"  # positions 1001-1007
REFSEQ[3000:3008] = "CACACACA"  # positions 3001-3008
REFSEQ = "".join(REFSEQ)


def test_allele_span_covers_the_whole_repeat():
    assert h.allele_span(73, "A", "G", REFSEQ) == (73, 73)
    assert h.allele_span(1000, "A", "AC", REFSEQ) == (1000, 1007)  # written 1007.1C by the tree
    assert h.allele_span(1000, "AC", "A", REFSEQ) == (1000, 1007)  # deleting one C of the run
    assert h.allele_span(3000, "A", "ACA", REFSEQ) == (3000, 3008)
    assert h.allele_span(2000, "A", "AC", REFSEQ) == (2000, 2000)  # no repeat: the anchor only
    assert h.allele_span(500, "AC", "GTT", REFSEQ) == (500, 502)


def test_profile_keeps_homoplasmic_calls_and_reads_minor_ones_as_reference():
    prof = h.mt_profile([call(100, "A", "G", 0.99), call(200, "C", "T", 0.03, "low_af", "het"),
                         call(300, "G", "A", 0.96, "PASS", "het")], FULL, REFSEQ)  # fmt: skip
    assert prof.polys == ["100G", "300A"]  # 0/1 at 96% counts by its share, as genotype.py does
    assert prof.range == FULL  # the 3% call leaves its position readable (as the reference base)
    assert prof.minor == 1 and prof.mixed == []


def test_mixed_positions_leave_the_range():
    prof = h.mt_profile([call(100, "A", "G", 0.60, "PASS", "het"),  # heteroplasmy
                         call(400, "T", "C", 0.99, "strand_bias"),  # a filtered call with a large share
                         call(1000, "A", "AC", 0.98), call(1000, "A", "ACC", 0.97),  # two lengths of one run
                         call(1010, "A", "G", 1.0), call(2000, "C", "T", 1.0)], FULL, REFSEQ)  # fmt: skip
    assert prof.polys == ["1010G", "2000T"]
    assert prof.mixed_positions == [100, 400, 1000]
    # the second profile reads each mixed position by its majority base (a filtered call included)
    assert prof.majority == ["100G", "400C", "1000.1C", "1010G", "2000T"]
    assert prof.majority_range == FULL
    assert prof.mixed_points == [100]  # a filtered call and a length change in a repeat are no mixture
    assert not h.in_range(100, prof.range) and not h.in_range(400, prof.range)
    # an indel takes its repeat with it: the tree may write the same indel at the run's right end
    assert not h.in_range(1000, prof.range) and not h.in_range(1007, prof.range)
    assert h.in_range(999, prof.range) and h.in_range(1008, prof.range)
    assert any("FILTER strand_bias" in m for m in prof.mixed)


def test_split_alleles_get_their_share_of_all_reads():
    group = [h.MtCall(1000, "A", "AC", 0.97, "PASS", "het", 3, 100), h.MtCall(1000, "A", "ACC", 0.98, "PASS", "het",
             3, 150), h.MtCall(1000, "A", "ACCC", 0.95, "PASS", "het", 3, 57)]  # fmt: skip
    assert [round(c.share, 2) for c in h.shares_at_position(group)] == [0.32, 0.48, 0.18]
    # a filtered second allele with few reads does not spoil a clean call
    prof = h.mt_profile([h.MtCall(4000, "G", "A", 1.0, "PASS", "hom", 2, 900),
                         h.MtCall(4000, "G", "C", 0.9, "low_af", "het", 2, 20)], FULL, REFSEQ)  # fmt: skip
    assert prof.polys == ["4000A"] and prof.mixed == [] and prof.minor == 1


def test_filtered_call_leaves_the_range_but_is_not_a_mixture():
    prof = h.mt_profile([call(4000, "G", "A", 1.0, "filtered_reads"), call(5000, "C", "T", 0.40, "PASS", "het")],
                        FULL, REFSEQ)  # fmt: skip
    assert prof.mixed_positions == [4000, 5000] and prof.mixed_points == [5000]
    assert not h.in_range(4000, prof.range) and prof.majority == ["4000A"]


def test_profile_drops_variants_outside_the_callable_range():
    prof = h.mt_profile([call(100, "A", "G", 1.0), call(5000, "C", "T", 1.0)], [(1, 4000)], REFSEQ)
    assert prof.polys == ["100G"]
    assert prof.range == [(1, 4000)]
    assert h.hsd_line("X", prof) == "X\t1-4000;\t?\t100G\n"


def test_unwritable_allele_is_unknown_not_reference():
    prof = h.mt_profile([call(500, "AC", "GTT", 1.0)], FULL, REFSEQ)
    assert prof.polys == [] and prof.unwritable == ["500 AC>GTT"]
    assert not h.in_range(500, prof.range)


# --- maternal: tree and status rules -------------------------------------------------------------

TREE_XML = """<?xml version="1.0" encoding="UTF-8"?>
<phylotree>
 <haplogroup name="R1"><details></details>
  <haplogroup name="R1a"><details><poly>500C</poly></details></haplogroup>
  <haplogroup name="R"><details><poly>100A</poly></details>
   <haplogroup name="Q"><details><poly>200T</poly></details>
    <haplogroup name="Q1"><details><poly>300G</poly><poly>310A</poly></details>
     <haplogroup name="Q1a"><details><poly>400C</poly></details></haplogroup>
    </haplogroup>
    <haplogroup name="Q2"><details><poly>600T</poly></details></haplogroup>
   </haplogroup>
   <haplogroup name="mt-MRCA"><details><poly>700G</poly></details></haplogroup>
  </haplogroup>
 </haplogroup>
</phylotree>
"""


@pytest.fixture
def tree(tmp_path) -> h.PhyloTree:
    (tmp_path / "tree.xml").write_text(TREE_XML)
    (tmp_path / "tree.yaml").write_text('id: t\nversion: 1\nname: Test\nhotspots:\n  - "310A"\n')
    return h.load_phylotree(tmp_path)


def test_tree_is_rerooted_at_the_most_recent_common_ancestor(tree):
    # The file is rooted at the reference sequence (R1); paths run from mt-MRCA.
    assert tree.path("Q1a") == ["mt-MRCA", "R", "Q", "Q1", "Q1a"]
    assert tree.path("R1a") == ["mt-MRCA", "R", "R1", "R1a"]
    assert tree.expected("Q1a") == ["400C", "300G", "310A", "200T", "100A"]  # differences from the reference
    assert tree.own("Q1") == ["300G", "310A"]
    assert tree.own("R") == ["700G"]  # R lies on the reference's own path: its edge is written on mt-MRCA
    assert tree.related("Q", "Q1a") == "ancestor" and tree.related("Q1a", "Q") == "descendant"
    assert tree.related("Q1", "Q2") == "other" and tree.related("Q1", "Q1") == "same"
    assert tree.hotspots == {"310A"}


def hit(hg, q, found=(), not_found=(), remaining=(), rank=1):
    return {"haplogroup": hg, "rank": rank, "quality": q, "found": list(found), "not_found": list(not_found),
            "remaining": [p for p, _ in remaining], "remaining_kinds": [k for _, k in remaining], "range": "",
            "input": []}  # fmt: skip


def profile(polys, rng=FULL, mixed_positions=()):
    rng = h.subtract(list(rng), [(p, p) for p in mixed_positions])
    return h.MtProfile(polys=list(polys), range=rng, mixed=[f"{p} x" for p in mixed_positions],
                       mixed_positions=list(mixed_positions), mixed_points=list(mixed_positions),
                       spans=[(p, p) for p in mixed_positions])  # fmt: skip


def test_maternal_called(tree):
    row = h.assess_maternal(profile(["100A", "200T", "300G", "400C"]),
                            [hit("Q1a", 0.97, ["100A", "200T", "300G", "400C"]), hit("Q1", 0.95, rank=2)], tree)
    assert row["status"] == "called", row["reasons"]
    assert row["haplogroup"] == "Q1a" and row["clade"] == "Q" and row["depth"] == 4
    assert row["path"] == ["mt-MRCA", "R", "Q", "Q1", "Q1a"] and row["defining_markers"] == ["400C"]
    assert row["second_haplogroup"] == "Q1"  # its own ancestor: not a rival


def test_maternal_low_quality_and_unread_defining_positions(tree):
    row = h.assess_maternal(profile(["100A", "200T"], rng=[(1, 250), (350, h.MT_LENGTH)]),
                            [hit("Q1a", 0.85, ["100A", "200T"])], tree)  # fmt: skip
    assert row["status"] == "low_confidence"
    assert row["unread_defining"] == ["300G"]  # 400C is in range, 310A is a hotspot
    assert any("quality 0.85" in r for r in row["reasons"])


def test_maternal_mixed_positions_are_tested_by_their_majority_base(tree):
    # read by its majority base, the mixed position gives the same haplogroup: no doubt
    row = h.assess_maternal(profile(["100A", "200T", "400C"], mixed_positions=[300]),
                            [hit("Q1a", 0.93, ["100A", "200T", "400C"])], tree, [hit("Q1a", 0.97)])  # fmt: skip
    assert row["status"] == "called" and "same haplogroup" in row["notes"][0]
    assert row["unread_defining"] == []  # a mixed position is not "unread"
    # the majority reading goes one branch deeper: the call stands, the deeper branch is a hint
    row = h.assess_maternal(profile(["100A", "200T", "300G"], mixed_positions=[400]),
                            [hit("Q1", 0.95, ["100A", "200T", "300G"])], tree, [hit("Q1a", 0.97)])  # fmt: skip
    assert row["status"] == "called" and row["haplogroup"] == "Q1" and row["deeper_branch"] == "Q1a"
    # another branch, or nothing to compare with: open
    row = h.assess_maternal(profile(["100A", "200T", "400C"], mixed_positions=[300]),
                            [hit("Q1a", 0.93, ["100A", "200T", "400C"])], tree, [hit("Q2", 0.95)])  # fmt: skip
    assert row["status"] == "low_confidence" and "Q2 instead of Q1a" in row["reasons"][0]
    row = h.assess_maternal(profile(["100A", "200T", "400C"], mixed_positions=[300]),
                            [hit("Q1a", 0.93, ["100A", "200T", "400C"])], tree)  # fmt: skip
    assert row["status"] == "low_confidence"


def test_many_mixed_base_changes_suggest_two_sequences(tree):
    row = h.assess_maternal(profile(["100A", "200T", "300G"], mixed_positions=[1, 2, 3, 4]),
                            [hit("Q1", 0.95, ["100A", "200T", "300G"])], tree, [hit("Q1", 0.95)])  # fmt: skip
    assert row["status"] == "low_confidence" and any("two people" in r for r in row["reasons"])


def test_maternal_rival_on_another_branch(tree):
    row = h.assess_maternal(profile(["100A", "200T"]),
                            [hit("Q1", 0.931), hit("Q2", 0.925, rank=2)], tree)  # fmt: skip
    assert row["status"] == "low_confidence" and row["second_haplogroup"] == "Q2"


def test_maternal_no_call(tree):
    assert h.assess_maternal(profile(["100A"]), [hit("Q", h.MT_NO_CALL_QUALITY - 0.01)], tree)["status"] == "no_call"
    small = profile(["100A"], rng=[(1, 1000)])
    assert h.assess_maternal(small, [hit("R", 0.99)], tree)["status"] == "no_call"
    assert h.assess_maternal(profile(["100A"]), [], tree)["status"] == "no_call"


def test_maternal_empty_profile_is_never_plainly_called(tree):
    row = h.assess_maternal(profile([]), [hit("R1", 1.0)], tree)
    assert row["status"] == "low_confidence" and any("rCRS" in r for r in row["reasons"])


def test_haplogrep_report_is_parsed(tmp_path):
    out = tmp_path / "hg.txt"
    out.write_text(
        '"SampleID"\t"Haplogroup"\t"Rank"\t"Quality"\t"Range"\t"Not_Found_Polys"\t"Found_Polys"\t'
        '"Remaining_Polys"\t"AAC_In_Remainings"\t"Input_Sample"\n'
        '"X"\t"Q1"\t"2"\t"0.9000"\t"1-16569"\t""\t"100A"\t""\t""\t"100A"\n'
        '"X"\t"Q1a"\t"1"\t"0.9500"\t"1-16569"\t"400C"\t"100A 200T"\t"16519C (hotspot) 50T (localPrivateMutation)"'
        '\t""\t"100A 200T 50T 16519C"\n')  # fmt: skip
    hits = h.parse_haplogrep(out)
    assert [x["haplogroup"] for x in hits] == ["Q1a", "Q1"]
    assert hits[0]["not_found"] == ["400C"] and hits[0]["found"] == ["100A", "200T"]
    assert hits[0]["remaining"] == ["16519C", "50T"]
    assert hits[0]["remaining_kinds"] == ["hotspot", "localPrivateMutation"]


# --- paternal: marker states ---------------------------------------------------------------------


def test_marker_sites_follow_the_reference_orientation():
    ref = "ACGTACGTAC"
    markers = [h.Marker("M1", "X", 2, "C", "T"),  # reference carries the ancestral base
               h.Marker("M2", "X", 3, "A", "G"),  # reference carries the derived base
               h.Marker("M3", "Y", 3, "G", "C"),  # a second marker at the same position
               h.Marker("M4", "X", 4, "A", "C")]  # neither allele is the reference base: left out  # fmt: skip
    sites = h.marker_sites(markers, ref)
    assert sites == {2: ("C", ["T"]), 3: ("G", ["A", "C"])}


def test_base_from_counts_rules():
    assert h.base_from_counts({"A": 4}, None) == (None, "low_depth")
    assert h.base_from_counts({"A": 5}, None) == ("A", "ok")
    assert h.base_from_counts({"A": 9, "G": 1}, None) == ("A", "ok")  # 90%
    assert h.base_from_counts({"A": 8, "G": 2}, None) == (None, "mixed")
    assert h.base_from_counts({"A": 40}, 30.0) == (None, "high_depth")


def test_states_from_reads_use_a_ceiling_from_the_median_depth():
    sites = {p: ("A", ["G"]) for p in range(1, 8)}
    counts = {1: {"A": 10}, 2: {"G": 10}, 3: {"A": 10}, 4: {"A": 50}, 5: {"C": 10}, 6: {"A": 2}}
    st = h.states_from_reads(counts, sites)
    assert st["bases"] == {1: "A", 2: "G", 3: "A"}
    assert st["high_depth"] == 1 and st["other_base"] == 1 and st["low_depth"] == 2  # 6 shallow, 7 never read


def lake_con(calls=(), callable_rows=()):
    con = duckdb.connect()
    con.execute("CREATE TABLE calls (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, "
                "gt VARCHAR, zygosity VARCHAR, dosage TINYINT, phased BOOLEAN, dp INTEGER, gq INTEGER, vaf FLOAT, "
                "filter VARCHAR, ad_ref INTEGER, ad_alt INTEGER)")  # fmt: skip
    con.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    for c in calls:
        con.execute("INSERT INTO calls VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, NULL, NULL)", list(c))
    for c in callable_rows:
        con.execute("INSERT INTO callable VALUES (?, ?, ?, ?)", list(c))
    return con


def test_states_from_vcf_need_a_confident_call_or_a_callable_reference():
    sites = {100: ("A", ["G"]), 200: ("C", ["T"]), 300: ("G", ["A"]), 400: ("T", ["C"]), 500: ("A", ["C"])}
    con = lake_con(
        calls=[("S", "chrY", 100, "A", "G", "1", "hemi", 1, False, 12, 50, 1.0, "PASS"),
               ("S", "chrY", 200, "C", "T", "0/1", "het", 1, False, 12, 50, 0.5, "PASS"),  # het on one copy
               ("S", "chrY", 300, "G", "A", "1", "hemi", 1, False, 12, 50, 1.0, "LowGQ")],  # filtered
        callable_rows=[("S", "chrY", 1, 450)])  # fmt: skip
    st = h.states_from_vcf(con, "S", sites, "male")
    assert st["bases"] == {100: "G", 400: "T"}  # 400: callable, no record; 500: outside the callable regions
    assert st["unknown"] == 1 and st["not_confident"] == 2


def test_marker_vcf_is_haploid_and_carries_only_known_states(tmp_path):
    import gzip
    import shutil

    if not (shutil.which("bgzip") and shutil.which("tabix")):
        pytest.skip("htslib tools not installed")
    sites = {10: ("A", ["G"]), 20: ("C", ["T"])}
    path = h.write_marker_vcf({10: "A", 20: "T"}, sites, tmp_path / "m.vcf.gz", "S")
    with gzip.open(path, "rt") as fh:
        lines = [x for x in fh.read().splitlines() if not x.startswith("##")]
    assert lines[1].split("\t")[3:5] == ["A", "G"] and lines[1].endswith("\t0")
    assert lines[2].split("\t")[3:5] == ["C", "T"] and lines[2].endswith("\t1")
    assert (tmp_path / "m.vcf.gz.tbi").exists()


# --- paternal: status rules ----------------------------------------------------------------------


def ytree() -> h.YTree:
    kids = {h.Y_ROOT: ["A0", "BT"], "BT": ["K"], "K": ["K-X1", "K-X2"], "K-X1": ["K-X3"]}
    parent: dict[str, str | None] = {h.Y_ROOT: None}
    for p, cs in kids.items():
        for c in cs:
            parent[c] = p
    return h.YTree(parent, kids)


def markers_for(states: dict[str, list[str]]) -> list[dict]:
    out, pos = [], 1
    for node, sts in states.items():
        for st in sts:
            out.append({"pos": pos, "marker": f"M{pos}", "node": node, "state": st})
            pos += 1
    return out


def pred(hg="K-X3", **kw):
    base = {"haplogroup_base": hg, "qc_score": 1.0, "qc1": 1.0, "qc2": 1.0, "qc3": 1.0, "valid_markers": 1000,
            "markers": ["M9"], "excluded_subclades": []}  # fmt: skip
    return base | kw


def states(known=950, covered=990, mixed=0):
    return {"bases": dict.fromkeys(range(known), "A"), "covered": covered, "mixed": mixed}


def test_paternal_called_with_depth_and_clade():
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 10, "K-X1": ["D"] * 3, "K-X3": ["D", "D"], "K-X2": ["A"] * 4})
    row = h.assess_paternal(pred(), m, ytree(), states(), 1000)
    assert row["status"] == "called", row["reasons"]
    assert row["haplogroup"] == row["marker_form"] == "K-X3"
    assert row["clade"] == "K" and row["path"] == ["BT", "K", "K-X1", "K-X3"] and row["depth"] == 4
    assert row["path_support"] == 35 and row["path_conflicts"] == 0 and row["subclades_below"] == 0


def test_paternal_depth_stops_where_two_positions_back_the_branch():
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 10, "K-X1": ["D"] * 3, "K-X3": ["D"]})
    row = h.assess_paternal(pred(), m, ytree(), states(), 1000)
    assert row["status"] == "called" and row["haplogroup"] == "K-X1" and row["deeper_branch"] == "K-X3"
    assert row["depth"] == 3 and "1 derived position" in row["notes"][0]
    # two single-position steps together back the upper one
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 10, "K-X1": ["D"], "K-X3": ["D"]})
    row = h.assess_paternal(pred(), m, ytree(), states(), 1000)
    assert row["haplogroup"] == "K-X1" and row["deeper_branch"] == "K-X3"
    m = markers_for({"BT": ["D"]})
    assert h.assess_paternal(pred(hg="BT"), m, ytree(), states(), 1000)["status"] == "no_call"


def test_backbone_branch_gets_a_marker_name_and_excluded_subclades():
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 3, "K-X2": ["A"] * 2, "K-X1": []})
    row = h.assess_paternal(pred(hg="K"), m, ytree(), states(), 1000)
    assert row["haplogroup"] == "K" and row["marker_form"] == "K-M21"  # the lowest M number of its markers
    assert row["excluded_subclades"] == ["K-X2"] and row["subclades_below"] == 2
    assert h.marker_form("R-L21", ["M1"]) == "R-L21"
    assert h.marker_form("R1b", ["L278", "P25", "M343", "M1234"]) == "R1b-M343"
    assert h.marker_form("R1b", []) == "R1b"


def test_paternal_conflicts_mixture_and_coverage():
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 8 + ["A"] * 2, "K-X1": ["D"] * 3, "K-X3": ["D", "D"]})
    row = h.assess_paternal(pred(), m, ytree(), states(), 1000)
    assert row["status"] == "low_confidence" and row["path_conflicts"] == 2
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 10, "K-X1": ["D"] * 3, "K-X3": ["D", "D"]})
    row = h.assess_paternal(pred(), m, ytree(), states(mixed=50), 1000)
    assert row["status"] == "low_confidence" and any("two men" in r for r in row["reasons"])
    row = h.assess_paternal(pred(), m, ytree(), states(known=300), 1000)
    assert row["status"] == "low_confidence" and any("known state" in r for r in row["reasons"])


def test_recurrent_positions_do_not_count_as_conflicts():
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 10, "K-X1": ["D"] * 3, "K-X3": ["D", "D"]})
    m.append({"pos": m[0]["pos"], "marker": "R1", "node": "A0", "state": "A"})  # same position, another branch
    m.append({"pos": m[25]["pos"], "marker": "R2", "node": "K-X2", "state": "A"})
    m[25] = m[25] | {"state": "A"}  # a K marker read ancestral, but its position is recurrent
    row = h.assess_paternal(pred(), m, ytree(), states(), 1000)
    assert row["path_conflicts"] == 0 and row["status"] == "called"


def test_paternal_no_call():
    m = markers_for({"BT": ["D"] * 20})
    assert h.assess_paternal(pred(hg="NA"), m, ytree(), states(), 1000)["status"] == "no_call"
    assert h.assess_paternal(pred(), m, ytree(), states(known=10), 1000)["status"] == "no_call"
    assert h.assess_paternal(pred(hg="not-in-tree"), m, ytree(), states(), 1000)["status"] == "no_call"


def test_yleaf_marker_table_is_read(tmp_path):
    out = tmp_path / "x.out"
    out.write_text("chr\tpos\tmarker_name\thaplogroup\tmutation\tanc\tder\treads\tcalled_perc\tcalled_base\tstate\t"
                   "depth\nchrY\t15\tM1\tK\tA->G\tA\tG\t1\t100\tG\tD\t3\n")  # fmt: skip
    assert h.read_yleaf_out(out) == [{"pos": 15, "marker": "M1", "node": "K", "state": "D"}]


# --- whole rows without the tools ----------------------------------------------------------------


def sample(sex: str | None, cram: Path | None = None) -> Sample:
    return Sample("S", "synthetic", sex, "test", Path("s.vcf.gz"), None, None, None, None, cram)


def test_paternal_line_depends_on_registered_sex(monkeypatch, tmp_path):
    con = lake_con()
    monkeypatch.setattr(h, "sample_sex", lambda _: "female")
    assert h.call_paternal(con, sample("female"), tmp_path)["status"] == "not_applicable"
    monkeypatch.setattr(h, "sample_sex", lambda _: None)
    assert h.call_paternal(con, sample(None), tmp_path)["status"] == "sex_unknown"


def test_no_chromosome_data_is_no_data_never_a_haplogroup(monkeypatch, tmp_path):
    # A genome that covers chr1-22 only (like the GIAB benchmark files).
    con = lake_con(calls=[("S", "chr1", 100, "A", "G", "0/1", "het", 1, False, 30, 50, 0.5, "PASS")],
                   callable_rows=[("S", "chr1", 1, 1000)])  # fmt: skip
    monkeypatch.setattr(h, "sample_sex", lambda _: "male")
    y = h.call_paternal(con, sample("male"), tmp_path)
    mt = h.call_maternal(con, "S", tmp_path)
    assert (y["status"], mt["status"]) == ("no_data", "no_data")
    assert y["haplogroup"] is None and mt["haplogroup"] is None


def test_calls_without_callable_regions_are_no_call(monkeypatch, tmp_path):
    con = lake_con(calls=[("S", "chrM", 100, "A", "G", "1", "hemi", 1, False, 900, 50, 1.0, "PASS"),
                          ("S", "chrY", 100, "A", "G", "1", "hemi", 1, False, 15, 50, 1.0, "PASS")])  # fmt: skip
    monkeypatch.setattr(h, "sample_sex", lambda _: "male")
    assert h.call_maternal(con, "S", tmp_path)["status"] == "no_call"
    assert h.call_paternal(con, sample("male"), tmp_path, "vcf")["status"] == "no_call"
    # callable chrY / chrM but not a single call there: the caller skipped them
    con = lake_con(callable_rows=[("S", "chrY", 1, 50_000), ("S", "chrM", 1, h.MT_LENGTH)])
    row = h.call_paternal(con, sample("male"), tmp_path, "vcf")
    assert row["status"] == "no_call" and "skipped chrY" in row["reasons"][0]
    row = h.call_maternal(con, "S", tmp_path)
    assert row["status"] == "no_call" and "skipped chrM" in row["reasons"][0]


def test_reads_input_checks_the_reference_before_anything_is_read(monkeypatch, tmp_path):
    from genomemo.reads import callable as rc

    con = lake_con()
    monkeypatch.setattr(h, "sample_sex", lambda _: "male")
    ref = {"chr1": (1000, "aa"), "chrY": (500, "bb")}
    monkeypatch.setattr(rc, "reference_checksums", lambda: ref)
    cram = tmp_path / "s.cram"
    # a file with no chrY at all: nothing to read, which is not a haplogroup and not a negative
    monkeypatch.setattr(rc, "alignment_header", lambda _: {"chr1": (1000, "aa")})
    row = h.call_paternal(con, sample("male", cram), tmp_path)
    assert (row["status"], row["input"], row["haplogroup"]) == ("no_data", "reads", None)
    # a file aligned to another reference: marker positions would point at the wrong bases
    monkeypatch.setattr(rc, "alignment_header", lambda _: {"chr1": (1000, "aa"), "chrY": (499, "bb")})
    with pytest.raises(rc.ReferenceMismatch):
        h.call_paternal(con, sample("male", cram), tmp_path)


def test_stored_rows_are_read_back_maternal_first(monkeypatch, tmp_path):
    monkeypatch.setattr(h, "LAKE", tmp_path / "lake")
    con = duckdb.connect()
    assert h.read_rows(con, "S") is None  # no table: never run
    out = h.write_table("S", [h.empty_row("paternal") | {"status": "not_applicable"},
                              h.empty_row("maternal") | {"status": "called", "haplogroup": "R1"}])  # fmt: skip
    con.execute(f"CREATE VIEW haplogroups AS SELECT 'S' AS sample, * FROM '{out}'")
    rows = h.read_rows(con, "S")
    assert [(r["line"], r["status"], r["haplogroup"]) for r in rows] == [
        ("maternal", "called", "R1"), ("paternal", "not_applicable", None)]
    assert "sample" not in rows[0] and rows[0]["reasons"] == []
    assert h.read_rows(con, "other") is None  # a sample with no row was never run


def test_rows_round_trip_through_the_lake(monkeypatch, tmp_path):
    monkeypatch.setattr(h, "LAKE", tmp_path / "lake")
    rows = [h.empty_row("maternal") | {"status": "no_data", "reasons": ["none"]},
            h.empty_row("paternal") | {"status": "called", "haplogroup": "K-X3", "path": ["BT", "K"], "depth": 2,
                                       "quality": 1.0}]  # fmt: skip
    out = h.write_table("S", rows)
    got = duckdb.connect().execute(f"SELECT line, status, haplogroup, path, depth, not_covered FROM '{out}' "
                                   "ORDER BY line").fetchall()  # fmt: skip
    assert got[0][:3] == ("maternal", "no_data", None)
    assert got[1][:5] == ("paternal", "called", "K-X3", ["BT", "K"], 2)
    assert got[1][5] == list(h.NOT_COVERED)
    assert set(h.STATUSES) == {"called", "low_confidence", "no_call", "no_data", "not_applicable", "sex_unknown",
                               "not_run"}


def test_missing_tool_is_not_run_never_a_negative(monkeypatch, tmp_path):
    con = lake_con(calls=[("S", "chrM", 100, "A", "G", "1", "hemi", 1, False, 900, 50, 1.0, "PASS"),
                          ("S", "chrY", 100, "A", "G", "1", "hemi", 1, False, 15, 50, 1.0, "PASS")],
                   callable_rows=[("S", "chrM", 1, h.MT_LENGTH), ("S", "chrY", 1, 50_000)])  # fmt: skip
    monkeypatch.setattr(h, "sample_sex", lambda _: "male")
    monkeypatch.setenv(h.ENV_HAPLOGREP, str(tmp_path / "nowhere.jar"))
    monkeypatch.setenv(h.ENV_YLEAF, str(tmp_path / "nowhere"))
    mt = h.call_maternal(con, "S", tmp_path)
    y = h.call_paternal(con, sample("male"), tmp_path, "vcf")
    assert (mt["status"], y["status"]) == ("not_run", "not_run")
    assert mt["haplogroup"] is None and "not installed" in mt["reasons"][0]


def test_many_gaps_in_the_callable_chrm_suggest_two_sequences(tree):
    holes = [(p, p) for p in range(1000, 1000 + 20 * (h.MT_MAX_GAPS + 1), 20)]
    prof = h.mt_profile([call(100, "A", "G", 1.0)], h.subtract(FULL, holes), REFSEQ)
    assert prof.gaps == h.MT_MAX_GAPS + 1
    row = h.assess_maternal(prof, [hit("R", 0.97, ["100A"])], tree)
    assert row["status"] == "low_confidence" and "gaps" in row["reasons"][0]
    # regions that do not come from the reads (a gVCF: a gap is a place the caller was unsure of): not a sign
    prof.gaps_tell = False
    row = h.assess_maternal(prof, [hit("R", 0.97, ["100A"])], tree)
    assert row["status"] == "called" and not row["reasons"]
    prof = h.mt_profile([call(100, "A", "G", 1.0)], h.subtract(FULL, holes[:3]), REFSEQ)
    assert prof.gaps == 3 and prof.gaps_tell


def test_a_few_split_marker_positions_are_background():
    m = markers_for({"BT": ["D"] * 20, "K": ["D"] * 10, "K-X1": ["D"] * 3, "K-X3": ["D", "D"]})
    row = h.assess_paternal(pred(), m, ytree(), states(covered=100_000, mixed=90), 1000)
    assert row["status"] == "called"  # 0.09%: what single genomes showed
    row = h.assess_paternal(pred(), m, ytree(), states(covered=100_000, mixed=200), 1000)
    assert row["status"] == "low_confidence"
