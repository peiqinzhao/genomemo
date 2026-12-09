"""The wider reference groups (`genomemo ancestry build-groups`): the arithmetic against a brute-force
form, the clustering rules, and one end-to-end build on simulated populations with a known answer.

No real genotype anywhere, and no real group name: the simulated groups are called G0, G1, ... Two of them
are made indistinguishable on purpose, and one is kept out of the reference to check that a group the
reference does not hold is never named.
"""

from __future__ import annotations

import json

import duckdb
import numpy as np
import pyarrow as pa
import pytest
import synthetic_lake
from test_ancestry import _drift, _people, _write_sample

from genomemo import db, tools
from genomemo.ancestry import group_labels, groups, panel
from genomemo.report import build_report, groups_plain

# --- the arithmetic -------------------------------------------------------------------------


def _brute_force_score(gt, g_ref, grp, k, p):
    """score(i, k) written out: twice the mean kinship to the group, less the group's own mean kinship.

    The second term is what makes the score comparable between groups of different spread; both are
    computed over standardised genotypes, as `groups.gram` does.
    """
    w = 1.0 / np.sqrt(2 * p * (1 - p))
    z_i = (gt - 2 * p) * w
    z_k = (g_ref[grp == k] - 2 * p) * w
    m = len(p)
    to_group = float(np.mean([z_i @ z_j / m for z_j in z_k]))
    within = [z_k[a] @ z_k[b] / m for a in range(len(z_k)) for b in range(len(z_k)) if a != b]
    return 2 * to_group - float(np.mean(within))


def test_score_matches_the_brute_force_form_and_leaves_unknown_sites_out():
    rng = np.random.default_rng(11)
    m = 3000
    base = rng.uniform(0.2, 0.8, m)
    freqs = [_drift(rng, base, 0.02) for _ in range(3)]
    g = np.concatenate([_people(rng, f, 12) for f in freqs])
    grp = np.repeat(np.arange(3), 12)
    p = g.sum(axis=0) / (2 * len(g))
    a, b = groups.group_sums(g, p, grp, 3)
    size = np.array([12, 12, 12], dtype=float)
    me = _people(rng, freqs[1], 1)[0]
    s = groups.scores_from_sums(me, p, a, b, size)
    for k in range(3):
        assert _brute_force_score(me, g, grp, k, p) == pytest.approx(s[k], abs=1e-6)
    assert int(np.argmax(s)) == 1  # the group it was drawn from

    # a site whose genotype is unknown is left out, not read as reference: hiding half the sites must
    # not pull the answer towards the reference allele the way filling in 0 would
    hidden = me.astype(np.int8).copy()
    hidden[rng.random(m) < 0.5] = -1
    keep = hidden >= 0
    s_hidden = groups.scores_from_sums(hidden, p, a, b, size)
    s_subset = groups.scores_from_sums(me[keep], p[keep], a[:, keep], b[:, keep], size)
    assert s_hidden == pytest.approx(s_subset, abs=1e-6)
    as_reference = np.where(keep, hidden, 0).astype(np.int8)  # the mistake this project exists to avoid
    assert groups.scores_from_sums(as_reference, p, a, b, size)[1] < s_hidden[1]

    # held out, a reference person is scored by the same rule as a new genome
    loo = groups.loo_scores(groups.gram(g, g, p), grp, 3)
    for i in (0, 20, 30):
        others = np.ones(len(g), bool)
        others[i] = False
        a2, b2 = groups.group_sums(g[others], p, grp[others], 3)
        size2 = np.array([(grp[others] == k).sum() for k in range(3)], dtype=float)
        assert groups.scores_from_sums(g[i], p, a2, b2, size2) == pytest.approx(loo[i], abs=1e-6)

    # several people at once (the known-answer test) is the same arithmetic as one at a time
    rows = np.array([0, 20, 30])
    many = groups.scores_of_people(g, rows, np.arange(m), p, a, b, size, block=700)
    for n, i in enumerate(rows):
        assert many[n] == pytest.approx(groups.scores_from_sums(g[i], p, a, b, size), abs=1e-9)


def test_clustering_merges_only_what_is_confused_and_only_when_it_is_stable():
    # G1 and G2 confuse each other badly; G3's two misplaced people go to two different groups, which
    # is scatter and no reason to merge it with either (1 of 20 is at the rule, not above it)
    c = np.array([[10, 0, 0, 0], [0, 6, 4, 0], [0, 5, 5, 0], [1, 1, 0, 8]])
    assert groups.merge_confused(c, pair_max=0.05) == [[0], [1, 2], [3]]
    assert groups.merge_confused(c, pair_max=0.03) == [[0, 3], [1, 2]]  # a stricter rule merges more
    assert groups.merge_confused(np.diag([9, 9, 9]), pair_max=0.05) == [[0], [1], [2]]
    # one group leaking a fifth of its people into another is merged with it, in one direction too
    leak = np.array([[10, 0, 0], [0, 10, 0], [0, 2, 8]])
    assert groups.merge_confused(leak, pair_max=0.05) == [[0], [1, 2]]

    # the consensus over resampled runs: a pair that merged in most runs stays together, a pair that
    # merged in a minority does not, and merging is transitive
    co = np.array([[1.0, 0.9, 0.1, 0.0], [0.9, 1.0, 0.8, 0.0], [0.1, 0.8, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]])
    assert groups.consensus_clusters(co, threshold=0.5) == [[0, 1, 2], [3]]
    assert groups.consensus_clusters(co * 0.4, threshold=0.5) == [[0], [1], [2], [3]]


def test_a_cluster_is_read_only_when_one_is_clearly_nearest():
    clusters = [[0, 1], [2], [3]]
    s = np.array([0.10, 0.09, 0.02, 0.01])
    assert groups.cluster_scores(s[None, :], clusters)[0].tolist() == [0.10, 0.02, 0.01]
    best, order, margin = groups.read_group(s, clusters, margin_min=0.004)
    assert best == 0 and order.tolist() == [0, 1, 2] and margin == pytest.approx(0.08)
    assert groups.best_group(s, clusters[best]) == 0  # the nearer of the cluster's two groups
    close = np.array([0.10, 0.09, 0.0999, 0.01])  # two clusters within the margin: no reading
    assert groups.read_group(close, clusters, margin_min=0.004)[0] == -1
    assert groups.read_group(close, clusters, margin_min=0.0001)[0] == 0


def test_group_labels_cover_every_group_of_the_two_projects():
    assert group_labels.group_name("CHB")[0] and group_labels.group_name("Han")[1]
    # a cluster is written with the reader's own list separator, its groups in the build's order
    assert group_labels.cluster_name("JPT+Japanese") == "、".join(
        [group_labels.group_name("JPT"), group_labels.group_name("Japanese")]
    )
    assert group_labels.cluster_name("Japanese") == group_labels.group_name("Japanese")
    assert group_labels.group_name("NotAGroup") == "NotAGroup"  # an unknown label is shown as it stands
    assert group_labels.region_name("EAS") and group_labels.project_name("HGDP")


# --- one build and several samples, end to end ------------------------------------------------


def simulate_groups(seed=17, m=4000, n=12):
    """Eight small groups in three regions, like the real dataset's shape (around ten people each).

    G2 and G3 are drawn from the same frequencies, so no method can tell them apart: the build must
    report them as one cluster. G7 is held out of the reference entirely (its people are marked as
    another project's), so a genome of G7 must never be named as G7. One pair of siblings is planted
    in G1, and one group (G6) has too few people to keep.
    """
    rng = np.random.default_rng(seed)
    base = rng.uniform(0.15, 0.85, m)
    region_of = {"G0": "R1", "G1": "R1", "G2": "R1", "G3": "R1", "G4": "R2", "G5": "R2", "G6": "R2", "G7": "R3"}
    r = {k: _drift(rng, base, 0.05) for k in ("R1", "R2", "R3")}
    freqs = {g: _drift(rng, r[reg], 0.02) for g, reg in region_of.items()}
    freqs["G3"] = freqs["G2"]  # the same population under two names
    sizes = {k: n for k in region_of} | {"G6": 3}
    g, pop, region, project = [], [], [], []
    for k, reg in region_of.items():
        g.append(_people(rng, freqs[k], sizes[k]))
        pop += [k] * sizes[k]
        region += [reg] * sizes[k]
        project += ["HGDP"] * sizes[k]
    mother, father = _people(rng, freqs["G1"], 2)
    g.append(np.stack([groups_child(rng, mother, father), groups_child(rng, mother, father)]))
    pop += ["G1", "G1"]
    region += ["R1", "R1"]
    project += ["HGDP", "HGDP"]
    g = np.concatenate(g)
    iid = np.array([f"Q{i:04d}" for i in range(len(pop))])
    people = {
        "pop": np.array(pop), "region": np.array(region), "project": np.array(project),
        "exclusion": ["other_project" if p == "G7" else "" for p in pop],
        "dataset_related_flag": np.zeros(len(pop), bool), "freemix": np.zeros(len(pop)),
    }  # fmt: skip
    t = {
        "idx": np.arange(m, dtype=np.int32), "chrom": np.array(["chr1"] * m, dtype=object),
        "pos": 1000 + 10 * np.arange(m, dtype=np.int32), "ref": np.array(["A"] * m, dtype=object),
        "alt": np.array(["G"] * m, dtype=object),
    }  # fmt: skip
    return {"rng": rng, "g": g, "iid": iid, "people": people, "freqs": freqs, "t": t, "m": m}


def groups_child(rng, mother, father):
    return (rng.binomial(1, mother / 2) + rng.binomial(1, father / 2)).astype(np.int8)


def _site_table(lake, t):
    """The panel the extension reads its sites from (`ancestry_sites`), as `ancestry build` writes it."""
    out = lake / "ancestry_sites"
    out.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.register("sites", pa.table({k: pa.array(v.tolist()) for k, v in t.items()}))
    con.execute(f"COPY (SELECT * FROM sites) TO '{out / 'ancestry_sites.parquet'}' (FORMAT parquet)")
    con.close()


def test_build_and_samples_end_to_end(tmp_path, monkeypatch):
    sim = simulate_groups()
    root = synthetic_lake.use(tmp_path, monkeypatch)
    (root / "lake").mkdir()
    _site_table(root / "lake", sim["t"])
    # 4,000 sites: unrelated people reach a KING kinship of about 0.05 by chance, so the planted
    # first-degree pair is told apart with a cut-off between that noise and 0.25
    monkeypatch.setattr(panel, "RELATIVE_CUTOFF", 0.12)
    monkeypatch.setattr(groups, "MIN_SITES", 500)
    monkeypatch.setattr(groups, "MIN_GROUP", 6)

    group_cols, ref_cols, arrays, validation = groups.reference_tables(
        sim["g"], sim["iid"], sim["people"], sim["t"]["idx"]
    )
    n_rows = groups.write_reference(group_cols, ref_cols, arrays)
    db.record_source(groups.GROUPS_TABLE, "reference", version="simulated", source=None, n_rows=n_rows,
                     details={k: v for k, v in validation.items() if k != "groups"})  # fmt: skip

    # who is in: G7 was another project's, G6 too small, one of the planted siblings a close relative
    assert validation["excluded"] == {"close_relative": 1, "group_too_small": 3, "other_project": 12}
    assert validation["n_groups"] == 6 and n_rows == 6  # G6 and G7 have no row at all
    assert "G6" not in group_cols["group"] and "G7" not in group_cols["group"]
    assert validation["n_reference_people"] == 12 * 6 + 1  # G0 to G5, plus the sibling who stayed

    # the two groups drawn from one set of frequencies are one cluster; nothing else is merged
    clusters = {tuple(sorted(c.split("+"))) for c in set(group_cols["cluster"])}
    assert ("G2", "G3") in clusters and len(clusters) == validation["n_clusters"] == 5
    assert validation["loo_cluster"] > 0.9 and validation["loo_group"] < validation["loo_cluster"]

    # the validation tables stay under data/results, and hold no genotype
    out = groups._save_validation(ref_cols, validation)
    assert (out / "summary.json").exists()
    cols = duckdb.connect().execute(f"SELECT * FROM read_parquet('{out / 'reference_people.parquet'}') LIMIT 1").description
    assert "iid" in [c[0] for c in cols] and not any("gt" == c[0] or "dosage" == c[0] for c in cols)

    rng, t, m = sim["rng"], sim["t"], sim["m"]
    everything = int(t["pos"].max()) + 100
    people = {
        "A1": (_people(rng, sim["freqs"]["G0"], 1)[0], everything),        # a group of its own
        "A2": (_people(rng, sim["freqs"]["G2"], 1)[0], everything),        # the indistinguishable pair
        "A3": (_people(rng, sim["freqs"]["G7"], 1)[0], everything),        # a group not in the reference
        "A4": (_people(rng, sim["freqs"]["G0"], 1)[0], int(t["pos"][int(m * 0.05)])),  # almost nothing assessable
        "A5": (_people(rng, sim["freqs"]["G0"], 1)[0], None),              # no callable regions
    }  # fmt: skip
    con = duckdb.connect()
    for name, (g, end) in people.items():
        _write_sample(con, root / "lake", name, g, t, end)
    con.close()
    (root / "samples.toml").write_text("".join(f'[{k}]\nvcf = "raw/{k}.vcf.gz"\n\n' for k in people))

    out = {k: groups.run_sample(k) for k in people}
    a1, a2, a3, a4, a5 = (out[k] for k in ("A1", "A2", "A3", "A4", "A5"))
    assert a1["status"] == "ok" and a1["cluster"] == "G0" and a1["n_assessed"] == m
    assert a2["status"] == "ok" and sorted(a2["groups_in_cluster"]) == ["G2", "G3"]
    assert len(a2["groups_in_cluster"]) > 1  # never one of the two names on its own

    # a group the reference does not hold cannot be recognised: whatever comes out, it is not "G7",
    # and nothing claims the genome is one of the reference groups beyond the nearest-cluster reading
    assert a3["status"] in ("ok", "unclear")
    assert "G7" not in (a3.get("cluster") or "") and "G7" not in str(a3.get("groups_in_cluster") or [])

    # too few sites and no callable regions are both "cannot tell", with the reason
    assert a4["status"] == "too_few_sites" and a4["n_assessed"] < m and a4["notes"]
    assert a5["status"] == "no_callable" and a5["n_assessed"] == 0 and "callable" in a5["notes"][0]
    assert a5.get("cluster") is None and a4.get("cluster") is None

    # reading it back: the summary behind the API, the report and the tool
    con = db.connect()
    full = groups.summarise(con, "A1")
    assert full["available"] and full["status"] == "ok" and full["cluster"] == "G0"
    assert sum(len(c["groups"]) for c in full["clusters"]) == 6  # every group the reference holds is listed
    assert set(full["clusters"][0]) == {"cluster", "region", "groups", "n_people"}  # no person identifiers
    assert full["validation"]["loo_cluster"] == validation["loo_cluster"]

    plain = groups_plain(full, top_share=0.99)  # one continental group: the cluster may be stated
    assert plain["status"] == "ok" and plain["confidence"] == "fairly"
    assert "G0" in plain["text"] and "HGDP" in plain["text"]
    assert "民族" in plain["limits"] and "认不出来" in plain["limits"]
    for bad in ("你是", "省", "祖籍"):
        assert bad not in plain["text"]
    mixed = groups_plain(full, top_share=0.6)  # a genome that is a mixture at continental level
    assert mixed["confidence"] == "hint" and "混合" in mixed["text"]
    unchecked = groups_plain(full)  # the continental answer is missing: admixture could not be checked
    assert unchecked["confidence"] == "hint" and "无法判断" in unchecked["text"]
    pair = groups_plain(groups.summarise(con, "A2"), top_share=0.99)
    assert pair["status"] == "ok" and "G2" in pair["text"] and "G3" in pair["text"]
    for name in ("A4", "A5"):
        cannot = groups_plain(groups.summarise(con, name))
        assert cannot["status"] == "unknown" and cannot["confidence"] == "unknown"
        assert "无法判断" in cannot["text"] and cannot.get("cluster") is None

    part = build_report(con, "A1")["ancestry"]["groups"]
    assert part["status"] == "ok" and "G0" in part["text"]

    monkeypatch.setenv("GENOMEMO_DATA", str(root))
    tool = tools.call_tool("ancestry", {"sample": "A1"})
    assert tool["groups"]["status"] == "ok" and tool["groups"]["cluster"] == "G0"
    assert "clusters" not in tool["groups"] and tool["groups"]["reference_groups"]["R1"]
    assert any("never say" in n or "Never" in n for n in tool["notes"])
    assert len(tools.to_json(tool)) < tools.MAX_RESULT_CHARS
    assert tools.call_tool("ancestry", {"sample": "A5"})["groups"]["status"] == "no_callable"


def test_the_existing_ancestry_reference_is_left_alone(tmp_path, monkeypatch):
    """The extension writes its own tables: the three tables and the matrix of `ancestry build` are
    byte-identical afterwards, and so is a sample's stored `ancestry` row."""
    from test_ancestry import simulate

    sim = simulate()
    root = synthetic_lake.use(tmp_path, monkeypatch)
    (root / "lake").mkdir()
    monkeypatch.setattr(panel, "RELATIVE_CUTOFF", 0.12)
    site_cols, ref_cols, constants, _ = panel.reference_tables(
        sim["g"], sim["iid"], sim["pop"], sim["sp"], sim["t"]
    )
    panel.write_reference(site_cols, ref_cols, constants)
    before = {p: p.read_bytes() for p in sorted((root / "lake").rglob("*")) if p.is_file()}
    assert {p.parent.name for p in before} >= {"ancestry_sites", "ancestry_ref", "ancestry_model", "_ancestry"}

    gsim = simulate_groups()
    group_cols, gref, arrays, _ = groups.reference_tables(
        gsim["g"], gsim["iid"], gsim["people"], gsim["t"]["idx"]
    )
    groups.write_reference(group_cols, gref, arrays)
    after = {p: p.read_bytes() for p in sorted((root / "lake").rglob("*")) if p.is_file()}
    assert {p: v for p, v in after.items() if p in before} == before
    new = sorted(p.parent.name for p in after if p not in before)
    assert new == sorted(["_ancestry_groups", groups.GROUPS_TABLE, groups.REF_TABLE])


def test_without_the_extension_nothing_is_said(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path), monkeypatch)
    assert not groups.reference_ready()
    with pytest.raises(groups.ReferenceMissing, match="ancestry build-groups"):
        groups.run_sample("S1")
    assert not (root / "lake" / groups.MATCH_TABLE).exists()
    con = db.connect()
    assert groups.summarise(con, "S1") == {"sample": "S1", "available": False, "reason": "reference_missing"}
    plain = groups_plain(groups.summarise(con, "S1"))
    assert plain["status"] == "not_run" and "build-groups" in plain["command"]
    part = build_report(con, "S1")["ancestry"]["groups"]
    assert part["status"] == "not_run"
    monkeypatch.setenv("GENOMEMO_DATA", str(root))
    tool = tools.call_tool("ancestry", {"sample": "S1"})
    assert tool["groups"]["available"] is False and "build-groups" in tool["groups"]["reason"]
    assert "not a result" in tool["groups"]["reason"]


def test_fst_is_zero_between_halves_of_one_population_and_positive_between_two():
    """The batch-effect check's own measure, on simulated data: it must not see a difference that
    is not there, and must see one that is."""
    rng = np.random.default_rng(23)
    m = 20_000
    p = rng.uniform(0.15, 0.85, m)
    a, b = _people(rng, p, 40), _people(rng, p, 40)
    far = _people(rng, _drift(rng, p, 0.01), 40)
    same, drifted = groups.hudson_fst(a, b), groups.hudson_fst(a, far)
    assert abs(same) < 0.002  # two halves of one population: zero within the noise
    assert drifted > 0.003 and drifted > 10 * abs(same)  # a real difference, well clear of that noise


def test_the_known_answer_test_places_people_who_built_nothing(monkeypatch):
    """The test with no leak: the reference is rebuilt from one project's people only and the other project's
    people are placed in it. A population with a namesake has a known answer; one without is never recognised."""
    sim = simulate_groups()
    rng = sim["rng"]
    extra = np.concatenate([_people(rng, sim["freqs"]["G0"], 10), _people(rng, sim["freqs"]["G7"], 10)])
    g = np.concatenate([sim["g"], extra])
    iid = np.array([*sim["iid"], *[f"K{i:04d}" for i in range(20)]])
    people = {
        "pop": np.array([*sim["people"]["pop"], *["K0"] * 10, *["KX"] * 10]),
        "region": np.array([*sim["people"]["region"], *["R1"] * 10, *["R3"] * 10]),
        "project": np.array([*sim["people"]["project"], *["1000 Genomes"] * 20]),
        "exclusion": [*sim["people"]["exclusion"], *[""] * 20],
        "dataset_related_flag": np.zeros(len(iid), bool), "freemix": np.zeros(len(iid)),
    }  # fmt: skip
    monkeypatch.setattr(panel, "RELATIVE_CUTOFF", 0.12)
    monkeypatch.setattr(groups, "SAME_NAME", {"K0": "G0"})
    monkeypatch.setattr(groups, "ABSENT_EXAMPLE", "KX")
    monkeypatch.setattr(groups, "NEIGHBOURS", ("G0", "G1"))
    out = groups.known_answer(g, iid, people, sim["t"]["idx"])

    # the reference is the first project's people alone: the 20 others are tested and are in no group
    assert out["n_tested"] == 20 and out["reference"]["groups"] == 6 and out["reference"]["people"] == 12 * 6 + 1
    assert set(out["by_population"]) == {"K0", "KX"}
    same = out["same_name"]["K0"]
    assert same["cluster"] == "G0" and same["n"] == 10
    assert same["named_right"] + same["named_wrong"] + same["unclear"] == 10
    assert same["named_right"] >= 8 and same["named_wrong"] == 0
    assert out["same_name_total"] == {k: same[k] for k in ("n", "named_right", "named_wrong", "unclear")}
    # the population the reference does not hold: whatever its people were given, it is not their own group
    absent = out["absent"]
    assert absent["population"] == "KX" and absent["n"] == 10
    assert not any("KX" in k or "G7" in k for k in out["by_population"]["KX"])

    # the same population under two projects' names does not differ; two neighbouring groups do
    in_ref = np.array([e == "" for e in people["exclusion"]])
    fst = groups.same_name_fst(g, people["pop"], in_ref, np.arange(sim["m"]))
    assert abs(fst["same_name"]["K0|G0"]) < 0.01 < fst["neighbours"]["G0|G1"]
    assert fst["random_halves"][0] <= fst["random_halves"][1] < fst["neighbours"]["G0|G1"]


def test_the_sources_row_carries_the_validation_numbers(tmp_path, monkeypatch):
    sim = simulate_groups()
    root = synthetic_lake.use(tmp_path, monkeypatch)
    (root / "lake").mkdir()
    monkeypatch.setattr(panel, "RELATIVE_CUTOFF", 0.12)
    group_cols, ref_cols, arrays, validation = groups.reference_tables(
        sim["g"], sim["iid"], sim["people"], sim["t"]["idx"]
    )
    n_rows = groups.write_reference(group_cols, ref_cols, arrays)
    db.record_source(groups.GROUPS_TABLE, "reference", version="simulated", source=None, n_rows=n_rows,
                     details={k: v for k, v in validation.items() if k != "groups"})  # fmt: skip
    details = json.loads(
        db.connect().execute("SELECT details FROM sources WHERE name = ?", [groups.GROUPS_TABLE]).fetchone()[0]
    )
    for key in ("loo_cluster", "loo_group", "loo_cluster_named", "share_unclear", "n_reference_people",
                "n_groups", "n_clusters", "loo_by_region", "excluded", "margin_min"):  # fmt: skip
        assert details.get(key) is not None, key
