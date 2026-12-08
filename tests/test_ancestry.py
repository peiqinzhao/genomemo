"""Ancestry: the arithmetic on simulated populations with a known answer, the PLINK decoder, and
the rule that a site counts only when its genotype is known. No real genotype anywhere."""

from __future__ import annotations

import json
import os

import duckdb
import numpy as np
import pyarrow as pa
import pytest
import synthetic_lake

from genomemo import db, tools
from genomemo.ancestry import model, panel, run
from genomemo.ancestry.panel import EAS_POPS, SUPERPOPS
from genomemo.genotype import Site, genotype_sites, genotype_sites_from
from genomemo.report import ancestry_plain, build_report

# --- simulated populations ------------------------------------------------------------------


def _drift(rng, p, fst):
    """Balding-Nichols: frequencies of a population that drifted from `p` by `fst`."""
    return np.clip(rng.beta(p * (1 - fst) / fst, (1 - p) * (1 - fst) / fst), 0.02, 0.98)


def _people(rng, p, n):
    return rng.binomial(2, p, size=(n, len(p))).astype(np.int8)


def _child(rng, mother, father):
    """A child of two genomes: at every site one allele from each parent (the sites are unlinked here)."""
    return (rng.binomial(1, mother / 2) + rng.binomial(1, father / 2)).astype(np.int8)


def simulate(seed=3, m=4000, n=30):
    """Five continental groups; inside the East Asian one, five populations along one cline.

    The cline is several times steeper than the real one: with a few thousand sites and thirty
    people per group, that is what keeps the simulated groups as separable as the real ones are
    with a quarter of a million sites. Two pairs of first-degree relatives are added at the end, as the
    1000 Genomes "founders" hold some: two siblings among the CHS (P0270, P0271) and a parent and child among
    the EUR1 (P0272, P0273); neither pair is in any pedigree.
    """
    rng = np.random.default_rng(seed)
    base = rng.uniform(0.15, 0.85, m)
    sup = {k: _drift(rng, base, 0.12) for k in SUPERPOPS}
    step = rng.normal(0, 0.09, m) * np.sqrt(sup["EAS"] * (1 - sup["EAS"]))  # one unit along the cline

    def at(position, own_drift=0.0):
        p = np.clip(sup["EAS"] + position * step, 0.02, 0.98)
        return _drift(rng, p, own_drift) if own_drift else p

    eas = {"CHB": at(1), "CHS": at(-1), "JPT": at(1, 0.006), "KHV": at(-2.5, 0.004), "CDX": at(-3, 0.006)}
    wbbc_true = {"north": at(1), "central": at(0.4), "south": at(-1), "lingnan": at(-2)}
    an = {"north": 448, "central": 100, "south": 8070, "lingnan": 126}
    g, pop, sp = [], [], []
    for k in SUPERPOPS:
        if k != "EAS":
            g.append(_people(rng, sup[k], n)), pop.extend([k + "1"] * n), sp.extend([k] * n)
    for k in EAS_POPS:
        g.append(_people(rng, eas[k], n)), pop.extend([k] * n), sp.extend(["EAS"] * n)
    mother, father = _people(rng, eas["CHS"], 2)
    g.append(np.stack([_child(rng, mother, father), _child(rng, mother, father)])), pop.extend(["CHS"] * 2)
    parent, other = _people(rng, sup["EUR"], 2)
    g.append(np.stack([parent, _child(rng, parent, other)])), pop.extend(["EUR1"] * 2)
    sp.extend(["EAS", "EAS", "EUR", "EUR"])
    g = np.concatenate(g)
    t = {
        "idx": np.arange(m, dtype=np.int32), "chrom": np.array(["chr1"] * m, dtype=object),
        "pos": 1000 + 10 * np.arange(m, dtype=np.int32), "ref": np.array(["A"] * m, dtype=object),
        "alt": np.array(["G"] * m, dtype=object), "rsid": np.array([None] * m, dtype=object),
        "af_wbbc": wbbc_true["south"],
    }  # fmt: skip
    for k, p in wbbc_true.items():
        t[f"af_{k}"] = rng.binomial(an[k], p) / an[k]  # what a frequency file would report
        t[f"an_{k}"] = np.full(m, an[k], dtype=np.int64)
    iid = np.array([f"P{i:04d}" for i in range(len(pop))])
    return {"rng": rng, "g": g, "iid": iid, "pop": np.array(pop), "sp": np.array(sp), "t": t,
            "sup": sup, "eas": eas, "wbbc_true": wbbc_true, "an": an, "m": m}  # fmt: skip


@pytest.fixture(scope="module")
def sim():
    return simulate()


# --- model ----------------------------------------------------------------------------------


def test_mixture_recovers_known_proportions():
    rng = np.random.default_rng(1)
    m = 20_000
    freqs = np.stack([_drift(rng, rng.uniform(0.15, 0.85, m), 0.1) for _ in range(3)])
    truth = np.array([0.6, 0.4, 0.0])
    g = rng.binomial(2, truth @ freqs).astype(np.int8)
    q, _ = model.mixture(g, freqs)
    assert np.abs(q - truth).max() < 0.04
    assert q.sum() == pytest.approx(1.0)


def test_unknown_sites_are_left_out_not_read_as_reference():
    rng = np.random.default_rng(2)
    m = 20_000
    freqs = np.stack([_drift(rng, rng.uniform(0.15, 0.85, m), 0.1) for _ in range(3)])
    truth = np.array([0.0, 1.0, 0.0])
    g = rng.binomial(2, truth @ freqs).astype(np.int8)
    hidden = g.copy()
    hidden[rng.random(m) < 0.4] = -1
    q, _ = model.mixture(hidden, freqs)
    assert q[1] > 0.95
    as_reference = np.where(hidden < 0, 0, hidden).astype(np.int8)  # the mistake this project exists to avoid
    q_wrong, _ = model.mixture(as_reference, freqs)
    assert q_wrong[1] < q[1] - 0.05
    assert int(np.argmax(model.log_likelihoods(hidden, freqs))) == 1
    w, c = model.cline_weights(freqs[0], freqs[1])
    known = hidden >= 0
    assert model.cline_score(hidden, w, c) == pytest.approx(model.cline_score(g[known], w[known], c[known]))


def test_cline_marks_are_corrected_for_noise_in_the_frequencies_that_define_them():
    rng = np.random.default_rng(4)
    m = 20_000
    mid = rng.uniform(0.15, 0.85, m)
    step = rng.normal(0, 0.03, m) * np.sqrt(mid * (1 - mid))
    truth = {"north": np.clip(mid + step, 0.02, 0.98), "south": np.clip(mid - step, 0.02, 0.98)}
    an = {"north": 448, "south": 8070}
    seen = {k: rng.binomial(an[k], p) / an[k] for k, p in truth.items()}
    w, c = model.cline_weights(seen["north"], seen["south"])
    naive = {k: model.cline_expected(seen[k], w, c) for k in seen}
    marks = model.cline_marks(seen, w, c, an["north"], an["south"])
    people = {k: np.mean([model.cline_score(row, w, c) for row in _people(rng, truth[k], 150)]) for k in truth}
    gap = people["north"] - people["south"]
    assert gap > 0
    for k in truth:  # the corrected mark is where new people from that group really score
        assert abs(marks[k] - people[k]) < 0.1 * gap
    assert naive["north"] - people["north"] > 0.25 * gap  # the uncorrected one overshoots


def test_cline_zone():
    marks = {"north": 1.0, "central": 0.5, "south": -1.0, "lingnan": -2.0}
    order = ["north", "central", "south", "lingnan"]
    assert model.cline_zone(1.4, marks, order) == ("north", pytest.approx(1.2))
    assert model.cline_zone(-0.9, marks, order)[0] == "south"
    assert model.cline_zone(-0.2, marks, order)[0] == "central"
    assert model.cline_zone(-2.3, marks, order)[0] == "lingnan"
    assert model.cline_zone(-2.6, marks, order)[0] == "beyond_lingnan"
    assert model.cline_zone(-1.0, marks, order)[1] == pytest.approx(0.0)


def test_leave_one_out_scores_are_less_spread_than_in_sample_scores():
    rng = np.random.default_rng(5)
    m, n = 3000, 40
    base = rng.uniform(0.15, 0.85, m)
    g = np.concatenate([_people(rng, _drift(rng, base, 0.01), n) for _ in range(2)])
    p = g.mean(axis=0) / 2
    z = model.standardise(g, p)
    k = model.gram(z)
    vecs, vals = model.pca_from_gram(k, 1)
    inside = (vecs * np.sqrt(vals))[:, 0]
    loo = model.leave_one_out_scores(k, 1)[:, 0]
    slope = np.polyfit(inside, loo, 1)[0]
    assert 0.2 < slope < 0.95  # a person projected as new sits closer to the centre
    assert np.sign(loo[:n].mean()) == np.sign(inside[:n].mean())
    assert np.sign(loo[:n].mean()) != np.sign(loo[n:].mean())  # and the two groups still separate


# --- close relatives among the reference people ------------------------------------------------


def test_king_robust_recovers_the_degree_of_relationship():
    rng = np.random.default_rng(7)
    m = 20_000
    p = rng.uniform(0.1, 0.9, m)
    a, b, c, d = _people(rng, p, 4)
    s1, s2 = _child(rng, a, b), _child(rng, a, b)
    grandchild, cousin = _child(rng, s1, c), _child(rng, s2, d)
    stranger = _people(rng, _drift(rng, p, 0.1), 1)[0]  # another population
    g = np.stack([a, b, s1, s2, grandchild, cousin, c, stranger])
    kin = model.king_robust(g, block=3000)
    expected = {(0, 2): 0.25, (2, 3): 0.25, (0, 4): 0.125, (4, 5): 0.0625, (0, 1): 0.0, (1, 6): 0.0}
    for (i, j), e in expected.items():  # parent-child, siblings, grandparent, first cousins, unrelated
        assert kin[i, j] == pytest.approx(e, abs=0.02)
    assert [model.king_degree(kin[i, j]) for i, j in expected] == ["first", "first", "second", "third", None, None]
    assert kin[0, 7] < -0.02  # between populations KING-robust falls below zero instead of rising
    assert np.allclose(kin, kin.T) and np.all(np.diag(kin) == 0.5)
    het = (g == 1).sum(axis=1)
    for i, j in ((0, 2), (4, 5), (0, 7)):  # the usual counting form, with the smaller heterozygosity
        hethet = int(((g[i] == 1) & (g[j] == 1)).sum())
        ibs0 = int((((g[i] == 0) & (g[j] == 2)) | ((g[i] == 2) & (g[j] == 0))).sum())
        low = min(het[i], het[j])
        assert kin[i, j] == pytest.approx((hethet - 2 * ibs0) / (2 * low) + 0.5 - (het[i] + het[j]) / (4 * low), abs=1e-12)
    with pytest.raises(ValueError, match="complete"):
        model.king_robust(np.array([[0, -1], [1, 1]], dtype=np.int8))


def test_prune_relatives_takes_one_of_each_close_pair_and_nobody_else():
    ids = np.array(["P5", "P1", "P3", "P2", "P4", "P6", "P7", "P8", "P9", "Q1"])
    kin = np.zeros((len(ids), len(ids)))

    def related(x, y, phi):
        i, j = list(ids).index(x), list(ids).index(y)
        kin[i, j] = kin[j, i] = phi

    related("P1", "P2", 0.25)  # a pair: the id that sorts last leaves
    related("P3", "P4", 0.06), related("P4", "P5", 0.06)  # a chain: the middle one leaves, both ends stay
    related("P7", "P8", 0.25), related("P8", "P9", 0.25), related("P7", "P9", 0.25)  # three siblings: one stays
    related("P6", "Q1", 0.04)  # below third degree: both stay
    keep = model.prune_relatives(kin, ids, 0.0442)
    assert set(ids[~keep]) == {"P2", "P4", "P8", "P9"}
    # who leaves follows from the relationships and the ids, not from the order of the input
    for seed in range(5):
        perm = np.random.default_rng(seed).permutation(len(ids))
        assert set(ids[perm][~model.prune_relatives(kin[np.ix_(perm, perm)], ids[perm], 0.0442)]) == set(ids[~keep])
    # a second-degree cut-off keeps the third-degree chain whole
    assert set(ids[~model.prune_relatives(kin, ids, 0.0884)]) == {"P2", "P8", "P9"}
    assert model.prune_relatives(np.zeros((3, 3)), np.array(["a", "b", "c"]), 0.0442).all()


def test_find_relatives_takes_out_the_planted_relatives_only():
    rng = np.random.default_rng(8)
    m, n = 20_000, 40
    base = rng.uniform(0.1, 0.9, m)
    pa_, pb_ = _drift(rng, base, 0.02), _drift(rng, base, 0.1)
    mother, father, x, y = _people(rng, pa_, 4)
    s3, s4 = _child(rng, mother, father), _child(rng, mother, father)  # two siblings, not in the set
    family = np.stack([_child(rng, mother, father), _child(rng, mother, father), _child(rng, s3, x), _child(rng, s4, y)])
    g = np.concatenate([_people(rng, pa_, n), family, _people(rng, pb_, n)])
    iid = np.array([f"S{i:03d}" for i in range(len(g))])
    pop = np.array(["CHS"] * (n + 4) + ["GBR"] * n)
    sp = np.array(["EAS"] * (n + 4) + ["EUR"] * n)
    # S040 and S041 are siblings (first degree), S042 and S043 first cousins (third degree); the cousins are
    # nephew or niece of the siblings, but on the 20,000 unlinked sites here that is second degree: all four
    # are related, and one person is left of the family
    rel = panel.find_relatives(g, iid, pop, sp, 0.0442)
    kept = rel["keep"]
    assert set(iid[~kept]) == {"S041", "S042", "S043"}
    assert kept[:n].all() and kept[n + 4 :].all()  # unrelated people all stay
    left = np.flatnonzero(kept & (sp == "EAS"))
    kin = model.king_robust(g[left])
    np.fill_diagonal(kin, 0)
    assert kin.max() <= 0.0442  # no close pair is left
    s = rel["summary"]
    assert s["n_founders"] == len(g) and s["n_removed"] == 3 and s["n_pairs"] == 6
    assert s["cutoff_degree"] == "third degree or closer"
    assert panel.find_relatives(g, iid, pop, sp, 0.0884)["summary"]["cutoff_degree"] == "second degree or closer"
    assert s["pairs_by_group"] == {"EAS": {"first": 1, "second": 4, "third": 1}}
    assert s["removed_by_population"] == {"CHS": 3, "GBR": 0} and s["reference_by_population"] == {"CHS": n + 1, "GBR": n}
    assert sorted(rel["relatives"][n + 1]) == ["S040", "S042", "S043"]
    assert rel["closest_degree"][n] == "first" and rel["closest_degree"][0] is None and rel["kinship_max"][0] < 0.0442
    # deterministic, and the same people leave whatever the order of the input
    perm = rng.permutation(len(g))
    again = panel.find_relatives(g[perm], iid[perm], pop[perm], sp[perm], 0.0442)
    assert set(iid[perm][~again["keep"]]) == {"S041", "S042", "S043"}


# --- PLINK .bed decoding --------------------------------------------------------------------


def test_read_bed_decodes_alt_dosage(tmp_path):
    prefix = tmp_path / "x"
    prefix.with_suffix(".fam").write_text("".join(f"0 S{i} 0 0 0 -9\n" for i in range(5)))
    # variant 0: dosages 2, 1, 0, missing, 2 -> codes 00, 10, 11, 01 | 00 ; variant 1: all reference
    prefix.with_suffix(".bed").write_bytes(bytes([0x6C, 0x1B, 0x01, 0b01111000, 0b00000000, 0xFF, 0xFF]))
    g = panel.read_bed(prefix, np.array([0, 1]), np.arange(5))
    assert g.T.tolist() == [[2, 1, 0, -1, 2], [0, 0, 0, 0, 0]]
    assert panel.read_bed(prefix, np.array([1, 0]), np.array([4, 1])).tolist() == [[0, 2], [0, 1]]
    prefix.with_suffix(".bed").write_bytes(b"\x00\x00\x00\x00")
    with pytest.raises(ValueError):
        panel.read_bed(prefix, np.array([0]), np.arange(5))


# --- which sites count ----------------------------------------------------------------------

SITES = [("chr1", 100, "A", "G"), ("chr1", 200, "C", "T"), ("chr1", 300, "G", "A"),
         ("chr1", 400, "T", "C"), ("chr1", 5000, "A", "T"), ("chr1", 6000, "G", "C")]  # fmt: skip


def _site_table(lake):
    d = lake / "ancestry_sites"
    d.mkdir()
    values = ", ".join(f"({i}, '{c}', {p}, '{r}', '{a}')" for i, (c, p, r, a) in enumerate(SITES))
    duckdb.connect().execute(
        f"COPY (SELECT * FROM (VALUES {values}) t(idx, chrom, pos, ref, alt)) TO '{d / 'part.parquet'}' (FORMAT parquet)"
    )


def test_a_site_counts_only_when_its_genotype_is_known(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path), monkeypatch)
    _site_table(root / "lake")
    con = db.connect()
    # het, hom, low-quality het, no record at a callable site, carried outside the callable regions,
    # no record outside the callable regions
    assert run.panel_genotypes(con, "S1", len(SITES)).tolist() == [1, 2, -1, 0, -1, -1]
    one_by_one = genotype_sites(con, "S1", [Site(*s) for s in SITES])
    in_bulk = genotype_sites_from(con, "S1", "SELECT idx, NULL, chrom, pos, ref, alt FROM ancestry_sites")
    assert [(r["status"], r["confident"], r["dosage"]) for r in in_bulk] == [
        (r["status"], r["confident"], r["dosage"]) for r in one_by_one
    ]


# --- reference build and one sample, end to end on simulated people ---------------------------


def _write_sample(con, lake, sample, g, t, callable_end):
    carried = np.flatnonzero(g > 0)
    calls = pa.table({
        "chrom": t["chrom"][carried].tolist(), "pos": t["pos"][carried], "ref": t["ref"][carried].tolist(),
        "alt": t["alt"][carried].tolist(), "gt": ["0/1" if d == 1 else "1/1" for d in g[carried]],
        "zygosity": ["het" if d == 1 else "hom" for d in g[carried]], "dosage": g[carried],
        "phased": [False] * len(carried), "dp": [30] * len(carried), "gq": [99] * len(carried),
        "vaf": [0.5 if d == 1 else 1.0 for d in g[carried]], "filter": ["PASS"] * len(carried),
    })  # fmt: skip
    con.register("calls_new", calls)
    out = lake / "calls" / f"sample={sample}"
    out.mkdir(parents=True)
    con.execute(f"COPY (SELECT * FROM calls_new) TO '{out / 'part.parquet'}' (FORMAT parquet)")
    con.unregister("calls_new")
    if callable_end:
        out = lake / "callable" / f"sample={sample}"
        out.mkdir(parents=True)
        con.execute(f"COPY (SELECT 'chr1' AS chrom, 1 AS start_pos, {callable_end} AS end_pos) TO '{out / 'part.parquet'}' (FORMAT parquet)")


def test_reference_build_and_samples_end_to_end(tmp_path, monkeypatch, sim):
    root = synthetic_lake.use(tmp_path, monkeypatch)
    (root / "lake").mkdir()
    monkeypatch.setattr(run, "MIN_SITES", 500)
    # 4,000 sites: unrelated people reach a KING kinship of about 0.05 by chance (on the real panel, 0.02), so the
    # planted first-degree pairs are told apart with a cut-off between that noise and 0.25
    monkeypatch.setattr(panel, "RELATIVE_CUTOFF", 0.12)
    site_cols, ref_cols, constants, validation = panel.reference_tables(sim["g"], sim["iid"], sim["pop"], sim["sp"], sim["t"])
    n_rows = panel.write_reference(site_cols, ref_cols, constants)
    db.record_source("ancestry_ref", "reference", version="simulated", source=None, n_rows=n_rows, details=validation)

    # one of each planted pair left (the id that sorts last), every other founder stayed
    rel = validation["relatives"]
    assert rel["pairs_by_group"] == {"EAS": {"first": 1}, "EUR": {"first": 1}} and rel["n_removed"] == 2
    assert rel["removed_by_population"]["CHS"] == 1 and rel["removed_by_population"]["EUR1"] == 1
    assert validation["n_founders"] == 274 and validation["n_reference_all_groups"] == 272
    assert validation["n_reference_people"] == 151 == len(ref_cols["iid"]) and "P0271" not in set(ref_cols["iid"])
    assert [r["iid"] for r in ref_cols["excluded"]] == ["P0271"] and ref_cols["excluded"][0]["relatives"] == ["P0270"]
    stored = duckdb.connect().execute(
        f"SELECT count(*), count(*) FILTER (in_reference), max(ref_order), "
        f"any_value(exclusion) FILTER (NOT in_reference), any_value(pc1) FILTER (NOT in_reference) "
        f"FROM read_parquet('{root / 'lake' / 'ancestry_ref' / '*.parquet'}')"
    ).fetchone()
    assert stored == (n_rows, 151, 150, "close_relative", None) and n_rows == 152
    with np.load(panel.matrix_path()) as z:
        assert z["gt"].shape[0] == 151 and "P0271" not in set(z["iid"].tolist())

    # the build's own checks, on populations whose truth is known
    assert validation["nearest_pop_correct"]["JPT"] > 0.8 and validation["nearest_pop_correct"]["CDX"] > 0.8
    assert validation["own_continent_share"]["EAS"]["median"] > 0.9
    assert validation["cline_by_population"]["CHB"]["median"] > validation["cline_by_population"]["CHS"]["median"]
    assert validation["cline_by_population"]["CHS"]["median"] > validation["cline_by_population"]["CDX"]["median"]
    marks = validation["cline_marks"]
    assert marks["north"] > marks["central"] > marks["south"] > marks["lingnan"]

    rng, t, m = sim["rng"], sim["t"], sim["m"]
    everything = int(t["pos"].max()) + 100
    people = {
        "A1": (_people(rng, sim["eas"]["CHS"], 1)[0], everything),          # southern, fully assessable
        "A2": (_people(rng, sim["eas"]["CHB"], 1)[0], everything),          # northern
        "A3": (_people(rng, sim["eas"]["CHS"], 1)[0], int(t["pos"][int(m * 0.6)])),  # southern, 40% not callable
        "B1": (_people(rng, sim["sup"]["EUR"], 1)[0], everything),          # not East Asian
        "C1": (_people(rng, sim["eas"]["CHS"], 1)[0], None),                # no callable regions at all
    }  # fmt: skip
    con = duckdb.connect()
    for name, (g, end) in people.items():
        _write_sample(con, root / "lake", name, g, t, end)
    (root / "samples.toml").write_text("".join(f'[{k}]\nvcf = "raw/{k}.vcf.gz"\n\n' for k in people))

    out = {k: run.run_sample(k) for k in people}
    a1, a2, a3, b1, c1 = (out[k] for k in ("A1", "A2", "A3", "B1", "C1"))
    assert a1["status"] == "ok" and a1["n_assessed"] == m
    assert a1["share_eas"] > 0.9 and a1["top_group"] == "EAS"
    assert sum(a1[f"share_{k.lower()}"] for k in SUPERPOPS) == pytest.approx(1.0)
    assert a1["nearest_pop"] == "CHS" and a2["nearest_pop"] == "CHB"
    assert a2["cline_score"] > a1["cline_score"]
    assert a2["cline_zone"] in ("north", "central") and a1["cline_zone"] in ("south", "lingnan")
    assert set(json.loads(a1["pop_loglik"])) == set(EAS_POPS)

    # fewer assessable sites: fewer sites counted, same conclusion, marks recomputed on those sites
    assert a3["status"] == "ok" and a3["n_assessed"] < 0.65 * m
    assert a3["nearest_pop"] == "CHS" and a3["cline_zone"] in ("south", "lingnan")
    assert a3["mark_north"] != a1["mark_north"]

    # a genome that is not East Asian gets the continental answer and nothing finer
    assert b1["top_group"] == "EUR" and b1["share_eur"] > 0.7  # 500 sites and 30 people per group: coarse
    assert b1.get("nearest_pop") is None and b1.get("cline_score") is None and b1["notes"]

    # no callable regions: no estimate at all, and the reason is given
    assert c1["status"] == "no_callable" and c1["n_assessed"] == 0
    assert c1.get("share_eas") is None and "callable" in c1["notes"][0]

    row = db.connect().execute("SELECT status, len(ref_cline), cline_zone FROM ancestry WHERE sample = 'A1'").fetchone()
    assert row[0] == "ok" and row[1] == len(ref_cols["iid"]) and row[2] == a1["cline_zone"]

    # reading it back: the summary behind the API, the tool and the report
    con = db.connect()
    full = run.summarise(con, "A1", points=True)
    assert full["available"] and full["status"] == "ok"
    assert len(full["reference_points"]) == len(ref_cols["iid"])
    assert set(full["reference_points"][0]) == {"population", "pc1", "pc2", "cline"}  # no person identifiers
    assert full["validation"]["relatives"]["removed"]["CHS"] == 1 and full["validation"]["n_reference_people"] == 151
    assert full["continental"]["reference_like_you"]["population"] == a1["nearest_pop"]
    assert set(full["han_cline"]["reference"]) == set(EAS_POPS)
    assert full["han_cline"].get("between") or full["han_cline"].get("at_or_beyond")
    other = run.summarise(con, "B1")
    assert "east_asia" not in other and "han_cline" not in other and other["continental"]["top_group"] == "EUR"
    refused = run.summarise(con, "C1")
    assert refused["status"] == "no_callable" and "continental" not in refused

    plain = ancestry_plain(full)
    assert [line["id"] for line in plain["lines"]] == ["continental", "east_asia", "han_cline"]
    assert plain["lines"][0]["confidence"] in ("solid", "fairly") and "东亚" in plain["lines"][0]["text"]
    assert plain["lines"][1]["confidence"] == "fairly" and "南方汉族" in plain["lines"][1]["text"]
    assert "省份" in plain["limits"]
    not_asian = ancestry_plain(other)
    assert [line["id"] for line in not_asian["lines"]] == ["continental", "east_asia"]
    assert "欧洲" in not_asian["lines"][0]["text"] and not_asian["lines"][1]["confidence"] == "unknown"
    cannot = ancestry_plain(refused)
    assert cannot["status"] == "unknown" and "无法判断" in cannot["text"] and not cannot["lines"]

    monkeypatch.setenv("GENOMEMO_DATA", str(root))
    tool = tools.call_tool("ancestry", {"sample": "A1"})
    assert tool["available"] and "reference_points" not in tool
    assert any("province" in n for n in tool["notes"]) and tool["east_asia"]["nearest_pop"] == "CHS"
    assert len(tools.to_json(tool)) < tools.MAX_RESULT_CHARS
    assert tools.call_tool("ancestry", {"sample": "C1"})["status"] == "no_callable"

    monkeypatch.setattr(run, "MIN_SITES", 10 * m)
    few = run.run_sample("A1")
    assert few["status"] == "too_few_sites"
    assert "太少" in ancestry_plain(run.summarise(db.connect(), "A1"))["text"]

    # a reference written before relatives were taken out is refused, with the command that rebuilds it
    old = root / "lake" / "ancestry_ref" / "ancestry_ref.parquet"
    duckdb.connect().execute(f"COPY (SELECT * EXCLUDE (in_reference) FROM read_parquet('{old}')) TO '{old}.tmp' (FORMAT parquet)")
    os.replace(f"{old}.tmp", old)
    with pytest.raises(run.ReferenceMissing, match="earlier version"):
        run.run_sample("A1")
    assert run.summarise(db.connect(), "A1") == {"sample": "A1", "available": False, "reason": "reference_missing"}


def test_run_without_a_reference_says_what_to_do(tmp_path, monkeypatch):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path), monkeypatch)
    assert not run.reference_ready()
    with pytest.raises(run.ReferenceMissing, match="genomemo ancestry build"):
        run.run_sample("S1")
    assert not (root / "lake" / "ancestry").exists()
    # "not run" is said as such everywhere, never as an empty result
    con = db.connect()
    assert run.summarise(con, "S1") == {"sample": "S1", "available": False, "reason": "reference_missing"}
    part = build_report(con, "S1")["ancestry"]
    assert part["status"] == "not_run" and "genomemo ancestry build" in part["command"]
    tool = tools.call_tool("ancestry", {"sample": "S1"})
    assert tool["available"] is False and "genomemo ancestry build" in tool["reason"]


def _summary(**over):
    base = {
        "sample": "X", "available": True, "status": "ok", "n_panel": 1000, "n_assessed": 900,
        "validation": {"nearest_pop_correct": {"CHB": 0.7, "CHS": 0.9}},
        "continental": {"shares": {"AFR": 0.0, "AMR": 0.0, "EAS": 0.998, "EUR": 0.001, "SAS": 0.001}, "top_group": "EAS",
                        "reference_like_you": {"population": "CHS", "median": 0.99, "p05": 0.98, "p95": 0.997}},
        "east_asia": {"nearest_pop": "CHS", "second_pop": "CHB"},
        "han_cline": {"between": ["south", "lingnan"], "nearer": "south", "zone": "south"},
    }  # fmt: skip
    return base | over


def test_plain_wording_follows_the_evidence():
    lines = {line["id"]: line for line in ancestry_plain(_summary())["lines"]}
    assert lines["continental"]["confidence"] == "solid" and "99.8%" in lines["continental"]["text"]
    assert "98% 到 99.7%" in lines["continental"]["text"]  # the few tenths left over are the method's noise
    assert lines["east_asia"]["confidence"] == "fairly"
    assert "“南方”和“岭南”" in lines["han_cline"]["text"] and "更靠近“南方”" in lines["han_cline"]["text"]
    assert lines["han_cline"]["confidence"] == "fairly" and "不是籍贯" in lines["han_cline"]["text"]

    mixed = _summary(continental={"shares": {"AFR": 0.0, "AMR": 0.02, "EAS": 0.7, "EUR": 0.28, "SAS": 0.0}, "top_group": "EAS"})
    line = ancestry_plain(mixed)["lines"][0]
    assert line["confidence"] == "fairly" and "欧洲 28%" in line["text"] and "美洲" not in line["text"]
    unclear = _summary(continental={"shares": {"AFR": 0.1, "AMR": 0.3, "EAS": 0.35, "EUR": 0.25, "SAS": 0.0}, "top_group": "EAS"})
    assert ancestry_plain(unclear)["lines"][0]["confidence"] == "hint"

    # nearest group is not a Han one: the Han north-south position drops to a hint
    japanese = _summary(east_asia={"nearest_pop": "JPT", "second_pop": "CHB"},
                        han_cline={"at_or_beyond": "north", "zone": "north"})  # fmt: skip
    lines = {line["id"]: line for line in ancestry_plain(japanese)["lines"]}
    assert "东京日本人" in lines["east_asia"]["text"] and "重叠" not in lines["east_asia"]["text"]
    assert lines["han_cline"]["confidence"] == "hint" and "只能当作线索" in lines["han_cline"]["text"]

    # at the last mark is not "beyond" it
    at = ancestry_plain(_summary(han_cline={"at_or_beyond": "lingnan", "zone": "lingnan"}))["lines"][2]["text"]
    past = ancestry_plain(_summary(han_cline={"at_or_beyond": "lingnan", "zone": "beyond_lingnan"}))["lines"][2]["text"]
    assert "附近" in at and "明显偏南" in past
    for text in (at, past, *(line["text"] for line in lines.values())):
        assert "省" not in text  # no sentence names a province
