"""Ancestry: the arithmetic on simulated populations with a known answer, the PLINK decoder, and
the rule that a site counts only when its genotype is known. No real genotype anywhere."""

from __future__ import annotations

import json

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


def simulate(seed=3, m=4000, n=30):
    """Five continental groups; inside the East Asian one, five populations along one cline.

    The cline is several times steeper than the real one: with a few thousand sites and thirty
    people per group, that is what keeps the simulated groups as separable as the real ones are
    with a quarter of a million sites.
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
    site_cols, ref_cols, constants, validation = panel.reference_tables(sim["g"], sim["iid"], sim["pop"], sim["sp"], sim["t"])
    panel.write_reference(site_cols, ref_cols, constants)
    db.record_source("ancestry_ref", "reference", version="simulated", source=None, n_rows=len(ref_cols["iid"]))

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
