"""Polygenic scores: allele matching, like-for-like scoring, ancestry adjustment and calibration on
simulated people with a known answer; the panel and licence rules; a sample end to end. No real
genotype and no real scoring file anywhere: every allele, weight and frequency here is made up."""

from __future__ import annotations

import copy
import gzip

import duckdb
import numpy as np
import polars as pl
import pyarrow as pa
import pytest
import synthetic_lake

from genomemo import db, tools
from genomemo.ancestry import run as ancestry_run
from genomemo.ancestry.panel import EAS_POPS, read_bed
from genomemo.prs import build, model, panel, run
from genomemo.prs.plain import prs_plain
from genomemo.report import build_report

# --- allele matching ------------------------------------------------------------------------


def test_match_alleles_same_flip_palindromic_mismatch():
    #            same/ALT  same/REF  flip/ALT  flip/REF  A/T       third     C/G as REF
    ea = np.array(["G", "A", "C", "T", "A", "C", "C"])
    oa = np.array(["A", "G", "T", "C", "T", "A", "G"])
    ref = np.array(["A", "A", "A", "A", "A", "A", "C"])
    alt = np.array(["G", "G", "G", "G", "T", "G", "G"])
    kind, sign = model.match_alleles(ea, oa, ref, alt)
    assert kind.tolist() == ["same", "same", "flip", "flip", "palindromic", "mismatch", "palindromic"]
    assert sign.tolist() == [1, -1, 1, -1, -1, 0, -1]


def test_palindromic_snvs_need_frequency_evidence():
    f_file = np.array([0.20, 0.20, np.nan, 0.45, 0.20])
    f_ref_alt = np.array([0.22, 0.78, 0.22, 0.45, 0.22])
    sign = np.array([1, 1, 1, 1, -1])
    keep = model.palindromic_keep(f_file, f_ref_alt, sign)
    # agree | reference says the effect allele is the common one (a flip) | no frequency in the file |
    # too close to 50% to tell | effect allele is REF and REF is common in the reference
    assert keep.tolist() == [True, False, False, False, False]


def test_site_terms_count_effect_alleles():
    weight = np.array([0.3, 0.3])
    w_alt, const = model.site_terms(weight, np.array([1, -1]))
    for d in (0, 1, 2):
        per_site = w_alt * d + const
        assert per_site[0] == pytest.approx(0.3 * d)  # effect allele = ALT
        assert per_site[1] == pytest.approx(0.3 * (2 - d))  # effect allele = REF


# --- like for like ---------------------------------------------------------------------------


def _reference(rng, n=400, m=600, shift=0.0):
    p = rng.uniform(0.1, 0.9, m)
    pcs = rng.normal(0, 1, (n, 2))
    pp = np.clip(p[None, :] + shift * pcs[:, :1] * 0.05, 0.02, 0.98)
    g = rng.binomial(2, pp).astype(np.int8)
    return p, pcs, g


def test_unknown_sites_are_left_out_for_the_sample_and_the_reference():
    rng = np.random.default_rng(1)
    p, pcs, g = _reference(rng)
    m = len(p)
    w_alt = rng.uniform(0.01, 0.1, (m, 1))  # every weight on ALT: reading unknown as 0 lowers the score
    const = np.zeros((m, 1))
    person = rng.binomial(2, p).astype(np.int8)
    full, ok_full = model.score_vector(person, w_alt, const)
    assert ok_full.all()
    r_all, _ = model.reference_scores([(0, m, g)], w_alt, const, ok_full)
    z_full = model.place(float(full[0]), np.zeros(2), r_all[:, 0], pcs)["z"]

    partial = person.copy()
    partial[: m // 2] = -1  # half the sites not callable
    s, ok = model.score_vector(partial, w_alt, const)
    r_ok, r_full = model.reference_scores([(0, 300, g[:, :300]), (300, m, g[:, 300:])], w_alt, const, ok)
    assert np.allclose(r_full, r_all)
    z_like = model.place(float(s[0]), np.zeros(2), r_ok[:, 0], pcs)["z"]
    z_naive = model.place(float(s[0]), np.zeros(2), r_all[:, 0], pcs)["z"]  # partial sample vs full reference
    assert abs(z_like - z_full) < 1.2
    assert z_naive < z_full - 3  # the bias the like-for-like rule prevents


def test_adjustment_removes_a_shift_along_the_principal_components():
    rng = np.random.default_rng(2)
    p, pcs, g = _reference(rng, n=500, shift=3.0)
    w = rng.normal(0, 0.05, (len(p), 1))
    pops = np.where(pcs[:, 0] > 0.5, "CHB", np.where(pcs[:, 0] < -0.5, "CDX", "CHS"))
    scores, _ = model.reference_scores([(0, len(p), g)], w, np.zeros_like(w), np.ones(len(p), dtype=bool))
    cal = model.calibration(scores[:, 0], pcs, pops, EAS_POPS)
    assert cal["pop_mean_range_raw"] > 0.5
    assert cal["pop_mean_range_adjusted"] < 0.25
    # leave-one-out percentiles of people from the same population are close to uniform
    assert cal["loo_chi2_9df"] < 30 and cal["loo_ks_d"] < 2 * cal["loo_ks_d_95"]
    assert sum(cal["loo_decile_counts"]) == 500
    # the shift is far beyond chance before the adjustment and within it after
    assert cal["pop_mean_range_raw"] > cal["pop_mean_range_chance"]["p95"] and cal["pop_mean_range_p_raw"] < 0.01
    assert cal["pop_mean_range_p_adjusted"] > 0.05
    assert model.calibration(scores[:, 0], pcs, pops, EAS_POPS) == cal  # seeded: the same build, the same numbers


def test_chance_level_of_the_group_range_matches_theory():
    # five groups of 100 with no difference: the range of five means of N(0, 1/100) has median about
    # 2.26 x 0.1 and 95th percentile about 3.86 x 0.1 (range of five standard normals)
    rng = np.random.default_rng(3)
    z = rng.normal(0, 1, 500)
    pops = np.repeat(["CHB", "CHS", "CDX", "JPT", "KHV"], 100)
    null = model.chance_ranges(z, pops, EAS_POPS)
    assert 0.20 < np.median(null) < 0.25 and 0.34 < np.quantile(null, 0.95) < 0.43
    # people outside the named groups are left out, and the draws are reproducible
    more = np.concatenate([pops, ["EUR"] * 50])
    assert np.array_equal(model.chance_ranges(np.concatenate([z, rng.normal(5, 1, 50)]), more, EAS_POPS), null)


def test_percentile_is_a_mid_rank():
    others = np.array([1.0, 2.0, 3.0, 4.0])
    assert model.mid_rank(2.5, others) == 50.0
    assert model.mid_rank(2.0, others) == 37.5
    assert model.mid_rank(9.0, others) == 100.0


# --- panel and licence -----------------------------------------------------------------------


def test_the_panel_in_git_follows_the_schema_and_the_brief():
    header, scores = panel.load_panel()
    assert header["version"] and 6 <= len(scores) <= 10
    assert len({s.pgs_id for s in scores}) == len(scores)
    assert {s.sex for s in scores} == {"any", "female", "male"}
    assert any(s.kind == "quantitative" for s in scores)
    forbidden = ("educat", "cognit", "intellig", "depress", "schizo", "bipolar", "adhd", "autism", "behav", "personal")
    assert not any(f in (s.trait_en + s.why).lower() for s in scores for f in forbidden)
    for s in scores:
        e = s.evaluation
        assert e["ppm"].startswith("PPM") and e["pss"].startswith("PSS") and e["n"] > 0
        assert s.publication["pmid"] and s.evidence in panel.EVIDENCE
        if s.kind == "disease":
            assert e["metric"] in ("HR", "OR") and e["per_sd"]


def _entry(**over):
    e = {
        "key": "x", "pgs_id": "PGS999999", "pgs_name": "X", "trait_en": "X", "trait_zh": "某病", "kind": "disease",
        "sex": "any", "n_variants": 4, "why": "test", "evidence": "moderate", "unconfirmed": [],
        "publication": {"first_author": "Doe J", "year": 2020, "journal": "J", "pmid": 1, "doi": "10.0/x"},
        "development": {"method": "m", "gwas_ancestry": "a", "training": "t"},
        "evaluation": {"ppm": "PPM999999", "pss": "PSS999999", "cohorts": "c", "population": "p", "population_zh": "某人群",
                       "design": "cohort", "design_zh": "队列", "n": 1000, "cases": 100, "metric": "HR", "estimate": 1.5,
                       "ci": [1.3, 1.7], "per_sd": True, "unit_note": "u", "covariates": "age", "independent": True},
    }  # fmt: skip
    for k, v in over.items():
        if "." in k:
            a, b = k.split(".")
            e[a] = {**e[a], b: v}
        else:
            e[k] = v
    return e


def test_panel_schema_errors_are_caught():
    panel.parse_panel({"schema": 1, "version": "t", "scores": [_entry()]})
    for bad in (_entry(colour="red"), _entry(sex="both"), _entry(**{"evaluation.ci": [1.6, 1.7]}),
                _entry(**{"evaluation.metric": "R2"}), _entry(pgs_id="PGS12")):  # fmt: skip
        with pytest.raises(panel.PanelError):
            panel.parse_panel({"schema": 1, "version": "t", "scores": [bad]})
    with pytest.raises(panel.PanelError, match="duplicate"):
        panel.parse_panel({"schema": 1, "version": "t", "scores": [_entry(), _entry(key="y")]})


def test_licence_rule():
    ok, _ = panel.licence_verdict(panel.DEFAULT_TERMS + ", and used in accordance with any licensing restrictions.")
    assert ok
    assert panel.licence_verdict("Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 (CC BY-NC-ND 4.0)")[0]
    assert panel.licence_verdict("CC0")[0]
    assert not panel.licence_verdict("The use of data is limited for research purposes only.")[0]
    assert not panel.licence_verdict("Freely available to the academic community for research use.")[0]
    assert not panel.licence_verdict("Ask the authors first.")[0]
    assert not panel.licence_verdict(None)[0]


SCORING = """###PGS CATALOG SCORING FILE - synthetic
#format_version=2.0
#pgs_id=PGS999999
#pgs_name=X
#genome_build=GRCh37
#variants_number=4
#weight_type=beta
#citation=Doe J et al. J (2020).
{licence}#HmPOS_build=GRCh38
#HmPOS_date=2026-01-01
rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect_Asian\thm_source\thm_rsID\thm_chr\thm_pos\thm_inferOtherAllele
rs1\t1\t10\tG\tA\t0.1\t0.3\tENSEMBL\trs1\t1\t110\t
rs2\t1\t20\tA\t\t-0.2\t\tENSEMBL\trs2\t1\t120\tG
rs3\t1\t30\tAT\tA\t0.3\t\tENSEMBL\trs3\t1\t130\t
rs4\t1\t40\tC\tT\t0.4\t\tENSEMBL\trs4\tX\t140\t
"""

META = {
    "scores": "Polygenic Score (PGS) ID,PGS Name,Number of Variants,Publication (PMID),License/Terms of Use\n"
              "PGS999999,X,4,1,\"" + panel.DEFAULT_TERMS + ". See EBI Terms of Use.\"\n",
    "performance_metrics": "PGS Performance Metric (PPM) ID,Evaluated Score,PGS Sample Set (PSS),Hazard Ratio (HR),"
                           "Concordance Statistic (C-index),Other Metric(s)\nPPM999999,PGS999999,PSS999999,\"1.5 [1.3,1.7]\",,\n",
    "evaluation_sample_sets": "PGS Sample Set (PSS),Number of Individuals,Number of Cases\nPSS999999,600,60.0\n"
                              "PSS999999,400,40.0\n",
    "publications": "PGS Publication/Study (PGP) ID,First Author,PubMed ID (PMID)\nPGP999999,Doe J,1\n",
}  # fmt: skip


def _downloaded(root, licence=""):
    d = root / "PGS999999"
    d.mkdir(parents=True, exist_ok=True)
    f = d / "PGS999999_hmPOS_GRCh38.txt.gz"
    with gzip.open(f, "wt") as fh:
        fh.write(SCORING.format(licence=licence))
    for name, text in META.items():
        (d / f"PGS999999_metadata_{name}.csv").write_text(text)
    return f


def test_validate_reads_the_numbers_back_from_the_downloaded_files(tmp_path):
    _downloaded(tmp_path)
    _, (s,) = panel.parse_panel({"schema": 1, "version": "t", "scores": [_entry()]})
    problems, notes = panel.check_score(s, tmp_path)
    assert problems == [] and any("licence from metadata" in n for n in notes)
    _, (wrong,) = panel.parse_panel({"schema": 1, "version": "t", "scores": [_entry(**{"evaluation.estimate": 1.6,
                                                                                         "evaluation.cases": 99})]})
    problems, _ = panel.check_score(wrong, tmp_path)
    assert any("HR panel 1.6" in p for p in problems) and any("100 cases" in p for p in problems)
    _downloaded(tmp_path, licence="#license=For research use only.\n")
    problems, _ = panel.check_score(s, tmp_path)
    assert any("licence not usable" in p for p in problems)


def test_read_scoring_file_takes_the_harmonised_position_and_inferred_allele(tmp_path):
    rows = build.read_scoring_file(_downloaded(tmp_path))
    assert rows["pos"].to_list() == [110, 120, 130, 140]
    assert rows["oa"].to_list() == ["A", "G", "A", "T"]  # rs2 had no other allele: the inferred one is used
    assert rows["f_file"].to_list()[:2] == [0.3, None]
    kgp = pl.DataFrame({"chrom": ["1", "1"], "pos": [110, 120], "kgp_id": ["k1", "k2"], "ref": ["A", "A"],
                        "alt": ["G", "G"], "n_rec": [1, 2]}, schema_overrides={"n_rec": pl.UInt32})  # fmt: skip
    out = build.classify(rows, kgp)
    assert out["category"].to_list() == ["matched_same", "multi_record", "not_snv", "not_autosomal"]


# --- the reference and one sample, end to end on simulated people ----------------------------

N_PER_POP = 40
M = 500
SHIFT = {"CHB": 1.0, "CHS": -0.5, "JPT": 1.5, "KHV": -1.5, "CDX": -2.0}


def _write_bed(prefix, g, iids):
    n, m = g.shape
    enc = np.select([g == 2, g == 1, g == 0], [0, 2, 3], 1).astype(np.uint8)
    per = (n + 3) // 4
    padded = np.full((per * 4, m), 3, dtype=np.uint8)
    padded[:n] = enc
    q = padded.T.reshape(m, per, 4)
    packed = (q[:, :, 0] | (q[:, :, 1] << 2) | (q[:, :, 2] << 4) | (q[:, :, 3] << 6)).astype(np.uint8)
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01" + packed.tobytes())
    prefix.with_suffix(".fam").write_text("".join(f"{i} {i} 0 0 0 -9\n" for i in iids))


def test_write_bed_round_trips_through_the_decoder(tmp_path):
    g = np.array([[0, 1, 2], [2, -1, 0], [1, 1, 1], [0, 0, 2], [2, 2, 0]], dtype=np.int8)
    _write_bed(tmp_path / "x", g, [f"P{i}" for i in range(5)])
    assert np.array_equal(read_bed(tmp_path / "x", np.arange(3), np.arange(5)), g)


@pytest.fixture(scope="module")
def world():
    """Reference people in five populations along one direction, and three scores on their sites."""
    rng = np.random.default_rng(7)
    base = rng.uniform(0.15, 0.85, M)
    direction = rng.normal(0, 0.06, M)
    pops, pc1, g = [], [], []
    for k in EAS_POPS:
        p = np.clip(base + SHIFT[k] * direction, 0.03, 0.97)
        g.append(rng.binomial(2, p, (N_PER_POP, M)))
        pops += [k] * N_PER_POP
        pc1 += list(SHIFT[k] * 0.01 + rng.normal(0, 0.002, N_PER_POP))
    g = np.concatenate(g).astype(np.int8)
    iids = [f"R{i:03d}" for i in range(len(pops))]
    ref = np.array(["A", "C"] * (M // 2))
    alt = np.array(["G", "T"] * (M // 2))
    alt[-10:] = np.where(ref[-10:] == "A", "T", "G")  # the last ten sites are palindromic
    pos = 1000 + 10 * np.arange(M)
    weight = rng.normal(0, 0.05, M) + 0.25 * direction  # the score mean drifts with ancestry, not with risk
    comp = str.maketrans("ACGT", "TGCA")
    rows = []
    for k_score, (key, n_sites) in enumerate([("cad", M), ("breast", 300), ("height", M)]):
        for i in range(n_sites):
            ea, oa = (alt[i], ref[i]) if i % 3 else (ref[i], alt[i])  # a third of the effect alleles are REF
            if i % 7 == 3 and i < M - 10:
                ea, oa = ea.translate(comp), oa.translate(comp)  # minus strand
            f = float(base[i] if ea == alt[i] else 1 - base[i]) if i >= M - 5 else None  # frequency for five
            rows.append({"score": k_score, "row": i, "rsid": f"rs{i}", "chrom": "1", "pos": int(pos[i]), "ea": ea,
                         "oa": oa, "weight": float(weight[i] if ea in (alt[i], alt[i].translate(comp)) else -weight[i]),
                         "f_file": f})  # fmt: skip
    rows.append({"score": 0, "row": M, "rsid": "rsX", "chrom": "1", "pos": 999_999, "ea": "A", "oa": "G",
                 "weight": 0.01, "f_file": None})  # not in the reference  # fmt: skip
    entries = [_entry(key="cad", pgs_id="PGS900001", n_variants=M + 1, trait_zh="冠心病"),
               _entry(key="breast", pgs_id="PGS900002", sex="female", n_variants=300, trait_zh="乳腺癌"),
               _entry(key="height", pgs_id="PGS900003", kind="quantitative", n_variants=M, trait_zh="身高（检验用）",
                      **{"evaluation.metric": "R2", "evaluation.estimate": 0.2, "evaluation.ci": None,
                         "evaluation.per_sd": False, "evaluation.cases": None})]  # fmt: skip
    entries[0]["context"] = {"kind": "lifetime_risk_by_quintile", "top": 16.0, "bottom": 6.0, "to_age": 80, "source": "t"}
    _, scores = panel.parse_panel({"schema": 1, "version": "t", "scores": entries})
    return {"g": g, "iids": iids, "pops": np.array(pops), "pcs": np.column_stack([pc1, rng.normal(0, 0.002, len(pops))]),
            "ref": ref, "alt": alt, "pos": pos, "base": base, "direction": direction, "rng": rng,
            "rows": pl.DataFrame(rows, schema_overrides={"score": pl.Int16, "row": pl.Int32, "pos": pl.Int64,
                                                   "f_file": pl.Float64}),
            "scores": scores}  # fmt: skip


def _independent_plink2(w):
    """What plink2 --score computes: weight x copies of the named allele, summed (written separately)."""
    col = {f"1:{p}:{r}:{a}": (i, a) for i, (p, r, a) in enumerate(zip(w["pos"], w["ref"], w["alt"]))}

    def score(pgs_id, pw):
        tot = np.zeros(w["g"].shape[0])
        for vid, a1, wt in zip(pw["id"], pw["a1"], pw["weight"]):
            i, alt = col[vid]
            tot += wt * (w["g"][:, i] if a1 == alt else 2 - w["g"][:, i])
        return dict(zip(w["iids"], tot.tolist()))

    return score


def _build_reference(root, w):
    kgp = pl.DataFrame({"chrom": ["1"] * M, "pos": w["pos"].astype(np.int64), "kgp_id": [f"k{i}" for i in range(M)],
                        "ref": w["ref"], "alt": w["alt"], "n_rec": np.ones(M, dtype=np.uint32)})  # fmt: skip
    rows = build.classify(w["rows"], kgp)
    sites = (rows.filter(pl.col("category").is_in(["matched_same", "matched_flip", "palindromic"]))
             .select("chrom", "pos", "ref", "alt", "kgp_id").unique(["chrom", "pos"]).sort("pos")
             .with_columns(bed_row=((pl.col("pos") - 1000) // 10).cast(pl.Int64)))  # fmt: skip
    g = w["g"]

    def blocks(br):
        for a in range(0, len(br), 128):
            yield a, min(a + 128, len(br)), g[:, br[a : a + 128]]

    usable = [{"score": s, "licence": panel.DEFAULT_TERMS, "licence_source": "metadata", "licence_verdict": "default",
               "citation": "Doe J et al.", "hm_date": "2026-01-01", "genome_build_original": "GRCh37"}
              for s in w["scores"]]  # fmt: skip
    out = build.assemble(rows, sites, usable, w["iids"], w["pops"], w["pcs"], blocks=blocks,
                         person=lambda br, i: g[i, br], plink2=_independent_plink2(w))  # fmt: skip
    build.write_tables(out["sites"], out["weights"], usable, out["score_rows"])
    d = root / "lake" / "ancestry_ref"
    d.mkdir(parents=True)
    n = len(w["iids"])
    # the reference people, and one founder taken out as a close relative: a row without ref_order or PCs that
    # every reader has to leave out
    pl.DataFrame({"ref_order": [*range(n), None], "iid": [*w["iids"], "OUT1"], "population": [*w["pops"], "CHS"],
                  "pc1": [*w["pcs"][:, 0], None], "pc2": [*w["pcs"][:, 1], None], "in_reference": [True] * n + [False],
                  "exclusion": [None] * n + ["close_relative"]},
                 schema_overrides={"ref_order": pl.Int32}).write_parquet(d / "ancestry_ref.parquet")  # fmt: skip
    build.ref_prefix().parent.mkdir(parents=True, exist_ok=True)
    _write_bed(build.ref_prefix(), g, w["iids"])
    db.record_source("prs_ref", "reference", version="simulated", source=None, n_rows=out["sites"].height,
                     details=out["validation"] | {"panel_version": "t", "excluded": [],
                                                  "reference_people_sha1": build.people_fingerprint(list(w["iids"]))})  # fmt: skip
    return out


def _write_sample(con, lake, sample, g, w, callable_end):
    carried = np.flatnonzero(g > 0)
    calls = pa.table({
        "chrom": ["chr1"] * len(carried), "pos": w["pos"][carried].astype(np.int32), "ref": w["ref"][carried].tolist(),
        "alt": w["alt"][carried].tolist(), "gt": ["0/1" if d == 1 else "1/1" for d in g[carried]],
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
        con.execute(f"COPY (SELECT 'chr1' AS chrom, 1 AS start_pos, {callable_end} AS end_pos) "
                    f"TO '{out / 'part.parquet'}' (FORMAT parquet)")  # fmt: skip


def test_reference_and_samples_end_to_end(tmp_path, monkeypatch, world):
    root = synthetic_lake.use(tmp_path, monkeypatch)
    (root / "lake").mkdir()
    out = _build_reference(root, world)
    v = out["validation"]["scores"]

    # every row lands in one category; minus-strand rows are flipped, palindromic ones need a frequency
    cats = v["PGS900001"]["categories"]
    assert sum(c["n"] for c in cats.values()) == M + 1
    assert cats["matched_flip"]["n"] > 50 and cats["not_in_reference"]["n"] == 1
    assert cats["palindromic_no_frequency"]["n"] == 5 and cats["matched_palindromic"]["n"] == 5 - cats["palindromic_disagree"]["n"]
    # exactness: both code paths agree with the independent plink2-style sum from the published alleles
    for p in v.values():
        assert p["exactness"]["max_diff_in_sd"] < 1e-6
    # calibration: the ancestry drift is visible before the adjustment and mostly gone after it (40 people
    # per population: a range of about 0.4 between five means is what chance alone gives)
    cal = v["PGS900001"]["calibration"]
    assert cal["pop_mean_range_raw"] > 1.0 and cal["pop_mean_range_adjusted"] < cal["pop_mean_range_raw"] / 3
    jpt = cal["by_population"]["JPT"]
    assert jpt["mean_loo_percentile_raw"] > 65 and abs(jpt["mean_loo_percentile"] - 50) < 15

    rng = world["rng"]
    chs = np.clip(world["base"] + SHIFT["CHS"] * world["direction"], 0.03, 0.97)
    person = rng.binomial(2, chs).astype(np.int8)
    everything = int(world["pos"].max()) + 10
    samples = {  # sex, genotype, callable end, ancestry
        "F1": ("female", person, everything, {"status": "ok", "share_eas": 0.99, "pc1": -0.005, "pc2": 0.0}),
        "F2": ("female", person, int(world["pos"][int(M * 0.4)]), {"status": "ok", "share_eas": 0.99, "pc1": -0.005, "pc2": 0.0}),
        "M1": ("male", person, everything, {"status": "ok", "share_eas": 0.99, "pc1": -0.005, "pc2": 0.0}),
        "U1": (None, person, everything, {"status": "ok", "share_eas": 0.99, "pc1": -0.005, "pc2": 0.0}),
        "E1": ("female", person, everything, {"status": "ok", "share_eas": 0.4, "pc1": None, "pc2": None}),
        "N1": ("female", person, everything, None),
        "C1": ("female", person, None, {"status": "no_callable"}),
    }  # fmt: skip
    con = duckdb.connect()
    toml = ""
    for name, (sex, gt, end, anc) in samples.items():
        _write_sample(con, root / "lake", name, gt, world, end)
        toml += f'[{name}]\nvcf = "raw/{name}.vcf.gz"\n' + (f'sex = "{sex}"\n' if sex else "") + "\n"
        if anc:
            ancestry_run.write_row(name, anc)
    (root / "samples.toml").write_text(toml)
    res = {k: {r["key"]: r for r in run.run_sample(k)["scores"]} for k in samples}

    f1, f2 = res["F1"], res["F2"]
    assert [f1[k]["status"] for k in ("cad", "breast", "height")] == ["ok", "ok", "ok"]
    assert f1["cad"]["weight_share_assessed"] < 1  # the score row missing from the reference counts as missing
    assert f1["cad"]["r_partial"] == pytest.approx(1.0)
    assert f2["cad"]["status"] == "too_few_sites" and f2["cad"].get("z") is None
    assert res["M1"]["breast"]["status"] == "not_applicable" and res["M1"]["cad"]["status"] == "ok"
    assert res["U1"]["breast"]["status"] == "sex_unknown"
    assert res["E1"]["cad"]["status"] == "reference_mismatch" and "0.4" in res["E1"]["cad"]["notes"][0]
    assert res["N1"]["cad"]["status"] == "reference_mismatch" and "genomemo ancestry run" in res["N1"]["cad"]["notes"][0]
    assert {r["status"] for r in res["C1"].values()} == {"no_callable"}

    # like for like: the same genome with 60% of the sites unknown lands near the same place
    monkeypatch.setattr(run, "MIN_WEIGHT_SHARE", 0.2)
    part = {r["key"]: r for r in run.run_sample("F2")["scores"]}
    assert part["cad"]["status"] == "ok" and part["cad"]["r_partial"] < 0.95
    assert abs(part["cad"]["z"] - f1["cad"]["z"]) < 1.5
    monkeypatch.setattr(run, "MIN_WEIGHT_SHARE", 0.75)
    run.run_sample("F2")

    # reading it back: summary, plain wording, report, tool, API
    con = db.connect()
    full = run.summarise(con, "F1", points=True)
    assert full["available"] and [s["key"] for s in full["scores"]] == ["cad", "breast", "height"]
    cad = full["scores"][0]
    assert len(cad["ref_z"]) == len(world["iids"]) and len(full["reference_populations"]) == len(world["iids"])
    assert cad["effect"]["ppm"] == "PPM999999" and cad["validation"]["exact_max_diff_sd"] < 1e-6
    plain = prs_plain(full)
    items = {i["id"]: i for i in plain["items"]}
    assert {i["confidence"] for i in plain["items"]} == {"hint"}
    assert "参考者" in items["cad"]["text"] and "84%" in items["cad"]["text"]  # 100 - 16: most of the top fifth do not
    assert "绝对风险" in items["breast"]["text"]  # no baseline in the panel: said so
    assert "检验" in items["height"]["text"]
    male = prs_plain(run.summarise(con, "M1"))
    assert [s["id"] for s in male["skipped"]] == ["breast"] and "breast" not in {i["id"] for i in male["items"]}
    few = prs_plain(run.summarise(con, "F2"))
    assert {i["id"]: i["confidence"] for i in few["items"]}["cad"] == "unknown"
    assert "无法判断" in {i["id"]: i["text"] for i in few["items"]}["cad"]
    other = prs_plain(run.summarise(con, "E1"))
    assert other["status"] == "unknown" and "40%" in other["items"][0]["text"]

    report = build_report(con, "F1")
    assert report["prs"]["status"] == "ok" and report["prs"]["links"][0]["to"] == "/prs"
    prs_ids = {i["id"] for i in report["prs"]["items"]}
    assert not prs_ids & set(report["summary"]["top"])
    monkeypatch.setenv("GENOMEMO_DATA", str(root))
    tool = tools.call_tool("polygenic_scores", {"sample": "F1"})
    assert tool["available"] and "ref_z" not in tool["scores"][0] and len(tools.to_json(tool)) < tools.MAX_RESULT_CHARS
    assert any("not a prediction" in n for n in tool["notes"])

    from fastapi.testclient import TestClient

    from genomemo import api

    web = TestClient(api.app, base_url="http://127.0.0.1:8765")
    body = web.get("/api/samples/F1/prs").json()
    assert body["available"] and body["plain"]["status"] == "ok" and "ref_z" in body["scores"][0]
    assert set(body["scores"][0]) >= {"key", "status", "result", "effect", "coverage", "validation", "licence"}
    n = len(world["iids"])
    assert f"{n} reference people" in " ".join(body["limits"]) and f"排位来自 {n} 位参考者" in body["plain"]["hint_reason"]

    # the ancestry reference changed after the score build (other people, same count): refused, not misplaced
    ref = root / "lake" / "ancestry_ref" / "ancestry_ref.parquet"
    swapped = pl.read_parquet(ref).with_columns(
        in_reference=pl.col("iid").is_in([world["iids"][0]]).not_(),
        ref_order=pl.when(pl.col("iid") == "OUT1").then(pl.lit(0, pl.Int32)).otherwise(pl.col("ref_order")))
    swapped.write_parquet(ref)
    with pytest.raises(RuntimeError, match="prs build"):
        run.run_sample("F1")


def test_report_counts_do_not_change_when_scores_are_added(tmp_path, monkeypatch, world):
    root = synthetic_lake.use(synthetic_lake.build(tmp_path), monkeypatch)
    con = db.connect()
    before = build_report(con, "S1")
    assert before["prs"]["status"] == "not_run" and "genomemo prs" in before["prs"]["command"]
    _build_reference(root, world)
    ancestry_run.write_row("S1", {"status": "ok", "share_eas": 0.99, "pc1": 0.0, "pc2": 0.0})
    run.run_sample("S1")  # S1's synthetic calls are elsewhere on chr1: few sites assessed, but it runs
    after = build_report(db.connect(), "S1")
    assert after["summary"]["counts"] == before["summary"]["counts"]
    assert after["summary"]["top"] == before["summary"]["top"]
    assert after["prs"]["status"] in ("ok", "unknown")


def test_run_without_a_reference_says_what_to_do(tmp_path, monkeypatch):
    synthetic_lake.use(synthetic_lake.build(tmp_path), monkeypatch)
    assert not run.reference_ready()
    with pytest.raises(run.ReferenceMissing, match="genomemo prs build"):
        run.run_sample("S1")
    con = db.connect()
    assert run.summarise(con, "S1") == {"sample": "S1", "available": False, "reason": "reference_missing"}
    assert prs_plain(run.summarise(con, "S1"))["status"] == "not_run"
    tool = tools.call_tool("polygenic_scores", {"sample": "S1"})
    assert tool["available"] is False and "genomemo prs" in tool["reason"]


def test_plain_wording_never_says_normal():
    base = {"sample": "X", "available": True, "reference": {"n": 500}, "min_weight_share": 0.75,
            "ancestry": {"status": "ok", "share_eas": 0.99, "threshold": 0.8}, "scores": []}  # fmt: skip
    s = {"key": "t2d", "pgs_id": "P", "trait_zh": "2 型糖尿病", "kind": "disease", "sex": "any", "evidence": "strong",
         "status": "ok", "coverage": {"weight_share_assessed": 0.9}, "context": None,
         "result": {"percentile": 97.0, "z": 1.9},
         "effect": {"population_zh": "台湾地区汉族", "design_zh": "病例对照", "n": 54078, "cases": 2806, "metric": "OR",
                    "estimate": 2.01, "ci": [1.93, 2.1], "ppm": "PPM013072"}}  # fmt: skip
    out = prs_plain(base | {"scores": [s, copy.deepcopy(s) | {"key": "x", "status": "too_few_sites", "result": None}]})
    texts = " ".join(i["text"] for i in out["items"])
    assert "正常" not in texts and "最高的 5%" in texts and "2.01" in texts and "PPM013072" in texts
    assert "500 位参考者" in out["hint_reason"] and "500 位东亚人" in out["reference"] and "近亲" in out["reference"]
    assert out["items"][1]["confidence"] == "unknown" and "90%" in out["items"][1]["text"]
    low = prs_plain(base | {"scores": [s | {"result": {"percentile": 3.0, "z": -1.9}}]})
    assert "最低的 5%" in low["items"][0]["text"] and "正常" not in low["items"][0]["text"]
    # at the ends the wording counts people instead of printing "about 0%" or "about 100%"
    tail = prs_plain(base | {"scores": [s | {"result": {"percentile": 0.2, "z": -2.6}}]})["items"][0]
    assert "约 0%" not in tail["text"] and "只比其中约 1 位高" in tail["text"]
    top = prs_plain(base | {"scores": [s | {"result": {"percentile": 99.6, "z": 2.6}}]})["items"][0]
    assert "约 100%" not in top["text"] and "只比其中约 2 位低" in top["text"]
    assert "研究" not in tail["short"]  # the report's shorter reading leaves out the effect-size detail
    assert tail["text"].index("评分低的人也可能得") < tail["text"].index("评分高的人")  # low is no reassurance
    assert "不是少做常规体检和筛查的理由" in tail["text"] and "不是少做常规体检和筛查的理由" in tail["short"]
    assert "不是少做常规体检和筛查的理由" not in top["text"]
    mid = prs_plain(base | {"scores": [s | {"result": {"percentile": 40.0, "z": -0.25}}]})["items"][0]
    assert "不是少做常规体检和筛查的理由" not in mid["text"]  # a mid-range score is not called low
    height = prs_plain(base | {"scores": [s | {"kind": "trait", "result": {"percentile": 0.2, "z": -2.6}}]})["items"][0]
    assert "筛查" not in height["text"]  # a low score for a trait such as height says nothing about screening
