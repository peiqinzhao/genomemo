"""Polygenic scores of one sample -> lake table `prs` (one row per panel score).

Rules
  genotypes     through `genotype_sites_from`, like every other module. A site counts only when
                its genotype is known with confidence (a passing call, or no record at a callable
                site). Unknown is never read as reference.
  like for like the reference people are scored on exactly the sites this sample has, so sites
                missing in the sample cannot shift it against the reference.
  coverage      a score is placed only when the assessed sites carry at least MIN_WEIGHT_SHARE of
                the score's total absolute weight as published (every row of the file, matched
                or not); otherwise `too_few_sites`, with no number.
  reference     the East Asian reference people of the ancestry reference: 1000 Genomes founders by
                the pedigree file, with one of each pair of close relatives taken out. A
                sample is placed only when its ancestry result is `ok` with an East Asian share of
                at least 0.8; otherwise `reference_mismatch`, with no number. Within that group,
                the score is adjusted for position on the first two principal components. Two is
                a measured choice, not a storage limit (prs/model.py docstring): after two, what is
                left between the five reference groups is the size chance gives with about 100
                people per group, and more components did not predict held-out people any better.
  sex           a score for one sex (breast, prostate, cervical, ovarian cancer) is computed only for samples
                registered with that sex: `not_applicable` or `sex_unknown` otherwise.

status: ok | too_few_sites | reference_mismatch | not_applicable | sex_unknown | no_callable
"""

from __future__ import annotations

import json
import os
from collections import Counter
from datetime import UTC, datetime
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .. import config, db
from ..ancestry.panel import EAS_POPS
from ..ancestry.run import EAST_ASIAN_SHARE, REFERENCE_PEOPLE, reference_is_current
from ..config import get_sample
from ..genotype import genotype_sites_from
from ..i18n import get_lang
from ..queries import has_table
from . import model
from .build import bed_blocks, people_fingerprint, ref_prefix, reference_columns

TABLE = "prs"
# Share of a score's total absolute weight that must be assessed. The PGS Catalog Calculator's
# default minimum overlap is 75% of variants; here it is 75% of the weight, counted against
# every row of the published file, so variants dropped by the matching rules count as missing.
MIN_WEIGHT_SHARE = 0.75
REFERENCE_TABLES = ("prs_sites", "prs_weights", "prs_scores")
SCHEMA = pa.schema([
    ("pgs_id", pa.string()), ("key", pa.string()), ("status", pa.string()), ("notes", pa.list_(pa.string())),
    ("n_variants", pa.int32()), ("n_sites_matched", pa.int32()), ("n_sites_assessed", pa.int32()),
    ("weight_share_matched", pa.float64()), ("weight_share_assessed", pa.float64()),
    ("score", pa.float64()), ("z", pa.float64()), ("percentile", pa.float64()),
    ("z_raw", pa.float64()), ("percentile_raw", pa.float64()), ("r_partial", pa.float64()), ("pc_r2", pa.float64()),
    ("ref_z", pa.list_(pa.float64())),
    ("sample_pc1", pa.float64()), ("sample_pc2", pa.float64()), ("share_eas", pa.float64()),
    ("ancestry_status", pa.string()), ("reference_version", pa.string()), ("panel_version", pa.string()),
    ("computed_at", pa.string()),
])  # fmt: skip

NO_CALLABLE_NOTE = (
    "this sample has no callable-region information: only its carried alleles would be seen, which "
    "would push every score up, so no score was computed"
)


class ReferenceMissing(RuntimeError):
    """The polygenic-score reference has not been built on this machine."""


def reference_ready() -> bool:
    tables = db.lake_datasets()
    return all(t in tables for t in (*REFERENCE_TABLES, "ancestry_ref")) and ref_prefix().with_suffix(".bed").exists()


def load_reference(con) -> dict[str, Any]:
    if not reference_ready():
        raise ReferenceMissing("no polygenic-score reference in the lake; run `genomemo prs fetch` and `genomemo prs build`")
    sites = con.execute("SELECT idx, chrom, bed_row FROM prs_sites ORDER BY idx").fetchnumpy()
    scores = [dict(zip([d[0] for d in con.description], r))
              for r in con.execute("SELECT * FROM prs_scores ORDER BY position").fetchall()]  # fmt: skip
    pos = {s["pgs_id"]: s["position"] for s in scores}
    w = con.execute("SELECT pgs_id, idx, w_alt, const, abs_weight FROM prs_weights").fetchnumpy()
    m, k = len(sites["idx"]), len(scores)
    col = np.array([pos[p] for p in w["pgs_id"]], dtype=np.int64)
    w_alt, const, absw = np.zeros((m, k)), np.zeros((m, k)), np.zeros((m, k))
    present = np.zeros((m, k), dtype=bool)
    w_alt[w["idx"], col] = w["w_alt"]
    const[w["idx"], col] = w["const"]
    absw[w["idx"], col] = w["abs_weight"]
    present[w["idx"], col] = True
    if not reference_is_current(con):
        raise RuntimeError("the ancestry reference was built by an earlier version; run `genomemo ancestry build` "
                           "and `genomemo prs build` again")  # fmt: skip
    people = con.execute(f"SELECT iid, population, pc1, pc2 {REFERENCE_PEOPLE}").fetchnumpy()
    iids = [str(i) for i in people["iid"]]
    meta = db.META_DIR / "prs_ref.json"
    details = json.loads(meta.read_text()) if meta.exists() else {}
    built = details.get("details", {})
    if built.get("n_reference_people") not in (None, len(iids)) or built.get("reference_people_sha1") not in (
        None, people_fingerprint(iids)
    ):
        raise RuntimeError("the ancestry reference changed after `genomemo prs build`; run `genomemo prs build` again")
    prefix = ref_prefix()
    cols = reference_columns(prefix, iids)
    bed_rows = sites["bed_row"].astype(np.int64)
    return {
        "scores": scores, "m": m, "chrom": sites["chrom"], "w_alt": w_alt, "const": const, "abs": absw,
        "present": present, "pcs": np.column_stack([people["pc1"], people["pc2"]]),
        "populations": np.array([str(p) for p in people["population"]]),
        "blocks": lambda: bed_blocks(prefix, bed_rows, cols),
        "version": details.get("version"), "panel_version": details.get("details", {}).get("panel_version"),
    }  # fmt: skip


def sample_genotypes(con, sample: str, chroms: np.ndarray) -> np.ndarray:
    """ALT dosage per score site, -1 where the genotype is not known with confidence."""
    g = np.full(len(chroms), -1, dtype=np.int8)
    for c in dict.fromkeys(chroms.tolist()):
        idx = np.flatnonzero(chroms == c)  # sites are in genome order, so each chromosome is one block
        rows = genotype_sites_from(con, sample, f"SELECT idx, NULL, chrom, pos, ref, alt FROM prs_sites WHERE chrom = '{c}'")
        for i, r in zip(idx, rows):
            if r["confident"] and r["status"] in ("hom_ref", "het", "hom"):
                g[i] = r["dosage"]
    return g


def placement_problem(anc: dict[str, Any] | None) -> str | None:
    """Why the sample cannot be compared with the East Asian reference people, or None."""
    if anc is None:
        return "the ancestry analysis has not been run for this sample (genomemo ancestry run)"
    if anc.get("status") != "ok":
        return f"the ancestry analysis could not place this sample (status {anc.get('status')})"
    share = anc.get("share_eas")
    if share is None or share < EAST_ASIAN_SHARE:
        return (f"East Asian share {share if share is None else round(share, 3)} is below {EAST_ASIAN_SHARE}: the "
                f"East Asian reference people are not a matched comparison")  # fmt: skip
    if anc.get("pc1") is None or anc.get("pc2") is None:
        return "the ancestry analysis has no principal components for this sample"
    return None


def analyse(g: np.ndarray, ref: dict[str, Any], anc: dict[str, Any] | None, sex: str | None) -> list[dict[str, Any]]:
    """One row per score for a genotype vector. No I/O beyond `ref['blocks']`."""
    sample_scores, ok = model.score_vector(g, ref["w_alt"], ref["const"])
    r_ok, r_full = model.reference_scores(ref["blocks"](), ref["w_alt"], ref["const"], ok)
    okf = ok.astype(np.float64)
    assessed_abs = okf @ ref["abs"]
    n_assessed = okf @ ref["present"].astype(np.float64)
    problem = placement_problem(anc)
    rows = []
    for k, s in enumerate(ref["scores"]):
        row: dict[str, Any] = {
            "pgs_id": s["pgs_id"], "key": s["key"], "notes": [], "n_variants": s["n_variants"],
            "n_sites_matched": s["n_sites_matched"], "n_sites_assessed": int(n_assessed[k]),
            "weight_share_matched": s["matched_weight_share"],
            "weight_share_assessed": float(assessed_abs[k] / s["total_abs_weight"]),
        }  # fmt: skip
        rows.append(row)
        if s["sex"] != "any":
            if sex not in ("female", "male"):
                row["status"] = "sex_unknown"
                row["notes"].append(f"a score for {s['sex']}s only, and this sample has no registered sex")
                continue
            if sex != s["sex"]:
                row["status"] = "not_applicable"
                row["notes"].append(f"a score for {s['sex']}s only; this sample is registered as {sex}")
                continue
        if row["weight_share_assessed"] < MIN_WEIGHT_SHARE:
            row["status"] = "too_few_sites"
            row["notes"].append(f"the assessed sites carry {row['weight_share_assessed']:.1%} of the score's weight "
                                f"(at least {MIN_WEIGHT_SHARE:.0%} needed)")  # fmt: skip
        if problem:
            row.setdefault("status", "reference_mismatch")
            row["notes"].append(problem)
        if "status" in row:
            continue
        sample_pcs = np.array([anc["pc1"], anc["pc2"]])
        out = model.place(float(sample_scores[k]), sample_pcs, r_ok[:, k], ref["pcs"])
        row |= {
            "status": "ok", "score": float(sample_scores[k]), "z": out["z"], "percentile": out["percentile"],
            "z_raw": out["z_raw"], "percentile_raw": out["percentile_raw"], "pc_r2": out["pc_r2"],
            "r_partial": float(np.corrcoef(r_ok[:, k], r_full[:, k])[0, 1]) if r_full[:, k].std() > 0 else None,
            "ref_z": [round(float(v), 4) for v in out["ref_z"]],
            "sample_pc1": float(anc["pc1"]), "sample_pc2": float(anc["pc2"]),
        }  # fmt: skip
    return rows


def write_rows(sample: str, rows: list[dict[str, Any]]) -> str:
    out_dir = config.LAKE / TABLE / f"sample={sample}"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{TABLE}.parquet"
    tmp = out.with_suffix(".tmp.parquet")
    table = pa.Table.from_pylist([{f.name: r.get(f.name) for f in SCHEMA} for r in rows], schema=SCHEMA)
    pq.write_table(table, tmp, compression="zstd")
    os.replace(tmp, out)
    return str(out)


def ancestry_of(con, sample: str) -> dict[str, Any] | None:
    if not has_table(con, "ancestry"):
        return None
    cur = con.execute("SELECT status, share_eas, pc1, pc2, nearest_pop FROM ancestry WHERE sample = ?", [sample])
    found = cur.fetchone()
    return dict(zip([d[0] for d in cur.description], found)) if found else None


def run_sample(sample: str) -> dict[str, Any]:
    info = get_sample(sample)
    con = db.connect()
    ref = load_reference(con)
    datasets = db.lake_datasets()
    if "calls" not in datasets or not con.execute("SELECT count(*) > 0 FROM calls WHERE sample = ?", [sample]).fetchone()[0]:
        raise RuntimeError(f"{sample} has no calls in the lake; run `genomemo ingest sample {sample}` first")
    has_callable = "callable" in datasets and con.execute(
        "SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample]
    ).fetchone()[0]
    anc = ancestry_of(con, sample)
    if has_callable:
        rows = analyse(sample_genotypes(con, sample, ref["chrom"]), ref, anc, info.sex)
    else:
        rows = [{"pgs_id": s["pgs_id"], "key": s["key"], "status": "no_callable", "notes": [NO_CALLABLE_NOTE],
                 "n_variants": s["n_variants"], "n_sites_matched": s["n_sites_matched"], "n_sites_assessed": 0,
                 "weight_share_matched": s["matched_weight_share"], "weight_share_assessed": 0.0}
                for s in ref["scores"]]  # fmt: skip
    stamp = {"share_eas": (anc or {}).get("share_eas"), "ancestry_status": (anc or {}).get("status"),
             "reference_version": ref["version"], "panel_version": ref["panel_version"],
             "computed_at": datetime.now(UTC).isoformat(timespec="seconds")}  # fmt: skip
    rows = [r | stamp for r in rows]
    path = write_rows(sample, rows)
    db.record_source(f"{TABLE}_{sample}", TABLE, version=ref["version"], source=path, n_rows=len(rows),
                     details={"status": dict(Counter(r["status"] for r in rows))})  # fmt: skip
    return {"sample": sample, "path": path, "scores": [
        {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()
         if k in ("pgs_id", "key", "status", "weight_share_assessed", "z", "percentile", "z_raw", "r_partial", "notes")}
        for r in rows]}  # fmt: skip


# --- reading a result back (API, tool layer, report) -------------------------------------------

REFERENCE_TEXT = ("1000 Genomes high-coverage genomes: East Asian people with no parent in the pedigree file (Han "
                  "Chinese in Beijing CHB, Southern Han Chinese CHS, Dai in Xishuangbanna CDX, Japanese in Tokyo JPT, "
                  "Kinh in Ho Chi Minh City KHV), with one of each pair of close relatives (third degree or closer by "
                  "the genomes) taken out")  # fmt: skip


def limits(n: int | None) -> list[str]:
    """The limits, with the number of reference people the stored reference has."""
    who = f"{n} reference people" if n else "about 500 reference people"
    top = f" (the top 1% of {n} is {round(n / 100)} people)" if n else ""
    return [LIMITS[0], (f"Percentiles rest on {who}, so a percentile is uncertain by a few points, and more so in "
                        f"the tails{top}."), *LIMITS[1:]]  # fmt: skip


LIMITS = [
    "A polygenic score describes a tendency in a population. It is not a diagnosis and not a prediction for one person.",
    ("The reference is people of East Asian ancestry; for a genome of other ancestry the scores are not placed. Within "
     "East Asia the position on two principal components is adjusted for, so a north-south shift does not read as risk. "
     "The differences left between the five reference groups after that are mostly the size chance gives with about "
     "100 people per group; adjusting for more components did not predict held-out people's scores any better."),
    ("Published effect sizes come from the cohorts named next to each score (Chinese, Korean, Japanese and Taiwanese "
     "studies, mixed Asian samples, or UK Biobank East Asians); they may not carry over exactly to another group."),
    ("A score covers common variants only. Rare high-impact variants (for example in BRCA1/2, LDLR or MLH1) are "
     "assessed by the clinical screen, not here; a low score does not rule them out."),
    ("Lifestyle, age, family history and blood measurements usually matter more than these scores; doctors' risk "
     "tools use those first."),
    "This is not a clinical test.",
]  # fmt: skip
STATUSES = ("ok", "too_few_sites", "reference_mismatch", "not_applicable", "sex_unknown", "no_callable")


def _json(v: Any) -> Any:
    if v is None:
        return None
    return json.loads(v) if isinstance(v, str) else v


def summarise(con, sample: str, points: bool = False) -> dict[str, Any]:
    """A sample's stored scores with the panel context needed to read them.

    `points=True` adds the reference people's adjusted z per score and their populations, for plotting.
    """
    # Everything is read through `con`, so the answer describes the lake that connection is on.
    if not all(has_table(con, t) for t in REFERENCE_TABLES):
        return {"sample": sample, "available": False, "reason": "reference_missing"}
    if not has_table(con, TABLE):
        return {"sample": sample, "available": False, "reason": "not_run"}
    # English: the panel entry with the English text, stored by `prs build` beside the Chinese one; a reference built
    # before it has no such column, and then the Chinese stands (prs.plain falls back on the panel's English fields)
    english = get_lang() == "en" and "panel_json_en" in {
        c for (c,) in con.execute("SELECT column_name FROM (DESCRIBE prs_scores)").fetchall()}  # fmt: skip
    cur = con.execute(
        f"""SELECT p.*, s.position, s.trait_en, s.trait_zh, s.kind, s.sex, s.evidence, s.pgs_name, s.licence,
                   s.licence_source, s.licence_verdict, s.citation, s.hm_date, s.panel_json, s.matching_json,
                   s.calibration_json, s.exactness_json, s.n_rows_file{", s.panel_json_en" if english else ""}
            FROM {TABLE} p JOIN prs_scores s USING (pgs_id) WHERE p.sample = ? ORDER BY s.position""",
        [sample],
    )
    names = [d[0] for d in cur.description]
    rows = [dict(zip(names, r)) for r in cur.fetchall()]
    if not rows:
        return {"sample": sample, "available": False, "reason": "not_run"}
    validation: dict[str, Any] = {}
    version = None
    if has_table(con, "sources"):
        meta = con.execute("SELECT details, version FROM sources WHERE name = 'prs_ref'").fetchone()
        if meta:
            validation, version = (_json(meta[0]) or {}), meta[1]
    first = rows[0]
    out: dict[str, Any] = {
        "sample": sample, "available": True, "computed_at": first["computed_at"],
        "reference": {"text": REFERENCE_TEXT, "n": validation.get("n_reference_people"),
                      "by_population": validation.get("reference_by_population"), "version": version},
        "ancestry": {"status": first["ancestry_status"], "share_eas": first["share_eas"],
                     "threshold": EAST_ASIAN_SHARE},
        "min_weight_share": MIN_WEIGHT_SHARE, "panel_version": first["panel_version"],
        "palindromic_rule": validation.get("palindromic_rule"), "limits": limits(validation.get("n_reference_people")),
        "excluded": validation.get("excluded") or [],
        "status_counts": dict(Counter(r["status"] for r in rows)),
        "scores": [],
    }  # fmt: skip
    for r in rows:
        panel = _json(r["panel_json"]) or {}
        if english and (panel_en := _json(r["panel_json_en"])):
            panel, r = panel_en, r | {"trait_zh": panel_en.get("trait_zh") or r["trait_zh"]}
        cal = _json(r["calibration_json"]) or {}
        exact = _json(r["exactness_json"]) or {}
        item = {
            "key": r["key"], "pgs_id": r["pgs_id"], "pgs_name": r["pgs_name"], "trait_en": r["trait_en"],
            "trait_zh": r["trait_zh"], "group": panel.get("group"), "measurement": panel.get("measurement_zh"),
            "kind": r["kind"], "sex": r["sex"], "evidence": r["evidence"],
            "status": r["status"], "notes": list(r["notes"] or []),
            "coverage": {"n_variants": r["n_variants"], "n_rows_file": r["n_rows_file"],
                         "n_sites_matched": r["n_sites_matched"], "n_sites_assessed": r["n_sites_assessed"],
                         "weight_share_matched": r["weight_share_matched"],
                         "weight_share_assessed": r["weight_share_assessed"], "r_partial": r["r_partial"]},
            "result": None if r["status"] != "ok" else {
                "z": r["z"], "percentile": r["percentile"], "z_raw": r["z_raw"], "percentile_raw": r["percentile_raw"],
                "pc_r2": r["pc_r2"]},
            "effect": panel.get("evaluation"), "context": panel.get("context"), "publication": panel.get("publication"),
            "development": panel.get("development"), "why": panel.get("why"), "unconfirmed": panel.get("unconfirmed"),
            "licence": {"terms": r["licence"], "source": r["licence_source"], "verdict": r["licence_verdict"]},
            "citation": r["citation"], "harmonised": r["hm_date"],
            "matching": _json(r["matching_json"]),
            "validation": {
                "exact_max_diff_sd": exact.get("max_diff_in_sd"), "loo_decile_counts": cal.get("loo_decile_counts"),
                "loo_chi2_9df": cal.get("loo_chi2_9df"), "loo_ks_d": cal.get("loo_ks_d"),
                "loo_ks_d_95": cal.get("loo_ks_d_95"), "by_population": cal.get("by_population"),
                "pop_mean_range_raw": cal.get("pop_mean_range_raw"),
                "pop_mean_range_adjusted": cal.get("pop_mean_range_adjusted"),
                "pop_mean_range_chance": cal.get("pop_mean_range_chance"),
                "pop_mean_range_p_adjusted": cal.get("pop_mean_range_p_adjusted"), "pc_r2_full": cal.get("pc_r2")},
        }  # fmt: skip
        if points and r["status"] == "ok":
            item["ref_z"] = list(r["ref_z"] or [])
        out["scores"].append(item)
    if points and has_table(con, "ancestry_ref") and reference_is_current(con):
        out["reference_populations"] = [p for (p,) in con.execute(f"SELECT population {REFERENCE_PEOPLE}").fetchall()]
        out["population_order"] = EAS_POPS
    return out
