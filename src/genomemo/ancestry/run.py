"""Ancestry of one sample -> lake table `ancestry` (one row per sample).

Three questions, each answered only as far as the reference data supports:
  continental   mixing proportions over the five 1000 Genomes continental groups
  east_asia     which East Asian reference population the genome is most like, and where it
                falls on the first two principal components of those reference people
  han_cline     position along the Han Chinese north-south direction defined by WBBC, read
                against reference people of known origin

Genotypes come from `genotype_sites_from`, i.e. the same rules as every other module. A site
counts only if its genotype is known with confidence: carried and passing the quality checks, or
no record at a callable site. Whether a site is callable does not depend on the genotype, so the
sites that drop out do not tilt the result towards either allele. A sample without callable
regions cannot be assessed: only its carried alleles would be seen, and that alone decides the
answer.

The reference people are re-scored on exactly the sites this sample has, so the sample and the
reference marks are always compared on the same sites.
"""

from __future__ import annotations

import itertools
import json
import os
from datetime import UTC, datetime
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .. import config, db
from ..config import get_sample
from ..genotype import genotype_sites_from
from ..queries import has_table
from . import model
from .panel import EAS_POPS, SUPERPOPS, WBBC_REGIONS, matrix_path

TABLE = "ancestry"
MIN_SITES = 50_000  # below this share of the panel the position on the cline gets noticeably noisier
EAST_ASIAN_SHARE = 0.8  # the East Asian comparisons are only meaningful for a mostly East Asian genome
SCHEMA = pa.schema([
    ("status", pa.string()), ("n_panel", pa.int32()), ("n_assessed", pa.int32()),
    *[(f"share_{k.lower()}", pa.float64()) for k in SUPERPOPS], ("top_group", pa.string()),
    ("nearest_pop", pa.string()), ("second_pop", pa.string()), ("pop_loglik", pa.string()),
    ("pc1", pa.float64()), ("pc2", pa.float64()),
    ("cline_score", pa.float64()), ("cline_position", pa.float64()), ("cline_zone", pa.string()),
    *[(f"mark_{k}", pa.float64()) for k in WBBC_REGIONS],
    ("ref_cline", pa.list_(pa.float64())),
    ("notes", pa.list_(pa.string())), ("reference_version", pa.string()), ("computed_at", pa.string()),
])  # fmt: skip


NO_CALLABLE_NOTE = (
    "this sample has no callable-region information: without it only the carried alleles are seen, "
    "which would bias every ancestry estimate, so none was made"
)


class ReferenceMissing(RuntimeError):
    """The ancestry reference has not been built on this machine."""


def reference_ready() -> bool:
    tables = db.lake_datasets()
    return all(name in tables for name in ("ancestry_sites", "ancestry_ref", "ancestry_model")) and matrix_path().exists()


# The reference people, in the order of the genotype matrix. `ancestry_ref` also keeps a row for each East Asian
# founder taken out as a close relative of another (in_reference false, with the reason): every reader filters.
REFERENCE_PEOPLE = "FROM ancestry_ref WHERE in_reference ORDER BY ref_order"


def reference_is_current(con) -> bool:
    """False for an `ancestry_ref` written before relatives were taken out (no `in_reference` column)."""
    return "in_reference" in [d[0] for d in con.execute("SELECT * FROM ancestry_ref LIMIT 0").description]


def load_reference(con) -> dict[str, Any]:
    if not reference_ready():
        raise ReferenceMissing("no ancestry reference in the lake; run `genomemo fetch 1000g` and `genomemo ancestry build`")
    if not reference_is_current(con):
        raise ReferenceMissing("the ancestry reference was built by an earlier version; run `genomemo ancestry build` again")
    sites = con.execute("SELECT * FROM ancestry_sites ORDER BY idx").fetchnumpy()
    ref = con.execute(f"SELECT * {REFERENCE_PEOPLE}").fetchnumpy()
    m = len(sites["idx"])
    with np.load(matrix_path()) as z:
        gt, order = z["gt"], z["iid"]
    if gt.shape != (len(ref["iid"]), m) or list(order) != [str(v) for v in ref["iid"]]:
        raise RuntimeError("the ancestry reference tables and genotype matrix disagree; run `genomemo ancestry build` again")
    constants = dict(con.execute("SELECT key, value FROM ancestry_model").fetchall())
    meta = db.META_DIR / "ancestry_ref.json"
    version = json.loads(meta.read_text()).get("version") if meta.exists() else None
    return {"sites": sites, "ref": ref, "gt": gt, "constants": constants, "m": m, "version": version}


def panel_genotypes(con, sample: str, m: int) -> np.ndarray:
    """ALT dosage per panel site, -1 where the genotype is not known with confidence."""
    rows = genotype_sites_from(con, sample, "SELECT idx, NULL, chrom, pos, ref, alt FROM ancestry_sites")
    g = np.full(m, -1, dtype=np.int8)
    for i, r in enumerate(rows):
        if r["confident"] and r["status"] in ("hom_ref", "het", "hom"):
            g[i] = r["dosage"]
    return g


def analyse(g: np.ndarray, reference: dict[str, Any]) -> dict[str, Any]:
    """The three analyses for one genotype vector. Pure given the reference; no I/O."""
    sites, ref, gt, const = reference["sites"], reference["ref"], reference["gt"], reference["constants"]
    ok = g >= 0
    out: dict[str, Any] = {"n_panel": len(g), "n_assessed": int(ok.sum()), "notes": []}
    if out["n_assessed"] < MIN_SITES:
        out["status"] = "too_few_sites"
        out["notes"].append(f"only {out['n_assessed']} of {len(g)} panel sites could be assessed (at least {MIN_SITES} needed)")
        return out
    out["status"] = "ok"

    # continental mixture
    mix = ok & sites["in_mixture"]
    q, _ = model.mixture(g[mix], np.stack([sites[f"af_{k.lower()}"][mix] for k in SUPERPOPS]))
    for k, v in zip(SUPERPOPS, q):
        out[f"share_{k.lower()}"] = float(v)
    out["top_group"] = SUPERPOPS[int(np.argmax(q))]
    if out["share_eas"] < EAST_ASIAN_SHARE:
        out["notes"].append(
            "less than 80% East Asian in the continental comparison: the East Asian and Han comparisons were not made"
        )
        return out

    # nearest East Asian reference population
    ll = model.log_likelihoods(g, np.stack([sites[f"af_{k.lower()}"] for k in EAS_POPS]))
    order = np.argsort(ll)[::-1]
    out["nearest_pop"], out["second_pop"] = EAS_POPS[int(order[0])], EAS_POPS[int(order[1])]
    out["pop_loglik"] = json.dumps({k: float(v) for k, v in zip(EAS_POPS, ll)})

    # position on the reference people's principal components
    use = np.flatnonzero(ok & sites["in_pca"])
    p = sites["af_eas"]
    z_new = model.standardise(g[use], p[use])
    k_new = np.zeros(gt.shape[0])
    for a in range(0, len(use), 40_000):
        sl = use[a : a + 40_000]
        k_new += (model.standardise(gt[:, sl], p[sl]) @ z_new[a : a + 40_000]).astype(np.float64)
    k_new /= len(use)
    pcs = model.project(k_new, ref["k_mean"], const["pca.grand_mean"], np.column_stack([ref["u1"], ref["u2"]]),
                        np.array([const["pca.eigenvalue1"], const["pca.eigenvalue2"]]))  # fmt: skip
    out["pc1"], out["pc2"] = float(pcs[0]), float(pcs[1])

    # the Han north-south direction, with the reference people re-scored on this sample's sites
    wbbc = {k: sites[f"af_{k}"].astype(np.float64) for k in WBBC_REGIONS}
    w, c = model.cline_weights(wbbc["north"], wbbc["south"])
    marks = model.cline_marks(wbbc, w, c, const["wbbc_an.north"], const["wbbc_an.south"], ok=ok)
    out["cline_score"] = float(model.cline_score(g, w, c))
    out["cline_zone"], out["cline_position"] = model.cline_zone(out["cline_score"], marks, WBBC_REGIONS)
    for k in WBBC_REGIONS:
        out[f"mark_{k}"] = float(marks[k])
    w_ok, c_ok = w[ok], c[ok]
    out["ref_cline"] = [float(model.cline_score(row[ok], w_ok, c_ok)) for row in gt]
    if out["nearest_pop"] not in ("CHB", "CHS"):
        out["notes"].append(
            "the nearest reference population is not Han Chinese: the north-south position is measured on a "
            "direction defined by Han Chinese data and does not describe a place within another population"
        )
    return out


def write_row(sample: str, row: dict[str, Any]) -> str:
    out_dir = config.LAKE / TABLE / f"sample={sample}"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{TABLE}.parquet"
    tmp = out.with_suffix(".tmp.parquet")
    pq.write_table(pa.Table.from_pylist([{f.name: row.get(f.name) for f in SCHEMA}], schema=SCHEMA), tmp, compression="zstd")
    os.replace(tmp, out)
    return str(out)


def run_sample(sample: str) -> dict[str, Any]:
    get_sample(sample)
    con = db.connect()
    reference = load_reference(con)
    datasets = db.lake_datasets()
    if "calls" not in datasets or not con.execute("SELECT count(*) > 0 FROM calls WHERE sample = ?", [sample]).fetchone()[0]:
        raise RuntimeError(f"{sample} has no calls in the lake; run `genomemo ingest sample {sample}` first")
    has_callable = "callable" in datasets and con.execute(
        "SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample]
    ).fetchone()[0]
    if has_callable:
        row = analyse(panel_genotypes(con, sample, reference["m"]), reference)
    else:
        row = {
            "status": "no_callable", "n_panel": reference["m"], "n_assessed": 0,
            "notes": [NO_CALLABLE_NOTE],
        }  # fmt: skip
    row |= {"reference_version": reference["version"], "computed_at": datetime.now(UTC).isoformat(timespec="seconds")}
    path = write_row(sample, row)
    summary = {k: v for k, v in row.items() if k != "ref_cline"} | {"sample": sample, "path": path}
    db.record_source(
        f"{TABLE}_{sample}", TABLE, version=reference["version"], source=path, n_rows=1,
        details={k: summary.get(k) for k in ("status", "n_panel", "n_assessed")},
    )
    return summary


# --- reading a result back (API, tool layer, report) -------------------------------------------

# Who the reference groups are. English here (the tool layer and the docs); the web UI has its own
# Chinese labels. Sources: IGSR population descriptions; Cong et al. 2022 (WBBC) for the four regions.
POPULATIONS = {
    "CHB": "Han Chinese in Beijing (1000 Genomes)",
    "CHS": "Southern Han Chinese (1000 Genomes)",
    "CDX": "Dai in Xishuangbanna, Yunnan (1000 Genomes)",
    "JPT": "Japanese in Tokyo (1000 Genomes)",
    "KHV": "Kinh in Ho Chi Minh City, Vietnam (1000 Genomes)",
}
GROUPS = {"AFR": "African", "AMR": "American (admixed)", "EAS": "East Asian", "EUR": "European", "SAS": "South Asian"}
REGIONS = {
    "north": "WBBC North Han: Gansu, Hebei, Heilongjiang, Henan, Inner Mongolia, Jilin, Liaoning, Ningxia, Qinghai, "
             "Shaanxi, Shandong, Shanxi, Tianjin",
    "central": "WBBC Central Han: Anhui, Jiangsu",
    "south": "WBBC South Han: Chongqing, Fujian, Guizhou, Hubei, Hunan, Jiangxi, Sichuan, Yunnan, Zhejiang "
             "(most of the sequenced people are from Hunan and Jiangxi)",
    "lingnan": "WBBC Lingnan Han: Guangdong, Guangxi, Hainan",
}  # fmt: skip
LIMITS = [
    ("No province or city can be named: Han Chinese differ along one north-south direction, and neighbouring "
     "provinces overlap."),
    "A person whose parents come from different regions lands between them.",
    ("Shares of a few percent in the continental comparison are within the method's own noise: reference East "
     "Asians scored the same way get 86-100% East Asian."),
    ("The north-south direction is defined by Han Chinese data. Japanese reference people also score at the "
     "northern end and Vietnamese and Dai ones beyond the southern end, so the position says nothing by itself "
     "about which population a genome belongs to."),
    ("Reference groups are limited to the 26 populations of the 1000 Genomes Project; Koreans, Mongolians, "
     "Tibetans and most Chinese minority groups are not among them."),
    "Paternal (Y) and maternal (mitochondrial) haplogroups are a separate analysis (`genomemo ancestry haplogroups`).",
]  # fmt: skip


def relatives_summary(rel: dict[str, Any] | None) -> dict[str, Any] | None:
    """The build's record of close relatives taken out (`find_relatives`), East Asian part first, for the page."""
    if not rel:
        return None

    def east_asian(d: dict[str, int] | None) -> dict[str, int]:
        return {p: int((d or {}).get(p, 0)) for p in EAS_POPS}

    return {
        "estimator": rel.get("estimator"), "cutoff": rel.get("cutoff"), "cutoff_degree": rel.get("cutoff_degree"),
        "rule": rel.get("rule"), "pairs_east_asian": (rel.get("pairs_by_group") or {}).get("EAS", {}),
        "founders": east_asian(rel.get("founders_by_population")), "removed": east_asian(rel.get("removed_by_population")),
        "reference": east_asian(rel.get("reference_by_population")),
        "founders_all_groups": rel.get("n_founders"), "removed_all_groups": rel.get("n_removed"),
    }  # fmt: skip


def _between(score: float, marks: dict[str, float]) -> dict[str, Any]:
    """The two neighbouring marks a score lies between, and which one is nearer."""
    order = sorted(WBBC_REGIONS, key=lambda k: -marks[k])
    if score >= marks[order[0]]:
        return {"at_or_beyond": order[0]}
    for upper, lower in itertools.pairwise(order):
        if marks[upper] > score >= marks[lower]:
            nearer = upper if marks[upper] - score < score - marks[lower] else lower
            return {"between": [upper, lower], "nearer": nearer}
    return {"at_or_beyond": order[-1]}


def summarise(con, sample: str, points: bool = False) -> dict[str, Any]:
    """A sample's stored result with the reference context needed to read it.

    `points=True` adds every reference person (population, principal components, north-south score
    re-computed on this sample's sites) for plotting.
    """
    # Everything is read through `con`, so the answer describes the lake that connection is on.
    if not all(has_table(con, name) for name in ("ancestry_sites", "ancestry_ref", "ancestry_model")):
        return {"sample": sample, "available": False, "reason": "reference_missing"}
    if not reference_is_current(con):  # built by an earlier version: the page asks for a new build
        return {"sample": sample, "available": False, "reason": "reference_missing"}
    row = None
    if has_table(con, TABLE):
        cur = con.execute(f"SELECT * FROM {TABLE} WHERE sample = ?", [sample])
        names = [d[0] for d in cur.description]
        found = cur.fetchone()
        row = dict(zip(names, found)) if found else None
    if row is None:
        return {"sample": sample, "available": False, "reason": "not_run"}
    validation: dict[str, Any] = {}
    if has_table(con, "sources"):
        meta = con.execute("SELECT details FROM sources WHERE name = 'ancestry_ref'").fetchone()
        if meta and meta[0]:
            validation = json.loads(meta[0]) if isinstance(meta[0], str) else dict(meta[0])
    out: dict[str, Any] = {
        "sample": sample, "available": True, "status": row["status"], "n_panel": row["n_panel"],
        "n_assessed": row["n_assessed"], "notes": list(row["notes"] or []),
        "reference_version": row["reference_version"], "computed_at": row["computed_at"],
        "limits": LIMITS, "groups": GROUPS, "populations": POPULATIONS, "regions": REGIONS,
        "validation": {k: validation.get(k) for k in (
            "n_sites", "n_reference_people", "cline_reliability", "cline_vs_pc1_r_han", "nearest_pop_correct",
            "own_continent_share", "pca_shrink_if_projected_naively")}
            | {"relatives": relatives_summary(validation.get("relatives"))},
    }  # fmt: skip
    if row["status"] != "ok":
        return out
    out["continental"] = {
        "shares": {k: row[f"share_{k.lower()}"] for k in SUPERPOPS}, "top_group": row["top_group"],
    }
    ref = con.execute(f"SELECT ref_order, iid, population, pc1, pc2, eas_share, cline_score {REFERENCE_PEOPLE}").fetchall()
    if row["nearest_pop"] is None:
        return out
    share_by_pop: dict[str, list[float]] = {}
    for r in ref:
        share_by_pop.setdefault(r[2], []).append(r[5])
    same = np.array(share_by_pop[row["nearest_pop"]])
    out["continental"]["reference_like_you"] = {
        "population": row["nearest_pop"], "median": float(np.median(same)),
        "p05": float(np.quantile(same, 0.05)), "p95": float(np.quantile(same, 0.95)),
    }
    out["east_asia"] = {
        "nearest_pop": row["nearest_pop"], "second_pop": row["second_pop"],
        "loglik_per_site": json.loads(row["pop_loglik"]), "pc1": row["pc1"], "pc2": row["pc2"],
    }
    marks = {k: row[f"mark_{k}"] for k in WBBC_REGIONS}
    constants = dict(con.execute("SELECT key, value FROM ancestry_model").fetchall())
    ref_cline = np.array(row["ref_cline"])
    pops = np.array([r[2] for r in ref])
    out["han_cline"] = {
        "score": row["cline_score"], "position": row["cline_position"], "zone": row["cline_zone"],
        "marks": marks, **_between(row["cline_score"], marks),
        # people behind each regional mark (half the chromosomes in the frequency file): small groups, noisier marks
        "mark_people": {k: round(constants[f"wbbc_an.{k}"] / 2) for k in WBBC_REGIONS if f"wbbc_an.{k}" in constants},
        "reference": {k: {"n": int((pops == k).sum()), "p10": float(np.quantile(ref_cline[pops == k], 0.1)),
                          "median": float(np.median(ref_cline[pops == k])),
                          "p90": float(np.quantile(ref_cline[pops == k], 0.9))} for k in EAS_POPS},
    }  # fmt: skip
    if points:
        out["reference_points"] = [
            {"population": r[2], "pc1": r[3], "pc2": r[4], "cline": float(ref_cline[i])} for i, r in enumerate(ref)
        ]
    return out
