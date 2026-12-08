"""Evaluate the traits panel for one sample and write it to the lake.

Output: data/lake/traits/sample=<id>/traits.parquet, one row per panel entry. `sample` is not
stored in the file; it comes from the hive path (the `traits` view adds it).
"""

from __future__ import annotations

import os
from datetime import UTC, datetime
from typing import Any

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from .. import db, phasing
from ..config import LAKE, get_sample
from ..genotype import Site, genotype_sites
from .evaluate import evaluate_entry
from .panel import Panel, load_panel

TABLE = "traits"

SCHEMA = pa.schema([
    ("entry_id", pa.string()),
    ("category", pa.string()),
    ("category_title", pa.string()),
    ("title", pa.string()),
    ("gene", pa.string()),
    ("rsids", pa.list_(pa.string())),
    ("sites", pa.string()),
    ("genotype", pa.string()),
    ("diplotype", pa.string()),
    ("status", pa.string()),
    ("result_label", pa.string()),
    ("explanation", pa.string()),
    ("evidence", pa.string()),
    ("effect_note", pa.string()),
    ("population_note", pa.string()),
    ("caveat", pa.string()),
    ("sensitive", pa.bool_()),
    ("confident", pa.bool_()),
    ("notes", pa.list_(pa.string())),
    ("pmids", pa.list_(pa.int64())),
    ("panel_version", pa.string()),
    ("evaluated_at", pa.string()),
])  # fmt: skip


def covered_chroms(con: duckdb.DuckDBPyConnection, sample: str) -> set[str] | None:
    """Chromosomes with any callable region for this sample (None if no callable data).

    Used only to word the "cannot read" reason (e.g. "the data has no chrX"), never to infer
    a genotype.
    """
    try:
        rows = con.execute(
            "SELECT DISTINCT chrom FROM callable WHERE sample = ?", [sample]
        ).fetchall()
    except duckdb.CatalogException:
        return None
    return {r[0] for r in rows} or None


def evaluate_sample(
    con: duckdb.DuckDBPyConnection, sample: str, panel: Panel
) -> list[dict[str, Any]]:
    """One row per panel entry. Every genotype is read through genotype_sites."""
    sex = get_sample(sample).sex
    keys: dict[tuple[str, int, str, str], int] = {}
    sites: list[Site] = []
    for e in panel.entries:
        for s in e.sites:
            k = (s.chrom, s.pos, s.ref, s.alt)
            if k not in keys:
                keys[k] = len(sites)
                sites.append(Site(s.chrom, s.pos, s.ref, s.alt, s.rsid))
    genos = genotype_sites(con, sample, sites)
    covered = covered_chroms(con, sample)
    # which copy each heterozygous allele of a multi-site rule is on, where reads or the VCF say so
    phase = phasing.lookup(con, sample, [(s.chrom, s.pos, s.ref, s.alt) for e in panel.entries if e.is_rule for s in e.sites])
    now = datetime.now(UTC).isoformat(timespec="seconds")
    rows = []
    for e in panel.entries:
        g = [genos[keys[(s.chrom, s.pos, s.ref, s.alt)]] for s in e.sites]
        res = evaluate_entry(e, g, sex=sex, covered_chroms=covered,
                             phase=[phase.get((s.chrom, s.pos, s.ref, s.alt)) for s in e.sites] if e.is_rule else None)
        rows.append({
            "entry_id": e.id,
            "category": e.category,
            "category_title": panel.categories[e.category],
            "title": e.title,
            "gene": e.gene,
            "rsids": e.rsids,
            "sites": "; ".join(f"{s.rsid} {s.label()}" for s in e.sites),
            "genotype": res.genotype,
            "diplotype": res.diplotype,
            "status": res.status,
            "result_label": res.label,
            "explanation": res.text,
            "evidence": e.evidence,
            "effect_note": e.effect,
            "population_note": e.population,
            "caveat": e.caveat,
            "sensitive": e.sensitive,
            "confident": res.confident,
            "notes": res.notes,
            "pmids": list(e.pmids),
            "panel_version": panel.version,
            "evaluated_at": now,
        })  # fmt: skip
    return rows


def write_rows(sample: str, rows: list[dict[str, Any]]) -> str:
    out_dir = LAKE / TABLE / f"sample={sample}"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{TABLE}.parquet"
    tmp = out.with_suffix(".tmp.parquet")
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), tmp, compression="zstd")
    os.replace(tmp, out)
    return str(out)


def run_sample(sample: str, panel: Panel | None = None) -> dict[str, Any]:
    panel = panel or load_panel()
    get_sample(sample)
    con = db.connect()
    if "calls" not in db.lake_datasets():
        raise RuntimeError("the lake has no calls table; run `genomemo ingest sample <id>` first")
    if not con.execute("SELECT count(*) > 0 FROM calls WHERE sample = ?", [sample]).fetchone()[0]:
        raise RuntimeError(
            f"{sample} has no calls in the lake; run `genomemo ingest sample {sample}` first"
        )
    rows = evaluate_sample(con, sample, panel)
    path = write_rows(sample, rows)
    by_status: dict[str, int] = {}
    for r in rows:
        by_status[r["status"]] = by_status.get(r["status"], 0) + 1
    summary = {
        "sample": sample,
        "panel": panel.id,
        "panel_version": panel.version,
        "panel_sha256": panel.sha256,
        "n_entries": len(rows),
        "n_confident": sum(r["confident"] for r in rows),
        "by_status": by_status,
        "path": path,
    }
    db.record_source(
        f"{TABLE}_{sample}",
        TABLE,
        version=panel.version,
        source=panel.path,
        n_rows=len(rows),
        details=summary,
    )
    return {**summary, "rows": rows}
