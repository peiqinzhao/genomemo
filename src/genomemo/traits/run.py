"""Evaluate the traits panel for one sample and write it to the lake.

Output: data/lake/traits/sample=<id>/traits.parquet, one row per panel entry. `sample` is not
stored in the file; it comes from the hive path (the `traits` view adds it).

Two languages. The reader-facing text columns (`TEXT_COLUMNS`) hold the Chinese, exactly as before; each has a
sibling `<name>_en` (`EN_COLUMNS`) with the same result worded in English: the panel with panels/en/traits.yaml laid
over it (the Chinese text where that file has none) and evaluate.py's own sentences in English. Each entry is
evaluated once per language from the same genotypes and phase, and the run stops if the two evaluations differ in
anything but words (status, genotype, diplotype, confident). Readers call `localise_rows`, which puts the text of
the reader's language into the usual columns and drops the `_en` ones, so they see the schema they always saw; a
table written before the `_en` columns existed passes through unchanged (Chinese text).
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
from ..i18n import get_lang, normalise, use_lang
from .evaluate import evaluate_entry
from .panel import Panel, load_panel

TABLE = "traits"
TEXT_COLUMNS = ("title", "category_title", "result_label", "explanation", "effect_note", "population_note", "caveat",
                "notes")  # fmt: skip
EN_COLUMNS = tuple(f"{c}_en" for c in TEXT_COLUMNS)
SAME_IN_BOTH = ("status", "genotype", "diplotype", "confident")  # what the two languages must agree on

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
    # the same text in English (module docstring, "Two languages"); NULL in no row written by this version
    ("title_en", pa.string()),
    ("category_title_en", pa.string()),
    ("result_label_en", pa.string()),
    ("explanation_en", pa.string()),
    ("effect_note_en", pa.string()),
    ("population_note_en", pa.string()),
    ("caveat_en", pa.string()),
    ("notes_en", pa.list_(pa.string())),
])  # fmt: skip


def localise_rows(rows: list[dict[str, Any]], lang: str | None = None) -> list[dict[str, Any]]:
    """Rows of the `traits` table as a reader in `lang` (default: the language of the current request) sees them.

    English: each text column takes its `_en` value when that is present and not empty, else keeps the Chinese.
    Both languages: the `_en` keys are removed, so the rows have the columns they always had. Rows without any
    `_en` key (a table written before they existed) come back unchanged.
    """
    english = (normalise(lang) or get_lang()) == "en"
    out = []
    for r in rows:
        if not any(k in r for k in EN_COLUMNS):
            out.append(r)
            continue
        row = {k: v for k, v in r.items() if k not in EN_COLUMNS}
        if english:
            for c in TEXT_COLUMNS:
                en = r.get(f"{c}_en")
                if en is not None and (len(en) > 0 if isinstance(en, list | tuple) else str(en).strip() != ""):
                    row[c] = en
        out.append(row)
    return out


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
    con: duckdb.DuckDBPyConnection, sample: str, panel: Panel, panel_en: Panel | None = None
) -> list[dict[str, Any]]:
    """One row per panel entry. Every genotype is read through genotype_sites.

    `panel` is the Chinese panel and fills the usual columns; `panel_en` (default: `panel`, so only evaluate.py's
    own sentences change) fills the `_en` columns. Both are evaluated from the same genotypes and phase."""
    panel_en = panel_en or panel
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
        ph = [phase.get((s.chrom, s.pos, s.ref, s.alt)) for s in e.sites] if e.is_rule else None
        e_en = panel_en.entry(e.id)
        if [(s.chrom, s.pos, s.ref, s.alt) for s in e_en.sites] != [(s.chrom, s.pos, s.ref, s.alt) for s in e.sites]:
            raise RuntimeError(f"{e.id}: the English panel reads other sites than the Chinese one")
        with use_lang("zh"):
            res = evaluate_entry(e, g, sex=sex, covered_chroms=covered, phase=ph)
        with use_lang("en"):
            res_en = evaluate_entry(e_en, g, sex=sex, covered_chroms=covered, phase=ph)
        differ = [f for f in SAME_IN_BOTH if getattr(res, f) != getattr(res_en, f)]
        if differ:
            raise RuntimeError(f"{e.id}: the Chinese and English evaluations differ in {', '.join(differ)}")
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
            "title_en": e_en.title,
            "category_title_en": panel_en.categories[e.category],
            "result_label_en": res_en.label,
            "explanation_en": res_en.text,
            "effect_note_en": e_en.effect,
            "population_note_en": e_en.population,
            "caveat_en": e_en.caveat,
            "notes_en": res_en.notes,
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


def run_sample(sample: str, panel: Panel | None = None, panel_en: Panel | None = None) -> dict[str, Any]:
    """Evaluate and write one sample. `panel` is the Chinese panel (default: panels/traits.yaml, read in Chinese
    whatever GENOMEMO_LANG says); `panel_en` the same panel in English (default: read from `panel`'s file)."""
    panel = panel or load_panel(lang="zh")
    if panel_en is None:
        panel_en = load_panel(panel.path, lang="en") if panel.path.exists() else panel
    get_sample(sample)
    con = db.connect()
    if "calls" not in db.lake_datasets():
        raise RuntimeError("the lake has no calls table; run `genomemo ingest sample <id>` first")
    if not con.execute("SELECT count(*) > 0 FROM calls WHERE sample = ?", [sample]).fetchone()[0]:
        raise RuntimeError(
            f"{sample} has no calls in the lake; run `genomemo ingest sample {sample}` first"
        )
    rows = evaluate_sample(con, sample, panel, panel_en)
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
