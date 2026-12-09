"""Traits and well-known variants: a curated panel read through `genotype_sites`.

panel.py     load panels/traits.yaml and validate its schema
evaluate.py  site calls -> readings, including multi-site haplotype rules
run.py       evaluate one sample and write data/lake/traits/sample=<id>/traits.parquet (text in Chinese and,
             in the `_en` columns, English; `localise_rows` gives a reader its language)
checks.py    reference / rsID checks for the panel, trio consistency for test samples
cli.py       Typer app: validate, run, trio
"""

from typing import Any

from .panel import PANEL_PATH, Entry, Panel, load_panel


def localise_rows(rows: list[dict[str, Any]], lang: str | None = None) -> list[dict[str, Any]]:
    """Rows of the `traits` table in the reader's language, with the schema readers always saw (run.localise_rows)."""
    from .run import localise_rows as localise

    return localise(rows, lang)


__all__ = ["PANEL_PATH", "Entry", "Panel", "load_panel", "localise_rows"]
