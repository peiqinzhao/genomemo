"""Traits and well-known variants: a curated panel read through `genotype_sites`.

panel.py     load panels/traits.yaml and validate its schema
evaluate.py  site calls -> readings, including multi-site haplotype rules
run.py       evaluate one sample and write data/lake/traits/sample=<id>/traits.parquet
checks.py    reference / rsID checks for the panel, trio consistency for test samples
cli.py       Typer app: validate, run, trio
"""

from .panel import PANEL_PATH, Entry, Panel, load_panel

__all__ = ["PANEL_PATH", "Entry", "Panel", "load_panel"]
