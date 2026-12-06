"""Ancestry: build the reference once, then place each sample.

build             choose the panel sites and extract the reference people (needs `genomemo fetch 1000g`,
                  `genomemo fetch wbbc` and plink2); about ten minutes, writes ancestry_sites, ancestry_ref
run <sample>      place one sample -> data/lake/ancestry/sample=<id>/
"""

from __future__ import annotations

import json
from typing import Annotated

import typer
from rich.console import Console

app = typer.Typer(add_completion=False, no_args_is_help=True, help=__doc__, rich_markup_mode=None)
console = Console()


@app.command()
def build(
    keep_work: Annotated[bool, typer.Option(help="Keep the intermediate files under data/tmp/ancestry.")] = False,
) -> None:
    """Build the ancestry reference from the 1000 Genomes and WBBC downloads."""
    from .panel import build as build_reference

    print(json.dumps(build_reference(keep_work=keep_work), ensure_ascii=False, indent=1))


@app.command()
def run(sample_id: str) -> None:
    """Place one sample among the reference populations."""
    from .run import ReferenceMissing, run_sample

    try:
        print(json.dumps(run_sample(sample_id), ensure_ascii=False, indent=1))
    except ReferenceMissing as e:
        # Not an error for `genomemo pipeline`: the reference is an optional, separate download.
        console.print(f"[yellow]ancestry skipped:[/yellow] {e}")
