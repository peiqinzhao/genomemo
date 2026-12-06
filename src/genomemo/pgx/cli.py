"""PGx commands. Mounted into `genomemo` by the CLI owner, e.g. `app.add_typer(pgx_app, name="pgx")`.

  run HG005        build the PharmCAT input (callable-aware 0/0 fills), run PharmCAT 3.x,
                   write pgx_genes / pgx_drugs / pgx_positions for the sample
"""

from __future__ import annotations

import json
from typing import Annotated

import typer
from rich.console import Console

app = typer.Typer(add_completion=False, no_args_is_help=True, help=__doc__, rich_markup_mode=None)
console = Console()


@app.callback()
def _group() -> None:
    """Pharmacogenomics with PharmCAT."""
    # A callback keeps `run` a subcommand even while it is the only one (Typer would
    # otherwise collapse a single-command app into that command).


@app.command()
def run(
    sample: Annotated[str, typer.Argument(help="Sample id from data/samples.toml (must be ingested).")],
    version: Annotated[str | None, typer.Option(help="PharmCAT release under data/sources/pharmcat/ (default: newest).")] = None,
    as_json: Annotated[bool, typer.Option("--json", help="Print the run summary as JSON only.")] = False,
) -> None:
    """Run PharmCAT for one sample and load the results into the lake."""
    from .. import db
    from .run import run_sample

    summary = run_sample(sample, version)
    if as_json:
        print(json.dumps(summary, indent=2, default=str))
        return
    console.print(
        f"[bold]{sample}[/bold]: PharmCAT {summary['pharmcat_version']}, {summary['n_positions']} positions, "
        f"{summary['n_filled_ref']} filled as 0/0 (callable, no record); input states {summary['input_states']}"
    )
    rows = db.connect().execute(
        """
        SELECT gene, status, coalesce(diplotype, '-'), coalesce(phenotype, ''), n_missing, n_positions
        FROM pgx_genes WHERE sample = ? ORDER BY status = 'not_called', gene
        """,
        [sample],
    ).fetchall()
    from rich.table import Table

    table = Table(header_style="bold")
    for c in ["gene", "status", "diplotype", "phenotype", "missing/positions"]:
        table.add_column(c, overflow="fold", max_width=60)
    for gene, status, dip, pheno, n_miss, n_pos in rows:
        table.add_row(gene, status, dip, pheno, f"{n_miss}/{n_pos}")
    console.print(table)
    console.print(
        f"[dim]{summary['n_drug_rows_matched']} matched drug recommendations "
        f"({summary['n_drug_rows_actionable']} flagged actionable). Raw output: {summary['results_dir']}[/dim]"
    )


if __name__ == "__main__":
    app()
