"""Traits panel: validate the panel, evaluate a sample, check a trio.

validate          REF vs GRCh38, normalisation, rsID -> stored allele, palindromic SNVs; the English file
run <sample>      evaluate every entry and write data/lake/traits/sample=<id>/ (Chinese and English text)
trio <child>      Mendelian consistency of panel genotypes against the registered parents
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Annotated, Any

import typer
from rich.console import Console
from rich.table import Table

from .. import db
from ..config import get_sample
from .panel import PANEL_PATH, PanelError, load_panel

app = typer.Typer(add_completion=False, no_args_is_help=True, help=__doc__, rich_markup_mode=None)
console = Console()

PanelOpt = Annotated[Path, typer.Option("--panel", help="Panel YAML.")]
JsonOpt = Annotated[bool, typer.Option("--json", help="Machine-readable output.")]


def _print(columns: list[str], rows: list[list[Any]], as_json: bool = False) -> None:
    if as_json:
        print(json.dumps([dict(zip(columns, r)) for r in rows], ensure_ascii=False, default=str))
        return
    if not console.is_terminal:
        print("\t".join(columns))
        for r in rows:
            print(
                "\t".join(
                    "" if v is None else str(v).replace("\t", " ").replace("\n", " ") for v in r
                )
            )
        print(f"# {len(rows)} row(s)")
        return
    table = Table(header_style="bold")
    for c in columns:
        table.add_column(c, overflow="fold", max_width=70)
    for r in rows:
        table.add_row(*["" if v is None else str(v) for v in r])
    console.print(table)


def _load(path: Path, lang: str = "zh"):
    try:
        return load_panel(path, lang=lang)
    except PanelError as e:
        console.print(f"[red]Panel schema error:[/red] {e}")
        raise typer.Exit(2) from e


@app.command()
def validate(
    panel: PanelOpt = PANEL_PATH,
    offline: Annotated[bool, typer.Option(help="Resolve rsIDs from local tables only.")] = False,
    as_json: JsonOpt = False,
) -> None:
    """Check the panel against GRCh38 and dbSNP (via Ensembl), and its English file; exit 1 on any failure."""
    from .checks import english_findings, validate_panel

    p = _load(panel)
    findings = validate_panel(db.connect(), p, offline=offline)
    english = english_findings(panel)  # listed after the Chinese checks, counted on their own line
    rows = [[f.level, f.entry_id, f.rsid, f.check, f.message] for f in [*findings, *english]]
    _print(["level", "entry", "rsid", "check", "message"], rows, as_json)
    n_sites = sum(len(e.sites) for e in p.entries)
    n_fail = sum(f.level == "fail" for f in findings)
    n_pal = sum(f.check == "palindromic" for f in findings)
    if not as_json:
        cats = {c: sum(e.category == c for e in p.entries) for c in p.categories}
        console.print(f"{p.id} v{p.version}: {len(p.entries)} entries, {n_sites} sites; "
                      f"{n_fail} failure(s), {n_pal} palindromic site(s) to check by hand")  # fmt: skip
        console.print("by category: " + ", ".join(f"{c} {n}" for c, n in cats.items()))
        if not any(f.level == "info" for f in english):  # with no English file the info row above says so
            console.print(f"English text: {sum(f.level == 'fail' for f in english)} problem(s)")
    if n_fail or any(f.level == "fail" for f in english):
        raise typer.Exit(1)


@app.command()
def run(
    sample: str,
    panel: PanelOpt = PANEL_PATH,
    as_json: JsonOpt = False,
) -> None:
    """Evaluate the panel for one sample and write the `traits` lake table."""
    from .run import run_sample

    get_sample(sample)
    out = run_sample(sample, _load(panel), _load(panel, "en"))
    rows = out.pop("rows")
    if as_json:
        print(json.dumps({**out, "rows": rows}, ensure_ascii=False, default=str))
        return
    cols = ["entry_id", "gene", "genotype", "diplotype", "status", "result_label", "confident"]
    _print(cols, [[r[c] for c in cols] for r in rows])
    console.print(
        f"{out['n_entries']} entries, {out['n_confident']} confident; by status {out['by_status']}"
    )
    console.print(f"wrote {out['path']}")


@app.command()
def trio(
    child: str,
    father: Annotated[str | None, typer.Option(help="Default: the father in samples.toml.")] = None,
    mother: Annotated[str | None, typer.Option(help="Default: the mother in samples.toml.")] = None,
    panel: PanelOpt = PANEL_PATH,
    as_json: JsonOpt = False,
) -> None:
    """Check that the child's panel genotypes are one allele from each parent; exit 1 on violations."""
    from .checks import trio_check

    s = get_sample(child)
    father, mother = father or s.father, mother or s.mother
    if not father or not mother:
        console.print(f"[red]{child} has no registered parents; pass --father and --mother.[/red]")
        raise typer.Exit(2)
    rows = trio_check(db.connect(), _load(panel), child, father, mother)
    cols = ["entry_id", "rsid", "level", "child", "father", "mother", "verdict", "reason"]
    _print(cols, [[r[c] for c in cols] for r in rows], as_json)
    n_bad = sum(r["verdict"] == "violation" for r in rows)
    if not as_json:
        counts = {
            v: sum(r["verdict"] == v for r in rows) for v in ("ok", "violation", "not_checked")
        }
        console.print(f"trio {child} (father {father}, mother {mother}): {counts}")
    if n_bad:
        raise typer.Exit(1)


if __name__ == "__main__":
    app()
