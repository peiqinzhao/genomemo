"""Polygenic scores: published scores from the PGS Catalog, placed against matched reference people.

fetch             download the panel's scoring files and metadata (panels/prs.yaml) from the PGS
                  Catalog into data/sources/pgs_catalog/GRCh38/ (about 140 MB; only PGS IDs are sent)
validate          check the panel against the downloaded files (numbers, licence, md5)
build             match the scores to 1000 Genomes and score its East Asian reference people (needs
                  `genomemo fetch 1000g`, `genomemo ancestry build` and plink2); writes prs_sites, prs_weights,
                  prs_scores
run <sample>      score one sample -> data/lake/prs/sample=<id>/
"""

from __future__ import annotations

import json
from typing import Annotated

import typer
from rich.console import Console

app = typer.Typer(add_completion=False, no_args_is_help=True, help=__doc__, rich_markup_mode=None)
console = Console()


@app.command()
def fetch() -> None:
    """Download the scoring files and metadata the panel needs, and check their md5."""
    from ..fetch import fetch as fetch_source
    from .panel import SOURCE_NAME, load_panel, md5_ok

    results = fetch_source(SOURCE_NAME)
    failed = {k: v for k, v in results.items() if v.startswith("FAILED")}
    _, scores = load_panel(lang="zh")
    bad = [s.pgs_id for s in scores if md5_ok(s.pgs_id) is False]
    print(json.dumps({"files": len(results), "failed": failed, "md5_mismatch": bad}, indent=1))
    if failed or bad:
        raise typer.Exit(1)


@app.command()
def validate() -> None:
    """Check panels/prs.yaml against the downloaded PGS Catalog files."""
    from .panel import validate as validate_panel

    out = validate_panel()
    print(json.dumps(out, ensure_ascii=False, indent=1))
    if out["problems"]:
        raise typer.Exit(1)


@app.command()
def build(
    keep_work: Annotated[bool, typer.Option(help="Keep the intermediate files under data/tmp/prs.")] = False,
) -> None:
    """Build the reference: match the scores to 1000 Genomes, score the reference people, validate."""
    from .build import build as build_reference

    out = build_reference(keep_work=keep_work)
    brief = {k: v for k, v in out.items() if k != "scores"}
    brief["scores"] = {
        p: {"matched_weight_share": v["matched_weight_share"], "n_sites": v["n_sites_matched"],
            "exact_max_diff_sd": v["exactness"]["max_diff_in_sd"], "loo_chi2_9df": v["calibration"]["loo_chi2_9df"],
            "pop_mean_range_raw": v["calibration"]["pop_mean_range_raw"],
            "pop_mean_range_adjusted": v["calibration"]["pop_mean_range_adjusted"],
            "pop_mean_range_chance_p95": (v["calibration"].get("pop_mean_range_chance") or {}).get("p95")}
        for p, v in out["scores"].items()
    }  # fmt: skip
    print(json.dumps(brief, ensure_ascii=False, indent=1))


@app.command()
def run(sample_id: str) -> None:
    """Score one sample and place it among the reference people."""
    from .run import ReferenceMissing, run_sample

    try:
        print(json.dumps(run_sample(sample_id), ensure_ascii=False, indent=1))
    except ReferenceMissing as e:
        # Not an error for `genomemo pipeline`: the reference is an optional, separate download.
        console.print(f"[yellow]prs skipped:[/yellow] {e}")
