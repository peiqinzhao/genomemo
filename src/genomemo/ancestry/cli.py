"""Ancestry: build the reference once, then place each sample.

build             choose the panel sites and extract the reference people (needs `genomemo fetch 1000g`,
                  `genomemo fetch wbbc` and plink2); about ten minutes, writes ancestry_sites, ancestry_ref
run <sample>      place one sample -> data/lake/ancestry/sample=<id>/
build-groups      once, after `build`: a wider set of reference groups from gnomAD's HGDP + 1000 Genomes
                  callset (needs `genomemo fetch hgdp_1kgp`, bcftools and plink2; about 15 minutes, of which
                  10 are a region query over the network) -> ancestry_groups, ancestry_group_ref
groups <sample>   which of those reference groups the genome is most similar to -> ancestry_group_match
haplogroups <sample>   the maternal line (mitochondrial DNA, Haplogrep 3) and the paternal line (Y chromosome,
                  Yleaf) -> data/lake/haplogroups/sample=<id>/. Needs neither the reference above nor plink2.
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


@app.command("build-groups")
def build_groups(
    keep_work: Annotated[bool, typer.Option(help="Keep the intermediate files under data/tmp/ancestry_groups.")] = False,
) -> None:
    """Build the wider set of reference groups (gnomAD HGDP + 1000 Genomes). Leaves the reference of `build` alone."""
    from .groups import SourceMissing, build

    try:
        print(json.dumps(build(keep_work=keep_work), ensure_ascii=False, indent=1))
    except SourceMissing as e:
        console.print(f"[yellow]reference groups skipped:[/yellow] {e}")


@app.command()
def groups(sample_id: str) -> None:
    """Which of the wider reference groups this genome is most similar to (a cluster, or "unclear")."""
    from .groups import ReferenceMissing, run_sample

    try:
        print(json.dumps(run_sample(sample_id), ensure_ascii=False, indent=1))
    except ReferenceMissing as e:
        # Not an error for `genomemo pipeline`: the extension is an optional, separate step.
        console.print(f"[yellow]reference groups skipped:[/yellow] {e}")


@app.command()
def haplogroups(
    sample_id: str,
    input: Annotated[
        str,
        typer.Option(help="Where the Y chromosome is read from: auto (the reads when the sample has a CRAM, else the VCF), reads, vcf."),
    ] = "auto",
) -> None:
    """Maternal (mtDNA) and paternal (Y) haplogroups: one line of ancestors each, not a place and not a share."""
    from ..config import get_sample
    from .haplogroups import build_haplogroups

    if input not in ("auto", "reads", "vcf"):
        raise typer.BadParameter("input must be auto, reads or vcf")
    print(json.dumps(build_haplogroups(get_sample(sample_id), input=input), ensure_ascii=False, indent=1))
