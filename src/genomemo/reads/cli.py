"""Analyses that go back to the sequencing reads (CRAM or BAM).

callable <sample>   measure depth, look for alleles the VCF does not report, and write the regions where
                    "no variant record" means reference (needs mosdepth; a 30x genome takes about 40 minutes). Run it before
                    `genomemo ingest sample`; `genomemo pipeline` does so when the sample has a `cram`
                    and no `callable_bed`.
hla <sample>        type HLA class I and II from the reads with T1K -> table hla_types; `genomemo pgx run` then gives
                    HLA-A and HLA-B to PharmCAT (needs T1K; 10-25 minutes on a laptop).
cyp2d6 <sample>     call CYP2D6 with copy number and CYP2D6/CYP2D7 hybrids (Cyrius; PyPGx as a second opinion when
                    installed) -> table cyp2d6; `genomemo pgx run` then gives a confident call to PharmCAT (1-3 minutes).
smn <sample>        SMN1 and SMN2 copy numbers for spinal muscular atrophy carrier status (SMNCopyNumberCaller) -> table smn
                    (about 1 minute).
hba <sample>        alpha-thalassaemia deletions in the HBA1/HBA2 cluster (-α3.7, -α4.2, --SEA and others) and
                    triplications, from depth and read pairs on chr16 -> table hba (a few seconds).
gba1 <sample>       Gaucher-disease variants of GBA1 that its pseudogene GBAP1 hides from a VCF (p.Leu483Pro = L444P,
                    the recombinant alleles) and GBA1/GBAP1 copy changes (Gauchian) -> table gba1 (about 1 minute).
genedel <sample>    copy number of four genes that are often deleted outright, most of all in East Asians: CYP2A6
                    (the *4 deletion), GSTM1, GSTT1 and UGT2B17, from depth (samtools only) -> table gene_copies
                    (a few seconds).
repeats <sample>    size the disease-causing repeat expansions of panels/repeats.yaml (HTT, FMR1, DMPK, C9orf72, the
                    ataxia genes and others) with ExpansionHunter -> table repeats (under a minute).
phase <sample>      which heterozygous variants sit on the same copy of a chromosome, read from the reads that
                    span them (WhatsHap) -> tables phase, phase_summary. The clinical screen, the rare-variant
                    leads and the multi-site traits use it; run it before them (about an hour for a 30x genome).
"""

from __future__ import annotations

import json
from typing import Annotated

import typer
from rich.console import Console

app = typer.Typer(add_completion=False, no_args_is_help=True, help=__doc__, rich_markup_mode=None)
console = Console()


@app.command()
def callable(
    sample_id: str,
    jobs: Annotated[int | None, typer.Option(help="Chromosomes measured at once (default follows RAM).")] = None,
    keep_work: Annotated[bool, typer.Option(help="Keep mosdepth's raw output under data/tmp.")] = False,
    scan: Annotated[bool, typer.Option(help="Also leave out positions where the reads show an allele the VCF "
                                            "does not report (most of the run time; --no-scan skips it).")] = True,
    reuse_work: Annotated[bool, typer.Option(help="Reuse the measurements a --keep-work run left, without "
                                                  "reading the CRAM again.")] = False,
) -> None:
    """Callable regions of one sample, computed from its reads."""
    from ..config import get_sample
    from .callable import ReferenceMismatch, SexMismatch, build_callable

    try:
        summary = build_callable(get_sample(sample_id), jobs=jobs, keep_work=keep_work, scan=scan, reuse_work=reuse_work)
    except (ReferenceMismatch, SexMismatch, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    summary = {k: v for k, v in summary.items() if k != "per_chrom"}
    print(json.dumps(summary, ensure_ascii=False, indent=1))


@app.command()
def hla(
    sample_id: str,
    threads: Annotated[int | None, typer.Option(help="Threads for T1K (default: cores minus two).")] = None,
    unmapped: Annotated[bool, typer.Option(help="Also read the pairs with neither mate placed (--no-unmapped "
                                                "skips them; on a public genome they added 0.1% of the HLA reads).")] = True,
    keep_work: Annotated[bool, typer.Option(help="Keep the extracted reads under data/tmp and T1K's read files.")] = False,
) -> None:
    """HLA types of one sample (HLA-A, -B, -C, -DRB1, -DQA1, -DQB1, -DPA1, -DPB1), typed from its reads with T1K."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .hla import type_sample

    try:
        summary = type_sample(get_sample(sample_id), threads=threads, unmapped=unmapped, keep_work=keep_work)
    except (ReferenceMismatch, RuntimeError, ValueError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    from rich.table import Table

    table = Table(header_style="bold")
    for c in ["gene", "status", "allele 1", "allele 2", "quality", "why not typed"]:
        table.add_column(c, overflow="fold", max_width=70)
    for r in summary["rows"]:
        q = "/".join(str(x) for x in (r["quality1"], r["quality2"]) if x is not None)
        table.add_row(r["gene"], r["status"], r["allele1"] or "-", r["allele2"] or "-", q, "; ".join(r["reasons"]))
    console.print(table)
    console.print(f"[dim]T1K {summary['tool_version']}, IPD-IMGT/HLA {summary['database_version']}, "
                  f"{summary['seconds']} s. Not a clinical HLA test. Raw output: data/results/hla/{sample_id}/[/dim]")


@app.command()
def cyp2d6(
    sample_id: str,
    threads: Annotated[int, typer.Option(help="Threads for Cyrius's depth counting.")] = 1,
    second: Annotated[bool, typer.Option(help="Also run PyPGx when it is installed, and flag the call when it "
                                              "gives another phenotype (--no-second skips it).")] = True,
) -> None:
    """CYP2D6 diplotype of one sample, with copy number and hybrids, called from its reads."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .cyp2d6 import build_cyp2d6

    try:
        summary = build_cyp2d6(get_sample(sample_id), threads=threads, second=second)
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    console.print(f"[dim]Not a clinical test. Raw output: data/results/cyp2d6/{sample_id}/. "
                  f"Run `genomemo pgx run {sample_id}` to pass a confident call to PharmCAT.[/dim]")


@app.command()
def smn(sample_id: str) -> None:
    """SMN1 and SMN2 copy numbers of one sample (spinal muscular atrophy carrier status), from its reads with
    SMNCopyNumberCaller -> table smn (about 1 minute)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .smn import build_smn

    try:
        summary = build_smn(get_sample(sample_id))
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    console.print(f"[dim]Not a clinical test: a carrier or zero-copy result needs confirmation in a clinical lab "
                  f"(MLPA or qPCR). Raw output: data/results/smn/{sample_id}/[/dim]")


@app.command()
def hba(sample_id: str) -> None:
    """Alpha-thalassaemia deletions and triplications in the HBA1/HBA2 cluster of one sample, from its reads
    -> table hba (a few seconds)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .hba import build_hba

    try:
        summary = build_hba(get_sample(sample_id))
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    console.print(f"[dim]Not a clinical test: a deletion found here needs confirmation in a clinical lab (blood "
                  f"count, haemoglobin analysis, gap-PCR or MLPA). Raw output: data/results/hba/{sample_id}/[/dim]")


@app.command()
def gba1(sample_id: str) -> None:
    """GBA1 of one sample from its reads with Gauchian: the Gaucher-disease variants that the pseudogene GBAP1
    hides from a small-variant VCF, and GBA1/GBAP1 copy changes -> table gba1 (about 1 minute)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .gba1 import build_gba1

    try:
        summary = build_gba1(get_sample(sample_id))
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    console.print(f"[dim]Not a clinical test: a variant found here needs confirmation in a clinical lab (long-range "
                  f"PCR and sequencing, MLPA). Raw output: data/results/gba1/{sample_id}/[/dim]")


@app.command()
def genedel(sample_id: str) -> None:
    """Copy number of CYP2A6, GSTM1, GSTT1 and UGT2B17 of one sample, from the depth of its reads: the
    whole-gene deletions a small-variant VCF cannot show -> table gene_copies (a few seconds)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .genedel import build_genedel

    try:
        summary = build_genedel(get_sample(sample_id))
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    console.print(f"[dim]An inferred copy number, not a clinical test; a no_call is never \"two copies\". Raw output: "
                  f"data/results/genedel/{sample_id}/[/dim]")


@app.command()
def repeats(sample_id: str) -> None:
    """Size the repeat loci of panels/repeats.yaml in one sample's reads with ExpansionHunter and class every
    allele by the locus's published ranges -> table repeats (under a minute for a 30x genome)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .repeats import build_repeats

    try:
        summary = build_repeats(get_sample(sample_id))
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    # the per-locus results are not printed: most loci are sensitive (adult-onset disease nobody can prevent),
    # and a terminal shows them to whoever looks. They are in the table and, hidden by default, in the report.
    print(json.dumps({k: summary[k] for k in ("sample", "status_counts", "tool", "tool_version", "input", "seconds")},
                     ensure_ascii=False, indent=1))
    console.print("[dim]Sizes are inferred from short reads, not a clinical test: a normal result does not rule an "
                  "expansion out, an allele longer than a read is only \"at least\", and anything outside the normal "
                  f"range is a lead for a clinical laboratory. Results: table repeats and the report; raw output: "
                  f"data/results/repeats/{sample_id}/[/dim]")


@app.command()
def phase(
    sample_id: str,
    chromosome: Annotated[list[str] | None, typer.Option("--chromosome", "-c", help="Only these chromosomes (a trial run; the table then holds only them).")] = None,
) -> None:
    """Read-backed phasing of one sample with WhatsHap: which heterozygous variants are on the same copy
    -> tables phase and phase_summary. About an hour for a 30x genome (GENOMEMO_PHASE_JOBS chromosomes at once,
    about 1 GB each)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .phase import build_phase

    try:
        summary = build_phase(get_sample(sample_id), only=chromosome)
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    summary.pop("per_chromosome", None)
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    console.print("[dim]Phase reaches as far as the reads do (about a kilobase): two variants further apart stay "
                  f"\"unknown\", never cis or trans. Raw output: data/results/phase/{sample_id}/[/dim]")
