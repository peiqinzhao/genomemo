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
cyp21a2 <sample>    CYP21A2 (congenital adrenal hyperplasia), which its pseudogene CYP21A1P hides from a VCF: the copy
                    number, and leads to carrier status from the bases that tell the two apart (samtools only)
                    -> table cyp21a2 (about a second).
cftr-tract <sample> CFTR's intron 9 TG/T tract counted in the reads that span it: the second route to the 5T alleles
                    of panels/mild_alleles.yaml, whatever the caller's spelling -> table cftr_tract; run it before
                    `genomemo screen`, which reads it beside the VCF (under a second).
genedel <sample>    copy number of four genes that are often deleted outright, most of all in East Asians: CYP2A6
                    (the *4 deletion), GSTM1, GSTT1 and UGT2B17, from depth (samtools only) -> table gene_copies
                    (a few seconds).
repeats <sample>    size the disease-causing repeat expansions of panels/repeats.yaml (HTT, FMR1, DMPK, C9orf72, the
                    ataxia genes and others) with ExpansionHunter -> table repeats (under a minute).
phase <sample>      which heterozygous variants sit on the same copy of a chromosome, read from the reads that
                    span them (WhatsHap) -> tables phase, phase_summary. The clinical screen, the rare-variant
                    leads and the multi-site traits use it; run it before them (about an hour for a 30x genome).
exons <sample>      deletions and duplications of whole exons in 108 carrier-screening genes, from read depth
                    against a calibration of public genomes (samtools only) -> table exon_copies; run it before
                    `genomemo carrier run` (under a minute).
exons-count, exons-calibrate
                    rebuild that calibration: count one alignment file, then build the per-exon statistics from
                    the count tables of a panel of genomes.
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
def cyp21a2(sample_id: str) -> None:
    """CYP21A2 of one sample from its reads, by this project's own method: the copy number of the gene and its
    pseudogene CYP21A1P, and leads to carrier status of congenital adrenal hyperplasia -> table cyp21a2 (about a
    second)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .cyp21a2 import build_cyp21a2

    try:
        summary = build_cyp21a2(get_sample(sample_id))
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    console.print("[dim]Not a clinical test. The copy number is the solid part; a carrier pattern is a hint only, "
                  "\"cannot tell\" and no_call are no verdict, and none_seen is never \"not a carrier\". Confirmation: "
                  f"sequencing plus MLPA in a clinical laboratory. Raw output: data/results/cyp21a2/{sample_id}/[/dim]")


@app.command("cftr-tract")
def cftr_tract(sample_id: str) -> None:
    """CFTR's intron 9 TG/T tract of one sample, counted in the reads that span it -> table cftr_tract (under a
    second). The clinical screen reads it beside the VCF for the three 5T alleles of the mild list."""
    from ..config import get_sample
    from .cftr_tract import build_cftr_tract

    try:
        summary = build_cftr_tract(get_sample(sample_id))
    except (RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    shown = {k: summary.get(k) for k in ("sample", "status", "reasons", "alleles", "listed", "five_t_copies",
                                         "unlisted_short_t", "n_fragments", "n_other", "n_conflict", "n_low_mapq",
                                         "lod", "flags", "aligner", "problem", "seconds") if k in summary}  # fmt: skip
    print(json.dumps(shown, ensure_ascii=False, indent=1))
    console.print("[dim]Not a clinical test. A 5T reading is an inference from the reads (fairly certain at most); "
                  "no_call is no verdict, never \"no 5T\". Run `genomemo screen` next: it reads this beside the VCF. "
                  f"Raw output: data/results/cftr_tract/{sample_id}/[/dim]")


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


@app.command()
def exons(sample_id: str) -> None:
    """Deletions and duplications of whole exons in the carrier-screening genes of one sample, from read depth
    against the calibration of public genomes -> table exon_copies (under a minute; samtools only)."""
    from ..config import get_sample
    from .callable import ReferenceMismatch
    from .exoncnv import build_exons, sensitive_genes

    try:
        summary = build_exons(get_sample(sample_id))
    except (ReferenceMismatch, RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    # counts only, and without the sensitive genes (FMR1): the carrier page hides that row, so a count here
    # would give it away
    print(json.dumps({k: summary[k] for k in ("sample", "genes", "exons", "by_status", "by_finding", "aligner",
                                              "seconds")} | {"left_out_sensitive": sorted(sensitive_genes())},
                     ensure_ascii=False, indent=1))  # fmt: skip
    console.print("[dim]Copy numbers inferred from read depth, not a clinical test: a deletion needs MLPA or qPCR in "
                  "a clinical laboratory, an extra copy cannot be placed, and \"no change seen\" covers only the exons "
                  f"read. Run `genomemo carrier run {sample_id}` next. Raw output: data/results/exoncnv/{sample_id}/[/dim]")


@app.command("exons-count")
def exons_count(
    reads: Annotated[str, typer.Argument(help="An indexed CRAM or BAM aligned to GRCh38 (its reference is not checked here).")],
    out: Annotated[str, typer.Argument(help="Where to write the count table (TSV).")],
    from_lake: Annotated[bool, typer.Option("--from-lake", help="Count over a catalogue built from the lake's cds table (a first or a new calibration).")] = False,
) -> None:
    """Fragment counts per exon of the calibration's catalogue for one alignment file: the input of
    `exons-calibrate`. Counts only, no call."""
    from pathlib import Path

    from .exoncnv import count_file

    try:
        print(json.dumps(count_file(reads, Path(out), from_lake=from_lake), indent=1))
    except (RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e


@app.command("exons-calibrate")
def exons_calibrate(
    listing: Annotated[str, typer.Argument(help="One line per genome: path of its count table<TAB>male|female.")],
    pipeline: Annotated[str, typer.Option("--pipeline", help="The aligner and pipeline of the panel, for the header.")],
    out: Annotated[str | None, typer.Option("--out", help="Where to write (default: the calibration file in the package).")] = None,
    from_lake: Annotated[bool, typer.Option("--from-lake", help="Build a new exon catalogue from the lake's cds table first.")] = False,
) -> None:
    """Per-exon statistics of a panel of genomes (at least 20; about 100 were used) from their count tables ->
    the calibration file genomemo reads exons loads. The file holds aggregate numbers only, never a sample id."""
    from pathlib import Path

    from .exoncnv import CALIBRATION_PATH, calibrate

    try:
        got = calibrate(Path(listing), Path(out) if out else CALIBRATION_PATH, pipeline=pipeline, from_lake=from_lake)
    except (RuntimeError, ValueError, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps(got, indent=1))
