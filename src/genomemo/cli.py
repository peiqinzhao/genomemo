"""`genomemo`: the command-line entry point. Built for quick, scriptable questions.

  genomemo samples                     registered samples and what has been ingested
  genomemo ingest sample HG005         VCF -> lake
  genomemo ingest clinvar              ClinVar VCF -> lake
  genomemo tables [name]               views in the lake, or the columns of one
  genomemo sql "SELECT ..."            run SQL against the lake
  genomemo site chr12:111803962 G A    genotype at one variant (callable-aware)
  genomemo rs rs671                    resolve an rsID, then report the genotype
  genomemo db                    write data/genome.duckdb for the duckdb CLI
"""

from __future__ import annotations

import json
import re
from typing import Annotated, Any

import typer
from rich.console import Console
from rich.table import Table

from . import db
from .config import get_sample, load_samples
from .genotype import Site, genotype_sites

app = typer.Typer(
    add_completion=False, no_args_is_help=True, rich_markup_mode=None,
    help="genomemo: query your own genome locally. Start with `genomemo samples`, `genomemo tables`, `genomemo rs <rsid>`.",
)
ingest_app = typer.Typer(add_completion=False, no_args_is_help=True, help="Load source files into the lake.")
app.add_typer(ingest_app, name="ingest")
console = Console()

SampleOpt = Annotated[str | None, typer.Option("--sample", "-s", help="Sample id (default: all samples).")]
JsonOpt = Annotated[bool, typer.Option("--json", help="Machine-readable output.")]


def _cell(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def _print_rows(columns: list[str], rows: list[tuple], as_json: bool, max_width: int | None = 60) -> None:
    if as_json:
        print(json.dumps([dict(zip(columns, r)) for r in rows], ensure_ascii=False, default=str))
        return
    if not console.is_terminal:
        # Piped or captured (scripts, agents): compact tab-separated text, long cells cut.
        print("\t".join(columns))
        for r in rows:
            cells = [_cell(v).replace("\t", " ").replace("\n", " ") for v in r]
            print("\t".join(c if len(c) <= 160 else c[:157] + "..." for c in cells))
        print(f"# {len(rows)} row(s)")
        return
    table = Table(show_lines=False, header_style="bold")
    for c in columns:
        table.add_column(c, overflow="fold", max_width=max_width)
    for r in rows:
        table.add_row(*[_cell(v) for v in r])
    console.print(table)
    console.print(f"[dim]{len(rows)} row(s)[/dim]")


def _samples(sample: str | None) -> list[str]:
    if sample:
        get_sample(sample)
        return [sample]
    return list(load_samples())


@app.command()
def samples(as_json: JsonOpt = False) -> None:
    """Registered samples and their ingest status."""
    con = db.connect()
    ingested: dict[str, int] = {}
    in_lake: set[str] = set()
    try:
        ingested = dict(con.execute("SELECT sample, count(*) FROM calls GROUP BY 1").fetchall())
        in_lake = {r[0] for r in con.execute("SELECT DISTINCT sample FROM callable").fetchall()}
    except Exception:  # noqa: BLE001, S110  (nothing ingested yet: list the registered samples anyway)
        pass

    def regions(s) -> str:
        # what the lake holds, whether the regions came with the VCF (a BED) or were computed from the reads
        if s.id in in_lake:
            return "yes"
        return "registered, not in the lake" if s.callable_bed or s.gvcf or s.cram else "no"

    rows = [(s.id, s.label, s.sex, s.role, ingested.get(s.id), regions(s)) for s in load_samples().values()]
    _print_rows(["sample", "label", "sex", "role", "calls_in_lake", "callable_regions"], rows, as_json)


@ingest_app.command("sample")
def ingest_sample_cmd(sample_id: str) -> None:
    """Normalise a sample's VCF and write its calls and callable regions to the lake."""
    from .ingest.sample import ingest_sample

    stats = ingest_sample(get_sample(sample_id))
    print(json.dumps(stats, indent=2))


@ingest_app.command("gvcf")
def ingest_gvcf_cmd(
    sample_id: str,
    jobs: Annotated[int | None, typer.Option(help="Chromosomes read at once (default: up to 6).")] = None,
    keep_work: Annotated[bool, typer.Option(help="Keep the per-chromosome files under data/tmp.")] = False,
) -> None:
    """Callable regions of one sample, read from the reference blocks of its gVCF (`gvcf` in samples.toml).

    Better than computing them from the reads, when the sequencing company ships a gVCF of the same run.
    Run it before `genomemo ingest sample`; `genomemo pipeline` does.
    """
    from .ingest.gvcf import DifferentRun, NotAGvcf, build_callable
    from .reads.callable import SexMismatch

    try:
        summary = build_callable(get_sample(sample_id), jobs=jobs, keep_work=keep_work)
    except (NotAGvcf, DifferentRun, SexMismatch, FileNotFoundError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e
    print(json.dumps({k: v for k, v in summary.items() if k != "per_chrom"}, ensure_ascii=False, indent=1))


@ingest_app.command("clinvar")
def ingest_clinvar_cmd() -> None:
    """Load the newest ClinVar VCF under data/sources/clinvar/<date>/."""
    from .ingest.clinvar import ingest_clinvar

    print(json.dumps(ingest_clinvar(), indent=2))


@ingest_app.command("genes")
def ingest_genes_cmd() -> None:
    """Build genes / transcripts / cds from the Ensembl GFF3 (canonical transcripts)."""
    from .ingest.genes import ingest_genes

    print(json.dumps(ingest_genes(), indent=2))


@ingest_app.command("csq")
def ingest_csq_cmd() -> None:
    """Annotate the consequence of every variant carried by any sample (bcftools csq)."""
    from .ingest.genes import annotate_consequences

    print(json.dumps(annotate_consequences(), indent=2))


@ingest_app.command("csq-all")
def ingest_csq_all_cmd() -> None:
    """Consequences of every carried variant on every Ensembl transcript (coding/splice rows) -> `csq_all`."""
    from .ingest.csq_all import annotate_all_transcripts

    print(json.dumps(annotate_all_transcripts(), indent=2))


@ingest_app.command("regions")
def ingest_regions_cmd() -> None:
    """GIAB stratifications: segmental duplications and low-mappability stretches -> `hard_to_map`; tandem
    repeats and homopolymers -> `tandem_repeats` (after `genomemo fetch giab_strat`)."""
    from .ingest.regions import ingest_regions

    print(json.dumps(ingest_regions(), indent=2, default=str))


@ingest_app.command("sv")
def ingest_sv_cmd(sample_id: str) -> None:
    """The provider's SV and CNV VCFs -> `sv`, `cnv_ref_segments`, `sv_genes`, `sv_regions` (import only)."""
    from .ingest.sv import build_sv, summary_json

    s = get_sample(sample_id)
    if s.sv_vcf is None and s.cnv_vcf is None:
        raise typer.BadParameter(f"{sample_id}: no `sv_vcf` or `cnv_vcf` in data/samples.toml")
    for path in (s.sv_vcf, s.cnv_vcf):
        if path is not None and not path.exists():
            raise typer.BadParameter(f"{sample_id}: {path.name} is registered but the file does not exist")
    stats = build_sv(sample_id, s.sv_vcf, s.cnv_vcf)
    if not stats["population_sources"]:
        console.print("[yellow]No structural-variant frequencies in the lake: every event reads `not_assessed`. "
                      "`genomemo fetch` clingen_regions, gnomad_sv and 1kg_sv, then `genomemo ingest sv-reference` "
                      "and this command again.[/yellow]")
    print(summary_json(stats))


@ingest_app.command("sv-reference")
def ingest_sv_reference_cmd() -> None:
    """ClinGen regions and SV frequencies (gnomAD-SV v4.1, 1000 Genomes) -> `clingen_regions`, `sv_popfreq`."""
    from .ingest.sv import POP_DOWNLOADS, build_clingen_regions, build_popfreq, summary_json

    out: dict[str, object] = {}
    missing: list[str] = []
    for name, build in (("clingen_regions", build_clingen_regions),
                        *((source, lambda source=source: build_popfreq(source)) for source in POP_DOWNLOADS)):
        try:
            out[name] = build()
        except FileNotFoundError as e:  # a source that was not downloaded: built without it, and said so
            missing.append(str(e))
    print(summary_json(out))
    for line in missing:
        console.print(f"[yellow]skipped: {line}[/yellow]")
    if not out:
        raise typer.Exit(1)


@ingest_app.command("constraint")
def ingest_constraint_cmd() -> None:
    """ClinGen dosage sensitivity and gnomAD v4.1 constraint -> `gene_dosage`, `gene_constraint`."""
    from .ingest.constraint import ingest_constraint

    print(json.dumps(ingest_constraint(), indent=2, default=str))


@ingest_app.command("erepo")
def ingest_erepo_cmd() -> None:
    """ClinGen expert panels' P/LP classifications with the mode of inheritance each was made for -> `panel_moi`
    (after `genomemo fetch clingen_erepo`; the screen reads it)."""
    from .ingest.erepo import ExportError, ingest_erepo

    try:
        print(json.dumps(ingest_erepo(), indent=2, default=str))
    except (FileNotFoundError, ExportError) as e:
        console.print(f"[red]{e}[/red]")
        raise typer.Exit(1) from e


@ingest_app.command("freq")
def ingest_freq_cmd() -> None:
    """Population frequencies (gnomAD v4.1, WBBC) for alleles in calls and ClinVar -> `freq`."""
    from .ingest.freq import ingest_freq

    print(json.dumps(ingest_freq(), indent=2))


@ingest_app.command("alphamissense")
def ingest_alphamissense_cmd() -> None:
    """AlphaMissense scores for missense alleles in calls and ClinVar -> `alphamissense`."""
    from .ingest.alphamissense import ingest_alphamissense

    print(json.dumps(ingest_alphamissense(), indent=2))


@ingest_app.command("splice")
def ingest_splice_cmd(
    jobs: Annotated[int | None, typer.Option(help="SpliceAI processes at once (default: GENOMEMO_SPLICE_JOBS, else from RAM and cores).")] = None,
) -> None:
    """SpliceAI, run locally, on the rare alleles any sample carries in a disease gene -> `splice_pred` (incremental:
    an allele already scored with the same tool version, window and gene annotation is not scored again)."""
    from .ingest.splice import ToolMissing, ingest_splice

    try:
        print(json.dumps(ingest_splice(n_jobs=jobs), indent=2))
    except ToolMissing as e:
        console.print(f"[yellow]{e}[/yellow]")
        raise typer.Exit(1) from None


@ingest_app.command("genelists")
def ingest_genelists_cmd() -> None:
    """Load ACMG SF v3.3 and GenCC into acmg_sf / gene_disease / gene_moi."""
    from .ingest.genelists import ingest_genelists

    print(json.dumps(ingest_genelists(), indent=2))


@app.command()
def screen(sample: SampleOpt = None, as_json: JsonOpt = False) -> None:
    """Run the ClinVar clinical screen and write the `findings` table."""
    from .screen import run_screen

    results = [run_screen(s) for s in _samples(sample)]
    if as_json:
        print(json.dumps(results))
        return
    for r in results:
        print(f"{r['sample']}: {r['n_findings']} findings  {r['by_tier']}")


@app.command()
def gene(
    symbol: str,
    sample: SampleOpt = None,
    as_json: JsonOpt = False,
) -> None:
    """What the data says about one gene: coverage, carried variants, ClinVar context."""
    from .queries import gene_report

    con = db.connect()
    report = gene_report(con, symbol, _samples(sample))
    if report is None:
        console.print(f"[red]Gene {symbol!r} not found in Ensembl gene models.[/red]")
        raise typer.Exit(1)
    if as_json:
        print(json.dumps(report, ensure_ascii=False, default=str))
        return
    g = report["gene"]
    print(f"{g['symbol']} ({g['gene_id']}, {g['biotype']}) {g['chrom']}:{g['start_pos']}-{g['end_pos']} "
          f"strand {g['strand']}; transcript {g['canonical_transcript']}"
          f"{' (MANE Select)' if g['has_mane_select'] else ''}")  # fmt: skip
    if g.get("description"):
        print(g["description"])
    cov_cols = ["sample", "cds_bp", "cds_callable_pct", "plp_known", "plp_assessable", "n_variants_in_gene"]
    _print_rows(cov_cols, [tuple(s[c] for c in cov_cols) for s in report["samples"]], False)
    first = report["samples"][0] if report["samples"] else {}
    if first.get("paralog"):
        print(f"# {first['paralog_cds_bp']} coding bases and {first['plp_in_paralog']} ClinVar P/LP alleles lie in sequence "
              f"nearly identical to {first['paralog']}: no record there is unknown, not reference (counted as not callable).")
    if first.get("misread"):
        print(f"# {first['misread_cds_bp']} coding bases and {first['plp_in_misread']} ClinVar P/LP alleles lie in "
              f"{first['misread']}, which short reads often misread: no record there is unknown, not reference "
              "(counted as not callable).")
    var_cols = ["pos", "ref", "alt", "zygosity", "consequence", "impact", "aa_change", "rsid", "clinvar_sig",
                "clinvar_stars", "clinvar_conditions", "gq", "in_callable"]  # fmt: skip
    for s in report["samples"]:
        print(f"\n[{s['sample']}] protein-altering, splice or ClinVar-noted variants:")
        _print_rows(var_cols, [tuple(v[c] for c in var_cols) for v in s["variants"]], False)


@app.command()
def tables(name: Annotated[str | None, typer.Argument(help="Show the columns of this view.")] = None) -> None:
    """List the views in the lake, or describe one."""
    con = db.connect()
    if name:
        rows = con.execute(f'DESCRIBE "{name}"').fetchall()
        _print_rows(["column", "type"], [(r[0], r[1]) for r in rows], False)
        return
    rows = []
    for (view,) in con.execute(
        "SELECT table_name FROM information_schema.tables WHERE table_schema = 'main' ORDER BY 1"
    ).fetchall():
        n = con.execute(f'SELECT count(*) FROM "{view}"').fetchone()[0]
        cols = [r[0] for r in con.execute(f'DESCRIBE "{view}"').fetchall()]
        rows.append((view, n, ", ".join(cols)))
    _print_rows(["view", "rows", "columns"], rows, False, max_width=90)


@app.command()
def sql(
    query: str,
    as_json: JsonOpt = False,
    limit: Annotated[int, typer.Option(help="Maximum rows to print (0 = no limit).")] = 200,
) -> None:
    """Run a SQL query against the lake (DuckDB dialect)."""
    con = db.connect()
    cur = con.execute(query)
    if cur.description is None:
        console.print("[dim]ok[/dim]")
        return
    columns = [d[0] for d in cur.description]
    rows = cur.fetchall() if limit == 0 else cur.fetchmany(limit + 1)
    truncated = limit and len(rows) > limit
    _print_rows(columns, rows[:limit] if limit else rows, as_json)
    if truncated and not as_json:
        console.print(f"[yellow]Output cut at {limit} rows; pass --limit 0 for all.[/yellow]")


def _report_sites(sites: list[Site], sample: str | None, as_json: bool, extra: dict[str, Any] | None = None) -> None:
    con = db.connect()
    from .reads.cftr_tract import site_note

    results = []
    for sid in _samples(sample):
        for r in genotype_sites(con, sid, sites):
            results.append({"sample": sid, **r})
            note = site_note(con, sid, r["chrom"], r["pos"], r["ref"])
            if note:
                results[-1]["tract"] = note
    clinvar = []
    for s in sites:
        try:
            clinvar += con.execute(
                "SELECT chrom, pos, ref, alt, gene, sig, stars, conditions, rsid FROM clinvar "
                "WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ?",
                [s.chrom, s.pos, s.ref, s.alt],
            ).fetchall()
        except Exception:  # noqa: BLE001, S110  (no clinvar table yet: the genotype is still worth printing)
            pass
    if as_json:
        print(json.dumps({**(extra or {}), "genotypes": results, "clinvar": clinvar}, ensure_ascii=False, default=str))
        return
    cols = ["sample", "chrom", "pos", "ref", "alt", "status", "genotype", "confident", "gt", "dp", "gq", "vaf", "notes"]
    _print_rows(cols, [tuple("; ".join(r[c]) if c == "notes" else r[c] for c in cols) for r in results], False)
    for r in results:  # CFTR's 5T tract: the genotype above reads the VCF only (reads/cftr_tract.py)
        if r.get("tract"):
            console.print(f"[yellow]{r['sample']}: {r['tract']['text']}[/yellow]")
    if clinvar:
        console.print("[bold]ClinVar at these alleles[/bold]")
        _print_rows(["chrom", "pos", "ref", "alt", "gene", "sig", "stars", "conditions", "rsid"], clinvar, False)


@app.command()
def site(
    locus: Annotated[str, typer.Argument(help="chrom:pos, e.g. chr12:111803962")],
    ref: str,
    alt: str,
    sample: SampleOpt = None,
    as_json: JsonOpt = False,
) -> None:
    """Genotype at one variant. Alleles are normalised against the reference first."""
    from .rsid import normalise

    m = re.fullmatch(r"(chr)?([0-9XYM]+|MT):([0-9,]+)", locus)
    if not m:
        raise typer.BadParameter("Expected chrom:pos, e.g. chr12:111803962")
    chrom = "chrM" if m.group(2) in ("M", "MT") else f"chr{m.group(2)}"
    sites = normalise([Site(chrom, int(m.group(3).replace(",", "")), ref.upper(), alt.upper())])
    _report_sites(sites, sample, as_json)


@app.command()
def rs(
    rsid: str,
    sample: SampleOpt = None,
    offline: Annotated[bool, typer.Option(help="Use only local tables; no Ensembl lookup.")] = False,
    as_json: JsonOpt = False,
) -> None:
    """Resolve an rsID to GRCh38 alleles and report the genotype for each ALT allele."""
    from .rsid import resolve

    con = db.connect()
    sites, source = resolve(con, rsid, offline=offline)
    if not sites:
        console.print(f"[red]{rsid}: no GRCh38 mapping found ({source}).[/red]")
        raise typer.Exit(1)
    if not as_json:
        console.print(f"[dim]{rsid} resolved via {source}: {len(sites)} ALT allele(s)[/dim]")
    _report_sites(sites, sample, as_json, {"rsid": rsid, "resolved_via": source})


@app.command()
def fetch(
    name: Annotated[str | None, typer.Argument(help="Source to download; omit to list the catalog.")] = None,
    update: Annotated[bool, typer.Option("--update", help="Fetch a new copy of a dated source (clinvar).")] = False,
) -> None:
    """Download a public knowledge base into data/sources/ (resumable)."""
    from .fetch import CATALOG
    from .fetch import fetch as do_fetch

    if name is None:
        rows = []
        for s in CATALOG.values():
            have = sum(1 for rel in s.files if (s.dir / rel).exists())
            version = (s.newest().name if s.newest() else "not downloaded") if s.dated else s.version
            rows.append((s.name, version, f"{have}/{len(s.files)}", s.licence, s.about))
        _print_rows(["source", "version", "files_present", "licence", "about"], rows, False, max_width=70)
        return
    results = do_fetch(name, update=update)
    failed = {k: v for k, v in results.items() if v.startswith("FAILED")}
    print(f"{name}: {sum(v == 'downloaded' for v in results.values())} downloaded, "
          f"{sum(v == 'cached' for v in results.values())} already present, {len(failed)} failed")
    for rel, msg in failed.items():
        print(f"  {rel}: {msg}")
    if failed:
        raise typer.Exit(1)


@app.command()
def serve(
    port: Annotated[int, typer.Option(help="Port on 127.0.0.1.")] = 8765,
    reload: Annotated[bool, typer.Option(help="Restart on code changes (development).")] = False,
) -> None:
    """Start the local API and web UI at http://127.0.0.1:<port> (this machine only)."""
    import uvicorn

    uvicorn.run("genomemo.api:app", host="127.0.0.1", port=port, reload=reload)


@app.command()
def mcp() -> None:
    """Serve the query tools over MCP (stdio), for Claude Desktop, Claude Code or any MCP client.

    Whatever a tool returns goes to that application and its model provider. stdout carries the
    protocol, so this command prints nothing else.
    """
    from .mcp_server import main

    main()


@app.command()
def pipeline(
    sample_id: str,
    skip_shared: Annotated[bool, typer.Option(help="Skip the steps shared by all samples (csq, csq-all, freq, alphamissense, splice).")] = False,
) -> None:
    """Everything for one sample, in order: ingest, annotate, screen, then every analysis module."""
    sample = get_sample(sample_id)
    steps: list[tuple[str, list[str]]] = []
    steps += _callable_steps(sample)
    steps.append(("ingest sample", ["ingest", "sample", sample_id]))
    if not skip_shared:
        steps += [("consequences", ["ingest", "csq"]), ("consequences, all transcripts", ["ingest", "csq-all"]),
                  ("frequencies", ["ingest", "freq"]), ("alphamissense", ["ingest", "alphamissense"])]  # fmt: skip
        steps += _splice_step()  # after freq (it picks the rare alleles), before `candidates run` (which reads it)
    # The callers that read the CRAM come before the screen: it reads the alpha-globin deletions (`hba`) and
    # the read-backed phase (`phase`) when they exist.
    if sample.cram is not None and "reads" in MOUNTED:
        steps += _read_callers(sample_id)
    elif "reads" in MOUNTED:
        console.print("[yellow]steps that read the CRAM (among them exon deletions and duplications of the carrier "
                      "genes, `genomemo reads exons`): skipped, the sample has no `cram` in samples.toml; their results "
                      "stay \"not run\", never negative.[/yellow]")  # fmt: skip
    # After the read callers: the import sets their copy numbers next to what the provider's files say.
    if sample.sv_vcf is not None or sample.cnv_vcf is not None:
        steps.append(("structural variants from the provider's files", ["ingest", "sv", sample_id]))
    steps.append(("clinical screen", ["screen", "-s", sample_id]))
    for name in OPTIONAL_MODULES:
        if name in MOUNTED and name not in NO_RUN_COMMAND:
            steps.append((name, [name, "run", sample_id]))
            if name == "ancestry":
                steps += _group_step(sample_id)
                steps += _haplogroup_step(sample_id)
            if name == "candidates" and (sample.sv_vcf is not None or sample.cnv_vcf is not None):
                # After the screen and the small-variant leads: a second hit in a recessive gene is read from both.
                steps.append(("structural-variant leads", ["candidates", "sv", sample_id]))
    _run_steps(steps)


def _splice_step() -> list[tuple[str, list[str]]]:
    """SpliceAI on the rare alleles in disease genes, when it is installed. Without it the step is skipped with a line
    saying so, and the leads report splicing beyond the two canonical bases as not assessed."""
    from .ingest.splice import ToolMissing, find_tool

    try:
        find_tool()
    except ToolMissing as e:
        console.print("[yellow]splice predictions: skipped, SpliceAI is not installed; splicing beyond the two canonical "
                      f"bases stays not assessed.[/yellow] [dim]{str(e).splitlines()[0][:200]}[/dim]")  # fmt: skip
        return []
    return [("splice predictions (SpliceAI, local)", ["ingest", "splice"])]


def _group_step(sample_id: str) -> list[tuple[str, list[str]]]:
    """The wider reference groups, when that extension has been built (`genomemo ancestry build-groups`).

    Without it there is nothing to compare against: skipped with a line saying so, and the result stays
    "not run", never a negative."""
    from .ancestry.groups import reference_ready

    if not reference_ready():
        console.print("[yellow]wider reference groups: skipped, that reference is not built.[/yellow] "
                      "[dim]genomemo fetch hgdp_1kgp && genomemo ancestry build-groups[/dim]")  # fmt: skip
        return []
    return [("wider reference groups", ["ancestry", "groups", sample_id])]


def _haplogroup_step(sample_id: str) -> list[tuple[str, list[str]]]:
    """The maternal and paternal lines, when at least one of their tools is installed (the other line then
    reads "not run"). With neither there is nothing to compute: skipped with a line saying so."""
    from .ancestry import haplogroups as hg

    missing = []
    for find in (hg.find_haplogrep, hg.find_yleaf):
        try:
            find()
        except (RuntimeError, FileNotFoundError) as e:
            missing.append(str(e).splitlines()[0])
    if len(missing) == 2:
        console.print("[yellow]maternal and paternal lines: skipped, neither tool is installed.[/yellow] "
                      f"[dim]{' '.join(missing)[:300]}[/dim]")  # fmt: skip
        return []
    return [("maternal and paternal lines", ["ancestry", "haplogroups", sample_id])]


def _read_callers(sample_id: str) -> list[tuple[str, list[str]]]:
    """The callers that read the CRAM: for a pharmacogene (CYP2D6, HLA; they run before PharmCAT, which
    takes their result), for carrier status (SMN1 copy number, alpha-thalassaemia deletions, GBA1, CYP21A2), for CFTR's
    5T tract (counted in the reads, before `screen`, which reads it beside the VCF), for the whole-gene deletions (CYP2A6, GSTM1, GSTT1, UGT2B17), for repeat expansions, for phase (which variants
    share a copy; the longest step, about an hour) and, last, for exon deletions and duplications of the carrier genes
    (before `carrier run`, which reads them). One whose tool is not installed is skipped with a line saying so: its
    result then stays "not called", never negative."""
    from .config import LAKE
    from .reads import (
        cftr_tract,
        cyp2d6,
        cyp21a2,
        exoncnv,
        gba1,
        genedel,
        hba,
        hla,
        phase,
        repeats,
        smn,
    )
    from .vcftools import require

    steps = []
    for label, command, find, table in [("CYP2D6 from the reads", "cyp2d6", cyp2d6.cyrius_bin, cyp2d6.TABLE),
                                        ("HLA types from the reads", "hla", hla.find_t1k, hla.TABLE),
                                        ("SMN1 copy number from the reads", "smn", smn.find_tool, smn.TABLE),
                                        ("alpha-thalassaemia deletions from the reads", "hba",
                                         lambda: require("samtools"), hba.TABLE),
                                        ("GBA1 from the reads", "gba1", gba1.find_tool, gba1.TABLE),
                                        ("CYP21A2 from the reads", "cyp21a2", lambda: require("samtools"),
                                         cyp21a2.TABLE),
                                        ("CFTR 5T tract from the reads", "cftr-tract", lambda: require("samtools"),
                                         cftr_tract.TABLE),
                                        ("whole-gene deletions from the reads", "genedel",
                                         lambda: require("samtools"), genedel.TABLE),
                                        ("repeat expansions from the reads", "repeats", repeats.find_tool, repeats.TABLE),
                                        ("phase from the reads", "phase", phase.find_tool, phase.SUMMARY),
                                        ("exon deletions and duplications from the reads", "exons",
                                         lambda: require("samtools"), exoncnv.TABLE)]:  # fmt: skip
        if (LAKE / table / f"sample={sample_id}").exists():
            console.print(f"[dim]{label}: already done (run `genomemo reads {command} {sample_id}` to redo it)[/dim]")
            continue
        try:
            find()
        except (RuntimeError, FileNotFoundError) as e:
            console.print(f"[yellow]{label}: skipped, the tool is not installed.[/yellow] [dim]{str(e)[:300]}[/dim]")
            continue
        steps.append((label, ["reads", command, sample_id]))
    return steps


def _callable_steps(sample) -> list[tuple[str, list[str]]]:
    """How the sample's callable regions are made, when no BED came with the VCF: from its gVCF when one is
    registered, else from its reads. Beside a gVCF the reads are still read whenever there is a CRAM: chrM
    comes from them (a chrM result is a share of reads, which a gVCF's blocks do not answer; see
    `ingest.sample.callable_sources`), so does a chromosome the gVCF holds no record on, and where the person
    has one copy they settle the blocks that fail on their lowest depth alone (a man's chrX and chrY; see
    `ingest/gvcf.py`)."""
    if sample.callable_bed is not None:
        return []
    from .reads.callable import built_bed as reads_bed

    steps: list[tuple[str, list[str]]] = []
    from_reads = sample.cram is not None and "reads" in MOUNTED
    if sample.gvcf is not None:
        from .ingest import gvcf

        if gvcf.built_chroms(sample.id) is None:
            steps.append(("callable regions from the gVCF", ["ingest", "gvcf", sample.id]))
    if from_reads and not reads_bed(sample.id).exists():
        steps.append(("callable regions from the reads", ["reads", "callable", sample.id]))
    return steps


def _run_steps(steps: list[tuple[str, list[str]]]) -> None:
    """Run `genomemo <args>` for each step in its own process; stop at the first failure."""
    import subprocess
    import sys
    import time

    for label, args in steps:
        t = time.time()
        console.print(f"[bold]>> {label}[/bold]")
        proc = subprocess.run([sys.executable, "-m", "genomemo.cli", *args], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            console.print(proc.stdout[-2000:])
            console.print(f"[red]{label} failed:[/red]\n{proc.stderr[-3000:]}")
            raise typer.Exit(1)
        console.print(f"   done in {time.time() - t:.0f}s")


# What a fresh clone needs before the first sample: (catalog name, rough download size).
SETUP_SOURCES = [("reference", "0.9 GB"), ("clinvar", "0.2 GB"), ("ensembl", "0.1 GB"), ("genelists", "30 MB"),
                 ("clingen_dosage", "1 MB"), ("clingen_erepo", "35 MB"), ("gnomad_constraint", "0.1 GB"),
                 ("giab_strat", "36 MB"), ("gnomad_mt", "5 MB"), ("pharmcat", "0.1 GB"), ("alphamissense", "0.6 GB"), ("wbbc", "2.1 GB"), ("gnomad", "19 GB")]  # fmt: skip
# The tables every sample shares: (label, command arguments, datasets that show the step was done: all of them).
SETUP_TABLES = [("ClinVar", ["ingest", "clinvar"], ["clinvar"]), ("genes", ["ingest", "genes"], ["genes"]),
                ("gene lists", ["ingest", "genelists"], ["gene_disease"]),
                ("gene constraint", ["ingest", "constraint"], ["gene_constraint"]),
                ("expert panels' inheritance per variant", ["ingest", "erepo"], ["panel_moi"]),
                ("hard-to-map regions and repeat stretches", ["ingest", "regions"], ["hard_to_map", "tandem_repeats"])]  # fmt: skip


@app.command()
def setup(
    ancestry: Annotated[bool, typer.Option("--ancestry", help="Also fetch 1000 Genomes (3.7 GB) and build the ancestry reference (needs plink2).")] = False,
    force: Annotated[bool, typer.Option("--force", help="Rebuild shared tables that already exist.")] = False,
) -> None:
    """One-time reference setup for a fresh clone: download the public sources, build the shared tables.

    Safe to run again: files already downloaded and tables already built are skipped. About 23 GB of
    downloads (gnomAD is 19 GB of it). Afterwards: register a sample in data/samples.toml and run
    `genomemo pipeline <id>`.
    """
    from .fetch import fetch as do_fetch

    sources = [*SETUP_SOURCES, *([("1000g", "3.7 GB")] if ancestry else [])]
    for name, size in sources:
        console.print(f"[bold]>> fetch {name}[/bold] ({size})")
        results = do_fetch(name)
        failed = {k: v for k, v in results.items() if v.startswith("FAILED")}
        console.print(f"   {sum(v == 'downloaded' for v in results.values())} downloaded, "
                      f"{sum(v == 'cached' for v in results.values())} already present")
        if failed:
            for rel, msg in failed.items():
                console.print(f"[red]   {rel}: {msg}[/red]")
            console.print("Downloads resume: run `genomemo setup` again.")
            raise typer.Exit(1)
    built = set(db.lake_datasets())
    steps = [(label, args) for label, args, datasets in SETUP_TABLES if force or any(d not in built for d in datasets)]
    if ancestry:
        from .ancestry.run import reference_ready

        if force or not reference_ready():
            steps.append(("ancestry reference", ["ancestry", "build"]))
    _run_steps(steps)
    console.print("Reference data is ready. Next: add a sample to data/samples.toml, then `genomemo pipeline <id>` "
                  "(`genomemo fetch giab_hg005` downloads a public test genome).")


@app.command("db")
def db_cmd() -> None:
    """Write data/genome.duckdb (views over the lake) for use with the duckdb CLI."""
    path = db.build_db_file()
    console.print(f"Wrote {path}. Open it with: duckdb {path}")


# Analysis modules that live in their own packages; each exposes a Typer `app` with `run <sample>`.
# Order is the pipeline's order: `mito` before `pgx` (PharmCAT takes its MT-RNR1 call), `candidates` after the
# screen (it reads `findings`), `prs` after `ancestry`.
OPTIONAL_MODULES = {"mito": "genomemo.mito", "pgx": "genomemo.pgx.cli", "traits": "genomemo.traits.cli",
                    "candidates": "genomemo.candidates",
                    # after the screen, the read callers and both kinds of leads: it reads all of them
                    "carrier": "genomemo.carrier", "ancestry": "genomemo.ancestry.cli",
                    "prs": "genomemo.prs.cli", "reads": "genomemo.reads.cli",
                    # no step of its own: the screen reads the list; the command only checks it
                    "mild": "genomemo.mild"}
# `reads` has named commands (callable, ...), not `run <sample>`; `mild` only has `validate`
NO_RUN_COMMAND = {"reads", "mild"}
MOUNTED: list[str] = []


def _mount_modules() -> None:
    import importlib
    import importlib.util

    for name, module in OPTIONAL_MODULES.items():
        try:
            if importlib.util.find_spec(module) is None:
                continue
        except ModuleNotFoundError:
            continue
        app.add_typer(importlib.import_module(module).app, name=name)
        MOUNTED.append(name)


_mount_modules()

if __name__ == "__main__":
    app()
