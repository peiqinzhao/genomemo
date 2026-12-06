"""Gene models and variant consequences.

Tables
  genes        one row per Ensembl gene (symbol, biotype, coordinates, canonical transcript)
  transcripts  the canonical transcript of each gene (MANE Select where one exists) plus
               MANE Plus Clinical transcripts
  cds          coding intervals of those transcripts; used to say how much of a gene is callable
  csq          consequence of every variant carried by any sample, on those transcripts

Consequences come from `bcftools csq --local-csq` (each variant on its own). Only canonical
transcripts are used: Ensembl 116 lists hundreds of transcripts for some genes, and one
well-chosen transcript per gene is what clinical reporting uses. A variant that matters only
in an alternative transcript will be missed here; ClinVar's own consequence covers the known ones.
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
from pathlib import Path

from .. import db
from ..config import CHROMS, DATA, LAKE, REF_FASTA, SOURCES, TMP
from ..vcftools import require, require_bcftools, run_pipeline

CANONICAL_GFF = DATA / "ref/GRCh38/ensembl.canonical.chr.gff3.gz"
KEEP_TAGS = ("Ensembl_canonical", "MANE_Select", "MANE_Plus_Clinical")

# Severity classes in the spirit of Ensembl VEP's IMPACT, for the terms bcftools csq emits.
HIGH = ["stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost", "stop_lost"]
MODERATE = ["missense", "inframe_insertion", "inframe_deletion", "inframe_altering"]
LOW = ["synonymous", "splice_region", "stop_retained", "start_retained", "coding_sequence"]


def latest_gff() -> tuple[Path, str]:
    candidates = sorted((SOURCES / "ensembl").glob("*/Homo_sapiens.GRCh38.*.chr.gff3.gz"))
    if not candidates:
        raise FileNotFoundError("No Ensembl GFF3 under data/sources/ensembl/. Run: genomemo fetch ensembl")
    return candidates[-1], candidates[-1].parent.name


def build_canonical_gff() -> dict:
    """Write a GFF3 with chr-style contig names holding genes and their canonical transcripts."""
    require("bgzip")
    src, version = latest_gff()
    CANONICAL_GFF.parent.mkdir(parents=True, exist_ok=True)
    plain = CANONICAL_GFF.with_suffix("")  # .gff3
    kept: set[str] = set()
    n_genes = n_tx = n_feat = 0
    with gzip.open(src, "rt") as fin, open(plain, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            chrom = "chrM" if cols[0] == "MT" else f"chr{cols[0]}"
            if chrom not in CHROMS:
                continue
            cols[0] = chrom
            attrs = cols[8]
            if attrs.startswith("ID=gene:"):
                n_genes += 1
            elif attrs.startswith("ID=transcript:"):
                tags = ""
                for part in attrs.split(";"):
                    if part.startswith("tag="):
                        tags = part[4:]
                        break
                if not any(t in tags.split(",") for t in KEEP_TAGS):
                    continue
                kept.add(attrs[3 : attrs.index(";")])  # "transcript:ENST..."
                n_tx += 1
            elif attrs.startswith("Parent=transcript:") or ";Parent=transcript:" in attrs:
                start = attrs.index("Parent=") + 7
                end = attrs.find(";", start)
                parent = attrs[start:] if end == -1 else attrs[start:end]
                if parent not in kept:
                    continue
                n_feat += 1
            else:
                continue  # chromosome, biological_region, etc.
            fout.write("\t".join(cols) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    return {"ensembl_release": version, "genes": n_genes, "transcripts": n_tx, "features": n_feat}


def ingest_genes() -> dict:
    stats = build_canonical_gff()
    con = db.scratch()
    con.execute(
        f"""
        CREATE TEMP TABLE gff AS
        SELECT * FROM read_csv('{CANONICAL_GFF}', delim='\t', header=false, quote='', escape='', auto_detect=false,
          columns={{'chrom':'VARCHAR','src':'VARCHAR','type':'VARCHAR','start_pos':'INTEGER','end_pos':'INTEGER',
                   'score':'VARCHAR','strand':'VARCHAR','phase':'VARCHAR','attrs':'VARCHAR'}})
        """
    )
    order = "list_position([" + ", ".join(f"'{c}'" for c in CHROMS) + "], chrom)"
    for table in ("genes", "transcripts", "cds"):
        d = LAKE / table
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
    con.execute(
        """
        CREATE TEMP TABLE tx AS
        SELECT regexp_extract(attrs, 'ID=transcript:([^;]+)', 1) AS transcript_id,
               regexp_extract(attrs, 'Parent=gene:([^;]+)', 1) AS gene_id,
               regexp_extract(attrs, 'biotype=([^;]+)', 1) AS biotype,
               chrom, start_pos, end_pos, strand,
               nullif(regexp_extract(attrs, 'ccdsid=([^;]+)', 1), '') AS ccds,
               contains(attrs, 'MANE_Select') AS is_mane_select,
               contains(attrs, 'MANE_Plus_Clinical') AS is_mane_plus_clinical,
               contains(attrs, 'Ensembl_canonical') AS is_canonical
        FROM gff WHERE starts_with(attrs, 'ID=transcript:')
        """
    )
    con.execute(
        f"""
        COPY (
          SELECT g.gene_id, g.symbol, g.biotype, g.chrom, g.start_pos, g.end_pos, g.strand, g.description,
                 t.transcript_id AS canonical_transcript, coalesce(t.is_mane_select, false) AS has_mane_select
          FROM (
            SELECT regexp_extract(attrs, 'ID=gene:([^;]+)', 1) AS gene_id,
                   coalesce(nullif(regexp_extract(attrs, 'Name=([^;]+)', 1), ''),
                            regexp_extract(attrs, 'ID=gene:([^;]+)', 1)) AS symbol,
                   regexp_extract(attrs, 'biotype=([^;]+)', 1) AS biotype,
                   chrom, start_pos, end_pos, strand,
                   nullif(regexp_replace(regexp_extract(attrs, 'description=([^;]+)', 1), ' \\[Source:.*$', ''), '')
                     AS description
            FROM gff WHERE starts_with(attrs, 'ID=gene:')
          ) g LEFT JOIN (SELECT * FROM tx WHERE is_canonical) t USING (gene_id)
          ORDER BY {order.replace('chrom', 'g.chrom')}, g.start_pos
        ) TO '{LAKE / "genes" / "genes.parquet"}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    con.execute(
        f"""
        COPY (
          SELECT t.*, g.symbol
          FROM tx t LEFT JOIN read_parquet('{LAKE / "genes" / "genes.parquet"}') g USING (gene_id)
          ORDER BY {order.replace('chrom', 't.chrom')}, t.start_pos
        ) TO '{LAKE / "transcripts" / "transcripts.parquet"}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    con.execute(
        f"""
        COPY (
          SELECT t.symbol, t.gene_id, t.transcript_id, c.chrom, c.start_pos, c.end_pos, t.is_mane_select
          FROM (SELECT chrom, start_pos, end_pos, regexp_extract(attrs, 'Parent=transcript:([^;]+)', 1) AS transcript_id
                FROM gff WHERE type = 'CDS') c
          JOIN read_parquet('{LAKE / "transcripts" / "transcripts.parquet"}') t USING (transcript_id)
          ORDER BY {order.replace('chrom', 'c.chrom')}, c.start_pos
        ) TO '{LAKE / "cds" / "cds.parquet"}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    counts = {
        t: con.execute(f"SELECT count(*) FROM read_parquet('{LAKE / t / (t + '.parquet')}')").fetchone()[0]
        for t in ("genes", "transcripts", "cds")
    }
    con.close()
    src, version = latest_gff()
    db.record_source(
        "ensembl_genes", "annotation", version=f"Ensembl {version}", source=src,
        url="https://ftp.ensembl.org/pub/current_gff3/homo_sapiens/", n_rows=counts["genes"],
        details={**stats, **counts, "transcript_set": "Ensembl canonical + MANE Plus Clinical"},
    )  # fmt: skip
    return {**stats, **counts}


def annotate_consequences() -> dict:
    """Run bcftools csq over every distinct variant in `calls` and write the `csq` table."""
    require("bcftools")
    if not CANONICAL_GFF.exists():
        ingest_genes()
    TMP.mkdir(parents=True, exist_ok=True)
    sites = TMP / "all_sites.vcf"
    body = TMP / "all_sites.body.tsv"
    tsv = TMP / "csq.tsv"
    log = TMP / "csq.log"
    con = db.connect()
    con.execute(
        f"""
        COPY (SELECT DISTINCT chrom, pos, '.' AS id, ref, alt, '.' AS qual, '.' AS filter, '.' AS info
              FROM calls ORDER BY chrom_rank(chrom), pos, ref, alt)
        TO '{body}' (DELIMITER '\t', HEADER false, QUOTE '')
        """
    )
    n_sites = con.execute("SELECT count(*) FROM (SELECT DISTINCT chrom, pos, ref, alt FROM calls)").fetchone()[0]
    con.close()
    with open(sites, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.writelines(f"##contig=<ID={c}>\n" for c in CHROMS)
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        with open(body) as src:
            shutil.copyfileobj(src, out)
    body.unlink()
    require_bcftools((1, 25), "`bcftools csq -F` and `--allow`")
    run_pipeline(
        [
            ["bcftools", "csq", "--local-csq", "-f", str(REF_FASTA), "-g", str(CANONICAL_GFF), "-F", "all",
             "-B", "20", "--allow", "mif,mig", "-Ou", str(sites)],  # -B: abbreviate long frameshift peptides
            ["bcftools", "query", "-i", 'INFO/BCSQ!="."', "-f", "%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/BCSQ\\n", "-"],
        ],
        tsv,
        log,
    )  # fmt: skip
    sites.unlink()

    out_dir = LAKE / "csq"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / "csq.parquet"
    high = "[" + ", ".join(f"'{t}'" for t in HIGH) + "]"
    moderate = "[" + ", ".join(f"'{t}'" for t in MODERATE) + "]"
    low = "[" + ", ".join(f"'{t}'" for t in LOW) + "]"
    chrom_list = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"
    con = db.scratch()
    con.execute(
        f"""
        COPY (
          WITH raw AS (
            SELECT * FROM read_csv('{tsv}', delim='\t', header=false, quote='', escape='', auto_detect=false,
              columns={{'chrom':'VARCHAR','pos':'INTEGER','ref':'VARCHAR','alt':'VARCHAR','bcsq':'VARCHAR'}})
          ),
          parts AS (
            SELECT chrom, pos, ref, alt, string_split(unnest(string_split(bcsq, ',')), '|') AS f FROM raw
          ),
          shaped AS (
            SELECT chrom, pos, ref, alt,
                   ltrim(f[1], '*') AS consequence,
                   string_split(ltrim(f[1], '*'), '&') AS terms,
                   f[2] AS gene, nullif(f[3], '') AS transcript_id, f[4] AS biotype, f[5] AS strand,
                   nullif(f[6], '') AS aa_change, nullif(f[7], '') AS dna_change,
                   nullif(f[8], '') AS cds_position, nullif(f[9], '') AS exon, nullif(f[10], '') AS exon_position
            FROM parts WHERE NOT starts_with(f[1], '@')
          )
          SELECT chrom, pos, ref, alt, gene, transcript_id, biotype, strand, consequence,
                 CASE WHEN list_has_any(terms, {high}) THEN 'HIGH'
                      WHEN list_has_any(terms, {moderate}) THEN 'MODERATE'
                      WHEN list_has_any(terms, {low}) THEN 'LOW'
                      ELSE 'MODIFIER' END AS impact,
                 aa_change, dna_change, cds_position, exon, exon_position
          FROM shaped
          ORDER BY list_position({chrom_list}, chrom), pos, ref, alt
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)
        """
    )
    n_rows = con.execute(f"SELECT count(*) FROM read_parquet('{out}')").fetchone()[0]
    by_impact = dict(
        con.execute(f"SELECT impact, count(*) FROM read_parquet('{out}') GROUP BY 1 ORDER BY 2 DESC").fetchall()
    )
    con.close()
    tsv.unlink()
    bcftools_version = subprocess.run(["bcftools", "--version"], capture_output=True, text=True, check=False).stdout.split("\n")[0]
    stats = {"n_variants_annotated_from": n_sites, "n_rows": n_rows, "by_impact": by_impact}
    db.record_source(
        "csq", "annotation", version=f"{bcftools_version} csq --local-csq, Ensembl {latest_gff()[1]} canonical",
        source=CANONICAL_GFF, n_rows=n_rows, details=stats,
    )  # fmt: skip
    return stats
