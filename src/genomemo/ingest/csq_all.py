"""Consequences on every Ensembl transcript -> lake table `csq_all`.

`csq` (ingest/genes.py) annotates each carried allele on one canonical transcript per gene, which
is what clinical reporting uses. A variant can still be protein-truncating in another transcript
and harmless in the canonical one, or the reverse. `csq_all` runs the same `bcftools csq
--local-csq` on every transcript of the Ensembl GFF3 and keeps the rows that touch a coding
sequence or a splice site (impact HIGH, MODERATE or LOW). Intronic, UTR and non-coding rows are
left out: on ~640,000 transcripts they would be most of the table and say nothing `csq` does not.

So "no row in csq_all" for a carried allele means "no coding or splice consequence on any
transcript"; for an allele nobody carries it means "never annotated" (as with `csq`).

Columns added to the bcftools output, from the GFF3 itself
  gene_id, is_canonical (Ensembl_canonical tag), is_mane_select, is_mane_plus_clinical,
  is_basic (GENCODE basic), is_readthrough, tsl (transcript support level, 1 best .. 5)
  exon_rank / n_exons   the exon holding the first changed base, counted 5'->3' on the transcript
  nmd_escape            for stop_gained / frameshift rows: 'last_exon', or
                        'penultimate_exon_last_50bp' (within 50 bp of the last exon-exon junction).
                        A premature stop there usually escapes nonsense-mediated decay, so the
                        truncated protein may be made. Measured at the variant, not at the new stop
                        a frameshift creates further downstream (the usual simplification, as LOFTEE).
  protein_pos / protein_length   residue number from aa_change, and CDS length / 3 - 1 (the GFF3
                        CDS includes the stop codon; off by one for transcripts with an incomplete CDS)
  n_coding_tx_spanning  protein-coding GENCODE-basic transcripts of the gene whose span holds the
                        variant (the denominator for "loss of function in k of n transcripts")
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
from pathlib import Path

from .. import db
from ..config import CHROMS, DATA, LAKE, REF_FASTA, TMP
from ..vcftools import require, require_bcftools, run_pipeline
from .genes import HIGH, LOW, MODERATE, latest_gff

ALL_GFF = DATA / "ref/GRCh38/ensembl.all.chr.gff3.gz"
# Terms with impact HIGH / MODERATE / LOW. A BCSQ line is kept only if one of them occurs; the
# per-transcript filter happens in SQL. awk, not grep: no match must not fail the pipeline.
CODING_TERMS = HIGH + MODERATE + LOW
NMD_WINDOW_BP = 50


def build_all_gff() -> dict:
    """Write a GFF3 with chr-style contig names holding every gene, transcript, exon, CDS and UTR."""
    require("bgzip")
    src, version = latest_gff()
    ALL_GFF.parent.mkdir(parents=True, exist_ok=True)
    plain = ALL_GFF.with_suffix("")  # .gff3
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
            attrs = cols[8]
            if attrs.startswith("ID=gene:"):
                n_genes += 1
            elif attrs.startswith("ID=transcript:"):
                n_tx += 1
            elif attrs.startswith("Parent=transcript:") or ";Parent=transcript:" in attrs:
                n_feat += 1
            else:
                continue  # chromosome, biological_region, etc.
            cols[0] = chrom
            fout.write("\t".join(cols) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    return {"ensembl_release": version, "genes": n_genes, "transcripts": n_tx, "features": n_feat}


def _write_sites(path: Path) -> int:
    """Every distinct allele in `calls` as a sites-only VCF (same input as `csq`)."""
    body = path.with_suffix(".body.tsv")
    con = db.connect()
    con.execute(
        f"""
        COPY (SELECT DISTINCT chrom, pos, '.' AS id, ref, alt, '.' AS qual, '.' AS filter, '.' AS info
              FROM calls ORDER BY chrom_rank(chrom), pos, ref, alt)
        TO '{body}' (DELIMITER '\t', HEADER false, QUOTE '')
        """
    )
    n = con.execute("SELECT count(*) FROM (SELECT DISTINCT chrom, pos, ref, alt FROM calls)").fetchone()[0]
    con.close()
    with open(path, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.writelines(f"##contig=<ID={c}>\n" for c in CHROMS)
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        with open(body) as src:
            shutil.copyfileobj(src, out)
    body.unlink()
    return n


def _sql_list(values: list[str]) -> str:
    return "[" + ", ".join(f"'{v}'" for v in values) + "]"


def annotate_all_transcripts() -> dict:
    """Run bcftools csq on every transcript and write `csq_all`."""
    require_bcftools((1, 25), "`bcftools csq --allow`")
    if not ALL_GFF.exists():
        build_all_gff()
    TMP.mkdir(parents=True, exist_ok=True)
    sites = TMP / "csq_all_sites.vcf"
    tsv = TMP / "csq_all.tsv"
    log = TMP / "csq_all.log"
    n_sites = _write_sites(sites)
    pattern = "|".join(CODING_TERMS)
    run_pipeline(
        [
            ["bcftools", "csq", "--local-csq", "-f", str(REF_FASTA), "-g", str(ALL_GFF), "-B", "20",
             "--allow", "mif,mig", "-Ou", str(sites)],
            ["bcftools", "query", "-i", 'INFO/BCSQ!="."', "-f", "%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/BCSQ\\n", "-"],
            ["awk", f"/{pattern}/"],
        ],
        tsv,
        log,
    )  # fmt: skip
    sites.unlink()
    stats = build_table(tsv, n_sites)
    tsv.unlink()
    return stats


def build_table(tsv: Path, n_sites: int | None = None) -> dict:
    """Shape the BCSQ lines in `tsv` into the `csq_all` table and record its provenance."""
    out_dir = LAKE / "csq_all"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / "csq_all.parquet"
    con = db.scratch()
    con.execute(
        f"""
        CREATE TEMP TABLE gff AS
        SELECT * FROM read_csv('{ALL_GFF}', delim='\t', header=false, quote='', escape='', auto_detect=false,
          columns={{'chrom':'VARCHAR','src':'VARCHAR','type':'VARCHAR','start_pos':'INTEGER','end_pos':'INTEGER',
                   'score':'VARCHAR','strand':'VARCHAR','phase':'VARCHAR','attrs':'VARCHAR'}})
        WHERE type IN ('exon', 'CDS') OR starts_with(attrs, 'ID=transcript:')
        """
    )
    con.execute(
        """
        CREATE TEMP TABLE tx AS
        SELECT transcript_id, gene_id, tx_biotype, chrom, start_pos, end_pos, strand, tsl,
               list_contains(tags, 'Ensembl_canonical') AS is_canonical,
               list_contains(tags, 'MANE_Select') AS is_mane_select,
               list_contains(tags, 'MANE_Plus_Clinical') AS is_mane_plus_clinical,
               list_contains(tags, 'gencode_basic') AS is_basic,
               list_contains(tags, 'readthrough_transcript') AS is_readthrough
        FROM (
          SELECT regexp_extract(attrs, 'ID=transcript:([^;]+)', 1) AS transcript_id,
                 regexp_extract(attrs, 'Parent=gene:([^;]+)', 1) AS gene_id,
                 regexp_extract(attrs, 'biotype=([^;]+)', 1) AS tx_biotype,
                 string_split(regexp_extract(attrs, 'tag=([^;]+)', 1), ',') AS tags,
                 nullif(regexp_extract(attrs, 'transcript_support_level=([0-9]+)', 1), '')::TINYINT AS tsl,
                 chrom, start_pos, end_pos, strand
          FROM gff WHERE starts_with(attrs, 'ID=transcript:'))
        """
    )
    high, moderate, low = _sql_list(HIGH), _sql_list(MODERATE), _sql_list(LOW)
    con.execute(
        f"""
        CREATE TEMP TABLE rows AS
        WITH raw AS (
          SELECT * FROM read_csv('{tsv}', delim='\t', header=false, quote='', escape='', auto_detect=false,
            columns={{'chrom':'VARCHAR','pos':'INTEGER','ref':'VARCHAR','alt':'VARCHAR','bcsq':'VARCHAR'}})
        ),
        parts AS (SELECT chrom, pos, ref, alt, string_split(unnest(string_split(bcsq, ',')), '|') AS f FROM raw),
        shaped AS (
          SELECT chrom, pos, ref, alt, ltrim(f[1], '*') AS consequence, string_split(ltrim(f[1], '*'), '&') AS terms,
                 f[2] AS gene, nullif(f[3], '') AS transcript_id, f[4] AS biotype, f[5] AS strand,
                 nullif(f[6], '') AS aa_change, nullif(f[7], '') AS dna_change
          FROM parts WHERE NOT starts_with(f[1], '@')
        ),
        classed AS (
          SELECT *, CASE WHEN list_has_any(terms, {high}) THEN 'HIGH'
                         WHEN list_has_any(terms, {moderate}) THEN 'MODERATE'
                         WHEN list_has_any(terms, {low}) THEN 'LOW'
                         ELSE 'MODIFIER' END AS impact
          FROM shaped
        )
        SELECT c.*,
               -- first changed base: after the shared anchor base of an indel
               CASE WHEN length(c.ref) <> length(c.alt) AND left(c.ref, 1) = left(c.alt, 1) THEN c.pos + 1
                    ELSE c.pos END AS vpos
        FROM classed c WHERE c.impact <> 'MODIFIER' AND c.transcript_id IS NOT NULL
        """
    )
    con.execute(
        """
        CREATE TEMP TABLE ex AS
        SELECT regexp_extract(attrs, 'Parent=transcript:([^;]+)', 1) AS transcript_id, start_pos, end_pos,
               TRY_CAST(regexp_extract(attrs, 'rank=([0-9]+)', 1) AS INTEGER) AS rank
        FROM gff WHERE type = 'exon'
          AND regexp_extract(attrs, 'Parent=transcript:([^;]+)', 1) IN (SELECT DISTINCT transcript_id FROM rows)
        """
    )
    con.execute(
        """
        CREATE TEMP TABLE exon_of AS
        SELECT r.chrom, r.pos, r.ref, r.alt, r.transcript_id, max(e.rank) AS exon_rank,
               arg_max(CASE WHEN t.strand = '-' THEN r.vpos - e.start_pos ELSE e.end_pos - r.vpos END, e.rank)
                 AS bp_to_exon_3prime
        FROM (SELECT DISTINCT chrom, pos, ref, alt, transcript_id, vpos FROM rows) r
        JOIN ex e ON e.transcript_id = r.transcript_id AND e.start_pos <= r.vpos AND e.end_pos >= r.vpos
        JOIN tx t ON t.transcript_id = r.transcript_id
        GROUP BY ALL
        """
    )
    con.execute(
        """
        CREATE TEMP TABLE tx_size AS
        WITH cds AS (
          SELECT regexp_extract(attrs, 'Parent=transcript:([^;]+)', 1) AS transcript_id,
                 sum(end_pos - start_pos + 1) AS cds_bp
          FROM gff WHERE type = 'CDS' GROUP BY 1
        )
        SELECT e.transcript_id, max(e.rank) AS n_exons, any_value(c.cds_bp) // 3 - 1 AS protein_length
        FROM ex e LEFT JOIN cds c USING (transcript_id)
        GROUP BY e.transcript_id
        """
    )
    con.execute(
        """
        CREATE TEMP TABLE spanning AS
        SELECT v.chrom, v.pos, v.gene_id, count(t.transcript_id) AS n_coding_tx_spanning
        FROM (SELECT DISTINCT r.chrom, r.pos, x.gene_id FROM rows r JOIN tx x USING (transcript_id)) v
        JOIN tx t ON t.gene_id = v.gene_id AND t.chrom = v.chrom AND t.start_pos <= v.pos AND t.end_pos >= v.pos
                 AND t.tx_biotype = 'protein_coding' AND t.is_basic AND NOT t.is_readthrough
        GROUP BY ALL
        """
    )
    chrom_list = _sql_list(CHROMS)
    con.execute(
        f"""
        COPY (
          SELECT r.chrom, r.pos, r.ref, r.alt, r.gene, x.gene_id, r.transcript_id, r.biotype, r.strand,
                 r.consequence, r.impact, r.aa_change, r.dna_change,
                 coalesce(x.is_canonical, false) AS is_canonical,
                 coalesce(x.is_mane_select, false) AS is_mane_select,
                 coalesce(x.is_mane_plus_clinical, false) AS is_mane_plus_clinical,
                 coalesce(x.is_basic, false) AS is_basic,
                 coalesce(x.is_readthrough, false) AS is_readthrough,
                 x.tsl,
                 e.exon_rank, s.n_exons,
                 CASE WHEN NOT list_has_any(r.terms, ['stop_gained', 'frameshift']) OR e.exon_rank IS NULL THEN NULL
                      WHEN e.exon_rank = s.n_exons THEN 'last_exon'
                      WHEN e.exon_rank = s.n_exons - 1 AND e.bp_to_exon_3prime < {NMD_WINDOW_BP}
                        THEN 'penultimate_exon_last_50bp'
                 END AS nmd_escape,
                 TRY_CAST(regexp_extract(r.aa_change, '^([0-9]+)', 1) AS INTEGER) AS protein_pos,
                 s.protein_length::INTEGER AS protein_length,
                 coalesce(sp.n_coding_tx_spanning, 0)::INTEGER AS n_coding_tx_spanning
          FROM rows r
          LEFT JOIN tx x ON x.transcript_id = r.transcript_id
          LEFT JOIN exon_of e ON e.chrom = r.chrom AND e.pos = r.pos AND e.ref = r.ref AND e.alt = r.alt
                             AND e.transcript_id = r.transcript_id
          LEFT JOIN tx_size s ON s.transcript_id = r.transcript_id
          LEFT JOIN spanning sp ON sp.chrom = r.chrom AND sp.pos = r.pos AND sp.gene_id = x.gene_id
          ORDER BY list_position({chrom_list}, r.chrom), r.pos, r.ref, r.alt, r.gene, r.transcript_id
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)
        """
    )
    n_rows, n_alleles, n_tx = con.execute(
        f"SELECT count(*), count(DISTINCT (chrom, pos, ref, alt)), count(DISTINCT transcript_id) FROM read_parquet('{out}')"
    ).fetchone()
    by_impact = dict(
        con.execute(f"SELECT impact, count(*) FROM read_parquet('{out}') GROUP BY 1 ORDER BY 2 DESC").fetchall()
    )
    con.close()
    bcftools_version = (subprocess.run(["bcftools", "--version"], capture_output=True, text=True, check=False).stdout.split("\n")[0]
                        if shutil.which("bcftools") else "bcftools")
    stats = {"n_variants_annotated_from": n_sites, "n_rows": n_rows, "n_alleles_with_rows": n_alleles,
             "n_transcripts_with_rows": n_tx, "by_impact": by_impact, "nmd_window_bp": NMD_WINDOW_BP}  # fmt: skip
    db.record_source(
        "csq_all", "annotation",
        version=f"{bcftools_version} csq --local-csq, Ensembl {latest_gff()[1]} all transcripts (coding/splice rows)",
        source=ALL_GFF, n_rows=n_rows, details=stats,
    )  # fmt: skip
    return stats
