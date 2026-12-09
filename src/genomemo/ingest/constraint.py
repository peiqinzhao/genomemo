"""Gene-level evidence on loss of function -> lake tables `gene_dosage` and `gene_constraint`.

A predicted loss-of-function variant on one copy matters only if losing one copy of that gene
causes disease. Two public sources speak to that:

  gene_dosage      ClinGen dosage sensitivity curations. hi_score is ClinGen's
                   haploinsufficiency score: 3 sufficient evidence, 2 some evidence, 1 little
                   evidence, 0 no evidence, 30 gene associated with an autosomal recessive
                   phenotype (one copy is not enough), 40 dosage sensitivity unlikely; NULL when
                   not yet evaluated. ts_score is the same scale for an extra copy.
  gene_constraint  gnomAD v4.1 constraint, one row per Ensembl gene (its MANE Select transcript,
                   else the canonical one). loeuf is the upper bound of the 90% confidence
                   interval of observed/expected loss-of-function variants: low means people
                   with a broken copy are missing from the population, i.e. selection against
                   it. pli, mis_z (missense Z) as published. Constraint is evidence of selection,
                   not proof that a disease is caused by loss of function, and it says little
                   about recessive genes (one broken copy is tolerated there).

Both files are kept as downloaded under data/sources/ (`genomemo fetch clingen_dosage`,
`genomemo fetch gnomad_constraint`). A missing file skips its table.
"""

from __future__ import annotations

from pathlib import Path

from .. import db, staging
from ..config import LAKE, SOURCES


def _latest(name: str, filename: str) -> Path | None:
    files = sorted((SOURCES / name).glob(f"*/{filename}"))
    return files[-1] if files else None


def _staged(table: str) -> Path:
    """Where to write the table's next version; `staging.publish(out.parent)` puts it in place."""
    return staging.stage(LAKE / table) / f"{table}.parquet"


def ingest_dosage(con) -> dict | None:
    src = _latest("clingen_dosage", "ClinGen_gene_curation_list_GRCh38.tsv")
    if src is None:
        return None
    out = _staged("gene_dosage")
    con.execute(
        f"""
        COPY (
          SELECT trim(column00) AS gene, column01 AS ncbi_gene_id, column02 AS cytoband, column03 AS location,
                 TRY_CAST(column04 AS INTEGER) AS hi_score, column05 AS hi_description,
                 TRY_CAST(column12 AS INTEGER) AS ts_score, column13 AS ts_description,
                 TRY_CAST(column20 AS DATE) AS date_last_evaluated,
                 nullif(trim(column21), '') AS hi_disease_id
          FROM read_csv('{src}', delim='\t', header=false, comment='#', quote='', escape='', all_varchar=true,
                        null_padding=true)
          WHERE column00 IS NOT NULL AND trim(column00) <> ''
          ORDER BY gene
        ) TO '{out}' (FORMAT parquet)
        """
    )
    n, by = con.execute(
        f"SELECT count(*), histogram(coalesce(hi_score::VARCHAR, 'not evaluated')) FROM read_parquet('{out}')"
    ).fetchone()
    stats = {"n_genes": n, "by_hi_score": {str(k): v for k, v in by.items()}}
    staging.publish(out.parent)
    db.record_source(
        "clingen_dosage", "annotation", version=f"ClinGen dosage sensitivity, downloaded {src.parent.name}",
        source=src, url="https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv", n_rows=n, details=stats,
    )  # fmt: skip
    return stats


def ingest_gnomad_constraint(con) -> dict | None:
    src = _latest("gnomad_constraint", "gnomad.v4.1.constraint_metrics.tsv")
    if src is None:
        return None
    out = _staged("gene_constraint")
    genes = LAKE / "genes" / "genes.parquet"
    symbol = f"(SELECT symbol FROM read_parquet('{genes}') g WHERE g.gene_id = c.gene_id)" if genes.exists() else "NULL"
    canonical = (f"(SELECT canonical_transcript FROM read_parquet('{genes}') g WHERE g.gene_id = c.gene_id)"
                 if genes.exists() else "NULL")  # fmt: skip
    con.execute(
        f"""
        COPY (
          WITH c AS (
            SELECT * FROM read_csv('{src}', delim='\t', header=true, all_varchar=true, nullstr=['NA', ''])
            WHERE starts_with(gene_id, 'ENSG')
          ),
          ranked AS (
            SELECT c.*, {symbol} AS symbol,
                   row_number() OVER (PARTITION BY gene_id ORDER BY mane_select = 'true' DESC,
                                      transcript = {canonical} DESC, canonical = 'true' DESC,
                                      TRY_CAST("lof.exp" AS DOUBLE) DESC NULLS LAST, transcript) AS rk
            FROM c
          )
          SELECT gene_id, coalesce(symbol, gene) AS gene, gene AS gnomad_gene, transcript,
                 mane_select = 'true' AS mane_select, canonical = 'true' AS canonical,
                 TRY_CAST("lof.obs" AS INTEGER) AS lof_obs, TRY_CAST("lof.exp" AS DOUBLE) AS lof_exp,
                 TRY_CAST("lof.oe" AS DOUBLE) AS lof_oe, TRY_CAST("lof.oe_ci.upper" AS DOUBLE) AS loeuf,
                 TRY_CAST("lof.oe_ci.upper_bin_decile" AS INTEGER) AS loeuf_decile,
                 TRY_CAST("lof.pLI" AS DOUBLE) AS pli, TRY_CAST("lof.z_score" AS DOUBLE) AS lof_z,
                 TRY_CAST("mis.obs" AS INTEGER) AS mis_obs, TRY_CAST("mis.exp" AS DOUBLE) AS mis_exp,
                 TRY_CAST("mis.oe" AS DOUBLE) AS mis_oe, TRY_CAST("mis.oe_ci.upper" AS DOUBLE) AS mis_oe_upper,
                 TRY_CAST("mis.z_score" AS DOUBLE) AS mis_z, TRY_CAST("syn.z_score" AS DOUBLE) AS syn_z,
                 list_filter(string_split(regexp_replace(coalesce(constraint_flags, ''), '[\\[\\]" ]', '', 'g'), ','),
                             lambda f: f <> '') AS constraint_flags,
                 TRY_CAST(cds_length AS INTEGER) AS cds_length, TRY_CAST(num_coding_exons AS INTEGER) AS num_coding_exons
          FROM ranked WHERE rk = 1
          ORDER BY gene
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    n, n_loeuf = con.execute(f"SELECT count(*), count(loeuf) FROM read_parquet('{out}')").fetchone()
    stats = {"n_genes": n, "n_with_loeuf": n_loeuf}
    staging.publish(out.parent)
    db.record_source(
        "gnomad_constraint", "annotation", version="gnomAD v4.1 constraint metrics", source=src,
        url="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
        n_rows=n, details=stats,
    )  # fmt: skip
    return stats


def ingest_constraint() -> dict:
    con = db.scratch()
    out = {"gene_dosage": ingest_dosage(con), "gene_constraint": ingest_gnomad_constraint(con)}
    con.close()
    missing = [k for k, v in out.items() if v is None]
    if missing:
        out["missing_sources"] = {"gene_dosage": "genomemo fetch clingen_dosage",
                                  "gene_constraint": "genomemo fetch gnomad_constraint"}  # fmt: skip
    return out
