"""Gene-level knowledge: which genes cause disease, how they are inherited, which are ACMG SF.

Tables
  acmg_sf       ACMG secondary-findings list v3.3: gene, condition, inheritance, reporting rule
  gene_disease  GenCC gene-disease assertions (ClinGen, PanelApp, Orphanet, ... submissions)
  gene_moi      one row per gene: inheritance modes backed by Definitive/Strong/Moderate
                evidence, plus the ACMG flag. Screening uses this to tell carrier from affected.
"""

from __future__ import annotations

import shutil
from pathlib import Path

from .. import db
from ..config import LAKE, SOURCES

# ACMG "Variants to report" wording -> rule the screen can apply.
ACMG_RULES_SQL = """
CASE
  WHEN report_text ILIKE '%C282Y%' THEN 'hfe_c282y_hom'
  WHEN report_text ILIKE '%truncating%' THEN 'truncating_only'
  WHEN report_text ILIKE '%(2 variants)%' THEN 'biallelic'
  WHEN report_text ILIKE '%hemi or homozygous%' THEN 'biallelic_or_hemi'
  ELSE 'any'
END
"""

MOI_SQL = """
CASE moi_title
  WHEN 'Autosomal dominant' THEN 'AD'
  WHEN 'Autosomal recessive' THEN 'AR'
  WHEN 'X-linked' THEN 'XL'
  WHEN 'X-linked recessive' THEN 'XL'
  WHEN 'Semidominant' THEN 'SD'
  WHEN 'Mitochondrial' THEN 'MT'
  ELSE NULL
END
"""


def latest_dir() -> Path:
    dirs = sorted(p for p in (SOURCES / "genelists").glob("*") if p.is_dir())
    if not dirs:
        raise FileNotFoundError("No gene lists under data/sources/genelists/. Run: genomemo fetch genelists")
    return dirs[-1]


def ingest_genelists() -> dict:
    src = latest_dir()
    con = db.scratch()
    for t in ("acmg_sf", "gene_disease", "gene_moi"):
        d = LAKE / t
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
    acmg = LAKE / "acmg_sf" / "acmg_sf.parquet"
    gd = LAKE / "gene_disease" / "gene_disease.parquet"
    moi = LAKE / "gene_moi" / "gene_moi.parquet"
    con.execute(
        f"""
        COPY (
          WITH raw AS (
            SELECT trim("Gene") AS gene, "Disease/Phentyope" AS disease, "Phenotype Category" AS category,
                   trim("Inheritance") AS inheritance, "SF List Version" AS added_in_version,
                   "Variants to report" AS report_text
            FROM read_csv('{src / "acmg_sf.csv"}', header=true, all_varchar=true)
            WHERE "Gene" IS NOT NULL AND trim("Gene") <> ''
          )
          SELECT *, {ACMG_RULES_SQL} AS report_rule FROM raw ORDER BY gene, disease
        ) TO '{acmg}' (FORMAT parquet)
        """
    )
    con.execute(
        f"""
        COPY (
          SELECT gene_symbol AS gene, disease_title AS disease, disease_curie AS disease_id,
                 classification_title AS classification, {MOI_SQL} AS moi, moi_title,
                 submitter_title AS submitter, submitted_as_public_report_url AS report_url
          FROM read_csv('{src / "gencc_submissions.tsv"}', delim='\t', header=true, all_varchar=true, quote='"')
          WHERE gene_symbol IS NOT NULL
          ORDER BY gene, disease
        ) TO '{gd}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    con.execute(
        f"""
        COPY (
          WITH solid AS (
            SELECT gene, moi, disease FROM read_parquet('{gd}')
            WHERE classification IN ('Definitive', 'Strong', 'Moderate') AND moi IS NOT NULL
          ),
          agg AS (
            SELECT gene, list_sort(list(DISTINCT moi)) AS moi_set, count(DISTINCT disease) AS n_diseases
            FROM solid GROUP BY gene
          ),
          a AS (
            SELECT gene, list_sort(list(DISTINCT inheritance)) AS acmg_inheritance,
                   list_sort(list(DISTINCT report_rule)) AS acmg_rules,
                   string_agg(DISTINCT disease, '; ') AS acmg_conditions
            FROM read_parquet('{acmg}') GROUP BY gene
          )
          SELECT coalesce(agg.gene, a.gene) AS gene,
                 -- ACMG's stated inheritance is added to what GenCC supports
                 list_sort(list_distinct(list_concat(coalesce(agg.moi_set, []), coalesce(a.acmg_inheritance, [])))) AS moi_set,
                 coalesce(agg.n_diseases, 0) AS n_diseases,
                 a.gene IS NOT NULL AS in_acmg_sf,
                 a.acmg_inheritance, a.acmg_rules, a.acmg_conditions
          FROM agg FULL OUTER JOIN a ON agg.gene = a.gene
          ORDER BY 1
        ) TO '{moi}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    counts = {
        "acmg_genes": con.execute(f"SELECT count(DISTINCT gene) FROM read_parquet('{acmg}')").fetchone()[0],
        "gene_disease_rows": con.execute(f"SELECT count(*) FROM read_parquet('{gd}')").fetchone()[0],
        "genes_with_moi": con.execute(f"SELECT count(*) FROM read_parquet('{moi}')").fetchone()[0],
    }
    con.close()
    db.record_source("acmg_sf", "annotation", version="ACMG SF v3.3 (ClinGen sheet)", source=src / "acmg_sf.csv",
                     url="https://www.ncbi.nlm.nih.gov/pubmed/40568962", n_rows=counts["acmg_genes"], details=counts)
    db.record_source("gencc", "annotation", version=f"GenCC export {src.name}", source=src / "gencc_submissions.tsv",
                     url="https://thegencc.org/download", n_rows=counts["gene_disease_rows"], details=counts)
    return counts
