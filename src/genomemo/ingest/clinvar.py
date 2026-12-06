"""Ingest the ClinVar GRCh38 VCF into lake/clinvar/clinvar.parquet.

ClinVar names contigs 1..22, X, Y, MT; they are renamed to chr-style and the records go
through the same normalisation as sample calls, so the two join on (chrom, pos, ref, alt).
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

from .. import db
from ..config import CHROMS, LAKE, REF_FASTA, SOURCES, TMP
from ..vcftools import chr_rename_map, parse_norm_stats, require, run_pipeline, vcf_header

INFO_FIELDS = [
    "ALLELEID", "CLNSIG", "CLNSIGCONF", "CLNREVSTAT", "CLNDN", "CLNDISDB", "CLNVC",
    "GENEINFO", "MC", "ORIGIN", "RS", "AF_ESP", "AF_EXAC", "AF_TGP", "CLNHGVS",
]  # fmt: skip

# ClinVar review status -> gold stars, as defined by ClinVar.
STARS_SQL = """
CASE
  WHEN review_status = 'practice_guideline' THEN 4
  WHEN review_status = 'reviewed_by_expert_panel' THEN 3
  WHEN review_status = 'criteria_provided,_multiple_submitters,_no_conflicts' THEN 2
  WHEN review_status IN ('criteria_provided,_single_submitter',
                         'criteria_provided,_conflicting_classifications') THEN 1
  ELSE 0
END
"""

SIG_SQL = """
CASE
  WHEN clnsig IS NULL THEN 'none'
  WHEN starts_with(clnsig, 'Conflicting') THEN 'conflicting'
  WHEN starts_with(clnsig, 'Pathogenic/Likely_pathogenic') THEN 'P/LP'
  WHEN starts_with(clnsig, 'Pathogenic') THEN 'P'
  WHEN starts_with(clnsig, 'Likely_pathogenic') THEN 'LP'
  WHEN starts_with(clnsig, 'Uncertain_significance') THEN 'VUS'
  WHEN starts_with(clnsig, 'Benign/Likely_benign') THEN 'B/LB'
  WHEN starts_with(clnsig, 'Benign') THEN 'B'
  WHEN starts_with(clnsig, 'Likely_benign') THEN 'LB'
  WHEN contains(clnsig, 'drug_response') THEN 'drug_response'
  WHEN contains(clnsig, 'risk') THEN 'risk'
  WHEN contains(clnsig, 'protective') THEN 'protective'
  ELSE 'other'
END
"""


def latest_clinvar_vcf() -> Path:
    candidates = sorted((SOURCES / "clinvar").glob("*/clinvar.vcf.gz"))
    if not candidates:
        raise FileNotFoundError(f"No clinvar.vcf.gz under {SOURCES / 'clinvar'}/<date>/. Run `genomemo fetch clinvar`.")
    return candidates[-1]


def ingest_clinvar(vcf: Path | None = None) -> dict:
    require("bcftools")
    vcf = vcf or latest_clinvar_vcf()
    header = vcf_header(vcf)
    m = re.search(r"^##fileDate=(\S+)", header, flags=re.MULTILINE)
    version = m.group(1) if m else vcf.parent.name

    TMP.mkdir(parents=True, exist_ok=True)
    tsv = TMP / "clinvar.tsv"
    log = TMP / "clinvar.ingest.log"
    fmt = "%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT" + "".join(f"\\t%INFO/{f}" for f in INFO_FIELDS) + "\\n"
    stages = [
        ["bcftools", "annotate", "--rename-chrs", str(chr_rename_map()), "-Ou", str(vcf)],
        ["bcftools", "view", "-t", ",".join(CHROMS), "-Ou", "-"],
        ["bcftools", "norm", "-f", str(REF_FASTA), "-m", "-any", "-c", "w", "-Ou", "-"],
        ["bcftools", "query", "-f", fmt, "-"],
    ]
    stderr = run_pipeline(stages, tsv, log)
    norm_stats = parse_norm_stats(stderr)

    out_dir = LAKE / "clinvar"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / "clinvar.parquet"

    columns = {
        "chrom": "VARCHAR", "pos": "INTEGER", "variation_id": "BIGINT", "ref": "VARCHAR", "alt": "VARCHAR",
        "allele_id": "BIGINT", "clnsig": "VARCHAR", "clnsigconf": "VARCHAR", "review_status": "VARCHAR",
        "conditions": "VARCHAR", "disease_ids": "VARCHAR", "variant_class": "VARCHAR", "geneinfo": "VARCHAR",
        "mc": "VARCHAR", "origin": "VARCHAR", "rs": "VARCHAR", "af_esp": "DOUBLE", "af_exac": "DOUBLE",
        "af_tgp": "DOUBLE", "hgvs_g": "VARCHAR",
    }  # fmt: skip
    col_sql = ", ".join(f"'{k}':'{v}'" for k, v in columns.items())
    chrom_list = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"
    con = db.scratch()
    con.execute(
        f"""
        COPY (
          WITH raw AS (
            SELECT * FROM read_csv('{tsv}', delim='\t', header=false, quote='', escape='',
                                   nullstr='.', auto_detect=false, columns={{{col_sql}}})
          ),
          shaped AS (
            SELECT *, {SIG_SQL} AS sig, {STARS_SQL} AS stars FROM raw
          )
          SELECT
            chrom, pos, ref, alt,
            variation_id, allele_id,
            CASE WHEN rs IS NOT NULL THEN 'rs' || split_part(rs, '|', 1) END AS rsid,
            split_part(geneinfo, ':', 1) AS gene,
            regexp_extract_all(geneinfo, '([^:|]+):[0-9]+', 1) AS genes,
            sig,
            sig IN ('P', 'LP', 'P/LP') AS is_plp,
            (sig = 'conflicting' AND regexp_matches(coalesce(clnsigconf, ''), '(^|\\|)(Pathogenic|Likely_pathogenic)'))
              AS conflicting_with_plp,
            contains(coalesce(clnsig, ''), 'low_penetrance') AS low_penetrance,
            stars::TINYINT AS stars,
            clnsig, clnsigconf, review_status,
            replace(conditions, '_', ' ') AS conditions,
            disease_ids,
            variant_class,
            array_to_string(regexp_extract_all(coalesce(mc, ''), '\\|([A-Za-z0-9_]+)', 1), ',') AS consequence,
            origin,
            af_esp, af_exac, af_tgp,
            -- NULL, not 0, when ClinVar gives no frequency at all: "no data" is not "never seen"
            CASE WHEN coalesce(af_esp, af_exac, af_tgp) IS NOT NULL
                 THEN greatest(coalesce(af_esp, 0), coalesce(af_exac, 0), coalesce(af_tgp, 0)) END AS af_max_legacy,
            hgvs_g
          FROM shaped
          WHERE alt IS NOT NULL
          ORDER BY list_position({chrom_list}, chrom), pos, ref, alt
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)
        """
    )
    n_rows, n_plp = con.execute(
        f"SELECT count(*), count(*) FILTER (WHERE is_plp) FROM read_parquet('{out}')"
    ).fetchone()
    by_sig = dict(
        con.execute(f"SELECT sig, count(*) FROM read_parquet('{out}') GROUP BY 1 ORDER BY 2 DESC").fetchall()
    )
    con.close()
    tsv.unlink(missing_ok=True)
    stats = {"n_rows": n_rows, "n_plp": n_plp, "by_sig": by_sig, "norm": norm_stats}
    db.record_source(
        "clinvar",
        "annotation",
        version=version,
        source=vcf,
        url="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/",
        n_rows=n_rows,
        details=stats,
    )
    return {"version": version, **stats}
