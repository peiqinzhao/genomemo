"""AlphaMissense scores for the missense alleles we care about -> lake table `alphamissense`.

The source file scores every possible missense SNV (71 million rows). Only alleles carried by
a sample or listed in ClinVar are kept. Score classes follow the authors' cut-offs:
likely_benign < 0.34 <= ambiguous <= 0.564 < likely_pathogenic. A prediction is supporting
evidence only: it never makes a finding on its own.
"""

from __future__ import annotations

import shutil

from .. import db
from ..config import CHROMS, LAKE, SOURCES


def ingest_alphamissense() -> dict:
    src = SOURCES / "alphamissense" / "hg38" / "AlphaMissense_hg38.tsv.gz"
    if not src.exists():
        raise FileNotFoundError("AlphaMissense file missing. Run: genomemo fetch alphamissense")
    out_dir = LAKE / "alphamissense"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / "alphamissense.parquet"
    order = "list_position([" + ", ".join(f"'{c}'" for c in CHROMS) + "], chrom)"
    con = db.connect()
    db.keep_join_order(con)  # hash the small target table, stream the 71-million-row source
    con.execute(
        """
        CREATE TEMP TABLE targets AS
        SELECT DISTINCT chrom, pos, ref, alt FROM (
          SELECT chrom, pos, ref, alt FROM calls WHERE vtype = 'snv'
          UNION ALL SELECT chrom, pos, ref, alt FROM clinvar WHERE length(ref) = 1 AND length(alt) = 1
        )
        """
    )
    con.execute(
        f"""
        COPY (
          SELECT a.chrom, a.pos, a.ref, a.alt,
                 split_part(a.transcript_id, '.', 1) AS transcript_id, a.uniprot_id, a.protein_variant,
                 a.am_pathogenicity, a.am_class
          FROM read_csv('{src}', delim='\t', header=false, comment='#', quote='', escape='', auto_detect=false,
                 columns={{'chrom':'VARCHAR','pos':'INTEGER','ref':'VARCHAR','alt':'VARCHAR','genome':'VARCHAR',
                          'uniprot_id':'VARCHAR','transcript_id':'VARCHAR','protein_variant':'VARCHAR',
                          'am_pathogenicity':'FLOAT','am_class':'VARCHAR'}}) a
          SEMI JOIN targets t USING (chrom, pos, ref, alt)
          ORDER BY {order}, pos, ref, alt
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)
        """
    )
    n_rows = con.execute(f"SELECT count(*) FROM read_parquet('{out}')").fetchone()[0]
    by_class = dict(con.execute(f"SELECT am_class, count(*) FROM read_parquet('{out}') GROUP BY 1").fetchall())
    con.close()
    stats = {"n_rows": n_rows, "by_class": by_class}
    db.record_source(
        "alphamissense", "annotation", version="AlphaMissense hg38 (Cheng et al. 2023)", source=src,
        url="https://zenodo.org/records/10813168", n_rows=n_rows, details=stats,
    )  # fmt: skip
    return stats
