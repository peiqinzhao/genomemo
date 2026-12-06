"""Population allele frequencies for the alleles we care about -> lake table `freq`.

Sources (kept as downloaded under data/sources/)
  gnomAD v4.1 exomes + genomes, all populations and East Asian (TogoVar's slim VCFs)
  WBBC: 4,480 Han Chinese genomes with North / Central / South / Lingnan frequencies

gnomAD holds ~900 million alleles; only those carried by a sample or listed in ClinVar are
kept, so the table stays laptop-sized. Re-run after adding a sample (`genomemo ingest freq`).

Reading a frequency
  af / af_eas     gnomAD exomes+genomes combined (allele count / allele number)
  NULL            the allele is absent from that source. That means "not observed", which
                  is evidence of rarity only where the source had coverage; this slim file
                  cannot tell an uncovered site from an unobserved allele.
  an              how many chromosomes were assessed; a frequency from a small `an` is noisy.
"""

from __future__ import annotations

import shutil
from pathlib import Path

from .. import db
from ..config import CHROMS, LAKE, SOURCES, TMP

GNOMAD_SETS = ["exomes", "exomes_eas", "genomes", "genomes_eas"]
VCF_COLUMNS = (
    "{'chrom':'VARCHAR','pos':'INTEGER','id':'VARCHAR','ref':'VARCHAR','alt':'VARCHAR',"
    "'qual':'VARCHAR','filter':'VARCHAR','info':'VARCHAR'}"
)


def _gnomad_dir() -> Path:
    dirs = sorted((SOURCES / "gnomad").glob("*"))
    if not dirs:
        raise FileNotFoundError("No gnomAD files. Run: genomemo fetch gnomad")
    return dirs[-1]


def _read_vcf(glob: str) -> str:
    return (
        f"read_csv('{glob}', delim='\t', header=false, comment='#', quote='', escape='', "
        f"auto_detect=false, columns={VCF_COLUMNS})"
    )


def _info_int(tag: str) -> str:
    return f"TRY_CAST(regexp_extract(info, '(?:^|;){tag}=([0-9]+)', 1) AS BIGINT)"


def _info_float(tag: str) -> str:
    return f"TRY_CAST(regexp_extract(info, '(?:^|;){tag}=([0-9.eE+-]+)', 1) AS DOUBLE)"


def ingest_freq(chroms: list[str] | None = None) -> dict:
    """Build `freq`. `chroms` limits the run (for testing); default is every chromosome.

    Works one chromosome at a time so memory stays bounded whatever the machine: the alleles of
    interest on that chromosome are hashed, and the source files are streamed past them.
    """
    chroms = chroms or CHROMS
    gdir = _gnomad_dir()
    wdir = SOURCES / "wbbc" / "GRCh38"
    work = TMP / "freq"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    con = db.connect()
    db.keep_join_order(con)  # stream the source files past the hashed targets, never the reverse
    n_targets = 0
    missing_files: list[str] = []
    for c in chroms:
        con.execute(
            """
            CREATE OR REPLACE TEMP TABLE targets AS
            SELECT DISTINCT chrom, pos, ref, alt FROM (
              SELECT chrom, pos, ref, alt FROM calls WHERE chrom = $c
              UNION ALL SELECT chrom, pos, ref, alt FROM clinvar WHERE chrom = $c)
            """,
            {"c": c},
        )
        n = con.execute("SELECT count(*) FROM targets").fetchone()[0]
        n_targets += n
        if n == 0:
            continue
        branches = []
        for name in GNOMAD_SETS:
            f = gdir / name / f"gnomad_{name.split('_')[0]}.v4.1.{c}.grch38.vcf.gz"
            if not f.exists():
                missing_files.append(str(f))
                continue
            branches.append(
                f"""SELECT '{name}' AS src, v.chrom, v.pos, v.ref, v.alt, v."filter",
                           {_info_int('AC')} AS ac, {_info_int('AN')} AS an, {_info_int('AAC')} AS nhomalt
                    FROM {_read_vcf(str(f))} v SEMI JOIN targets t USING (chrom, pos, ref, alt)"""
            )
        if branches:
            con.execute(
                f"COPY ({' UNION ALL '.join(branches)}) TO '{work / f'gnomad_{c}.parquet'}' (FORMAT parquet, COMPRESSION zstd)"
            )
        w = wdir / f"WBBC.{c}.GRCh38.vcf.gz"
        if w.exists():
            con.execute(
                f"""
                COPY (
                  SELECT v.chrom, v.pos, v.ref, v.alt,
                         {_info_float('AF')} AS af, {_info_int('AN')} AS an,
                         TRY_CAST(regexp_extract(info, 'AA=([0-9]+)', 1) AS BIGINT) AS nhomalt,
                         {_info_float('North_AF')} AS af_north, {_info_float('Central_AF')} AS af_central,
                         {_info_float('South_AF')} AS af_south, {_info_float('Lingnan_AF')} AS af_lingnan
                  FROM {_read_vcf(str(w))} v SEMI JOIN targets t USING (chrom, pos, ref, alt)
                ) TO '{work / f'wbbc_{c}.parquet'}' (FORMAT parquet, COMPRESSION zstd)
                """
            )

    con.execute("RESET disabled_optimizers")
    have_gnomad = next(work.glob("gnomad_*.parquet"), None) is not None
    have_wbbc = next(work.glob("wbbc_*.parquet"), None) is not None
    gnomad_src = (
        f"read_parquet('{work}/gnomad_*.parquet')" if have_gnomad else
        "(SELECT NULL::VARCHAR AS src, NULL::VARCHAR AS chrom, NULL::INTEGER AS pos, NULL::VARCHAR AS ref, "
        'NULL::VARCHAR AS alt, NULL::VARCHAR AS "filter", NULL::BIGINT AS ac, NULL::BIGINT AS an, '
        "NULL::BIGINT AS nhomalt WHERE false)"
    )
    wbbc_src = (
        f"read_parquet('{work}/wbbc_*.parquet')" if have_wbbc else
        "(SELECT NULL::VARCHAR AS chrom, NULL::INTEGER AS pos, NULL::VARCHAR AS ref, NULL::VARCHAR AS alt, "
        "NULL::DOUBLE AS af, NULL::BIGINT AS an, NULL::BIGINT AS nhomalt, NULL::DOUBLE AS af_north, "
        "NULL::DOUBLE AS af_central, NULL::DOUBLE AS af_south, NULL::DOUBLE AS af_lingnan WHERE false)"
    )
    out_dir = LAKE / "freq"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / "freq.parquet"
    order = "list_position([" + ", ".join(f"'{c}'" for c in CHROMS) + "], chrom)"
    all_pop = "src IN ('exomes', 'genomes')"
    eas = "src IN ('exomes_eas', 'genomes_eas')"
    con.execute(
        f"""
        COPY (
          WITH g AS (
            SELECT chrom, pos, ref, alt,
                   sum(ac) FILTER ({all_pop}) / nullif(sum(an) FILTER ({all_pop}), 0) AS af,
                   nullif(sum(an) FILTER ({all_pop}), 0) AS an,
                   sum(nhomalt) FILTER ({all_pop}) AS nhomalt,
                   sum(ac) FILTER ({eas}) / nullif(sum(an) FILTER ({eas}), 0) AS af_eas,
                   nullif(sum(an) FILTER ({eas}), 0) AS an_eas,
                   sum(nhomalt) FILTER ({eas}) AS nhomalt_eas,
                   max(ac / nullif(an, 0)) FILTER (src = 'exomes') AS af_exomes,
                   max(ac / nullif(an, 0)) FILTER (src = 'genomes') AS af_genomes,
                   max("filter") FILTER (src = 'exomes') AS filter_exomes,
                   max("filter") FILTER (src = 'genomes') AS filter_genomes
            FROM {gnomad_src} GROUP BY chrom, pos, ref, alt
          )
          SELECT * FROM (
          SELECT coalesce(g.chrom, w.chrom) AS chrom, coalesce(g.pos, w.pos) AS pos,
                 coalesce(g.ref, w.ref) AS ref, coalesce(g.alt, w.alt) AS alt,
                 g.af, g.an, g.nhomalt, g.af_eas, g.an_eas, g.nhomalt_eas,
                 g.af_exomes, g.af_genomes, g.filter_exomes, g.filter_genomes,
                 w.af AS af_wbbc, w.an AS an_wbbc, w.nhomalt AS nhomalt_wbbc,
                 w.af_north AS af_wbbc_north, w.af_central AS af_wbbc_central,
                 w.af_south AS af_wbbc_south, w.af_lingnan AS af_wbbc_lingnan
          FROM g FULL OUTER JOIN {wbbc_src} w
            ON g.chrom = w.chrom AND g.pos = w.pos AND g.ref = w.ref AND g.alt = w.alt
          ) ORDER BY {order}, pos, ref, alt
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)
        """
    )
    n_rows, n_gnomad, n_eas, n_wbbc = con.execute(
        f"SELECT count(*), count(an), count(an_eas), count(an_wbbc) FROM read_parquet('{out}')"
    ).fetchone()
    con.close()
    shutil.rmtree(work)
    stats = {
        "n_target_alleles": n_targets, "n_rows": n_rows, "n_with_gnomad": n_gnomad, "n_with_gnomad_eas": n_eas,
        "n_with_wbbc": n_wbbc, "chroms": len(chroms), "missing_source_files": len(missing_files),
    }  # fmt: skip
    db.record_source(
        "freq", "annotation", version=f"gnomAD {gdir.name} + WBBC GRCh38", source=gdir,
        url="https://grch38.togovar.org/downloads/ ; https://wbbc.westlake.edu.cn/", n_rows=n_rows, details=stats,
    )  # fmt: skip
    return stats
