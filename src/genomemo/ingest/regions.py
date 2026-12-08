"""Where short reads cannot be placed with certainty -> lake table `hard_to_map`.

A read that fits two places of the genome equally well is put on one of them, and a difference between the
two copies then looks like a variant of the person: confident mapping quality, plausible allele balance,
inside the callable regions. Two published descriptions of such stretches, both from GIAB's genome
stratifications for GRCh38 (NIST; `genomemo fetch giab_strat`):

  segdup          segmental duplications: UCSC genomicSuperDups (stretches of 1 kb or more that are at least
                  90% identical to another place), merged when less than 100 bases apart
  nonunique_100   100-base windows that match another place of GRCh38 with up to 2 mismatches and 1 indel
                  (GEM mappability, GIAB's `nonunique_l100_m2_e1`)
  nonunique_250   250-base windows that match another place exactly (`nonunique_l250_m0_e0`)

`hard_to_map`: chrom, start_pos, end_pos (1-based, closed; the BED files are 0-based, half-open), kind.
Intervals of one kind do not overlap; intervals of different kinds do. The table describes the reference
genome, not a sample, and not a person's own copy number: a stretch that is unique in GRCh38 and duplicated in
the person is not in it, and neither is a copy that GRCh38 lacks.

Who uses it: `genomemo candidates` demotes a lead that lies in one of these stretches (the measurement behind
that rule is in the docstring of candidates.py). The per-site reading of a genotype is unchanged:
`genotype_sites` keeps its own, narrower list of gene stretches (`genotype.PARALOG_REGIONS`), which was
measured on carriers.
"""

from __future__ import annotations

import shutil
from pathlib import Path

from .. import db
from ..config import LAKE, SOURCES

TABLE = "hard_to_map"
KINDS = {"segdup": "GRCh38_segdups.bed.gz", "nonunique_100": "GRCh38_nonunique_l100_m2_e1.bed.gz",
         "nonunique_250": "GRCh38_nonunique_l250_m0_e0.bed.gz"}  # fmt: skip
URL = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/"


def latest_dir() -> Path | None:
    """The newest downloaded release that holds every file."""
    have = sorted(d for d in (SOURCES / "giab_strat").glob("*") if all((d / f).exists() for f in KINDS.values()))
    return have[-1] if have else None


def ingest_regions(src: Path | None = None) -> dict:
    src = src or latest_dir()
    if src is None:
        return {"hard_to_map": None, "missing_sources": {"hard_to_map": "genomemo fetch giab_strat"}}
    con = db.scratch()
    out_dir = LAKE / TABLE
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / f"{TABLE}.parquet"
    contigs = ", ".join(f"'chr{c}'" for c in [*range(1, 23), "X", "Y"])
    parts = " UNION ALL ".join(
        f"""SELECT column0 AS chrom, column1 + 1 AS start_pos, column2 AS end_pos, '{kind}' AS kind
            FROM read_csv('{src / name}', delim='\t', header=false, comment='#', quote='', escape='',
                          columns={{'column0': 'VARCHAR', 'column1': 'INTEGER', 'column2': 'INTEGER'}})"""
        for kind, name in KINDS.items()
    )
    con.execute(f"""COPY (SELECT * FROM ({parts}) WHERE chrom IN ({contigs}) AND end_pos >= start_pos
                          ORDER BY chrom, start_pos, kind) TO '{out}' (FORMAT parquet)""")
    stats = {
        kind: {"intervals": n, "mb": round(bp / 1e6, 1)}
        for kind, n, bp in con.execute(
            f"SELECT kind, count(*), sum(end_pos - start_pos + 1) FROM read_parquet('{out}') GROUP BY kind ORDER BY kind"
        ).fetchall()
    }
    n = sum(v["intervals"] for v in stats.values())
    con.close()
    db.record_source("giab_strat", "annotation", version=f"GIAB genome stratifications {src.name} (GRCh38)", source=src,
                     url=URL + src.name + "/", n_rows=n, details={"kinds": stats})  # fmt: skip
    return {"hard_to_map": {"n_intervals": n, "kinds": stats}}
