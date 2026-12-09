"""Where short reads cannot be placed with certainty -> lake table `hard_to_map`; tandem repeats and homopolymers ->
lake table `tandem_repeats`.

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

`tandem_repeats`: chrom, start_pos, end_pos (1-based, closed). GIAB's `AllTandemRepeatsandHomopolymers_slop5` from the
same release (its LowComplexity group): the union of Tandem Repeats Finder and RepeatMasker simple-repeat and
low-complexity stretches, satellites, perfect di-, tri- and tetranucleotide repeats of 10 bases or more, perfect
homopolymers of 7 bases or more and imperfect ones of 11 or more, each widened by 5 bases on both sides and merged.
A separate table, not a kind of `hard_to_map`: a repeat is a statement about what an insertion or deletion inside it
usually means (ACMG BP3 against PM4) and about how well indel calls there hold, not about where reads are placed, and
every reader of `hard_to_map` takes any of its kinds as a reason to demote a lead. Read by `genomemo candidates` for
in-frame rows only (kind inframe; the measurement is in the docstring of candidates.py).

Who uses `hard_to_map`: `genomemo candidates` demotes a lead that lies in one of these stretches (the measurement behind
that rule is in the docstring of candidates.py). The per-site reading of a genotype is unchanged:
`genotype_sites` keeps its own, narrower list of gene stretches (`genotype.PARALOG_REGIONS`), which was
measured on carriers.
"""

from __future__ import annotations

from pathlib import Path

from .. import db, staging
from ..config import LAKE, SOURCES

TABLE = "hard_to_map"
KINDS = {"segdup": "GRCh38_segdups.bed.gz", "nonunique_100": "GRCh38_nonunique_l100_m2_e1.bed.gz",
         "nonunique_250": "GRCh38_nonunique_l250_m0_e0.bed.gz"}  # fmt: skip
TR_TABLE = "tandem_repeats"
TR_FILE = "GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz"
URL = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/"
CONTIGS = [f"chr{c}" for c in [*range(1, 23), "X", "Y"]]


def latest_dir() -> Path | None:
    """The newest downloaded release that holds every file of `hard_to_map`."""
    have = sorted(d for d in (SOURCES / "giab_strat").glob("*") if all((d / f).exists() for f in KINDS.values()))
    return have[-1] if have else None


def latest_tr_dir() -> Path | None:
    """The newest downloaded release that holds the tandem-repeat file (fetched later than the others: an older
    download lacks it until `genomemo fetch giab_strat` runs again)."""
    have = sorted(d for d in (SOURCES / "giab_strat").glob("*") if (d / TR_FILE).exists())
    return have[-1] if have else None


def _bed_sql(path: Path) -> str:
    return f"""read_csv('{path}', delim='\t', header=false, comment='#', quote='', escape='',
                        columns={{'column0': 'VARCHAR', 'column1': 'INTEGER', 'column2': 'INTEGER'}})"""


def ingest_tandem_repeats(src: Path) -> dict:
    con = db.scratch()
    out_dir = staging.stage(LAKE / TR_TABLE)
    out = out_dir / f"{TR_TABLE}.parquet"
    contigs = ", ".join(f"'{c}'" for c in CONTIGS)
    con.execute(f"""COPY (SELECT column0 AS chrom, column1 + 1 AS start_pos, column2 AS end_pos FROM {_bed_sql(src / TR_FILE)}
                          WHERE column0 IN ({contigs}) AND column2 > column1 ORDER BY chrom, start_pos)
                    TO '{out}' (FORMAT parquet, COMPRESSION zstd)""")  # fmt: skip
    n, bp = con.execute(f"SELECT count(*), sum(end_pos - start_pos + 1) FROM read_parquet('{out}')").fetchone()
    con.close()
    staging.publish(out_dir)
    stats = {"n_intervals": n, "mb": round((bp or 0) / 1e6, 1), "file": TR_FILE}
    db.record_source(TR_TABLE, "annotation",
                     version=f"GIAB genome stratifications {src.name} (GRCh38), AllTandemRepeatsandHomopolymers_slop5",
                     source=src / TR_FILE, url=URL + src.name + "/GRCh38@all/LowComplexity/", n_rows=n, details=stats)  # fmt: skip
    return stats


def ingest_regions(src: Path | None = None) -> dict:
    """Both tables from the newest downloaded release (or from `src`); a table whose file is missing is named in
    `missing_sources` and left as it was."""
    out: dict = {}
    missing: dict[str, str] = {}
    if src is not None:
        tr_src = src if (src / TR_FILE).exists() else None
    else:
        src, tr_src = latest_dir(), latest_tr_dir()
    if src is None:
        out["hard_to_map"] = None
        missing["hard_to_map"] = "genomemo fetch giab_strat"
    elif all((src / f).exists() for f in KINDS.values()):
        out["hard_to_map"] = _ingest_hard_to_map(src)
    else:
        out["hard_to_map"] = None
        missing["hard_to_map"] = "genomemo fetch giab_strat"
    if tr_src is None:
        out["tandem_repeats"] = None
        missing["tandem_repeats"] = "genomemo fetch giab_strat"
    else:
        out["tandem_repeats"] = ingest_tandem_repeats(tr_src)
    if missing:
        out["missing_sources"] = missing
    return out


def _ingest_hard_to_map(src: Path) -> dict:
    con = db.scratch()
    out_dir = staging.stage(LAKE / TABLE)
    out = out_dir / f"{TABLE}.parquet"
    contigs = ", ".join(f"'{c}'" for c in CONTIGS)
    parts = " UNION ALL ".join(
        f"""SELECT column0 AS chrom, column1 + 1 AS start_pos, column2 AS end_pos, '{kind}' AS kind
            FROM {_bed_sql(src / name)}"""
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
    staging.publish(out_dir)
    db.record_source("giab_strat", "annotation", version=f"GIAB genome stratifications {src.name} (GRCh38)", source=src,
                     url=URL + src.name + "/", n_rows=n, details={"kinds": stats})  # fmt: skip
    return {"n_intervals": n, "kinds": stats}
