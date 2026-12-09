"""DuckDB access to the Parquet lake.

The lake (data/lake/) is the source of truth. Every directory in it becomes a view named
after the directory; a directory whose children are `key=value` folders is read as a
hive-partitioned dataset. Nothing is stored in DuckDB itself, so a connection is cheap and
always reflects what is on disk.
"""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import duckdb

from . import staging
from .config import CHROMS, DB_PATH, DUCKDB_MEMORY_LIMIT, DUCKDB_THREADS, LAKE, TMP

META_DIR = LAKE / "_meta"


def _sql_str(value: str | Path) -> str:
    return "'" + str(value).replace("'", "''") + "'"


def lake_datasets() -> dict[str, str]:
    """Map view name -> read_parquet(...) expression for every dataset in the lake."""
    out: dict[str, str] = {}
    if not LAKE.exists():
        return out
    for d in sorted(p for p in LAKE.iterdir() if p.is_dir() and not p.name.startswith("_")):
        if any(c.is_dir() and "=" in c.name for c in d.iterdir()):
            if next(d.glob("*/*.parquet"), None):
                # union_by_name: a module that gains a column must not break the view for samples
                # written before it; their rows read NULL there until the module is re-run.
                out[d.name] = (
                    f"read_parquet({_sql_str(d / '*/*.parquet')}, hive_partitioning=true, union_by_name=true)"
                )
        elif next(d.glob("*.parquet"), None):
            out[d.name] = f"read_parquet({_sql_str(d / '*.parquet')})"
    return out


def _configure(con: duckdb.DuckDBPyConnection) -> None:
    TMP.mkdir(parents=True, exist_ok=True)
    con.execute(f"SET memory_limit={_sql_str(DUCKDB_MEMORY_LIMIT)}")
    con.execute(f"SET threads={DUCKDB_THREADS}")
    con.execute(f"SET temp_directory={_sql_str(TMP / 'duckdb')}")
    con.execute("SET enable_progress_bar=false")
    # Big scans buffer far less when row order need not be kept; every COPY that cares has ORDER BY.
    con.execute("SET preserve_insertion_order=false")


def register(con: duckdb.DuckDBPyConnection) -> list[str]:
    """Create views and helper macros. Returns the view names."""
    names = []
    for name, expr in lake_datasets().items():
        con.execute(f'CREATE OR REPLACE VIEW "{name}" AS SELECT * FROM {expr}')
        names.append(name)
    if META_DIR.exists() and next(META_DIR.glob("*.json"), None):
        con.execute(
            "CREATE OR REPLACE VIEW sources AS SELECT * FROM "
            f"read_json({_sql_str(META_DIR / '*.json')}, union_by_name=true, "
            "columns={name:'VARCHAR', kind:'VARCHAR', version:'VARCHAR', source:'VARCHAR', "
            "url:'VARCHAR', ingested_at:'VARCHAR', n_rows:'BIGINT', details:'JSON'})"
        )
        names.append("sources")
    chrom_list = "[" + ", ".join(_sql_str(c) for c in CHROMS) + "]"
    con.execute(f"CREATE OR REPLACE MACRO chrom_rank(c) AS list_position({chrom_list}, c)")
    if "callable" in names:
        # True  -> the site lies in a region where this sample's genotype can be trusted.
        # False -> it does not. NULL -> the sample has no callable-region information.
        con.execute(
            """
            CREATE OR REPLACE MACRO is_callable(s, c, p) AS (
              CASE WHEN NOT EXISTS (SELECT 1 FROM callable WHERE sample = s) THEN NULL
                   ELSE EXISTS (SELECT 1 FROM callable
                                WHERE sample = s AND chrom = c AND start_pos <= p AND end_pos >= p)
              END)
            """
        )
    return names


def connect() -> duckdb.DuckDBPyConnection:
    """In-memory connection with all lake views registered."""
    con = duckdb.connect()
    _configure(con)
    register(con)
    return con


def keep_join_order(con: duckdb.DuckDBPyConnection) -> None:
    """Make joins run as written: the right-hand table is hashed, the left-hand one streamed.

    DuckDB cannot estimate the size of a compressed text file (it guesses a few dozen rows), so
    when a huge source file is joined to a small table it hashes the huge side and runs out of
    memory. Call this before such a query and write it as `FROM big SEMI JOIN small`.
    """
    con.execute("SET disabled_optimizers='join_order,build_side_probe_side'")


def scratch() -> duckdb.DuckDBPyConnection:
    """Bare connection for ingestion jobs (no views)."""
    con = duckdb.connect()
    _configure(con)
    return con


def build_db_file() -> Path:
    """Write data/genome.duckdb holding the same views, for use with the duckdb CLI."""
    if DB_PATH.exists():
        DB_PATH.unlink()
    con = duckdb.connect(str(DB_PATH))
    register(con)
    con.close()
    return DB_PATH


def record_source(
    name: str,
    kind: str,
    *,
    version: str | None,
    source: str | Path | None,
    url: str | None = None,
    n_rows: int | None = None,
    details: dict[str, Any] | None = None,
) -> None:
    """Register provenance for a dataset so every answer can cite what it was computed from."""
    META_DIR.mkdir(parents=True, exist_ok=True)
    payload = {
        "name": name,
        "kind": kind,
        "version": version,
        "source": str(source) if source else None,
        "url": url,
        "ingested_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "n_rows": n_rows,
        "details": details or {},
    }
    staging.write_text(META_DIR / f"{name}.json", json.dumps(payload, indent=2, ensure_ascii=False))
