"""Lake views over per-sample partitions, and the order of an ordered result. Made-up tables only."""

import re
from pathlib import Path

import duckdb
import numpy as np

from genomemo import db


def test_a_new_column_does_not_break_older_partitions(tmp_path, monkeypatch):
    lake = tmp_path / "lake"
    con = duckdb.connect()
    for sample, cols in (("OLD", "'A' AS gene, 'called' AS status"),
                         ("NEW", "'A' AS gene, 'called' AS status, 'reads' AS call_from")):  # fmt: skip
        d = lake / "things" / f"sample={sample}"
        d.mkdir(parents=True)
        con.execute(f"COPY (SELECT {cols}) TO '{d / 'things.parquet'}' (FORMAT parquet)")
    monkeypatch.setattr(db, "LAKE", lake)
    expr = db.lake_datasets()["things"]
    rows = con.execute(f"SELECT sample, gene, call_from FROM {expr} ORDER BY sample").fetchall()
    assert rows == [("NEW", "A", "reads"), ("OLD", "A", None)]


# --- the order of an ordered result -------------------------------------------------------------
#
# Every connection of the project runs with preserve_insertion_order=false (`db._configure`). With that setting
# DuckDB 2.0.1 hands back `con.execute("... ORDER BY ...").to_arrow_table()` out of order (measured 2026-12-09:
# 0 of 8 runs in order from 260,000 rows on; `fetchall`, `fetchnumpy` and `con.sql(...).pl()` 8 of 8). Several
# modules line a matrix up with the rows of an ordered query (the ancestry and score references), so the forms
# they read with are checked here, and the form that fails is kept out of the code.

ORDERED = "SELECT k FROM (SELECT (i * 7919) % 3000017 AS k FROM range(3000000) t(i)) ORDER BY k"


def _in_order(values) -> bool:
    a = np.asarray(values)
    return bool((a[1:] >= a[:-1]).all())


def test_an_ordered_result_comes_back_in_order_in_the_forms_the_project_reads(tmp_path, monkeypatch):
    monkeypatch.setattr(db, "TMP", tmp_path)
    con = db.scratch()
    con.execute("SET threads=4")
    assert con.execute("SELECT current_setting('preserve_insertion_order')").fetchone()[0] is False
    for _ in range(3):
        assert _in_order(con.execute(ORDERED).fetchnumpy()["k"])
        assert _in_order([r[0] for r in con.execute(ORDERED).fetchall()])
        assert _in_order(con.sql(ORDERED).pl()["k"].to_numpy())


def test_no_module_reads_a_cursor_result_as_arrow():
    src = Path(db.__file__).parent
    arrow = re.compile(r"\.(to_arrow_table|fetch_arrow_table|fetch_record_batch|to_arrow_reader|arrow)\(")
    found = [f"{f.relative_to(src)}:{n}" for f in sorted(src.rglob("*.py"))
             for n, line in enumerate(f.read_text().splitlines(), 1) if arrow.search(line)]  # fmt: skip
    assert not found, (f"{found}: an Arrow export of a DuckDB result can lose the ORDER BY (see above); "
                       "read it with fetchall, fetchnumpy or con.sql(...).pl(), and add that form to the test above")  # fmt: skip
