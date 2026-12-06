"""Lake views over per-sample partitions. Made-up tables only."""

import duckdb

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
