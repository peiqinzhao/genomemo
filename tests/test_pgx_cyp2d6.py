"""CYP2D6 from the reads reaches PharmCAT as an outside call: only a `called` result, in PharmCAT's
names, marked as coming from the reads. Synthetic rows only."""

from __future__ import annotations

import duckdb
import pytest

from genomemo.pgx import outside
from genomemo.reads import cyp2d6 as m

KNOWN = {"*1", "*2", "*4", "*5", "*10", "*36", "*36 + *10", "*36x2 + *10", "*1x≥3", "*2x2"}


def lake(rows: list[dict]) -> duckdb.DuckDBPyConnection:
    """A connection with a `cyp2d6` view shaped like the lake table (sample + SCHEMA)."""
    con = duckdb.connect()
    cols = [("sample", "VARCHAR"), *m.SCHEMA]
    con.execute(f"CREATE TABLE rows_ ({', '.join(f'{c} {t}' for c, t in cols)})")
    for r in rows:
        full = {c: None for c, _ in cols} | r
        con.execute(f"INSERT INTO rows_ VALUES ({', '.join('?' for _ in cols)})", [full[c] for c, _ in cols])
    con.execute(f"CREATE VIEW {m.TABLE} AS SELECT * FROM rows_")
    return con


@pytest.fixture
def provider_env(monkeypatch):
    monkeypatch.setattr(m.db, "lake_datasets", lambda: {m.TABLE: "x"})
    monkeypatch.setattr(m, "pharmcat_names", lambda jar: KNOWN)
    import genomemo.pgx.pharmcat as pc

    monkeypatch.setattr(pc, "find_bundle", lambda version=None: pc.Bundle("9.9.9", pc.PHARMCAT_HOME / "9.9.9"))


def test_cyp2d6_is_one_of_the_outside_sources():
    names = {f.__module__ for f in outside.providers()}
    assert "genomemo.reads.cyp2d6" in names


def test_a_called_result_is_passed_in_pharmcat_names(provider_env):
    con = lake([{"sample": "S1", "status": "called", "diplotype": "*1/*36+*36+*10", "tool": "Cyrius",
                 "tool_version": "1.1.1", "agreement": "same", "second_tool": "PyPGx", "second_tool_version": "0.28.0"}])  # fmt: skip
    (call,) = m.pharmcat_outside_calls(con, "S1")
    assert call.gene == "CYP2D6" and call.usable
    assert call.diplotype == "*1/*36x2 + *10"
    assert call.tool == "Cyrius 1.1.1 (genomemo reads cyp2d6)"
    assert "inferred from the reads" in call.note and "PyPGx 0.28.0 calls the same diplotype" in call.note
    assert call.tsv_line() == "CYP2D6\t*1/*36x2 + *10"


@pytest.mark.parametrize("status", ["ambiguous", "low_confidence", "no_call"])
def test_anything_but_called_stays_out_of_pharmcat_with_the_reason(provider_env, status):
    con = lake([{"sample": "S1", "status": status, "diplotype": "*1/*2" if status != "no_call" else None,
                 "reason": "a reason", "tool": "Cyrius", "tool_version": "1.1.1"}])  # fmt: skip
    (call,) = m.pharmcat_outside_calls(con, "S1")
    assert not call.usable and call.diplotype is None
    assert call.reason == f"CYP2D6 from the reads (Cyrius 1.1.1): {status.replace('_', ' ')}: a reason"


def test_a_called_result_cpic_has_no_function_for_is_not_passed(provider_env):
    con = lake([{"sample": "S1", "status": "called", "diplotype": "*1/*999", "tool": "Cyrius", "tool_version": "1.1.1"}])
    (call,) = m.pharmcat_outside_calls(con, "S1")
    assert not call.usable and "no CPIC function for *999" in call.reason


def test_no_row_or_no_table_means_no_outside_call(provider_env, monkeypatch):
    con = lake([{"sample": "S1", "status": "called", "diplotype": "*1/*2", "tool": "Cyrius", "tool_version": "1.1.1"}])
    assert m.pharmcat_outside_calls(con, "S2") == []  # PharmCAT's own "not called" stands
    monkeypatch.setattr(m.db, "lake_datasets", dict)
    assert m.pharmcat_outside_calls(con, "S1") == []


def test_pgx_genes_says_where_the_cyp2d6_call_came_from(provider_env):
    con = lake([
        {"sample": "S1", "status": "called", "diplotype": "*2x2/*4", "tool": "Cyrius", "tool_version": "1.1.1"},
        {"sample": "S2", "status": "ambiguous", "diplotype": "*1/*2 OR *1/*4", "reason": "tools disagree",
         "tool": "Cyrius", "tool_version": "1.1.1"},
    ])  # fmt: skip
    for sample, call_source, status, expected in [
        ("S1", "OUTSIDE", "called", ("reads", "Cyrius 1.1.1 (genomemo reads cyp2d6)")),
        ("S2", "NONE", "not_called", (None, None)),
    ]:
        calls = m.pharmcat_outside_calls(con, sample)
        g = duckdb.connect()
        g.execute("CREATE TEMP TABLE pgx_genes_out (gene VARCHAR, call_source VARCHAR, status VARCHAR, "
                  "not_called_reason VARCHAR, pharmcat_version VARCHAR)")  # fmt: skip
        g.execute("INSERT INTO pgx_genes_out VALUES ('CYP2D6', ?, ?, ?, '3.4.0')",
                  [call_source, status, "PharmCAT does not call CYP2D6 from a VCF" if status == "not_called" else None])  # fmt: skip
        g.execute("CREATE TEMP TABLE pgx_drugs_out (drug VARCHAR, matched BOOLEAN, genes VARCHAR[], notes VARCHAR)")
        g.execute("INSERT INTO pgx_drugs_out VALUES ('codeine', ?, ['CYP2D6'], NULL)", [status == "called"])
        outside.annotate(g, calls)
        call_from, call_tool, reason = g.execute(
            "SELECT call_from, call_tool, not_called_reason FROM pgx_genes_out").fetchone()  # fmt: skip
        assert (call_from, call_tool) == expected
        if sample == "S2":
            # The reads tool's own words replace "PharmCAT does not call CYP2D6": the reads were looked at.
            assert reason == "CYP2D6 from the reads (Cyrius 1.1.1): ambiguous: tools disagree"
        else:
            notes = g.execute("SELECT outside_genes, notes FROM pgx_drugs_out").fetchone()
            assert notes[0] == ["CYP2D6"] and notes[1].startswith("inferred: CYP2D6 typed from the reads by Cyrius")
