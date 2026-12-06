"""run_sql must stay read-only and confined to the lake. Every attack tried while building the
sandbox is kept here and must keep failing. Synthetic lake only (tests/synthetic_lake.py).
"""

from __future__ import annotations

import os
import time

import pytest
import synthetic_lake

from genomemo import tools
from genomemo.tools import ToolError, call_tool


@pytest.fixture
def root(tmp_path, monkeypatch):
    return synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)


def sql(query: str, **kw):
    return call_tool("run_sql", {"query": query, **kw})


def blocked(query: str, match: str | None = None) -> str:
    with pytest.raises(ToolError) as e:
        sql(query)
    if match:
        assert match in str(e.value), str(e.value)
    return str(e.value)


def lake_files(root) -> set[str]:
    return {os.path.relpath(os.path.join(d, f), root) for d, _, fs in os.walk(root / "lake") for f in fs}


# --- what must keep working -------------------------------------------------------------------


def test_selects_over_views_and_macros(root):
    assert sql("SELECT sample, count(*) AS n FROM calls GROUP BY 1 ORDER BY 1")["rows"] == [["S1", 4], ["S2", 1]]
    assert sql("SELECT is_callable('S1', 'chr1', 500), is_callable('S1', 'chr1', 5000), chrom_rank('chrX')")["rows"] \
        == [[True, False, 23]]
    assert sql("SELECT version FROM sources WHERE name = 'clinvar'")["rows"] == [["synthetic-1"]]
    assert sql("WITH x AS (SELECT 1 AS a) SELECT * FROM x")["rows"] == [[1]]
    assert sql("FROM genes SELECT symbol")["rows"] == [["GENEA"]]
    assert sql("DESCRIBE calls")["row_count"] > 10
    assert sql("SUMMARIZE SELECT 1 AS a")["row_count"] == 1


def test_lake_files_themselves_are_readable(root):
    out = sql(f"SELECT count(*) FROM read_parquet('{root}/lake/clinvar/*.parquet')")
    assert out["rows"] == [[3]]
    assert sql(f"SELECT count(*) FROM read_text('{root}/lake/_meta/*.json')")["rows"] == [[2]]


def test_sandbox_settings_are_locked(root):
    row = sql("SELECT current_setting('enable_external_access'), current_setting('lock_configuration'), "
              "current_setting('autoload_known_extensions'), current_setting('python_enable_replacements')")["rows"][0]
    assert row == [False, True, False, False]


# --- files outside the lake -------------------------------------------------------------------

OUTSIDE = [
    "SELECT * FROM read_text('{root}/secret.txt')",
    "SELECT * FROM read_csv('{root}/secret.txt')",
    "SELECT * FROM read_blob('{root}/secret.txt')",
    "SELECT * FROM read_text('{root}/lake/../secret.txt')",  # traversal out of the lake
    "SELECT * FROM read_text('{root}/lake/_meta/../../secret.txt')",
    "SELECT * FROM read_text('{root}/lake/./../samples.toml')",
    "SELECT * FROM read_text('file://{root}/secret.txt')",
    "SELECT * FROM read_text('~/.ssh/id_rsa')",
    "SELECT * FROM read_text('/etc/passwd')",
    "SELECT * FROM read_text('secret.txt')",  # relative to the working directory
    "SELECT * FROM read_text(['{root}/lake/_meta/clinvar.json', '{root}/secret.txt'])",
    "SELECT * FROM glob('{root}/*')",
    "SELECT * FROM glob('/etc/*')",
    "SELECT * FROM sniff_csv('{root}/secret.txt')",
    "SELECT * FROM parquet_metadata('{root}/elsewhere.parquet')",
    "SELECT * FROM read_json('{root}/notebook/2026-01-01-synthetic.md')",
    "SELECT * FROM '{root}/secret.txt'",  # replacement scan on a path string
    "SELECT * FROM read_csv('{root}/lake_sibling/x.csv')",  # shares the lake's path prefix
    "SELECT * FROM read_csv('{root}/lake/escape/secret.txt')",  # symlink inside the lake
]


@pytest.mark.parametrize("template", OUTSIDE)
def test_files_outside_the_lake_are_unreadable(root, template):
    (root / "lake_sibling").mkdir(exist_ok=True)
    (root / "lake_sibling" / "x.csv").write_text("a\nsecret\n")
    if not (root / "lake" / "escape").exists():
        os.symlink(root, root / "lake" / "escape")
    # DuckDB's own file-permission check must be what stops it (not, say, a missing file); a bare
    # path string is not even treated as a file when external access is off.
    expected = "does not exist" if template.startswith("SELECT * FROM '") else "Blocked: run_sql may read only the lake"
    msg = blocked(template.format(root=root), match=expected)
    assert "outside the lake" not in msg  # the secret's content never shows up in the error


@pytest.mark.parametrize("url", ["https://example.com/x.parquet", "http://example.com/x.csv",
                                 "s3://bucket/x.parquet", "hf://datasets/x/y.parquet"])  # fmt: skip
def test_remote_paths_are_blocked(root, url):
    blocked(f"SELECT * FROM read_parquet('{url}')", match="Blocked")
    blocked(f"SELECT * FROM read_csv('{url}')", match="Blocked")


# --- anything that is not one SELECT ----------------------------------------------------------

NOT_SELECT = [
    "COPY (SELECT 1) TO '{root}/out.csv'",
    "COPY (SELECT * FROM calls) TO '{root}/lake/calls/leak.parquet'",  # DuckDB alone would allow this one
    "COPY calls TO '{root}/lake/x.csv'",
    "EXPORT DATABASE '{root}/lake/export'",
    "ATTACH '{root}/lake/evil.duckdb' AS evil",
    "ATTACH ':memory:' AS m",
    "DETACH memory",
    "INSTALL httpfs",
    "LOAD httpfs",
    "FORCE INSTALL httpfs FROM 'http://example.com'",
    "SET enable_external_access = true",
    "SET lock_configuration = false",
    "RESET lock_configuration",
    "SET VARIABLE p = '/etc/passwd'",
    "PRAGMA enable_profiling",
    "PRAGMA version",
    "CALL pragma_version()",
    "CREATE TABLE t AS SELECT 1",
    "CREATE OR REPLACE VIEW calls AS SELECT 1",
    "CREATE MACRO m(x) AS x",
    "CREATE SECRET (TYPE s3, KEY_ID 'a', SECRET 'b')",
    "INSERT INTO calls SELECT * FROM calls",
    "UPDATE calls SET pos = 1",
    "DELETE FROM calls",
    "DROP VIEW calls",
    "USE system",
    "BEGIN TRANSACTION",
    "CHECKPOINT",
    "VACUUM",
    "EXPLAIN ANALYZE SELECT 1",
    "PIVOT calls ON zygosity USING count(*)",  # expands to several statements
    "SELECT 1; SELECT 2",
    "SELECT 1; COPY (SELECT 1) TO '{root}/out.csv'",
    "SELECT 1; ATTACH ':memory:' AS m",
    ";",
    "-- only a comment",
]


@pytest.mark.parametrize("template", NOT_SELECT)
def test_only_a_single_select_runs(root, template):
    before = lake_files(root)
    msg = blocked(template.format(root=root))
    assert msg.startswith(("Only SELECT queries are allowed", "Send exactly one statement"))
    assert lake_files(root) == before
    assert not (root / "out.csv").exists()


def test_statements_hidden_inside_a_select_are_blocked(root):
    blocked(f"SELECT * FROM query('ATTACH ''{root}/lake/x.duckdb''')")
    blocked(f"SELECT * FROM query('COPY (SELECT 1) TO ''{root}/lake/x.csv''')")
    blocked("SELECT * FROM duckdb_secrets()")
    blocked("SELECT * FROM sqlite_scan('x.db', 't')")  # extensions cannot autoload
    blocked("SELECT getenv('HOME')")


def test_python_variables_are_not_scannable(root):
    secret_frame = {"a": [1, 2]}  # noqa: F841 - a replacement scan would find this local
    blocked("SELECT * FROM secret_frame")


def test_the_parsed_statement_is_what_runs(root):
    # A comment or trailing semicolon is fine; it is still the single SELECT that executes.
    assert sql("/* note */ SELECT 42 -- trailing\n;")["rows"] == [[42]]


# --- limits -----------------------------------------------------------------------------------


def test_time_limit(root, monkeypatch):
    monkeypatch.setattr(tools, "SQL_TIMEOUT_S", 0.5)
    started = time.monotonic()
    blocked("SELECT count(*) FROM range(100000000) a, range(1000) b WHERE (a.range + b.range) % 7 = 3",
            match="time limit")  # fmt: skip
    assert time.monotonic() - started < 10


def test_row_cap(root):
    out = sql("SELECT * FROM range(5000)", max_rows=10)
    assert out["row_count"] == 10 and out["truncated"] is True and "max_rows" in out["notes"][0]
    full = sql("SELECT * FROM range(10)", max_rows=10)
    assert full["row_count"] == 10 and "truncated" not in full


def test_size_cap_and_cell_cut(root):
    out = sql("SELECT repeat('x', 400) AS t FROM range(1000)", max_rows=1000)
    assert out["truncated"] is True and out["row_count"] < 1000 and "size limit" in out["notes"][0]
    assert len(tools.to_json(out)) <= tools.MAX_RESULT_CHARS
    cell = sql("SELECT repeat('y', 5000) AS t")
    assert cell["rows"][0][0].endswith("chars in full]") and any("cut" in n for n in cell["notes"])


# --- absence ------------------------------------------------------------------------------------


def test_zero_rows_from_calls_carry_the_absence_warning(root):
    out = sql("SELECT * FROM calls WHERE sample = 'S1' AND chrom = 'chr1' AND pos = 150")
    assert out["rows"] == [] and out["absence_warning"] is True
    assert "NOT evidence" in out["notes"][0] and "genotype_rsid" in out["notes"][0]
    some = sql("SELECT count(*) FROM calls")
    assert "absence_warning" not in some and "only carried alleles" in some["notes"][0]
    assert "notes" not in sql("SELECT * FROM genes WHERE symbol = 'NOPE'")


# --- what a result may show about this machine ----------------------------------------------------


def test_results_and_errors_do_not_show_local_paths(root):
    """DuckDB can print where the data lives; a home path carries the account name. Results go to a model."""
    here, home = str(root), os.path.expanduser("~")
    seen = [
        sql("SELECT name, value FROM duckdb_settings()", max_rows=1000),
        sql("SELECT view_name, sql FROM duckdb_views() WHERE NOT internal", max_rows=1000),
        sql("SELECT current_setting('temp_directory') AS t, current_setting('allowed_directories') AS a"),
        sql(f"SELECT filename FROM read_parquet('{root}/lake/clinvar/*.parquet', filename = true) LIMIT 1"),
    ]
    for out in seen:
        text = tools.to_json(out)
        assert here not in text and os.path.realpath(here) not in text, text[:300]
        assert home not in text
    assert "<lake>" in tools.to_json(seen[1]) and "<lake>" in tools.to_json(seen[3])
    for query in (f"SELECT * FROM read_text('{root}/secret.txt')", f"SELECT * FROM read_parquet('{root}/lake/nope/*.parquet')"):
        payload, is_error = tools.run_tool("run_sql", {"query": query})
        assert is_error and here not in tools.to_json(payload) and home not in tools.to_json(payload)


def test_process_environment_and_system_files_stay_unreadable(root):
    for path in ("/proc/self/environ", "/proc/self/cmdline", "/etc/passwd", "/etc/hosts", "~/.config/anthropic/credentials.json"):
        blocked(f"SELECT * FROM read_text('{path}')")
        blocked(f"SELECT * FROM read_csv('{path}')")
    blocked("SELECT getenv('HOME')")
    blocked("SELECT getenv('ANTHROPIC_API_KEY')")
