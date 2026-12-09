"""Rewriting a table must never leave a reader with a missing or half-written one (`genomemo.staging`)."""

from __future__ import annotations

import ast
import os
import threading
import time
from collections import Counter
from pathlib import Path

import duckdb
import pytest

from genomemo import db, staging

SRC = Path(staging.__file__).parent


def _files(d: Path) -> dict[str, str]:
    return {str(p.relative_to(d)): p.read_text() for p in sorted(d.rglob("*")) if p.is_file()}


def test_the_target_holds_exactly_the_staged_files(tmp_path):
    target = tmp_path / "lake" / "t" / "sample=A"
    (target / "sub").mkdir(parents=True)
    (target / "t.parquet").write_text("old")
    (target / "stale.parquet").write_text("old")
    (target / "sub" / "x.parquet").write_text("old")
    out = staging.stage(target)
    assert out.parent == tmp_path / "lake" / "_staging" and not any(out.iterdir())
    (out / "t.parquet").write_text("new")
    assert _files(target)["t.parquet"] == "old"  # nothing changes before publish
    assert staging.publish(out) == target
    assert _files(target) == {"t.parquet": "new"}
    assert not out.exists() and not (target / "sub").exists()


def test_a_file_can_take_the_place_of_a_folder_and_the_reverse(tmp_path):
    target = tmp_path / "lake" / "t"
    (target / "a").mkdir(parents=True)
    (target / "a" / "x.parquet").write_text("old")
    (target / "b").write_text("old")
    out = staging.stage(target)
    (out / "a").write_text("new")
    (out / "b").mkdir()
    (out / "b" / "y.parquet").write_text("new")
    staging.publish(out)
    assert _files(target) == {"a": "new", "b/y.parquet": "new"}


def test_the_old_version_stays_when_the_writer_fails(tmp_path):
    target = tmp_path / "lake" / "t"
    target.mkdir(parents=True)
    (target / "t.parquet").write_text("old")
    with pytest.raises(RuntimeError), staging.replacing(target) as out:
        (out / "t.parquet").write_text("half")
        raise RuntimeError("the writer died")
    assert _files(target) == {"t.parquet": "old"}
    assert not any((tmp_path / "lake" / "_staging").iterdir())
    with staging.replacing(target) as out:
        (out / "t.parquet").write_text("new")
    assert _files(target) == {"t.parquet": "new"}


def test_one_file_is_replaced_and_the_others_are_left(tmp_path):
    d = tmp_path / "lake" / "t"
    d.mkdir(parents=True)
    (d / "part-1.parquet").write_text("one")
    with staging.replacing_file(d / "part-2.parquet") as tmp:
        assert tmp.name == "part-2.parquet" and tmp.parent.parent.name == "_staging"
        tmp.write_text("two")
    with staging.replacing_file(d / "part-1.parquet") as tmp:
        tmp.write_text("one again")
    with pytest.raises(RuntimeError), staging.replacing_file(d / "part-2.parquet") as tmp:
        tmp.write_text("half")
        raise RuntimeError
    with staging.replacing_file(d / "part-3.parquet"):
        pass  # nothing written: nothing appears
    assert _files(d) == {"part-1.parquet": "one again", "part-2.parquet": "two"}
    assert not any((tmp_path / "lake" / "_staging").iterdir())


def test_a_new_table_in_another_lake_is_staged_in_that_lake(tmp_path):
    out = staging.stage(tmp_path / "other" / "t" / "sample=A")  # neither the table nor the lake exists yet
    assert out.parent == tmp_path / "other" / "_staging"
    (out / "t.parquet").write_text("new")
    staging.publish(out)
    assert _files(tmp_path / "other" / "t") == {"sample=A/t.parquet": "new"}


def test_what_a_killed_run_left_is_removed_by_the_next_writer(tmp_path):
    area = tmp_path / "lake" / "_staging"
    dead = area / "999999999-0-t"  # no process has this id
    mine = area / f"{os.getpid()}-77-t"
    dead.mkdir(parents=True)
    mine.mkdir()
    (dead / "t.parquet").write_text("left behind")
    out = staging.stage(tmp_path / "lake" / "t")
    assert not dead.exists() and mine.exists() and out.exists()


def test_a_staged_table_is_no_view_and_no_part_of_one(tmp_path, monkeypatch):
    lake = tmp_path / "lake"
    monkeypatch.setattr(db, "LAKE", lake)
    con = duckdb.connect()

    def write(path: Path, v: int) -> None:
        con.execute(f"COPY (SELECT {v} AS v) TO '{path}' (FORMAT parquet)")

    for sample in ("A", "B"):
        with staging.replacing(lake / "t" / f"sample={sample}") as out:
            write(out / "t.parquet", 1)
    out = staging.stage(lake / "t" / "sample=A")
    write(out / "t.parquet", 2)
    assert set(db.lake_datasets()) == {"t"}
    assert con.execute(f"SELECT sample, v FROM {db.lake_datasets()['t']} ORDER BY 1").fetchall() == [("A", 1), ("B", 1)]
    staging.publish(out)
    assert con.execute(f"SELECT sample, v FROM {db.lake_datasets()['t']} ORDER BY 1").fetchall() == [("A", 2), ("B", 1)]


def test_a_text_file_is_swapped_whole(tmp_path):
    path = tmp_path / "_meta" / "x.json"
    staging.write_text(path, "{}")
    staging.write_text(path, '{"a": 1}')
    assert path.read_text() == '{"a": 1}' and [p.name for p in path.parent.iterdir()] == ["x.json"]


def test_readers_never_fail_while_a_table_is_rewritten(tmp_path):
    """Three readers open the lake the way `db.connect` does and read one sample's rows while a writer rewrites
    that sample again and again. Every read must be one whole version. With the earlier "remove the folder, then
    write" the same loop failed in 86% of the reads (no file, a file without its end, a file that changed under
    the reader); measured with 200,000 rows a version.
    """
    rows, seconds = 20_000, 2.0
    lake = tmp_path / "lake"
    target = lake / "t" / "sample=A"

    def write(v: int) -> None:
        with staging.replacing(target) as out:
            duckdb.connect().execute(
                f"COPY (SELECT {v} AS v, range AS i FROM range({rows})) TO '{out / 't.parquet'}' (FORMAT parquet)")  # fmt: skip

    def read(stop: threading.Event, seen: Counter) -> None:
        while not stop.is_set():
            try:
                con = duckdb.connect()
                con.execute(f"CREATE VIEW t AS SELECT * FROM read_parquet('{lake}/t/*/*.parquet', "
                            "hive_partitioning=true, union_by_name=true)")  # fmt: skip
                n, lo, hi, total = con.execute("SELECT count(*), min(v), max(v), sum(i) FROM t WHERE sample = 'A'").fetchone()
                whole = n == rows and lo == hi and total == rows * (rows - 1) // 2
                seen["ok" if whole else f"not one version: {n} rows, v {lo}..{hi}"] += 1
            except Exception as e:  # noqa: BLE001  every failure of a reader is what this test is about
                seen[f"{type(e).__name__}: {str(e)[:80]}"] += 1

    write(0)
    stop, seen = threading.Event(), Counter()
    readers = [threading.Thread(target=read, args=(stop, seen)) for _ in range(3)]
    for t in readers:
        t.start()
    v, t0 = 0, time.time()
    while time.time() - t0 < seconds:
        v += 1
        write(v)
    stop.set()
    for t in readers:
        t.join()
    assert v > 20 and seen["ok"] > 50, (v, seen)
    assert set(seen) == {"ok"}, seen


# ---- no writer may go back to emptying a table's folder ---------------------------------------


def _calls(tree: ast.AST, name: str) -> list[ast.Call]:
    return [n for n in ast.walk(tree) if isinstance(n, ast.Call) and ast.unparse(n.func) == name]


def _lake_names(func: ast.AST) -> set[str]:
    """Names a function binds to a path inside the lake, by hand (not through `staging.stage`)."""
    names = set()
    for node in ast.walk(func):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            text = ast.unparse(node.value)
            if "LAKE" in text and "staging." not in text:
                names.add(node.targets[0].id)
    return names


def test_no_module_empties_or_writes_into_a_lake_folder_by_hand():
    problems = []
    for path in sorted(SRC.rglob("*.py")):
        if path.name == "staging.py":
            continue
        tree = ast.parse(path.read_text())
        rel = path.relative_to(SRC)
        for func in [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef)]:
            in_lake = _lake_names(func)
            for call in _calls(func, "shutil.rmtree"):
                arg = ast.unparse(call.args[0])
                if "LAKE" in arg or arg.split(" ")[0].split(".")[0] in in_lake:
                    problems.append(f"{rel}:{call.lineno} removes {arg}: use staging.stage / publish (or clear)")
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and node.value == ".tmp.parquet":
                problems.append(f"{rel}:{node.lineno} writes a temporary .parquet beside the table: every reader's "
                                "pattern matches it; use staging.replacing_file")  # fmt: skip
        if len(_calls(tree, "staging.publish")) < len(_calls(tree, "staging.stage")):
            problems.append(f"{rel}: a staged folder is never published")
    assert not problems, "\n".join(problems)
