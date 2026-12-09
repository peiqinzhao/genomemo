"""Rewriting a table of the lake without a moment in which a reader finds it missing or half written.

Every request of the web server and every tool call opens the lake afresh (`db.connect`), and opening it
reads the footer of every Parquet file. A writer that empties a table's directory and then writes into it
therefore breaks every page, not only the one that shows that table, for as long as the write takes
(minutes for `calls`). So no writer writes inside a table's directory:

    out_dir = staging.stage(LAKE / "clinvar")   # an empty directory outside every view
    ... write out_dir / "clinvar.parquet", read it back for the counts ...
    staging.publish(out_dir)                    # each file moved into place; returns LAKE / "clinvar"

A short writer uses `with staging.replacing(target) as out_dir:` (the same two steps; the old version stays
when the block raises). `with staging.replacing_file(path) as tmp:` replaces or adds one file of a directory
and leaves the others alone. `write_text` does the same for a small text file such as a provenance record.

What this gives. A file a reader can see is always complete. A file whose name stays the same is swapped
in one atomic step (`os.replace`): a reader that had opened the old one keeps reading the old one, the
next reader gets the new one. Nearly every table is a single file with a fixed name, so its rewrite is
that one step. After `publish` the target holds exactly the staged files, as it did after the earlier
"remove the directory, then write".

What it does not give. A table of several files is not swapped as a whole: for an instant a reader can
see new files beside old ones. A file of the old version that the new one no longer has is deleted after
the new files are in place, so a reader that listed the directory just before can fail to open it. And a
query that had read a file's footer and opens the file again to scan it, with the swap in between, can
fail to decode it. All three last for the time of a few system calls instead of the whole write; the
test that measures them is `tests/test_staging.py`.

The staging area is `<lake>/_staging/`: a folder starting with `_` is no view, and it is on the same
filesystem as the tables, which the atomic move needs. A run that is killed leaves its directory there;
the next writer removes those of processes that no longer exist.
"""

from __future__ import annotations

import contextlib
import itertools
import os
import shutil
from collections.abc import Iterator
from pathlib import Path

STAGING = "_staging"

_counter = itertools.count()
_targets: dict[Path, Path] = {}  # staged directory -> the directory it will replace (this process only)


def lake_root(target: Path) -> Path:
    """The lake a table directory, or a `key=value` partition of one, belongs to."""
    d = Path(target)
    while "=" in d.name:
        d = d.parent
    return d.parent


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def _sweep(staging: Path) -> None:
    """Remove what a killed run left behind: staged directories of processes that no longer exist."""
    for d in staging.iterdir():
        pid = d.name.split("-", 1)[0]
        if d.is_dir() and pid.isdigit() and not _alive(int(pid)):
            shutil.rmtree(d, ignore_errors=True)


def stage(target: Path) -> Path:
    """An empty directory to write the next version of `target` into (a table, or one partition of it)."""
    target = Path(target)
    staging = lake_root(target) / STAGING
    staging.mkdir(parents=True, exist_ok=True)
    _sweep(staging)
    label = "-".join(p for p in target.relative_to(staging.parent).parts)
    staged = staging / f"{os.getpid()}-{next(_counter)}-{label}"
    staged.mkdir()
    _targets[staged] = target
    return staged


def discard(staged: Path) -> None:
    """Drop a staged version: `target` stays as it was."""
    _targets.pop(Path(staged), None)
    shutil.rmtree(staged, ignore_errors=True)


def publish(staged: Path) -> Path:
    """Make the target hold exactly the staged files, then drop the staged directory. Returns the target.

    Nothing staged means the target goes away altogether: a partition without rows is no folder.
    """
    staged = Path(staged)
    target = _targets.pop(staged)
    new = sorted(p.relative_to(staged) for p in staged.rglob("*") if p.is_file())
    target.mkdir(parents=True, exist_ok=True)
    for rel in new:
        dest = target / rel
        if dest.is_dir():  # a folder of the old version where the new one has a file
            shutil.rmtree(dest)
        for parent in reversed(dest.relative_to(target).parents[:-1]):
            if (target / parent).is_file():  # and the other way round
                (target / parent).unlink()
        dest.parent.mkdir(parents=True, exist_ok=True)
        os.replace(staged / rel, dest)
    keep = set(new)
    for p in sorted(target.rglob("*"), reverse=True):  # children before the folder that holds them
        if p.is_dir():
            if not any(p.iterdir()):
                p.rmdir()
        elif p.relative_to(target) not in keep:
            p.unlink()
    if not new:  # nothing was written: no empty folder is left to look like a table
        target.rmdir()
    shutil.rmtree(staged, ignore_errors=True)
    return target


@contextlib.contextmanager
def replacing(target: Path) -> Iterator[Path]:
    """`stage` and `publish` around a block; when the block raises, the old version stays."""
    staged = stage(target)
    try:
        yield staged
    except BaseException:
        discard(staged)
        raise
    publish(staged)


@contextlib.contextmanager
def replacing_file(path: Path) -> Iterator[Path]:
    """Write one file of a table directory: yields where to write it, then moves it to `path` in one step.

    The other files of the directory are left alone. When the block raises, or writes nothing, `path` stays
    as it was.
    """
    path = Path(path)
    staged = stage(path.parent)
    _targets.pop(staged)  # one file is moved by hand: the directory's other files must stay
    try:
        yield staged / path.name
        if (staged / path.name).exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            os.replace(staged / path.name, path)
    finally:
        shutil.rmtree(staged, ignore_errors=True)


def clear(target: Path) -> None:
    """The table, or the partition, holds nothing any more (its source is gone, or all of it is being redone)."""
    shutil.rmtree(target, ignore_errors=True)


def write_text(path: Path, text: str) -> None:
    """Write a small text file in one step: a reader sees the old content or the new, never part of it."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")  # no reader's pattern (*.json, *.parquet) matches it
    tmp.write_text(text)
    os.replace(tmp, path)
