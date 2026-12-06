"""`genomemo pipeline` runs the read-based pharmacogene callers before PharmCAT, when it can."""

from __future__ import annotations

from pathlib import Path

import pytest

from genomemo import cli, config
from genomemo.reads import cyp2d6, hla


def _missing() -> Path:
    raise RuntimeError("tool not found; install it like this ...")


def test_callers_with_their_tool_installed_are_queued(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(config, "LAKE", tmp_path)
    monkeypatch.setattr(cyp2d6, "cyrius_bin", lambda: Path("cyrius"))
    monkeypatch.setattr(hla, "find_t1k", lambda: Path("run-t1k"))
    assert cli._read_callers("S1") == [("CYP2D6 from the reads", ["reads", "cyp2d6", "S1"]),
                                       ("HLA types from the reads", ["reads", "hla", "S1"])]  # fmt: skip


def test_a_missing_tool_is_skipped_and_says_so(tmp_path, monkeypatch, capsys) -> None:
    monkeypatch.setattr(config, "LAKE", tmp_path)
    monkeypatch.setattr(cyp2d6, "cyrius_bin", _missing)
    monkeypatch.setattr(hla, "find_t1k", lambda: Path("run-t1k"))
    assert cli._read_callers("S1") == [("HLA types from the reads", ["reads", "hla", "S1"])]
    assert "CYP2D6 from the reads: skipped" in capsys.readouterr().out  # the gene then stays "not called"


@pytest.mark.parametrize("table", [cyp2d6.TABLE, hla.TABLE])
def test_a_result_that_exists_is_not_recomputed(tmp_path, monkeypatch, table) -> None:
    monkeypatch.setattr(config, "LAKE", tmp_path)
    monkeypatch.setattr(cyp2d6, "cyrius_bin", lambda: Path("cyrius"))
    monkeypatch.setattr(hla, "find_t1k", lambda: Path("run-t1k"))
    (tmp_path / table / "sample=S1").mkdir(parents=True)
    commands = [args[1] for _, args in cli._read_callers("S1")]
    assert commands == (["hla"] if table == cyp2d6.TABLE else ["cyp2d6"])
