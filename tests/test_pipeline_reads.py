"""`genomemo pipeline` runs the read-based pharmacogene callers before PharmCAT, when it can."""

from __future__ import annotations

from pathlib import Path

import pytest

from genomemo import cli, config
from genomemo.reads import cyp2d6, gba1, hba, hla, smn


def _missing() -> Path:
    raise RuntimeError("tool not found; install it like this ...")


def _installed(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(config, "LAKE", tmp_path)
    monkeypatch.setattr(cyp2d6, "cyrius_bin", lambda: Path("cyrius"))
    monkeypatch.setattr(hla, "find_t1k", lambda: Path("run-t1k"))
    monkeypatch.setattr(smn, "find_tool", lambda: (Path("python"), Path("smn_caller.py")))
    monkeypatch.setattr(gba1, "find_tool", lambda: (Path("python"), Path("gauchian")))
    monkeypatch.setattr("genomemo.vcftools.require", lambda tool: tool)  # the alpha-thalassaemia step needs samtools only


def test_callers_with_their_tool_installed_are_queued(tmp_path, monkeypatch) -> None:
    _installed(monkeypatch, tmp_path)
    assert cli._read_callers("S1") == [("CYP2D6 from the reads", ["reads", "cyp2d6", "S1"]),
                                       ("HLA types from the reads", ["reads", "hla", "S1"]),
                                       ("SMN1 copy number from the reads", ["reads", "smn", "S1"]),
                                       ("alpha-thalassaemia deletions from the reads", ["reads", "hba", "S1"]),
                                       ("GBA1 from the reads", ["reads", "gba1", "S1"])]  # fmt: skip


def test_a_missing_tool_is_skipped_and_says_so(tmp_path, monkeypatch, capsys) -> None:
    _installed(monkeypatch, tmp_path)
    monkeypatch.setattr(cyp2d6, "cyrius_bin", _missing)
    assert [args[1] for _, args in cli._read_callers("S1")] == ["hla", "smn", "hba", "gba1"]
    assert "CYP2D6 from the reads: skipped" in capsys.readouterr().out  # the gene then stays "not called"


@pytest.mark.parametrize("table", [cyp2d6.TABLE, hla.TABLE, smn.TABLE, hba.TABLE, gba1.TABLE])
def test_a_result_that_exists_is_not_recomputed(tmp_path, monkeypatch, table) -> None:
    _installed(monkeypatch, tmp_path)
    (tmp_path / table / "sample=S1").mkdir(parents=True)
    commands = [args[1] for _, args in cli._read_callers("S1")]
    assert commands == [c for c, t in (("cyp2d6", cyp2d6.TABLE), ("hla", hla.TABLE), ("smn", smn.TABLE),
                                       ("hba", hba.TABLE), ("gba1", gba1.TABLE)) if t != table]  # fmt: skip


def test_haplogroups_are_queued_when_at_least_one_tool_is_installed(monkeypatch, capsys) -> None:
    from genomemo.ancestry import haplogroups as hg

    step = [("maternal and paternal lines", ["ancestry", "haplogroups", "S1"])]
    monkeypatch.setattr(hg, "find_haplogrep", lambda: Path("haplogrep3.jar"))
    monkeypatch.setattr(hg, "find_yleaf", lambda: Path("yleaf"))
    assert cli._haplogroup_step("S1") == step
    monkeypatch.setattr(hg, "find_yleaf", _missing)  # one tool: the step runs, the other line reads "not run"
    assert cli._haplogroup_step("S1") == step
    monkeypatch.setattr(hg, "find_haplogrep", _missing)
    assert cli._haplogroup_step("S1") == []
    assert "maternal and paternal lines: skipped" in capsys.readouterr().out


def test_the_mitochondrial_step_runs_before_pharmcat() -> None:
    """PharmCAT takes the MT-RNR1 call as an outside call, so `mito` must be mounted and come first."""
    order = list(cli.OPTIONAL_MODULES)
    assert "mito" in cli.MOUNTED and order.index("mito") < order.index("pgx")
