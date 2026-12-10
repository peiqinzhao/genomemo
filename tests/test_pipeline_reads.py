"""`genomemo pipeline` runs the read-based pharmacogene callers before PharmCAT, when it can."""

from __future__ import annotations

from pathlib import Path

import pytest

from genomemo import cli, config
from genomemo.reads import (
    cftr_tract,
    cyp2d6,
    cyp21a2,
    exoncnv,
    gba1,
    genedel,
    hba,
    hla,
    phase,
    repeats,
    smn,
)


def _missing() -> Path:
    raise RuntimeError("tool not found; install it like this ...")


def _installed(monkeypatch, tmp_path) -> None:
    monkeypatch.setattr(config, "LAKE", tmp_path)
    monkeypatch.setattr(cyp2d6, "cyrius_bin", lambda: Path("cyrius"))
    monkeypatch.setattr(hla, "find_t1k", lambda: Path("run-t1k"))
    monkeypatch.setattr(smn, "find_tool", lambda: (Path("python"), Path("smn_caller.py")))
    monkeypatch.setattr(gba1, "find_tool", lambda: (Path("python"), Path("gauchian")))
    monkeypatch.setattr(phase, "find_tool", lambda: Path("whatshap"))
    monkeypatch.setattr(repeats, "find_tool", lambda: Path("ExpansionHunter"))
    monkeypatch.setattr("genomemo.vcftools.require", lambda tool: tool)  # the alpha-thalassaemia step needs samtools only


def test_callers_with_their_tool_installed_are_queued(tmp_path, monkeypatch) -> None:
    _installed(monkeypatch, tmp_path)
    assert cli._read_callers("S1") == [("CYP2D6 from the reads", ["reads", "cyp2d6", "S1"]),
                                       ("HLA types from the reads", ["reads", "hla", "S1"]),
                                       ("SMN1 copy number from the reads", ["reads", "smn", "S1"]),
                                       ("alpha-thalassaemia deletions from the reads", ["reads", "hba", "S1"]),
                                       ("GBA1 from the reads", ["reads", "gba1", "S1"]),
                                       ("CYP21A2 from the reads", ["reads", "cyp21a2", "S1"]),
                                       ("CFTR 5T tract from the reads", ["reads", "cftr-tract", "S1"]),
                                       ("whole-gene deletions from the reads", ["reads", "genedel", "S1"]),
                                       ("repeat expansions from the reads", ["reads", "repeats", "S1"]),
                                       ("phase from the reads", ["reads", "phase", "S1"]),
                                       ("exon deletions and duplications from the reads", ["reads", "exons", "S1"])]  # fmt: skip


def test_a_missing_tool_is_skipped_and_says_so(tmp_path, monkeypatch, capsys) -> None:
    _installed(monkeypatch, tmp_path)
    monkeypatch.setattr(cyp2d6, "cyrius_bin", _missing)
    assert [args[1] for _, args in cli._read_callers("S1")] == ["hla", "smn", "hba", "gba1", "cyp21a2", "cftr-tract",
                                                                 "genedel", "repeats", "phase", "exons"]  # fmt: skip
    assert "CYP2D6 from the reads: skipped" in capsys.readouterr().out  # the gene then stays "not called"


@pytest.mark.parametrize("table", [cyp2d6.TABLE, hla.TABLE, smn.TABLE, hba.TABLE, gba1.TABLE, cyp21a2.TABLE,
                                   cftr_tract.TABLE, genedel.TABLE, repeats.TABLE, phase.SUMMARY, exoncnv.TABLE])
def test_a_result_that_exists_is_not_recomputed(tmp_path, monkeypatch, table) -> None:
    _installed(monkeypatch, tmp_path)
    (tmp_path / table / "sample=S1").mkdir(parents=True)
    commands = [args[1] for _, args in cli._read_callers("S1")]
    assert commands == [c for c, t in (("cyp2d6", cyp2d6.TABLE), ("hla", hla.TABLE), ("smn", smn.TABLE),
                                       ("hba", hba.TABLE), ("gba1", gba1.TABLE), ("cyp21a2", cyp21a2.TABLE),
                                       ("cftr-tract", cftr_tract.TABLE), ("genedel", genedel.TABLE), ("repeats", repeats.TABLE),
                                       ("phase", phase.SUMMARY), ("exons", exoncnv.TABLE)) if t != table]  # fmt: skip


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


def test_the_read_based_steps_run_before_the_screen_that_uses_them(tmp_path, monkeypatch) -> None:
    """The screen reads the alpha-globin deletions and the read-backed phase, so both must exist first."""
    _installed(monkeypatch, tmp_path)
    sample = config.Sample(id="S1", label="S1", sex=None, role=None, vcf=tmp_path / "s.vcf.gz",
                           callable_bed=tmp_path / "s.bed", mother=None, father=None, notes=None, cram=tmp_path / "s.cram")  # fmt: skip
    monkeypatch.setattr(cli, "get_sample", lambda _id: sample)
    ran: list[str] = []
    monkeypatch.setattr(cli, "_run_steps", lambda steps: ran.extend(" ".join(args) for _, args in steps))
    cli.pipeline("S1", skip_shared=True)
    assert ran.index("reads hba S1") < ran.index("screen -s S1") and ran.index("reads phase S1") < ran.index("screen -s S1")
    assert ran.index("reads cftr-tract S1") < ran.index("screen -s S1")  # the screen reads the 5T tract beside the VCF
    # the exon-level copy numbers are the last read step and come before the carrier screen that reads them
    assert ran.index("reads phase S1") < ran.index("reads exons S1") < ran.index("carrier run S1")


def test_without_reads_the_exon_step_is_skipped_and_says_so(tmp_path, monkeypatch, capsys) -> None:
    _installed(monkeypatch, tmp_path)
    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path))
    ran: list[str] = []
    monkeypatch.setattr(cli, "_run_steps", lambda steps: ran.extend(" ".join(args) for _, args in steps))
    cli.pipeline("S1", skip_shared=True)
    assert not any(r.startswith("reads ") for r in ran)
    assert "genomemo reads exons" in capsys.readouterr().out


def _sample(tmp_path, **more) -> config.Sample:
    return config.Sample(id="S1", label="S1", sex=None, role=None, vcf=tmp_path / "s.vcf.gz",
                         callable_bed=tmp_path / "s.bed", mother=None, father=None, notes=None, **more)  # fmt: skip


def test_the_providers_sv_files_are_imported_after_the_read_callers_and_only_when_registered(tmp_path, monkeypatch) -> None:
    """The import sets the read-based copy numbers next to what the files say, so the read callers come first."""
    _installed(monkeypatch, tmp_path)
    ran: list[str] = []
    monkeypatch.setattr(cli, "_run_steps", lambda steps: ran.extend(" ".join(args) for _, args in steps))
    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path, cram=tmp_path / "s.cram", cnv_vcf=tmp_path / "s.cnv.vcf.gz"))
    cli.pipeline("S1", skip_shared=True)
    assert ran.index("reads genedel S1") < ran.index("ingest sv S1") < ran.index("screen -s S1")
    ran.clear()
    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path, sv_vcf=tmp_path / "s.sv.vcf.gz"))  # no reads
    cli.pipeline("S1", skip_shared=True)
    assert "ingest sv S1" in ran
    ran.clear()
    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path))
    cli.pipeline("S1", skip_shared=True)
    assert "ingest sv S1" not in ran


def test_the_sv_leads_run_after_the_screen_and_the_small_variant_leads_only_with_sv_files(tmp_path, monkeypatch) -> None:
    """A second hit in a recessive gene is read from `findings` and `candidates`, so both come first."""
    _installed(monkeypatch, tmp_path)
    ran: list[str] = []
    monkeypatch.setattr(cli, "_run_steps", lambda steps: ran.extend(" ".join(args) for _, args in steps))
    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path, sv_vcf=tmp_path / "s.sv.vcf.gz"))
    cli.pipeline("S1", skip_shared=True)
    if "candidates" in cli.MOUNTED:
        assert ran.index("ingest sv S1") < ran.index("screen -s S1") < ran.index("candidates run S1") \
            < ran.index("candidates sv S1")
    ran.clear()
    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path))
    cli.pipeline("S1", skip_shared=True)
    assert "candidates sv S1" not in ran


def test_the_sv_leads_command_refuses_a_sample_without_sv_files(tmp_path, monkeypatch) -> None:
    import typer

    from genomemo import candidates

    monkeypatch.setattr(candidates, "get_sample", lambda _id: _sample(tmp_path))
    with pytest.raises(typer.BadParameter, match="no `sv_vcf` or `cnv_vcf`"):
        candidates.sv_cmd("S1")


def test_the_registry_reads_the_sv_and_cnv_files(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(config, "DATA", tmp_path)
    monkeypatch.setattr(config, "SAMPLES_TOML", tmp_path / "samples.toml")
    (tmp_path / "samples.toml").write_text(
        '[A]\nvcf = "raw/a.vcf.gz"\nsv_vcf = "raw/a.sv.vcf.gz"\ncnv_vcf = "raw/a.cnv.vcf.gz"\n\n[B]\nvcf = "raw/b.vcf.gz"\n')
    samples = config.load_samples()
    assert samples["A"].sv_vcf == tmp_path / "raw/a.sv.vcf.gz" and samples["A"].cnv_vcf == tmp_path / "raw/a.cnv.vcf.gz"
    assert samples["B"].sv_vcf is None and samples["B"].cnv_vcf is None


def test_the_sv_import_refuses_a_sample_without_files_and_a_file_that_is_not_there(tmp_path, monkeypatch) -> None:
    import typer

    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path))
    with pytest.raises(typer.BadParameter, match="no `sv_vcf` or `cnv_vcf`"):
        cli.ingest_sv_cmd("S1")
    monkeypatch.setattr(cli, "get_sample", lambda _id: _sample(tmp_path, sv_vcf=tmp_path / "gone.sv.vcf.gz"))
    with pytest.raises(typer.BadParameter, match="does not exist"):
        cli.ingest_sv_cmd("S1")


def test_the_sv_reference_step_builds_what_was_downloaded_and_names_what_was_not(tmp_path, monkeypatch, capsys) -> None:
    import typer

    from genomemo.ingest import sv

    def missing(*_a, **_k):
        raise FileNotFoundError("gnomad.v4.1.sv.sites.vcf.gz not found: run `genomemo fetch gnomad_sv`")

    monkeypatch.setattr(sv, "build_clingen_regions", lambda: {"n_regions": 3})
    monkeypatch.setattr(sv, "build_popfreq", missing)
    cli.ingest_sv_reference_cmd()
    out = capsys.readouterr().out
    assert '"n_regions": 3' in out and "skipped:" in out and "genomemo fetch gnomad_sv" in out.replace("\n", " ")
    monkeypatch.setattr(sv, "build_clingen_regions", missing)
    with pytest.raises(typer.Exit):
        cli.ingest_sv_reference_cmd()  # nothing at all was downloaded: an error, not a silent success


def test_phasing_tool_lookup_and_job_count(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv(phase.ENV_TOOL, str(tmp_path / "nowhere"))
    with pytest.raises(phase.ToolMissing, match="does not exist"):
        phase.find_tool()
    monkeypatch.setenv(phase.ENV_JOBS, "5")
    assert phase.jobs() == 5
    monkeypatch.delenv(phase.ENV_JOBS)
    assert phase.jobs() >= 1
    assert phase.version_ok("2.8") and phase.version_ok("2.0") and not phase.version_ok("1.7")
    assert phase.chromosomes_for("male", ["chr1", "chr22", "chrX", "chrY"]) == ["chr1", "chr22"]
    assert phase.chromosomes_for("female", ["chr1", "chrX"]) == ["chr1", "chrX"]
    assert phase.chromosomes_for(None, ["chrX", "chr2"]) == ["chr2"]  # sex unknown: chrX is not assumed to have two copies
