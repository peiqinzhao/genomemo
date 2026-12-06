"""Thin helpers around bcftools: header inspection, contig renaming, shell pipelines."""

from __future__ import annotations

import re
import shlex
import shutil
import subprocess
from pathlib import Path

from .config import CHROMS, TMP

INSTALL_HINT = ("bcftools, samtools, bgzip and tabix come from htslib.org (bgzip and tabix are part of htslib). "
                "macOS: `brew install bcftools samtools htslib`. Linux: distribution packages are often too old "
                "(1.25 is needed); use conda (`bioconda::bcftools=1.25 bioconda::samtools bioconda::htslib`), "
                "Homebrew on Linux, or build from source.")  # fmt: skip


def require(tool: str) -> str:
    path = shutil.which(tool)
    if not path:
        raise RuntimeError(f"{tool} not found on PATH. {INSTALL_HINT}")
    return path


def bcftools_version() -> tuple[int, ...]:
    """(1, 25) for "bcftools 1.25"; () when the first line of `bcftools --version` is not understood."""
    out = subprocess.run([require("bcftools"), "--version"], capture_output=True, text=True, check=False).stdout
    m = re.match(r"bcftools (\d+(?:\.\d+)*)", out)
    return tuple(int(x) for x in m.group(1).split(".")) if m else ()


def require_bcftools(minimum: tuple[int, ...], why: str) -> None:
    """Stop with a clear message instead of an option error deep inside a pipeline."""
    have = bcftools_version()
    if have and have < minimum:
        need, got = ".".join(map(str, minimum)), ".".join(map(str, have))
        raise RuntimeError(f"bcftools {need} or newer is needed ({why}); found {got}. {INSTALL_HINT}")


def run_pipeline(stages: list[list[str]], stdout_path: Path, log_path: Path) -> str:
    """Run `a | b | c > stdout_path` with pipefail, stderr collected in log_path.

    Returns the collected stderr text. Raises if any stage fails.
    """
    cmd = " | ".join(shlex.join(stage) for stage in stages)
    script = f"set -euo pipefail; {cmd} > {shlex.quote(str(stdout_path))}"
    with open(log_path, "w") as log:
        proc = subprocess.run(["bash", "-c", script], stderr=log, check=False)
    stderr = log_path.read_text()
    if proc.returncode != 0:
        raise RuntimeError(f"Pipeline failed (exit {proc.returncode}): {cmd}\n{stderr[-3000:]}")
    return stderr


def vcf_header(vcf: Path) -> str:
    require("bcftools")
    return subprocess.run(
        ["bcftools", "view", "-h", str(vcf)], capture_output=True, text=True, check=True
    ).stdout


def header_tags(header: str, kind: str) -> set[str]:
    """IDs declared in ##FORMAT or ##INFO lines."""
    return set(re.findall(rf"^##{kind}=<ID=([^,>]+)", header, flags=re.MULTILINE))


def header_samples(header: str) -> list[str]:
    last = header.rstrip("\n").split("\n")[-1]
    cols = last.split("\t")
    return cols[9:] if len(cols) > 9 else []


def first_contig(vcf: Path) -> str | None:
    """Contig of the first data record."""
    require("bcftools")
    proc = subprocess.Popen(
        ["bcftools", "view", "-H", str(vcf)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True
    )
    assert proc.stdout is not None
    line = proc.stdout.readline()
    proc.kill()
    return line.split("\t", 1)[0] if line else None


def chr_rename_map() -> Path:
    """A bcftools --rename-chrs file mapping 1..22, X, Y, MT/M to the chr-prefixed names."""
    TMP.mkdir(parents=True, exist_ok=True)
    path = TMP / "rename_chrs.txt"
    lines = [f"{c[3:]}\t{c}" for c in CHROMS if c != "chrM"]
    lines += ["MT\tchrM", "M\tchrM"]
    path.write_text("\n".join(lines) + "\n")
    return path


def parse_norm_stats(stderr: str) -> dict[str, int]:
    """Pull the summary line bcftools norm prints, e.g.
    `Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:  1/2/3/4/5/6/7`.
    """
    m = re.search(r"Lines\s+([a-z_/]+):\s+([\d/]+)", stderr)
    if not m:
        return {}
    keys = m.group(1).split("/")
    vals = [int(v) for v in m.group(2).split("/")]
    stats = dict(zip(keys, vals))
    stats["ref_mismatch_warnings"] = len(re.findall(r"REF_MISMATCH", stderr))
    return stats
