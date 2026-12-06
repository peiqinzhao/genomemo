"""Paths and project-wide conventions.

Conventions every table in the lake follows:
  * Genome build GRCh38, contigs named chr1..chr22, chrX, chrY, chrM.
  * Positions are 1-based (VCF style). Intervals are 1-based and closed: [start_pos, end_pos].
  * Alleles are normalised: multiallelic sites split, indels left-aligned and trimmed
    against the reference FASTA. A variant's identity is (chrom, pos, ref, alt).
"""

from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(os.environ.get("GENOMEMO_ROOT", Path(__file__).resolve().parents[2]))
DATA = Path(os.environ.get("GENOMEMO_DATA", ROOT / "data"))
LAKE = DATA / "lake"
SOURCES = DATA / "sources"
RAW = DATA / "raw"
TMP = DATA / "tmp"
NOTEBOOK = DATA / "notebook"
DB_PATH = DATA / "genome.duckdb"
SAMPLES_TOML = DATA / "samples.toml"
REF_FASTA = DATA / "ref/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz"

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]



def physical_memory_gb() -> float | None:
    """RAM of this machine in GiB, or None if the OS will not say."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30
    except (AttributeError, OSError, ValueError):
        return None


def _default_duckdb_memory() -> str:
    # 40% of RAM leaves room for the OS, bcftools pipes and a browser. Past the limit DuckDB
    # spills sorts, joins and aggregates to data/tmp/duckdb instead of failing.
    ram = physical_memory_gb() or 8.0
    return f"{max(1024, int(ram * 0.4 * 1024))}MiB"


def _default_duckdb_threads() -> int:
    # One thread per 2 GiB of RAM, at most one per core: each thread holds its own buffers.
    ram = physical_memory_gb() or 8.0
    return max(1, min(os.cpu_count() or 4, int(ram // 2)))


# Resources are settings, not design limits: the defaults follow the machine, and every one
# can be overridden. GENOMEMO_DATA moves all data (e.g. to an external disk).
DUCKDB_MEMORY_LIMIT = os.environ.get("GENOMEMO_DUCKDB_MEMORY") or _default_duckdb_memory()
DUCKDB_THREADS = int(os.environ.get("GENOMEMO_DUCKDB_THREADS") or _default_duckdb_threads())


@dataclass(frozen=True)
class Sample:
    id: str
    label: str
    sex: str | None
    role: str | None
    vcf: Path
    callable_bed: Path | None
    mother: str | None
    father: str | None
    notes: str | None


def load_samples() -> dict[str, Sample]:
    if not SAMPLES_TOML.exists():
        return {}
    raw = tomllib.loads(SAMPLES_TOML.read_text())
    out: dict[str, Sample] = {}
    for sid, cfg in raw.items():
        bed = cfg.get("callable_bed")
        out[sid] = Sample(
            id=sid,
            label=cfg.get("label", sid),
            sex=cfg.get("sex"),
            role=cfg.get("role"),
            vcf=DATA / cfg["vcf"],
            callable_bed=(DATA / bed) if bed else None,
            mother=cfg.get("mother"),
            father=cfg.get("father"),
            notes=cfg.get("notes"),
        )
    return out


def get_sample(sample_id: str) -> Sample:
    samples = load_samples()
    if sample_id not in samples:
        known = ", ".join(samples) or "(none)"
        raise KeyError(f"Unknown sample {sample_id!r}. Registered in {SAMPLES_TOML}: {known}")
    return samples[sample_id]
