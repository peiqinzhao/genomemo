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

# Pseudo-autosomal regions on GRCh38 (1-based, closed). Inside them chrX behaves like an autosome
# in men. Analysis references mask the matching stretches of chrY, so those reads land on chrX.
PAR = {
    "chrX": [(10_001, 2_781_479), (155_701_383, 156_030_895)],
    "chrY": [(10_001, 2_781_479), (56_887_903, 57_217_415)],
}


def expected_copies(sex: str | None, chrom: str, pos: int) -> int | None:
    """How many copies of this position the person carries: 2, 1 or 0.

    None when it cannot be said: chrM (hundreds of copies per cell), or chrX / chrY when the
    sex is not known. A man has one copy of chrX outside the PARs and one of chrY.
    """
    if chrom == "chrM":
        return None
    if chrom not in ("chrX", "chrY"):
        return 2
    sex = (sex or "").lower()
    if sex not in ("male", "female"):
        return None
    if chrom == "chrY":
        return 1 if sex == "male" else 0
    in_par = any(a <= pos <= b for a, b in PAR["chrX"])
    return 2 if sex == "female" or in_par else 1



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
    cram: Path | None = None  # aligned reads (CRAM or BAM): callable regions are computed from them
    gvcf: Path | None = None  # the provider's gVCF of the same run: callable regions are read from its reference blocks
    sv_vcf: Path | None = None  # the provider's structural-variant VCF, from a breakpoint caller (DRAGEN *.sv.vcf.gz)
    cnv_vcf: Path | None = None  # the provider's copy-number VCF, from a depth caller (DRAGEN *.cnv.vcf.gz)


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
            cram=(DATA / cfg["cram"]) if cfg.get("cram") else None,
            gvcf=(DATA / cfg["gvcf"]) if cfg.get("gvcf") else None,
            sv_vcf=(DATA / cfg["sv_vcf"]) if cfg.get("sv_vcf") else None,
            cnv_vcf=(DATA / cfg["cnv_vcf"]) if cfg.get("cnv_vcf") else None,
        )
    return out


def sample_sex(sample_id: str) -> str | None:
    """'male' / 'female' as registered for the sample, else None (unknown sample or no sex given)."""
    s = load_samples().get(sample_id)
    sex = (s.sex or "").lower() if s else ""
    return sex if sex in ("male", "female") else None


def get_sample(sample_id: str) -> Sample:
    samples = load_samples()
    if sample_id not in samples:
        known = ", ".join(samples) or "(none)"
        raise KeyError(f"Unknown sample {sample_id!r}. Registered in {SAMPLES_TOML}: {known}")
    return samples[sample_id]
