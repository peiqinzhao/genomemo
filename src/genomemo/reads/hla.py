"""HLA types from the reads: which HLA alleles does the person carry?

A small-variant VCF cannot give HLA types. The genes are the most polymorphic in the genome, an allele
is defined by many positions read together, and many reads come from close relatives (HLA-H, -J and
other pseudogenes) or sit on the HLA allele contigs of the reference instead of chr6. This step takes
the reads of the MHC out of the CRAM and types them against the allele sequences of one IPD-IMGT/HLA
release with T1K (Song et al. 2023, Genome Research, PMID 37169596; MIT licence; installed by the user).
The result is the lake table `hla_types`; `genomemo pgx run` gives HLA-A and HLA-B to PharmCAT as
outside calls when they are `typed` (pgx/outside.py).

Rules (change them here, with a test in tests/test_reads_hla.py)
  reads          primary alignments that are not duplicates or QC failures, from chr6:28,510,120-33,480,577
                 (the MHC as GRC defines it), from the HLA allele contigs (`HLA-*`) and the alternate MHC
                 haplotypes (`chr6_*_alt`) when the file has them, and the read pairs with neither mate placed
                 (`--no-unmapped` skips those). A read whose mate lies outside all of these is dropped.
                 Measured on a public 30x genome (DRAGEN, graph reference with HLA contigs): of about 14,000
                 fragments T1K kept, the unplaced pairs added 18 and the dropped single reads 48; the HLA and
                 alternate contigs held 54,600 reads of the MHC, including most reads of one DRB1 allele
                 (from chr6 alone the same types came out, but DRB1 had a third of the median depth and one
                 allele fell below MIN_QUALITY, so it was low_confidence).
  reference      CRAM stores reads as differences from its reference. The chromosomes come from this
                 project's FASTA, after `callable.check_reference` has compared their checksums. The other
                 contigs (HLA, alternate, decoy) are looked up by their checksum in data/ref/cram_cache, and
                 the first time downloaded from the EBI CRAM reference registry: only the checksum of a public
                 sequence is sent, about 50 MB comes back. With GENOMEMO_OFFLINE=1 the HLA and alternate
                 contigs are not read, and the summary says so.
  typing         T1K with its WGS preset (`--preset hla-wgs`: reads must match an allele at >= 97% identity)
                 against the alleles of the pinned IPD-IMGT/HLA release (fetch.py `ipd_imgt_hla`; hla.dat is
                 checked against the release's md5 list), as T1K's builder prepares them for DNA reads: each
                 allele's exons with up to 200 bp of the neighbouring introns (30,200 sequences for 3.66.0).
  genes          GENES: the classical class I and class II genes. T1K types more (HLA-E/F/G, pseudogenes,
                 DRB3/4/5, MICA, TAP); they stay in T1K's raw output, not in the table.
  resolution     two fields (the protein: HLA-B*15:02). T1K's own allele names, often three fields, are kept.
  status         typed | low_confidence | not_typed.
                   not_typed       T1K reports no allele with support (quality > 0) for the gene.
                   low_confidence  there is a call, but at least one of these holds (each one is a reason):
                                   an allele's quality is below MIN_QUALITY; T1K names alleles it cannot tell
                                   apart that differ at two fields; another allele with quality >= MIN_QUALITY
                                   fits nearly as well and differs at two fields (`alternatives`); T1K saw a
                                   second allele but gave it no support; one allele only, while the gene has
                                   less than HOM_MIN_DEPTH of the median depth of the classical genes (the other
                                   allele may have been missed); an allele with an expression suffix (N, L, S, Q,
                                   C, A: null or changed expression, decided by sequence the reads may not show).
                   typed           none of these.
  homozygous     one allele with enough depth is two copies of it (`zygosity` hom, allele2 = allele1). Two
                 alleles that differ only past the second field are also hom at two fields.
  PharmCAT       `typed` HLA-A and HLA-B are passed. A low_confidence call is passed only when its one doubt is
                 which allele it is (`ambiguity_only`: equivalents or a nearly-as-good alternative, nothing about
                 quality, depth or expression) and neither the called alleles nor any alternative is one that
                 PharmCAT looks up (PHARMCAT_ALLELES): every candidate then gives PharmCAT the same answer, and
                 the note says so. Anything else is never passed: PharmCAT would read "B*15:02 is not in the
                 call" as "B*15:02 negative". The gene then stays not_called and says why.

What the result cannot promise: two-field types of the classical genes, as far as the reads reach. Alleles
that differ only outside the sequence T1K compares, new alleles not in the database, and copy-number changes
(DRB3/4/5 presence is not interpreted) are not resolved. This is not a clinical HLA test: before a decision
about a drug such as carbamazepine, allopurinol or abacavir, the type must be confirmed by a clinical lab.

Validation (T1K 1.0.10, IPD-IMGT/HLA 3.66.0, these rules; 17 public 1000 Genomes genomes, 16 of them Han
Chinese, DRAGEN 4.2.7 CRAMs read remotely without the unplaced pairs). Two-field agreement with Sanger typing
(Gourraud et al. 2014, PMID 24988075), in alleles: A 34/34, B 34/34, C 33/34, DRB1 32/34, DQB1 33/34. Each
difference was either inside one G group (identical in the exons Sanger read) or a case where three
sequencing-based typings agreed against the Sanger record. With Abi-Rached et al. 2018 (PMID 30365549): A, B,
DRB1 34/34, C 33/34. Every carrier and non-carrier of the four alleles PharmCAT looks up was right in all three
truth sets. 134 of 136 genes were typed; the two low_confidence ones were HLA-B with a rare equivalent and
went to PharmCAT under the rule above. DQA1, DPA1 and DPB1 have no independent truth here.

Cost, measured on an 8-core laptop shared with other jobs: reading the reads 93 s for a local 30x CRAM
(0.6 M MHC pairs, 6.5 M unplaced pairs), 15-78 s for a remote one without the unplaced pairs; T1K 5-29
minutes (median 17) with 2-3 threads, its read assignment against every allele being the slow step; largest
process 0.86 GB of memory. Disk: the T1K index 115 MB, the CRAM contig
cache about 60 MB, work files under 1 GB while it runs (the unplaced pairs are most of it). A remote CRAM
costs about 1 GB of download for the unplaced reads; `--no-unmapped` skips them.
"""

from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import statistics
import subprocess
import time
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import duckdb

from .. import db
from ..config import DATA, LAKE, REF_FASTA, SOURCES, TMP, Sample
from ..pgx.outside import OutsideCall
from ..vcftools import require
from .callable import alignment_header, check_reference, reference_checksums

GENES = ["HLA-A", "HLA-B", "HLA-C", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1"]
PHARMCAT_GENES = ("HLA-A", "HLA-B")
# The alleles PharmCAT 3.4.0 looks up: its report gives "<allele> positive|negative" for exactly these.
PHARMCAT_ALLELES = {"HLA-A": ("HLA-A*31:01",), "HLA-B": ("HLA-B*15:02", "HLA-B*57:01", "HLA-B*58:01")}
MHC = ("chr6", 28_510_120, 33_480_577)  # 1-based, closed
EXCLUDE_FLAGS = 0xF00  # secondary, QC fail, duplicate, supplementary
MIN_QUALITY = 10
HOM_MIN_DEPTH = 0.6
EXPRESSION_SUFFIX = re.compile(r"[NLSQCA]$")

RESULTS = DATA / "results" / "hla"
CRAM_CACHE = DATA / "ref" / "cram_cache"
EBI_CRAM_REFS = "https://www.ebi.ac.uk/ena/cram/md5/%s"
TOOLS = DATA / "tools" / "t1k"
TABLE = "hla_types"

T1K_HINT = (
    "T1K not found. Install it with `conda install -c bioconda t1k` (builds for macOS arm64, macOS x86-64 and Linux), "
    "or build a release from source: `git clone --branch v1.0.10 https://github.com/mourisl/T1K && cd T1K && "
    "make genotyper analyzer fastq-extractor` (needs a C++ compiler and zlib). Then put `run-t1k` on PATH, point "
    "GENOMEMO_T1K at it, or keep the build under data/tools/t1k/<version>/."
)


# --- finding the tool -------------------------------------------------------------------------


def find_t1k() -> Path:
    """`run-t1k`: GENOMEMO_T1K (the script or its folder), else the newest build under data/tools/t1k/,
    else PATH. Its compiled helpers must sit beside it (run-t1k calls them from its own folder)."""
    env = os.environ.get("GENOMEMO_T1K")
    builds = sorted(TOOLS.glob("*/run-t1k"), key=lambda p: _version_key(p.parent.name), reverse=True)
    for cand in [Path(env) if env else None, *builds, Path(w) if (w := shutil.which("run-t1k")) else None]:
        if cand is None:
            continue
        script = cand / "run-t1k" if cand.is_dir() else cand
        if script.exists():
            real = script.resolve()
            missing = [b for b in ("fastq-extractor", "genotyper", "analyzer") if not (real.parent / b).exists()]
            if missing:
                raise RuntimeError(f"{real} found, but {', '.join(missing)} not beside it: T1K is not built. {T1K_HINT}")
            return real
        if cand == (Path(env) if env else None):
            raise RuntimeError(f"GENOMEMO_T1K points at {env}, which has no run-t1k. {T1K_HINT}")
    raise RuntimeError(T1K_HINT)


def _version_key(v: str) -> tuple:
    return tuple(int(x) if x.isdigit() else 0 for x in re.split(r"[.\-]", v.lstrip("v")))


def t1k_version(run_t1k: Path) -> str:
    """'1.0.10' from the script's usage line ("T1K v1.0.10-r263 usage: ...")."""
    proc = subprocess.run(["perl", str(run_t1k)], capture_output=True, text=True, check=False)
    m = re.search(r"T1K v(\d+(?:\.\d+)+)", proc.stdout + proc.stderr)
    if not m:
        raise RuntimeError(f"Could not read the T1K version from {run_t1k}")
    return m.group(1)


# --- the allele database ----------------------------------------------------------------------


def database_version() -> str:
    from ..fetch import IPD_IMGT_HLA_VERSION

    return IPD_IMGT_HLA_VERSION


def ensure_index(run_t1k: Path, tool_version: str) -> Path:
    """T1K's allele sequences for the pinned IPD-IMGT/HLA release, built once:
    data/sources/ipd_imgt_hla/<release>/t1k_<T1K version>/hla_dna_seq.fa."""
    version = database_version()
    root = SOURCES / "ipd_imgt_hla" / version
    index = root / f"t1k_{tool_version}" / "hla_dna_seq.fa"
    if index.exists() and index.stat().st_size > 0:
        return index
    from ..fetch import fetch

    results = fetch("ipd_imgt_hla")
    failed = {k: v for k, v in results.items() if v.startswith("FAILED")}
    if failed:
        raise RuntimeError(f"IPD-IMGT/HLA {version} download failed: {failed}")
    check_md5(root / "hla.dat.zip", (root / "md5checksum.txt").read_text())
    work = TMP / "hla_db"
    work.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(root / "hla.dat.zip") as z:
        z.extract("hla.dat", work)
    dat = work / "hla.dat"
    with open(dat, errors="replace") as f:
        head = "".join(next(f, "") for _ in range(60))
    if f"Release Version {version}" not in head:
        raise RuntimeError(f"{dat} does not say it is IPD-IMGT/HLA {version}")
    out = index.parent
    out.mkdir(parents=True, exist_ok=True)
    build = run_t1k.parent / "t1k-build.pl"
    proc = subprocess.run(["perl", str(build), "-d", str(dat), "-o", str(out), "--prefix", "hla"],
                          capture_output=True, text=True, check=False)  # fmt: skip
    if proc.returncode != 0 or not index.exists():
        raise RuntimeError(f"t1k-build.pl failed:\n{proc.stderr[-2000:]}")
    dat.unlink()
    with open(index) as f:
        n = sum(1 for line in f if line.startswith(">"))
    db.record_source(
        "ipd_imgt_hla", "reference", version=version, source=root / "hla.dat.zip",
        url=f"https://github.com/ANHIG/IMGTHLA/tree/{version.replace('.', '')}", n_rows=n,
        details={"index": str(index), "built_with": f"T1K {tool_version} t1k-build.pl",
                 "licence": "CC BY-ND (see LICENCE.md beside hla.dat.zip): no redistribution of modified data"},
    )  # fmt: skip
    return index


def check_md5(path: Path, listing: str) -> None:
    import hashlib

    m = re.search(rf"MD5 \({re.escape(path.name)}\) = ([0-9a-f]{{32}})", listing)
    if not m:
        raise RuntimeError(f"{path.name} is not in the release's md5checksum.txt")
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    if h.hexdigest() != m.group(1):
        raise RuntimeError(f"{path} differs from the published md5; delete it and run again")


# --- reading the reads ------------------------------------------------------------------------


def offline() -> bool:
    return os.environ.get("GENOMEMO_OFFLINE", "") not in ("", "0")


def target_regions(header: dict[str, tuple[int, str]], *, extra_contigs: bool) -> list[tuple[str, int, int]]:
    """(contig, start, end), 1-based closed: the MHC on chr6, plus the HLA allele contigs and the
    alternate chr6 haplotypes when the file has them and `extra_contigs` is set."""
    out = [MHC]
    if extra_contigs:
        out += [(c, 1, length) for c, (length, _) in header.items()
                if c.startswith("HLA-") or (c.startswith("chr6_") and c.endswith("_alt"))]  # fmt: skip
    return out


def samtools_env(*, offline_mode: bool) -> dict[str, str]:
    """htslib finds a contig missing from our FASTA by its checksum: first in the local cache, then
    (unless offline) at the EBI registry, writing what it downloads into the cache."""
    CRAM_CACHE.mkdir(parents=True, exist_ok=True)
    local = f"{CRAM_CACHE}/%2s/%2s/%s"
    env = dict(os.environ)
    env["REF_CACHE"] = local
    env["REF_PATH"] = local if offline_mode else f"{local}:{EBI_CRAM_REFS}"
    return env


_PROCESSED = re.compile(r"processed (\d+) reads")
_SINGLETONS = re.compile(r"discarded (\d+) singletons")


def _bam2fq_counts(stderr: str) -> tuple[int, int]:
    """(reads, single reads) from samtools fastq's log."""
    processed = sum(int(x) for x in _PROCESSED.findall(stderr))
    singles = sum(int(x) for x in _SINGLETONS.findall(stderr))
    return processed, singles


def _run(script: str, env: dict[str, str], what: str, cwd: Path) -> str:
    # cwd: htslib saves the index of a remote file in the working directory; keep it in the work folder.
    proc = subprocess.run(["bash", "-c", "set -euo pipefail; " + script], capture_output=True, text=True, env=env,
                          cwd=cwd, check=False)  # fmt: skip
    if proc.returncode != 0:
        noise = "Reference file given, but ref"
        err = "\n".join(line for line in proc.stderr.splitlines() if noise not in line)
        raise RuntimeError(f"{what} failed:\n{err[-2000:]}")
    return proc.stderr


def extract_reads(reads: str, header: dict[str, tuple[int, str]], work: Path, *, unmapped: bool,
                  offline_mode: bool, fasta: Path = REF_FASTA) -> dict[str, Any]:  # fmt: skip
    """Write the read pairs to type as gzipped FASTQ pairs under `work`. `reads` is a path or URL."""
    require("samtools")
    work = work.resolve()
    fasta = fasta.resolve()
    if "://" not in reads:
        reads = str(Path(reads).resolve())
    work.mkdir(parents=True, exist_ok=True)
    targets = target_regions(header, extra_contigs=not offline_mode)
    bed = work / "targets.bed"
    bed.write_text("".join(f"{c}\t{s - 1}\t{e}\n" for c, s, e in targets))
    env = samtools_env(offline_mode=offline_mode)
    q = shlex.quote
    pairs = []
    r1, r2 = work / "region_1.fq.gz", work / "region_2.fq.gz"
    err = _run(
        f"samtools view -u -F {EXCLUDE_FLAGS} -M -L {q(str(bed))} -T {q(str(fasta))} {q(reads)} "
        f"| samtools collate -u -O -T {q(str(work / 'collate'))} - "
        f"| samtools fastq -n -c 1 -1 {q(str(r1))} -2 {q(str(r2))} -s /dev/null -0 /dev/null -",
        env, "reading the MHC reads", work,
    )  # fmt: skip
    n_region, n_single = _bam2fq_counts(err)
    pairs.append((r1, r2))
    stats: dict[str, Any] = {
        "targets": {"mhc": f"{MHC[0]}:{MHC[1]}-{MHC[2]}", "extra_contigs": len(targets) - 1},
        "region_pairs": (n_region - n_single) // 2, "region_single_reads_dropped": n_single,
    }
    if unmapped:
        u1, u2 = work / "unplaced_1.fq.gz", work / "unplaced_2.fq.gz"
        err = _run(
            f"samtools view -u -F {EXCLUDE_FLAGS} -T {q(str(fasta))} {q(reads)} '*' "
            f"| samtools fastq -n -c 1 -1 {q(str(u1))} -2 {q(str(u2))} -s /dev/null -0 /dev/null -",
            env, "reading the unplaced reads", work,
        )  # fmt: skip
        n_u, n_us = _bam2fq_counts(err)
        pairs.append((u1, u2))
        stats.update(unplaced_pairs=(n_u - n_us) // 2, unplaced_single_reads_dropped=n_us)
    stats["fastq_pairs"] = [[str(a), str(b)] for a, b in pairs]
    return stats


# --- T1K ----------------------------------------------------------------------------------------


def run_t1k(run_t1k: Path, pairs: list[tuple[Path, Path]], index: Path, out_dir: Path, threads: int) -> Path:
    """Run T1K in `out_dir`; returns its genotype table. run-t1k splits arguments on spaces, so every
    input is linked into `out_dir` under a plain name first."""
    out_dir.mkdir(parents=True, exist_ok=True)
    links = []
    for i, (a, b) in enumerate(pairs):
        for mate, src in ((1, a), (2, b)):
            link = out_dir / f"in{i}_{mate}.fq.gz"
            link.unlink(missing_ok=True)
            link.symlink_to(src.resolve())
            links.append(link)
    ref = out_dir / "alleles.fa"
    ref.unlink(missing_ok=True)
    ref.symlink_to(index.resolve())
    cmd = ["perl", str(run_t1k), "-1", *[p.name for p in links[0::2]], "-2", *[p.name for p in links[1::2]],
           "--preset", "hla-wgs", "-f", ref.name, "-t", str(threads), "-o", "t1k", "--od", "."]  # fmt: skip
    log = out_dir / "t1k.log"
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        proc = subprocess.run(cmd, cwd=out_dir, stdout=fh, stderr=subprocess.STDOUT, check=False)
    for link in [*links, ref]:
        link.unlink(missing_ok=True)
    result = out_dir / "t1k_genotype.tsv"
    if proc.returncode != 0 or not result.exists():
        raise RuntimeError(f"T1K failed (exit {proc.returncode}); see {log}:\n" + log.read_text()[-2000:])
    return result


# --- reading T1K's answer -----------------------------------------------------------------------


@dataclass(frozen=True)
class T1KAllele:
    names: tuple[str, ...]  # alleles T1K cannot tell apart, as it names them ("HLA-B*15:02:01", ...)
    abundance: float
    quality: int


@dataclass(frozen=True)
class T1KGene:
    gene: str
    n_alleles: int
    alleles: tuple[T1KAllele, ...]  # 0-2, in T1K's order
    secondary: tuple[T1KAllele, ...] = field(default_factory=tuple)


def _allele(names: str, abundance: str, quality: str) -> T1KAllele | None:
    if names in ("", "."):
        return None
    return T1KAllele(tuple(n for n in names.split(",") if n), float(abundance), int(float(quality)))


def parse_genotype(text: str) -> dict[str, T1KGene]:
    """T1K's genotype table: gene, number of different alleles, then (allele, abundance, quality) twice,
    then secondary alleles as `allele;abundance;quality` joined by `|`. A missing allele is `. 0 -1`."""
    out: dict[str, T1KGene] = {}
    for line in text.splitlines():
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 8 or not cols[1].strip().lstrip("-").isdigit():
            continue
        alleles = tuple(a for a in (_allele(*cols[2:5]), _allele(*cols[5:8])) if a)
        secondary = []
        for item in (cols[8] if len(cols) > 8 else "").split("|"):
            parts = item.split(";")
            if len(parts) == 3 and parts[0]:
                a = _allele(*parts)
                if a:
                    secondary.append(a)
        out[cols[0]] = T1KGene(cols[0], int(cols[1]), alleles, tuple(secondary))
    return out


_NAME = re.compile(r"^(?:HLA-)?([A-Z][A-Z0-9]*)\*(\d+):(\d+)((?::\d+)*)([A-Z]?)$")


def two_field(name: str) -> str:
    """'HLA-B*15:02:01' -> 'HLA-B*15:02'. An expression suffix is kept ('HLA-A*24:09N'); on a longer name
    it is carried to the short one ('HLA-A*01:01:01:02N' -> 'HLA-A*01:01N') so a null allele never
    reads as the expressed one."""
    m = _NAME.match(name.strip())
    if not m:
        raise ValueError(f"not an HLA allele name: {name!r}")
    gene, f1, f2, _, suffix = m.groups()
    return f"HLA-{gene}*{f1}:{f2}{suffix}"


def _types(a: T1KAllele) -> list[str]:
    """The two-field types an allele call stands for, in T1K's order, without repeats."""
    seen: list[str] = []
    for n in a.names:
        t = two_field(n)
        if t not in seen:
            seen.append(t)
    return seen


def assess(genes: dict[str, T1KGene]) -> list[dict[str, Any]]:
    """One row per gene of GENES, with the status rules of the module docstring."""
    depth = {}
    for g in GENES:
        call = genes.get(g)
        supported = [a for a in call.alleles if a.quality > 0] if call else []
        if supported:
            depth[g] = sum(a.abundance for a in supported)
    median = statistics.median(depth.values()) if depth else 0.0
    rows = []
    for g in GENES:
        call = genes.get(g)
        row: dict[str, Any] = {
            "gene": g, "status": "not_typed", "allele1": None, "allele2": None, "zygosity": None,
            "allele1_tool": None, "allele2_tool": None, "quality1": None, "quality2": None,
            "abundance1": None, "abundance2": None,
            "depth_ratio": round(depth[g] / median, 3) if g in depth and median else None,
            "alternatives": [], "reasons": [], "ambiguity_only": False,
        }  # fmt: skip
        rows.append(row)
        if call is None:
            row["reasons"].append("T1K reported nothing for this gene")
            continue
        supported = [a for a in call.alleles if a.quality > 0]
        if not supported:
            row["reasons"].append("T1K found no allele with support (quality 0 or less)")
            continue
        first = supported[0]
        second = supported[1] if len(supported) > 1 else None
        t1, t2 = _types(first), _types(second) if second else None
        row.update(allele1=t1[0], allele1_tool=",".join(first.names), quality1=first.quality, abundance1=first.abundance)
        if second:
            row.update(allele2=t2[0], allele2_tool=",".join(second.names), quality2=second.quality,
                       abundance2=second.abundance)  # fmt: skip
        else:
            row["allele2"] = t1[0]
        row["zygosity"] = "hom" if row["allele1"] == row["allele2"] else "het"
        reasons = row["reasons"]
        doubts = set()  # kinds of reason; "ambiguity" alone leaves the drug alleles decidable (outside_call)
        for a in supported:
            if a.quality < MIN_QUALITY:
                reasons.append(f"{','.join(a.names)}: quality {a.quality} is below {MIN_QUALITY}")
                doubts.add("quality")
        called = {row["allele1"], row["allele2"]}
        alternatives: list[str] = []
        for types in (t1, t2 or []):
            if len(types) > 1:
                reasons.append(f"T1K cannot tell {' from '.join(types)}")
                alternatives += [t for t in types if t not in called]
                doubts.add("ambiguity")
        rivals = [t for s in call.secondary if s.quality >= MIN_QUALITY for t in _types(s) if t not in called]
        if rivals:
            reasons.append(f"another allele fits nearly as well: {', '.join(dict.fromkeys(rivals))}")
            alternatives += rivals
            doubts.add("ambiguity")
        row["alternatives"] = list(dict.fromkeys(alternatives))
        unsupported = [a for a in call.alleles if a.quality <= 0]
        if unsupported:
            reasons.append(f"T1K saw a second allele ({','.join(unsupported[0].names)}) but gave it no support")
            doubts.add("dropout")
        if second is None and not unsupported and (row["depth_ratio"] or 0) < HOM_MIN_DEPTH:
            reasons.append(f"one allele only, and the gene has {row['depth_ratio']} of the median depth of the "
                           f"classical genes (below {HOM_MIN_DEPTH}): a second allele may have been missed")  # fmt: skip
            doubts.add("dropout")
        for t in called:
            if EXPRESSION_SUFFIX.search(t):
                reasons.append(f"{t} is an expression variant (null or changed expression), "
                               "decided by sequence the reads may not show")  # fmt: skip
                doubts.add("expression")
        row["status"] = "low_confidence" if reasons else "typed"
        row["ambiguity_only"] = doubts == {"ambiguity"}
    return rows


# --- the command --------------------------------------------------------------------------------


def default_threads() -> int:
    if os.environ.get("GENOMEMO_READS_JOBS"):
        return max(1, int(os.environ["GENOMEMO_READS_JOBS"]))
    return max(1, (os.cpu_count() or 4) - 2)


def type_reads(reads: str, out_dir: Path, work: Path, *, threads: int | None = None, unmapped: bool = True,
               keep_work: bool = False) -> dict[str, Any]:  # fmt: skip
    """Type HLA from one CRAM/BAM (a path or a URL). Writes T1K's raw output to `out_dir` and returns the
    summary with one assessed row per gene. Writes nothing to the lake."""
    t0 = time.time()
    run_t1k_path = find_t1k()
    version = t1k_version(run_t1k_path)
    index = ensure_index(run_t1k_path, version)
    header = alignment_header(reads)  # a URL must stay a str: Path() would fold its "//"
    check_reference(header, reference_checksums())
    if MHC[0] not in header:
        raise RuntimeError(f"The reads have no {MHC[0]}: there is nothing to type.")
    off = offline()
    if work.exists():
        shutil.rmtree(work)
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    stats = extract_reads(reads, header, work, unmapped=unmapped, offline_mode=off)
    t_reads = time.time()
    pairs = stats.pop("fastq_pairs")  # work files, deleted below: not worth keeping in the summary
    genotype = run_t1k(run_t1k_path, [(Path(a), Path(b)) for a, b in pairs], index, out_dir,
                       threads or default_threads())  # fmt: skip
    for junk in ("t1k_aligned_1.fa", "t1k_aligned_2.fa", "t1k_candidate_1.fq", "t1k_candidate_2.fq"):
        if not keep_work:
            (out_dir / junk).unlink(missing_ok=True)
    rows = assess(parse_genotype(genotype.read_text()))
    if not keep_work:
        shutil.rmtree(work, ignore_errors=True)
    has_extra = any(c.startswith("HLA-") for c in header)
    return {
        "tool": "T1K", "tool_version": version, "database": "IPD-IMGT/HLA", "database_version": database_version(),
        "rules": {"preset": "hla-wgs", "min_quality": MIN_QUALITY, "hom_min_depth": HOM_MIN_DEPTH,
                  "unplaced_pairs": unmapped, "hla_and_alt_contigs": has_extra and not off},
        "offline": off, "reads": stats, "rows": rows,
        "seconds": round(time.time() - t0), "seconds_reads": round(t_reads - t0),
    }  # fmt: skip


SCHEMA = [
    ("gene", "VARCHAR"), ("status", "VARCHAR"), ("allele1", "VARCHAR"), ("allele2", "VARCHAR"),
    ("zygosity", "VARCHAR"), ("alternatives", "VARCHAR[]"), ("reasons", "VARCHAR[]"), ("ambiguity_only", "BOOLEAN"),
    ("quality1", "INTEGER"), ("quality2", "INTEGER"), ("abundance1", "DOUBLE"), ("abundance2", "DOUBLE"),
    ("depth_ratio", "DOUBLE"), ("allele1_tool", "VARCHAR"), ("allele2_tool", "VARCHAR"),
    ("tool", "VARCHAR"), ("tool_version", "VARCHAR"), ("database", "VARCHAR"), ("database_version", "VARCHAR"),
]  # fmt: skip


def write_table(sample_id: str, summary: dict[str, Any]) -> Path:
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    meta = {k: summary[k] for k in ("tool", "tool_version", "database", "database_version")}
    con.executemany(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})",
                    [tuple({**r, **meta}[c] for c, _ in SCHEMA) for r in summary["rows"]])  # fmt: skip
    out_dir = LAKE / TABLE / f"sample={sample_id}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / f"{TABLE}.parquet"
    order = ", ".join(f"'{g}'" for g in GENES)
    con.execute(f"COPY (SELECT * FROM t ORDER BY list_position([{order}], gene)) TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return out


def type_sample(sample: Sample, *, threads: int | None = None, unmapped: bool = True, keep_work: bool = False) -> dict[str, Any]:
    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: there are no reads to type HLA from.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    out_dir = RESULTS / sample.id
    summary = type_reads(str(sample.cram), out_dir, TMP / f"hla_{sample.id}", threads=threads, unmapped=unmapped,
                         keep_work=keep_work)  # fmt: skip
    summary = {"sample": sample.id, **summary}
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    write_table(sample.id, summary)
    counts: dict[str, int] = {}
    for r in summary["rows"]:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    db.record_source(
        f"hla_{sample.id}", "hla", version=f"T1K {summary['tool_version']}; IPD-IMGT/HLA {summary['database_version']}",
        source=sample.cram, url="https://github.com/mourisl/T1K", n_rows=len(summary["rows"]),
        details={"method": "HLA typing from the reads (T1K)", "genes": GENES, "status_counts": counts,
                 "rules": summary["rules"], "reads": {k: v for k, v in summary["reads"].items() if k != "fastq_pairs"},
                 "offline": summary["offline"], "seconds": summary["seconds"]},
    )  # fmt: skip
    return summary


# --- PharmCAT -----------------------------------------------------------------------------------


def drug_alleles_settled(row: dict[str, Any]) -> bool:
    """A low_confidence call whose only doubt is which of several alleles it is, where neither the called
    alleles nor any alternative is one PharmCAT looks up: every candidate gives PharmCAT the same answer."""
    if row["status"] != "low_confidence" or not row.get("ambiguity_only"):
        return False
    candidates = {EXPRESSION_SUFFIX.sub("", a) for a in (row["allele1"], row["allele2"], *(row.get("alternatives") or []))}
    return not candidates & set(PHARMCAT_ALLELES.get(row["gene"], ()))


def outside_call(row: dict[str, Any]) -> OutsideCall:
    """What PharmCAT gets for one gene of `hla_types` (a dict with its columns)."""
    tool = f"T1K {row['tool_version']} with IPD-IMGT/HLA {row['database_version']} (genomemo reads hla)"
    note = "HLA type from the reads at two-field resolution: an inferred genotype, not a clinical HLA test"
    settled = drug_alleles_settled(row)
    if row["status"] == "typed" or settled:
        a1, a2 = (str(row[k]).split("*", 1)[1] for k in ("allele1", "allele2"))
        if settled:
            others = ", ".join(row.get("alternatives") or [])
            looked_up = ", ".join(PHARMCAT_ALLELES[row["gene"]])
            note += (f". T1K could not settle the two-field type (it may also be {others}); none of the candidates "
                     f"is an allele PharmCAT looks up ({looked_up}), so its answer is the same for each")  # fmt: skip
        return OutsideCall(row["gene"], tool, diplotype=f"*{a1}/*{a2}", note=note, doubt=settled)
    why = "; ".join(row.get("reasons") or []) or row["status"]
    word = "low confidence" if row["status"] == "low_confidence" else "not possible"
    return OutsideCall(row["gene"], tool,
                       reason=f"HLA typing from the reads was {word} ({why}); nothing was passed to PharmCAT, "
                              "so carrying a risk allele is unknown, not ruled out")  # fmt: skip


def pharmcat_outside_calls(con: duckdb.DuckDBPyConnection, sample_id: str) -> list[OutsideCall]:
    """Provider for pgx/outside.py: HLA-A and HLA-B of the sample, if `genomemo reads hla` has run."""
    if TABLE not in db.lake_datasets():
        return []
    has_view = con.execute("SELECT count(*) FROM duckdb_views() WHERE view_name = ?", [TABLE]).fetchone()[0]
    if not has_view:
        return []
    cur = con.execute(f"SELECT * FROM {TABLE} WHERE sample = ? AND list_contains(?, gene)", [sample_id, list(PHARMCAT_GENES)])
    names = [d[0] for d in cur.description]
    return [outside_call(dict(zip(names, r, strict=True))) for r in cur.fetchall()]

