"""Callable regions from the reads: where may "no variant record" be read as reference?

A sequencing company's VCF lists differences only, and most do not ship a gVCF. This step reads
the CRAM (or BAM) twice: mosdepth measures depth, and a pileup looks for alleles the VCF does not
report. Its output is a BED that `genomemo ingest sample` loads as the sample's `callable` table.

Rules (change them here, with a test in tests/test_reads_callable.py)
  reads counted  for depth: mapping quality >= MIN_MAPQ; duplicates, secondary, QC-fail and unmapped
                 reads are dropped; a base covered by both mates of a pair counts once.
  floor          depth >= MIN_DP where the sample has two copies, >= MIN_DP_HAPLOID where it has one
                 (men: chrX outside the pseudo-autosomal regions, and chrY), >= MIN_DP_MITO on chrM.
                 These are the same floors `genotype.py` applies to a carried call.
  ceiling        a 500-base window whose mean depth is above CEILING x the depth expected for its
                 copy number is left out: far too many reads means reads from similar sequences
                 elsewhere were piled onto it, and a real variant can be diluted below what the
                 caller reports. chrM has no ceiling.
  unreported     a position where EVIDENCE_MIN_READS or more reads, and at least
                 EVIDENCE_MIN_FRACTION of them, show another allele but no VCF record (kept or
                 filtered) covers it is left out: the caller saw something there and did not report
                 it, so "no record" does not mean reference. Every read counts here, well mapped or
                 not (a read that could sit in two places still says something other than the
                 reference may be here); bases need quality EVIDENCE_MIN_BASEQ. For an indel the whole
                 REF span of the pileup record is left out. The positions are listed in
                 `unreported.tsv.gz` beside the BED.
  sex            copy numbers on chrX and chrY follow the sex. It is read from the depth of chrX and
                 chrY against the autosomes and must agree with the registry (`samples.toml`); a
                 contradiction stops the run, because every call on chrX would be misread.
  reference      CRAM stores reads as differences from its reference, so the reference used here must
                 be the one it was written with. The check compares the checksum of each of the 25
                 chromosomes in the file's header with this project's FASTA. Other contigs (decoys,
                 alternate haplotypes, HLA) are never read.

How good it is, measured once on a public 30x genome whose parents and gVCF are public too (1000
Genomes HG00465, DRAGEN 4.2.7; autosomes). Where a parent is homozygous for an allele the child
must carry it, so a child site with no record that these regions call callable is a false
"reference":
                              sites checked   depth alone   these rules   the caller's own gVCF
  SNV, both parents homozygous      972,172            76             3                       0
  SNV, one parent homozygous      1,228,116         3,435         1,184                     899
  indel, both parents homozygous    161,541             9             6                       1
  indel, one parent homozygous      278,811           985           669                     179
("One parent" also counts real biology, a parent with one copy deleted, which is why the gVCF
does not reach zero either. The last column is the gVCF as `genomemo ingest gvcf` reads it; rules
and more measurements in `ingest/gvcf.py`.) Callable: 2,810.7 Mb; 99.2% of it lies inside the
regions that step reads from the gVCF (with these regions settling its one-copy blocks), and it
covers 99.3% of them. The second rule costs 0.6 Mb. So: close to a gVCF for SNVs, clearly behind it
for indels, whose reads often carry no gap the pileup can see. When a gVCF exists it is the better
source: register it as `gvcf` in samples.toml and `genomemo ingest sample` takes the regions from it;
these regions then serve only for chromosomes the gVCF lacks and for a man's chrX and chrY.

What the result cannot promise: a callable position had enough well-mapped reads and no sign of
an unreported allele. That is the evidence a caller needs, not the caller's own confidence.

Cost for a 30x genome on an 8-core laptop, measured: 37 minutes in all on a quiet machine (depth
under 2 minutes, the pileup 35, six chunks at once) and 110 minutes while other heavy jobs ran;
the largest process took 1.0 GB of memory. Two runs gave the same BED, byte for byte. With
`--keep-work` the measurements stay under data/tmp and `--reuse-work` rebuilds the BED from them
in about a minute, e.g. after a threshold changed. `--no-scan` gives the depth rules alone.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import statistics
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from .. import db
from ..config import CHROMS, DATA, PAR, REF_FASTA, TMP, Sample, expected_copies, physical_memory_gb
from ..genotype import MIN_DP, MIN_DP_HAPLOID
from ..vcftools import require

MIN_MAPQ = 20
MIN_DP_MITO = 100
WINDOW = 500
CEILING = 2.0
EVIDENCE_MIN_READS = 3
EVIDENCE_MIN_FRACTION = 0.1
EVIDENCE_MIN_BASEQ = 20
# The scan counts every read, well mapped or not: a read that could sit in two places still says
# "something other than the reference may be here", which is all the scan needs to know.
EVIDENCE_MIN_MAPQ = 0
SCAN_CHUNK = 25_000_000
RESULTS = DATA / "results" / "callable"
AUTOSOMES = [c for c in CHROMS if c not in ("chrX", "chrY", "chrM")]

MOSDEPTH_HINT = (
    "mosdepth not found on PATH. macOS: `brew install mosdepth`. Linux: `conda install -c bioconda mosdepth`, "
    "or the static binary from github.com/brentp/mosdepth/releases."
)


class ReferenceMismatch(RuntimeError):
    pass


class SexMismatch(RuntimeError):
    pass


def built_bed(sample_id: str) -> Path:
    """Where `build_callable` writes the BED for a sample."""
    return RESULTS / sample_id / "callable.bed.gz"


def summary_path(sample_id: str) -> Path:
    return RESULTS / sample_id / "summary.json"


# --- reference check --------------------------------------------------------------------------


def reference_checksums(fasta: Path = REF_FASTA) -> dict[str, tuple[int, str]]:
    """{contig: (length, md5)} of the project's reference, computed once and kept beside it."""
    cache = fasta.with_name(fasta.name + ".dict")
    if not cache.exists() or cache.stat().st_mtime < fasta.stat().st_mtime:
        require("samtools")
        tmp = cache.with_suffix(".dict.tmp")
        subprocess.run(["samtools", "dict", "-o", str(tmp), str(fasta)], check=True, capture_output=True)
        tmp.replace(cache)
    return _parse_sq(cache.read_text())


def _parse_sq(header: str) -> dict[str, tuple[int, str]]:
    out: dict[str, tuple[int, str]] = {}
    for line in header.splitlines():
        if not line.startswith("@SQ"):
            continue
        tags = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
        if "SN" in tags and "LN" in tags:
            out[tags["SN"]] = (int(tags["LN"]), tags.get("M5", ""))
    return out


def alignment_header(path: Path) -> dict[str, tuple[int, str]]:
    require("samtools")
    proc = subprocess.run(["samtools", "view", "-H", str(path)], check=True, capture_output=True, text=True)
    return _parse_sq(proc.stdout)


def check_reference(reads: dict[str, tuple[int, str]], ref: dict[str, tuple[int, str]]) -> list[str]:
    """The chromosomes this file can be read on. Raises when one disagrees with the reference."""
    present = [c for c in CHROMS if c in reads]
    if not present:
        raise ReferenceMismatch(
            "The alignment file names none of chr1..chr22, chrX, chrY, chrM. Files aligned to a reference "
            "with contigs named 1, 2, ... (GRCh37 style) are not supported: genomemo works on GRCh38."
        )
    problems = []
    for c in present:
        if c not in ref:
            problems.append(f"{c}: not in the project's reference")
            continue
        length, md5 = reads[c]
        if length != ref[c][0]:
            problems.append(f"{c}: length {length} in the file, {ref[c][0]} in the reference")
        elif md5 and ref[c][1] and md5 != ref[c][1]:
            problems.append(f"{c}: sequence checksum differs from the reference")
    if problems:
        raise ReferenceMismatch(
            "The reads were aligned to a different reference than this project's GRCh38 FASTA:\n  "
            + "\n  ".join(problems[:6])
            + "\nNothing was computed: depth read against the wrong sequence would be meaningless."
        )
    return present


# --- mosdepth ---------------------------------------------------------------------------------


def default_jobs() -> int:
    """Chromosomes measured at once. mosdepth holds 4 bytes per base of the chromosome it is on
    (about 1 GiB for chr1), so the default follows RAM; GENOMEMO_READS_JOBS overrides it."""
    if os.environ.get("GENOMEMO_READS_JOBS"):
        return max(1, int(os.environ["GENOMEMO_READS_JOBS"]))
    ram = physical_memory_gb() or 8.0
    return max(1, min((os.cpu_count() or 4) // 2, int(ram // 3)))


def quantize_spec() -> str:
    cuts = sorted({0, MIN_DP_HAPLOID, MIN_DP, MIN_DP_MITO})
    return ":".join(str(c) for c in cuts) + ":"


def _mosdepth(chrom: str, reads: Path, work: Path, fasta: Path) -> None:
    cmd = ["mosdepth", "-n", "-t", "1", "-c", chrom, "-Q", str(MIN_MAPQ), "-f", str(fasta),
           "--by", str(WINDOW), "--quantize", quantize_spec(), str(work / chrom), str(reads)]  # fmt: skip
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"mosdepth failed on {chrom}:\n{proc.stderr[-2000:]}")


def run_mosdepth(reads: Path, chroms: list[str], work: Path, jobs: int, fasta: Path = REF_FASTA) -> None:
    if not shutil.which("mosdepth"):
        raise RuntimeError(MOSDEPTH_HINT)
    work.mkdir(parents=True, exist_ok=True)
    # Largest first, so the memory peak comes early and the small ones fill the tail.
    order = sorted(chroms, key=CHROMS.index)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(lambda c: _mosdepth(c, reads, work, fasta), order))


# --- depth profile and sex --------------------------------------------------------------------


def _windows(path: Path):
    """(start0, end, mean depth) of each window, in file order."""
    with gzip.open(path, "rt") as f:
        for line in f:
            _, s, e, d = line.rstrip("\n").split("\t")[:4]
            yield int(s), int(e), float(d)


def depth_profile(work: Path, chroms: list[str]) -> dict[str, Any]:
    """Median window depth of each chromosome, over windows that have any read at all (the
    stretches of N in the reference would otherwise drag the median down)."""
    med: dict[str, float] = {}
    autos: list[float] = []
    for c in chroms:
        depths = [d for _, _, d in _windows(work / f"{c}.regions.bed.gz") if d > 0]
        med[c] = statistics.median(depths) if depths else 0.0
        if c in AUTOSOMES:
            autos.extend(depths)
    autosomal = statistics.median(autos) if autos else 0.0
    ratio = {c: (round(med[c] / autosomal, 3) if autosomal else None) for c in ("chrX", "chrY") if c in med}
    return {"autosomal_median": round(autosomal, 2), "median": {c: round(v, 2) for c, v in med.items()},
            "x_ratio": ratio.get("chrX"), "y_ratio": ratio.get("chrY")}  # fmt: skip


def infer_sex(x_ratio: float | None, y_ratio: float | None) -> str | None:
    """'male', 'female', or None when the depths fit neither (no chrX in the file, an unusual
    karyotype, contamination). One chrX gives about half the autosomal depth, two give all of it;
    chrY gives about half in men and next to nothing in women."""
    if x_ratio is None:
        return None
    y = y_ratio if y_ratio is not None else 0.0
    if x_ratio < 0.7 and y >= 0.2:
        return "male"
    if x_ratio >= 0.8 and y < 0.1:
        return "female"
    return None


def resolve_sex(registered: str | None, inferred: str | None, x_ratio: float | None, y_ratio: float | None) -> str | None:
    registered = (registered or "").lower() or None
    if registered and inferred and registered != inferred:
        raise SexMismatch(
            f"The sample is registered as {registered}, but the reads look {inferred} "
            f"(chrX depth {x_ratio} and chrY depth {y_ratio} of the autosomal depth). "
            "Check that the files belong to this sample and correct `sex` in samples.toml. "
            "Nothing was written: with the wrong sex every call on chrX would be misread."
        )
    return registered or inferred


# --- alleles the reads show but the VCF does not report ---------------------------------------


def scan_jobs() -> int:
    """Pileups run at once. Each is one thread and little memory, so the default follows the
    cores; GENOMEMO_READS_JOBS overrides it."""
    if os.environ.get("GENOMEMO_READS_JOBS"):
        return max(1, int(os.environ["GENOMEMO_READS_JOBS"]))
    return max(1, (os.cpu_count() or 4) - 2)


def scan_chunks(lengths: dict[str, int], chroms: list[str]) -> list[tuple[str, int, int]]:
    """(chrom, start, end), 1-based closed, largest first so the work spreads evenly."""
    out = [(c, s, min(s + SCAN_CHUNK - 1, lengths[c])) for c in chroms for s in range(1, lengths[c] + 1, SCAN_CHUNK)]
    return sorted(out, key=lambda r: r[1] - r[2])


def _pileup(chunk: tuple[str, int, int], reads: Path, work: Path, fasta: Path) -> Path:
    chrom, start, end = chunk
    out = work / f"evidence.{chrom}.{start}.tsv"
    script = (
        "set -euo pipefail; "
        # --ignore-RG: the file is one person's, whatever sample names its read groups carry. Without it a
        # second name becomes a second column, and the AD test below would see the first column's reads only.
        f"bcftools mpileup --ignore-RG -f {_q(fasta)} -r {chrom}:{start}-{end} -q {EVIDENCE_MIN_MAPQ} "
        f"-Q {EVIDENCE_MIN_BASEQ} -a AD -d 250 -Ou {_q(reads)} 2>/dev/null "
        # AD[0:1] is the first ALT's read count. On a line with no other base seen the first ALT is
        # the placeholder <*> with no reads, so this one test covers SNV lines and indel lines
        # (which carry no placeholder).
        f"| bcftools view -i 'FMT/AD[0:1]>={EVIDENCE_MIN_READS}' -Ou - "
        "| bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n' - "
        f"> {_q(out)}"
    )
    proc = subprocess.run(["bash", "-c", script], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"pileup failed on {chrom}:{start}-{end}:\n{proc.stderr[-2000:]}")
    return out


def _q(path: Path) -> str:
    import shlex

    return shlex.quote(str(path))


def parse_evidence(line: str) -> tuple[str, int, int, str, str, int, int] | None:
    """One pileup line -> (chrom, start0, end, ref, alt, reads with ref, reads with alt), or None
    when the other allele is too rare to count. `alt` is the most supported non-reference allele."""
    chrom, pos, ref, alts, ad = line.rstrip("\n").split("\t")[:5]
    counts = [int(x) if x.isdigit() else 0 for x in ad.split(",")]
    if len(counts) < 2 or alts.startswith("<"):
        return None
    total = sum(counts)
    if counts[1] < EVIDENCE_MIN_READS or total == 0 or counts[1] / total < EVIDENCE_MIN_FRACTION:
        return None
    start0 = int(pos) - 1
    return chrom, start0, start0 + len(ref), ref, alts.split(",")[0], counts[0], counts[1]


def vcf_spans(vcf: Path) -> dict[str, tuple[Any, Any]]:
    """Every record of the sample's VCF, kept or filtered, as sorted spans per chromosome:
    {chrom: (starts0, running maximum of ends)}. A position inside a span is one the VCF speaks about."""
    import numpy as np

    require("bcftools")
    proc = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS0\t%END\n", str(vcf)],
                          capture_output=True, text=True, check=True)  # fmt: skip
    by: dict[str, list[tuple[int, int]]] = {}
    for line in proc.stdout.splitlines():
        c, s, e = line.split("\t")
        by.setdefault(c if c.startswith("chr") else ("chrM" if c in ("MT", "M") else "chr" + c), []).append((int(s), int(e)))
    out = {}
    for c, rows in by.items():
        rows.sort()
        starts = np.fromiter((r[0] for r in rows), dtype=np.int64, count=len(rows))
        ends = np.maximum.accumulate(np.fromiter((r[1] for r in rows), dtype=np.int64, count=len(rows)))
        out[c] = (starts, ends)
    return out


def covered(spans: dict[str, tuple[Any, Any]], chrom: str, start0: int, end: int) -> bool:
    """Does any VCF record overlap [start0, end)?"""
    import numpy as np

    if chrom not in spans:
        return False
    starts, ends = spans[chrom]
    i = int(np.searchsorted(starts, end, side="left")) - 1  # last record starting before `end`
    return i >= 0 and int(ends[i]) > start0


def unreported_sites(work: Path, chunks: list[tuple[str, int, int]], spans) -> dict[str, list[tuple]]:
    """Per chromosome, the positions where the reads show another allele and the VCF is silent."""
    out: dict[str, list[tuple]] = {}
    for chrom, start, _ in chunks:
        path = work / f"evidence.{chrom}.{start}.tsv"
        with open(path) as f:
            for line in f:
                ev = parse_evidence(line)
                if ev and not covered(spans, ev[0], ev[1], ev[2]):
                    out.setdefault(chrom, []).append(ev[1:])
    for rows in out.values():
        rows.sort()
    return out


def merge_excluded(high: list[tuple[int, int]], sites: list[tuple]) -> list[tuple[int, int]]:
    """High-depth windows and unreported positions as one sorted list of merged [start0, end)."""
    spans = sorted(high + [(s[0], s[1]) for s in sites])
    out: list[tuple[int, int]] = []
    for s, e in spans:
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


# --- from depth to callable intervals ---------------------------------------------------------


def _split_at(start: int, end: int, cuts: list[int]):
    """[start, end) cut at the given 0-based positions."""
    for c in cuts:
        if start < c < end:
            yield start, c
            start = c
    yield start, end


def _floor(copies: int | None, chrom: str) -> int | None:
    """Reads needed at a position, or None where the sample has no copy at all."""
    if chrom == "chrM":
        return MIN_DP_MITO
    if copies == 0:
        return None
    return MIN_DP_HAPLOID if copies == 1 else MIN_DP


def high_windows(work: Path, chrom: str, sex: str | None, autosomal: float) -> list[tuple[int, int]]:
    """Merged [start0, end) windows of this chromosome that are above the ceiling."""
    if chrom == "chrM" or autosomal <= 0:
        return []
    out: list[tuple[int, int]] = []
    for s, e, d in _windows(work / f"{chrom}.regions.bed.gz"):
        copies = expected_copies(sex, chrom, s + 1)
        expected = autosomal * (0.5 if copies == 1 else 1.0)
        if d > CEILING * expected:
            if out and out[-1][1] == s:
                out[-1] = (out[-1][0], e)
            else:
                out.append((s, e))
    return out


def callable_intervals(quantized, chrom: str, sex: str | None, high: list[tuple[int, int]]):
    """Yield merged [start0, end) intervals that pass the floor for their copy number and are
    outside `high`: the sorted, merged spans to leave out (high-depth windows, unreported
    alleles). `quantized` yields (start0, end, lower bound of the depth bin)."""
    cuts = sorted({b for a, z in PAR.get(chrom, []) for b in (a - 1, z)}) if chrom in ("chrX", "chrY") else []
    hi = 0
    cur: tuple[int, int] | None = None
    for start, end, lower in quantized:
        for s, e in _split_at(start, end, cuts):
            need = _floor(expected_copies(sex, chrom, s + 1), chrom)
            if need is None or lower < need:
                continue
            # Take out the parts covered by high-depth windows.
            pos = s
            while hi < len(high) and high[hi][1] <= pos:
                hi += 1
            k = hi
            pieces = []
            while pos < e:
                if k < len(high) and high[k][0] < e:
                    if high[k][0] > pos:
                        pieces.append((pos, high[k][0]))
                    pos = max(pos, high[k][1])
                    if high[k][1] <= e:
                        k += 1
                    else:
                        break
                else:
                    pieces.append((pos, e))
                    break
            for a, b in pieces:
                if b <= a:
                    continue
                if cur and cur[1] == a:
                    cur = (cur[0], b)
                else:
                    if cur:
                        yield cur
                    cur = (a, b)
    if cur:
        yield cur


def _quantized(path: Path):
    with gzip.open(path, "rt") as f:
        for line in f:
            _, s, e, label = line.rstrip("\n").split("\t")[:4]
            yield int(s), int(e), int(label.split(":")[0])


# --- the command ------------------------------------------------------------------------------


def build_callable(
    sample: Sample, *, jobs: int | None = None, keep_work: bool = False, scan: bool = True, reuse_work: bool = False
) -> dict[str, Any]:
    """`reuse_work`: take the depth and pileup files an earlier `keep_work` run left under data/tmp
    instead of reading the CRAM again (to apply changed thresholds in seconds)."""
    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: there are no reads to measure.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    t0 = time.time()
    header = alignment_header(sample.cram)
    chroms = check_reference(header, reference_checksums())
    work = TMP / f"mosdepth_{sample.id}"
    chunks = scan_chunks({c: header[c][0] for c in chroms}, chroms)
    if reuse_work:
        need = [work / f"{c}.quantized.bed.gz" for c in chroms]
        need += [work / f"evidence.{c}.{s}.tsv" for c, s, _ in chunks] if scan else []
        missing = [p.name for p in need if not p.exists()]
        if missing:
            raise FileNotFoundError(f"Nothing to reuse: {len(missing)} files are missing under {work} (first: {missing[0]}).")
    else:
        if work.exists():
            shutil.rmtree(work)
        run_mosdepth(sample.cram, chroms, work, jobs or default_jobs())

    profile = depth_profile(work, chroms)
    inferred = infer_sex(profile["x_ratio"], profile["y_ratio"])
    sex = resolve_sex(sample.sex, inferred, profile["x_ratio"], profile["y_ratio"])
    t_depth = time.time()

    unreported: dict[str, list[tuple]] = {}
    if scan:
        require("bcftools")
        if not reuse_work:
            with ThreadPoolExecutor(max_workers=jobs or scan_jobs()) as pool:
                list(pool.map(lambda ch: _pileup(ch, sample.cram, work, REF_FASTA), chunks))
        unreported = unreported_sites(work, chunks, vcf_spans(sample.vcf))

    out_dir = RESULTS / sample.id
    out_dir.mkdir(parents=True, exist_ok=True)
    bed = built_bed(sample.id)
    tmp_bed = bed.with_suffix(".tmp.gz")
    per_chrom: dict[str, dict[str, int]] = {}
    with gzip.open(tmp_bed, "wt", compresslevel=6) as out:
        for c in chroms:
            high = high_windows(work, c, sex, profile["autosomal_median"])
            sites = unreported.get(c, [])
            n = bp = 0
            for s, e in callable_intervals(_quantized(work / f"{c}.quantized.bed.gz"), c, sex, merge_excluded(high, sites)):
                out.write(f"{c}\t{s}\t{e}\n")
                n += 1
                bp += e - s
            per_chrom[c] = {"intervals": n, "callable_bp": bp, "high_depth_bp": sum(b - a for a, b in high),
                            "unreported_sites": len(sites)}  # fmt: skip
    tmp_bed.replace(bed)
    listing = out_dir / "unreported.tsv.gz"
    if scan:
        with gzip.open(listing, "wt", compresslevel=6) as out:
            out.write("chrom\tpos\tref\talt\treads_ref\treads_alt\n")
            for c in chroms:
                for s0, _, ref, alt, n_ref, n_alt in unreported.get(c, []):
                    out.write(f"{c}\t{s0 + 1}\t{ref}\t{alt}\t{n_ref}\t{n_alt}\n")
    else:
        listing.unlink(missing_ok=True)

    version = subprocess.run(["mosdepth", "--version"], capture_output=True, text=True, check=False)
    summary = {
        "sample": sample.id,
        "method": "depth from reads (mosdepth)" + (", minus alleles the VCF does not report (bcftools mpileup)" if scan else ""),
        "tool": (version.stdout or version.stderr).strip(),
        "rules": {"min_mapq": MIN_MAPQ, "min_dp": MIN_DP, "min_dp_one_copy": MIN_DP_HAPLOID,
                  "min_dp_mito": MIN_DP_MITO, "ceiling": CEILING, "window": WINDOW,
                  "unreported": {"min_reads": EVIDENCE_MIN_READS, "min_fraction": EVIDENCE_MIN_FRACTION,
                                 "min_base_quality": EVIDENCE_MIN_BASEQ} if scan else None},
        "depth": profile,
        "sex": {"registered": (sample.sex or "").lower() or None, "from_reads": inferred, "used": sex},
        "callable_bp": sum(v["callable_bp"] for v in per_chrom.values()),
        "high_depth_bp": sum(v["high_depth_bp"] for v in per_chrom.values()),
        "unreported_sites": sum(v["unreported_sites"] for v in per_chrom.values()) if scan else None,
        "intervals": sum(v["intervals"] for v in per_chrom.values()),
        "per_chrom": per_chrom,
        "seconds": round(time.time() - t0),
        "seconds_depth": round(t_depth - t0),
    }
    summary_path(sample.id).write_text(json.dumps(summary, indent=1))
    db.record_source(
        f"callable_{sample.id}", "callable", version=summary["tool"], source=sample.cram,
        n_rows=summary["intervals"],
        details={k: summary[k] for k in ("method", "rules", "depth", "sex", "callable_bp", "high_depth_bp", "unreported_sites")},
    )  # fmt: skip
    if not keep_work and not reuse_work:
        shutil.rmtree(work, ignore_errors=True)
    return summary
