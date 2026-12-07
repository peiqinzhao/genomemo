"""SMN1 and SMN2 copy number from the reads: is the person a carrier of spinal muscular atrophy (SMA)?

SMA is recessive: it follows from having no working SMN1. SMN1 and its neighbour SMN2 on chr5 are nearly
identical copies, and most SMA alleles are a chromosome with no SMN1 at all, so carrier status is a copy
number, which a small-variant VCF cannot show. This step counts the copies from the sample's CRAM with
Illumina's SMNCopyNumberCaller (Chen et al. 2020, Genet Med, PMID 32066871) and stores the call in the lake
table `smn`.

Tool
  SMNCopyNumberCaller v1.1.2 (Illumina). The total number of SMN1+SMN2 copies, and of full-length copies
  (exons 7-8), from read depth over both genes together, normalised by the median of 3,000 stable regions on
  the autosomes; then the SMN1 share at 16 sites where SMN1 and SMN2 differ (8 of them used, among them
  c.840C>T in exon 7, the base that makes SMN2 skip exon 7), counted from the reads at both genes. Every read
  counts whatever its mapping quality, so the answer does not depend on how the aligner split the reads
  between the two genes. SMN2 = full-length copies - SMN1; SMN2Δ7-8 (an SMN2 lacking exons 7 and 8) = all
  copies - full-length copies. Found as $GENOMEMO_SMNCOPYNUMBERCALLER (smn_caller.py or its folder), then the
  newest data/tools/smncopynumbercaller/*/smn_caller.py, then `smn_caller.py` on PATH; it runs under
  $GENOMEMO_SMNCOPYNUMBERCALLER_PYTHON, else a venv beside the checkout (data/tools/smncopynumbercaller/venv),
  else `python3` on PATH, which must import numpy, scipy, statsmodels and pysam. genomemo bundles and
  changes nothing of it; the user installs it.
  Licence: the v1.1.2 release (July 2021) carries Apache-2.0 in its LICENSE.txt. The repository's main
  branch changed the licence to PolyForm Strict 1.0.0 in December 2022 (noncommercial and personal use, no
  redistribution, no changes) without changing the code. The licence of the installed copy is read from its
  LICENSE.txt and stored with the result.

Rules (change them here, with a test in tests/test_reads_smn.py)
  reference   the CRAM must be on this project's GRCh38 (`callable.check_reference`): the stable regions sit
              on every autosome, and depth read against another sequence would be meaningless.
  reads       two checks of the alignment before the tool's answer is used (READ CHECKS below):
              ambiguous reads kept: at least MIN_MAPQ0_SHARE of the reads in the tool's four counting regions
                have mapping quality 0. 81-88% did in 29 alignments by two aligners, because the genes are
                identical over most of their length; a file without them (some pipelines drop reads that map
                equally well to two places) would make every copy number too low, down to a false "no SMN1".
              no reads on the ALT copy: GRCh38's ALT contig chr5_KI270897v1_alt holds a second copy of both
                genes. An aligner that is not ALT-aware splits the reads between chr5 and that contig, and the
                tool counts chr5 only. At most MAX_ALT_SHARE of the reads may lie on the ALT copy of the four
                regions (an ALT-masked reference has none there; ALT-aware BWA-MEM put 0.03-0.32% there).
              Failing either check is no_call: the copy numbers would be biased, not just noisy.
              What another pipeline could still break, unchecked: a reference whose chr5 differs (refused by
              the reference check); SMN reads placed on an unplaced or decoy contig of another reference; a
              file reduced to a region around the genes (the 3,000 stable regions must be present); PCR
              amplification or an exome (uneven coverage, caught by MAX_MAD). Mapping quality and the split of
              reads between SMN1 and SMN2 do not matter.
  status      called          SMN1 copy number given; the tool's filter is PASS (at least 5 of the 8 sites
                              agree, or the sum over the sites agrees with the most common site call); the tool
                              could also decide carrier and SMA status at the c.840 site; coverage MAD
                              <= MAX_MAD (the tool's own threshold, above which it warns that copy numbers may
                              be unreliable); median depth >= MIN_DEPTH (the tool was built and validated for
                              30x or more).
              low_confidence  SMN1 copy number given, but one of those conditions fails (each is a reason).
                              This includes the tool's shortcut for zero SMN1 copies when the number of
                              full-length copies could not be called (SMN2 is then only a range).
              no_call         no SMN1 copy number: the full-length copy number could not be called from depth
                              (FLCNnoCall), fewer than five sites agree (Ambiguous), or the sites around c.840
                              disagree with the rest (SpliceDisagree: a gene conversion or a hybrid SMN1/SMN2
                              copy the tool does not resolve); or a read check failed. A no_call row carries
                              no copy numbers and no carrier verdict: unsettled is never written as two
                              copies, "normal" or "not a carrier".
  copies      smn1_copies counts SMN1 by its c.840C base (and the sites around it), smn2_copies the
              full-length copies with c.840T, smn2_d78_copies the SMN2 copies lacking exons 7-8 (NULL when the
              total copy number could not be called, flag smn2_d78_unknown). Copy numbers of a no_call row are
              NULL; the tool's raw values stay in the row and its JSON in data/results/smn/<sample>/.
  marker      g.27134T>G (rs143838139) is read as the tool reports it (copies among the full-length SMN
              copies, and the reads for T and G). It is never used to judge carrier status: see MARKER_NOTE.

What it cannot see: which chromosome carries which copy. Two SMN1 copies can be one on each chromosome
(1+1, not a carrier) or both on one and none on the other (2+0, a "silent carrier"); depth cannot tell them
apart. Small mutations inside SMN1 (a few percent of SMA alleles) are not called by this step. A hybrid copy
or a gene conversion between SMN1 and SMN2 can give SpliceDisagree or Ambiguous. Copy number on this scale is
an inferred genotype: a carrier result, and above all zero copies of SMN1, needs confirmation in a clinical
lab (MLPA or qPCR) before any decision. Built for 30x or deeper PCR-free Illumina genomes; exomes, panels
and low-coverage genomes are not supported.

Validation (SMNCopyNumberCaller v1.1.2 with these rules, December 2026; public 1000 Genomes genomes, the
DRAGEN 4.2.7 CRAMs and the NYGC BWA-MEM 0.7.15 CRAMs read remotely; counts of genomes only)
  truth        MLPA (probemix P021-B1, as listed in Chen et al. 2020 Table S2, from Vijzelaar et al. 2019,
               PMID 31339938) exists for 10 of the 17 genomes run here. DRAGEN CRAMs: 9 called, all 9 right on
               SMN1, SMN2 and SMN2Δ7-8 (5 carriers with one SMN1 copy, 2 with two, 2 with three); 1 no_call
               (MLPA: two copies; the sites before c.840 and from c.840 on give different counts, a hybrid
               pattern, and DRAGEN and the paper's calls give none either). BWA CRAMs of 5 of them: 4/4 right,
               the same 1 no_call. One genome is in the CDC GeT-RM SMA panel (four-lab consensus, Prior et al.
               2021, PMID 33197628): right on both alignments. None of the 191 East Asians with MLPA is a
               carrier, so East Asian carrier calls rest on the comparisons below.
  same method  DRAGEN 4.2.7's SMN caller (Illumina's re-implementation of this method) against the same MLPA,
               1,109 genomes: SMN1 and SMN2 right in 1,107/1,107 called, 2 no-calls, SMN2Δ7-8 1,109/1,109, all
               16 one-copy carriers found and none falsely; against GeT-RM 9/9, the marker 9/9. The paper's own
               calls (the paper's version of this tool, on the BWA-MEM CRAMs): 1,106/1,106, 3 no-calls.
  vs DRAGEN    this module on the DRAGEN CRAMs of 17 genomes (12 East Asian; 9 carriers and 2 no-calls by
               DRAGEN) and DRAGEN's own calls: copy numbers and no-calls identical in 17/17.
  aligners     12 genomes on both DRAGEN (ALT-masked graph reference) and BWA-MEM (GRCh38 with ALT contigs,
               ALT-aware): status and all three copy numbers identical in 12/12 (6 carriers, 2 no-calls), raw
               total copy number within 0.06. At scale, the paper's calls on the BWA-MEM CRAMs and DRAGEN
               4.2.7's calls on its own, 2,504 genomes: SMN1 and SMN2 identical in 2,485/2,485 called by both
               (19 no-calls in one or both), SMN2Δ7-8 2,501/2,501.
  trios        DRAGEN's calls in the 595 1000 Genomes trios called in all three: SMN1 and SMN2 each fit
               inheritance in 593 when a chromosome carries 0-2 copies, and in all 595 when it may carry 3
               (five SMN1 copies in two African children; two parents with four SMN2 copies split 3+1). This
               module on two East Asian trios with both alignments: consistent (one needs three SMN2 copies on
               a carrier parent's chromosome, which conversion of SMN1 into SMN2 produces).
  not tested   0 SMN1 copies (none among the samples), Isaac or other aligners, GRCh37, depth below 35x.

Cost for a 30x genome, measured on an 8-core laptop: the tool 46 s with one thread (25-50 s on the
validation genomes, depending on other load) and at most 0.21 GB of RAM; the read checks 1-2 s. Disk: under
1 MB of results per sample; the tool 9 MB and its environment 0.22 GB once (data/tools/).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any

from .. import db
from ..config import DATA, LAKE, REF_FASTA, Sample

TABLE = "smn"
RESULTS = DATA / "results" / "smn"
TOOL = "SMNCopyNumberCaller"
TOOL_URL = "https://github.com/Illumina/SMNCopyNumberCaller"
TOOLS = DATA / "tools" / "smncopynumbercaller"
ENV_TOOL = "GENOMEMO_SMNCOPYNUMBERCALLER"
ENV_PYTHON = "GENOMEMO_SMNCOPYNUMBERCALLER_PYTHON"
SCRIPT = "smn_caller.py"
MAX_MAD = 0.11  # smn_caller.py MAD_THRESHOLD: above it the tool warns that copy numbers may be unreliable
MIN_DEPTH = 30.0  # the tool's README: "works with standard WGS sequencing depth (>=30X)"
MIN_MAPQ0_SHARE = 0.5
MAX_ALT_SHARE = 0.05

# The tool's four counting regions on chr5 (1-based, closed; its data/SMN_region_38.bed, which is 0-based):
# SMN2 exons 1-6, SMN2 exons 7-8, SMN1 exons 1-6, SMN1 exons 7-8.
SMN_REGIONS = [("chr5", 70_049_523, 70_071_755), ("chr5", 70_072_856, 70_078_755),
               ("chr5", 70_924_941, 70_947_173), ("chr5", 70_948_274, 70_954_173)]  # fmt: skip
# The same four regions on the GRCh38 ALT contig that carries a second copy of both genes, lifted through the
# contig's alignment to chr5 (the GRCh38 analysis-set .alt file) and checked by exact 60-mer matches.
ALT_CONTIG = ("chr5_KI270897v1_alt", 1_144_418)
ALT_REGIONS = [(ALT_CONTIG[0], 274_862, 297_096), (ALT_CONTIG[0], 298_197, 304_096),
               (ALT_CONTIG[0], 473_376, 495_605), (ALT_CONTIG[0], 496_706, 502_605)]  # fmt: skip
C840_SITE = 13  # 1-based index of c.840C>T among the tool's 16 sites

TOOL_HINT = (
    "SMNCopyNumberCaller not found. Install the v1.1.2 release into data/tools/ with its own environment:\n"
    "  git clone --depth 1 --branch v1.1.2 https://github.com/Illumina/SMNCopyNumberCaller "
    "data/tools/smncopynumbercaller/v1.1.2\n"
    "  uv venv --python 3.13 data/tools/smncopynumbercaller/venv\n"
    "  uv pip install --python data/tools/smncopynumbercaller/venv/bin/python numpy scipy statsmodels pysam\n"
    f"or point {ENV_TOOL} at smn_caller.py (and {ENV_PYTHON} at a Python that imports numpy, scipy, "
    "statsmodels and pysam). Licence: v1.1.2 is Apache-2.0; the main branch has been PolyForm Strict 1.0.0 "
    "(noncommercial use, no redistribution) since December 2022."
)

STATUSES = {
    "called": "SMN1 copy number given, and the tool and the alignment show no quality problem",
    "low_confidence": "SMN1 copy number given, but the tool flags it or the coverage is uneven or shallow",
    "no_call": "no SMN1 copy number: unsettled, never to be read as two copies or as not a carrier",
}
# The tool's own filter values (caller/call_smn12.py).
INFO_MEANING = {
    "PASS:Majority": "at least 5 of the 8 sites agree on the SMN1 copy number",
    "PASS:AgreeWithSum": "the sum over the 8 sites agrees with the most common site call",
    "Ambiguous": "fewer than 5 of the 8 sites agree on the SMN1 copy number",
    "SpliceDisagree": "the sites around c.840 (the base that tells SMN1 from SMN2) disagree with the others: "
                      "a gene conversion or a hybrid SMN1/SMN2 copy the tool does not resolve",
    "FLCNnoCall": "the number of full-length SMN copies (exons 7-8) could not be called from depth",
}  # fmt: skip
FLAGS = {
    "read_check_failed": "the alignment fails a read check (no_call): see `reasons`",
    "full_length_not_called": "the full-length copy number could not be called; the tool still found no SMN1 "
                              "at the c.840 site, so SMN1 is 0 and SMN2 only a range",
    "filter_not_pass": "the tool's filter is not PASS",
    "c840_disagrees": "the tool could not decide carrier or SMA status at the c.840 site",
    "uneven_coverage": f"coverage MAD above {MAX_MAD}",
    "low_depth": f"median depth below {MIN_DEPTH:g}x",
    "smn2_d78_unknown": "the total SMN copy number could not be called, so the SMN2Δ7-8 count is unknown",
}  # fmt: skip
MARKER_NOTE = (
    "g.27134T>G (rs143838139) often sits on chromosomes with two SMN1 copies (2+0) in Ashkenazi Jewish and "
    "African-ancestry people, but it is rare in East Asians: none of 585 1000 Genomes East Asians carry it "
    "(DRAGEN 4.2.7 calls), 1 in 1,540 US East Asians had it with two SMN1 copies (Westemeyer 2020, PMID "
    "32366966), and none of 10 Chinese "
    "2+0 carriers did (Cao 2021, PMID 33724218). For Asians with two SMN1 copies a negative result barely moves "
    "the remaining carrier chance (about 1 in 767 to 1 in 779; a positive one, about 1 in 57: Chen 2020, "
    "Table S8, East and South Asians pooled, small numbers). It is reported as read and never changes the status."
)


# --- finding and running the tool -------------------------------------------------------------


def _script_in(path: Path) -> Path | None:
    script = path / SCRIPT if path.is_dir() else path
    return script if script.is_file() and script.name == SCRIPT else None


def _version_key(name: str) -> tuple:
    return tuple(int(x) if x.isdigit() else -1 for x in re.split(r"[.\-_]", name.lstrip("v")))


def find_script() -> Path:
    """smn_caller.py: $GENOMEMO_SMNCOPYNUMBERCALLER (the script or its folder), the newest checkout under
    data/tools/smncopynumbercaller/, or smn_caller.py on PATH."""
    env = os.environ.get(ENV_TOOL)
    if env:
        script = _script_in(Path(env))
        if script is None:
            raise RuntimeError(f"{ENV_TOOL} points at {env}, which holds no {SCRIPT}.\n{TOOL_HINT}")
        return script.resolve()
    checkouts = sorted(TOOLS.glob(f"*/{SCRIPT}"), key=lambda p: _version_key(p.parent.name), reverse=True)
    if checkouts:
        return checkouts[0].resolve()
    found = shutil.which(SCRIPT)
    if found:
        return Path(found).resolve()
    raise RuntimeError(TOOL_HINT)


def find_python(script: Path) -> Path:
    """The Python that runs the tool: $GENOMEMO_SMNCOPYNUMBERCALLER_PYTHON, a venv in or beside the
    checkout, or python3 on PATH."""
    env = os.environ.get(ENV_PYTHON)
    candidates = [Path(env)] if env else []
    candidates += [script.parent / "venv" / "bin" / "python", script.parent.parent / "venv" / "bin" / "python"]
    for cand in candidates:
        if cand.is_file():
            return cand
    if env:
        raise RuntimeError(f"{ENV_PYTHON} points at {env}, which does not exist.\n{TOOL_HINT}")
    found = shutil.which("python3")
    if not found:
        raise RuntimeError(TOOL_HINT)
    return Path(found)


def check_python(python: Path) -> None:
    proc = subprocess.run([str(python), "-I", "-c", "import numpy, scipy, statsmodels, pysam"],
                          capture_output=True, text=True, check=False)  # fmt: skip
    if proc.returncode != 0:
        raise RuntimeError(f"{python} cannot import the tool's dependencies "
                           f"({proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else 'unknown error'}).\n"
                           f"{TOOL_HINT}")  # fmt: skip


def find_tool() -> tuple[Path, Path]:
    """(python, smn_caller.py), or RuntimeError with the install commands."""
    script = find_script()
    return find_python(script), script


def tool_version(script: Path) -> str:
    """The release, from the checkout's git tag or its folder name (v1.1.2, SMNCopyNumberCaller-1.1.2)."""
    folder = script.parent
    if (folder / ".git").exists():
        proc = subprocess.run(["git", "-C", str(folder), "describe", "--tags", "--exact-match"],
                              capture_output=True, text=True, check=False)  # fmt: skip
        tag = proc.stdout.strip()
        if proc.returncode == 0 and re.fullmatch(r"v?\d+(\.\d+)+", tag):
            return tag.lstrip("v")
    m = re.search(r"(\d+\.\d+(?:\.\d+)?)$", folder.name)
    return m.group(1) if m else "unknown"


def tool_licence(script: Path) -> str:
    """The licence named by the installed copy's LICENSE file (the release's terms, not the repository's)."""
    for name in ("LICENSE.txt", "LICENSE", "LICENSE.md"):
        path = script.parent / name
        if path.is_file():
            head = path.read_text(errors="replace")[:2000]
            if "PolyForm Strict" in head:
                return "PolyForm Strict 1.0.0"
            if "Apache License" in head and "Version 2.0" in head:
                return "Apache-2.0"
            return f"see {name}"
    return "unknown (no LICENSE file beside the tool)"


def _local_env() -> dict[str, str]:
    """htslib finds a contig missing from this project's FASTA only in a local cache, never online. The tool
    reads chr5 and the autosomes, which the FASTA has."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    env = {**os.environ, "REF_PATH": local, "REF_CACHE": local}
    env.pop("VIRTUAL_ENV", None)
    return env


def run_tool(reads: Path, out_dir: Path, prefix: str, python: Path, script: Path) -> Path:
    """The tool on one CRAM/BAM; returns its JSON. Its log stays beside it under data/."""
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = out_dir / "manifest.txt"
    manifest.write_text(f"{reads.resolve()}\n")
    # -E -s: no PYTHON* variables, no user site. Not -I: the tool imports its modules from its own folder.
    cmd = [str(python), "-E", "-s", str(script), "--manifest", manifest.name, "--genome", "38",
           "--prefix", prefix, "--outDir", ".", "--threads", "1", "--reference", str(REF_FASTA.resolve())]  # fmt: skip
    log = out_dir / "smn_caller.log"
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=out_dir, env=_local_env(), check=False)
    result = out_dir / f"{prefix}.json"
    if proc.returncode != 0 or not result.exists():
        raise RuntimeError(f"{TOOL} failed (exit {proc.returncode}); see {log}:\n" + log.read_text()[-2000:])
    return result


# --- checking the alignment -------------------------------------------------------------------


def _count(reads: Path, regions: list[tuple[str, int, int]], *extra: str) -> int:
    """Primary alignments (no secondary or supplementary) overlapping the regions, each read once."""
    cmd = ["samtools", "view", "-c", "-F", "0x900", *extra, "-T", str(REF_FASTA), str(reads),
           *(f"{c}:{s}-{e}" for c, s, e in regions)]  # fmt: skip
    proc = subprocess.run(cmd, capture_output=True, text=True, env=_local_env(), check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"samtools could not count reads in {reads.name}: {proc.stderr.strip()[-500:]}")
    return int(proc.stdout.strip().splitlines()[-1])


def read_checks(reads: Path, header: dict[str, tuple[int, str]]) -> dict[str, Any]:
    """Reads in the tool's four counting regions, the share with mapping quality 0, and the reads on the ALT
    copy of the same regions when the file has that contig. Counting needs no ALT sequence."""
    n = _count(reads, SMN_REGIONS)
    unique = _count(reads, SMN_REGIONS, "-q", "1") if n else 0
    alt_name, alt_len = ALT_CONTIG
    has_alt = alt_name in header and header[alt_name][0] == alt_len
    alt = _count(reads, ALT_REGIONS) if has_alt else None
    return {"smn_reads": n, "mapq0_share": round((n - unique) / n, 4) if n else None,
            "alt_contig": has_alt, "alt_reads": alt,
            "alt_share": round(alt / (n + alt), 5) if alt is not None and (n + alt) else None}  # fmt: skip


def check_problems(checks: dict[str, Any]) -> list[str]:
    """Why the alignment cannot give unbiased copy numbers (empty when it can). See READ CHECKS."""
    problems = []
    if not checks.get("smn_reads"):
        problems.append("there are no reads in SMN1 or SMN2")
        return problems
    share = checks.get("mapq0_share")
    if share is not None and share < MIN_MAPQ0_SHARE:
        problems.append(f"only {share:.0%} of the reads in SMN1/SMN2 have mapping quality 0 (complete "
                        f"alignments had 81-88%; the minimum is {MIN_MAPQ0_SHARE:.0%}): reads that fit both "
                        "genes seem to have been removed, so every copy number would come out too low")  # fmt: skip
    alt = checks.get("alt_share")
    if alt is not None and alt > MAX_ALT_SHARE:
        problems.append(f"{alt:.1%} of the SMN reads lie on the ALT contig {ALT_CONTIG[0]} (at most "
                        f"{MAX_ALT_SHARE:.0%} allowed): the aligner split them between chr5 and the second copy "
                        "of the genes in the reference, and the tool counts chr5 only")  # fmt: skip
    return problems


# --- reading the tool's output ----------------------------------------------------------------


def _int(v: Any) -> int | None:
    if isinstance(v, bool):
        return None
    if isinstance(v, int):
        return v
    if isinstance(v, float) and v.is_integer():
        return int(v)
    return None


def _num(v: Any) -> float | None:
    return float(v) if isinstance(v, int | float) and not isinstance(v, bool) else None


def _bool(v: Any) -> bool | None:
    return v if isinstance(v, bool) else None


def _ints(v: Any) -> list[int]:
    return [int(x) for x in v] if isinstance(v, list) and all(_int(x) is not None for x in v) else []


def parse_output(data: dict[str, Any]) -> dict[str, Any]:
    """The tool's JSON (one sample, keyed by the file's base name) -> its fields, renamed."""
    if len(data) != 1:
        raise ValueError(f"expected one sample in the {TOOL} output, found {len(data)}")
    (call,) = data.values()
    smn2 = call.get("SMN2")
    ref, alt = _ints(call.get("g27134TG_REF_count")), _ints(call.get("g27134TG_ALT_count"))
    return {
        "smn1": _int(call.get("SMN1")),
        "smn2": _int(smn2),
        "smn2_range": smn2 if isinstance(smn2, str) and smn2 not in ("", "None") else None,
        "smn2_d78": _int(call.get("SMN2delta78")),
        "is_carrier": _bool(call.get("isCarrier")),
        "is_sma": _bool(call.get("isSMA")),
        "info": call.get("Info") if call.get("Info") not in (None, "None", "") else None,
        "coverage_mad": _num(call.get("Coverage_MAD")),
        "median_depth": _num(call.get("Median_depth")),
        "total_cn_raw": _num(call.get("Total_CN_raw")),
        "full_length_cn_raw": _num(call.get("Full_length_CN_raw")),
        "smn1_cn_raw": [float(x) for x in call.get("SMN1_CN_raw") or [] if _num(x) is not None],
        "smn1_reads": _ints(call.get("SMN1_read_support")),
        "smn2_reads": _ints(call.get("SMN2_read_support")),
        "g27134tg_copies": _int(call.get("g27134TG_CN")),
        "g27134tg_raw": _num(call.get("g27134TG_raw")),
        "g27134tg_reads": [ref[0], alt[0]] if ref and alt else [],
    }


def classify(p: dict[str, Any], problems: list[str] | None = None) -> tuple[str, list[str], list[str]]:
    """(status, reasons, flags) from the parsed output and the read-check problems. See the module rules."""
    flags: list[str] = []
    if p.get("smn2_d78") is None:
        flags.append("smn2_d78_unknown")
    if problems:
        return "no_call", list(problems), [*flags, "read_check_failed"]
    info = p.get("info")
    if p.get("smn1") is None:
        why = INFO_MEANING.get(info or "", f"the tool gave no SMN1 copy number (filter {info})")
        return "no_call", [why], flags
    reasons: list[str] = []
    if not (info or "").startswith("PASS"):
        reasons.append(INFO_MEANING.get(info or "", f"the tool's filter is {info}"))
        flags.append("full_length_not_called" if info == "FLCNnoCall" else "filter_not_pass")
    if p.get("smn2") is None:
        rng = f" (the tool gives {p['smn2_range']})" if p.get("smn2_range") else ""
        reasons.append(f"the SMN2 copy number is not a single number{rng}")
    if p.get("is_carrier") is None or p.get("is_sma") is None:
        reasons.append("the tool could not decide carrier or SMA status at the c.840 site: the reads there "
                       "do not fit the copy number from the other sites")  # fmt: skip
        flags.append("c840_disagrees")
    mad, depth = p.get("coverage_mad"), p.get("median_depth")
    if mad is not None and mad > MAX_MAD:
        reasons.append(f"coverage is uneven (MAD {mad} > {MAX_MAD})")
        flags.append("uneven_coverage")
    if depth is not None and depth < MIN_DEPTH:
        reasons.append(f"median depth {depth:g} is below {MIN_DEPTH:g}x, the depth the tool was built for")
        flags.append("low_depth")
    return ("low_confidence" if reasons else "called"), reasons, flags


# --- the row ----------------------------------------------------------------------------------

SCHEMA = [
    ("status", "VARCHAR"), ("reasons", "VARCHAR[]"), ("flags", "VARCHAR[]"),
    ("smn1_copies", "INTEGER"), ("smn2_copies", "INTEGER"), ("smn2_d78_copies", "INTEGER"),
    ("tool_carrier", "BOOLEAN"), ("tool_sma", "BOOLEAN"), ("tool_filter", "VARCHAR"),
    ("coverage_mad", "DOUBLE"), ("median_depth", "DOUBLE"), ("total_cn_raw", "DOUBLE"),
    ("full_length_cn_raw", "DOUBLE"), ("smn1_cn_raw", "DOUBLE[]"), ("smn1_reads", "INTEGER[]"),
    ("smn2_reads", "INTEGER[]"), ("c840_reads", "INTEGER[]"),
    ("g27134tg_copies", "INTEGER"), ("g27134tg_raw", "DOUBLE"), ("g27134tg_reads", "INTEGER[]"),
    ("smn_reads", "INTEGER"), ("mapq0_share", "DOUBLE"), ("alt_reads", "INTEGER"), ("alt_share", "DOUBLE"),
    ("tool", "VARCHAR"), ("tool_version", "VARCHAR"),
]  # fmt: skip


def build_row(parsed: dict[str, Any], checks: dict[str, Any], version: str) -> dict[str, Any]:
    """One `smn` row. Copy numbers and the tool's carrier verdict only when there is an SMN1 copy number."""
    status, reasons, flags = classify(parsed, check_problems(checks))
    has_call = status != "no_call"
    i = C840_SITE - 1
    s1, s2 = parsed.get("smn1_reads") or [], parsed.get("smn2_reads") or []
    return {
        "status": status, "reasons": reasons, "flags": flags,
        "smn1_copies": parsed.get("smn1") if has_call else None,
        "smn2_copies": parsed.get("smn2") if has_call else None,
        "smn2_d78_copies": parsed.get("smn2_d78") if has_call else None,
        "tool_carrier": parsed.get("is_carrier") if has_call else None,
        "tool_sma": parsed.get("is_sma") if has_call else None,
        "tool_filter": parsed.get("info"),
        **{k: parsed.get(k) for k in ("coverage_mad", "median_depth", "total_cn_raw", "full_length_cn_raw",
                                      "smn1_cn_raw", "smn1_reads", "smn2_reads", "g27134tg_raw",
                                      "g27134tg_reads")},
        "c840_reads": [s1[i], s2[i]] if len(s1) > i and len(s2) > i else [],
        "g27134tg_copies": parsed.get("g27134tg_copies") if has_call else None,
        **{k: checks.get(k) for k in ("smn_reads", "mapq0_share", "alt_reads", "alt_share")},
        "tool": TOOL, "tool_version": version,
    }  # fmt: skip


def write_table(sample_id: str, row: dict[str, Any]) -> Path:
    import duckdb

    out_dir = LAKE / TABLE / f"sample={sample_id}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [row[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return out


# --- the command ------------------------------------------------------------------------------


def call_reads(reads: Path, out_dir: Path, prefix: str) -> dict[str, Any]:
    """SMN copy numbers from one CRAM/BAM on this project's GRCh38. Writes the tool's raw output to `out_dir`
    and returns {"row", "checks", "tool_version", "licence", "seconds"}. Writes nothing to the lake, so it
    serves validation runs on files outside the sample registry too."""
    from .callable import alignment_header, check_reference, reference_checksums

    if not reads.exists():
        raise FileNotFoundError(reads)
    python, script = find_tool()
    check_python(python)
    version, licence = tool_version(script), tool_licence(script)
    t0 = time.time()
    header = alignment_header(reads)
    chroms = check_reference(header, reference_checksums())
    if "chr5" not in chroms:
        raise RuntimeError("The alignment file has no chr5, where SMN1 and SMN2 lie.")
    if out_dir.exists():
        shutil.rmtree(out_dir)
    raw = run_tool(reads, out_dir, prefix, python, script)
    parsed = parse_output(json.loads(raw.read_text()))
    checks = read_checks(reads, header)
    row = build_row(parsed, checks, version)
    return {"row": row, "checks": checks, "tool_version": version, "licence": licence,
            "seconds": round(time.time() - t0)}  # fmt: skip


def build_smn(sample: Sample) -> dict[str, Any]:
    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: there are no reads to count SMN copies from.")
    out_dir = RESULTS / sample.id
    result = call_reads(sample.cram, out_dir, sample.id)
    row = result["row"]
    write_table(sample.id, row)
    summary = {"sample": sample.id, **{k: row[k] for k in (
        "status", "reasons", "flags", "smn1_copies", "smn2_copies", "smn2_d78_copies", "tool_carrier", "tool_sma",
        "tool_filter", "coverage_mad", "median_depth", "g27134tg_copies", "smn_reads", "mapq0_share", "alt_share",
        "tool", "tool_version")}, "licence": result["licence"], "seconds": result["seconds"]}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"smn_{sample.id}", TABLE, version=f"{TOOL} {result['tool_version']}", source=sample.cram, url=TOOL_URL,
        n_rows=1,
        details={"tool": TOOL, "tool_version": result["tool_version"], "licence": result["licence"],
                 "rules": {"max_mad": MAX_MAD, "min_depth": MIN_DEPTH, "min_mapq0_share": MIN_MAPQ0_SHARE,
                           "max_alt_share": MAX_ALT_SHARE},
                 "status": row["status"], "results_dir": str(out_dir), "seconds": result["seconds"]},
    )  # fmt: skip
    return summary
