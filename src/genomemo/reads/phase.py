"""Read-backed phasing: which heterozygous variants of one person sit on the same chromosome.
-> tables `phase` (one row per phased allele) and `phase_summary` (one row per sample).

A VCF says that a person carries two heterozygous variants; it rarely says whether they are on the same
copy of the chromosome (cis) or one on each (trans). The reads can tell, for variants close enough that a
read pair, or a chain of read pairs through other heterozygous sites, covers both. WhatsHap (Martin et al.,
"WhatsHap: fast and accurate read-based phasing", bioRxiv 085050, doi:10.1101/085050; MIT) does exactly this
and is run here as a separate program, one chromosome at a time.

What is run
  Per chromosome with two copies (chr1..chr22, and chrX of a registered woman):
    bcftools view -r <chrom> -e 'GT="hap"'      the sample's own VCF, haploid records left out (WhatsHap
                                                refuses a file that mixes ploidies)
    whatshap phase --reference <GRCh38> --ignore-read-groups
                                                reads are re-aligned to both alleles of each variant; every
                                                heterozygous record is phased, SNVs and indels, whatever its
                                                FILTER (a filtered call keeps its flag in `calls`)
    bcftools norm -m -any -f <GRCh38>           the same normalisation as `calls`, so rows join on
                                                (chrom, pos, ref, alt)
  Phasing that the VCF already carries is ignored by WhatsHap; `phase` holds only what the reads support.

Tables
  phase          sample, chrom, pos, ref, alt, hap (0 | 1: which of the two copies carries this ALT), ps (the
                 phase set: two alleles are comparable only when chrom and ps are equal), gt (as written)
  phase_summary  status ok | partial (a chromosome failed or was left out: reasons[]) | failed; chromosomes[] that were
                 phased; counts (heterozygous alleles offered, phased, phase sets); block_n50 (half of the
                 phased alleles lie in a set spanning at least this many bases); tool, tool_version, seconds

Reading it (module `genomemo.phasing`)
  Same hap in one set = cis, different hap = trans, anything else = unknown. Unknown is the usual answer
  for variants more than about a kilobase apart: short reads do not reach, and nothing is assumed.
  The VCF's own phased genotypes (`calls.gt`, `calls.ps`) are a second source and stay in use: where they
  cover two alleles they answer, unless this table phases the same alleles the other way round (then
  nothing is said). This table alone is relied on only for SNVs less than 500 bases apart
  (`phasing.STRONG_REACH`); for a pair with an insertion or deletion, or further apart, it is a hint that the
  screen, the leads and the traits show as a remark and never act on. Why: the validation below.

Validation (2026-12-08; scripts and tables in data/results/phase_validation/, aggregate numbers only here)
  One public trio, DRAGEN 4.2.7 VCFs and the child's 30x CRAM, the 22 autosomes. Truth: a heterozygous allele
  of the child for which exactly one parent is homozygous (PASS) came from that parent, so two such alleles
  are on the same copy exactly when they came from the same parent. Every pair of such alleles within one
  phase set, up to 5,000 bases apart, child's calls PASS with GQ >= 20:
    two SNVs                less than 500 bases apart     768,800 pairs    1,422 wrong   0.18%
                            500 to 999                     540,458 pairs    4,903 wrong   0.91%
                            1,000 to 4,999               1,482,193 pairs   34,602 wrong   2.3%
    an SNV and an indel     less than 500                  232,788 pairs    6,173 wrong   2.7%
                            500 to 4,999                   526,745 pairs   25,319 wrong   4.8%
    two indels              less than 500                   27,693 pairs    2,083 wrong   7.5%
                            500 to 4,999                    39,560 pairs    3,256 wrong   8.2%
  In steps of 100 bases the SNV pairs stay between 0.12% and 0.32% up to 499 bases, are at 0.6% from 500 to
  599 and 0.8% from 600 to 699, and between 1.0% and 2.6% beyond: the reliance stops at 500. A parent's wrong
  genotype counts as an error here, so the true rates are somewhat lower; the 0.18% bounds how much.
  The VCF's own phase (DRAGEN), same truth, neighbouring pairs: 49,247 pairs, 3 wrong (14,360 of them with an
  indel, which hold all 3). It covers 10.8% of the child's confident heterozygous alleles, this table 82.8%.
  Both sources on the same neighbouring pairs: 97,309 SNV pairs, 262 differ (0.27%); 46,531 pairs with an
  indel, 2,916 differ (6.3%). Where the truth was known for a differing pair (460 pairs), the VCF was right
  in 458.
  Reach, as the share of neighbouring heterozygous alleles that share a phase set: this table 99.7% below
  50 bases, 99.8% at 50 to 149, 98.9% at 150 to 499, 27% at 500 to 999, 0.2% at 1,000 to 4,999; the VCF's own
  phase 39% below 50 bases and 0.2% or less beyond.
  On chromosome 22, leaving the calls that failed their filter out of WhatsHap's input changed nothing (96
  against 100 wrong among 6,485 neighbouring pairs), so every heterozygous record is offered.

Limits
  * One trio, one caller (DRAGEN), one aligner; no long-read truth.
  * The VCF's own phase was checked for DRAGEN only. Another caller's phased genotypes are taken at their
    word.
  * Two variants of one gene are usually kilobases apart: for most pairs the answer stays unknown, and
    telling them apart takes the parents or long reads.
  * chrX of a man, chrY and chrM have one copy (or many) and are not phased. PharmCAT is not given the phase.

Cost (measured, a 30x genome on an 8-core machine with 8 GB that was doing other work as well): the 22
autosomes, 2.83 million heterozygous alleles of which 77% were phased, took 60 minutes with three chromosomes
at a time; the chromosomes' own times add up to 177 minutes (chromosome 1 16 minutes, chromosome 22 2). One
WhatsHap process peaked at 1.9 GB on the largest chromosomes, the three together at 3.0 GB.
`GENOMEMO_PHASE_JOBS` sets how many run at once; the default is one per 2 GiB of RAM after 2 GiB are left to
the rest of the machine, and no more than the cores.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from .. import db, staging
from ..config import CHROMS, DATA, LAKE, REF_FASTA, Sample
from ..vcftools import (
    chr_rename_map,
    first_contig,
    header_samples,
    require,
    run_pipeline,
    vcf_header,
)
from .callable import alignment_header, check_reference, reference_checksums

TABLE = "phase"
SUMMARY = "phase_summary"
RESULTS = DATA / "results" / "phase"
TOOL = "WhatsHap"
TOOL_URL = "https://github.com/whatshap/whatshap"
TOOL_LICENCE = "MIT"
TOOLS = DATA / "tools" / "whatshap"
ENV_TOOL = "GENOMEMO_WHATSHAP"
ENV_JOBS = "GENOMEMO_PHASE_JOBS"
MIN_VERSION = (2, 0)  # indels are phased by default from 2.0
TESTED_VERSION = "2.8"
AUTOSOMES = CHROMS[:22]

TOOL_HINT = (
    "WhatsHap was not found. Install it into its own environment, for example:\n"
    f"  uv venv --python 3.13 {TOOLS / 'venv'}\n"
    f"  uv pip install --python {TOOLS / 'venv' / 'bin' / 'python'} whatshap=={TESTED_VERSION}\n"
    f"or point {ENV_TOOL} at the `whatshap` program. (On macOS it is compiled from source: a C++ compiler is needed.)"
)


class ToolMissing(RuntimeError):
    pass


def find_tool() -> Path:
    """`whatshap`: GENOMEMO_WHATSHAP, then data/tools/whatshap/venv, then PATH."""
    given = os.environ.get(ENV_TOOL)
    if given:
        p = Path(given).expanduser()
        if not p.exists():
            raise ToolMissing(f"{ENV_TOOL} points to {p}, which does not exist.")
        return p
    local = TOOLS / "venv" / "bin" / "whatshap"
    if local.exists():
        return local
    found = shutil.which("whatshap")
    if found:
        return Path(found)
    raise ToolMissing(TOOL_HINT)


def tool_version(tool: Path) -> str:
    proc = subprocess.run([str(tool), "--version"], capture_output=True, text=True, check=False)
    version = (proc.stdout or proc.stderr).strip().splitlines()[-1].strip() if (proc.stdout or proc.stderr).strip() else ""
    if proc.returncode != 0 or not version:
        raise ToolMissing(f"{tool} --version failed: {(proc.stderr or proc.stdout)[-300:]}")
    return version


def version_ok(version: str) -> bool:
    parts = []
    for piece in version.split(".")[:2]:
        digits = "".join(ch for ch in piece if ch.isdigit())
        parts.append(int(digits) if digits else 0)
    return tuple(parts) >= MIN_VERSION


def jobs() -> int:
    """How many chromosomes are phased at once: GENOMEMO_PHASE_JOBS, else one per 2 GiB of RAM after 2 GiB
    are left to the rest of the machine, and no more than the cores (a large chromosome peaks near 2 GB)."""
    given = os.environ.get(ENV_JOBS)
    if given:
        return max(1, int(given))
    try:
        ram_gib = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30
    except (ValueError, OSError):
        ram_gib = 8
    return max(1, min(os.cpu_count() or 2, int((ram_gib - 2) // 2)))


def chromosomes_for(sex: str | None, present: list[str]) -> list[str]:
    """The chromosomes with two copies that the reads cover: the autosomes, and chrX of a woman."""
    wanted = [*AUTOSOMES, *(["chrX"] if sex == "female" else [])]
    return [c for c in wanted if c in present]


# --- one chromosome ---------------------------------------------------------------------------


def _input_stages(vcf: Path, chrom: str) -> list[list[str]]:
    """The sample's records on one chromosome, haploid genotypes left out, as compressed VCF on stdout."""
    contig = first_contig(vcf)
    indexed = any(Path(str(vcf) + ext).exists() for ext in (".tbi", ".csi"))
    if contig is not None and not contig.startswith("chr"):
        return [["bcftools", "annotate", "--rename-chrs", str(chr_rename_map()), "-Ou", str(vcf)],
                ["bcftools", "view", "-t", chrom, "-e", 'GT="hap"', "-Oz", "-"]]  # fmt: skip
    region = ["-r", chrom] if indexed else ["-t", chrom]
    return [["bcftools", "view", *region, "-e", 'GT="hap"', "-Oz", str(vcf)]]


QUERY = "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT\\t%PS]\\n"


def phase_chromosome(tool: Path, vcf: Path, reads: Path, chrom: str, work: Path) -> dict[str, Any]:
    """Phase one chromosome; leaves `<chrom>.tsv` (chrom, pos, ref, alt, gt, ps of every record after
    normalisation) in `work`. Returns {chrom, ok, seconds, error}."""
    t0 = time.time()
    vin, vout, tsv = work / f"{chrom}.in.vcf.gz", work / f"{chrom}.phased.vcf.gz", work / f"{chrom}.tsv"
    try:
        run_pipeline(_input_stages(vcf, chrom), vin, work / f"{chrom}.in.log")
        subprocess.run(["bcftools", "index", "-f", "-t", str(vin)], check=True, capture_output=True)
        with open(work / f"{chrom}.whatshap.log", "w") as log:
            proc = subprocess.run(
                [str(tool), "phase", "--reference", str(REF_FASTA), "--ignore-read-groups", "--chromosome", chrom,
                 "-o", str(vout), str(vin), str(reads)],
                stdout=log, stderr=subprocess.STDOUT, check=False,
            )  # fmt: skip
        if proc.returncode != 0:
            tail = (work / f"{chrom}.whatshap.log").read_text()[-600:]
            return {"chrom": chrom, "ok": False, "seconds": round(time.time() - t0, 1), "error": tail.strip()}
        run_pipeline(
            [["bcftools", "norm", "-f", str(REF_FASTA), "-m", "-any", "--multi-overlaps", ".", "-c", "w", "-Ou", str(vout)],
             ["bcftools", "query", "-f", QUERY, "-"]],
            tsv, work / f"{chrom}.norm.log",
        )  # fmt: skip
    except (RuntimeError, subprocess.CalledProcessError) as e:
        return {"chrom": chrom, "ok": False, "seconds": round(time.time() - t0, 1), "error": str(e)[-600:]}
    vin.unlink(missing_ok=True)
    Path(str(vin) + ".tbi").unlink(missing_ok=True)
    return {"chrom": chrom, "ok": True, "seconds": round(time.time() - t0, 1), "error": None}


# --- tables -----------------------------------------------------------------------------------

# One allele of a heterozygous, phased record after the split: exactly one of the two copies carries it.
PHASED_ROWS = """
    SELECT chrom, pos, ref, alt,
           CASE WHEN split_part(gt, '|', 1) = '1' THEN 0 ELSE 1 END::TINYINT AS hap, ps, gt
    FROM raw
    WHERE gt LIKE '%|%' AND ps IS NOT NULL AND alt IS NOT NULL AND alt <> '*' AND alt NOT LIKE '<%'
      AND ((split_part(gt, '|', 1) = '1') <> (split_part(gt, '|', 2) = '1'))
    QUALIFY row_number() OVER (PARTITION BY chrom, pos, ref, alt ORDER BY ps) = 1
"""
OFFERED = """
    SELECT count(*) FROM raw
    WHERE alt IS NOT NULL AND alt <> '*' AND alt NOT LIKE '<%' AND gt IS NOT NULL
      AND ((split_part(replace(gt, '|', '/'), '/', 1) = '1') <> (split_part(replace(gt, '|', '/'), '/', 2) = '1'))
"""
SUMMARY_SCHEMA = [
    ("sample", "VARCHAR"), ("status", "VARCHAR"), ("reasons", "VARCHAR[]"), ("chromosomes", "VARCHAR[]"),
    ("n_het", "BIGINT"), ("n_phased", "BIGINT"), ("n_sets", "BIGINT"), ("share_phased", "DOUBLE"),
    ("block_n50", "BIGINT"), ("median_set_alleles", "DOUBLE"), ("tool", "VARCHAR"), ("tool_version", "VARCHAR"),
    ("seconds", "DOUBLE"),
]  # fmt: skip


def block_n50(spans_and_sizes: list[tuple[int, int]]) -> int | None:
    """Half of the phased alleles lie in a phase set that spans at least this many bases.
    `spans_and_sizes`: (bases from first to last allele, number of alleles) per set."""
    total = sum(n for _, n in spans_and_sizes)
    if not total:
        return None
    seen = 0
    for span, n in sorted(spans_and_sizes, reverse=True):
        seen += n
        if seen * 2 >= total:
            return span
    return None


def write_tables(sample_id: str, tsvs: list[Path], row: dict[str, Any]) -> dict[str, Any]:
    """Write `phase` from the per-chromosome files and `phase_summary` from `row` plus the counts."""
    con = db.scratch()
    out_dir = staging.stage(LAKE / TABLE / f"sample={sample_id}")  # stays empty when nothing was phased
    counts: dict[str, Any] = {"n_het": 0, "n_phased": 0, "n_sets": 0, "share_phased": None, "block_n50": None,
                              "median_set_alleles": None}  # fmt: skip
    if tsvs:
        files = "[" + ", ".join(f"'{t}'" for t in tsvs) + "]"
        con.execute(
            f"""CREATE TEMP TABLE raw AS SELECT * FROM read_csv({files}, delim='\t', header=false, quote='', escape='',
                  nullstr='.', auto_detect=false,
                  columns={{'chrom':'VARCHAR','pos':'INTEGER','ref':'VARCHAR','alt':'VARCHAR','gt':'VARCHAR','ps':'BIGINT'}})"""
        )
        con.execute(f"CREATE TEMP TABLE phased AS {PHASED_ROWS}")
        con.execute(
            f"""COPY (SELECT * FROM phased ORDER BY chrom, pos, ref, alt) TO '{out_dir / "phase.parquet"}'
                (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)"""
        )
        counts["n_het"] = con.execute(OFFERED).fetchone()[0]
        counts["n_phased"] = con.execute("SELECT count(*) FROM phased").fetchone()[0]
        sets = con.execute("SELECT max(pos) - min(pos) + 1, count(*) FROM phased GROUP BY chrom, ps").fetchall()
        counts["n_sets"] = len(sets)
        counts["block_n50"] = block_n50(sets)
        counts["median_set_alleles"] = con.execute(
            "SELECT median(n) FROM (SELECT count(*) n FROM phased GROUP BY chrom, ps)"
        ).fetchone()[0]
        counts["share_phased"] = round(counts["n_phased"] / counts["n_het"], 4) if counts["n_het"] else None
    full = {**row, **counts, "sample": sample_id}
    sdir = staging.stage(LAKE / SUMMARY / f"sample={sample_id}")
    con.execute(f"CREATE TEMP TABLE s ({', '.join(f'{c} {t}' for c, t in SUMMARY_SCHEMA)})")
    con.execute(f"INSERT INTO s VALUES ({', '.join('?' for _ in SUMMARY_SCHEMA)})", [full[c] for c, _ in SUMMARY_SCHEMA])
    con.execute(f"COPY s TO '{sdir / (SUMMARY + '.parquet')}' (FORMAT parquet, COMPRESSION zstd)")
    staging.publish(out_dir)
    staging.publish(sdir)  # last: a row here says the step ran
    con.close()
    return full


# --- the command ------------------------------------------------------------------------------


def build_phase(sample: Sample, *, only: list[str] | None = None) -> dict[str, Any]:
    """Phase one sample from its reads. `only` restricts the chromosomes (for a trial run)."""
    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: phasing needs the reads.")
    for t in ("bcftools", "samtools"):
        require(t)
    tool = find_tool()
    version = tool_version(tool)
    if not version_ok(version):
        raise ToolMissing(f"WhatsHap {version} is older than {'.'.join(map(str, MIN_VERSION))}: indels would not be phased.")
    if len(header_samples(vcf_header(sample.vcf))) != 1:
        raise ValueError("Phasing expects a single-sample VCF.")
    present = check_reference(alignment_header(sample.cram), reference_checksums())
    wanted = chromosomes_for(sample.sex, present)
    chroms = [c for c in wanted if c in only] if only else wanted
    left_out = [c for c in wanted if c not in chroms]
    if not chroms:
        raise ValueError("None of the chromosomes to phase is in the alignment file.")

    work = RESULTS / sample.id
    work.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=jobs()) as pool:  # the work is in subprocesses
        done = list(pool.map(lambda c: phase_chromosome(tool, sample.vcf, sample.cram, c, work), chroms))
    good = [d["chrom"] for d in done if d["ok"]]
    reasons = [f"{d['chrom']}: {d['error'].splitlines()[-1][:200] if d['error'] else 'failed'}" for d in done if not d["ok"]]
    if left_out:  # a trial run on some chromosomes is not the whole answer: the summary must not read "ok"
        reasons.append(f"not run on {len(left_out)} of {len(wanted)} chromosomes (only {', '.join(chroms)} asked for)")
    status = "ok" if len(good) == len(wanted) else "partial" if good else "failed"
    seconds = round(time.time() - t0, 1)
    row = write_tables(
        sample.id, [work / f"{c}.tsv" for c in good],
        {"status": status, "reasons": reasons, "chromosomes": good, "tool": TOOL, "tool_version": version, "seconds": seconds},
    )  # fmt: skip
    summary = {**row, "licence": TOOL_LICENCE, "per_chromosome": done}
    (work / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"phase_{sample.id}", TABLE, version=f"{TOOL} {version}", source=sample.cram, url=TOOL_URL,
        n_rows=row["n_phased"],
        details={"tool": TOOL, "tool_version": version, "licence": TOOL_LICENCE, "status": status,
                 "chromosomes": good, "results_dir": str(work), "seconds": seconds},
    )  # fmt: skip
    return summary
