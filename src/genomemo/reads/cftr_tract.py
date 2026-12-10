"""CFTR's intron 9 TG/T tract counted directly in the reads: the second route to the 5T alleles of the mild list.

The three CFTR entries of panels/mild_alleles.yaml (TG11-5T, TG12-5T, TG13-5T) differ from GRCh38 inside one repeat,
chr7:117,548,607-117,548,635, which GRCh38 holds as (TG)11 followed by seven Ts. A caller can write one sequence there
in several ways, and the list knows the spelling of one caller (DRAGEN 4.2.7; `mild.py`): another caller's spelling
matches nothing, and nothing is said. This step counts the repeat in the person's own reads instead, so that what
the screen reads does not depend on how a caller spells it. Table `cftr_tract`, one row per sample; the clinical
screen reads it beside the VCF route (`screen.py`, "mild alleles"; `findings.mild_evidence`).

Rule (chosen on the development half of the study and then run once on the test half, by the study's log; the
constants below; nothing here was tuned afterwards)
  Reads         fetched by region only (chr7:117,548,560-117,548,680, `samtools view` through the index), primary
                alignments only (not unmapped, secondary, QC-failed, duplicate or supplementary: flag & 0xF04 == 0),
                mapping quality 20 or more, placed on chr7. Never by sequence alone: see "paralogous copies" below.
  One read      counts when it holds the left anchor CTTTTATTTTTGA and the right anchor AACAGGGATTTG, each found
                exactly once with at most one mismatch (Hamming), the left before the right with 10 to 60 bases
                between. Those bases are (TG)n followed by (T)m: allele "TGn-Tm"; anything else is "other".
  One fragment  the reads of one name (QNAME) count once: when they agree, as that allele (or that "other"); when
                they disagree, the fragment is not used.
  Genotype      candidates: every well-formed allele seen in at least one fragment. Every unordered pair of
                candidates (a pair of one allele with itself included) is scored by the log10 likelihood of the
                well-formed fragments, each drawn from either allele with probability 1/2 and observed through
                this error model: the true allele with probability 1 - 0.005 - 0.01 - 0.03; one T more or fewer
                (same TG) 0.005 / 2; one TG more or fewer (same T) 0.01 / 2; anything else 0.03 / 50.
  called        the best pair beats the second best by 2.0 (log10) or more, and 8 or more well-formed fragments
                were used.
  no_call       (never a negative; `reasons`): fewer than 8 well-formed fragments (`few_fragments`); "other"
                fragments at least 4 and at least 25% of the spanning fragments (`unparsed_fragments`: an allele of
                another shape would otherwise vanish and leave a false homozygote); the best two pairs closer than
                2.0 (`close_alternative`); the reads are aligned to another reference (`reference_mismatch`) or the
                file has no chr7 (`no_chr7`). A no_call row keeps its counts and carries no alleles.

What the row says
  `alleles` the two alleles, sorted; `listed` those that are entries of the list (entry id by its TG and T count,
  read off the entry's own records applied to the reference: `entry_alleles`), with copies; `five_t_copies` the copies
  with exactly five Ts; `unlisted_short_t` true when a called allele has five Ts or fewer and is no entry of the list
  (stored, never interpreted: the list holds what an expert panel or a standard has read, and nothing is added from
  memory). `counts` every well-formed allele seen, with its fragments; `n_fragments` the well-formed fragments used,
  `n_other`, `n_conflict` (fragments whose reads disagree), `n_low_mapq` (reads over the tract below the mapping
  quality floor, not used); `lod` the margin of the best pair (NULL when only one allele was seen: no second pair),
  `second` the second-best pair.

What it cannot see (`not_assessed`, in every row)
  any CFTR variant outside this repeat (that is the VCF's); which copy of the gene carries an allele, and so the phase
  with any other CFTR variant; a tract longer than 60 bases between the anchors, or one with changed flanks (no read
  then counts); a true homozygote against one allele plus a copy the reads do not show (a long insertion or a
  deletion of the stretch on one chromosome gives the same counts).

Validation (2026-12-10; the study, its scripts and its per-person tables are under
data/results/cftr_tract_feasibility/, which is not in git; NOTES.md there is the log)
  Truth: the tract of 590 assembled haplotypes (HPRC release 2 and HGSVC3), all of the form (TG)n(T)m with exact
  flanks; 291 people with both haplotypes, 281 of them with public DRAGEN 4.2.7 30x files; split by a hash of the
  family id before any result was seen: 126 people for choosing the rule, 155 for testing it.
  * Test half, rule frozen first: called 152 of 155, no call 3. Both alleles equal to the assembly in 145 of the 152.
    Listed 5T: all 9 carriers called and their 5T found; no 5T given to any of the 143 non-carriers that were called.
  * The 7 that differ from the assembly are not settled: in each, the allele the assembly lacks is in 5 to 13 of 13
    to 22 fragments; exome reads of the same people (another library) show it too in 6 (9 to 39 of 21 to 69
    fragments) and are too few in 1 (6 fragments); in 2 of the 7 the difference is one T of the T run; none of the 7 is a child of
    a trio in the pedigree file, against 148 of the 281. A third technology was not available. One of them is the
    only person the assembly gives two 5T copies; the reads give one.
  * Both halves: called 277 of 281; 270 equal to the assembly; all 15 people with a listed 5T called and their 5T
    found (9 TG11-5T, 6 TG12-5T, 1 TG13-5T copies by the assembly); no 5T given to any of 262 called non-carriers.
  * A second, deliberately plain reader written separately (an allele is present from 20% of the fragments and 3 of
    them; no likelihood) gave the same pair in 275 of the 277 called people.
  * The VCF route on the same people (DRAGEN's records through `mild.match`): the same 5T result as the assembly in
    280 of 281, the one difference being that same person.
  * Second aligner (BWA-MEM, 50 people, all 15 carriers among them): the same result as on the DRAGEN alignment in
    all 50.
  * Depth, 30 people thinned five times each: no call in 16 of 150 runs at 20x and 54 of 150 at 15x, against 1 of
    30 at full depth (about 32x, a median of 20 fragments across the repeat).
  * Paralogous copies: GRCh38 holds three more copies of this stretch on chr20 (the dispersed copies of the exon),
    each with a short tract of its own (4 to 7 TG, 9 to 11 T; two with GG inside). In the 281 genomes 6 of 5,807
    reads over the tract had MAPQ below 20, and 36 of about 5,900 fragments placed on CFTR looked like such a copy;
    none has 5 Ts. That is why reads are taken by placement and MAPQ, never by sequence alone.
  * Not available: a laboratory-typed TG / T result for anyone, sequencing other than the 1000 Genomes 30x set,
    another caller's VCF, more than one TG13-5T copy.
  This module was checked against the study's own reader on the same 281 alignment slices: the same status and the
  same two alleles in every one of them (`tests/test_reads_cftr_tract.py` holds synthetic reads only).

Reading it (screen.py, report.py, carrier.py): two routes that agree are the same reads read twice, not two
independent tests, so nothing is worded as confirmed; a 5T reading stays 比较确定 at most whatever the route, and
two routes that differ are 无法判断. An inferred genotype, never a clinical result: a clinical laboratory test of the
tract confirms it.

Cost for a 30x genome: well under a second and a few MB (one region of 121 bases through the index).
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import time
from collections import Counter
from collections.abc import Iterable
from itertools import combinations_with_replacement
from pathlib import Path
from typing import Any

from .. import db, staging
from ..config import DATA, LAKE, REF_FASTA, Sample
from ..i18n import T

TABLE = "cftr_tract"
RESULTS = DATA / "results" / "cftr_tract"
METHOD = "genomemo cftr-tract"
METHOD_VERSION = "1"
GENE = "CFTR"

# --- the frozen rule (module docstring) ---------------------------------------------------------------------------
CHROM = "chr7"
WINDOW = (117_548_560, 117_548_680)  # reads are fetched over this stretch
TRACT = (117_548_607, 117_548_635)  # (TG)11 T7 on GRCh38
REF_TRACT = "TG" * 11 + "T" * 7
LEFT_ANCHOR = "CTTTTATTTTTGA"  # chr7:117,548,594-117,548,606
RIGHT_ANCHOR = "AACAGGGATTTG"  # chr7:117,548,636-117,548,647
MAX_MISMATCH = 1  # per anchor, Hamming
GAP = (10, 60)  # bases between the anchors
MIN_MAPQ = 20
EXCLUDE_FLAGS = 0xF04  # unmapped, secondary, QC-failed, duplicate, supplementary
ERROR = {"t1": 0.005, "tg1": 0.01, "other": 0.03}  # one T off, one TG off, anything else
OTHER_SPREAD = 50  # "anything else" is spread over this many possible observations
MIN_FRAGMENTS = 8
MIN_LOD = 2.0
CANDIDATE_MIN = 1  # fragments for an allele to be a candidate
OTHER_MIN = 4
OTHER_SHARE = 0.25
FLOOR = 1e-12  # the smallest probability a fragment is given

SHAPE = re.compile(r"^((?:TG)+)(T+)$")
ALLELE = re.compile(r"^TG(\d+)-T(\d+)$")
OTHER = "other"
CONFLICT = "conflict"
REF_ALLELE = "TG11-T7"

NO_CALL_WORDS = {  # `reasons` of a no_call row -> why, in plain words (report.py, `site_note`)
    "few_fragments": ("跨过这段重复、能数清楚的读段太少（少于 8 个片段），常见于这里测序深度偏低的样本",
                      ("too few reads span the repeat and can be counted (fewer than 8 fragments), which is common "
                       "where the sequencing depth is low")),
    "unparsed_fragments": ("跨过这段重复的读段里有不少不是“TG 重复接 T”的形状，可能有一种这个方法读不出的等位基因",
                           ("many reads across the repeat do not have the shape \"TG repeats followed by Ts\", so there "
                            "may be an allele this method cannot read")),
    "close_alternative": ("读段同样支持两种不同的组合，分不出是哪一种",
                          "the reads support two different pairs of alleles about equally, and it cannot be told which"),
    "reference_mismatch": ("这份读段文件比对的参考序列和本项目的 GRCh38 不一样",
                           "this reads file was aligned to another reference than the project's GRCh38"),
    "no_chr7": ("这份读段文件里没有 7 号染色体", "this reads file has no chromosome 7"),
}

NOT_ASSESSED = (
    "any CFTR variant outside this repeat: those are read from the VCF",
    ("which copy of the gene carries an allele, and so the phase with any other CFTR variant: the reads over the "
     "repeat reach no other variant of the gene"),
    ("a tract of more than 60 bases between the anchors, or one with changed flanking bases: no read then counts, "
     "and few counting reads give a no_call"),
    ("a true homozygote against one allele plus a copy the reads do not show (a long insertion or a deletion of the "
     "stretch on one chromosome gives the same counts)"),
)

SCHEMA = [
    ("status", "VARCHAR"), ("reasons", "VARCHAR[]"), ("alleles", "VARCHAR[]"),
    ("listed", "STRUCT(entry VARCHAR, allele VARCHAR, copies INTEGER)[]"), ("five_t_copies", "INTEGER"),
    ("unlisted_short_t", "BOOLEAN"), ("n_fragments", "INTEGER"), ("n_other", "INTEGER"), ("n_conflict", "INTEGER"),
    ("n_reads", "INTEGER"), ("n_low_mapq", "INTEGER"), ("counts", "STRUCT(allele VARCHAR, n INTEGER)[]"),
    ("lod", "DOUBLE"), ("second", "VARCHAR[]"), ("flags", "VARCHAR[]"), ("not_assessed", "VARCHAR[]"),
    ("panel_version", "VARCHAR"), ("aligner", "VARCHAR"), ("method", "VARCHAR"), ("method_version", "VARCHAR"),
]  # fmt: skip


# --- one read, one fragment ------------------------------------------------------------------------------------


def _hits(seq: str, anchor: str, start: int = 0) -> list[int]:
    """Every offset from `start` where `anchor` matches `seq` with at most MAX_MISMATCH mismatches."""
    n, out = len(anchor), []
    for i in range(start, len(seq) - n + 1):
        d = 0
        for a, b in zip(seq[i:i + n], anchor):
            if a != b:
                d += 1
                if d > MAX_MISMATCH:
                    break
        if d <= MAX_MISMATCH:
            out.append(i)
    return out


def parse_sequence(seq: str) -> str | None:
    """A read's sequence (forward strand, as SAM gives it) -> "TGn-Tm", "other:<the bases between>", or None when it
    does not hold both anchors once each, in order, 10 to 60 bases apart. Two "other" reads of one fragment agree
    only when their bases do."""
    left = _hits(seq, LEFT_ANCHOR)
    if len(left) != 1:
        return None
    inner = left[0] + len(LEFT_ANCHOR)
    right = [i for i in _hits(seq, RIGHT_ANCHOR, inner) if GAP[0] <= i - inner <= GAP[1]]
    if len(right) != 1:
        return None
    between = seq[inner:right[0]]
    m = SHAPE.match(between)
    return f"TG{len(m.group(1)) // 2}-T{len(m.group(2))}" if m else f"{OTHER}:{between}"


def read_observation(flag: int, chrom: str, mapq: int, seq: str) -> str | None:
    """One alignment record -> what it says about the tract, or None when it is not used (wrong kind of record, not
    on chr7, below the mapping-quality floor, or not spanning the tract)."""
    if flag & EXCLUDE_FLAGS or chrom != CHROM or mapq < MIN_MAPQ:
        return None
    return parse_sequence(seq)


def fragments(records: Iterable[tuple[str, int, str, int, str]]) -> tuple[Counter, dict[str, int]]:
    """(qname, flag, chrom, mapq, seq) records -> (Counter of fragment observations: allele | OTHER | CONFLICT, read
    counts {spanning, low_mapq}). The reads of one name count once; two that disagree make a CONFLICT (two "other"
    reads disagree when their bases differ)."""
    by_name: dict[str, list[str]] = {}
    reads = {"spanning": 0, "low_mapq": 0}
    for qname, flag, chrom, mapq, seq in records:
        if not flag & EXCLUDE_FLAGS and chrom == CHROM and mapq < MIN_MAPQ and parse_sequence(seq) is not None:
            reads["low_mapq"] += 1
        obs = read_observation(flag, chrom, mapq, seq)
        if obs is None:
            continue
        reads["spanning"] += 1
        by_name.setdefault(qname, []).append(obs)
    counts: Counter = Counter()
    for seen in by_name.values():
        one = seen[0] if len(set(seen)) == 1 else CONFLICT
        counts[OTHER if one.startswith(f"{OTHER}:") else one] += 1
    return counts, reads


def parse_sam(lines: Iterable[str]) -> Iterable[tuple[str, int, str, int, str]]:
    """SAM text lines -> (qname, flag, chrom, mapq, seq); header lines are skipped."""
    for line in lines:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 10:
            yield f[0], int(f[1]), f[2], int(f[4]), f[9]


# --- the genotype ----------------------------------------------------------------------------------------------


def allele_counts(allele: str) -> tuple[int, int] | None:
    """"TGn-Tm" -> (n, m); None for anything else."""
    m = ALLELE.match(allele)
    return (int(m.group(1)), int(m.group(2))) if m else None


def p_observed(seen: str, true: str) -> float:
    """P(a fragment reads `seen` | it comes from `true`) under the error model (module docstring)."""
    if seen == true:
        return 1.0 - ERROR["t1"] - ERROR["tg1"] - ERROR["other"]
    s, t = allele_counts(seen), allele_counts(true)
    if s and t:
        dtg, dt = s[0] - t[0], s[1] - t[1]
        if dtg == 0 and abs(dt) == 1:
            return ERROR["t1"] / 2
        if dt == 0 and abs(dtg) == 1:
            return ERROR["tg1"] / 2
    return ERROR["other"] / OTHER_SPREAD


def call(counts: Counter | dict[str, int]) -> dict[str, Any]:
    """Fragment observations -> {status: called | no_call, reasons, pair (two alleles, sorted, or None), n_used,
    n_other, n_conflict, lod (None with a single candidate), second (the second-best pair or None)}. `pair` is set
    only when called."""
    obs = {k: v for k, v in counts.items() if allele_counts(k)}
    n = sum(obs.values())
    n_other = counts.get(OTHER, 0)
    out: dict[str, Any] = {"status": "no_call", "reasons": [], "pair": None, "n_used": n, "n_other": n_other,
                           "n_conflict": counts.get(CONFLICT, 0), "lod": None, "second": None}  # fmt: skip
    if n < MIN_FRAGMENTS:
        out["reasons"].append("few_fragments")
        return out
    if n_other >= OTHER_MIN and n_other >= OTHER_SHARE * (n + n_other):
        out["reasons"].append("unparsed_fragments")
        return out
    candidates = sorted(k for k, v in obs.items() if v >= CANDIDATE_MIN)
    scores = []
    for a1, a2 in combinations_with_replacement(candidates, 2):
        ll = 0.0
        for seen, k in obs.items():
            ll += k * math.log10(max(0.5 * p_observed(seen, a1) + 0.5 * p_observed(seen, a2), FLOOR))
        scores.append((ll, a1, a2))
    scores.sort(reverse=True)
    best = scores[0]
    if len(scores) > 1:
        out["lod"] = best[0] - scores[1][0]
        out["second"] = sort_alleles([scores[1][1], scores[1][2]])
        if out["lod"] < MIN_LOD:
            out["reasons"].append("close_alternative")
            return out
    out["status"], out["pair"] = "called", sort_alleles([best[1], best[2]])
    return out


def sort_alleles(alleles: Iterable[str]) -> list[str]:
    return sorted(alleles, key=lambda a: allele_counts(a) or (999, 999))


# --- the list's entries in this repeat -------------------------------------------------------------------------


def allele_of_records(records: Iterable[tuple[str, int, str, str]]) -> str | None:
    """The tract that a set of VCF-style records (chrom, pos, ref, alt; normalised, GRCh38) makes of the reference,
    read by the same parser as a read; None when a record lies outside the anchors and the tract or its REF is not
    the reference's."""
    start = TRACT[0] - len(LEFT_ANCHOR)
    seq = LEFT_ANCHOR + REF_TRACT + RIGHT_ANCHOR
    end = start + len(seq) - 1
    for chrom, pos, ref, alt in sorted(records, key=lambda k: -k[1]):
        i = pos - start
        if chrom != CHROM or pos < start or pos + len(ref) - 1 > end or seq[i:i + len(ref)] != ref:
            return None
        seq = seq[:i] + alt + seq[i + len(ref):]
    got = parse_sequence(seq)
    return got if got and allele_counts(got) else None


def entry_alleles(panel: Any) -> dict[str, str]:
    """{entry id: "TGn-Tm"} for the entries of the mild list (`mild.Panel`) that lie in this repeat: every form of the
    entry applied to the reference must give the same allele. The ids and the alleles come from the list itself."""
    out = {}
    for a in panel.alleles:
        if a.gene != GENE:
            continue
        got = {allele_of_records(f.records) for f in a.forms}
        if len(got) == 1 and None not in got:
            out[a.id] = got.pop()
    return out


def listed_in(alleles: list[str], by_allele: dict[str, str]) -> list[dict[str, Any]]:
    """The entries among two called alleles: [{entry, allele, copies}]."""
    n = Counter(alleles)
    return [{"entry": by_allele[a], "allele": a, "copies": n[a]} for a in sort_alleles(n) if a in by_allele]


# --- the row ---------------------------------------------------------------------------------------------------


def assess(counts: Counter | dict[str, int], reads: dict[str, int] | None = None,
           by_allele: dict[str, str] | None = None) -> dict[str, Any]:
    """The `cftr_tract` row (without panel_version, aligner, method) from fragment counts; `by_allele`: {"TGn-Tm":
    entry id} of the mild list (`entry_alleles`, inverted)."""
    by_allele = by_allele or {}
    reads = reads or {}
    got = call(counts)
    row: dict[str, Any] = {
        "status": got["status"], "reasons": got["reasons"], "alleles": [], "listed": [], "five_t_copies": None,
        "unlisted_short_t": None, "n_fragments": got["n_used"], "n_other": got["n_other"],
        "n_conflict": got["n_conflict"], "n_reads": reads.get("spanning"), "n_low_mapq": reads.get("low_mapq"),
        "counts": [{"allele": a, "n": int(counts[a])} for a in sort_alleles(k for k in counts if allele_counts(k))],
        "lod": round(got["lod"], 3) if got["lod"] is not None else None,
        "second": got["second"] if got["status"] == "called" else None,
        "flags": [], "not_assessed": list(NOT_ASSESSED),
    }  # fmt: skip
    if row["n_low_mapq"]:
        row["flags"].append("low_mapq_reads")
    if row["n_conflict"]:
        row["flags"].append("pair_disagreement")
    if row["n_other"] and "unparsed_fragments" not in row["reasons"]:
        row["flags"].append("other_shapes")
    if got["status"] == "called":
        pair = got["pair"]
        row["alleles"] = pair
        row["listed"] = listed_in(pair, by_allele)
        ts = [allele_counts(a)[1] for a in pair]  # type: ignore[index]
        row["five_t_copies"] = sum(t == 5 for t in ts)
        row["unlisted_short_t"] = any(t <= 5 and a not in by_allele for a, t in zip(pair, ts))
    return row


def refused(reason: str) -> dict[str, Any]:
    """A no_call row for a file that cannot be read here (another reference, no chr7)."""
    return {"status": "no_call", "reasons": [reason], "alleles": [], "listed": [], "five_t_copies": None,
            "unlisted_short_t": None, "n_fragments": None, "n_other": None, "n_conflict": None, "n_reads": None,
            "n_low_mapq": None, "counts": [], "lod": None, "second": None, "flags": [],
            "not_assessed": list(NOT_ASSESSED)}  # fmt: skip


# --- reading the file ------------------------------------------------------------------------------------------


def _local_env() -> dict[str, str]:
    """htslib looks a reference up only in a local cache, never online."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    return {**os.environ, "REF_PATH": local, "REF_CACHE": local}


def scan_reads(reads: str, fasta: Path = REF_FASTA, index: str | None = None) -> tuple[Counter, dict[str, int], str]:
    """(fragment counts, read counts, header text) of the window, read from a CRAM/BAM with samtools through its
    index (`index`: one kept elsewhere, `samtools view -X`); nothing is written."""
    from ..vcftools import require

    require("samtools")
    env = _local_env()
    region = f"{CHROM}:{WINDOW[0]}-{WINDOW[1]}"
    files = ["-X", reads, index] if index else [reads]
    header = subprocess.run(["samtools", "view", "-H", reads], capture_output=True, text=True, env=env, check=True)
    proc = subprocess.run(["samtools", "view", "-F", str(EXCLUDE_FLAGS), "-T", str(fasta), *files, region],
                          capture_output=True, text=True, env=env, check=False)  # fmt: skip
    if proc.returncode != 0:
        raise RuntimeError(f"samtools could not read {region}:\n{proc.stderr[-2000:]}")
    counts, read_counts = fragments(parse_sam(proc.stdout.splitlines()))
    return counts, read_counts, header.stdout


def check_reference_sequence(fasta: Path = REF_FASTA) -> None:
    """The project's FASTA must hold the anchors and the tract where this module expects them."""
    start = TRACT[0] - len(LEFT_ANCHOR)
    want = LEFT_ANCHOR + REF_TRACT + RIGHT_ANCHOR
    got = subprocess.run(["samtools", "faidx", str(fasta), f"{CHROM}:{start}-{start + len(want) - 1}"],
                         capture_output=True, text=True, check=True)  # fmt: skip
    seq = "".join(got.stdout.splitlines()[1:]).upper()
    if seq != want:
        raise RuntimeError(f"The reference has {seq} at the CFTR tract, not {want}: is it GRCh38?")


def _panel() -> tuple[dict[str, str], str]:
    """({allele: entry id}, list version) of the mild list."""
    from .. import mild

    panel = mild.load_panel(lang="zh")
    return {a: e for e, a in entry_alleles(panel).items()}, panel.version


def call_reads(reads: str | Path, fasta: Path = REF_FASTA, index: str | None = None) -> dict[str, Any]:
    """The `cftr_tract` row for one CRAM/BAM; its reference is not checked here (`build_cftr_tract` does that)."""
    from .hba import aligner_of

    by_allele, version = _panel()
    counts, read_counts, header = scan_reads(str(reads), fasta, index)
    row = assess(counts, read_counts, by_allele)
    row.update(panel_version=version, aligner=aligner_of(header), method=METHOD, method_version=METHOD_VERSION)
    return row


def write_table(sample_id: str, row: dict[str, Any]) -> Path:
    import duckdb

    out_dir = staging.stage(LAKE / TABLE / f"sample={sample_id}")
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [row[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    con.close()
    return staging.publish(out_dir) / out.name


def build_cftr_tract(sample: Sample) -> dict[str, Any]:
    """Count the tract in one registered sample's CRAM; writes the lake table, data/results/cftr_tract/<id>/ and a
    `sources` row. A file aligned to another reference, or without chr7, gives a no_call row that says so."""
    from .callable import ReferenceMismatch, alignment_header, check_reference, reference_checksums

    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: the tract can only be counted in reads.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    t0 = time.time()
    check_reference_sequence()
    problem = None
    try:
        chroms = check_reference(alignment_header(sample.cram), reference_checksums())
        if CHROM not in chroms:
            problem = ("no_chr7", f"The alignment file has no {CHROM}, where CFTR lies.")
    except ReferenceMismatch as e:
        problem = ("reference_mismatch", str(e))
    if problem is None:
        row = call_reads(sample.cram)
    else:
        _, version = _panel()
        row = {**refused(problem[0]), "panel_version": version, "aligner": None, "method": METHOD,
               "method_version": METHOD_VERSION}  # fmt: skip
    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    write_table(sample.id, row)
    summary = {"sample": sample.id, **{k: row[k] for k, _ in SCHEMA if k != "not_assessed"},
               **({"problem": problem[1]} if problem else {}), "seconds": round(time.time() - t0, 2)}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"{TABLE}_{sample.id}", TABLE, version=f"{METHOD} {METHOD_VERSION}", source=sample.cram, n_rows=1,
        details={"method": "TG and T counts of the CFTR intron 9 tract in reads that span it (both anchors), one "
                           "fragment once, genotype by likelihood over pairs of the alleles seen",
                 "status": row["status"], "aligner": row["aligner"], "panel_version": row["panel_version"],
                 "rules": {"window": f"{CHROM}:{WINDOW[0]}-{WINDOW[1]}", "tract": f"{CHROM}:{TRACT[0]}-{TRACT[1]}",
                           "anchors": [LEFT_ANCHOR, RIGHT_ANCHOR], "max_mismatch": MAX_MISMATCH, "gap": list(GAP),
                           "min_mapq": MIN_MAPQ, "exclude_flags": EXCLUDE_FLAGS, "error": ERROR,
                           "other_spread": OTHER_SPREAD, "min_fragments": MIN_FRAGMENTS, "min_lod": MIN_LOD,
                           "candidate_min": CANDIDATE_MIN, "other_min": OTHER_MIN, "other_share": OTHER_SHARE},
                 "validation": "data/results/cftr_tract_feasibility/ (module docstring)",
                 "results_dir": str(out_dir)},
    )  # fmt: skip
    return summary


# --- the variant view ------------------------------------------------------------------------------------------


def overlaps(chrom: str, pos: int, ref: str) -> bool:
    """Whether an allele's REF span touches the tract."""
    return chrom == CHROM and pos <= TRACT[1] and pos + max(len(ref), 1) - 1 >= TRACT[0]


def site_note(con, sample: str, chrom: str, pos: int, ref: str) -> dict[str, Any] | None:
    """For a look-up of one allele in the tract: what counting the repeat in the reads gave ({status, alleles,
    text}), because the genotype of the look-up is read from the VCF's records only, and a caller can write the
    repeat as other records (a missing record there can read as reference while the reads count a 5T allele). None
    outside the tract or when the step has no row for the sample."""
    from ..queries import _rows, has_table

    if not overlaps(chrom, pos, ref) or not has_table(con, TABLE):
        return None
    rows = _rows(con, f"SELECT status, reasons, alleles, n_fragments FROM {TABLE} WHERE sample = ?", [sample])
    if not rows:
        return None
    r = rows[0]
    head = T("这个位置在 CFTR 内含子 9 的 TG/T 重复里。上面的基因型只按变异列表（VCF）的记录读；检测程序可以把这段重复写成别的记录，"
             "所以这里“与参考序列相同”并不能说明这段重复是什么。",
             "This position lies in the TG/T repeat of CFTR intron 9. The genotype above is read from the variant "
             "list's (VCF's) records only; a caller can write this repeat as other records, so \"same as the "
             "reference\" here does not say what the repeat is.")
    if r["status"] == "called":
        pair = "/".join(r["alleles"] or [])
        text = T(f"{head}这段重复另外从原始测序读段直接数过（genomemo reads cftr-tract）：{pair}，用了 {r['n_fragments']} 个片段。"
                 "临床筛查把这个结果和变异列表一起读；这是推断，不是临床检测。",
                 f"{head} The repeat was also counted directly in the raw sequencing reads (genomemo reads "
                 f"cftr-tract): {pair}, from {r['n_fragments']} fragments. The clinical screen reads that count beside "
                 "the variant list; it is an inference, not a clinical test.")
    else:
        why = [T(*NO_CALL_WORDS[x]) for x in r["reasons"] or [] if x in NO_CALL_WORDS]
        why_zh = f"（{'；'.join(why)}）" if why else ""
        why_en = f" ({'; '.join(why)})" if why else ""
        text = T(f"{head}从原始测序读段直接数这段重复，没有得到可靠的结果{why_zh}：无法判断。",
                 f"{head} Counting the repeat directly in the raw sequencing reads gave no reliable result{why_en}: "
                 "cannot tell.")
    return {"status": r["status"], "alleles": list(r["alleles"] or []), "text": text}
