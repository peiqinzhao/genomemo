"""Deletions and duplications of whole exons in the carrier-screening genes, read from the depth of the CRAM.

A small-variant VCF cannot show a deletion of one or more exons, and the provider's SV and CNV files (`ingest/sv.py`,
`sv_leads.py`) see only part of them: a depth caller from 10 kb, a breakpoint caller from 50 bases that `sv_leads`
reads from 300 bases over coding sequence, and neither file comes with every genome. This step counts read pairs over
every coding exon of 108 of the 113 genes of panels/carrier_screening.yaml, compares each count with what a panel of
public genomes gives for two copies (one on a man's chrX), and reports runs of exons at another copy number. The five
genes left out have their own answer (NOT_READ): SMN1 (`reads smn`), HBA1 and HBA2 (`reads hba`), GBA1 (`reads
gba1`), CYP21A2 (`reads cyp21a2`). FMR1, FXN and AFF2 are read here: their repeat module sizes only the repeat. One row per
sample and gene goes to the lake table `exon_copies`; the counts and a summary go to data/results/exoncnv/<sample>/.
samtools only, no outside tool.

How it is used. `carrier.py` turns a confident deletion into the status `unclear` (pattern `exon_deletion_seen`),
and so does an `sv_leads` deletion read at tier lead, look or carrier that removes a whole coding exon; weak events
and every duplication are notes. `report.py` adds one block at the end of the carrier section. The rules for those
readers are in their own docstrings. FMR1 (sensitive in panels/repeats.yaml) keeps its row in the table; the carrier
page hides it with the rest of that gene, and the command's counts and the `sources` row leave it out.

Method (the feasibility study's, data/results/exoncnv_validation/NOTES.md, unchanged except where said)
  catalogue   every coding exon of the gene's canonical transcript in the lake (`cds`, MANE Select where it exists),
              ranked 1..n on the gene's strand: 2,148 exons in the 108 genes (263 on chrX). The counting window is
              the coding part +- WINDOW_FLANK (250 bp), cut at the midpoint to the neighbouring coding exon of any
              list gene, so windows never overlap; GC is measured over the coding part +- GC_FLANK (50 bp). The
              catalogue is stored in the calibration file, so a run never needs the lake's `cds`.
  counting    `samtools view -F 0xF04 -M -L <windows>` once over the file (a region query, the whole genome is not
              read). A fragment is a read name; it counts for an exon when one of its reads overlaps the window with
              mapping quality MIN_MAPQ (20) or more. The count of every fragment, any quality, is kept beside it for
              the mapping-quality check.
  normalising per copy (2, or 1 on a man's chrX); a size factor (median over readable autosomal exons of count over
              the panel's count per copy); a GC curve (medians of the ratio in GC_BINS (10) quantile bins of the
              same exons, divided out); expected count mu = copies x size factor x GC x panel per-copy count.
  noise       an exon's SD of the ratio is sqrt(1/mu + extra_var): counting noise plus the panel's extra spread
              (robust MAD variance less the Poisson part). The person's noise is the robust SD of the ratio over
              readable autosomal exons.
  calling     per gene, a Viterbi path over the read exons in genomic order, states 0..4 copies (0..2 on a man's
              chrX), entering another state P_ENTER (1e-4) per exon, leaving it P_EXIT (0.2); the SD of a state
              scales with the square root of its copies (at least SD_FLOOR_ZERO, 0.05, for no copy). A segment is a
              run of one state other than the expected one; its score is the log10 likelihood ratio of that state
              against the expected copies over its exons.

Calibration (exoncnv_calibration.tsv next to this file; aggregate numbers only, no sample id)
  Per exon: the catalogue, the panel's per-copy count at size factor 1, its extra variance, its share of fragments
  at MIN_MAPQ, readable or not and why. Built from 100 public 1000 Genomes genomes of Illumina's DRAGEN 4.2.7
  re-analysis (hg38_alt_masked_graph_v3; 50 women, 50 men), drawn by a fixed seed from the study's 265 people
  without looking at their results. The header names the pipeline, reference, number of genomes, date and the
  rebuild commands: `genomemo reads exons-count --from-lake <cram> <counts.tsv>` per person, then
  `genomemo reads exons-calibrate <list.tsv> --from-lake --pipeline <text>`. A panel exon is not readable when its
  MIN_MAPQ share is below MIN_UNIQUE_SHARE (0.9: a near-identical copy), one copy gives fewer than MIN_EXPECTED (8)
  fragments, or its extra SD is above MAX_EXTRA_SD (0.25). In the shipped file 2,109 of 2,148 exons are
  readable; the 39 that are not are NEB 24 (the triplicate region), TNXB 14 and CBS 1, every one for a near-identical
  copy. In this file one copy at 30x gives a median of 61 fragments per window (5th percentile 45), and the panel's
  extra SD is 0.015 (median; 95th percentile 0.073).

Rules (change them here, with a test in tests/test_reads_exoncnv.py)
  exons read  an exon is read for a person when the panel reads it, it has an expected count, and the person's own
              MIN_MAPQ share is not below 0.9 where the panel's is 0.9 or more (`mapq_below_panel`: another aligner
              or reference; with BWA-MEM files every CBS exon). That check holds unless the file has fewer than
              OWN_SHARE_MIN_READS (0.1) of the expected count of reads of any quality, so a deletion of both copies,
              which leaves almost none, is never hidden by it. Such exons are left out of the size factor and the GC
              curve as well.
  event       confident: score >= SCORE_CONFIDENT (8) over 2 or more read exons, or over every read exon of the gene
              (`whole_gene`, which covers the three genes with one coding exon: FKRP, GJB2, SCO2).
              weak: one read exon at score >= 8, or 2 or more at SCORE_WEAK (6) to 8. Lower scores are not
              reported.
  status      called: every reported event is confident, or none was reported (`finding` none).
              low_confidence: a weak event, with `single_exon_event` or `score_below_confident` in `reasons`.
              no_call: no verdict at all, never "no change" (`finding` NULL, no segments):
                - noisy_sample: the person's noise above NOISE_MAX (0.25);
                - large_scale_change: 3 or more list genes of the chromosome (LARGE_SCALE_GENES) change in one
                  direction at score SCORE_LARGE_SCALE (5) or more. That is a change of a whole chromosome or arm
                  (most often a cell-line gain in public DNA), not exon-level; flag `large_scale_gain|loss`;
                - sex_chromosome_mismatch (chrX only): a man's chrX reads at SEX_X_MAN_MAX (1.6) or more, or a
                  woman's at SEX_X_WOMAN_MIN (0.6) or less; sex_unknown (chrX only): no registered sex;
                - no_readable_exons: the gene has no exon this file can be read at.
  flags       both_copies_lost, only_copy_lost (a man's chrX), duplication_position_unknown (every duplication:
              depth cannot tell whether the extra copy sits inside the gene, in tandem, or elsewhere),
              whole_gene_event, exons_unread_in_this_file, exons_unread_in_every_file.
  not_assessed  in every row: single_exon_changes (one exon is weak at most and is often missed), changes inside
              an exon, where an extra copy sits, balanced rearrangements, mosaic changes, everything outside the
              coding exons, small variants.
  The reference of the file is checked as the other read modules do (`reads/callable.py`), and every chromosome of
  the catalogue must be in it.

Wording for the readers. A confident deletion is at most 比较确定 as a copy-number fact, is inferred from read depth,
and needs MLPA or qPCR in a clinical laboratory; the carrier page and the report word it 仅是线索, because what it
means (carrier status, or an effect on the person) is not tested here. Every duplication and every weak event is
仅是线索. A gene with nothing reported is "no copy change seen in N of M exons", with the detection below; never "no
deletion". Nothing here is a clinical result.

Validation (2026-12-09; the per-person tables stay under data/results/exoncnv_validation/, aggregate numbers only here)
  Data. CRAM slices (the coding exons +- 300 bp of the 113 list genes, read by region over HTTPS) of public 1000
  Genomes 30x genomes: Illumina's DRAGEN 4.2.7 re-analysis, and for 30 of the same people the New York Genome Center's
  BWA-MEM alignments (GRCh38 with ALT contigs). Truth: the 1000 Genomes SV callset of all 3,202 people (short reads,
  another pipeline on the same reads: agreement, not independent truth) and deletions from long-read assemblies
  (HGSVC3, HPRC; independent). An event is "real" when one of them reports a deletion or duplication taking at least
  one whole coding exon of that gene in that person; "rare" is below 0.5% in the callset; read-module genes are left
  out. A reported event that no truth event matches (same gene, same direction, shared exon) counts as false.
  The feasibility study (data/results/exoncnv_validation/NOTES.md) chose the method and every threshold on 265 DRAGEN
  people; its numbers below are marked as the study's.

  Frozen-rule test. The calibration and the rules were fixed first; then they were run, unchanged, on people who
  took no part in choosing them. The calibration people are 100 of the study's 265 (50 women, 50 men), drawn by a
  fixed seed without looking at their results.
    (a) the other 165 study people (84 women; African 49, American 23, East Asian 48, European 23, South Asian 22).
        The study chose many of them for carrying a rare event, so (a) holds more real events than a random draw.
        False confident rows: 0 (95% upper bound on the share of people with one: 1.8%). False weak rows: 2, in 2
        people (0.012 per person), both duplications of 3-4 exons at score 6.9-7.1 (COL7A1, ACADVL), the kind the
        study also saw at score 5-8. Person noise: median 0.094, at most 0.110, nobody above 0.25. 8 people (4.8%) had a
        chromosome with a large-scale change (72 gene rows no_call).
    (b) 66 genomes fetched for this test, drawn at random from the 1000 Genomes people who are neither in the study
        nor a parent or child of anyone in it (37 women; African 14, American 11, East Asian 16, European 11, South
        Asian 14). False confident rows: 0 (95% upper bound 4.5%). False weak rows: 1 (a 3-exon COL7A1
        duplication at score 6.2). Noise: median 0.094, at most 0.103. One man's chrX read as two copies together
        with gains over 3 or more chrX genes: his 16 chrX rows are no_call (sex_chromosome_mismatch,
        large_scale_change). None of the 66 carries a rare list-gene event with a readable exon: at the study's yield
        (about 3% of people) two were expected, and none is not unusual.
    Real events in (a), rare, with at least one readable exon (callset unless said):
        deletions  1 exon: 0 confident, 1 weak of 10; 2-5 exons: 4 of 6 confident (the two misses are one HBB
                   deletion in two people whose callset ends are coarse: depth reads one exon at 0.45-0.67); more
                   than 5 exons: 0 of 1 (an F9 deletion in a man reading at 0.45-0.61 of his one copy, which looks
                   like a cell-line subclone; the study and the SV route set it aside as well); whole gene: 6 of 6;
                   assembly-confirmed: 1 of 3 confident (the two others are single-exon deletions).
        duplications  1 exon: 0 confident, 2 weak, 1 no_call of 5; 2-5 exons: 7 of 8; more than 5 exons: 6 of 11
                   (the other 5 lie on chromosomes with a large-scale change and are no_call); whole gene: 7 of 9
                   (1 no_call).
    Spikes (a and b, 8,316 in all): read pairs of the person's own file taken out of, or counted twice over, an
    interval whose ends fall at random in the flanking introns (the study's emulation; a real extra copy brings new
    fragments, so duplications are emulated less faithfully). Share reported as a confident event (as any event, for
    one exon), autosomes, 344-425 spikes a cell:
                                       1 exon (any)  2 exons  3-5 exons  whole gene
        one of two copies lost         16%           70%      97%        99%       (DETECTION_ONE_COPY_LOST)
        one extra copy                 25%           70%      96%        99%       (DETECTION_EXTRA_COPY)
        both copies lost               80%           80%      99%        100%
    chrX (about 140-230 a cell): a woman's one copy lost 8% / 57% / 94% / 97%; a man's only copy lost 65% / 83% /
    99% / 100%. (a) and (b) agree within sampling error (one copy lost, 2 exons: 70% and 73%; 3-5 exons: 98% and
    95%). The study's own spikes on its 265 people gave 13% / 69% / 97% / 97% for one copy lost (at score 8, where one
    exon could still count).
  Two aligners. The 30 BWA-MEM files against the shipped (DRAGEN) calibration: noise median 0.092, at most 0.110; a
  median of 15 exons per file unread by the person's own mapping-quality check (the 15 exons of CBS, whose reads
  BWA-MEM splits between CBS and its copy on chr21p in the full GRCh38: 0.24-0.93 of the expected reads of any
  quality, a MIN_MAPQ share of 0.00-0.77); false confident rows 0; false weak rows 2 in 2 people (duplications of
  2-3 exons at score 6.2-6.8); real events: deletions of 2-5 exons 2 of 2, more than 5 exons 1 of 1, whole gene 1 of 1;
  duplications of 2-5 exons 2 of 3, whole gene 1 of 2 (1 no_call). This arm also caught a fault: the first frozen
  run held the own-share check only where a file had 0.75 of the expected reads of any quality, which let all 30 BWA
  files read CBS as a deletion (50 confident segments). OWN_SHARE_MIN_READS is 0.1 since (the lowest share seen at an
  exon the check holds is 0.24); (a), (b) and the spikes gave the same numbers before and after, and the BWA numbers
  above come after the change, so they are no longer frozen.
  The window that shrinks where an intron is short (`window_of(..., shrink=0.25)`, the study's suggestion) was
  tried on (a) with its own calibration built the same way: 1 false confident and 6 false weak rows against 0 and
  2, and no real event found that the padded window missed (one single-exon deletion, weak with the padded window,
  went unreported). It was not kept; its spikes were not run.
  The study's numbers (265 people, the thresholds' own training data): no unmatched segment at score >= 8, 7 false
  low_confidence rows (recounted from its per-row tables), 12 people (4.5%) with a large-scale change; per-exon
  ratios of BWA-MEM files shifted by a median of 1.3% against DRAGEN's (90th percentile 3.6%).
  The project's test genome with reads (a DRAGEN 4.2.7 CRAM, not in the panel) ran end to end through
  `genomemo reads exons` and `genomemo carrier run`.

Not covered, and said so in every row (`not_assessed`): a change of one exon (weak at most, and found for 16% of
one-copy losses), a change inside an exon or one that leaves part of a window, where an extra copy sits (tandem,
inverted or elsewhere), balanced rearrangements, mosaic changes, the non-coding parts of a gene, small variants. The
NEB triplicate region, 14 TNXB exons and 1 CBS exon are not read in any file; CBS is not read at all in a file whose
reference holds the false chr21p copy. No laboratory-confirmed carrier of an exon deletion in a list gene (an MLPA
result) was in any data, and no duplication has independent truth. Public DNA is from cell lines, whose large
gains are set aside by the large-scale rule and are rarer in blood. One pipeline (DRAGEN 4.2.7) made the panel; files
from another aligner are read through the per-file check, measured on BWA-MEM only.

Cost for a 30x genome on an 8-core laptop under load (load average about 20): 5.1 seconds and 280 MB of peak RSS
for the whole step on the local CRAM (one region query over 1.25 Mb of windows; samtools and numpy only). Rebuilding
the calibration: `exons-count` about 9 seconds and 450 MB per slice, `exons-calibrate` about 1 second and 160 MB for
100 people. The calibration file is 224 kB; a run writes a 34 kB count table, a 141 kB summary and 108 table rows.
"""

from __future__ import annotations

import bisect
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
import warnings
import zlib
from dataclasses import dataclass, field
from datetime import date
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np

from .. import db, staging
from ..config import DATA, LAKE, REF_FASTA, TMP, Sample

TABLE = "exon_copies"
RESULTS = DATA / "results" / "exoncnv"
CALIBRATION_PATH = Path(__file__).with_name("exoncnv_calibration.tsv")
METHOD = "genomemo exoncnv"
METHOD_VERSION = "1"

# The genes of panels/carrier_screening.yaml this step does not read, and what answers them instead.
NOT_READ = {"SMN1": "smn", "HBA1": "hba", "HBA2": "hba", "GBA1": "gba1", "CYP21A2": "cyp21a2"}

# --- counting and the panel's exon checks (the study's, unchanged) --------------------------------------------------
MIN_MAPQ = 20  # a fragment counts when one of its reads over the window has at least this mapping quality
EXCLUDE_FLAGS = 0xF04  # unmapped, secondary, QC-failed, duplicate, supplementary
MIN_UNIQUE_SHARE = 0.9  # the panel's share of fragments at MIN_MAPQ or more: below it the exon is not read
MIN_EXPECTED = 8.0  # fragments one copy gives at the panel's depth: below it the exon is not read
MAX_EXTRA_SD = 0.25  # the panel's spread beyond counting noise: above it the exon is not read
OWN_SHARE_MIN_READS = 0.1  # the own-share check holds unless reads of any quality fall below this share of the
# expected count: a deletion of both copies leaves almost none and is never hidden, while a file whose reads split
# between the gene and a second copy in its reference (CBS with BWA-MEM: 0.24-0.93 of the expected count) is held
# --- the caller ------------------------------------------------------------------------------------------------------
SD_FLOOR_ZERO = 0.05
P_ENTER = 1e-4  # per exon, entering a copy-number state other than the expected one
P_EXIT = 0.2  # per exon, leaving it
GC_BINS = 10
# --- the rules ---------------------------------------------------------------------------------------------------------
NOISE_MAX = 0.25  # the person's robust SD of the copy ratio over readable autosomal exons
SCORE_CONFIDENT = 8.0  # log10 likelihood ratio of a segment against the expected copies
SCORE_WEAK = 6.0
SCORE_LARGE_SCALE = 5.0
LARGE_SCALE_GENES = 3  # genes of one chromosome changed in one direction at SCORE_LARGE_SCALE: the chromosome is no_call
SEX_X_MAN_MAX = 1.6  # a man's readable chrX exons at this median ratio or more read as two copies
SEX_X_WOMAN_MIN = 0.6  # a woman's at this or less as one

# Detection measured under the frozen rules (module docstring, "Validation"): share of simulated changes reported as
# a confident event in people outside the calibration (for one exon, which is never confident: reported at all, as a
# weak event). Keys: exons changed (1, 2, 3-5, the whole gene).
DETECTION_ONE_COPY_LOST = {"1": 0.162, "2": 0.705, "3-5": 0.974, "whole": 0.992}  # autosomes, one of two copies lost
DETECTION_EXTRA_COPY = {"1": 0.248, "2": 0.700, "3-5": 0.963, "whole": 0.985}  # autosomes, one extra copy

STATUSES = ("called", "low_confidence", "no_call")
FINDINGS = ("none", "deletion", "duplication", "both")
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


# --------------------------------------------------------------------------- the calibration file


@dataclass
class Calibration:
    """The exon catalogue and the panel's statistics per exon (exoncnv_calibration.tsv), in genomic order."""

    header: dict[str, str]
    gene: np.ndarray
    chrom: np.ndarray
    rank: np.ndarray
    n_coding: np.ndarray
    cds_start: np.ndarray
    cds_end: np.ndarray
    win_start: np.ndarray
    win_end: np.ndarray
    gc: np.ndarray
    transcript: np.ndarray
    per_copy: np.ndarray  # median fragments per copy at size factor 1
    extra_var: np.ndarray  # the panel's variance of the ratio beyond counting noise
    unique_share: np.ndarray  # the panel's median share of fragments at MIN_MAPQ or more
    readable: np.ndarray
    why: list[str] = field(default_factory=list)  # why the panel cannot read the exon ("" when it can)

    def __post_init__(self) -> None:
        self.n = len(self.gene)
        self.is_x = np.array([c == "chrX" for c in self.chrom])  # no list gene lies in a pseudo-autosomal region
        self.auto = ~self.is_x
        self.genes = list(dict.fromkeys(self.gene.tolist()))
        self.gene_idx = {g: np.where(self.gene == g)[0] for g in self.genes}

    def copies(self, sex: str | None) -> np.ndarray:
        """Expected copies per exon: 2, or 1 on a man's chrX. Unknown sex counts chrX as two (its genes are no_call)."""
        c = np.full(self.n, 2.0)
        if sex == "male":
            c[self.is_x] = 1.0
        return c

    def label(self) -> str:
        h = self.header
        return (f"{h.get('genomes', '?')} public genomes, {h.get('pipeline', '?')}, {h.get('reference', '?')}, "
                f"built {h.get('built', '?')}")  # fmt: skip


CAL_COLUMNS = ["gene", "chrom", "exon_rank", "n_coding_exons", "cds_start", "cds_end", "win_start", "win_end", "gc",
               "transcript_id", "per_copy", "extra_var", "unique_share", "readable", "why_unreadable"]  # fmt: skip


def read_calibration(path: Path = CALIBRATION_PATH) -> Calibration:
    header: dict[str, str] = {}
    rows: list[list[str]] = []
    cols: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("##"):
            key, _, value = line[2:].partition("=")
            header[key.strip()] = value.strip()
        elif line.startswith("#"):
            cols = line[1:].split("\t")
        elif line.strip():
            rows.append(line.split("\t"))
    if cols != CAL_COLUMNS:
        raise ValueError(f"{path}: columns {cols} are not {CAL_COLUMNS}")
    col = {c: [r[i] for r in rows] for i, c in enumerate(cols)}
    return Calibration(
        header=header, gene=np.array(col["gene"]), chrom=np.array(col["chrom"]),
        rank=np.array(col["exon_rank"], dtype=int), n_coding=np.array(col["n_coding_exons"], dtype=int),
        cds_start=np.array(col["cds_start"], dtype=np.int64), cds_end=np.array(col["cds_end"], dtype=np.int64),
        win_start=np.array(col["win_start"], dtype=np.int64), win_end=np.array(col["win_end"], dtype=np.int64),
        gc=np.array(col["gc"], dtype=float), transcript=np.array(col["transcript_id"]),
        per_copy=np.array(col["per_copy"], dtype=float), extra_var=np.array(col["extra_var"], dtype=float),
        unique_share=np.array(col["unique_share"], dtype=float),
        readable=np.array([x == "1" for x in col["readable"]]), why=list(col["why_unreadable"]),
    )  # fmt: skip


@lru_cache(maxsize=4)
def _cached(path: str, mtime: float) -> Calibration:
    return read_calibration(Path(path))


def calibration(path: Path = CALIBRATION_PATH) -> Calibration:
    return _cached(str(path), path.stat().st_mtime)


def write_calibration(path: Path, cal: Calibration, header: dict[str, str]) -> None:
    """Write the catalogue and statistics with a header of `##key=value` lines (aggregate numbers only)."""
    lines = [f"##{k}={v}" for k, v in header.items()] + ["#" + "\t".join(CAL_COLUMNS)]
    for i in range(cal.n):
        lines.append("\t".join([
            str(cal.gene[i]), str(cal.chrom[i]), str(cal.rank[i]), str(cal.n_coding[i]), str(cal.cds_start[i]),
            str(cal.cds_end[i]), str(cal.win_start[i]), str(cal.win_end[i]), f"{cal.gc[i]:.4f}", str(cal.transcript[i]),
            f"{cal.per_copy[i]:.3f}", f"{cal.extra_var[i]:.6f}", f"{cal.unique_share[i]:.4f}",
            "1" if cal.readable[i] else "0", cal.why[i]]))  # fmt: skip
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


WINDOW_FLANK = 250  # the counting window: the coding part of the exon and this much intron on each side ...
GC_FLANK = 50  # GC is measured over the coding part and this much on each side


def window_of(cds: list[tuple[str, int, int]], k: int, shrink: float | None = None,
              min_flank: int = 50) -> tuple[int, int]:
    """The counting window of exon k of a catalogue sorted by (chrom, start): the coding part +- WINDOW_FLANK, cut at
    the midpoint to the neighbouring coding exon (so windows never overlap). With `shrink`, a flank is at most that
    share of the gap to the neighbour (and at least `min_flank`), so a deletion that ends in a short intron leaves
    less of the window at the old copy number."""
    c, s, e = cds[k]
    left, right = WINDOW_FLANK, WINDOW_FLANK
    a, b = s - left, e + right
    if k > 0 and cds[k - 1][0] == c:
        gap = s - cds[k - 1][2] - 1
        if shrink is not None:
            a = s - min(WINDOW_FLANK, max(min_flank, int(shrink * gap)))
        a = max(a, (cds[k - 1][2] + s) // 2 + 1)
    if k + 1 < len(cds) and cds[k + 1][0] == c:
        gap = cds[k + 1][1] - e - 1
        if shrink is not None:
            b = e + min(WINDOW_FLANK, max(min_flank, int(shrink * gap)))
        b = min(b, (e + cds[k + 1][1]) // 2)
    return a, b


def catalogue_from_lake(con, genes: list[str], fasta: Path = REF_FASTA, keep: set[str] | None = None,
                        shrink: float | None = None) -> Calibration:
    """The exon catalogue: every coding exon of the canonical transcript (`cds`, one per gene; MANE Select where it
    exists) of `genes`, ranked on the gene's strand, with its window (`window_of`, neighbours taken from all of
    `genes`) and GC from the FASTA, rounded as the file stores it (so a calibration built in memory is the one read
    back). `keep`: the genes whose exons stay in the result (default all). No statistics."""
    rows = con.execute("""
        SELECT c.symbol, c.transcript_id, c.chrom, c.start_pos, c.end_pos, c.is_mane_select, t.strand
        FROM cds c JOIN transcripts t USING (transcript_id)
        WHERE c.symbol IN (SELECT unnest($g)) ORDER BY c.symbol, c.start_pos""", {"g": genes}).fetchall()
    chosen: dict[str, str] = {}
    for sym in {r[0] for r in rows}:
        mane = sorted({r[1] for r in rows if r[0] == sym and r[5]})
        chosen[sym] = mane[0] if mane else min({r[1] for r in rows if r[0] == sym})
    rows = [r for r in rows if chosen[r[0]] == r[1]]
    missing = set(genes) - set(chosen)
    if missing:
        raise ValueError(f"no coding exons in the lake for {sorted(missing)}")
    strand = {r[0]: str(r[6]) for r in rows}
    ranked = []
    for sym in chosen:
        mine = sorted((r for r in rows if r[0] == sym), key=lambda r: r[3], reverse=strand[sym] in ("-", "-1"))
        for i, r in enumerate(mine, 1):
            ranked.append((r[0], r[2], int(r[3]), int(r[4]), i, len(mine), r[1]))
    ranked.sort(key=lambda x: (x[1] == "chrX", x[1], x[2]))
    cds = [(c, s, e) for _, c, s, e, _, _, _ in ranked]
    wins = [window_of(cds, k, shrink) for k in range(len(cds))]
    gcs = _gc(fasta, [(c, max(1, s - GC_FLANK), e + GC_FLANK) for c, s, e in cds])
    keep = set(genes) if keep is None else keep
    pick = [k for k, x in enumerate(ranked) if x[0] in keep]
    n = len(pick)
    return Calibration(
        header={}, gene=np.array([ranked[k][0] for k in pick]), chrom=np.array([ranked[k][1] for k in pick]),
        rank=np.array([ranked[k][4] for k in pick], dtype=int), n_coding=np.array([ranked[k][5] for k in pick], dtype=int),
        cds_start=np.array([ranked[k][2] for k in pick], dtype=np.int64),
        cds_end=np.array([ranked[k][3] for k in pick], dtype=np.int64),
        win_start=np.array([wins[k][0] for k in pick], dtype=np.int64),
        win_end=np.array([wins[k][1] for k in pick], dtype=np.int64),
        gc=np.round(np.array([gcs[k] for k in pick]), 4), transcript=np.array([ranked[k][6] for k in pick]),
        per_copy=np.zeros(n), extra_var=np.zeros(n), unique_share=np.zeros(n), readable=np.zeros(n, bool),
        why=[""] * n,
    )  # fmt: skip


def _gc(fasta: Path, regions: list[tuple[str, int, int]]) -> list[float]:
    """GC share of each region (A/C/G/T bases only), one samtools faidx call per 500 regions."""
    out: list[float] = []
    for i in range(0, len(regions), 500):
        names = [f"{c}:{s}-{e}" for c, s, e in regions[i:i + 500]]
        text = subprocess.run(["samtools", "faidx", str(fasta), *names], capture_output=True, text=True,
                              check=True).stdout  # fmt: skip
        seqs: list[str] = []
        for line in text.splitlines():
            if line.startswith(">"):
                seqs.append("")
            else:
                seqs[-1] += line.upper()
        for seq in seqs:
            acgt = sum(seq.count(x) for x in "ACGT")
            out.append((seq.count("G") + seq.count("C")) / acgt if acgt else 0.5)
    return out


# --------------------------------------------------------------------------- reading the CRAM


@dataclass
class ReadTable:
    """One row per (read, exon window it overlaps): exon index, mapping quality, a 32-bit hash of the read name (both
    mates of a pair share it) and the read's aligned reference span."""

    exon: np.ndarray
    mapq: np.ndarray
    qhash: np.ndarray
    start: np.ndarray
    end: np.ndarray


def _windows_by_chrom(cal: Calibration) -> dict[str, tuple[list[int], list[tuple[int, int, int]]]]:
    by: dict[str, list[tuple[int, int, int]]] = {}
    for i in range(cal.n):
        by.setdefault(str(cal.chrom[i]), []).append((int(cal.win_start[i]), int(cal.win_end[i]), i))
    out = {}
    for c, v in by.items():
        v.sort()
        out[c] = ([a for a, _, _ in v], v)
    return out


def parse_sam(lines, cal: Calibration) -> ReadTable:
    """SAM records (text) -> ReadTable. A read is kept once per window it overlaps (its reference span)."""
    by = _windows_by_chrom(cal)
    longest = {c: max(b - a + 1 for a, b, _ in v) for c, (_, v) in by.items()}
    ex: list[int] = []
    mq: list[int] = []
    qh: list[int] = []
    st: list[int] = []
    en: list[int] = []
    seen: set[tuple[str, int]] = set()
    for line in lines:
        if not line or line.startswith("@"):
            continue
        f = line.split("\t", 6)
        if len(f) < 6:
            continue
        flag = int(f[1])
        if flag & EXCLUDE_FLAGS:
            continue
        key = (f[0], flag & 0xC0)
        if key in seen:  # a multi-region query may hand the same read over twice
            continue
        seen.add(key)
        chrom, pos, mapq = f[2], int(f[3]), int(f[4])
        if chrom not in by:
            continue
        span = sum(int(n) for n, op in _CIGAR.findall(f[5]) if op in "MDN=X")
        end = pos + max(span, 1) - 1
        starts, wins = by[chrom]
        h = zlib.crc32(f[0].encode())
        for a, b, idx in wins[bisect.bisect_left(starts, pos - longest[chrom]):]:
            if a > end:
                break
            if b >= pos:
                ex.append(idx)
                mq.append(mapq)
                qh.append(h)
                st.append(pos)
                en.append(end)
    return ReadTable(np.array(ex, dtype=np.int32), np.array(mq, dtype=np.int16), np.array(qh, dtype=np.uint32),
                     np.array(st, dtype=np.int64), np.array(en, dtype=np.int64))  # fmt: skip


def _local_env() -> dict[str, str]:
    """htslib looks a reference up only in a local cache, never online."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    return {**os.environ, "REF_PATH": local, "REF_CACHE": local}


def read_table(reads: str | Path, cal: Calibration | None = None, fasta: Path = REF_FASTA) -> ReadTable:
    """Every primary, non-duplicate read over the counting windows of a CRAM/BAM, through its index (samtools only;
    nothing is written but a temporary BED of the windows)."""
    from ..vcftools import require

    require("samtools")
    cal = cal or calibration()
    TMP.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", dir=TMP, delete=False) as fh:
        for i in np.lexsort((cal.win_start, cal.chrom)):
            fh.write(f"{cal.chrom[i]}\t{cal.win_start[i] - 1}\t{cal.win_end[i]}\n")
        bed = fh.name
    try:
        proc = subprocess.Popen(["samtools", "view", "-F", str(EXCLUDE_FLAGS), "-M", "-L", bed, "-T", str(fasta),
                                 str(reads)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                env=_local_env(), bufsize=1 << 20)  # fmt: skip
        assert proc.stdout is not None
        table = parse_sam(proc.stdout, cal)
        err = proc.stderr.read() if proc.stderr else ""
        if proc.wait() != 0:
            raise RuntimeError(f"samtools could not read the exon windows of {reads}:\n{err[-2000:]}")
    finally:
        os.unlink(bed)
    return table


def fragment_counts(table: ReadTable, cal: Calibration, min_mapq: int = MIN_MAPQ) -> np.ndarray:
    """Fragments (distinct read names) per exon window with a read of at least `min_mapq` over the window."""
    ex = table.exon.astype(np.int64)
    keep = (table.mapq >= min_mapq) & (table.end >= cal.win_start[ex]) & (table.start <= cal.win_end[ex])
    key = np.unique(ex[keep] * (1 << 32) + table.qhash[keep].astype(np.int64))
    return np.bincount(key >> 32, minlength=cal.n).astype(float)


def counts_of(table: ReadTable, cal: Calibration) -> tuple[np.ndarray, np.ndarray]:
    """(fragments at MIN_MAPQ or more, fragments at any mapping quality) per exon."""
    return fragment_counts(table, cal, MIN_MAPQ), fragment_counts(table, cal, 0)


def write_counts(path: Path, cal: Calibration, q20: np.ndarray, every: np.ndarray, extra: dict[str, Any] | None = None) -> None:
    """A per-person count table (the input of `calibrate`): gene, exon rank and the two counts, plus any extra columns."""
    extra = extra or {}
    cols = ["gene", "exon_rank", "fragments_mapq20", "fragments_all", *extra]
    lines = ["\t".join(cols)]
    for i in range(cal.n):
        vals = [str(cal.gene[i]), str(cal.rank[i]), str(int(q20[i])), str(int(every[i]))]
        vals += ["" if v[i] is None or (isinstance(v[i], float) and not math.isfinite(v[i])) else
                 (f"{v[i]:.4f}" if isinstance(v[i], float) else str(v[i])) for v in extra.values()]  # fmt: skip
        lines.append("\t".join(vals))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_counts(path: Path, cal: Calibration) -> tuple[np.ndarray, np.ndarray]:
    index = {(str(g), int(r)): i for i, (g, r) in enumerate(zip(cal.gene, cal.rank))}
    q20, every = np.full(cal.n, np.nan), np.full(cal.n, np.nan)
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    for line in lines[1:]:
        d = dict(zip(head, line.split("\t")))
        i = index.get((d["gene"], int(d["exon_rank"])))
        if i is not None:
            q20[i], every[i] = float(d["fragments_mapq20"]), float(d["fragments_all"])
    if np.isnan(q20).any():
        raise ValueError(f"{path}: {int(np.isnan(q20).sum())} exons of the catalogue are missing")
    return q20, every


# --------------------------------------------------------------------------- the panel


def gc_curve(cal: Calibration, r: np.ndarray, ok: np.ndarray) -> np.ndarray:
    """One person's GC curve: medians of the ratio in GC quantile bins of the `ok` autosomal exons, as a factor per exon."""
    sel = ok & cal.auto & np.isfinite(r) & (r > 0)
    if sel.sum() < GC_BINS * 10:
        return np.ones(cal.n)
    qs = np.quantile(cal.gc[sel], np.linspace(0, 1, GC_BINS + 1))
    xs, ys = [], []
    for a, b in itertools.pairwise(qs):
        s = sel & (cal.gc >= a) & (cal.gc <= b)
        if s.sum() >= 10:
            xs.append(float(np.median(cal.gc[s])))
            ys.append(float(np.median(r[s])))
    if not xs:
        return np.ones(cal.n)
    y = np.array(ys) / float(np.median(r[sel]))
    return np.interp(cal.gc, np.array(xs), y)


def build_stats(cal: Calibration, q20: np.ndarray, every: np.ndarray, sexes: list[str]) -> Calibration:
    """The panel's statistics from P people's counts (P x exons) and sexes: a new Calibration with the same catalogue.

    Per copy: counts divided by the expected copies. Size factor: median over readable autosomal exons of the count
    over the panel median (two rounds). GC: each person's curve is divided out. per_copy: the median per-copy count
    at size factor 1. extra_var: the robust (MAD) variance of the ratio less the median Poisson part, never below 0."""
    n_people = q20.shape[0]
    cop = np.stack([cal.copies(s) for s in sexes])
    pc = q20 / cop
    lib = pc[:, cal.auto].sum(1) / pc[:, cal.auto].sum(1).mean()
    ok = np.ones(cal.n, bool)
    m = np.median(pc / lib[:, None], axis=0)
    for _ in range(2):
        m = np.median(pc / lib[:, None], axis=0)
        ok = m > 1
        lib = np.array([np.median(pc[i, ok & cal.auto] / m[ok & cal.auto]) for i in range(n_people)])
    with np.errstate(invalid="ignore", divide="ignore"):
        r = pc / (lib[:, None] * np.where(m > 0, m, np.nan))
    g = np.stack([gc_curve(cal, r[i], ok) for i in range(n_people)])
    m = np.median(pc / (lib[:, None] * g), axis=0)
    mu = cop * lib[:, None] * g * m[None, :]
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # an exon nobody has reads at: NaN, and not readable below
        r = q20 / mu
        share = np.where(every > 0, q20 / every, np.nan)
        med = np.nanmedian(r, axis=0)
        mad = 1.4826 * np.nanmedian(np.abs(r - med), axis=0)
        pois = np.nanmedian(1 / np.where(mu > 0, mu, np.nan), axis=0)
    extra = np.nan_to_num(np.maximum(0.0, mad**2 - pois), nan=1.0)
    us = np.nan_to_num(np.nanmedian(share, axis=0), nan=0.0)
    one_copy = m * float(np.median(lib))
    why = []
    for i in range(cal.n):
        rs = []
        if not us[i] >= MIN_UNIQUE_SHARE:
            rs.append("near_identical_copy")
        if not one_copy[i] >= MIN_EXPECTED:
            rs.append("too_few_reads")
        if not math.sqrt(extra[i]) <= MAX_EXTRA_SD:
            rs.append("noisy_in_panel")
        why.append(",".join(rs))
    readable = np.array([not w for w in why])
    return Calibration(header=dict(cal.header), gene=cal.gene, chrom=cal.chrom, rank=cal.rank, n_coding=cal.n_coding,
                       cds_start=cal.cds_start, cds_end=cal.cds_end, win_start=cal.win_start, win_end=cal.win_end,
                       gc=cal.gc, transcript=cal.transcript, per_copy=m, extra_var=extra, unique_share=us,
                       readable=readable, why=why)  # fmt: skip


# --------------------------------------------------------------------------- one person


@dataclass
class Person:
    """One person's ratios against the panel. `read`: the exon is read for this person; `unread` why not."""

    ratio: np.ndarray
    sd: np.ndarray
    expected: np.ndarray
    copies: np.ndarray
    own_share: np.ndarray
    read: np.ndarray
    unread: list[str]
    size_factor: float
    noise: float
    x_median: float | None


def person_view(cal: Calibration, q20: np.ndarray, every: np.ndarray, sex: str | None) -> Person:
    cop = cal.copies(sex)
    pc = q20 / cop
    with np.errstate(invalid="ignore", divide="ignore"):
        own = np.where(every > 0, q20 / every, np.nan)
    # an exon the panel reads but whose reads in this file mostly lack a confident placement (another aligner or
    # reference, which makes CBS unreadable in BWA-MEM files): left out of the size factor and the GC curve first
    low_own = (cal.unique_share >= MIN_UNIQUE_SHARE) & (np.nan_to_num(own, nan=1.0) < MIN_UNIQUE_SHARE)
    base = cal.readable & ~low_own & (cal.per_copy > 0)
    ok = base & cal.auto
    lib = float(np.median(pc[ok] / cal.per_copy[ok])) if ok.any() else float("nan")
    with np.errstate(invalid="ignore", divide="ignore"):
        r0 = pc / (lib * np.where(cal.per_copy > 0, cal.per_copy, np.nan))
    g = gc_curve(cal, r0, base)
    mu = cop * lib * g * cal.per_copy
    with np.errstate(invalid="ignore", divide="ignore"):
        r = q20 / mu
        sd = np.sqrt(1 / mu + cal.extra_var)
    # held against the exon only where the reads are there: a deletion of both copies leaves few reads of any
    # quality, and must never be hidden by this check
    guard = low_own & (every >= OWN_SHARE_MIN_READS * mu)
    read = cal.readable & ~guard & np.isfinite(r) & (mu > 0)
    unread = []
    for i in range(cal.n):
        if not cal.readable[i]:
            unread.append(cal.why[i].split(",")[0] or "not_readable")
        elif guard[i]:
            unread.append("mapq_below_panel")
        elif not read[i]:
            unread.append("no_expected_count")
        else:
            unread.append("")
    sel = read & cal.auto
    noise = float(1.4826 * np.median(np.abs(r[sel] - 1))) if sel.any() else float("inf")
    xs = read & cal.is_x
    x_med = float(np.median(r[xs])) if xs.any() else None
    return Person(ratio=r, sd=sd, expected=mu, copies=cop, own_share=own, read=read, unread=unread, size_factor=lib,
                  noise=noise, x_median=x_med)  # fmt: skip


def _logpdf(x: np.ndarray, mu: float, sd: np.ndarray) -> np.ndarray:
    return -0.5 * ((x - mu) / sd) ** 2 - np.log(sd) - 0.5 * math.log(2 * math.pi)


def hmm(r: np.ndarray, sd: np.ndarray, copies: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Viterbi over one gene's read exons (genomic order): (copy-number state per exon, log-likelihoods, states)."""
    states = np.arange(0, 5) if copies == 2 else np.arange(0, 3)
    k_n, t_n = len(states), len(r)
    ll = np.empty((t_n, k_n))
    for k, cn in enumerate(states):
        s = np.maximum(sd * math.sqrt(max(cn, 0.5) / copies), SD_FLOOR_ZERO) if cn != copies else sd
        ll[:, k] = _logpdf(r, cn / copies, s)
    lt = np.full((k_n, k_n), math.log(1e-9))
    for i in range(k_n):
        for j in range(k_n):
            if i == j:
                lt[i, j] = math.log(1 - P_ENTER) if states[i] == copies else math.log(1 - P_EXIT)
            elif states[i] == copies:
                lt[i, j] = math.log(P_ENTER / (k_n - 1))
            elif states[j] == copies:
                lt[i, j] = math.log(P_EXIT)
    v = np.array([math.log(1 - P_ENTER) if s == copies else math.log(P_ENTER / (k_n - 1)) for s in states]) + ll[0]
    back = np.zeros((t_n, k_n), int)
    for t in range(1, t_n):
        cand = v[:, None] + lt
        back[t] = cand.argmax(0)
        v = cand.max(0) + ll[t]
    path = np.zeros(t_n, int)
    path[-1] = int(v.argmax())
    for t in range(t_n - 1, 0, -1):
        path[t - 1] = back[t, path[t]]
    return states[path], ll, states


def segments(cal: Calibration, p: Person) -> list[dict[str, Any]]:
    """Every run of one copy-number state other than the expected one, per gene, with its score."""
    out = []
    for gene in cal.genes:
        idx = cal.gene_idx[gene]
        idx = idx[p.read[idx]]
        if not len(idx):
            continue
        copies = int(p.copies[idx[0]])
        st, ll, states = hmm(p.ratio[idx], p.sd[idx], copies)
        kn = int(np.where(states == copies)[0][0])
        t = 0
        while t < len(idx):
            if st[t] == copies:
                t += 1
                continue
            u = t
            while u + 1 < len(idx) and st[u + 1] == st[t]:
                u += 1
            k = int(np.where(states == st[t])[0][0])
            score = float((ll[t:u + 1, k] - ll[t:u + 1, kn]).sum() / math.log(10))
            ex = idx[t:u + 1]
            ranks = sorted(int(cal.rank[i]) for i in ex)
            out.append({
                "gene": gene, "chrom": str(cal.chrom[ex[0]]), "kind": "deletion" if st[t] < copies else "duplication",
                "copies": int(st[t]), "expected": copies, "exons": ex.tolist(), "ranks": ranks,
                "first_rank": ranks[0], "last_rank": ranks[-1], "n_exons": len(ex),
                "score": round(score, 2), "ratio": round(float(np.mean(p.ratio[ex])), 3),
                "whole_gene": len(ex) == len(idx), "start_pos": int(cal.cds_start[ex].min()),
                "end_pos": int(cal.cds_end[ex].max()),
            })  # fmt: skip
            t = u + 1
    return out


def level(seg: dict[str, Any]) -> str | None:
    """confident | weak | None (not reported). Rules: module docstring."""
    score, n = seg["score"], seg["n_exons"]
    if score >= SCORE_CONFIDENT and (n >= 2 or seg["whole_gene"]):
        return "confident"
    if (n == 1 and score >= SCORE_CONFIDENT) or (n >= 2 and score >= SCORE_WEAK):
        return "weak"
    return None


NOT_ASSESSED_ALL = ("single_exon_changes", "changes_inside_an_exon", "where_an_extra_copy_sits",
                    "balanced_rearrangements", "mosaic_changes", "outside_the_coding_exons", "small_variants")  # fmt: skip


def assess(cal: Calibration, p: Person, sex: str | None) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """One row per gene of the calibration, and the person-level checks."""
    segs = segments(cal, p)
    # a whole chromosome or arm changed (a mosaic or cell-line change): 3 or more genes of one chromosome changed in
    # one direction at SCORE_LARGE_SCALE is not read as exon-level changes
    by_dir: dict[tuple[str, str], set[str]] = {}
    for s in segs:
        if s["score"] >= SCORE_LARGE_SCALE:
            by_dir.setdefault((s["chrom"], s["kind"]), set()).add(s["gene"])
    large = {k: v for k, v in by_dir.items() if len(v) >= LARGE_SCALE_GENES}
    large_chroms = {c for c, _ in large}
    noisy = not p.noise <= NOISE_MAX
    x_mismatch = (sex == "male" and p.x_median is not None and p.x_median >= SEX_X_MAN_MAX) or (
        sex == "female" and p.x_median is not None and p.x_median <= SEX_X_WOMAN_MIN)
    rows = []
    for gene in cal.genes:
        idx = cal.gene_idx[gene]
        chrom = str(cal.chrom[idx[0]])
        order = idx[np.argsort(cal.rank[idx])]  # coding-exon rank order
        read = [i for i in order if p.read[i]]
        reasons: list[str] = []
        flags: list[str] = []
        if noisy:
            reasons.append("noisy_sample")
        if chrom in large_chroms:
            reasons.append("large_scale_change")
            flags += [f"large_scale_{kind}" for c, kind in large if c == chrom]
        if chrom == "chrX" and sex not in ("male", "female"):
            reasons.append("sex_unknown")
        elif chrom == "chrX" and x_mismatch:
            reasons.append("sex_chromosome_mismatch")
        if not read:
            reasons.append("no_readable_exons")
        unread = [i for i in order if not p.read[i]]
        if any(p.unread[i] == "mapq_below_panel" for i in unread):
            flags.append("exons_unread_in_this_file")
        if any(p.unread[i] != "mapq_below_panel" for i in unread):
            flags.append("exons_unread_in_every_file")
        events = []
        if not reasons:
            for s in segs:
                if s["gene"] != gene:
                    continue
                lv = level(s)
                if lv is None:
                    continue
                ev = {k: s[k] for k in ("kind", "first_rank", "last_rank", "n_exons", "ranks", "copies", "expected",
                                        "score", "ratio", "whole_gene", "start_pos", "end_pos")}  # fmt: skip
                ev["level"] = lv
                events.append(ev)
        if reasons:
            status = "no_call"
        elif any(e["level"] == "weak" for e in events):
            status = "low_confidence"
            for e in events:
                if e["level"] == "weak":
                    reasons.append("single_exon_event" if e["n_exons"] == 1 else "score_below_confident")
        else:
            status = "called"
        kinds = {e["kind"] for e in events}
        finding = "none" if status == "no_call" or not kinds else (
            "both" if len(kinds) == 2 else next(iter(kinds)))
        for e in events:
            if e["kind"] == "deletion" and e["copies"] == 0:
                flags.append("both_copies_lost" if e["expected"] == 2 else "only_copy_lost")
            if e["kind"] == "duplication":
                flags.append("duplication_position_unknown")
            if e["whole_gene"]:
                flags.append("whole_gene_event")
        rows.append({
            "gene": gene, "chrom": chrom,
            "expected_copies": None if chrom == "chrX" and sex not in ("male", "female") else int(p.copies[idx[0]]),
            "status": status, "finding": finding if status != "no_call" else None,
            "events": events if status != "no_call" else [],
            "n_exons": len(idx), "n_read": len(read),
            "exon_ranks": [int(cal.rank[i]) for i in order],
            "exon_ratios": [round(float(p.ratio[i]), 3) if p.read[i] else None for i in order],
            "unread_ranks": [int(cal.rank[i]) for i in unread],
            "unread_reasons": [p.unread[i] for i in unread],
            "reasons": list(dict.fromkeys(reasons)), "flags": list(dict.fromkeys(flags)),
            "not_assessed": list(NOT_ASSESSED_ALL),
            "noise": round(p.noise, 4), "size_factor": round(p.size_factor, 4),
        })  # fmt: skip
    person = {"noise": round(p.noise, 4), "size_factor": round(p.size_factor, 4),
              "x_median": None if p.x_median is None else round(p.x_median, 3), "noisy": noisy,
              "large_scale": sorted(f"{c}:{k}" for c, k in large), "sex_chromosome_mismatch": bool(x_mismatch)}  # fmt: skip
    return rows, person


def call(cal: Calibration, q20: np.ndarray, every: np.ndarray, sex: str | None) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """The rows for one person's counts against the calibration."""
    return assess(cal, person_view(cal, q20, every, sex), sex)


def sensitive_genes() -> set[str]:
    """Genes of the calibration whose repeat locus panels/repeats.yaml marks sensitive (FMR1): the carrier page hides
    their row, so the command's counts and the `sources` row leave them out."""
    from ..carrier import sensitive_repeat_genes

    return sensitive_repeat_genes() & set(calibration().genes)


# --------------------------------------------------------------------------- the lake table

SEGMENT_TYPE = ("STRUCT(kind VARCHAR, level VARCHAR, first_rank INTEGER, last_rank INTEGER, n_exons INTEGER, "
                "ranks INTEGER[], copies INTEGER, expected INTEGER, score DOUBLE, ratio DOUBLE, whole_gene BOOLEAN, "
                "start_pos BIGINT, end_pos BIGINT)")  # fmt: skip
SEGMENT_KEYS = ("kind", "level", "first_rank", "last_rank", "n_exons", "ranks", "copies", "expected", "score", "ratio",
                "whole_gene", "start_pos", "end_pos")  # fmt: skip
SCHEMA = [
    ("gene", "VARCHAR"), ("chrom", "VARCHAR"), ("transcript_id", "VARCHAR"), ("expected_copies", "INTEGER"),
    ("status", "VARCHAR"), ("finding", "VARCHAR"), ("segments", f"{SEGMENT_TYPE}[]"),
    ("n_exons", "INTEGER"), ("n_read", "INTEGER"), ("exon_ranks", "INTEGER[]"), ("exon_ratios", "DOUBLE[]"),
    ("unread_ranks", "INTEGER[]"), ("unread_reasons", "VARCHAR[]"), ("reasons", "VARCHAR[]"), ("flags", "VARCHAR[]"),
    ("not_assessed", "VARCHAR[]"), ("noise", "DOUBLE"), ("size_factor", "DOUBLE"), ("aligner", "VARCHAR"),
    ("method", "VARCHAR"), ("method_version", "VARCHAR"), ("calibration", "VARCHAR"),
]  # fmt: skip


def write_table(sample_id: str, rows: list[dict[str, Any]]) -> Path:
    import duckdb

    out_dir = staging.stage(LAKE / TABLE / f"sample={sample_id}")
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    for row in rows:
        vals = dict(row)
        vals["segments"] = [{k: s[k] for k in SEGMENT_KEYS} for s in row["segments"]]
        con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [vals[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return staging.publish(out_dir) / out.name


def call_reads(reads: str | Path, sex: str | None, cal: Calibration | None = None,
               ) -> tuple[list[dict[str, Any]], dict[str, Any], np.ndarray, np.ndarray]:
    """The `exon_copies` rows for one CRAM/BAM, the person-level checks and the two count vectors. The file's
    reference is not checked here; `build_exons` does that for a registered sample."""
    cal = cal or calibration()
    q20, every = counts_of(read_table(reads, cal), cal)
    rows, person = call(cal, q20, every, sex)
    transcripts = {str(g): str(t) for g, t in zip(cal.gene, cal.transcript)}
    for row in rows:
        row["segments"] = row.pop("events")
        row["transcript_id"] = transcripts[row["gene"]]
        row["method"], row["method_version"], row["calibration"] = METHOD, METHOD_VERSION, cal.label()
    return rows, person, q20, every


def build_exons(sample: Sample) -> dict[str, Any]:
    """Assess one registered sample from its CRAM; writes the lake table, data/results/exoncnv/<id>/ and a
    `sources` row."""
    from .callable import alignment_header, check_reference, reference_checksums

    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: exon copy number can only be read from reads.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    t0 = time.time()
    cal = calibration()
    header = alignment_header(sample.cram)
    chroms = check_reference(header, reference_checksums())
    missing = sorted(set(cal.chrom.tolist()) - set(chroms))
    if missing:
        raise RuntimeError(f"The alignment file has no {', '.join(missing)}, where list genes lie.")
    sex = (sample.sex or "").lower() or None
    sex = sex if sex in ("male", "female") else None
    rows, person, q20, every = call_reads(sample.cram, sex, cal)
    aligner = _aligner(sample.cram)
    for row in rows:
        row["aligner"] = aligner
    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    write_counts(out_dir / "counts.tsv", cal, q20, every)
    write_table(sample.id, rows)
    hidden = sensitive_genes()
    shown = [r for r in rows if r["gene"] not in hidden]  # counts never include a sensitive gene
    by_status = {s: sum(r["status"] == s for r in shown) for s in STATUSES}
    by_finding = {f: sum(r["finding"] == f for r in shown) for f in FINDINGS}
    seconds = round(time.time() - t0, 1)
    summary = {"sample": sample.id, "genes": len(shown), "exons": cal.n, "by_status": by_status,
               "by_finding": by_finding, "person": person, "aligner": aligner, "seconds": seconds}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps({**summary, "rows": rows}, indent=1, ensure_ascii=False))
    db.record_source(
        f"{TABLE}_{sample.id}", TABLE, version=f"{METHOD} {METHOD_VERSION}", source=sample.cram, n_rows=len(rows),
        details={"method": "fragments at mapping quality >= 20 per coding-exon window against a panel of public "
                           "genomes; per-gene hidden Markov model; segment score",
                 "calibration": cal.label(), "calibration_header": cal.header, "aligner": aligner, "sex": sex,
                 "by_status": by_status, "left_out_of_counts": sorted(hidden), "person": person,
                 "exons_read": int(sum(r["n_read"] for r in rows)), "exons": cal.n,
                 "rules": {"min_mapq": MIN_MAPQ, "score_confident": SCORE_CONFIDENT, "score_weak": SCORE_WEAK,
                           "noise_max": NOISE_MAX, "score_large_scale": SCORE_LARGE_SCALE,
                           "large_scale_genes": LARGE_SCALE_GENES, "min_unique_share": MIN_UNIQUE_SHARE},
                 "not_read": NOT_READ, "results_dir": str(out_dir), "seconds": seconds},
    )  # fmt: skip
    return summary


def _aligner(reads: Path) -> str | None:
    from .hba import aligner_of

    proc = subprocess.run(["samtools", "view", "-H", str(reads)], check=False, capture_output=True,
                          text=True, env=_local_env())  # fmt: skip
    return aligner_of(proc.stdout) if proc.returncode == 0 else None


# --------------------------------------------------------------------------- rebuilding the calibration


def lake_catalogue(shrink: float | None = None) -> Calibration:
    """The exon catalogue built from the lake's `cds` (the 113 list genes place the windows, the 108 read genes are
    kept), without statistics: what a first calibration, or one for a new Ensembl release, starts from."""
    import yaml

    from ..config import ROOT

    genes = [g["symbol"] for g in yaml.safe_load(
        (ROOT / "panels" / "carrier_screening.yaml").read_text(encoding="utf-8"))["genes"]]  # fmt: skip
    con = db.connect()
    try:
        return catalogue_from_lake(con, genes, keep=set(genes) - set(NOT_READ), shrink=shrink)
    finally:
        con.close()


def count_file(reads: str | Path, out: Path, cal: Calibration | None = None, from_lake: bool = False) -> dict[str, Any]:
    """`genomemo reads exons-count`: one alignment file's fragment counts per exon of the catalogue (the calibration
    file's, or with `from_lake` one built from the lake), the input of `calibrate`. Holds counts only, no call; the
    file's reference is the caller's to check."""
    cal = cal or (lake_catalogue() if from_lake else calibration())
    q20, every = counts_of(read_table(reads, cal), cal)
    write_counts(out, cal, q20, every)
    return {"exons": cal.n, "fragments_mapq20": int(q20.sum()), "out": str(out)}


def calibrate(listing: Path, out: Path, *, pipeline: str, from_lake: bool = False, shrink: float | None = None,
              ) -> dict[str, Any]:
    """`genomemo reads exons-calibrate`: the panel's statistics from count tables (one line per person of `listing`:
    path<TAB>male|female), written to `out` with a header of aggregate facts only (no sample id).

    The catalogue is the current calibration file's, or with `from_lake` a new one built from the lake's `cds`
    (the 113 list genes for the windows, the 108 read genes kept; `shrink` as in `window_of`)."""
    if from_lake:
        cat = lake_catalogue(shrink)
        window = "pad" if shrink is None else f"shrink {shrink}"
    else:
        cat = calibration()
        window = cat.header.get("window", "pad")
    paths, sexes = [], []
    for line in listing.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        path, sex = line.split("\t")[:2]
        if sex not in ("male", "female"):
            raise ValueError(f"{listing}: sex must be male or female, not {sex!r}")
        paths.append(Path(path))
        sexes.append(sex)
    if len(paths) < 20:
        raise ValueError(f"{len(paths)} count tables: the panel needs at least 20 people")
    counts = [read_counts(p, cat) for p in paths]
    stats = build_stats(cat, np.stack([c[0] for c in counts]), np.stack([c[1] for c in counts]), sexes)
    header = {
        "what": "exon copy-number calibration of genomemo.reads.exoncnv: per-exon statistics of a panel of public "
                "genomes, aggregate numbers only",
        "pipeline": pipeline, "reference": "GRCh38 (coordinates 1-based, closed)",
        "genomes": str(len(paths)), "women": str(sexes.count("female")), "men": str(sexes.count("male")),
        "built": date.today().isoformat(),
        "transcripts": "Ensembl canonical coding exons (MANE Select where it exists) of the lake's `cds` table",
        "window": window,
        "counting": f"fragments (read names) with a read at mapping quality >= {MIN_MAPQ} over the window; "
                    f"flags 0x{EXCLUDE_FLAGS:X} excluded",
        "rebuild": "genomemo reads exons-count --from-lake <cram> <counts.tsv> per person, then genomemo reads "
                   "exons-calibrate <list.tsv> --from-lake --pipeline <text> (list.tsv: path<TAB>male|female); "
                   "without --from-lake both keep this file's catalogue",
    }  # fmt: skip
    write_calibration(out, stats, header)
    return {"genomes": len(paths), "exons": stats.n, "readable": int(stats.readable.sum()), "out": str(out)}
