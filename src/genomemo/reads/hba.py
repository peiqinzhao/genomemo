"""Alpha-thalassaemia deletions in the HBA1/HBA2 cluster (chr16), read from the CRAM.

The common alpha-thalassaemia alleles are deletions. -α3.7 and -α4.2 remove one of the two alpha-globin
genes on a chromosome (alpha-plus); --SEA and the other "alpha-zero" deletions remove both. A small-variant
VCF does not show them. HBA2 and HBA1 lie in near-identical 4 kb duplication units (the X, Y and Z boxes),
so most reads over the genes get mapping quality 0, and a method that drops those reads sees nothing. This
step counts every read, whatever its mapping quality, over segments of the cluster, fits the copy numbers
with every pair of known arrangements, and looks for read pairs and split reads that cross the published
breakpoints of the two-gene deletions. One row per sample goes to the lake table `hba`; the scan and a
summary go to data/results/hba/<sample>/. No outside tool: samtools only.

Method
  scan        samtools reads chr16:100,001-300,000 from the CRAM with this project's FASTA (htslib looks a
              reference up only in a local cache, never online). Primary records only (flag 0xF04 left out:
              unmapped, secondary, QC-fail, duplicate, supplementary). Depth of aligned bases in 100 bp bins,
              every mapping quality counted. Read pairs on chr16 more than 2 kb apart and split reads (SA tag)
              that start in 140,001-200,000 are kept for the junction search.
  depth       segment depth over the median bin of the two flanks (100,001-140,000 and 190,001-300,000, which
              no assessed deletion reaches), divided by the same ratio's median in the calibration panel
              (CALIBRATION_PANEL), times the segment's copies in a person with no deletion. The Z boxes of
              HBA2 and HBA1 are one segment of four copies: an aligner places mapping-quality-0 reads at random
              between the two genes, and their sum does not depend on where it puts them.
  segments    GRCh38, 1-based, closed; placed with the reference's own homology map (HBA2 and HBA1 Z boxes
              172,006-173,615 and 175,810-177,426, identical in 25-mers with an offset of 3,804; X boxes
              169,499-170,143 and 173,756-174,400, offset 4,257) and the ITHANET breakpoints cited in
              HAPLOTYPES. Each lies wholly inside or wholly outside every assessed deletion:
                zeta_5 150,001-151,500  mu 165,601-169,400  a42 170,201-171,900 (deleted by -α4.2 only)
                z 172,401-173,200 + 176,201-177,000 (both genes)  a37 174,401-175,700 (deleted by -α3.7 only)
                theta_5 177,801-179,000  theta_3 180,701-182,200  sea_thai 182,401-183,200  sea 183,501-184,600
              Reported, not fitted: left 140,001-146,500 and right 185,001-185,900 (outside every deletion),
              zeta 154,601-157,000 and psi_zeta 157,501-158,500 + 161,001-162,200 (HBZ and HBZP1 vary in copy
              number between people), theta 179,101-180,300 (overlaps a deletion common in Africans at
              179.4-180.8 kb). Other stretches whose depth varies in people with no deletion are left out of
              every segment (the HBZ/HBZP1 homology at 152.7-154.4 and 162.9-165.2 kb, an indel polymorphism at
              159.8-160.8 kb, the tandem repeat at 186.0-187.3 kb).
  fit         eleven arrangements per chromosome (HAPLOTYPES) make 66 pairs; pairs with the same copy number in
              every segment are folded into the simplest (64 remain; αα/αα absorbs -α3.7/αααanti3.7 and
              -α4.2/αααanti4.2). Each fitted segment is scored with a normal distribution around the pair's
              expected copies: SD = the panel's robust SD x sqrt(max(expected, 0.5) / normal copies), widened by
              sqrt(36.8 / depth) below the panel's depth, at least 0.05. quality = 4.343 x the log-likelihood
              margin of the best pair over the next (Phred-like: 20 means 100 to 1).
  junctions   for a two-gene deletion known to the base: read pairs with one mate within 1 kb before the left
              breakpoint and the other within 1 kb after the right one, and split reads whose two parts end and
              start within 300 bp of them. Separately, read pairs at least 2.5 kb apart with mapping quality 20
              or more on both mates are grouped into clusters of three or more, each named after the deletion it
              fits (pairs between HBZ and HBZP1 would otherwise form clusters in most BWA-MEM alignments).

Rules (change them here, with a test in tests/test_reads_hba.py)
  no_call         no genotype is given, and the row is never read as four genes or "normal":
                  - flank depth below MIN_DEPTH (15);
                  - left flank over right flank outside FLANK_BALANCE (0.8-1.25): a larger copy-number change
                    next to the cluster leaves no reference (a parent and child in each of two families in the
                    validation, about 1.4: inherited, so most likely a real copy-number change in a flank);
                  - fewer than 5% of the reads in the Z boxes with mapping quality 0: the file was filtered by
                    mapping quality (validation files: 76-90% with DRAGEN, 26-45% with BWA-MEM);
                  - a fitted segment more than NO_CALL_Z (6) SD from the best pair: no assessed arrangement
                    explains the copy numbers.
  low_confidence  the best pair is given; each reason is listed in `reasons`:
                  - quality below MIN_QUALITY (20): `second_genotype` fits nearly as well;
                  - a fitted segment more than MAX_Z (3.5) SD from the best pair;
                  - a two-gene deletion known to the base with fewer than 2 junction reads (the type rests on
                    copy numbers alone);
                  - `--`: the copy numbers show both genes deleted on one chromosome, no junction read joins the
                    named type's breakpoints, and a read-pair cluster crosses the genes elsewhere; its
                    approximate ends are given;
                  - a read-pair cluster crossing both genes while the copy numbers show no such deletion;
                  - αα/αα with a read-pair cluster inside the duplication: a hint of -α3.7 on one chromosome and
                    αααanti3.7 on the other, which copy numbers cannot show (four genes either way);
                  - two changed chromosomes of which one is a triplication: the same copy numbers come from other
                    arrangements (both changes on one chromosome, a quadruplication);
                  - an arrangement not among the validation samples (--THAI, --FIL, --MEDI, --MEDII, -(α)20.5);
                  - no gene at all (the Hb Bart's pattern, almost never seen in a living adult).
  called          otherwise.
  genotype        the more severe arrangement first: "--SEA/αα", "-α3.7/αα", "αααanti3.7/αα", "αα/αα"; `--` is a
                  two-gene deletion of a type not named. `alpha_genes` counts functional genes (αα 2, -α 1,
                  -- 0, ααα 3); `changes` lists the changed chromosomes.
  clinical_class  from alpha_genes: 4 no_deletion_found, 5-6 extra_copies, 3 silent_carrier, 2 trait,
                  1 hbh_pattern, 0 bart_pattern. It describes the gene count, not a diagnosis. Two genes may be
                  --/αα or -α/-α: `alpha0_chromosomes` tells them apart, and an alpha-zero chromosome matters for
                  children whatever the class (two alpha-zero carriers: 1 in 4 per pregnancy of Hb Bart's
                  hydrops fetalis).
  αα/αα           means that none of the assessed deletions was found in what could be read; the row lists the
                  arrangements with the same copy numbers in `same_copy_numbers_as`.

Assessed: -α3.7, -α4.2, αααanti3.7, αααanti4.2 and --SEA (validated, below); --THAI, --FIL, --MEDI, --MEDII
and -(α)20.5 by copy number and, where the breakpoints are known to the base, by junction reads, but none of
them occurred in the validation, so they are at most low_confidence. --MEDI, --MEDII and -(α)20.5 have
breakpoints published only to a few hundred bases. Not assessed: NOT_ASSESSED (point mutations such as Hb
Constant Spring, Hb Quong Sze and Hb Westmead are in the small-variant VCF; see `genomemo rs`).

Small variants under a deletion (LOST, `copies_at`, `deletion_over`)
  Where one chromosome lacks a stretch, a small variant on the other chromosome has no reference reads beside
  it and a caller writes it as homozygous: one copy of the variant, not two. `genotype_sites` and the clinical
  screen therefore read the stretch as one copy when this module's row is `called` (a homozygous call becomes
  `hemi`, a heterozygous one is flagged as a likely artefact), and the screen names the combination: a variant
  opposite a chromosome with both genes deleted (three of four genes out: the genotype of non-deletional
  haemoglobin H disease) or opposite a single-gene deletion (two of four). A `low_confidence` row changes
  nothing and only adds a remark.
  LOST per arrangement (GRCh38 chr16): the published interval for the two-gene deletions; for -α3.7 and -α4.2,
  whose crossover lies somewhere inside a homology box, the stretch between the outermost positions where the
  check below had data: 173,384-176,044 for -α3.7 (the last exon of HBA2 with its stop codon and
  polyadenylation signal, where Hb Constant Spring, Quong Sze, Westmead and Pakse lie, to the start of HBA1's
  box) and 170,144-173,755 for -α4.2 (all of HBA2). Outside LOST nothing is claimed: the first two exons of
  HBA2 under -α3.7 are not covered (no heterozygous call there in carriers or in anyone else), nor is any
  stretch a triplication doubles.
  Checked 2026-12-07 on the DRAGEN 4.2.7 small-variant calls of 1000 Genomes people this module calls with
  the deletion on one chromosome, against 80 people it calls αα/αα (calls with FILTER PASS and GQ >= 20;
  `data/results/hba_validation/vcf_slices/`): inside LOST, 80 people with -α3.7/αα have 468 calls, none
  heterozygous (the 80 without a deletion: 162 heterozygous calls in 60 people); 14 with -α4.2/αα have 101,
  none heterozygous (288 in 74); 21 with --SEA/αα have 327, one heterozygous (1,278 in 77). Not checked: the
  other two-gene deletions (no carrier in the data), another variant caller, and whether a real carrier of a
  point variant opposite a deletion is read as described (none was looked for: the check is the absence of
  heterozygous calls).

Validation (2026-12-06; the per-sample answer key stays under data/results/hba_validation/)
  Public 1000 Genomes genomes only. DRAGEN's own HBA call (targeted.json of DRAGEN 4.2.7) was read for all
  3,202 people first, to choose 299: every person with a two-gene deletion, -α4.2, αααanti4.2 or no call in
  DRAGEN, and others enriched for East and South-East Asian and African groups. 482 more people completed
  191 trios. Reads: chr16 slices of the DRAGEN 4.2.7 CRAMs (30x Illumina, PCR-free); for 152 of the 299, the
  New York Genome Center's BWA-MEM 0.7.15 CRAMs of the same people; for 199 of the 299, Oxford Nanopore
  long reads (1KG_ONT_VIENNA, minimap2). Rules and thresholds were set on the 299; the 482 are held out.
  Counts are chromosomes unless samples are named.
  1. Long reads (orthogonal truth). A long read that crosses unique sequence on both sides of the genes
     (168,900 and 177,700) shows the arrangement by the number of read bases between them; two-gene
     deletions show as reads joining their two sides, their zygosity by reads running straight through.
     131 people had a long-read genotype (126 on both chromosomes, 5 on one; the other 68 had too few
     crossing reads). DRAGEN alignment: the exact genotype in 123 of 123 called and 2 of 3 low_confidence,
     and the 5 single chromosomes agree; -α3.7 61/61, -α4.2 1/1, αααanti3.7 14/14,
     αααanti4.2 2/2, --SEA 7/7, an unnamed two-gene deletion 1/1 (reported as `--`, low_confidence). One
     false call: αααanti3.7 in a person the long reads show as αα/αα, low_confidence at quality 1.3. BWA-MEM
     alignment (79 of these people): exact in 76 of 76 called and 2 of 2 low_confidence; -α3.7 39/39, -α4.2 1/1,
     αααanti3.7 8/8, αααanti4.2 2/2, --SEA 7/7, unnamed 1/1; no false call.
  2. Junction reads. Every --SEA call (22 people, in both alignments) had at least 4 read pairs and 8 split
     reads across the published breakpoints.
  3. Trios (consistency, a necessary condition only). 189 trios with no no_call member. In the 178 where
     all three are called, every child has one arrangement from each parent. Of the 11 with a low_confidence
     member, 9 fit the same way and 2 fit only when a "rare combination" is read as its other arrangement
     with the same copy numbers (both changes on one chromosome), which is the doubt those rows state.
     DRAGEN's caller: 1 error in the 187 it called. The parents carry 198 -α3.7, 27 αααanti3.7, 4 -α4.2
     and 3 --SEA chromosomes.
  4. DRAGEN's caller (another caller's opinion). Held-out 482: the same genotype in all 482 (475 called,
     7 low_confidence; 241 -α3.7 and 21 αααanti3.7 chromosomes; no -α4.2 or two-gene deletion among them).
     The 299: same genotype in 283 of the 291 DRAGEN called. Of the 8 differences, 3 are settled by long
     reads in this module's favour (DRAGEN calls with its own low-quality filters), 1 by a trio and DRAGEN's
     VCF (a two-gene deletion DRAGEN gives a parent whose child has neither of its alleles, and 10
     heterozygous PASS variants inside the deleted span), 3 are low_confidence here (one of them the false
     αααanti3.7 above, two without truth), and 1 is unexplained: a two-gene deletion DRAGEN calls PASS in a
     shallow genome (18x) where no segment shows a loss and no junction read exists. Of DRAGEN's 8 no-calls,
     4 are no_call here (the flank-balance rule; two families) and 4 are rare double changes (homozygous
     triplications, -α3.7 with αααanti4.2), all low_confidence.
  5. Aligner. The same 152 people aligned with DRAGEN and with BWA-MEM: the same genotype in 151; the one
     difference is low_confidence in both (the false αααanti3.7 above, called αα/αα on BWA-MEM). The status
     differs in 3 (called in one, low_confidence in the other). In 49 people with no deletion the segment
     ratios differ by at most 2.6% between the aligners, so one calibration serves both; in the 233 held-out
     people with no deletion they differ from the panel's by at most 2.5%.
  What would change with another pipeline: a file filtered by mapping quality (caught: no_call); another
  reference build or an alignment to ALT contigs over the cluster (check_reference requires this project's
  GRCh38 chr16; no GRCh38 ALT contig overlaps 100-300 kb); a library with stronger GC bias (PCR-amplified,
  other sequencing chemistries), which lowers the GC-rich genes against the flanks and was not tested: the SD
  rules would show it as low_confidence or no_call only if it moves a segment far enough; an aligner that does
  not write SA tags gives fewer junction reads (an exact-breakpoint deletion then falls to low_confidence).
  Not checked against assembled genomes (HPRC, HGSVC) or a laboratory method (gap-PCR, MLPA).

Cost for a 30x genome, measured on an 8-core laptop: under one second and about 110 MB of RAM (samtools
reads 200 kb of chr16); under 20 kB of results.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import time
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import combinations_with_replacement
from pathlib import Path
from typing import Any

from .. import db
from ..config import DATA, LAKE, REF_FASTA, Sample

TABLE = "hba"
RESULTS = DATA / "results" / "hba"
METHOD = "genomemo hba"
METHOD_VERSION = "1"

CHROM = "chr16"
# Reads are taken from WINDOW; depth is kept in BIN-sized bins. Coordinates are GRCh38, 1-based, closed.
WINDOW = (100_001, 300_000)
BIN = 100
# Depth is normalised by the median bin of these two stretches: no deletion assessed here reaches them.
FLANKS = ((100_001, 140_000), (190_001, 300_000))
# Read pairs and split reads that could cross a deletion are collected here.
LOCUS = (140_001, 200_000)
EXCLUDE_FLAGS = 0xF04  # unmapped, secondary, QC fail, duplicate, supplementary: one primary record per read
MIN_PAIR_SPAN = 2_000  # a pair whose mates lie further apart than this on chr16 may cross a deletion


@dataclass(frozen=True)
class Segment:
    name: str
    parts: tuple[tuple[int, int], ...]  # 1-based closed intervals, all on BIN boundaries
    copies: int = 2  # copies in a person with no deletion (the Z-box pair counts the two genes on each chromosome)
    what: str = ""
    fit: bool = True  # False: reported only; its copy number varies between people for other reasons


# Placed with the reference's own homology map (HBA2 and HBA1 each sit in a Z box, 172,006-173,615 and
# 175,810-177,426, identical in 25-mers with an offset of 3,804; X boxes 169,499-170,143 and 173,756-174,400,
# offset 4,257) and the deletion breakpoints of ITHANET (IthaGenes, NC_000016.10 names). Each segment lies
# wholly inside or wholly outside every assessed deletion, and leaves out stretches whose depth varies
# between people with no deletion (the HBZ/HBZP1 homology at 152.7-154.4 kb and 162.9-165.2 kb, a common
# length polymorphism at 159.8-160.8 kb, the tandem repeat at 186.0-187.3 kb).
SEGMENTS = (
    Segment("left", ((140_001, 146_500),), what="outside every assessed deletion", fit=False),
    Segment("zeta_5", ((150_001, 151_500),), what="between HBZ's upstream region and HBZ"),
    Segment("zeta", ((154_601, 157_000),), what="HBZ 3' part and downstream", fit=False),
    Segment("psi_zeta", ((157_501, 158_500), (161_001, 162_200)), what="around HBZP1", fit=False),
    Segment("mu", ((165_601, 169_400),), what="HBM 3' end and HBAP1"),
    Segment("a42", ((170_201, 171_900),), what="HBA2 upstream, between the X and Z boxes (-α4.2 only)"),
    Segment("z", ((172_401, 173_200), (176_201, 177_000)), copies=4,
            what="the HBA2 and HBA1 Z boxes together: the alpha genes"),
    Segment("a37", ((174_401, 175_700),), what="between HBA2 and HBA1, past the X box (-α3.7 only)"),
    Segment("theta_5", ((177_801, 179_000),), what="downstream of HBA1"),
    Segment("theta", ((179_101, 180_300),), what="upstream of HBQ1", fit=False),
    Segment("theta_3", ((180_701, 182_200),), what="HBQ1 and downstream"),
    Segment("sea_thai", ((182_401, 183_200),), what="deleted by --SEA and --THAI only"),
    Segment("sea", ((183_501, 184_600),), what="deleted by --SEA only"),
    Segment("right", ((185_001, 185_900),), what="outside every assessed deletion", fit=False),
)
SEGMENT_NAMES = tuple(s.name for s in SEGMENTS)
FIT_SEGMENTS = tuple(s for s in SEGMENTS if s.fit)


@dataclass(frozen=True)
class Haplotype:
    """One chromosome's arrangement of the cluster."""

    name: str  # usual notation
    genes: int  # functional alpha-globin genes on this chromosome
    kind: str  # normal | alpha_plus | alpha_zero | triplication
    deleted: tuple[str, ...] = ()  # segments with no copy
    extra: tuple[str, ...] = ()  # segments with two copies
    uncertain: tuple[str, ...] = ()  # segments the breakpoint's uncertainty leaves open (0 or 1 copy)
    z: int = 2  # Z boxes on this chromosome
    span: tuple[int, int] | None = None  # deleted interval, GRCh38, for the junction search
    exact: bool = False  # breakpoints known to the base
    source: str = ""


_ALL_DOUBLE = ("mu", "a42", "a37")
HAPLOTYPES = (
    Haplotype("αα", 2, "normal"),
    Haplotype("-α3.7", 1, "alpha_plus", deleted=("a37",), z=1, source="ITHANET 300: NG_000006.1:g.34164_37967del"),
    Haplotype("-α4.2", 1, "alpha_plus", deleted=("a42",), z=1, source="ITHANET 301: NC_000016.10:g.169818_174075del"),
    Haplotype("αααanti3.7", 3, "triplication", extra=("a37",), z=3, source="reciprocal of -α3.7"),
    Haplotype("αααanti4.2", 3, "triplication", extra=("a42",), z=3, source="reciprocal of -α4.2"),
    Haplotype("--SEA", 0, "alpha_zero", deleted=(*_ALL_DOUBLE, "theta_5", "theta", "theta_3", "sea_thai", "sea"),
              z=0, span=(165_401, 184_701), exact=True, source="ITHANET 309: NC_000016.10:g.165401_184701del"),
    Haplotype("--THAI", 0, "alpha_zero", deleted=("zeta_5", "zeta", "psi_zeta", *_ALL_DOUBLE, "theta_5", "theta",
                                                   "theta_3", "sea_thai"),
              z=0, span=(149_863, 183_312), exact=True, source="ITHANET 310: NC_000016.10:g.149863_183312del"),
    Haplotype("--FIL", 0, "alpha_zero", deleted=("zeta", "psi_zeta", *_ALL_DOUBLE, "theta_5", "theta", "theta_3"),
              z=0, span=(151_641, 182_316), exact=True, source="ITHANET 311: NC_000016.10:g.151641_182316del"),
    # Breakpoints known only to a few hundred bases (primer positions, restriction sites).
    Haplotype("--MEDI", 0, "alpha_zero", deleted=(*_ALL_DOUBLE, "theta_5", "theta"), z=0, span=(162_799, 180_340),
              source="ITHANET 312: 5' end 162,281-162,799, 3' end 180,340-180,685"),
    Haplotype("--MEDII", 0, "alpha_zero", deleted=("zeta_5", "zeta", "psi_zeta", *_ALL_DOUBLE, "theta_5"),
              uncertain=("theta",), z=0, span=(148_849, 179_044),
              source="ITHANET 313: 5' end 146,877-148,849, 3' end 179,044-180,293"),
    Haplotype("-(α)20.5", 0, "alpha_zero", deleted=("psi_zeta", *_ALL_DOUBLE), z=0, span=(157_337, 177_005),
              source="ITHANET 314: 5' end 157,041-157,337, 3' end 177,005-177,719"),
)  # fmt: skip
HAPLOTYPE = {h.name: h for h in HAPLOTYPES}
# The stretch a chromosome with each arrangement lacks, for reading small variants (docstring, "Small variants
# under a deletion"). GRCh38 chr16, closed.
LOST: dict[str, tuple[int, int]] = {
    "-α3.7": (173_384, 176_044),
    "-α4.2": (170_144, 173_755),
    **{h.name: h.span for h in HAPLOTYPES if h.kind == "alpha_zero" and h.span},
}
CLUSTER = (min(lo for lo, _ in LOST.values()), max(hi for _, hi in LOST.values()))


def _lacking(haplotypes: Sequence[str], start: int, end: int | None = None) -> list[Haplotype] | None:
    """The arrangements (of a person's two) that lack chr16:start-end entirely; None when the row does not
    name two known arrangements."""
    if len(haplotypes) != 2 or any(h not in HAPLOTYPE for h in haplotypes):
        return None
    end = start if end is None else end
    return [HAPLOTYPE[h] for h in haplotypes if h in LOST and LOST[h][0] <= start and end <= LOST[h][1]]


def copies_at(haplotypes: Sequence[str], start: int, end: int | None = None) -> int | None:
    """How many chromosomes of a person with these two arrangements still have chr16:start-end (2, 1 or 0).
    None when the arrangements are not two known ones. A triplication is not counted as a third copy."""
    lacking = _lacking(haplotypes, start, end)
    return None if lacking is None else 2 - len(lacking)


def deletion_over(haplotypes: Sequence[str], start: int, end: int | None = None) -> Haplotype | None:
    """The deletion on the other chromosome when exactly one of the two lacks chr16:start-end."""
    lacking = _lacking(haplotypes, start, end)
    return lacking[0] if lacking is not None and len(lacking) == 1 else None
NOT_ASSESSED = (
    ("deletions other than the named ones: one that removes both genes shows as copy numbers no named type explains "
    "(`--` with approximate breakpoints when read pairs cross it, otherwise no_call); a small one inside the "
    "cluster may be read as the nearest named type"),
    ("the -α3.7 subtypes (I, II, III) and the forms of -α4.2, which differ only in where inside the homology box "
    "the crossover lies"),
    ("-α3.7 or -α4.2 on one chromosome with the matching triplication on the other: the copy numbers are those of "
    "αα/αα (four genes either way); read pairs inside the duplication are reported as a hint"),
    "deletions of the upstream enhancer (HS-40, also called MCS-R2) that silence the cluster without removing a gene",
    ("point mutations and small indels (Hb Constant Spring, Hb Quong Sze, Hb Westmead and others): these are in the "
    "small-variant VCF"),
    "which chromosome carries which arrangement: inferred from the named types, not read from phased reads",
)  # fmt: skip


def segment_copies(h: Haplotype, seg: str) -> int | None:
    """Copies of a segment on one chromosome with arrangement h; None when its breakpoints leave it open."""
    if seg in h.uncertain:
        return None
    if seg == "z":
        return h.z
    if seg in h.deleted:
        return 0
    if seg in h.extra:
        return 2
    return 1


# --- reading the reads --------------------------------------------------------------------------

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass
class Scan:
    """What the reads of the window say: depth per bin and the reads that could cross a deletion."""

    bins: list[float]  # mean depth of each BIN, every read counted whatever its mapping quality
    pairs: list[tuple[int, int, int, int]]  # (leftmost mate start, other mate start, mapq, mate mapq or -1)
    splits: list[tuple[int, int, int, int]]  # (aligned start, aligned end, other part's start, its mapq)
    reads: int = 0
    aligner: str | None = None
    z_reads: int = 0  # primary reads starting in the Z-box segment
    z_mapq0: int = 0  # ... of which mapping quality 0 (placed at random between the two genes)


def _local_env() -> dict[str, str]:
    """htslib looks a reference up only in a local cache, never online: chr16 comes from this project's FASTA."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    return {**os.environ, "REF_PATH": local, "REF_CACHE": local}


def parse_reads(lines, window: tuple[int, int] = WINDOW) -> Scan:
    """SAM records (text lines) -> Scan. Depth counts aligned bases (M, =, X) of every primary record."""
    import numpy as np

    lo, hi = window
    n = hi - lo + 1
    diff = np.zeros(n + 1, dtype=np.int64)
    pairs: list[tuple[int, int, int, int]] = []
    splits: list[tuple[int, int, int, int]] = []
    count = z_reads = z_mapq0 = 0
    z_parts = SEGMENTS[SEGMENT_NAMES.index("z")].parts
    for line in lines:
        if not line or line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11 or f[2] != CHROM:
            continue
        flag, pos, mapq = int(f[1]), int(f[3]), int(f[4])
        if flag & EXCLUDE_FLAGS:
            continue
        count += 1
        if any(a <= pos <= b for a, b in z_parts):
            z_reads += 1
            z_mapq0 += mapq == 0
        ref = pos
        for length, op in _CIGAR.findall(f[5]):
            length = int(length)
            if op in "M=X":
                a, b = max(ref, lo), min(ref + length - 1, hi)
                if a <= b:
                    diff[a - lo] += 1
                    diff[b - lo + 1] -= 1
                ref += length
            elif op in "DN":
                ref += length
        if not LOCUS[0] <= pos <= LOCUS[1]:
            continue
        tlen = int(f[8]) if f[8].lstrip("-").isdigit() else 0
        mate_mapq = next((int(x[5:]) for x in f[11:] if x.startswith("MQ:i:")), -1)
        if flag & 1 and not flag & 8 and f[6] == "=" and tlen >= MIN_PAIR_SPAN and int(f[7]) <= LOCUS[1]:
            pairs.append((pos, int(f[7]), mapq, mate_mapq))
        for tag in f[11:]:
            if tag.startswith("SA:Z:"):
                for part in tag[5:].rstrip(";").split(";"):
                    sa = part.split(",")
                    if len(sa) >= 5 and sa[0] == CHROM:
                        splits.append((pos, ref - 1, int(sa[1]), int(sa[4])))
    depth = np.cumsum(diff)[:n]
    nb = n // BIN
    bins = depth[: nb * BIN].reshape(nb, BIN).mean(axis=1)
    return Scan(bins=[round(float(x), 3) for x in bins], pairs=pairs, splits=splits, reads=count,
                z_reads=z_reads, z_mapq0=z_mapq0)


def aligner_of(header_text: str) -> str | None:
    """'DRAGEN', 'BWA-MEM', 'minimap2' or another program name from the @PG lines; None when there are none."""
    names = [m.group(1) for m in re.finditer(r"^@PG\t.*?\bPN:([^\t\n]+)", header_text, re.MULTILINE)]
    ids = [m.group(1).strip() for m in re.finditer(r"^@PG\tID:([^\t\n]+)", header_text, re.MULTILINE)]
    for cand in names + ids:
        low = cand.lower()
        if "dragen" in low:
            return "DRAGEN"
        if low.startswith("bwa"):
            return "BWA-MEM" if "mem" in header_text.lower() else "BWA"
        if low.startswith("minimap2"):
            return "minimap2"
    tools = ("samtools", "picard", "markduplicates", "gatk", "bcftools", "sambamba", "biobambam", "htsjdk")
    rest = [c for c in names + ids if not c.lower().startswith(tools)]
    return rest[0] if rest else None


def scan_reads(reads: str, fasta: Path = REF_FASTA) -> Scan:
    """Read the window from a CRAM/BAM (a path or URL) with samtools; nothing is written."""
    from ..vcftools import require

    require("samtools")
    env = _local_env()
    region = f"{CHROM}:{WINDOW[0]}-{WINDOW[1]}"
    header = subprocess.run(["samtools", "view", "-H", reads], capture_output=True, text=True, env=env, check=True)
    proc = subprocess.Popen(["samtools", "view", "-F", str(EXCLUDE_FLAGS), "-T", str(fasta), reads, region],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)  # fmt: skip
    assert proc.stdout is not None
    scan = parse_reads(proc.stdout)
    err = proc.stderr.read() if proc.stderr else ""
    if proc.wait() != 0:
        raise RuntimeError(f"samtools could not read {region}:\n{err[-2000:]}")
    scan.aligner = aligner_of(header.stdout)
    return scan


# --- copy number per segment ---------------------------------------------------------------------


def _bin_index(start: int) -> int:
    return (start - WINDOW[0]) // BIN


def flank_depth(bins: list[float]) -> tuple[float, float, float]:
    """(median depth of the flank bins, of the left flank, of the right flank)."""
    import statistics

    sides = []
    for a, b in FLANKS:
        sides.append([bins[i] for i in range(_bin_index(a), _bin_index(b) + 1) if i < len(bins)])
    both = sides[0] + sides[1]
    return statistics.median(both), statistics.median(sides[0]), statistics.median(sides[1])


def segment_ratios(bins: list[float]) -> dict[str, float]:
    """Mean depth of each segment over the flank median (no calibration)."""
    flank = flank_depth(bins)[0]
    out = {}
    for s in SEGMENTS:
        vals = [bins[i] for a, b in s.parts for i in range(_bin_index(a), _bin_index(b) + 1)]
        out[s.name] = (sum(vals) / len(vals) / flank) if flank > 0 else float("nan")
    return out


def calibrate(ratio_sets: list[dict[str, float]]) -> dict[str, tuple[float, float]]:
    """Per segment (median ratio, robust SD of the copy number) over samples with no deletion."""
    import statistics

    out = {}
    for s in SEGMENTS:
        vals = sorted(r[s.name] for r in ratio_sets)
        med = statistics.median(vals)
        cns = [s.copies * v / med for v in vals]
        mad = statistics.median(abs(c - s.copies) for c in cns)
        out[s.name] = (round(med, 4), round(1.4826 * mad, 4))
    return out


def copy_numbers(bins: list[float], calibration: dict[str, tuple[float, float]]) -> dict[str, float]:
    ratios = segment_ratios(bins)
    return {s.name: round(s.copies * ratios[s.name] / calibration[s.name][0], 3) for s in SEGMENTS}


# --- the genotype that fits ----------------------------------------------------------------------


@dataclass(frozen=True)
class Genotype:
    haps: tuple[Haplotype, Haplotype]  # the more severe first
    expected: dict[str, tuple[int, ...]]  # possible copy numbers per segment (two when a breakpoint is open)
    same_as: tuple[str, ...] = ()  # other genotypes with the same copy numbers everywhere

    @property
    def name(self) -> str:
        return f"{self.haps[0].name}/{self.haps[1].name}"

    @property
    def genes(self) -> int:
        return self.haps[0].genes + self.haps[1].genes


_SEVERITY = {"alpha_zero": 0, "alpha_plus": 1, "triplication": 2, "normal": 3}


def _order(h1: Haplotype, h2: Haplotype) -> tuple[Haplotype, Haplotype]:
    key = [h.name for h in HAPLOTYPES]
    rank_of = {name: i for i, name in enumerate(key)}
    return tuple(sorted((h1, h2), key=lambda h: (_SEVERITY[h.kind], rank_of.get(h.name, len(key)))))  # type: ignore[return-value]


def all_genotypes() -> list[Genotype]:
    """Every pair of arrangements; pairs that give the same copy numbers everywhere are folded into the
    simplest one (fewest changed chromosomes), which lists the others in `same_as`."""
    out: dict[tuple, Genotype] = {}
    pairs = sorted(combinations_with_replacement(HAPLOTYPES, 2),
                   key=lambda p: (sum(h.kind != "normal" for h in p), [HAPLOTYPES.index(h) for h in p]))  # fmt: skip
    for h1, h2 in pairs:
        exp = {}
        for s in SEGMENT_NAMES:
            a, b = segment_copies(h1, s), segment_copies(h2, s)
            opts_a = (0, 1) if a is None else (a,)
            opts_b = (0, 1) if b is None else (b,)
            exp[s] = tuple(sorted({x + y for x in opts_a for y in opts_b}))
        key = tuple(exp[s] for s in SEGMENT_NAMES)
        g = Genotype(_order(h1, h2), exp)
        if key in out:
            first = out[key]
            out[key] = Genotype(first.haps, first.expected, (*first.same_as, g.name))
        else:
            out[key] = g
    return list(out.values())


def _sigma(sd: float, expected: int, copies: int, scale: float) -> float:
    return max(0.05, sd * math.sqrt(max(expected, 0.5) / copies) * scale)


def score(g: Genotype, cn: dict[str, float], calibration: dict[str, tuple[float, float]],
          scale: float = 1.0) -> tuple[float, dict[str, float]]:  # fmt: skip
    """(log-likelihood, z-score per segment) of the observed copy numbers under genotype g."""
    ll, zs = 0.0, {}
    for s in FIT_SEGMENTS:
        best = None
        for e in g.expected[s.name]:
            z = (cn[s.name] - e) / _sigma(calibration[s.name][1], e, s.copies, scale)
            if best is None or abs(z) < abs(best):
                best = z
        zs[s.name] = round(best, 2)
        ll -= 0.5 * best * best
    return ll, zs


def rank(cn: dict[str, float], calibration: dict[str, tuple[float, float]], scale: float = 1.0):
    """Genotypes by fit, best first: [(log-likelihood, genotype, z-scores)]."""
    scored = [(*score(g, cn, calibration, scale), g) for g in all_genotypes()]
    scored.sort(key=lambda t: -t[0])
    return [(ll, g, zs) for ll, zs, g in scored]


# --- reads across a breakpoint -------------------------------------------------------------------

# Where each breakpoint may lie (GRCh38; one position when it is known to the base). Sources as in HAPLOTYPES.
BREAKPOINTS = {
    "--SEA": ((165_401, 165_401), (184_701, 184_701)),
    "--THAI": ((149_863, 149_863), (183_312, 183_312)),
    "--FIL": ((151_641, 151_641), (182_316, 182_316)),
    "--MEDI": ((162_281, 162_799), (180_340, 180_685)),
    "--MEDII": ((146_877, 148_849), (179_044, 180_293)),
    "-(α)20.5": ((157_041, 157_337), (177_005, 177_719)),
}
PAIR_REACH = 1_000  # a mate that crosses a junction starts at most this far from it (insert size)
SPLIT_SLACK = 300  # alignments around a junction end or start this close to the published breakpoint
MIN_JUNCTION_READS = 2
# Pairs counted in a cluster must be placed with confidence: otherwise the HBZ/HBZP1 paralogs (152.7-154.4 kb
# and 162.9-165.2 kb) give BWA-MEM clusters of pairs with one mate in each copy in most people.
CLUSTER_MAPQ = 20


def junction_support(scan: Scan, hap: str) -> dict[str, int]:
    """Read pairs and split reads that join the two sides of a named deletion."""
    (l_lo, l_hi), (r_lo, r_hi) = BREAKPOINTS[hap]
    span = r_lo - l_hi
    pairs = sum(1 for pos, mate, *_ in scan.pairs
                if l_lo - PAIR_REACH <= pos <= l_hi + 200 and r_lo - 200 <= mate <= r_hi + PAIR_REACH
                and mate - pos >= span - 2 * PAIR_REACH)  # fmt: skip
    splits = 0
    for start, end, other, _ in scan.splits:
        left_part = l_lo - SPLIT_SLACK <= end <= l_hi + SPLIT_SLACK and r_lo - SPLIT_SLACK <= other <= r_hi + SPLIT_SLACK
        right_part = r_lo - SPLIT_SLACK <= start <= r_hi + SPLIT_SLACK and l_lo - 200 - PAIR_REACH <= other <= l_hi
        splits += left_part or right_part
    return {"pairs": pairs, "splits": splits}


def pair_clusters(scan: Scan, min_reads: int = 3, min_span: int = 2_500) -> list[dict[str, int]]:
    """Groups of read pairs whose mates lie unusually far apart on the same strand order (a deletion's
    signature): each as {left, right, reads}, left = the furthest mate start before the gap, right = the
    nearest after it (both approximate the breakpoints from inside)."""
    pts = sorted((p, m) for p, m, mq, mmq in scan.pairs
                 if m - p >= min_span and mq >= CLUSTER_MAPQ and (mmq < 0 or mmq >= CLUSTER_MAPQ))
    clusters: list[list[tuple[int, int]]] = []
    for p, m in pts:
        for c in clusters:
            if abs(p - c[-1][0]) <= PAIR_REACH and abs(m - c[0][1]) <= 2 * PAIR_REACH:
                c.append((p, m))
                break
        else:
            clusters.append([(p, m)])
    return [{"left": max(p for p, _ in c), "right": min(m for _, m in c), "reads": len(c)}
            for c in clusters if len(c) >= min_reads]  # fmt: skip


# --- the call ------------------------------------------------------------------------------------

# Median depth ratio of each segment to the flanks, and the robust SD of its copy number, in people with no
# deletion: CALIBRATION_PANEL. Aggregate numbers only. People with no deletion aligned with BWA-MEM give ratios
# within 2.6% of DRAGEN's (see the module docstring), so one table serves both aligners.
CALIBRATION: dict[str, tuple[float, float]] = {
    "left": (0.9656, 0.0843),
    "zeta_5": (0.9774, 0.1386),
    "zeta": (1.0228, 0.1021),
    "psi_zeta": (1.0031, 0.1313),
    "mu": (1.0937, 0.09),
    "a42": (0.9874, 0.1231),
    "z": (1.1995, 0.3304),
    "a37": (0.99, 0.1725),
    "theta_5": (1.0595, 0.1508),
    "theta": (1.0072, 0.1614),
    "theta_3": (1.2378, 0.14),
    "sea_thai": (1.0509, 0.1529),
    "sea": (0.9095, 0.1881),
    "right": (1.0151, 0.209),
}
CALIBRATION_PANEL = "139 public 1000 Genomes genomes (DRAGEN 4.2.7, 30x) that DRAGEN calls aa/aa"
PANEL_DEPTH = 36.8  # median flank depth of the panel; shallower samples get proportionally wider noise
MIN_DEPTH = 15.0
# Reads in the identical HBA2/HBA1 stretches get mapping quality 0 (DRAGEN: 76-90% of them in the validation,
# BWA-MEM: 26-45%). A file with almost none was filtered by mapping quality and has lost them.
MIN_MAPQ0_SHARE = 0.05
FLANK_BALANCE = (0.8, 1.25)  # left flank depth over right flank depth
MIN_QUALITY = 20.0  # Phred-scaled margin of the best genotype over the next one
MAX_Z = 3.5  # a fitted segment further than this from the call makes it low_confidence
NO_CALL_Z = 6.0  # ... further than this, and no assessed genotype explains the pattern
# Arrangements seen in the validation with orthogonal (long-read) evidence; others are at most low_confidence.
VALIDATED = ("αα", "-α3.7", "-α4.2", "αααanti3.7", "αααanti4.2", "--SEA")
OTHER_DOUBLE = "--"  # a two-gene deletion whose read pairs match none of the named types
GENE_SPAN = (169_400, 177_800)  # the duplicated part of the cluster, X box of HBA2 to the end of HBA1's Z box

STATUSES = {
    "called": "one genotype fits, with a clear margin over the next, and nothing in the reads contradicts it",
    "low_confidence": "a genotype fits best, but something leaves it open (the reasons say what)",
    "no_call": "no genotype is given: too little depth, an uneven depth reference, or a copy-number pattern "
               "that none of the assessed arrangements explains",
}  # fmt: skip
CLASSES = {
    "no_deletion_found": "four alpha-globin genes: none of the assessed deletions was found",
    "extra_copies": "five or six alpha-globin genes (a triplication): no deletion found",
    "silent_carrier": "three functional genes",
    "trait": "two functional genes",
    "hbh_pattern": "one functional gene: the pattern of HbH disease",
    "bart_pattern": "no functional gene: the pattern of Hb Bart's hydrops",
}


def interpret(haps: list[Haplotype]) -> dict[str, Any]:
    genes = sum(h.genes for h in haps)
    kinds = [h.kind for h in haps]
    if genes >= 5:
        cls = "extra_copies"
    elif genes == 4:
        cls = "no_deletion_found"
    else:
        cls = {3: "silent_carrier", 2: "trait", 1: "hbh_pattern", 0: "bart_pattern"}[genes]
    return {"alpha_genes": genes, "clinical_class": cls, "alpha0_chromosomes": kinds.count("alpha_zero"),
            "alpha_plus_chromosomes": kinds.count("alpha_plus"),
            "triplication_chromosomes": kinds.count("triplication")}  # fmt: skip


def _named_for(cluster: dict[str, int]) -> str | None:
    """The named two-gene deletion a read-pair cluster fits (its mates stop short of the breakpoints)."""
    for name, ((l_lo, l_hi), (r_lo, r_hi)) in BREAKPOINTS.items():
        if l_lo - PAIR_REACH <= cluster["left"] <= l_hi + 200 and r_lo - 200 <= cluster["right"] <= r_hi + PAIR_REACH:
            return name
    return None


def _fmt(x: float) -> str:
    return f"{x:,.0f}"


def assess(scan: Scan, calibration: dict[str, tuple[float, float]] | None = None) -> dict[str, Any]:
    """The `hba` row (without sample and provenance) for one sample's scan, by the module's rules."""
    calibration = calibration or CALIBRATION
    flank, left, right = flank_depth(scan.bins)
    balance = round(left / right, 3) if right > 0 else None
    row: dict[str, Any] = {
        "status": "no_call", "genotype": None, "haplotypes": [], "changes": [], "alpha_genes": None,
        "clinical_class": None,
        "alpha0_chromosomes": None, "alpha_plus_chromosomes": None, "triplication_chromosomes": None,
        "reasons": [], "quality": None, "second_genotype": None, "same_copy_numbers_as": [],
        "segments": list(SEGMENT_NAMES), "copy_numbers": [], "expected": [], "z_scores": [],
        "junctions": [], "pair_clusters": [], "flank_depth": round(flank, 2), "flank_balance": balance,
        "aligner": scan.aligner, "assessed": [h.name for h in HAPLOTYPES],
        "not_assessed": list(NOT_ASSESSED),
    }  # fmt: skip
    reasons: list[str] = row["reasons"]
    clusters = pair_clusters(scan)
    row["pair_clusters"] = [f"{_fmt(c['left'])}-{_fmt(c['right'])}: {c['reads']} read pairs"
                            + (f" ({_named_for(c)})" if _named_for(c) else "") for c in clusters]  # fmt: skip
    if flank < MIN_DEPTH:
        reasons.append(f"depth around the cluster is {flank:.1f}, below {MIN_DEPTH:g}")
        return row
    if scan.z_reads >= 50 and scan.z_mapq0 < MIN_MAPQ0_SHARE * scan.z_reads:
        reasons.append(f"only {scan.z_mapq0} of {scan.z_reads} reads in HBA2 and HBA1 have mapping quality 0: the file "
                       "looks filtered by mapping quality, and the genes' copy numbers cannot be read from it")  # fmt: skip
        return row
    cn = copy_numbers(scan.bins, calibration)
    row["copy_numbers"] = [cn[s] for s in SEGMENT_NAMES]
    if balance is None or not FLANK_BALANCE[0] <= balance <= FLANK_BALANCE[1]:
        reasons.append(f"the depth on the two sides of the cluster differs ({balance} left over right): a larger "
                       "copy-number change nearby leaves no reliable reference")  # fmt: skip
        return row
    scale = max(1.0, math.sqrt(PANEL_DEPTH / flank))
    ranked = rank(cn, calibration, scale)
    (ll1, best, z1), (ll2, second, _) = ranked[0], ranked[1]
    row["expected"] = ["|".join(str(e) for e in best.expected[s]) for s in SEGMENT_NAMES]
    row["z_scores"] = [z1.get(s) for s in SEGMENT_NAMES]
    off = [s for s in FIT_SEGMENTS if abs(z1[s.name]) > MAX_Z]
    off_text = [f"{s.name} ({s.what}) reads {cn[s.name]:.2f} copies where {row['expected'][SEGMENT_NAMES.index(s.name)]} "
                f"fits" for s in off]  # fmt: skip
    if any(abs(z1[s.name]) > NO_CALL_Z for s in off):
        reasons.append("a copy-number pattern none of the assessed arrangements explains: " + "; ".join(off_text))
        return row
    haps = list(best.haps)
    # Reads across the breakpoints of a two-gene deletion.
    for i, h in enumerate(haps):
        if h.kind != "alpha_zero":
            continue
        js = junction_support(scan, h.name)
        row["junctions"].append(f"{h.name}: {js['pairs']} read pairs, {js['splits']} split reads")
        if js["pairs"] + js["splits"] >= MIN_JUNCTION_READS:
            continue
        other = [c for c in clusters if c["left"] < GENE_SPAN[0] and c["right"] > GENE_SPAN[1] and not _named_for(c)]
        if other:
            c = max(other, key=lambda c: c["reads"])
            haps[i] = Haplotype(OTHER_DOUBLE, 0, "alpha_zero", z=0)
            reasons.append(f"the copy numbers show a deletion of both genes, but its read pairs join about "
                           f"{_fmt(c['left'])} and {_fmt(c['right'])}, which is none of the named types")  # fmt: skip
        elif h.exact:
            reasons.append(f"no read pair or split read joins the published breakpoints of {h.name}: the type is "
                           "inferred from copy numbers alone")  # fmt: skip
    called_zero = any(h.kind == "alpha_zero" for h in haps)
    changed = any(h.kind in ("alpha_plus", "triplication") for h in haps)
    for c in clusters:
        if c["left"] < GENE_SPAN[0] and c["right"] > GENE_SPAN[1] and not called_zero:
            reasons.append(f"{c['reads']} read pairs join {_fmt(c['left'])} and {_fmt(c['right'])}, a deletion of both "
                           "genes that the copy numbers do not show")  # fmt: skip
        elif GENE_SPAN[0] <= c["left"] and c["right"] <= GENE_SPAN[1] and not changed and not called_zero:
            reasons.append(f"{c['reads']} read pairs inside the HBA2-HBA1 duplication ({_fmt(c['left'])}-"
                           f"{_fmt(c['right'])}) hint at a rearranged copy, for example -α3.7 on one chromosome and "
                           "a triplication on the other, which copy numbers alone cannot show")  # fmt: skip
    quality = round(4.343 * (ll1 - ll2), 1)
    if quality < MIN_QUALITY:
        reasons.append(f"another genotype fits nearly as well: {second.name} (margin {quality:g}, "
                       f"{MIN_QUALITY:g} needed)")  # fmt: skip
    if off:
        reasons.append("copy numbers between the expected values: " + "; ".join(off_text))
    if sum(h.kind != "normal" for h in haps) == 2 and any(h.kind == "triplication" for h in haps):
        reasons.append("a rare combination: the same copy numbers also come from other arrangements (for example "
                       "both changes on one chromosome, or a quadruplication), which short reads cannot tell apart")  # fmt: skip
    if sum(h.genes for h in haps) == 0:
        reasons.append("no alpha-globin gene on either chromosome is the pattern of Hb Bart's hydrops, which a living "
                       "adult almost never has: check that the file belongs to this person and covers chr16")  # fmt: skip
    for h in haps:
        if h.name not in VALIDATED and h.name != OTHER_DOUBLE:
            reasons.append(f"{h.name} was not among the validation samples" + ("" if h.exact else
                           "; its breakpoints are published only to a few hundred bases"))  # fmt: skip
    haps = list(_order(*haps))
    row.update(genotype=f"{haps[0].name}/{haps[1].name}", haplotypes=[h.name for h in haps], quality=quality,
               changes=[h.name for h in haps if h.kind != "normal"],
               second_genotype=second.name, same_copy_numbers_as=list(best.same_as), **interpret(haps))  # fmt: skip
    row["status"] = "low_confidence" if reasons else "called"
    return row


# --- the command ---------------------------------------------------------------------------------

SCHEMA = [
    ("status", "VARCHAR"), ("genotype", "VARCHAR"), ("haplotypes", "VARCHAR[]"), ("changes", "VARCHAR[]"),
    ("alpha_genes", "INTEGER"), ("clinical_class", "VARCHAR"), ("alpha0_chromosomes", "INTEGER"),
    ("alpha_plus_chromosomes", "INTEGER"), ("triplication_chromosomes", "INTEGER"), ("reasons", "VARCHAR[]"),
    ("quality", "DOUBLE"), ("second_genotype", "VARCHAR"), ("same_copy_numbers_as", "VARCHAR[]"),
    ("segments", "VARCHAR[]"), ("copy_numbers", "DOUBLE[]"), ("expected", "VARCHAR[]"), ("z_scores", "DOUBLE[]"),
    ("junctions", "VARCHAR[]"), ("pair_clusters", "VARCHAR[]"), ("flank_depth", "DOUBLE"),
    ("flank_balance", "DOUBLE"), ("aligner", "VARCHAR"), ("assessed", "VARCHAR[]"), ("not_assessed", "VARCHAR[]"),
    ("method", "VARCHAR"), ("method_version", "VARCHAR"), ("calibration", "VARCHAR"),
]  # fmt: skip


def call_reads(reads: str | Path, fasta: Path = REF_FASTA) -> tuple[dict[str, Any], Scan]:
    """The `hba` row for one CRAM/BAM (a path, or a URL samtools can read with its index), and the scan it
    rests on. The file's reference is not checked here; `build_hba` does that for a registered sample."""
    scan = scan_reads(str(reads), fasta)
    row = assess(scan)
    row.update(method=METHOD, method_version=METHOD_VERSION, calibration=CALIBRATION_PANEL)
    return row, scan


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


def build_hba(sample: Sample) -> dict[str, Any]:
    """Assess one registered sample from its CRAM; writes the lake table, data/results/hba/<id>/ and a
    `sources` row."""
    from dataclasses import asdict

    from .callable import alignment_header, check_reference, reference_checksums

    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: there are no reads to look for deletions in.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    t0 = time.time()
    chroms = check_reference(alignment_header(sample.cram), reference_checksums())
    if CHROM not in chroms:
        raise RuntimeError(f"The alignment file has no {CHROM}, where HBA1 and HBA2 lie.")
    row, scan = call_reads(sample.cram)
    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    (out_dir / "scan.json").write_text(json.dumps(asdict(scan)))
    write_table(sample.id, row)
    summary = {"sample": sample.id, **{k: row[k] for k, _ in SCHEMA if k not in ("assessed", "not_assessed")},
               "seconds": round(time.time() - t0, 1)}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"hba_{sample.id}", TABLE, version=f"{METHOD} {METHOD_VERSION}", source=sample.cram, n_rows=1,
        details={"method": "depth over 14 segments of chr16:100,001-300,000 (every read, any mapping quality), "
                           "read pairs and split reads across the published breakpoints",
                 "calibration": CALIBRATION_PANEL, "aligner": row["aligner"], "status": row["status"],
                 "rules": {"min_depth": MIN_DEPTH, "flank_balance": list(FLANK_BALANCE), "min_quality": MIN_QUALITY,
                           "max_z": MAX_Z, "no_call_z": NO_CALL_Z, "min_junction_reads": MIN_JUNCTION_READS},
                 "breakpoints": "ITHANET (IthaGenes), NC_000016.10", "results_dir": str(out_dir)},
    )  # fmt: skip
    return summary
