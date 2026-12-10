"""CYP21A2 (21-hydroxylase; congenital adrenal hyperplasia) from the reads: copy number, and leads to carrier status.

CYP21A2 sits in RCCX, a ~32 kb unit (C4, CYP21, TNX, plus a stretch of the next gene) that most chromosomes carry
twice: module 1 with the pseudogene CYP21A1P, module 2 with CYP21A2 (GRCh38: 32,098 bp, 99.23% identical). A
chromosome can carry one to four units, and most disease alleles are pieces of the pseudogene copied into the gene
(conversions) or units fused across the two genes (30-kb deletions that leave a chimera). A small-variant VCF cannot
see either, which is why this gene was "always not assessable". This module reads it from the sample's own CRAM. Copy
number is the solid part; every carrier reading is a lead (a hint only), never a carrier result.

Method (one region query: chr6:31,880,001-32,150,000, plus a read count in the RCCX window of each GRCh38 MHC ALT
contig the file has; samtools and Python only)
  1. Depth. 100-bp bins of aligned bases of every primary read, whatever its mapping quality. Each segment of the unit
     (WHR1B, C4 without its HERV-K stretch, CYP21, TNX, the HERV-K stretch) is read with its module-1 counterpart,
     because an aligner may put a read that fits both on either. copies = 4 x (2 x segment depth / flank depth) /
     calibration median, where the median comes from people with two units on each chromosome in their assemblies:
     one calibration per validated aligner (DRAGEN 78 people, BWA-MEM 10; `CALIBRATIONS`, aggregate numbers only).
  2. Sites (`cyp21a2_sites.tsv`, 179 rows, aggregate and sample-independent): the 88 bases that differ between the two
     genes in GRCh38 (PSVs), with how often each tells the copies apart in the assemblies of the development half
     (`share_gene`, `share_pseudo`; reliable when both are 95% or more: 52 of 88), and 91 ClinVar P/LP SNVs of the
     gene that are not PSVs. Disease PSVs carry their ClinVar record (release CLINVAR_RELEASE, names on
     NM_000500.9), legacy names copied from the ClinVar record's own aliases and EMQN's phenotype label (Baumgartner-
     Parzer et al. 2020, PMID 32616876, Table 6). Each read's base at each site is counted on both loci, and each read
     pair keeps the sites it shows.
  3. Gene-like copies g: for each block of 3 or more reliable non-disease PSVs (upstream promoter, intron 2, exons 4-6)
     the number of copies k in 0..T that best explains the gene-base reads (binomial with p = k/T, clipped 0.005-0.995,
     log-likelihood divided by the over-dispersion PHI = 1.1); g = the highest block. A chimera's gene part counts.
  4. A variant copy, three ways:
     - a dip: at a reliable disease PSV the gene-base copies k fall below g with a log10 likelihood ratio (k against g)
       of 3.5 or more; v = g - k. The four promoter sites c.-126, c.-113, c.-110, c.-103 are one change (named
       PROMOTER_NAME): the strongest of their four single-site fits and one fit over read pairs (a pair showing any
       pseudogene base there is a converted promoter) is taken, so a cluster is reported once.
     - placed: at c.92, c.844, c.955, c.1069 (pseudogene copies often carry the gene base there) and at a non-PSV P/LP
       SNV seen in 3 or more reads, read pairs are put on a gene copy by a usable anchor within 600 bases (a gene-base
       read at an anchor where pseudogene copies carry the pseudogene base, and no pseudogene-base read at an anchor
       where gene copies carry the gene base). An anchor is usable only when this person's own copies at it agree with
       g. With 6 or more pairs on gene copies, 3 or more of them with the variant, and a share of at least half a gene
       copy, v is the likelihood fit over 0..g (the same over-dispersion); it counts when v beats 0 by 3.5 or more.
     - none: variant reads that could not be placed (`variant_unplaced`), a share too small to count
       (`variant_placement_weak`), a dip of 2 to 3.5 (`weak_dip`). These never make a variant copy.
  5. The reading (phase is never assumed): free = g - the largest v.
       g >= 3 and a variant copy        cannot_tell (flag variant_beside_two_or_more_gene_like_copies: the variant may
                                        sit beside an intact copy on the same chromosome, or be a carrier allele)
       free == 0                        no_intact_copy_pattern (always low_confidence)
       two variant tracts and g == 2    cannot_tell (flag variant_tracts_phase_unknown)
       free == 1 and g <= 2             carrier_pattern
       otherwise                        none_seen, made cannot_tell by any unplaced or weak-share variant.
     No intact copy needs that no read shows the gene's base where the variant is (a dip to k = 0), or that no pair on
     a gene copy does (a placed v = g), and that the reading beats one copy left by 3.5; otherwise the variant is
     `variant_copies_uncertain` and the reading cannot_tell.

Rules (change them here, with a test in tests/test_reads_cyp21a2.py)
  status   no_call: flank depth below 15 (`flank_depth_low`), flank balance outside 0.8-1.25 (`flank_balance`), under
           5% of the reads over the two CYP21 copies at mapping quality 0 (`mapq_filtered`: a file filtered by mapping
           quality), more than 5% of the RCCX reads on MHC ALT contigs (`reads_on_alt_contig`), no block with reads
           (`no_block`). A no_call row carries no copy number and no finding. Not run at all (an error, nothing
           written): no CRAM, a missing file, no samtools, a file on another reference (`callable.check_reference`:
           chromosome lengths and checksums), no chr6, an MHC ALT contig whose length is not GRCh38's (its sequence is
           never read, so its length is the check).
           low_confidence: any reason in `reasons` (copy_number_between_integers: more than 0.3 from the integer;
           copy_number_below_two; aligner_not_validated; gene_like_copies_uncertain: the block's margin under 3;
           weak_dip; variant_unplaced; variant_placement_weak; variant_copies_uncertain; no_intact_copy_pattern).
           called: no reason. Flags (blocks_differ, anchors_not_used, ...) describe and do not lower the status.
  finding  none_seen | carrier_pattern | no_intact_copy_pattern | cannot_tell (NULL when no_call). none_seen covers
           only the assessed changes (the sites above, whole-gene deletions and chimeras through g) and never means
           "not a carrier": NOT_ASSESSED is in every row.
  variants named as ClinVar names them on NM_000500.9; `variant_classes` classic | non_classic | mixed | not_listed
           from EMQN's label, which belongs to the variant and is never a statement about the person.

Changes against the feasibility study's rule version 3 (data/results/cyp21a2_validation/scripts/rules.py; the study's
NOTES, question 6, proposed (a) to (c) and did not run them)
  a. v from a likelihood fit, not round(g x share): round(1.5) is 2 in Python and made one person in 3,202 look as if
     no intact copy were left; no_intact_copy_pattern needs no gene-base read where the variant is. Version 3's own
     half-copy gate (round(g x share) >= 1) is kept in front of the fit: the fit alone counted one person whose share
     was below half a copy (seen on the all-genome run, which has no truth; that moves a reading back to cannot_tell).
  b. The promoter cluster is one change. A first form (one fit summing the four sites) was run on both halves and
     turned one test-half carrier into cannot_tell; it counts a read pair up to four times. The read-pair form above
     was then chosen on the development half: among 119 development people (DRAGEN reads) whose assemblies show no
     promoter dip below g, the highest read-pair ratio was 7.2 in one person whose g was read as 3 against 2 in the
     assembly (already a single-site dip of 6.4 and cannot_tell by g >= 3) and the next 0.07; BWA-MEM development
     reads 0. Taking the stronger of the read-pair and single-site fits keeps every single-site detection.
  c. A weak dip never makes a variant copy (as in version 3); it is named in `weak_dips` and lowers the status.
  Also: the per-aligner calibration of the study is kept (one calibration for both aligners moved 2 BWA-MEM people out
  of copy_number_between_integers), and copy_number_below_two is a reason, not a stop. Nothing else changed.

Validation (2026-12-09; per-person tables stay under data/results/cyp21a2_validation/, the module's in module/)
  Truth: 280 public 1000 Genomes people whose two chromosomes are assembled through RCCX by HPRC release 2 (218) or
  HGSVC3 (62), split by family into development (125) and test (155) halves; 15 carriers (5 / 10; 2 East Asian), 11
  people with a variant on a gene-like copy beside an intact one (2 / 9), 59 East Asians. Reads: DRAGEN 4.2.7 30x
  CRAM slices of 281 assembled people and BWA-MEM (NYGC) slices of 55, kept on disk and read by this module as a
  user's file is read. Feature files of all 3,202 1000 Genomes DRAGEN 4.2.7 genomes (no truth).
  1. The port: the module's reader gives the study's features exactly for 281 of 281 DRAGEN and 55 of 55 BWA-MEM
     slices, and on one full local 30x DRAGEN CRAM the same features as the study's slice of that person.
  2. Copy number against the assemblies: DRAGEN reads 279 / 280 (development 125 / 125, test 154 / 155), BWA-MEM
     reads 53 / 54 (19 / 19, 34 / 35); the same person is off in both, most likely a collapse in the assembly (seven
     copies by depth on every segment, five assembled). The two aligners give the same integer for 55 of 55.
  3. Carrier readings against the assemblies (DRAGEN reads; carrier: carrier_pattern expected; non-carrier:
     none_seen expected, the 11 people above included; no row was no_call):
       rules                       half   carriers  missed  cannot tell | called carrier  cannot tell  none_seen
       version 2, frozen before    test   8 / 10    1       1           | 1 / 145         16           128
         the test (INDEPENDENT)    dev    5 / 5     0       0           | 1 / 120         11           108
       this module                 dev    5 / 5     0       0           | 0 / 120         11           109
         (NOT independent)         test   8 / 10    1       1           | 0 / 145         21           124
     Only version 2's test row is an independent measurement: version 3 changed after the test half was seen, and
     this module's form of (b) was revisited after its first form met a test carrier. 8 of 10 is a 95% interval of
     44-97%; 1 of 145 is 0.02-3.8%. The module equals version 3 person by person on all 280 (finding and status), and
     on the 54 BWA-MEM people. The missed carrier rests on an assembly whose variant (one extra base in a homopolymer)
     both aligners' reads contradict; the carrier that cannot be told has its variant in exon 10, where no read pair
     can be placed. Of 13 carriers found, 9 are called and 4 low_confidence. BWA-MEM reads (54 people, not
     independent): development carriers 5 / 5, non-carriers 0 / 14 called carrier, 1 cannot tell; test carriers
     7 / 9, 1 missed, 1 cannot tell, non-carriers 0 / 26 called carrier, 9 cannot tell. Two aligners, same 55
     people: finding 53 / 55, variants 54 / 55, status 51 / 55 (the DRAGEN reads show unplaceable variant reads that
     the BWA-MEM reads do not).
     No per-variant sensitivity can be given: most variants were seen on a gene copy in 0 to 4 assembled people.
  4. All 3,202 genomes (DRAGEN feature files; East Asians 585 in brackets): none_seen 2,636 (468), carrier_pattern
     175 (14), cannot_tell 389 (103), no_intact_copy_pattern 2 (0), no_call 0; called 2,626 (448), low_confidence
     576 (137). Total copies 2 / 3 / 4 / 5 / 6 / 7 / 8: 51 / 581 / 1,881 / 534 / 132 / 22 / 1 (4 / 83 / 347 / 104 /
     34 / 12 / 1); g >= 3 in 224 (44). cannot_tell by cause: unplaced or weak-share variant reads 292 (84), a variant
     beside 3 or more gene-like copies 95 (19), variant copies uncertain 1, two tracts 1. Against version 3: the same
     finding for 3,200; one no_intact_copy_pattern became carrier_pattern (change a; one parent is read as a carrier,
     the other as none_seen, which fits), one carrier_pattern became cannot_tell (change b: few read pairs show the
     whole gene promoter although each site alone shows one gene copy; that person's child is carrier_pattern, so the
     reading is withheld, not reversed). Status: 5 low_confidence became called (weak dips at promoter sites beside a
     called conversion of the same cluster, change b), 3 called became low_confidence. Of version 3's three
     "biallelic" people, two stay no_intact_copy_pattern (one variant on every gene copy and no read pair with the
     gene base on a gene copy; low_confidence as always) and one is carrier_pattern (a).
  5. Trios (602 with all three read; consistency, a necessary condition only): of 45 carrier_pattern children, 33 have
     a carrier_pattern parent (31 with exactly the same variants; version 3: 27 of 33), 9 only a cannot_tell or
     no_intact parent, 3 neither (two of them with a parent's weak dip at the child's site). Of 71 carrier-parent /
     child pairs, the child is carrier_pattern 36, no_intact_copy_pattern 2, cannot_tell 4, none_seen 29.
  Verified twice: copy number (two aligners against the assemblies); the port (slices and a full CRAM); the readings
  on two aligners. Verified once: which PSVs are reliable and every person's truth (one assembly each, except 4
  assembled by both projects, which agree); the all-genome readings (one caller, no truth). Not verified: any
  laboratory-confirmed CAH carrier or patient (none is public); c.1360C>T and other pseudogene-type variants that
  are not PSVs (no assembled gene copy carried one); C4 and TNXB (depth only, `segment_copies`); the chimera junction
  types; a third aligner or another sequencing chemistry; a file with many reads on the MHC ALT contigs (40 of the
  55 BWA-MEM files had some, at most 1.3% of the RCCX reads; the no_call line is 5%, never met).
  What short reads cannot decide here (NOT_ASSESSED, in every row): two intact copies on one chromosome and none on
  the other (seen in 0 of 280; looks like none_seen); variants outside the assessed list; a variant after c.939+11,
  where no base tells the copies apart, that is seen but cannot be placed; which chromosome carries what; copies per
  chromosome (4 can be 1 + 3: 4 of 177 assembled people with 4); C4 and TNXB (CAH-X); chimera junction types.

Cost on a 30x CRAM on local disk (8-core laptop): about half a second and 64 MB of RAM for Python, 47 MB for
samtools; about 25 kB of results (the feature file and a summary) under data/results/cyp21a2/<sample>/.
"""

from __future__ import annotations

import bisect
import csv
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import time
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import asdict, dataclass, field
from itertools import pairwise
from pathlib import Path
from typing import Any

from .. import db, staging
from ..config import DATA, LAKE, REF_FASTA, Sample

TABLE = "cyp21a2"
RESULTS = DATA / "results" / "cyp21a2"
METHOD = "genomemo cyp21a2"
METHOD_VERSION = "1"
SITES_FILE = Path(__file__).with_name("cyp21a2_sites.tsv")
CLINVAR_RELEASE = "2026-11-29"
TRANSCRIPT = "NM_000500.9"

CHROM = "chr6"
# One region query: RCCX with ~70 kb of unique flank on each side. GRCh38, 1-based, closed.
WINDOW = (31_880_001, 32_150_000)
BIN = 100
FLANKS = ((31_880_001, 31_975_000), (32_050_001, 32_150_000))  # C2..DXO and TNXB beyond the unit..PPT2
GENE_WINDOW = (32_038_297, 32_041_670)  # CYP21A2, c.-126 to past the stop: read starts counted by mapping quality
PSEUDO_WINDOW = (32_005_563, 32_008_940)  # its counterpart on CYP21A1P
EXCLUDE_FLAGS = 0xF04  # unmapped, secondary, QC fail, duplicate, supplementary: one primary record per read
MIN_BQ = 10  # base quality below this: the base is not counted at a site
INDEL_SLOP = 5  # an insertion or deletion of the right length within this many bases of a site's anchor counts

# The RCCX windows of GRCh38's seven MHC ALT contigs (lengths as GRCh38 has them). Reads placed there are counted
# only, never read: an alignment that splits the locus between chr6 and an ALT contig loses depth on chr6.
ALT_WINDOWS: dict[str, tuple[int, int, int]] = {
    "chr6_GL000250v2_alt": (4_672_374, 4_000_001, 4_180_000),
    "chr6_GL000251v2_alt": (4_795_265, 3_427_428, 3_508_322),
    "chr6_GL000252v2_alt": (4_604_811, 3_197_781, 3_311_408),
    "chr6_GL000253v2_alt": (4_677_643, 3_290_001, 3_380_000),
    "chr6_GL000254v2_alt": (4_827_813, 3_292_037, 3_412_033),
    "chr6_GL000255v2_alt": (4_606_388, 3_205_976, 3_293_234),
    "chr6_GL000256v2_alt": (4_929_269, 3_251_190, 3_371_187),
}

# Depth segments: a stretch of RCCX module 2 (WHR1B, C4B, CYP21A2, TNXB 3') and its module-1 counterpart (C4A,
# CYP21A1P, TNXA), summed, because an aligner puts a read that fits both copies on either. Counterparts from the
# reference's own alignment of the two modules (32,098 bp, 99.23% identical). The HERV-K stretch that only the long
# C4 gene carries is its own segment and is left out of C4.
SEGMENTS: dict[str, tuple[tuple[int, int], ...]] = {
    "whr1b": ((32_013_270, 32_014_700), (31_980_532, 31_981_962)),
    "c4": ((32_014_725, 32_035_975), (31_981_987, 32_003_238)),
    "cyp21": ((32_038_297, 32_041_670), (32_005_563, 32_008_935)),
    "tnx": ((32_041_701, 32_045_300), (32_008_966, 32_012_446)),
    "herv": ((32_017_300, 32_024_300), (31_984_562, 31_991_562)),
}
SEGMENT_EXCLUDE = {"c4": "herv"}
SEGMENT_NAMES = tuple(SEGMENTS)

# Median depth ratio (segment over flank, both copies summed, x2) of each segment in development-half people whose
# assemblies show two RCCX units on each chromosome, one set per validated aligner (the study's own calibration).
# Aggregate numbers only. Copies = 4 x ratio / median. A file from another aligner uses DRAGEN's and is low_confidence.
CALIBRATIONS: dict[str, dict[str, float]] = {
    "DRAGEN": {"whr1b": 2.16132, "c4": 2.26036, "cyp21": 2.25704, "tnx": 2.36549, "herv": 1.52196},
    "BWA-MEM": {"whr1b": 2.20023, "c4": 2.23297, "cyp21": 2.20329, "tnx": 2.38337, "herv": 1.55526},
}  # fmt: skip
CALIBRATION_PANELS = {
    "DRAGEN": "DRAGEN 4.2.7 reads of 78 public 1000 Genomes genomes (30x) of the development half with two RCCX "
              "units on each chromosome in their assemblies",
    "BWA-MEM": "BWA-MEM reads of 10 public 1000 Genomes genomes (30x) of the development half with two RCCX units on "
               "each chromosome in their assemblies",
}  # fmt: skip
CALIBRATION = CALIBRATIONS["DRAGEN"]


def calibration_for(aligner: str | None) -> tuple[str, dict[str, float]]:
    """(the calibration's aligner, its medians): the file's own aligner when validated, else DRAGEN's."""
    key = aligner if aligner in CALIBRATIONS else "DRAGEN"
    return key, CALIBRATIONS[key]


# --- rules (docstring, "Rules") ---------------------------------------------------------------------------------
MIN_DEPTH = 15.0
FLANK_BALANCE = (0.8, 1.25)
MIN_MAPQ0_SHARE = 0.05
MAX_ALT_SHARE = 0.05
CN_SLACK = 0.3
PHI = 1.1  # over-dispersion of the gene-base share, development half
BLOCK_MARGIN = 3.0
POINT_LLR = 3.5
WEAK_LLR = 2.0
MIN_BLOCK = 3
PLACE_MIN, PLACE_VAR_MIN, REACH = 6, 3, 600
ERR = 0.005
RELIABLE = 0.95  # a PSV tells the copies apart when >= 95% of gene copies show G and >= 95% of pseudogene copies P
ONE_SIDED = 0.98  # one-sided anchor: >= 98% of the other copy's kind carries its own base
VALIDATED_ALIGNERS = ("DRAGEN", "BWA-MEM")

BLOCKS = {"upstream": ("psv002", "psv017"), "intron2": ("psv025", "psv052"), "exon3": ("psv054", "psv057"),
          "exon4_6": ("psv059", "psv062"), "intron7": ("psv071", "psv071")}  # fmt: skip
PROMOTER = ("psv018", "psv019", "psv020", "psv021")  # c.-126, c.-113, c.-110, c.-103: one conversion
POINT = ("psv053", "psv056", "psv058", "psv063", "psv070")  # c.293-13, c.332_339del, c.518, c.710, c.923dup
NOT_READ = ("psv064", "psv065")  # c.713T>A, c.719T>A: ClinVar conflicting alone; never blocks, anchors or variants
PLACED = ("psv023", "psv069", "psv072", "psv073")  # c.92, c.844, c.955, c.1069: pseudogene copies often lack them
C293 = "psv053"  # gene copies carry C or A at c.293-13, the pseudogene G: any non-G base is the gene's
PROMOTER_NAME = "c.[-126C>T;-113G>A;-110T>C;-103A>G]"

NOT_ASSESSED = (
    "two_intact_copies_on_one_chromosome_none_on_the_other",
    "variants_outside_the_assessed_list",
    "variant_after_c939_11_seen_but_not_placed",
    "which_chromosome_carries_what",
    "copies_per_chromosome",
    "c4_and_tnxb",
    "chimera_junction_type",
)


# --- the site table -----------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Site:
    id: str
    kind: str  # snv | ins | del (a PSV: G = CYP21A2's allele, P = CYP21A1P's) | plp (ClinVar P/LP SNV: G = reference)
    gene_pos: int
    gene_allele: str
    pseudo_allele: str
    pseudo_pos: int
    indel_len: int
    c_pos: str
    region: str
    share_gene: float | None
    share_pseudo: float | None
    hgvs_c: str
    hgvs_p: str
    clinvar_id: str
    clinvar_sig: str
    clinvar_stars: int | None
    legacy: str
    emqn: str

    @property
    def reliable(self) -> bool:
        return (self.share_gene is not None and self.share_pseudo is not None
                and self.share_gene >= RELIABLE and self.share_pseudo >= RELIABLE)  # fmt: skip


def _num(x: str) -> float | None:
    return float(x) if x != "" else None


def load_sites(path: Path = SITES_FILE) -> tuple[Site, ...]:
    rows = [line for line in path.read_text().splitlines() if line and not line.startswith("#")]
    out = []
    for r in csv.DictReader(rows, delimiter="\t"):
        out.append(Site(r["site"], r["kind"], int(r["gene_pos"]), r["gene_allele"], r["pseudo_allele"],
                        int(r["pseudo_pos"]), int(r["indel_len"]), r["c_pos"], r["region"], _num(r["share_gene"]),
                        _num(r["share_pseudo"]), r["hgvs_c"], r["hgvs_p"], r["clinvar_id"], r["clinvar_sig"],
                        int(r["clinvar_stars"]) if r["clinvar_stars"] else None, r["legacy"], r["emqn"]))  # fmt: skip
    return tuple(out)


SITES = load_sites()
SITE_INDEX = {s.id: i for i, s in enumerate(SITES)}
SITE = {s.id: s for s in SITES}
_DISEASE_PSV = set(PROMOTER) | set(POINT) | set(PLACED) | set(NOT_READ)
# Anchors: a G read puts a pair on a gene copy where pseudogene copies carry P (two-sided, or >= ONE_SIDED of them);
# a P read puts it on a pseudogene copy where gene copies carry G. Disease sites are never anchors.
GENE_ANCHORS = frozenset(s.id for s in SITES if s.kind != "plp" and s.id not in _DISEASE_PSV
                         and (s.reliable or (s.share_pseudo or 0) >= ONE_SIDED))  # fmt: skip
PSEUDO_ANCHORS = frozenset(s.id for s in SITES if s.kind != "plp" and s.id not in _DISEASE_PSV
                           and (s.reliable or (s.share_gene or 0) >= ONE_SIDED))  # fmt: skip


def _block_sites(first: str, last: str) -> tuple[str, ...]:
    a, b = SITE_INDEX[first], SITE_INDEX[last]
    return tuple(s.id for s in SITES[a: b + 1] if s.reliable and s.id not in _DISEASE_PSV)


BLOCK_SITES = {name: _block_sites(*span) for name, span in BLOCKS.items()}
USED_BLOCKS = tuple(b for b, ids in BLOCK_SITES.items() if len(ids) >= MIN_BLOCK)


def variant_class(emqn: str) -> str:
    """classic | non_classic | mixed | not_listed, from EMQN's phenotype label for the variant (SW and SV are the
    classic forms, NC the non-classic one). It belongs to the variant, never to the person."""
    if not emqn:
        return "not_listed"
    kinds = {"classic" if t in ("SW", "SV") else "non_classic" if t == "NC" else "other"
             for t in re.findall(r"SW|SV|NC|WT", emqn)}  # fmt: skip
    kinds.discard("other")
    if kinds == {"classic"}:
        return "classic"
    if kinds == {"non_classic"}:
        return "non_classic"
    return "mixed" if kinds else "not_listed"


# --- reading the reads --------------------------------------------------------------------------------------------

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass
class Features:
    """What the reads over RCCX say, in the form the feasibility study stored (one JSON per person)."""

    bins: list[int]  # aligned bases (CIGAR M/=/X) per BIN over WINDOW, every primary read whatever its MAPQ
    bins_q1: list[int]  # the same for reads with MAPQ >= 1
    sites: dict[str, list[int]]  # site id -> [gene-locus G, P, O, pseudo-locus G, P, O] read bases
    frags: list[str]  # per read pair with a site observation: "i<code>,i<code>|span" (i = row of SITES)
    mapq: dict[str, list[int]]  # reads starting in GENE_WINDOW / PSEUDO_WINDOW by MAPQ 0, 1-19, >= 20
    alt: dict[str, int] = field(default_factory=dict)  # primary reads in each ALT contig's RCCX window
    n_records: int = 0
    aligner: str | None = None

    @classmethod
    def from_json(cls, d: dict[str, Any]) -> Features:
        return cls(bins=d["bins"], bins_q1=d.get("bins_q1", []), sites=d["sites"], frags=d["frags"], mapq=d["mapq"],
                   alt=d.get("alt", {}), n_records=d.get("n_records", 0), aligner=d.get("aligner"))  # fmt: skip


def _parse_cigar(pos: int, cigar: str):
    blocks, ins, dels = [], [], []
    r, q = pos, 0
    for n, op in _CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            blocks.append((r, q, n))
            r += n
            q += n
        elif op == "I":
            ins.append((r - 1, n))
            q += n
        elif op in "DN":
            dels.append((r, n))
            r += n
        elif op == "S":
            q += n
    return blocks, ins, dels, r - 1


def _base_at(blocks, seq: str, qual: str, p: int) -> str | None:
    for r0, q0, n in blocks:
        if r0 <= p < r0 + n:
            i = q0 + p - r0
            return seq[i] if i < len(qual) and ord(qual[i]) - 33 >= MIN_BQ else None
    return None


def _covered(blocks, a: int, b: int) -> bool:
    return any(r0 <= a and b < r0 + n for r0, _, n in blocks)


def parse_reads(lines: Iterable[str], sites: tuple[Site, ...] = SITES) -> Features:
    """SAM records (text) of the window -> Features. Records with a flag in EXCLUDE_FLAGS are skipped; every
    mapping quality counts."""
    lo, hi = WINDOW
    nb = (hi - lo + 1) // BIN
    bins, bins_q1 = [0] * nb, [0] * nb
    counts = [[0] * 6 for _ in sites]
    look = sorted([(s.gene_pos, i, "g") for i, s in enumerate(sites)]
                  + [(s.pseudo_pos, i, "p") for i, s in enumerate(sites)])  # fmt: skip
    look_pos = [x[0] for x in look]
    frag_obs: dict[str, list[tuple[int, str]]] = defaultdict(list)
    frag_span: dict[str, tuple[int, int]] = {}
    mapq = {"gene": [0, 0, 0], "pseudo": [0, 0, 0]}
    alt: dict[str, int] = defaultdict(int)
    n_rec = 0
    for line in lines:
        if not line or line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t", 11)
        if len(f) < 11 or int(f[1]) & EXCLUDE_FLAGS:
            continue
        chrom, pos, mq, cigar = f[2], int(f[3]), int(f[4]), f[5]
        n_rec += 1
        if chrom != CHROM:
            if chrom in ALT_WINDOWS:
                alt[chrom] += 1
            continue
        if cigar == "*":
            continue
        seq, qual = f[9], f[10]
        blocks, ins, dels, end = _parse_cigar(pos, cigar)
        for r0, _, n in blocks:
            a, b = max(r0, lo), min(r0 + n - 1, hi)
            if a > b:
                continue
            i = (a - lo) // BIN
            while a <= b:
                e = min(b, lo + (i + 1) * BIN - 1)
                bins[i] += e - a + 1
                if mq >= 1:
                    bins_q1[i] += e - a + 1
                a = e + 1
                i += 1
        for name, (wa, wb) in (("gene", GENE_WINDOW), ("pseudo", PSEUDO_WINDOW)):
            if wa <= pos <= wb:
                mapq[name][0 if mq == 0 else (1 if mq < 20 else 2)] += 1
        obs = []
        for k in range(bisect.bisect_left(look_pos, pos - 1), bisect.bisect_right(look_pos, end + 1)):
            p, si, locus = look[k]
            s = sites[si]
            code = None
            if s.kind in ("snv", "plp"):
                base = _base_at(blocks, seq, qual, p)
                if base is not None:
                    code = "G" if base == s.gene_allele[0] else ("P" if base == s.pseudo_allele[0] else "O")
            else:
                n = s.indel_len
                # which copy carries the extra bases: an insertion PSV -> the pseudogene, a deletion PSV -> the gene
                long_here = (s.kind == "ins" and locus == "p") or (s.kind == "del" and locus == "g")
                if long_here:  # the reference here has n extra bases after the anchor: a read lacking them deletes
                    if any(ln == n and abs(at - (p + 1)) <= INDEL_SLOP for at, ln in dels):
                        code = "G" if locus == "p" else "P"
                    elif _covered(blocks, p - 1, p + n + 1) and not any(ds <= p + n and ds + ln > p for ds, ln in dels):
                        code = "P" if locus == "p" else "G"
                else:  # the reference here lacks the n bases: a read carrying them inserts
                    if any(ln == n and abs(at - p) <= INDEL_SLOP for at, ln in ins):
                        code = "P" if locus == "g" else "G"
                    elif _covered(blocks, p - 1, p + 2) and not any(abs(at - p) <= INDEL_SLOP for at, _ in ins):
                        code = "G" if locus == "g" else "P"
            if code is None:
                continue
            counts[si][(0 if locus == "g" else 3) + "GPO".index(code)] += 1
            obs.append((si, code))
        if obs:
            qn = f[0]
            frag_obs[qn].extend(obs)
            sp = frag_span.get(qn)
            frag_span[qn] = (min(pos, sp[0]), max(end, sp[1])) if sp else (pos, end)
    frags = []
    for qn, obs in frag_obs.items():
        d: dict[int, str] = {}
        for si, c in obs:  # overlapping mates: a site once; mates that disagree -> O
            d[si] = c if d.get(si, c) == c else "O"
        sp = frag_span[qn]
        frags.append(",".join(f"{si}{c}" for si, c in sorted(d.items())) + f"|{sp[1] - sp[0] + 1}")
    return Features(bins=bins, bins_q1=bins_q1, sites={s.id: counts[i] for i, s in enumerate(sites)}, frags=frags,
                    mapq=mapq, alt=dict(alt), n_records=n_rec)  # fmt: skip


def _local_env() -> dict[str, str]:
    """htslib looks a reference up only in a local cache, never online: chr6 comes from this project's FASTA."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    return {**os.environ, "REF_PATH": local, "REF_CACHE": local}


def count_alt_reads(reads: str, contigs: Iterable[str]) -> dict[str, int]:
    """Primary reads in the RCCX window of each MHC ALT contig the file has. Counting decodes no sequence, so the
    ALT contigs' sequence is not needed."""
    out = {}
    env = _local_env()
    for contig in contigs:
        if contig not in ALT_WINDOWS:
            continue
        _, a, b = ALT_WINDOWS[contig]
        proc = subprocess.run(["samtools", "view", "-c", "-F", str(EXCLUDE_FLAGS), reads, f"{contig}:{a}-{b}"],
                              capture_output=True, text=True, env=env, check=False)  # fmt: skip
        if proc.returncode != 0:
            raise RuntimeError(f"samtools could not count reads on {contig}:\n{proc.stderr[-1000:]}")
        out[contig] = int(proc.stdout.strip().splitlines()[-1])
    return out


def scan_reads(reads: str, fasta: Path = REF_FASTA, alt_contigs: Iterable[str] = ()) -> Features:
    """Read the window from a CRAM/BAM (a path or URL) with samtools: one region query; nothing is written."""
    from ..vcftools import require
    from .hba import aligner_of

    require("samtools")
    env = _local_env()
    region = f"{CHROM}:{WINDOW[0]}-{WINDOW[1]}"
    header = subprocess.run(["samtools", "view", "-H", reads], capture_output=True, text=True, env=env, check=True)
    proc = subprocess.Popen(["samtools", "view", "-F", str(EXCLUDE_FLAGS), "-T", str(fasta), reads, region],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)  # fmt: skip
    assert proc.stdout is not None
    feats = parse_reads(proc.stdout)
    err = proc.stderr.read() if proc.stderr else ""
    if proc.wait() != 0:
        raise RuntimeError(f"samtools could not read {region}:\n{err[-2000:]}")
    feats.alt = count_alt_reads(reads, alt_contigs)
    feats.aligner = aligner_of(header.stdout)
    return feats


# --- copies from depth --------------------------------------------------------------------------------------------


def _bins_of(a: int, b: int) -> range:
    return range((a - WINDOW[0]) // BIN, (b - WINDOW[0]) // BIN + 1)


def _segment_bins(name: str) -> list[int]:
    idx: set[int] = set()
    for a, b in SEGMENTS[name]:
        idx.update(_bins_of(a, b))
    if name in SEGMENT_EXCLUDE:
        for a, b in SEGMENTS[SEGMENT_EXCLUDE[name]]:
            idx.difference_update(_bins_of(a, b))
    return sorted(idx)


SEGMENT_BINS = {name: _segment_bins(name) for name in SEGMENTS}


def flank_depth(bins: list[int]) -> tuple[float, float, float]:
    """(median depth of the flank bins, of the left flank, of the right flank)."""
    import statistics

    sides = [[bins[i] / BIN for i in _bins_of(a, b)] for a, b in FLANKS]
    return statistics.median(sides[0] + sides[1]), statistics.median(sides[0]), statistics.median(sides[1])


def segment_ratios(bins: list[int]) -> dict[str, float]:
    """Mean depth of each segment's bins (module 2 and module 1 together) x 2 over the flank depth: copies of the
    segment relative to a two-copy flank, before calibration."""
    flank = flank_depth(bins)[0]
    out = {}
    for name, idx in SEGMENT_BINS.items():
        mean = sum(bins[i] for i in idx) / len(idx) / BIN
        out[name] = 2 * mean / flank if flank > 0 else 0.0
    return out


def copy_numbers(bins: list[int], calibration: dict[str, float] | None = None) -> dict[str, float]:
    calibration = calibration or CALIBRATION
    return {name: round(4 * r / calibration[name], 3) for name, r in segment_ratios(bins).items()}


# --- the rules ----------------------------------------------------------------------------------------------------


def _counts(f: Features, sid: str) -> tuple[int, int]:
    gG, gP, gO, pG, pP, pO = f.sites[sid]
    G, P = gG + pG, gP + pP
    if sid == C293:
        G += gO + pO
    return G, P


def _ll(G: int, P: int, k: int, T: int) -> float:
    p = min(max(k / T, ERR), 1 - ERR)
    return (G * math.log10(p) + P * math.log10(1 - p)) / PHI


def fit_sites(f: Features, sids: Iterable[str], T: int) -> tuple[int, float, list[float], int]:
    """(copies k in 0..T with the gene's base that best explain the reads, margin over the next k (log10), the
    log-likelihood of each k, reads counted) for a group of sites fitted together."""
    tot = [_counts(f, s) for s in sids]
    lls = [sum(_ll(G, P, k, T) for G, P in tot) for k in range(T + 1)]
    best = max(range(T + 1), key=lambda k: lls[k])
    second = max((lls[k] for k in range(T + 1) if k != best), default=lls[best])
    return best, lls[best] - second, lls, sum(G + P for G, P in tot)


def fit_share(var: int, ref: int, g: int) -> list[float]:
    """Log-likelihood (log10, over-dispersion PHI) of v = 0..g of g gene-like copies carrying a variant, from read
    pairs placed on gene copies: var with the variant, ref with the gene's base. g must be 1 or more."""
    if g < 1:
        raise ValueError("fit_share needs at least one gene-like copy")
    out = []
    for v in range(g + 1):
        p = min(max(v / g, ERR), 1 - ERR)
        out.append((var * math.log10(p) + ref * math.log10(1 - p)) / PHI)
    return out


def _frag_dicts(f: Features) -> list[dict[int, str]]:
    out = []
    i293 = SITE_INDEX[C293]
    for fr in f.frags:
        obs = fr.split("|")[0]
        d = {int(x[:-1]): x[-1] for x in obs.split(",") if x}
        if d.get(i293) == "O":
            d[i293] = "G"
        out.append(d)
    return out


def promoter_pairs(frs: list[dict[int, str]]) -> tuple[int, int]:
    """(read pairs showing the gene's promoter, read pairs showing a converted one): a pair that covers a promoter site
    counts as converted when any promoter site it shows carries the pseudogene base. The four sites lie within 23
    bases and are read by the same molecules, so a pair is counted once, not once per site."""
    idx = [SITE_INDEX[s] for s in PROMOTER]
    G = P = 0
    for fr in frs:
        codes = [fr[i] for i in idx if fr.get(i) in ("G", "P")]
        if codes:
            P += "P" in codes
            G += "P" not in codes
    return G, P


@dataclass
class Change:
    """One change read as sitting on a gene-like copy."""

    site_ids: tuple[str, ...]
    copies: int  # gene-like copies that carry it
    evidence: str  # dip | placed
    score: float  # log10 likelihood ratio of the reading against no variant copy
    pos: int

    @property
    def name(self) -> str:
        return PROMOTER_NAME if self.site_ids == PROMOTER else SITE[self.site_ids[0]].hgvs_c


def _name(sid: str) -> str:
    return PROMOTER_NAME if sid in PROMOTER else SITE[sid].hgvs_c


def assess(f: Features, calibration: dict[str, float] | None = None) -> dict[str, Any]:
    """The `cyp21a2` row (without sample and provenance) for one sample's features, by the module's rules. The depth
    calibration follows the file's aligner (`calibration_for`) unless one is given."""
    cal_name, cal = calibration_for(f.aligner)
    if calibration is not None:
        cal_name, cal = "given", calibration
    reasons: list[str] = []
    flags: list[str] = []
    flank, left, right = flank_depth(f.bins)
    balance = round(left / right, 3) if right > 0 else None
    q = sum(f.mapq["gene"]) + sum(f.mapq["pseudo"])
    mq0 = round((f.mapq["gene"][0] + f.mapq["pseudo"][0]) / q, 3) if q else None
    alt = sum(f.alt.values())
    alt_share = round(alt / (q + alt), 4) if (q + alt) else None
    row: dict[str, Any] = {
        "status": "no_call", "finding": None, "reasons": reasons, "flags": flags,
        "copies": None, "copies_estimate": None, "gene_like_copies": None, "gene_like_without_variant": None,
        "segments": list(SEGMENT_NAMES), "segment_copies": [],
        "blocks": [], "block_copies": [], "block_margins": [],
        "variants": [], "variant_ids": [], "clinvar_ids": [], "legacy_names": [], "variant_classes": [],
        "emqn_phenotypes": [], "variant_copies": [], "variant_evidence": [], "variant_scores": [],
        "unplaced_variants": [], "weak_dips": [], "placement": [], "anchors_not_used": [],
        "flank_depth": round(flank, 2), "flank_balance": balance, "mapq0_share": mq0, "alt_reads": alt,
        "alt_share": alt_share, "aligner": f.aligner, "calibration": cal_name, "not_assessed": list(NOT_ASSESSED),
    }  # fmt: skip
    # 1. QC
    if flank < MIN_DEPTH:
        reasons.append("flank_depth_low")
    if balance is None or not FLANK_BALANCE[0] <= balance <= FLANK_BALANCE[1]:
        reasons.append("flank_balance")
    if mq0 is None or mq0 < MIN_MAPQ0_SHARE:
        reasons.append("mapq_filtered")
    if alt_share is not None and alt_share > MAX_ALT_SHARE:
        reasons.append("reads_on_alt_contig")
    if reasons:
        return row
    cn = copy_numbers(f.bins, cal)
    est = cn["cyp21"]
    T = max(1, round(est))
    # 3. gene-like copies per block
    levels: dict[str, int] = {}
    margins: dict[str, float] = {}
    for b in USED_BLOCKS:
        k, m, _, n = fit_sites(f, BLOCK_SITES[b], T)
        if n:
            levels[b], margins[b] = k, round(m, 1)
    if not levels:
        reasons.append("no_block")
        return row
    if abs(est - T) > CN_SLACK:
        reasons.append("copy_number_between_integers")
    if est < 1.5:
        reasons.append("copy_number_below_two")  # never seen in the truth or in 3,202 genomes
    if f.aligner not in VALIDATED_ALIGNERS:
        reasons.append("aligner_not_validated")
    g = max(levels.values())
    if max(margins[b] for b in levels if levels[b] == g) < BLOCK_MARGIN:
        reasons.append("gene_like_copies_uncertain")
    if len(set(levels.values())) > 1:
        flags.append("blocks_differ")
    changes: list[Change] = []
    unresolved: list[str] = []
    weak: list[str] = []

    frs = _frag_dicts(f)

    # 4a. sites that tell the copies apart: a dip of the gene-base copies below g. Each dip is (k, LLR of k against
    # g, log-likelihoods, gene-base observations). The promoter cluster is one change: its per-pair fit and its four
    # sites one by one, the strongest dip taken.
    def dip(counts: tuple[int, int]) -> tuple[int, float, list[float], int] | None:
        G, P = counts
        if not G + P:
            return None
        lls = [_ll(G, P, k, T) for k in range(T + 1)]
        k = max(range(T + 1), key=lambda x: lls[x])
        return (k, lls[k] - lls[g], lls, G) if k < g else None

    groups = [(PROMOTER, [dip(promoter_pairs(frs))] + [dip(_counts(f, s)) for s in PROMOTER])]
    groups += [((s,), [dip(_counts(f, s))]) for s in POINT]
    for gid, dips in groups:
        found = [d for d in dips if d is not None]
        if not found:
            continue
        k, llr, lls, gene_obs = max(found, key=lambda d: d[1])
        if llr >= POINT_LLR:
            # no gene base left (k = 0) only when nothing shows the gene's base there and k = 0 clearly beats k = 1
            if k == 0 and (gene_obs > 0 or lls[0] - lls[1] < POINT_LLR):
                unresolved.append(_name(gid[0]))
                reasons.append("variant_copies_uncertain")
                continue
            changes.append(Change(gid, g - k, "dip", round(llr, 2), SITE[gid[0]].gene_pos))
        elif llr >= WEAK_LLR:
            weak.append(_name(gid[0]))
            reasons.append("weak_dip")
    # 4b. placed sites
    kan = {}
    for a in GENE_ANCHORS | PSEUDO_ANCHORS:
        ka, _, _, na = fit_sites(f, (a,), T)
        if na:
            kan[a] = ka
    use_g = {SITE_INDEX[a] for a in GENE_ANCHORS if a in kan and kan[a] <= g}
    use_p = {SITE_INDEX[a] for a in PSEUDO_ANCHORS if a in kan and kan[a] >= g}
    dropped = sorted({a for a in GENE_ANCHORS if SITE_INDEX[a] not in use_g}
                     | {a for a in PSEUDO_ANCHORS if SITE_INDEX[a] not in use_p},
                     key=SITE_INDEX.__getitem__)  # fmt: skip
    if dropped:
        flags.append("anchors_not_used")
        row["anchors_not_used"] = [SITE[a].c_pos for a in dropped]
    targets = list(PLACED)
    for s in SITES:
        if s.kind == "plp":
            G, P = _counts(f, s.id)
            if P >= PLACE_VAR_MIN and P / max(1, G + P) >= 0.5 / T / 2:
                targets.append(s.id)
    gpos = [s.gene_pos for s in SITES]
    for sid in targets:
        i = SITE_INDEX[sid]
        gG = gP = qP = uP = 0
        for fr in frs:
            c = fr.get(i)
            if c not in ("G", "P"):
                continue
            near = [k for k in fr if k != i and abs(gpos[k] - gpos[i]) <= REACH and fr[k] in "GP"]
            to_gene = any(k in use_g and fr[k] == "G" for k in near)
            to_pseudo = any(k in use_p and fr[k] == "P" for k in near)
            if to_gene and not to_pseudo:
                if c == "G":
                    gG += 1
                else:
                    gP += 1
            elif to_pseudo and not to_gene:
                qP += c == "P"
            else:
                uP += c == "P"
        name = SITE[sid].hgvs_c
        read_here = False  # a variant copy was read here (with a count or with an uncertain one)
        if gG + gP >= PLACE_MIN:
            # present: the share reaches half a gene-like copy (rule version 3's gate; round() halves to even, as
            # there) and the likelihood fit of v = 0..g puts it on at least one copy, clearly ahead of none
            present = g >= 1 and gP >= PLACE_VAR_MIN and round(g * gP / (gG + gP)) >= 1
            lls = fit_share(gP, gG, g) if present else []
            v = max(range(g + 1), key=lambda x: lls[x]) if present else 0
            if present and v >= 1 and lls[v] - lls[0] >= POINT_LLR:
                if v == g and (gG > 0 or lls[g] - lls[g - 1] < POINT_LLR):
                    unresolved.append(name)
                    reasons.append("variant_copies_uncertain")
                else:
                    changes.append(Change((sid,), v, "placed", round(lls[v] - lls[0], 2), SITE[sid].gene_pos))
                read_here = True
            elif gP >= PLACE_VAR_MIN:
                unresolved.append(name)
                reasons.append("variant_placement_weak")
        if gP or uP >= PLACE_VAR_MIN or (SITE[sid].kind == "plp" and qP):
            row["placement"].append(f"{name} gene_ref={gG} gene_var={gP} pseudo_var={qP} unplaced_var={uP}")
        if (uP >= PLACE_VAR_MIN and not read_here
                and (SITE[sid].kind == "plp" or gG + gP < PLACE_MIN)):  # fmt: skip
            unresolved.append(name)
            reasons.append("variant_unplaced")
    # 5. the reading
    vmax = max((c.copies for c in changes), default=0)
    free = max(g - vmax, 0)
    tracts = 0
    if changes:
        vpos = sorted(c.pos for c in changes)
        tracts = 1
        seen = {s for c in changes for s in c.site_ids}
        between = [SITE[s].gene_pos for s in (*PROMOTER, *POINT) if s not in seen]
        for a, b in pairwise(vpos):
            if any(a < x < b for x in between) and b - a > REACH:
                tracts += 1
    if g >= 3 and changes:
        finding = "cannot_tell"
        flags.append("variant_beside_two_or_more_gene_like_copies")
    elif free == 0:
        finding = "no_intact_copy_pattern"
    elif tracts > 1 and g == 2:
        finding = "cannot_tell"
        flags.append("variant_tracts_phase_unknown")
    elif free == 1 and g <= 2:
        finding = "carrier_pattern"
    else:
        finding = "none_seen"
    if finding == "none_seen" and unresolved:
        finding = "cannot_tell"
    if "variant_copies_uncertain" in reasons and finding in ("carrier_pattern", "no_intact_copy_pattern"):
        finding = "cannot_tell"  # a variant is seen on every gene-like copy, but its count is not settled
    if finding == "no_intact_copy_pattern":
        reasons.append("no_intact_copy_pattern")
        if g == 0:
            reasons.append("no_gene_like_copy")
    changes.sort(key=lambda c: c.pos)
    row.update(
        copies=T, copies_estimate=est, gene_like_copies=g, gene_like_without_variant=free,
        segment_copies=[cn[s] for s in SEGMENT_NAMES],
        blocks=list(levels), block_copies=[levels[b] for b in levels], block_margins=[margins[b] for b in levels],
        variants=[c.name for c in changes],
        variant_ids=[";".join(f"{CHROM}:{SITE[s].gene_pos}:{SITE[s].gene_allele}:{SITE[s].pseudo_allele}"
                              for s in c.site_ids) for c in changes],
        clinvar_ids=[";".join(SITE[s].clinvar_id for s in c.site_ids) for c in changes],
        legacy_names=[" / ".join(x for x in (SITE[s].legacy for s in c.site_ids) if x) for c in changes],
        variant_classes=[variant_class("/".join(SITE[s].emqn for s in c.site_ids)) for c in changes],
        emqn_phenotypes=["/".join(dict.fromkeys(SITE[s].emqn for s in c.site_ids)) for c in changes],
        variant_copies=[c.copies for c in changes], variant_evidence=[c.evidence for c in changes],
        variant_scores=[c.score for c in changes],
        unplaced_variants=list(dict.fromkeys(unresolved)), weak_dips=list(dict.fromkeys(weak)),
        finding=finding,
    )  # fmt: skip
    row["reasons"] = list(dict.fromkeys(reasons))
    row["flags"] = list(dict.fromkeys(flags))
    row["status"] = "low_confidence" if row["reasons"] else "called"
    return row


# --- the command --------------------------------------------------------------------------------------------------

SCHEMA = [
    ("status", "VARCHAR"), ("finding", "VARCHAR"), ("reasons", "VARCHAR[]"), ("flags", "VARCHAR[]"),
    ("copies", "INTEGER"), ("copies_estimate", "DOUBLE"), ("gene_like_copies", "INTEGER"),
    ("gene_like_without_variant", "INTEGER"), ("segments", "VARCHAR[]"), ("segment_copies", "DOUBLE[]"),
    ("blocks", "VARCHAR[]"), ("block_copies", "INTEGER[]"), ("block_margins", "DOUBLE[]"),
    ("variants", "VARCHAR[]"), ("variant_ids", "VARCHAR[]"), ("clinvar_ids", "VARCHAR[]"),
    ("legacy_names", "VARCHAR[]"), ("variant_classes", "VARCHAR[]"), ("emqn_phenotypes", "VARCHAR[]"),
    ("variant_copies", "INTEGER[]"), ("variant_evidence", "VARCHAR[]"), ("variant_scores", "DOUBLE[]"),
    ("unplaced_variants", "VARCHAR[]"), ("weak_dips", "VARCHAR[]"), ("placement", "VARCHAR[]"),
    ("anchors_not_used", "VARCHAR[]"), ("flank_depth", "DOUBLE"), ("flank_balance", "DOUBLE"),
    ("mapq0_share", "DOUBLE"), ("alt_reads", "INTEGER"), ("alt_share", "DOUBLE"), ("aligner", "VARCHAR"),
    ("not_assessed", "VARCHAR[]"), ("transcript", "VARCHAR"), ("clinvar_release", "VARCHAR"),
    ("method", "VARCHAR"), ("method_version", "VARCHAR"), ("calibration", "VARCHAR"),
]  # fmt: skip


def check_alignment(header: dict[str, tuple[int, str]]) -> list[str]:
    """The MHC ALT contigs of this file that can be counted. Raises when chr6 is missing or an ALT contig of that
    name has another length than GRCh38's (a different assembly). The chromosomes themselves are checked by
    `callable.check_reference` (length and checksum against this project's FASTA)."""
    if CHROM not in header:
        raise RuntimeError(f"The alignment file has no {CHROM}, where CYP21A2 lies.")
    for contig, (length, _, _) in ALT_WINDOWS.items():
        if contig in header and header[contig][0] != length:
            raise RuntimeError(f"{contig} in the alignment file is {header[contig][0]} bases, not GRCh38's {length}.")
    return [c for c in ALT_WINDOWS if c in header]


def call_reads(reads: str | Path, alt_contigs: Iterable[str] = (),
               fasta: Path = REF_FASTA) -> tuple[dict[str, Any], Features]:  # fmt: skip
    """The `cyp21a2` row for one CRAM/BAM (a path, or a URL samtools can read with its index) and the features it
    rests on. The file's reference is not checked here; `build_cyp21a2` does that for a registered sample."""
    feats = scan_reads(str(reads), fasta, alt_contigs)
    row = assess(feats)
    row.update(transcript=TRANSCRIPT, clinvar_release=CLINVAR_RELEASE, method=METHOD, method_version=METHOD_VERSION)
    return row, feats


def write_table(sample_id: str, row: dict[str, Any]) -> Path:
    import duckdb

    out_dir = staging.stage(LAKE / TABLE / f"sample={sample_id}")
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [row[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return staging.publish(out_dir) / out.name


def build_cyp21a2(sample: Sample) -> dict[str, Any]:
    """Assess one registered sample from its CRAM; writes the lake table, data/results/cyp21a2/<id>/ and a `sources`
    row. A missing CRAM, a missing samtools or a file on another reference raise: nothing is written (not run)."""
    from .callable import alignment_header, check_reference, reference_checksums

    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: CYP21A2 can only be read from the reads.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    t0 = time.time()
    header = alignment_header(sample.cram)
    check_reference(header, reference_checksums())
    alt_contigs = check_alignment(header)
    row, feats = call_reads(sample.cram, alt_contigs)
    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    with gzip.open(out_dir / "features.json.gz", "wt") as fh:
        json.dump(asdict(feats), fh)
    write_table(sample.id, row)
    summary = {"sample": sample.id, **{k: row[k] for k, _ in SCHEMA if k != "not_assessed"},
               "seconds": round(time.time() - t0, 1)}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"cyp21a2_{sample.id}", TABLE, version=f"{METHOD} {METHOD_VERSION}", source=sample.cram, n_rows=1,
        details={"method": "depth of the CYP21 segment of RCCX (both units, every read, any mapping quality) and read "
                           "counts at the bases that tell CYP21A2 from CYP21A1P, chr6:31,880,001-32,150,000",
                 "calibration": CALIBRATION_PANELS.get(row["calibration"], row["calibration"]),
                 "aligner": row["aligner"], "status": row["status"],
                 "finding": row["finding"], "clinvar_release": CLINVAR_RELEASE, "transcript": TRANSCRIPT,
                 "rules": {"min_depth": MIN_DEPTH, "flank_balance": list(FLANK_BALANCE),
                           "min_mapq0_share": MIN_MAPQ0_SHARE, "max_alt_share": MAX_ALT_SHARE, "cn_slack": CN_SLACK,
                           "phi": PHI, "block_margin": BLOCK_MARGIN, "point_llr": POINT_LLR, "weak_llr": WEAK_LLR,
                           "place_min": PLACE_MIN, "place_var_min": PLACE_VAR_MIN, "reach": REACH},
                 "results_dir": str(out_dir)},
    )  # fmt: skip
    return summary
