"""Mitochondrial DNA beyond the haplogroup: MT-RNR1 for PharmCAT, disease variants on chrM, and heteroplasmy.

What it answers
  A cell holds hundreds to thousands of copies of its mitochondrial DNA (mtDNA), all passed down from the mother.
  A short-read genome reads them all at once, so every chrM call is a share of reads (`vaf`), not one of two
  alleles. This module turns those shares into three results for one sample (lake tables `mito`, one row per
  sample, and `mito_variants`, one row per chrM allele worth showing; raw read checks and a summary go to
  data/results/mito/<sample>/):
    1. MT-RNR1 for PharmCAT. CPIC's aminoglycoside guideline (McDermott et al. 2022, PMID 34032273) keys on
       MT-RNR1 variants (m.1555A>G, m.1494C>T, m.1095T>C, ...). PharmCAT 3.4.0 matches no chrM position from a
       VCF: it takes MT-RNR1 only as an outside call. `pharmcat_outside_calls` is the provider for pgx/outside.py.
    2. Disease variants: every allele the sample carries on chrM that ClinVar lists as P/LP (or conflicting with
       P/LP, or as risk factor / drug response), with its share of reads.
    3. Heteroplasmy: positions where the reads show two mitochondrial sequences, told apart from artefacts.

PharmCAT and MT-RNR1 (read from the 3.4.0 bundle: org/pharmgkb/pharmcat/phenotype/MT_RNR1.json in the jar)
  Named alleles: "Reference" (normal risk), m.827A>G (normal), m.1095T>C, m.1494C>T, m.1555A>G (increased risk)
  and 20 more with uncertain risk (m.663A>G ... m.1556C>T, including m.960C>del, m.961T>del, m.961T>G,
  m.961T>del+Cn). The outside-call line is "MT-RNR1<TAB>m.1555A>G": one allele, "m." prefix included. Tested:
  "1555A>G" (no prefix) is accepted but gets "Unassigned function" and no recommendation; two alleles
  ("m.827A>G/m.1555A>G", also "m.1555A>G/m.1555A>G") make PharmCAT stop with BadOutsideCallException ("Cannot
  specify two genotypes ... for single chromosome gene"), so this module never writes two. What comes out:
  increased risk -> CPIC "Avoid aminoglycoside antibiotics unless ..." (Strong) for 11 drugs and FDA label text for
  5; Reference and m.827A>G -> standard doses with monitoring (Strong); uncertain -> the same standard-dose text
  (Optional). The guideline: a detected variant is followed "as set out for a homoplasmic variant" whatever its
  heteroplasmy level, and "the absence of a variant does not indicate no risk".

Rules (change them here, with a test in tests/test_mito.py)
  shares     where several alleles share a position each one's share is its reads over all reads there
             (`haplogroups.shares_at_position`); without allele depths the caller's `vaf` is used.
  states     homoplasmic from MITO_HOMOPLASMIC (0.95, as genotype.py); heteroplasmic from FLOOR (0.10) up to it;
             low_level below FLOOR. FLOOR: gnomAD's mtDNA release counts heteroplasmy from 0.10 (AF_het in its
             chrM VCF header), and in the validation cohort the SNV calls from 2% to 10% are mostly systematic
             (547 of 714 filtered by the caller, 526 of those with the mismatch signature below). The PASS calls
             below 10% look clean in the reads, so the floor is a choice of what is shown, not a measured edge:
             whether they are real low-level heteroplasmy cannot be checked here. Low-level calls are counted
             (`n_low_level`) and never shown as findings; a low-level call of a ClinVar P/LP allele is kept as a
             `check` row, and one of an increased-risk MT-RNR1 allele blocks the MT-RNR1 call.
  artefacts  each heteroplasmic call is checked; the flags (`flags`) and what they do:
               hard (status likely_artefact)
                 length_in_repeat  an indel whose allele can slide along a repeat of 4 or more bases, or any call
                                   in the known length-variable tracts (LENGTH_TRACTS: 302-316, 513-526, 956-965,
                                   3105-3109 around the rCRS's N, 16180-16194). Length heteroplasmy there is common
                                   and real in part, but short reads cannot measure it, and it distorts the share
                                   of a base change in the same tract (16189T>C: 41% in the VCF, 99.8% in the reads).
                 caller_filter     the caller's FILTER is not PASS.
                 strand_bias       reads (CRAM): the alt reads sit at least 90% on one strand while the reference
                                   reads have at least STRAND_REF_MIN on the other.
                 nuclear_copy      reads (CRAM): the reads with the alt base carry on average NUMT_EXCESS (1.0) or
                                   more extra mismatches than the reads with the major base (the alt base itself
                                   not counted), or at least MATE_ELSEWHERE (25%) of them have their mate on a
                                   nuclear chromosome and at least twice the share of the other reads. Reads from
                                   nuclear copies of mtDNA (NUMTs) differ from the person's own mtDNA at more than
                                   one place; a real second mtDNA differs at the one position. The file must be
                                   on this project's GRCh38 (checked before any read is counted).
               soft (status uncertain)
                 few_reads         fewer than MIN_ALT_READS (10) reads with the alt allele, or depth under the chrM
                                   callable floor (reads/callable.MIN_DP_MITO, 100).
                 common_low_level  the share is below 50% and gnomAD v3.1 marks the allele common_low_heteroplasmy
                                   (found below 50% at an overall frequency of 0.001 or more): the usual signature
                                   of a NUMT or a systematic error, though real hotspots (e.g. 16093) carry it too.
                 mixture_suspected more than MAX_CLEAN_HETEROPLASMY (5) clean heteroplasmies, or more than
                                   haplogroups.MT_MAX_GAPS (10) gaps in the callable chrM: two people's DNA.
                                   The gaps count only when the chrM regions come from the reads or their source
                                   is not recorded (`ingest.sample.callable_origin`): a gap is then a base in the
                                   reads that the VCF does not report. In regions read from a gVCF it is a place
                                   the caller was unsure of (one single person's DRAGEN gVCF had 40).
                 outside_callable  the position is outside the sample's callable regions on chrM.
               no flag: status heteroplasmy. Without a CRAM the read checks are not run (`read_checked` false):
               strand bias and nuclear copies are then not assessed, and the report should word the row as a hint.
  MT-RNR1    the 24 named alleles are resolved through `genotype_sites` (absence is reference only where chrM is
             callable) and matched by (pos, ref, alt) after normalisation; m.961T>del+Cn is a T deletion at 961
             together with an insertion of C in the same tract. Then:
               called          one named allele (or Reference): every increased-risk position (1095, 1494,
                               1555) read, the allele homoplasmic or a clean heteroplasmy, no artefact flag.
               low_confidence  a call is passed on with a doubt (`doubt`): a heteroplasmic named allele with a soft
                               flag; an uncertain-risk position unread (it could only turn Reference into
                               "uncertain risk", which carries the same dosing text); another variant on an
                               increased-risk position (on an uncertain-risk position it is only a note); two
                               named alleles of different risk (the riskier one goes to PharmCAT, the other is
                               named in `note`); a suspected mixture.
               no_call         nothing goes to PharmCAT, so MT-RNR1 stays not called (never "normal"): an
                               increased-risk position not readable; a named increased-risk allele seen only below
                               FLOOR, with a hard flag, or with a filtered call (CPIC would act on a real one, and
                               this data cannot tell it from an artefact); no callable region on chrM; a callable
                               chrM with no chrM call at all (the caller skipped chrM).
               no_data         no chrM calls and no callable chrM (GIAB benchmark samples cover chr1-22).
               not_run         PharmCAT's allele list is not installed, so nothing was looked up.
             Order of risk when two named alleles are carried: increased > uncertain > normal.
  disease    ClinVar on chrM (inheritance is maternal; dominant / recessive / carrier logic does not apply, and the
             share is what matters). tier:
               act     P/LP with >= 2 stars and no conflict, a homoplasmic or clean heteroplasmic call, not common.
               look    P/LP with 1 star, under the same conditions.
               info    risk factor / drug response / protective with >= 1 star.
               review  0 stars, conflicting, or common: gnomAD homoplasmic frequency above COMMON_AF_HOM (1%) overall
                       or in East Asians (when their AN >= MIN_AN_EAS).
               check   the call is low_level, flagged as an artefact, filtered or outside the callable regions.
             A share is a share of blood (or saliva) cells' mtDNA. Disease from a heteroplasmic variant depends on
             the share in the affected tissue (muscle, brain, eye, ear), which can differ widely from blood and
             change with age (m.3243A>G falls in blood over the years). A blood share neither confirms nor excludes
             disease; only a clinical laboratory (often on another tissue) can.

How the rest of the project uses it
  chrM belongs to this module: the clinical screen (`findings`) and the rare-variant leads (`candidates`) leave
  chrM out. Their rules are about two copies and inheritance modes, and the nuclear frequency table holds no chrM
  allele, so every chrM allele would look "never seen". `genomemo pipeline` runs this module before PharmCAT.
  MT-RNR1 reaches `pgx_genes` with `call_from = 'mito'`; the report words it as 比较确定 at most (仅是线索 with a
  doubt): no real m.1555A>G or m.1494C>T carrier was ever available to check the call on. "Uncertain risk" is a
  default phenotype in pgx/parse.py (same CPIC text as normal risk). Without the PharmCAT bundle the allele list
  is missing: MT-RNR1 is then `not_run` (never Reference) and the other two parts still run.

Not covered: large mtDNA deletions and copy number; heteroplasmy below 10%; variants in the 16 bases at 3105-3109
around the rCRS's N; nuclear genes of mitochondrial disease (those are in `findings`); tissues other than the one
sequenced. MITOMAP's list of confirmed disease variants is not used: its terms (CC BY 3.0, with the disclaimer that
MITOWeb "is not intended for self-diagnosis") were read from an archived copy only, and its live site refuses
automated downloads. gnomAD's chrM file is optional (`genomemo fetch gnomad_mt`): without it the `common_low_level`
flag and the "too common" rule of the disease tiers are not applied, and `gnomad_version` is NULL.

Validation (2026-12; tables in data/results/mito_validation/, counts only here)
  DNA     every 1000 Genomes sample is DNA from a cell line (LCL), not blood: a heteroplasmy that arose in culture
          looks like one that was inherited. That limits what the family counts can show.
  cohort  the haplogroup validation people (83, 47 East Asian; 26 mother-child pairs, 22 with both parents; 18 also
          aligned with BWA-MEM; 4 mixtures and a sex-swap control), every chrM read from the DRAGEN 4.2.7 CRAMs, read
          checks on. Single people: 0 to 3 clean heteroplasmies each (51 in all, 6 uncertain, 145 likely artefacts,
          1,007 low-level calls), at most 4 gaps in the callable chrM.
  families  homoplasmic PASS variants outside the length tracts: 972 in the 26 mothers, 971 in their child. The
          exception is real in the reads of both (mother 99.6% of 15,568 reads, child 0.02% of 18,548): a change in one
          of the two cell lines or in the germ line; the haplogroups agree. Child-only "homoplasmic": 2, both 16093T>C
          with the mother at 87% and 93% (a known heteroplasmic hotspot). Clean heteroplasmies of the children: 15; 3
          also seen in the mother (all below 10% there), 0 in a father (13 with a father). Rows flagged as artefacts:
          45, of them 39 also in the mother and 10 in the father (recurrent systematic calls). PASS SNV calls outside
          the tracts in the 22 trios: 2-10%, 26 in children, 2 shared with the mother only, 0 with the father only;
          10-95%, 16, 3 mother only, 1 both, 0 father only. No sign of nuclear copies (which a father passes on too).
  two alignments  the 10 DRAGEN SNV heteroplasmies of the 18 people aligned again with BWA-MEM (same sequencing reads,
          NYGC pipeline): 10 of 10 between 10% and 95% in the BWA-MEM reads, share difference at most 0.004, no read
          flag. MT-RNR1 18 of 18 the same. The other direction is not checked: that arm's VCF is a haploid bcftools
          stand-in that writes no mixture.
  own pileup vs VCF  50 clean SNV heteroplasmies: median difference in share 0.001, largest 0.018, Pearson 0.9999.
  read checks  every SNV call from 2% to 95% in the 83 people: of 562 the caller filtered, 539 have alt reads with one or
          more extra mismatches (median 5.1) and 334 sit 90% or more on one strand (the recurrent calls at 539, 3590,
          13761 and 13762, seen in 49 to 81 of the 83); of 235 PASS calls, 10 and 5.
  phase 3  the 1000 Genomes phase 3 mtDNA sequences (other data and caller, heteroplasmy removed), 2,513 people in both:
          homoplasmic base changes outside the tracts 90,999 the same, 5 another base, 111 only in DRAGEN, 158 only in
          phase 3 with nothing at 10% or more in DRAGEN, 939 only in phase 3 where DRAGEN has a call that is not a PASS
          homoplasmic one (filtered or below 95%). At the MT-RNR1 named positions: 353 the same, none differ.
  MT-RNR1 in 3,202 people  all 3,202 DRAGEN VCFs (chrM records read remotely; chrM taken as callable from end to end,
          which no read checked). Increased risk: m.1095T>C homoplasmic in 2 (1 East Asian; the same 2 people as in
          phase 3), m.1555A>G and m.1494C>T in none (phase 3: none of 2,534); m.1555A>G at 6% in 1 and m.1494C>T at 4%
          in 1, both no_call. gnomAD v3.1 gives m.1555A>G a homoplasmic frequency of 0.0011 (63 of 56,401; East Asian 3
          of 1,482), so about 3.6 carriers were expected here: no carrier means this check never saw a real m.1555A>G.
          Calls: 3,192 called (Reference 2,707; m.663A>G 189; m.827A>G 148; other uncertain-risk alleles 146),
          8 low_confidence, 2 no_call. East Asians (585): Reference 537 (+2 low_confidence), m.663A>G 22, m.827A>G 18, other
          uncertain-risk 5, m.1095T>C 1.
  PharmCAT end to end  (phenotyper and reporter on the outside-call file, in data/results/mito_validation/pharmcat/):
          m.1095T>C carrier -> "increased risk", 11 CPIC rows "Avoid aminoglycoside antibiotics unless ..." (Strong) and
          5 FDA label rows; a person with none of the named variants -> Reference, "normal risk", 11 CPIC rows standard
          doses (Strong);
          m.1555A>G at 6% and a GIAB sample -> no line, MT-RNR1 "No Result", no drug row.
  disease  in the 3,202: 24 people (0.75%; 3 of 585 East Asians) carry a P/LP with >= 2 stars at 10% to 79% (act), 3
          a 1-star one (look), 1 a homoplasmic P/LP too common in gnomAD (review); 1,070 low-level rows in 1,016 people
          (check). These are cell-line DNA of people not selected for disease: a share in blood or a cell line is not a
          diagnosis. Heteroplasmy (VCF checks only): 0 to 5 clean per person, 5 people flagged as mixtures.
  controls  4 of 4 mixtures flagged mixture_suspected (1:1: 38 and 44 gaps; 85:15 and 9:1: more than 5 clean mixed
          positions) with MT-RNR1 low_confidence; the GIAB samples no_data; chrM calls without a callable chrM give
          no_call (tests); a woman's data registered as male gives the same result (chrM does not depend on sex).
  not checked  laboratory heteroplasmy (no ddPCR or deep sequencing truth); shares below 10%; tissues other than the
          one sequenced; a real m.1555A>G or m.1494C>T carrier; blood DNA; another caller's chrM (only DRAGEN shares).
  cost     0.4 s per person (median, at most 3.4 s with read checks), about 0.1 GB of memory (0.22 GB for a process that
          also read the cohort); on the development sample's full 30x CRAM 0.3 s. 3,202 people from VCF records: 61 s.
          The remote chrM records of the 3,202 VCFs took 3.1 s each (16 at a time, 76 MB kept).
"""

from __future__ import annotations

import json
import re
import shlex
import shutil
import subprocess
import time
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Annotated, Any

import typer

from . import db, staging
from .ancestry.haplogroups import (
    MT_LENGTH,
    MT_MAX_GAPS,
    MtCall,
    _local_env,
    _merge,
    allele_span,
    chrm_sequence,
    shares_at_position,
)
from .config import DATA, LAKE, REF_FASTA, SOURCES, Sample
from .genotype import MITO_HOMOPLASMIC, Site, genotype_sites
from .reads.callable import MIN_DP_MITO

TABLE = "mito"
TABLE_VARIANTS = "mito_variants"
RESULTS = DATA / "results" / "mito"
GENE = "MT-RNR1"

FLOOR = 0.10
MIN_ALT_READS = 10
STRAND_ALT_MAX = 0.90
STRAND_REF_MIN = 0.20
NUMT_EXCESS = 1.0
MATE_ELSEWHERE = 0.25
MIN_BASEQ = 20
COMMON_AF_HOM = 0.01
MIN_AN_EAS = 1000
REPEAT_MIN = 4
LENGTH_TRACTS = ((302, 316), (513, 526), (956, 965), (3105, 3109), (16180, 16194))
HARD_FLAGS = ("length_in_repeat", "caller_filter", "strand_bias", "nuclear_copy")
SOFT_FLAGS = ("few_reads", "common_low_level", "outside_callable", "mixture_suspected")
MAX_CLEAN_HETEROPLASMY = 5

REASON_PREFIX = "MT-RNR1 from the mitochondrial calls: "  # how `pgx_genes.not_called_reason` starts for this module
RISK_ORDER = {"increased": 0, "uncertain": 1, "normal": 2}
INCREASED = ("m.1095T>C", "m.1494C>T", "m.1555A>G")
DEL_PLUS_C = "m.961T>del+Cn"
GNOMAD_MT = SOURCES / "gnomad_mt" / "3.1" / "gnomad.genomes.v3.1.sites.chrM.vcf.bgz"
GNOMAD_POPS = ["afr", "ami", "amr", "asj", "eas", "fin", "nfe", "oth", "sas", "mid"]

STATUSES = {
    "ok": "chrM was read: calls and callable regions on chrM",
    "no_data": "the data has no mitochondrial DNA (no chrM calls and no callable chrM)",
    "no_callable": "chrM calls but no callable region on chrM: absence cannot be read as the reference",
    "no_chrm_calls": "a callable chrM but no chrM call at all: the caller seems to have skipped chrM",
}
NOT_COVERED = (
    "large mtDNA deletions and mtDNA copy number",
    "heteroplasmy below 10% of reads",
    "the share in tissues other than the one sequenced (usually blood or saliva)",
    "nuclear genes of mitochondrial disease (see the clinical screen)",
)


# --- MT-RNR1 alleles as PharmCAT knows them ----------------------------------------------------------


@dataclass(frozen=True)
class NamedAllele:
    name: str  # PharmCAT's name, e.g. "m.1555A>G"
    risk: str  # increased | uncertain | normal
    function: str  # PharmCAT's text, e.g. "Increased risk of aminoglycoside-induced hearing loss"
    pos: int | None = None  # normalised VCF allele (None for m.961T>del+Cn, which is a rule)
    ref: str | None = None
    alt: str | None = None


def _risk_of(function: str) -> str:
    f = function.lower()
    return "increased" if f.startswith("increased") else "normal" if f.startswith("normal") else "uncertain"


def normalise_name(name: str, refseq: str) -> tuple[int, str, str] | None:
    """PharmCAT's m.<pos><ref>><alt> or m.<pos><ref>>del -> a left-aligned VCF allele on the rCRS; None for a name
    that is not one allele (m.961T>del+Cn)."""
    m = re.fullmatch(r"m\.(\d+)([ACGT])>([ACGT]|del)", name)
    if not m:
        return None
    pos, ref, alt = int(m.group(1)), m.group(2), m.group(3)
    if refseq[pos - 1] != ref:
        raise ValueError(f"{name}: the rCRS has {refseq[pos - 1]} at {pos}, not {ref}")
    if alt != "del":
        return pos, ref, alt
    p = pos
    while p > 1 and refseq[p - 2] == ref:  # slide left through a run of the same base
        p -= 1
    anchor = p - 1
    return anchor, refseq[anchor - 1] + ref, refseq[anchor - 1]


def named_alleles(phenotype_json: dict[str, Any], refseq: str) -> list[NamedAllele]:
    """The MT-RNR1 alleles of PharmCAT's phenotype file (MT_RNR1.json), without Reference."""
    out = []
    for a in phenotype_json.get("namedAlleles") or []:
        if a["name"] == "Reference":
            continue
        site = normalise_name(a["name"], refseq)
        fn = a.get("functionValue") or ""
        out.append(NamedAllele(a["name"], _risk_of(fn), fn, *(site or (None, None, None))))
    return out


def pharmcat_mt_rnr1(jar: Path | None = None) -> dict[str, Any]:
    """MT_RNR1.json from the PharmCAT jar of the installed bundle."""
    if jar is None:
        from .pgx.pharmcat import find_bundle

        jar = find_bundle().jar
    with zipfile.ZipFile(jar) as z:
        return json.loads(z.read("org/pharmgkb/pharmcat/phenotype/MT_RNR1.json"))


# --- inputs ----------------------------------------------------------------------------------------


@dataclass
class Call:
    pos: int
    ref: str
    alt: str
    share: float | None
    filter: str | None
    dp: int | None
    ad_alt: int | None
    in_callable: bool | None

    @property
    def key(self) -> tuple[int, str, str]:
        return (self.pos, self.ref, self.alt)

    @property
    def passed(self) -> bool:
        return (self.filter or "PASS") == "PASS"

    @property
    def is_snv(self) -> bool:
        return len(self.ref) == 1 and len(self.alt) == 1


def load_calls(con, sample_id: str) -> tuple[list[Call], list[tuple[int, int]], bool]:
    """chrM calls with shares over all alleles at a position, the callable intervals on chrM, and whether the
    sample has any callable data."""
    from .queries import has_table

    raw = []
    if has_table(con, "calls"):
        raw = con.execute(
            "SELECT pos, ref, alt, vaf, filter, zygosity, ad_ref, ad_alt, dp, in_callable FROM calls "
            "WHERE sample = ? AND chrom = 'chrM' ORDER BY pos, ref, alt", [sample_id]).fetchall()  # fmt: skip
    by_pos: dict[int, list[tuple[MtCall, tuple]]] = {}
    for pos, ref, alt, vaf, filt, zyg, adr, ada, dp, inc in raw:
        by_pos.setdefault(pos, []).append((MtCall(pos, ref, alt, vaf, filt, zyg, adr, ada), (dp, inc)))
    calls = []
    for pos in sorted(by_pos):
        group = by_pos[pos]
        shared = shares_at_position([c for c, _ in group])
        for c, (_, (dp, inc)) in zip(shared, group):
            calls.append(Call(c.pos, c.ref, c.alt, c.share, c.filter, dp, c.ad_alt, inc))
    intervals: list[tuple[int, int]] = []
    any_callable = False
    if has_table(con, "callable"):
        any_callable = bool(con.execute("SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample_id]).fetchone()[0])
        intervals = [(int(a), int(b)) for a, b in con.execute(
            "SELECT start_pos, end_pos FROM callable WHERE sample = ? AND chrom = 'chrM' ORDER BY start_pos",
            [sample_id]).fetchall()]  # fmt: skip
    return calls, intervals, any_callable


def data_status(calls: list[Call], intervals: list[tuple[int, int]]) -> str:
    if not calls and not intervals:
        return "no_data"
    if not intervals:
        return "no_callable"
    if not calls:
        return "no_chrm_calls"
    return "ok"


def state_of(share: float | None) -> str:
    if share is None:
        return "unknown_share"
    return "homoplasmic" if share >= MITO_HOMOPLASMIC else "heteroplasmic" if share >= FLOOR else "low_level"


# --- artefact checks ----------------------------------------------------------------------------------


def in_length_tract(pos: int, end: int) -> bool:
    return any(a <= end and pos <= b for a, b in LENGTH_TRACTS)


def vcf_flags(c: Call, refseq: str, gnomad: dict[tuple[int, str, str], dict[str, Any]] | None = None) -> list[str]:
    """Flags that need only the VCF (and gnomAD's chrM file when given)."""
    flags = []
    start, end = allele_span(c.pos, c.ref, c.alt, refseq)
    indel_in_repeat = len(c.ref) != len(c.alt) and end - start + 1 >= REPEAT_MIN
    if indel_in_repeat or in_length_tract(c.pos, max(end, c.pos + len(c.ref) - 1)):
        flags.append("length_in_repeat")
    if not c.passed:
        flags.append("caller_filter")
    if (c.ad_alt is not None and c.ad_alt < MIN_ALT_READS) or (c.dp is not None and c.dp < MIN_DP_MITO):
        flags.append("few_reads")
    low = c.share is not None and c.share < 0.5  # gnomAD's flag is about shares below 50%
    if low and gnomad and (g := gnomad.get(c.key)) and g.get("common_low_heteroplasmy"):
        flags.append("common_low_level")
    if c.in_callable is False:
        flags.append("outside_callable")
    return flags


def read_flags(ev: dict[str, Any] | None) -> list[str]:
    """Flags from the reads at one SNV (see `read_evidence`)."""
    if not ev or not ev.get("alt_reads"):
        return []
    flags = []
    alt_n, ref_n = ev["alt_reads"], ev["ref_reads"]
    alt_fwd = ev["alt_fwd"] / alt_n
    ref_fwd = ev["ref_fwd"] / ref_n if ref_n else 0.5
    if (alt_fwd >= STRAND_ALT_MAX and 1 - ref_fwd >= STRAND_REF_MIN) or \
       (1 - alt_fwd >= STRAND_ALT_MAX and ref_fwd >= STRAND_REF_MIN):  # fmt: skip
        flags.append("strand_bias")
    excess = ev.get("nm_excess")
    mate_alt, mate_ref = ev.get("mate_elsewhere_alt") or 0.0, ev.get("mate_elsewhere_ref") or 0.0
    if (excess is not None and excess >= NUMT_EXCESS) or (mate_alt >= MATE_ELSEWHERE and mate_alt >= 2 * mate_ref):
        flags.append("nuclear_copy")
    return flags


def hard_flags(share: float | None, flags: list[str]) -> list[str]:
    """The flags that make a call an artefact. On a homoplasmic call only the caller's filter counts: a length
    variant or a strand imbalance cannot make nearly every read carry an allele that is not there."""
    if share is not None and share >= MITO_HOMOPLASMIC:
        return [f for f in flags if f == "caller_filter"]
    return [f for f in flags if f in HARD_FLAGS]


def status_of(flags: list[str]) -> str:
    """Status of a heteroplasmic call: heteroplasmy | uncertain | likely_artefact."""
    if any(f in HARD_FLAGS for f in flags):
        return "likely_artefact"
    if any(f in SOFT_FLAGS for f in flags):
        return "uncertain"
    return "heteroplasmy"


def _base_at(pos0: int, cigar: str, seq: str, qual: str, target: int) -> tuple[str, int] | None:
    """(base, base quality) of a read at a 1-based reference position, or None (deleted / not covered)."""
    ref, q = pos0, 0
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            if ref <= target < ref + n:
                i = q + target - ref
                return seq[i], ord(qual[i]) - 33 if qual != "*" else 40
            ref += n
            q += n
        elif op in "IS":
            q += n
        elif op in "DN":
            if ref <= target < ref + n:
                return None
            ref += n
    return None


def read_evidence(reads: Path | str, snvs: list[tuple[int, str, str]], work: Path,
                  fasta: Path = REF_FASTA) -> dict[tuple[int, str, str], dict[str, Any]]:  # fmt: skip
    """Per SNV: reads with the alt and the reference base (base quality >= MIN_BASEQ; duplicates, secondary,
    supplementary and QC-failed reads dropped), their strands, their mean edit distance (NM) and how many have
    their mate on another chromosome."""
    from .vcftools import require

    require("samtools")
    out: dict[tuple[int, str, str], dict[str, Any]] = {}
    work.mkdir(parents=True, exist_ok=True)
    env = _local_env(work / "tmp")
    for pos, ref, alt in snvs:
        proc = subprocess.run(["samtools", "view", "-T", str(fasta), "-F", "0xF04", str(reads), f"chrM:{pos}-{pos}"],
                              capture_output=True, text=True, env=env, check=False)  # fmt: skip
        if proc.returncode != 0:
            raise RuntimeError(f"samtools view failed at chrM:{pos}: {proc.stderr.strip()[-400:]}")
        stats = {b: {"n": 0, "fwd": 0, "nm": 0, "nm_n": 0, "mate": 0, "lowmq": 0} for b in (ref, alt)}
        depth = 0
        for line in proc.stdout.splitlines():
            f = line.split("\t", 11)
            if len(f) < 11:
                continue
            got = _base_at(int(f[3]), f[5], f[9], f[10], pos)
            if got is None or got[1] < MIN_BASEQ:
                continue
            depth += 1
            s = stats.get(got[0])
            if s is None:
                continue
            flag = int(f[1])
            s["n"] += 1
            s["fwd"] += not flag & 16
            s["lowmq"] += int(f[4]) < 20
            s["mate"] += f[6] not in ("=", "*", "chrM")
            m = re.search(r"\tNM:i:(\d+)", "\t" + (f[11] if len(f) > 11 else ""))
            if m:
                s["nm"] += int(m.group(1))
                s["nm_n"] += 1
        a, r = stats[alt], stats[ref]
        excess = None
        if a["nm_n"] and r["nm_n"]:
            excess = round(a["nm"] / a["nm_n"] - r["nm"] / r["nm_n"] - 1, 3)
        out[(pos, ref, alt)] = {
            "depth": depth, "alt_reads": a["n"], "ref_reads": r["n"],
            "share_reads": round(a["n"] / depth, 4) if depth else None,
            "alt_fwd": a["fwd"], "alt_rev": a["n"] - a["fwd"], "ref_fwd": r["fwd"], "ref_rev": r["n"] - r["fwd"],
            "nm_excess": excess,
            "mate_elsewhere_alt": round(a["mate"] / a["n"], 4) if a["n"] else None,
            "mate_elsewhere_ref": round(r["mate"] / r["n"], 4) if r["n"] else None,
            "low_mapq_alt": round(a["lowmq"] / a["n"], 4) if a["n"] else None,
        }  # fmt: skip
    return out


# --- gnomAD's mtDNA frequencies ------------------------------------------------------------------------


def gnomad_path() -> Path | None:
    import os

    env = os.environ.get("GENOMEMO_GNOMAD_MT")
    p = Path(env) if env else GNOMAD_MT
    return p if p.is_file() else None


def gnomad_lookup(keys: list[tuple[int, str, str]], path: Path | None = None,
                  fasta: Path = REF_FASTA) -> dict[tuple[int, str, str], dict[str, Any]]:  # fmt: skip
    """gnomAD v3.1 chrM fields for the given alleles (normalised the project's way first)."""
    path = path or gnomad_path()
    if path is None or not keys:
        return {}
    positions = sorted({p for p, _, _ in keys})
    regions = ",".join(f"chrM:{max(1, p - 20)}-{p + 20}" for p in positions)
    fmt = ("%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/AN\\t%INFO/AF_hom\\t%INFO/AF_het\\t%INFO/max_hl\\t%INFO/pop_AN\\t"
           "%INFO/pop_AF_hom\\t%INFO/pop_AF_het\\t%INFO/common_low_heteroplasmy\\n")  # fmt: skip
    script = (f"bcftools view -r {regions} -Ou {shlex.quote(str(path))} "
              f"| bcftools norm -m -any -f {shlex.quote(str(fasta))} -c w -Ou - 2>/dev/null "
              f"| bcftools query -f '{fmt}' -")  # fmt: skip
    proc = subprocess.run(["bash", "-c", script], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"reading gnomAD's chrM file failed: {proc.stderr.strip()[-400:]}")
    want = set(keys)
    out = {}

    def num(x: str) -> float | None:
        return None if x in (".", "") else float(x)

    for line in proc.stdout.splitlines():
        pos, ref, alt, filt, an, af_hom, af_het, max_hl, pop_an, pop_hom, pop_het, clh = line.split("\t")
        key = (int(pos), ref, alt)
        if key not in want:
            continue
        pans = [num(x) for x in pop_an.strip("[]").split("|")] if pop_an not in (".", "") else []
        phom = [num(x) for x in pop_hom.strip("[]").split("|")] if pop_hom not in (".", "") else []
        phet = [num(x) for x in pop_het.strip("[]").split("|")] if pop_het not in (".", "") else []
        i = GNOMAD_POPS.index("eas")
        out[key] = {
            "gnomad_filter": filt, "gnomad_an": num(an), "gnomad_af_hom": num(af_hom), "gnomad_af_het": num(af_het),
            "gnomad_max_hl": num(max_hl),
            "gnomad_an_eas": pans[i] if len(pans) > i else None,
            "gnomad_af_hom_eas": phom[i] if len(phom) > i else None,
            "gnomad_af_het_eas": phet[i] if len(phet) > i else None,
            "common_low_heteroplasmy": clh not in (".", "0", ""),
        }  # fmt: skip
    return out


# --- MT-RNR1 -----------------------------------------------------------------------------------------------


@dataclass
class Rnr1Call:
    status: str  # called | low_confidence | no_call | no_data | not_run
    allele: str | None = None  # what goes to PharmCAT: a named allele or "Reference"
    risk: str | None = None
    function: str | None = None
    share: float | None = None
    doubt: bool = False
    note: str | None = None
    reason: str | None = None  # why there is no call
    carried: list[str] = field(default_factory=list)  # "m.1555A>G 97%" for every named allele seen at any share
    unread: list[str] = field(default_factory=list)  # named alleles whose position could not be read
    others: list[str] = field(default_factory=list)  # other variants on a named position


def _pct(x: float | None) -> str:
    return "unknown share" if x is None else f"{x:.0%}" if x >= 0.02 else f"{x:.1%}"


def call_mt_rnr1(sample_status: str, alleles: list[NamedAllele], gs: dict[str, dict[str, Any]],
                 calls: list[Call], flags: dict[tuple[int, str, str], list[str]], *,
                 mixture: bool = False) -> Rnr1Call:  # fmt: skip
    """The MT-RNR1 call from the genotype of every named allele (`gs`, name -> genotype_sites row), the chrM calls
    with their shares and each call's artefact flags. `mixture`: the sample looks like two people's DNA. See the
    module rules (MT-RNR1)."""
    if not alleles:
        return Rnr1Call("not_run", reason="PharmCAT's MT-RNR1 allele list is not installed (`genomemo fetch pharmcat`), "
                                          "so no MT-RNR1 position was looked up")  # fmt: skip
    if sample_status == "no_data":
        return Rnr1Call("no_data", reason="the data has no mitochondrial DNA (no chrM calls, no callable chrM)")
    if sample_status == "no_chrm_calls":
        return Rnr1Call("no_call", reason="chrM is callable but the VCF has no chrM call at all: the caller seems to "
                                          "have skipped chrM, so MT-RNR1 cannot be read")  # fmt: skip
    by_key = {c.key: c for c in calls}
    seen: list[tuple[NamedAllele, Call]] = []
    unread: list[NamedAllele] = []
    others: list[str] = []
    other_increased = False
    for a in alleles:
        if a.pos is None:
            continue
        g = gs.get(a.name)
        st = g["status"] if g else "unknown"
        if st in ("het", "hom", "hemi", "het_alt"):
            seen.append((a, by_key[(a.pos, a.ref, a.alt)]))
        elif st == "unknown":
            unread.append(a)
        elif st == "other_allele":
            others.append(f"{a.name} position: {g.get('overlapping')}")
            other_increased = other_increased or a.risk == "increased"
    # m.961T>del+Cn: the T deletion at 961 together with an insertion of C in the same tract
    t_del = next((x for x in seen if x[0].name == "m.961T>del"), None)
    c_ins = [c for c in calls if 954 <= c.pos <= 965 and len(c.alt) > len(c.ref) and set(c.alt[len(c.ref):]) == {"C"}]
    plus_c = next((a for a in alleles if a.name == DEL_PLUS_C), None)
    if t_del and c_ins and plus_c:
        seen = [x for x in seen if x[0].name != "m.961T>del"]
        ins = max(c_ins, key=lambda c: c.share or 0)
        both = [t_del[1], ins]
        share = min((c.share for c in both if c.share is not None), default=None)
        filt = next((c.filter for c in both if not c.passed), "PASS")
        merged = Call(t_del[1].pos, t_del[1].ref, t_del[1].alt, share, filt, t_del[1].dp, t_del[1].ad_alt,
                      t_del[1].in_callable)  # fmt: skip
        flags = {**flags, merged.key: sorted(set(flags.get(t_del[1].key, [])) | set(flags.get(ins.key, [])))}
        seen.append((plus_c, merged))
    out = Rnr1Call("no_call", carried=[f"{a.name} {_pct(c.share)}" for a, c in seen],
                   unread=[a.name for a in unread], others=others)  # fmt: skip
    usable: list[tuple[NamedAllele, Call, list[str]]] = []
    blocked: list[str] = []
    for a, c in seen:
        fl = flags.get(c.key, [])
        hard = hard_flags(c.share, fl)
        if c.share is not None and c.share < FLOOR:
            if a.risk == "increased":
                blocked.append(f"{a.name} is seen in {_pct(c.share)} of reads, below the {FLOOR:.0%} at which this "
                               "module can tell a real second mtDNA from an artefact or from reads of nuclear copies "
                               "of mtDNA")  # fmt: skip
            continue
        if hard:
            if a.risk == "increased":
                blocked.append(f"{a.name} is seen ({_pct(c.share)} of reads) but the call looks like an artefact "
                               f"({', '.join(hard)})")  # fmt: skip
            continue
        usable.append((a, c, fl))
    if blocked:
        out.reason = "; ".join(blocked) + ". Only a clinical test can settle it."
        return out
    usable.sort(key=lambda x: (RISK_ORDER[x[0].risk], -(x[1].share or 0)))
    unread_increased = [a.name for a in unread if a.risk == "increased"]
    if unread_increased and not (usable and usable[0][0].risk == "increased"):
        out.reason = (
            "there are chrM calls but no callable region on chrM, so a missing MT-RNR1 variant cannot be read as absent"
            if sample_status == "no_callable" else
            f"the position of {', '.join(unread_increased)} could not be read (not callable), so the variants that "
            "change the advice cannot be ruled out")  # fmt: skip
        return out
    notes: list[str] = []
    doubt = False
    if usable:
        a, c, fl = usable[0]
        out.allele, out.risk, out.function, out.share = a.name, a.risk, a.function, c.share
        state = state_of(c.share)
        if state == "heteroplasmic":
            notes.append(f"heteroplasmic: {_pct(c.share)} of the reads carry {a.name}; CPIC follows a detected "
                         "variant as if all copies carried it")  # fmt: skip
        soft = [f for f in fl if f in SOFT_FLAGS]
        if soft and state == "heteroplasmic":
            doubt = True
            notes.append(f"{a.name}: {', '.join(soft)}")
        if len(usable) > 1:
            doubt = doubt or usable[1][0].risk != a.risk
            notes.append("also carried: " + ", ".join(f"{x.name} ({x.risk} risk, {_pct(y.share)})"
                                                     for x, y, _ in usable[1:]))  # fmt: skip
        if unread_increased:
            doubt = True
            notes.append(f"not readable: {', '.join(unread_increased)}")
    else:
        out.allele, out.risk = "Reference", "normal"
        out.function = "Normal risk of aminoglycoside-induced hearing loss"
        if unread:
            doubt = True
            notes.append(f"not readable: {', '.join(a.name for a in unread)} (uncertain-risk alleles only: they could "
                         "change the result to 'uncertain risk', which carries the same dosing advice)")  # fmt: skip
        if others:  # a doubt only on an increased-risk position; elsewhere it can only mean "uncertain risk"
            doubt = doubt or other_increased
            notes.append("another variant on a named position: " + "; ".join(others))
    if out.allele == "Reference" or out.risk == "normal":
        notes.append("none of CPIC's increased-risk variants (m.1095T>C, m.1494C>T, m.1555A>G) found; CPIC: the "
                     "absence of a variant does not mean no risk of aminoglycoside hearing loss")  # fmt: skip
    if mixture:
        doubt = True
        notes.append("the sample looks like two people's mtDNA mixed (see the reasons)")
    out.doubt = doubt
    out.status = "low_confidence" if doubt else "called"
    out.note = "; ".join(notes) or None
    return out


def pharmcat_outside_calls(con, sample_id: str) -> list:
    """Provider for pgx/outside.py: the stored MT-RNR1 call (none when this module has not run for the sample, so
    PharmCAT's own "not called" stands)."""
    from .pgx.outside import OutsideCall

    row = stored_row(con, sample_id)
    if row is None:
        return []
    checked = "chrM calls, read-checked" if row.get("input") == "reads" else "chrM calls"
    tool = f"genomemo mito ({checked}; PharmCAT {row.get('pharmcat_version')} MT-RNR1 alleles)"
    if row["mt_rnr1_status"] in ("called", "low_confidence") and row.get("mt_rnr1_allele"):
        return [OutsideCall(gene=GENE, tool=tool, diplotype=row["mt_rnr1_allele"], note=row.get("mt_rnr1_note"),
                            doubt=bool(row.get("mt_rnr1_doubt")), origin="mito")]  # fmt: skip
    why = row.get("mt_rnr1_reason") or "MT-RNR1 not read"
    return [OutsideCall(gene=GENE, tool=tool, reason=f"{REASON_PREFIX}{why}", origin="mito")]


# --- disease variants ------------------------------------------------------------------------------------


def clinvar_rows(con, keys: list[tuple[int, str, str]]) -> dict[tuple[int, str, str], dict[str, Any]]:
    from .queries import has_table

    if not keys or not has_table(con, "clinvar"):
        return {}
    con.execute("CREATE OR REPLACE TEMP TABLE _mito_keys (pos INTEGER, ref VARCHAR, alt VARCHAR)")
    con.executemany("INSERT INTO _mito_keys VALUES (?, ?, ?)", keys)
    cur = con.execute(
        """
        SELECT v.pos, v.ref, v.alt, v.gene, v.rsid, v.variation_id, v.sig, v.is_plp, v.conflicting_with_plp, v.stars,
               v.clnsig, v.review_status, v.conditions
        FROM clinvar v SEMI JOIN _mito_keys k ON v.pos = k.pos AND v.ref = k.ref AND v.alt = k.alt
        WHERE v.chrom = 'chrM'
          AND (v.is_plp OR v.conflicting_with_plp OR v.sig IN ('risk', 'drug_response', 'protective'))
        """
    )
    cols = [d[0] for d in cur.description]
    out = {}
    for r in cur.fetchall():
        d = dict(zip(cols, r))
        out[(d["pos"], d["ref"], d["alt"])] = d
    return out


def disease_tier(cv: dict[str, Any], state: str, flags: list[str], g: dict[str, Any] | None) -> tuple[str, list[str]]:
    reasons: list[str] = []
    share = {"homoplasmic": 1.0}.get(state)
    hard = hard_flags(share, flags)
    af_hom = (g or {}).get("gnomad_af_hom")
    af_eas = (g or {}).get("gnomad_af_hom_eas") if ((g or {}).get("gnomad_an_eas") or 0) >= MIN_AN_EAS else None
    common = max([x for x in (af_hom, af_eas) if x is not None], default=None)
    if state in ("low_level", "unknown_share") or hard or "outside_callable" in flags:
        why = f"share {state}" if state in ("low_level", "unknown_share") else ", ".join(hard or ["outside_callable"])
        reasons.append(f"the call cannot be told from an artefact ({why})")
        return "check", reasons
    if cv["sig"] in ("risk", "drug_response", "protective"):
        if (cv["stars"] or 0) == 0:
            return "review", ["ClinVar entry has no assertion criteria (0 stars)"]
        return "info", reasons
    if cv["conflicting_with_plp"] and not cv["is_plp"]:
        return "review", ["submitters disagree on the classification"]
    if common is not None and common > COMMON_AF_HOM:
        why = (f"gnomAD homoplasmic frequency {common:.3g} is above {COMMON_AF_HOM:.0%}: too common for a variant "
               "that usually causes disease on its own")  # fmt: skip
        return "review", [why]
    if (cv["stars"] or 0) == 0:
        return "review", ["ClinVar entry has no assertion criteria (0 stars)"]
    if (cv["stars"] or 0) >= 2:
        return "act", reasons
    return "look", ["single-submitter classification"]


# --- one sample --------------------------------------------------------------------------------------------

VARIANT_SCHEMA = [
    ("pos", "INTEGER"), ("ref", "VARCHAR"), ("alt", "VARCHAR"), ("kinds", "VARCHAR[]"), ("share", "DOUBLE"),
    ("state", "VARCHAR"), ("status", "VARCHAR"), ("flags", "VARCHAR[]"), ("filter", "VARCHAR"), ("dp", "INTEGER"),
    ("alt_reads", "INTEGER"), ("in_callable", "BOOLEAN"), ("read_checked", "BOOLEAN"), ("share_reads", "DOUBLE"),
    ("alt_fwd", "INTEGER"), ("alt_rev", "INTEGER"), ("ref_fwd", "INTEGER"), ("ref_rev", "INTEGER"),
    ("nm_excess", "DOUBLE"), ("mate_elsewhere_alt", "DOUBLE"), ("mate_elsewhere_ref", "DOUBLE"),
    ("mt_rnr1_allele", "VARCHAR"), ("gene", "VARCHAR"), ("rsid", "VARCHAR"), ("variation_id", "VARCHAR"),
    ("sig", "VARCHAR"), ("stars", "INTEGER"), ("clnsig", "VARCHAR"), ("review_status", "VARCHAR"),
    ("conditions", "VARCHAR"), ("tier", "VARCHAR"), ("reasons", "VARCHAR[]"),
    ("gnomad_af_hom", "DOUBLE"), ("gnomad_af_het", "DOUBLE"), ("gnomad_af_hom_eas", "DOUBLE"),
    ("gnomad_af_het_eas", "DOUBLE"), ("gnomad_an_eas", "DOUBLE"), ("gnomad_max_hl", "DOUBLE"),
    ("gnomad_filter", "VARCHAR"),
]  # fmt: skip

SUMMARY_SCHEMA = [
    ("status", "VARCHAR"), ("reasons", "VARCHAR[]"), ("input", "VARCHAR"), ("callable_bp", "INTEGER"),
    ("median_depth", "DOUBLE"), ("n_calls", "INTEGER"), ("n_homoplasmic", "INTEGER"), ("n_heteroplasmy", "INTEGER"),
    ("n_uncertain", "INTEGER"), ("n_likely_artefact", "INTEGER"), ("n_low_level", "INTEGER"),
    ("mt_rnr1_status", "VARCHAR"), ("mt_rnr1_allele", "VARCHAR"), ("mt_rnr1_risk", "VARCHAR"),
    ("mt_rnr1_function", "VARCHAR"), ("mt_rnr1_share", "DOUBLE"), ("mt_rnr1_doubt", "BOOLEAN"),
    ("mt_rnr1_note", "VARCHAR"), ("mt_rnr1_reason", "VARCHAR"), ("mt_rnr1_carried", "VARCHAR[]"),
    ("mt_rnr1_unread", "VARCHAR[]"), ("n_disease_act", "INTEGER"), ("n_disease_look", "INTEGER"),
    ("n_disease_other", "INTEGER"), ("pharmcat_version", "VARCHAR"), ("gnomad_version", "VARCHAR"),
    ("floor", "DOUBLE"), ("callable_gaps", "INTEGER"), ("mixture_suspected", "BOOLEAN"), ("not_covered", "VARCHAR[]"),
]  # fmt: skip


def analyse(con, sample_id: str, *, reads: Path | str | None = None, mt_rnr1_json: dict[str, Any] | None = None,
            pharmcat_version: str | None = None, gnomad: Path | None = None, work: Path | None = None,
            refseq: str | None = None) -> tuple[dict[str, Any], list[dict[str, Any]]]:  # fmt: skip
    """The `mito` row and the `mito_variants` rows of one sample from the lake (`calls`, `callable`, `clinvar`).
    `reads`: the sample's CRAM/BAM for the read checks (None: VCF-level checks only)."""
    refseq = refseq or chrm_sequence()
    if mt_rnr1_json is None:
        mt_rnr1_json = pharmcat_mt_rnr1()
    alleles = named_alleles(mt_rnr1_json, refseq)  # an empty dict (no bundle) gives none: MT-RNR1 is then not_run
    calls, intervals, _ = load_calls(con, sample_id)
    status = data_status(calls, intervals)
    summary: dict[str, Any] = {c: ([] if t.endswith("[]") else None) for c, t in SUMMARY_SCHEMA}
    summary.update(status=status, input="reads" if reads else "vcf", floor=FLOOR, not_covered=list(NOT_COVERED),
                   pharmcat_version=pharmcat_version, n_calls=len(calls),
                   callable_bp=sum(min(b, MT_LENGTH) - max(a, 1) + 1 for a, b in intervals))  # fmt: skip
    if status != "ok":
        summary["reasons"].append(STATUSES[status])
    dps = sorted(c.dp for c in calls if c.dp is not None)
    summary["median_depth"] = float(dps[len(dps) // 2]) if dps else None

    gpath = gnomad or gnomad_path()
    summary["gnomad_version"] = "gnomAD v3.1 chrM" if gpath else None
    gn = gnomad_lookup([c.key for c in calls], gpath) if gpath and calls else {}
    flags = {c.key: vcf_flags(c, refseq, gn) for c in calls}
    hetero = [c for c in calls if state_of(c.share) == "heteroplasmic"]
    cv = clinvar_rows(con, [c.key for c in calls])
    named_keys = {(a.pos, a.ref, a.alt): a.name for a in alleles if a.pos is not None}
    evidence: dict[tuple[int, str, str], dict[str, Any]] = {}
    if reads is not None:
        check = [c.key for c in calls if c.is_snv and (state_of(c.share) == "heteroplasmic" or c.key in cv
                                                       or c.key in named_keys) and (c.share or 0) < MITO_HOMOPLASMIC]  # fmt: skip
        evidence = read_evidence(reads, check, (work or RESULTS / sample_id) / "work")
        for k, ev in evidence.items():
            flags[k] = flags[k] + [f for f in read_flags(ev) if f not in flags[k]]
    clean = sum(status_of(flags[c.key]) == "heteroplasmy" for c in hetero)
    gaps = max(0, len(_merge(intervals)) - 1) if intervals else None
    summary["callable_gaps"] = gaps
    from .ingest.sample import callable_origin

    # Many gaps mean two sequences only in regions made from the reads (see `callable_origin`).
    gaps_tell = callable_origin(con, sample_id, "chrM") in (None, "reads")
    mixture = clean > MAX_CLEAN_HETEROPLASMY or (gaps_tell and (gaps or 0) > MT_MAX_GAPS)
    if mixture:
        summary["mixture_suspected"] = True
        summary["reasons"].append(
            f"{clean} positions show two clean mtDNA sequences and the callable chrM has {gaps} gaps (single people in "
            f"the validation: at most {MAX_CLEAN_HETEROPLASMY} and {MT_MAX_GAPS}): this looks like two people's DNA "
            "(contamination or a mix-up), so every mixed position is uncertain")  # fmt: skip
        for c in hetero:
            flags[c.key] = flags[c.key] + ["mixture_suspected"]
    else:
        summary["mixture_suspected"] = False

    sites = [Site("chrM", a.pos, a.ref, a.alt, a.name) for a in alleles if a.pos is not None]
    gs = {r["site_id"]: r for r in genotype_sites(con, sample_id, sites, sex=None)} if sites else {}
    rnr1 = call_mt_rnr1(status, alleles, gs, calls, flags, mixture=mixture)
    summary.update(mt_rnr1_status=rnr1.status, mt_rnr1_allele=rnr1.allele, mt_rnr1_risk=rnr1.risk,
                   mt_rnr1_function=rnr1.function, mt_rnr1_share=rnr1.share, mt_rnr1_doubt=rnr1.doubt,
                   mt_rnr1_note=rnr1.note, mt_rnr1_reason=rnr1.reason, mt_rnr1_carried=rnr1.carried,
                   mt_rnr1_unread=rnr1.unread)  # fmt: skip

    rows = []
    for c in calls:
        state = state_of(c.share)
        kinds = []
        if state == "heteroplasmic":
            kinds.append("heteroplasmy")
        if c.key in cv:
            kinds.append("disease")
        if c.key in named_keys or (rnr1.allele == DEL_PLUS_C and 954 <= c.pos <= 965 and len(c.ref) != len(c.alt)):
            kinds.append("mt_rnr1")
        if not kinds:
            continue
        fl = flags[c.key]
        ev = evidence.get(c.key) or {}
        g = gn.get(c.key) or {}
        row: dict[str, Any] = {col: ([] if t.endswith("[]") else None) for col, t in VARIANT_SCHEMA}
        row.update(pos=c.pos, ref=c.ref, alt=c.alt, kinds=kinds, share=c.share, state=state, flags=fl,
                   status=status_of(fl) if state == "heteroplasmic" else None, filter=c.filter, dp=c.dp,
                   alt_reads=c.ad_alt, in_callable=c.in_callable, read_checked=c.key in evidence,
                   mt_rnr1_allele=named_keys.get(c.key), **{k: ev.get(k) for k in (
                       "share_reads", "alt_fwd", "alt_rev", "ref_fwd", "ref_rev", "nm_excess", "mate_elsewhere_alt",
                       "mate_elsewhere_ref")},
                   **{k: g.get(k) for k in ("gnomad_af_hom", "gnomad_af_het", "gnomad_af_hom_eas", "gnomad_af_het_eas",
                                            "gnomad_an_eas", "gnomad_max_hl", "gnomad_filter")})  # fmt: skip
        if c.key in cv:
            d = cv[c.key]
            row.update({k: d[k] for k in ("gene", "rsid", "sig", "stars", "clnsig", "review_status", "conditions")},
                       variation_id=None if d["variation_id"] is None else str(d["variation_id"]))  # fmt: skip
            row["tier"], row["reasons"] = disease_tier(d, state, fl, g)
        rows.append(row)
    summary.update(
        n_homoplasmic=sum(state_of(c.share) == "homoplasmic" for c in calls),
        n_heteroplasmy=sum(status_of(flags[c.key]) == "heteroplasmy" for c in hetero),
        n_uncertain=sum(status_of(flags[c.key]) == "uncertain" for c in hetero),
        n_likely_artefact=sum(status_of(flags[c.key]) == "likely_artefact" for c in hetero),
        n_low_level=sum(state_of(c.share) == "low_level" for c in calls),
        n_disease_act=sum(r["tier"] == "act" for r in rows),
        n_disease_look=sum(r["tier"] == "look" for r in rows),
        n_disease_other=sum(r["tier"] not in (None, "act", "look") for r in rows),
    )
    return summary, rows


# --- tables and the command ---------------------------------------------------------------------------------


def _write(table: str, schema: list[tuple[str, str]], sample_id: str, rows: list[dict[str, Any]]) -> Path:
    import duckdb

    out_dir = staging.stage(LAKE / table / f"sample={sample_id}")
    out = out_dir / f"{table}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in schema)})")
    if rows:
        con.executemany(f"INSERT INTO t VALUES ({', '.join('?' for _ in schema)})",
                        [[r[c] for c, _ in schema] for r in rows])  # fmt: skip
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return staging.publish(out_dir) / out.name


def stored_row(con, sample_id: str) -> dict[str, Any] | None:
    """The stored `mito` row of one sample; None when the module never ran for it (no row is not a result)."""
    from .queries import has_table

    if not has_table(con, TABLE):
        return None
    cur = con.execute(f"SELECT * EXCLUDE (sample) FROM {TABLE} WHERE sample = ?", [sample_id])
    cols = [d[0] for d in cur.description]
    r = cur.fetchone()
    return dict(zip(cols, r)) if r else None


def stored_variants(con, sample_id: str) -> list[dict[str, Any]]:
    """The stored `mito_variants` rows of one sample, by position (empty when there are none or it never ran:
    ask `stored_row` which)."""
    from .queries import has_table

    if not has_table(con, TABLE_VARIANTS):
        return []
    cur = con.execute(f"SELECT * EXCLUDE (sample) FROM {TABLE_VARIANTS} WHERE sample = ? ORDER BY pos, ref, alt",
                      [sample_id])  # fmt: skip
    cols = [d[0] for d in cur.description]
    return [dict(zip(cols, r)) for r in cur.fetchall()]


def build_mito(sample: Sample, use_reads: bool = True) -> dict[str, Any]:
    """One registered sample -> lake tables `mito` and `mito_variants`, data/results/mito/<id>/ and a `sources`
    row. Run after `genomemo ingest sample` (and before `genomemo pgx run`, which takes the MT-RNR1 call)."""
    from .pgx.pharmcat import find_bundle

    t0 = time.time()
    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    try:
        bundle = find_bundle()
        mt_rnr1_json, version = pharmcat_mt_rnr1(bundle.jar), bundle.version
    except FileNotFoundError:  # no PharmCAT: MT-RNR1 is not_run; disease variants and heteroplasmy still run
        mt_rnr1_json, version = {}, None
    con = db.connect()
    reads = sample.cram if use_reads and sample.cram is not None else None
    if reads is not None:
        from .reads.callable import alignment_header, check_reference, reference_checksums

        # Positions are GRCh38 (rCRS) coordinates: a file on another reference stops here (ReferenceMismatch).
        if "chrM" not in check_reference(alignment_header(reads), reference_checksums()):
            reads = None  # the alignment names no chrM: nothing to check the calls against
    summary, rows = analyse(con, sample.id, reads=reads, mt_rnr1_json=mt_rnr1_json,
                            pharmcat_version=version, work=out_dir)  # fmt: skip
    shutil.rmtree(out_dir / "work", ignore_errors=True)
    _write(TABLE, SUMMARY_SCHEMA, sample.id, [summary])
    _write(TABLE_VARIANTS, VARIANT_SCHEMA, sample.id, rows)
    seconds = round(time.time() - t0, 1)
    (out_dir / "summary.json").write_text(json.dumps({**summary, "seconds": seconds}, indent=1, ensure_ascii=False))
    db.record_source(
        f"mito_{sample.id}", TABLE, version=f"genomemo mito; PharmCAT {version or 'not installed'} MT-RNR1 alleles",
        source=reads or sample.vcf, url=None, n_rows=len(rows),
        details={"status": summary["status"], "mt_rnr1": summary["mt_rnr1_status"], "input": summary["input"],
                 "gnomad": summary["gnomad_version"], "seconds": seconds,
                 "rules": {"floor": FLOOR, "homoplasmic": MITO_HOMOPLASMIC, "min_alt_reads": MIN_ALT_READS,
                           "min_dp": MIN_DP_MITO, "strand_alt_max": STRAND_ALT_MAX, "strand_ref_min": STRAND_REF_MIN,
                           "numt_excess": NUMT_EXCESS, "mate_elsewhere": MATE_ELSEWHERE,
                           "common_af_hom": COMMON_AF_HOM}},
    )  # fmt: skip
    return {"sample": sample.id, "status": summary["status"], "mt_rnr1": summary["mt_rnr1_status"],
            "rows": len(rows), "seconds": seconds}  # fmt: skip


app = typer.Typer(add_completion=False, no_args_is_help=True,
                  help="Mitochondrial DNA: MT-RNR1 for PharmCAT, disease variants on chrM, heteroplasmy.")  # fmt: skip


@app.callback()
def _group() -> None:
    """Mitochondrial DNA beyond the haplogroup (a callback keeps `run` a subcommand while it is the only one)."""


@app.command("run")
def run_cmd(
    sample_id: str,
    no_reads: Annotated[bool, typer.Option("--no-reads", help="Skip the read checks even when the sample has a CRAM.")] = False,
) -> None:
    """MT-RNR1, chrM disease variants and heteroplasmy for one sample -> `mito`, `mito_variants`. Run it before
    `genomemo pgx run`, which takes the MT-RNR1 call."""
    from .config import get_sample

    print(json.dumps(build_mito(get_sample(sample_id), use_reads=not no_reads), indent=1, ensure_ascii=False))
