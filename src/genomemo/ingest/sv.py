"""Structural variants and copy-number changes from the files a sequencing provider delivers.

Next to the small-variant VCF, a whole-genome provider delivers a breakpoint caller's VCF (DRAGEN SV, Manta style:
DEL, INS, DUP:TANDEM, BND from split and discordant reads, events from 50 bp) and a depth caller's VCF (DRAGEN CNV:
<DEL>/<DUP> from read depth over bins, events from 10 kb, plus REFERENCE segments where it measured the copy number
and found nothing to report). This module reads both, keeps what the sample carries, says how every event hits
genes and known dosage-sensitive regions, matches it to two population callsets, and measures how far the calls can
be trusted. It interprets nothing: no tier, no wording, no "lead" (that is a later stage, designed from the numbers
below). Checked on DRAGEN 4.2.7 files; any VCF 4.2 SV/CNV file parses, but the rules and numbers are DRAGEN's.

Tables (GRCh38; chr1-22, X, Y, M; 1-based closed intervals; per-sample tables under <table>/sample=<id>/)
  sv                one row per event the sample carries, from either file (`source` sv | cnv), filtered records
                    kept with their FILTER and sample FT, never dropped. Records on other contigs and records the
                    sample does not carry (GT 0/0, ./.) are counted in the build stats and left out.
  cnv_ref_segments  the depth caller's REFERENCE segments: where a copy change of its size class was looked for and
                    not found (`cn_matches_expected`, FILTER kept).
  sv_genes          event x gene (Ensembl 116 canonical transcript of every protein-coding gene, and of any gene with
                    a ClinGen dosage score or an inheritance mode), with the gene's dosage scores, LOEUF, pLI,
                    inheritance modes, ACMG SF membership and GenCC disease count. Genes not hit have no row.
  sv_regions        event x ClinGen region (recurrent deletion/duplication regions) with overlap both ways.
  clingen_regions   sample-independent: ClinGen's region curation list, as published (`build_clingen_regions`).
  sv_popfreq        sample-independent, one partition per source: every site of gnomAD-SV v4.1 and of the 1000
                    Genomes high-coverage SV callset (freeze V3), compacted to coordinates, type, length, FILTER,
                    AF, AN, East Asian AF and AN, homozygote counts (`build_popfreq`).

Coordinates
  DEL, DUP, INV   [POS + 1, END]: POS is the padding base before the event (VCF 4.2 for symbolic and sequence
                  alleles alike); svlen = end - start + 1, always positive whatever the sign of SVLEN.
  INS             start = end = POS: the insertion lies between POS and POS + 1. ins_len from the sequence, SVLEN
                  or SVINSLEN; unknown when the caller assembled only the two ends (LEFT/RIGHT_SVINSSEQ: ins_kind
                  unknown_length, ins_len NULL, ins_len_min = the bases it did see; never 0). DRAGEN writes a small
                  tandem duplication as an insertion with DUPSVLEN: ins_kind tandem_duplication, dup_len.
  BND             one row per adjacency: of the two records naming each other in MATEID, the one first in karyotype
                  order stands, with mate_chrom, mate_pos, mate_id. bnd_kind from the join (VCF 4.2 section 5.4):
                  inter_chromosomal | inversion_like (t]p], [p[t) | deletion_like | duplication_like. A lone breakend
                  whose mate is off the primary contigs is kept and flagged mate_off_primary_contigs.
  depth calls     <DEL>/<DUP>: [POS + 1, END]. A REFERENCE segment (ALT '.') has no padding base: [POS, END]. <CNV>
                  is typed DEL or DUP from its copy number against the expected copies.

Copies and zygosity follow config.expected_copies (a man: one chrX copy outside the PARs, one chrY). There a
breakpoint call of 1/1 or 1 is `hemi`; 0/1 is kept as `het` with the flag het_on_one_copy (DRAGEN SV writes diploid
genotypes on a man's chrX; such a call is not confident). A depth call's zygosity comes from its copy number: a
deletion to one copy of two is het, to none hom; a gain of one copy is het; two or more extra copies are `unknown`
(one chromosome or both cannot be told). Events on a chromosome the person does not have are flagged
on_absent_chromosome.

One event, two callers (`merge_callers`). A depth event and a breakpoint DEL/DUP of the same type with reciprocal
overlap >= 0.5 are one event: paired one to one, greedily by overlap. Both rows stay and name each other
(`merged_with`, `merged_overlap`, `also_called_by`); `is_representative` marks the row that stands for the event: the
breakpoint call when it passed its filters (base-pair breakpoints), else the depth call when that passed, else the
breakpoint call. The representative breakpoint row carries the depth call's copy number (copy_number_from cnv_match).
`support` both_callers | breakpoints_only | depth_only. Every count of events uses representative rows only.
Against DRAGEN's own merged file (cnv_sv.vcf.gz, MatchSv), over 91 people: 25,970 pairs both ways; 2,679 paired here
only, 2,156 of them because DRAGEN used the breakpoint call to refine the depth call's ends instead of pairing; 1,456
paired by DRAGEN only, all under 10 kb (tables/merge_vs_dragen.tsv, per person).

Confident (`confident`, reasons in `not_confident`; an empty list is confident)
  filter:<F>, sample_filter:<FT>   the caller's own filters (DRAGEN SV: MinQUAL, NoPairSupport, MaxDepth, ...; CNV:
                                   cnvQual, cnvLength, dinucQual, highCN, cnvBinSupportRatio, cnvCopyRatio)
  low_gq                           breakpoint call with GQ < 20
  single_caller                    a DEL or DUP of 10 kb or more that only one caller reports, when both files
                                   were read (second_caller_not_read when only one file was given). Measured
                                   in Validation 2: precision of PASS DELs of 10 kb or more is 94-99% with
                                   both callers and 6-76% with one.
  depth_contradicts                a breakpoint DEL/DUP of 10 kb or more of which >= 50% lies in depth segments
                                   that found the expected copy number (`depth_ref_share`)
  copies_unknown, copy_number_unchanged, het_on_one_copy, on_absent_chromosome
Flags that are not reasons: ig_tr_locus (the event touches an immunoglobulin or T-cell receptor gene, where B and T
cells rearrange their own DNA: in cell-line DNA those somatic deletions look inherited), mate_off_primary_contigs.
`segdup_share` (share of a span in segmental duplications) and `ends_in_segdup` (0-2 ends in one or within 2 kb) come
from the lake table hard_to_map when it exists (`segdup_overlap`); NULL means not annotated.

Genes hit (`sv_genes`, SQL in GENE_HITS_SQL; exons from the canonical-transcript GFF, cached in _sv/)
  hit       whole_gene (the span covers the transcript) | coding (coding bases removed or duplicated, an insertion
            point or a breakend inside coding sequence) | utr (exon of a coding gene, no coding base) | exonic (exon
            of a non-coding gene) | intronic (inside the transcript, no exon)
  exons     n_exons_hit and exons_hit (exon ranks), n_exons_whole, coding_exons_hit, cds_bp_hit, cds_share,
            breakpoints_in_transcript (0 for a whole-gene event), cds_ends_hit (start / stop codon on the gene's
            strand)
  frame     only when it can be told: a deletion or duplication inside one coding stretch (its length mod 3), or one
            that removes whole coding exons and keeps both CDS ends (coding bases removed mod 3); an insertion in
            coding sequence (ins_len mod 3; unknown length: unknown). A breakpoint inside an exon, or a CDS end in
            the span: unknown. Whole gene, no coding hit, BND: NULL. Splicing, the reading frame of a duplication
            that is not tandem, and the transcript a tissue uses are not assessed.
  BND       each breakend is a point (via breakend, breakend 1 or 2); a point inside coding sequence is a coding
            hit. An insertion is the point between its two flanking bases.

Population frequency (`match_frequencies`; columns gnomad_* and kg_*)
  DEL / DUP  a site of the same type (or a multiallelic CNV site) with reciprocal overlap >= 0.5, or one starting
             within 250 bp whose length is within a factor of two ("near": the same repeat-unit deletion placed on
             another copy of the unit; seen between parent and child, Validation 1)
  INS        an insertion site within 250 bp whose length is within a factor of two; position only when either
             length is unknown. A tandem duplication written as an insertion may match a DUP site.
  sites      FILTER PASS or MULTIALLELIC only: a site the population callset itself does not trust is no evidence.
             A multiallelic CNV site has no allele frequency; its `af` is CN_NONREF_FREQ, the share of people with
             any copy number other than the usual one, gains and losses together.
  best site  largest overlap, then nearest, then closest length, then highest AF. `*_af_max` is the largest AF of
             all matching sites, `*_n_matches` their number.
  match      matched | no_match | not_assessed (BND, INV and chrM events; a source not built). no_match means no site
             met the rule. It is NOT rare: breakpoints of the same variant differ between callers, a repeat-region
             event is placed differently by different pipelines, and false positives are unmatched too; Validation 5
             gives the shares. A frequency is written only for a matched site: never 0 for "no match".

Absence is not a result. Short-read callers miss a quarter to over half of real SVs (Validation 2: recall of PASS
calls 45-74% for deletions by size, 40% for insertions), more in repeats and segmental duplications, and they cannot
see most balanced inversions, insertions longer than a read pair can span, or events between near-identical copies
(the 3.7 kb alpha-globin deletion: 1 of 315 carriers seen, Validation 4). So for any event under 10 kb, any
insertion, inversion or translocation, no record means nothing, and this module has no function and no table that
answers "no SV here". From 10 kb up the depth caller's reference segments say "no copy change of 10 kb or more seen
here", never "no deletion": a shorter change inside, a balanced rearrangement, a change between near-identical copies
or in a region the caller filters is not covered, and even true deletions of 10-100 kb lie in reference segments
(18.6% of them in the assembly truth, clustered at a few dozen loci; of 100 kb or more 3 of 279; Validation 2).
`files_copies` reads a reference segment as the expected copies only for the cross-check below and labels it so.

Cross-check with the reads (`cross_check`, in the build stats). Where the project reads copies another way
(gene_copies, hba, cyp2d6, smn), the files' events over the same gene are compared and reported side by side, for
confident events and for every PASS event; nothing is merged. GSTT1 sits on an ALT contig and is not comparable;
SMN1/SMN2 are near-identical and only reported; a depth reference segment over CYP2D6 (4.4 kb) is not compared.

Validation (scripts and per-person tables in data/results/sv_validation/; all public 1000 Genomes genomes: DNA from
cell lines, DRAGEN 4.2.7 files from the public re-analysis)
  1. Trio (scripts/trio.py; tables/trio_summary.tsv, trio_parent_hom_summary.tsv). The stand-in genome with reads
     against his parents' files, same rules (events match by the frequency rule above). An event of the child found
     in neither parent is an upper bound on false positives (true de novo SVs are a handful per genome). Confident
     events: 13,058; 9.9% in neither parent, 5.9% with no parental event of the same type within 250 bp. By type and
     size: DEL 50-299 bp 11.3%, 300-999 3.9%, 1-5 kb 1.5% (7/470), 5-10 kb 0/118, 10-100 kb 0/24, 100 kb-1 Mb 0/2;
     INS 50-299 bp 10.6%, 300-999 4.6%, unknown length 10.3%; DUP 4/42; BND 27.0% (183/678). Heterozygous small
     deletions are worse than homozygous ones (DEL 50-299: 15.1% against 6.4%). PASS but not confident: DEL 10-100 kb
     4/69 and 100 kb-1 Mb 2/11 in neither parent. The reverse (an event homozygous in a parent must reach the child)
     bounds false negatives: missing in the child, confident parental events, DEL 50-299 14.6%, 300-999 1.5%, 1-5 kb
     1.2%, 5-100 kb 0/113; INS 50-299 16.9%, 300-999 4.7%. Small events in repeats are mostly representation (the
     same repeat change written another way by the next run); systematic artefacts are inherited like real variants
     and a trio cannot see them.
  2. Truth from long-read assemblies (scripts/hgsvc3.py; tables/hgsvc3_summary.tsv, hgsvc3_precision_strata.tsv,
     hgsvc3_precision_small.tsv, hgsvc3_genotype.tsv). 63 people with both a DRAGEN 4.2.7 file and the HGSVC3 PAV
     callset (65 phased assemblies, version 1.0), autosomes, an event counted only where both haplotypes are
     assembled within 25 kb (else "not assessed"). An assembly writes a duplication as an insertion, so DUPs are
     matched to insertions inside their span (size within a factor of two): the weakest comparison here, a lower
     bound. Precision, confident: DEL 50-299 82.7%, 300-999 95.4%, 1-5 kb 97.3%, 5-10 kb 98.3%, 10-100 kb 96.8%
     (2,052), 100 kb-1 Mb 99.0% (98); INS 50-299 88.0%, 300-999 96.0%, unknown length 93.5%; DUP 66.6%. PASS, any
     support: DEL 10-100 kb 72.7%, 100 kb-1 Mb 44.3%, 1 Mb or more 0/14; DUP 10-100 kb 15.7%. PASS DEL of 10 kb or
     more by support: both callers 94-99% whatever the frequency; one caller and matched to a gnomAD site at 1% or
     more 74-76%; one caller and unmatched in both population sets 9.8% (depth only, 784 assessed) and 32.9%
     (breakpoints only, 231): a rare large event that only one caller reports is mostly wrong. depth_contradicts: DEL
     10-100 kb 49.9%, 100 kb or more 0/63. Segmental duplications at both ends did not separate true from false
     depth-only deletions (50% against 57%). Recall (any filter / PASS / confident): DEL 50-299 48.5/45.3/40.1%,
     300-999 67.0/65.1/64.7%, 1-5 kb 70.6/66.7/66.3%, 5-10 kb 79.8/73.5/73.0%, 10-100 kb 56.6/52.1/32.3%, 100 kb-1 Mb
     45.9/45.2/34.4%; INS 41.2/40.1/37.4% (1-5 kb 34.6%, 10-100 kb 10.9%). The confident rule trades recall of large
     deletions (52% to 32%) for precision (73% to 97%). Zygosity: of matched heterozygous truth deletions of 50-299
     bp, 21% are called homozygous (repeats with two different alleles); from 300 bp on 2% or fewer. Reference
     segments (tables/hgsvc3_ref_segments.tsv): of the true deletions of 10-100 kb, 1,146 of 6,176 (18.6%) lie half
     or more in PASS reference segments: outside segmental duplications 5.4% of heterozygous ones (106 events at 19
     of 492 sites) and 45% of homozygous ones (451 events at 11 of 92 sites: loci where nearly every person lacks a
     stretch that GRCh38 has and no population callset lists a deletion); inside segmental duplications 14% and 31%.
     Of 100 kb or more: 3 of 279.
  3. Agreement with the 1000 Genomes SV callset for the same 91 people (scripts/kg_agree.py;
     tables/kg_agree_summary.tsv): another pipeline (GATK-SV, svtools, Absinthe) on other short reads of the same
     cell lines; agreement, not truth. Confident DRAGEN events found there: DEL 50-299 31% (the callset holds few
     small deletions), 300-999 92%, 1-10 kb 91-92%, 10-100 kb 86%, 100 kb-1 Mb 54%; DUP 59-96%; INS 50-299 44%,
     300-999 68%, unknown length 51%. 1KG events found among DRAGEN's PASS events: DEL 50-299 82%, 300-999 73%, 1-5
     kb 80%, 5-10 kb 64%, 10-100 kb 53%, 100 kb-1 Mb 26%; INS 50-299 78%, 300 bp-10 kb 76-90%; DUP 50-299 64% (as
     DRAGEN's short tandem duplications), 1 kb or more 6-27%; INV 3-63% (as breakend pairs).
  4. Read-based answers (scripts/crosscheck.py; tables/crosscheck_people.tsv, crosscheck_summary.tsv): 1,126 people
     whose DRAGEN alignments earlier validations of `reads genedel` and `reads hba` ran on. CYP2A6, GSTM1, UGT2B17:
     the files' PASS events that the depth caller reports agree with the read-based copy number 819 times of 821
     (all 762 deletions, 57 of 59 duplications), and the depth caller's reference segments 485 of 485; the 21
     breakpoint-only deletions over CYP2A6 all disagree (the reads see two copies or more). These deletions lie between segmental duplications that hide their breakpoints, so they are
     depth-only and, by the single-caller rule, not confident: confident events leave 325, 79 and 157 people
     comparable, with no disagreement. Alpha-globin: the two-gene deletions (--SEA and --, about 20 kb) are seen by
     both callers in 23 of 23; the single-gene -a3.7 and -a4.2 in 1 of 315 (3.7 / 4.2 kb between near-identical
     boxes); the triplications in 0 of 66; one confident deletion in 376 people whose reads show four genes. GSTT1 is
     on an ALT contig: no comparison.
  5. Frequency matching (scripts/freq_match.py; tables/freq_match_rates.tsv, freq_classes.tsv,
     freq_rule_sensitivity.tsv, freq_chance.tsv; scripts/kg_agree.py: tables/kg_self_inclusion.tsv). Share of
     confident events of the 90 other people matched in gnomAD-SV / 1KG / either: DEL 50-299 64/35/70%, 300-999
     85/93/97%, 1-5 kb 87/93/95%, 5-10 kb 88/95/95%, 10-100 kb 90/87/92%, 100 kb-1 Mb 64/67/81%; DUP 68-100% either;
     INS 50-299 51/42/64%, 300-999 65/71/83%, unknown length 54/56/74%, 1-5 kb with a length 17% either. 18% of the
     small deletions match only by the "near" rule. A person carries about 3,200-3,350 confident events matched in
     neither set and 1,400-1,800 matched only to sites under 1%; of confident DEL/DUP of 10 kb or more, 3-5 unmatched
     and 4-9 rare per person. Chance: shifting the stand-in's PASS events 50 kb along the chromosome, events under 10
     kb still match a gnomAD site 2-9% of the time (DEL 5-10 kb 27%) and 1KG 0-4%, but a site at 1% or more only
     0-1.7%; DUPs of 10-100 kb 8% (gnomAD). Settings, gnomAD, the stand-in's PASS events: window 100 / 500 bp moves
     matches of DEL by -5 / +4 points, INS by -3 / +2; RO 0.8 by -3 (DEL) and -18 (DUP); length ratio 0.8 by -8 (DEL)
     and -6 (INS); admitting sites that failed gnomAD's own filters adds 9 (DEL) and 7 (INS) points. Self-inclusion:
     these people are in the 1KG callset (and probably in gnomAD-SV v4, whose genomes include the HGDP and 1000
     Genomes subset; not checked person by person); the matched 1KG site is carried by nobody else for 0.05-0.3% of
     matched events under 1 kb and 0.6-5% above, so their match rates are barely inflated, and for the 1% line not at
     all.
  6. Filter cascade (scripts/cascade.py; tables/cascade_events.parquet with every flag, cascade_people.tsv,
     cascade_summary.tsv): what an apparently healthy person carries, median (range) over 37 East Asians and 53
     others (the stand-in apart): carried 15,633 (14,847-18,899) and 17,176; PASS 13,932 and 15,337; confident 12,736
     and 14,026 (of 10 kb or more: 43 and 46); hitting coding sequence of a protein-coding gene 48 (32-63) and 52;
     and not common (no source at 1% or more) 28 and 29; in a gene with a dosage score of 3 (or over a ClinGen region
     of score 3, covering half of it) 0 (0-1) and 0 (0-2), 21 events in 20 of 91 people; and not common 4 events in 4
     people (three duplications under 0.13% in both sets, one breakend pair). Coding, not common, in a gene with an
     autosomal-dominant mode: 3 (1-15). The same without the confident step: 137 events in 74 people, 123 of them 1
     Mb or longer (up to whole chromosome arms, median 55-446 coding genes each), none confident. One deletion over a
     ClinGen 22q11.2 region lies in the immunoglobulin lambda locus (flag ig_tr_locus) and has an allele frequency of
     4% (271 of 3,186 people) in the 1KG callset: a somatic rearrangement of cell lines, so it counts as common.

Not validated: callers other than DRAGEN 4.2.7 (another caller's filters, genotypes and REFERENCE records may
differ); blood DNA (every genome here is a cell line, which adds somatic events, above all at the IG/TR loci); a real
carrier of a pathogenic SV (none was known in these people, so nothing measures how a disease-causing event looks
after these rules); chrX and chrY beyond the copy rules (truth was autosomal); inversions and translocations against
truth; the frame of partial-exon events (unknown by design); mosaic events. Cost (8 GB laptop, other jobs running):
one person 1.5 s and 0.9 GB with both population sets loaded; 91 people 133 s and 1.6 GB in one process;
`build_popfreq` 38 s and 1.1 GB (gnomAD-SV, 1.74 GB file) and 8 s (1KG, 1.81 GB file); disk 3.3 GB of downloads, 51
MB for `sv_popfreq`, 3 MB of cached exons, about 1.3 MB per person.
"""

from __future__ import annotations

import gzip
import json
import re
import shutil
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .. import db
from ..config import CHROMS, LAKE, SOURCES, TMP, expected_copies, sample_sex

METHOD = "genomemo sv"
METHOD_VERSION = "1"

T_SV = "sv"
T_GENES = "sv_genes"
T_REGIONS = "sv_regions"
T_REF = "cnv_ref_segments"
T_CLINGEN = "clingen_regions"
T_POP = "sv_popfreq"

# Joining one caller's event to the other's, in the same person.
MERGE_MIN_RO = 0.5
# The depth caller's size floor (DRAGEN CNV filters every event below it as `cnvLength`).
DEPTH_MIN_LEN = 10_000
DEPTH_CONTRADICTS_SHARE = 0.5
MIN_GQ = 20
# Matching an event to a population site.
FREQ_MIN_RO = 0.5
INS_WINDOW = 250
INS_MIN_LEN_RATIO = 0.5
POP_FILTERS = ("PASS", "MULTIALLELIC")

CHROM_RANK = {c: i for i, c in enumerate(CHROMS)}
SPAN_TYPES = ("DEL", "DUP", "INV")


# ----------------------------------------------------------------------------------------------
# Reading the sample's VCFs
# ----------------------------------------------------------------------------------------------


def _norm_chrom(c: str) -> str:
    if c.startswith("chr"):
        return c
    if c in ("MT", "M"):
        return "chrM"
    return "chr" + c


def _open_text(path: Path):
    with open(path, "rb") as f:
        magic = f.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


@dataclass
class VcfRecord:
    chrom: str
    pos: int
    id: str | None
    ref: str
    alts: list[str]
    qual: float | None
    filter: str
    info: dict[str, Any]
    fmt: dict[str, str]


def read_vcf(path: Path) -> tuple[dict[str, Any], list[VcfRecord]]:
    """A single-sample VCF as (header facts, records). Small files only: an SV or CNV VCF holds tens of
    thousands of records, not millions. FILTER '.' reads as PASS, as in `calls`."""
    header: dict[str, Any] = {"source": None, "sample": None, "info": set(), "format": set()}
    records: list[VcfRecord] = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                if line.startswith("##source="):
                    header["source"] = line.strip().split("=", 1)[1]
                elif line.startswith("##INFO=<ID="):
                    header["info"].add(line[11:].split(",", 1)[0])
                elif line.startswith("##FORMAT=<ID="):
                    header["format"].add(line[13:].split(",", 1)[0])
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                samples = cols[9:]
                if len(samples) != 1:
                    raise ValueError(f"{path.name}: expected a single-sample VCF, found samples {samples}")
                header["sample"] = samples[0]
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            info: dict[str, Any] = {}
            for part in f[7].split(";"):
                if not part or part == ".":
                    continue
                k, eq, v = part.partition("=")
                info[k] = v if eq else True
            fmt: dict[str, str] = {}
            if len(f) >= 10:
                fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            qual = None if f[5] in (".", "") else float(f[5])
            records.append(VcfRecord(
                chrom=_norm_chrom(f[0]), pos=int(f[1]), id=None if f[2] == "." else f[2], ref=f[3],
                alts=f[4].split(","), qual=qual, filter="PASS" if f[6] in (".", "") else f[6], info=info, fmt=fmt,
            ))  # fmt: skip
    return header, records


def _int(v: Any) -> int | None:
    if v is None or v is True or v in (".", ""):
        return None
    try:
        return int(str(v).split(",")[0])
    except ValueError:
        return None


def _pair(v: Any) -> tuple[int | None, int | None]:
    if v is None or v is True or v in (".", ""):
        return None, None
    parts = str(v).split(",")
    try:
        return int(parts[0]), int(parts[1]) if len(parts) > 1 else None
    except ValueError:
        return None, None


def _ci_width(v: Any) -> int | None:
    a, b = _pair(v)
    return None if a is None or b is None else b - a


def _alleles(gt: str | None) -> list[str]:
    return re.split(r"[/|]", gt) if gt else []


BND_RE = re.compile(r"^([A-Za-z]*)([\[\]])([^:\[\]]+):(\d+)([\[\]])([A-Za-z]*)$")


def parse_bnd(alt: str) -> tuple[str, int, str] | None:
    """(mate chromosome, mate position, join) of a breakend ALT. join is the VCF pattern: 't[p[', 't]p]', ']p]t'
    or '[p[t'."""
    m = BND_RE.match(alt)
    if not m:
        return None
    before, b1, chrom, pos, b2, after = m.groups()
    if b1 != b2 or bool(before) == bool(after):  # the sequence stands on exactly one side
        return None
    join = (f"t{b1}p{b1}" if before else f"{b1}p{b1}t")
    return _norm_chrom(chrom), int(pos), join


def bnd_kind(chrom: str, pos: int, mate_chrom: str, mate_pos: int, join: str) -> str:
    """What the adjacency would be on its own: inter_chromosomal, or deletion_like / duplication_like /
    inversion_like on one chromosome (VCF 4.2, section 5.4: t[p[ joins the sequence after t to the piece
    extending right of p)."""
    if mate_chrom != chrom:
        return "inter_chromosomal"
    if join in ("t]p]", "[p[t"):
        return "inversion_like"
    if join == "t[p[":
        return "deletion_like" if mate_pos > pos else "duplication_like"
    return "deletion_like" if mate_pos < pos else "duplication_like"  # ]p]t


def _svtype(rec: VcfRecord, alt: str) -> str | None:
    t = str(rec.info.get("SVTYPE") or "").upper()
    if alt.startswith("<"):
        a = alt.strip("<>").upper()
        for k in ("DEL", "DUP", "INS", "INV", "CNV"):
            if a.startswith(k):
                return "INS" if k == "INS" else k
        if t:
            return t
        return None
    if "[" in alt or "]" in alt:
        return "BND"
    if t in ("DEL", "DUP", "INS", "INV", "BND"):
        return t
    if len(rec.ref) > len(alt):
        return "DEL"
    if len(rec.ref) < len(alt):
        return "INS"
    return None


def _zygosity(alleles: list[str], allele: str, copies: int | None) -> tuple[str, list[str]]:
    """Zygosity of one ALT allele from GT and the expected copies. Returns (zygosity, flags)."""
    flags: list[str] = []
    n_this = sum(a == allele for a in alleles)
    other = [a for a in alleles if a != allele]
    if copies == 0:
        flags.append("on_absent_chromosome")
    if copies == 1:
        if len(alleles) == 2 and n_this == 1 and "0" in other:
            flags.append("het_on_one_copy")
            return "het", flags
        return "hemi", flags
    if len(alleles) == 1:
        return "hemi", flags
    if n_this >= 2:
        return "hom", flags
    if "0" in other:
        return "het", flags
    if "." in other or not other:
        return "unknown", flags
    return "het_alt", flags


def _cnv_zygosity(svtype: str, cn: int | None, copies: int | None) -> tuple[str, list[str]]:
    """Zygosity of a depth call from its copy number against the expected copies."""
    if cn is None or copies is None:
        return "unknown", []
    if copies == 0:
        return "unknown", ["on_absent_chromosome"]
    if svtype == "DEL":
        if cn >= copies:
            return "unknown", ["copy_number_not_lower"]
        if copies == 1:
            return "hemi", []
        return ("hom" if cn == 0 else "het" if cn == copies - 1 else "unknown"), []
    if svtype == "DUP":
        if cn <= copies:
            return "unknown", ["copy_number_not_higher"]
        if copies == 1:
            return "hemi", []
        # One extra copy sits on one chromosome; two or more extra may be on one chromosome or both.
        return ("het" if cn == copies + 1 else "unknown"), []
    return "unknown", []


def parse_sv_vcf(path: Path, sex: str | None) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Rows of `sv` (source 'sv') from a breakpoint caller's VCF (DRAGEN SV / Manta style).

    One row per ALT allele the sample carries. A breakend pair (two records naming each other in MATEID) is
    one adjacency and becomes one row: the record that comes first in karyotype order, with the mate's
    position and id. Records on contigs outside chr1-22, X, Y, M are counted and left out."""
    header, records = read_vcf(path)
    caller = header["source"] or "unknown"
    stats: dict[str, Any] = {"n_records": len(records), "n_off_contig": 0, "n_not_carried": 0,
                             "n_bnd_mates_folded": 0, "n_bnd_mate_disagrees": 0, "n_unparsed": 0}
    rows: list[dict[str, Any]] = []
    for idx, rec in enumerate(records):
        if rec.chrom not in CHROM_RANK:
            stats["n_off_contig"] += 1
            continue
        gt = rec.fmt.get("GT")
        alleles = _alleles(gt)
        for ai, alt in enumerate(rec.alts, start=1):
            allele = str(ai)
            if allele not in alleles:
                stats["n_not_carried"] += 1
                continue
            svtype = _svtype(rec, alt)
            if svtype is None:
                stats["n_unparsed"] += 1
                continue
            end = _int(rec.info.get("END"))
            svlen_vcf = _int(rec.info.get("SVLEN"))
            symbolic = alt.startswith("<")
            ins_len = ins_len_min = dup_len = None
            ins_kind = None
            mate = None
            start_pos = end_pos = rec.pos
            if svtype in SPAN_TYPES:
                start_pos = rec.pos + 1  # the first base is the padding base before the event
                if end is None:
                    end = rec.pos + len(rec.ref) - 1 if not symbolic else rec.pos + abs(svlen_vcf or 0)
                end_pos = end
                ins_len = _int(rec.info.get("SVINSLEN"))
            elif svtype == "INS":
                dup_len = _int(rec.info.get("DUPSVLEN"))
                if not symbolic:
                    ins_len = len(alt) - len(rec.ref)
                elif svlen_vcf is not None:
                    ins_len = abs(svlen_vcf)
                else:
                    ins_len = _int(rec.info.get("SVINSLEN"))
                if ins_len is None:
                    left, right = rec.info.get("LEFT_SVINSSEQ"), rec.info.get("RIGHT_SVINSSEQ")
                    known = sum(len(s) for s in (left, right) if isinstance(s, str))
                    ins_len_min = known or None
                ins_kind = ("tandem_duplication" if dup_len is not None
                            else "unknown_length" if ins_len is None else "sequence")
            elif svtype == "BND":
                mate = parse_bnd(alt)
                ins_len = _int(rec.info.get("SVINSLEN"))
            if svtype in SPAN_TYPES and end_pos < start_pos:
                stats["n_unparsed"] += 1
                continue
            copies = expected_copies(sex, rec.chrom, start_pos)
            zyg, flags = _zygosity(alleles, allele, copies)
            pr_ref, pr_alt = _pair(rec.fmt.get("PR"))
            sr_ref, sr_alt = _pair(rec.fmt.get("SR"))
            ft = rec.fmt.get("FT")
            sv_id = rec.id or f"{rec.chrom}:{rec.pos}:{svtype}:{idx}"
            if len(rec.alts) > 1:
                sv_id = f"{sv_id}:{ai}"
            row = {
                "sv_id": sv_id, "source": "sv", "caller": caller, "chrom": rec.chrom,
                "start_pos": start_pos, "end_pos": end_pos, "svtype": svtype,
                "svlen": (end_pos - start_pos + 1) if svtype in SPAN_TYPES else ins_len if svtype == "INS" else None,
                "ins_len": ins_len, "ins_len_min": ins_len_min, "ins_kind": ins_kind, "dup_len": dup_len,
                "gt": gt, "zygosity": zyg, "copies": copies, "copy_number": None, "copy_number_from": None,
                "copy_ratio": None, "bins": None, "qual": rec.qual, "filter": rec.filter,
                "sample_filter": None if ft in (None, ".") else ft, "gq": _int(rec.fmt.get("GQ")),
                "pr_ref": pr_ref, "pr_alt": pr_alt, "sr_ref": sr_ref, "sr_alt": sr_alt,
                "imprecise": bool(rec.info.get("IMPRECISE")),
                "cipos_width": _ci_width(rec.info.get("CIPOS")), "ciend_width": _ci_width(rec.info.get("CIEND")),
                "homlen": _int(rec.info.get("HOMLEN")),
                "mate_chrom": mate[0] if mate else None, "mate_pos": mate[1] if mate else None,
                "mate_id": rec.info.get("MATEID") if isinstance(rec.info.get("MATEID"), str) else None,
                "bnd_kind": bnd_kind(rec.chrom, rec.pos, mate[0], mate[1], mate[2]) if mate else None,
                "event": rec.info.get("EVENT") if isinstance(rec.info.get("EVENT"), str) else None,
                "flags": flags,
            }  # fmt: skip
            if svtype == "BND" and mate and mate[0] not in CHROM_RANK:
                row["flags"] = [*flags, "mate_off_primary_contigs"]
            rows.append(row)
    rows = _fold_mates(rows, stats)
    return rows, {"caller": caller, "vcf_sample": header["sample"], **stats}


def _fold_mates(rows: list[dict[str, Any]], stats: dict[str, Any]) -> list[dict[str, Any]]:
    by_id = {r["sv_id"]: r for r in rows if r["svtype"] == "BND"}
    drop: set[str] = set()
    for r in rows:
        if r["svtype"] != "BND" or r["sv_id"] in drop or not r["mate_id"]:
            continue
        mate = by_id.get(r["mate_id"])
        if mate is None or mate["sv_id"] in drop or mate is r:
            continue
        first, second = sorted((r, mate), key=lambda x: (CHROM_RANK[x["chrom"]], x["start_pos"], x["sv_id"]))
        if (first["filter"], first["gt"]) != (second["filter"], second["gt"]):
            stats["n_bnd_mate_disagrees"] += 1
        drop.add(second["sv_id"])
        stats["n_bnd_mates_folded"] += 1
    return [r for r in rows if r["sv_id"] not in drop]


def parse_cnv_vcf(path: Path, sex: str | None) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    """(rows of `sv` with source 'cnv', reference segments, stats) from a depth caller's VCF (DRAGEN CNV style).

    A record with ALT '.' is a reference segment: the caller measured the copy number there and found no
    change it reports. Its POS is the first base of the segment. A symbolic ALT (<DEL>, <DUP>, <CNV>) is an
    event whose POS is the padding base before it, as the VCF specification has it for symbolic alleles."""
    header, records = read_vcf(path)
    caller = header["source"] or "unknown"
    stats: dict[str, Any] = {"n_records": len(records), "n_off_contig": 0, "n_ref_segments": 0,
                             "n_unchanged_events": 0, "n_unparsed": 0}
    rows: list[dict[str, Any]] = []
    segs: list[dict[str, Any]] = []
    for idx, rec in enumerate(records):
        if rec.chrom not in CHROM_RANK:
            stats["n_off_contig"] += 1
            continue
        cn = _int(rec.fmt.get("CN"))
        sm = rec.fmt.get("SM")
        copy_ratio = float(sm) if sm not in (None, ".", "") else None
        bins = _int(rec.fmt.get("BC"))
        end = _int(rec.info.get("END"))
        alt = rec.alts[0] if rec.alts else "."
        if alt in (".", "<NON_REF>", "<*>"):
            start, stop = rec.pos, end if end is not None else rec.pos + len(rec.ref) - 1
            copies = expected_copies(sex, rec.chrom, start)
            segs.append({
                "chrom": rec.chrom, "start_pos": start, "end_pos": stop, "length": stop - start + 1,
                "copy_number": cn, "copies": copies, "copy_ratio": copy_ratio, "bins": bins, "qual": rec.qual,
                "filter": rec.filter, "cnv_id": rec.id, "caller": caller,
                "cn_matches_expected": None if cn is None or copies is None else cn == copies,
            })  # fmt: skip
            stats["n_ref_segments"] += 1
            continue
        start = rec.pos + 1
        stop = end if end is not None else start + abs(_int(rec.info.get("SVLEN")) or 0) - 1
        copies = expected_copies(sex, rec.chrom, start)
        svtype = _svtype(rec, alt)
        if svtype == "CNV":
            if cn is None or copies is None or cn == copies:
                stats["n_unchanged_events"] += 1
                svtype = None
            else:
                svtype = "DEL" if cn < copies else "DUP"
        if svtype not in ("DEL", "DUP") or stop < start:
            stats["n_unparsed"] += 1
            continue
        zyg, flags = _cnv_zygosity(svtype, cn, copies)
        pe_start, pe_end = _pair(rec.fmt.get("PE"))
        rows.append({
            "sv_id": rec.id or f"{rec.chrom}:{rec.pos}:{svtype}:{idx}", "source": "cnv", "caller": caller,
            "chrom": rec.chrom, "start_pos": start, "end_pos": stop, "svtype": svtype, "svlen": stop - start + 1,
            "ins_len": None, "ins_len_min": None, "ins_kind": None, "dup_len": None,
            "gt": rec.fmt.get("GT"), "zygosity": zyg, "copies": copies, "copy_number": cn,
            "copy_number_from": "cnv" if cn is not None else None, "copy_ratio": copy_ratio, "bins": bins,
            "qual": rec.qual, "filter": rec.filter, "sample_filter": None, "gq": None,
            "pr_ref": None, "pr_alt": None, "sr_ref": None, "sr_alt": None,
            "pe_start": pe_start, "pe_end": pe_end, "imprecise": True,
            "cipos_width": _ci_width(rec.info.get("CIPOS")), "ciend_width": _ci_width(rec.info.get("CIEND")),
            "homlen": None, "mate_chrom": None, "mate_pos": None, "mate_id": None, "bnd_kind": None,
            "event": None, "flags": flags,
        })  # fmt: skip
    return rows, segs, {"caller": caller, "vcf_sample": header["sample"], **stats}


# ----------------------------------------------------------------------------------------------
# One event reported by both callers; depth against the breakpoint caller
# ----------------------------------------------------------------------------------------------


def reciprocal_overlap(a0: int, a1: int, b0: int, b1: int) -> float:
    ov = min(a1, b1) - max(a0, b0) + 1
    if ov <= 0:
        return 0.0
    return ov / max(a1 - a0 + 1, b1 - b0 + 1)


def merge_callers(rows: list[dict[str, Any]]) -> dict[str, int]:
    """Pair each depth-caller event with the breakpoint-caller event of the same type that overlaps it most
    (reciprocal overlap >= MERGE_MIN_RO), one to one, greedily by overlap. Both rows stay; they name each other
    in `merged_with`, and `is_representative` marks the one row that stands for the event: the breakpoint
    caller's when it passed its filters (base-pair breakpoints), else the depth caller's when that passed,
    else the breakpoint caller's. The representative row also carries the depth caller's copy number
    (`copy_number_from` = 'cnv_match')."""
    cnv = [r for r in rows if r["source"] == "cnv"]
    sv = [r for r in rows if r["source"] == "sv" and r["svtype"] in ("DEL", "DUP")]
    by_chrom: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for r in sv:
        by_chrom.setdefault((r["chrom"], r["svtype"]), []).append(r)
    pairs = []
    for c in cnv:
        for s in by_chrom.get((c["chrom"], c["svtype"]), []):
            if s["start_pos"] > c["end_pos"] or s["end_pos"] < c["start_pos"]:
                continue
            ro = reciprocal_overlap(c["start_pos"], c["end_pos"], s["start_pos"], s["end_pos"])
            if ro >= MERGE_MIN_RO:
                pairs.append((ro, c["sv_id"], s["sv_id"], c, s))
    for r in rows:
        r.setdefault("merged_with", None)
        r.setdefault("merged_overlap", None)
        r.setdefault("also_called_by", [])
        r["is_representative"] = True
        r["support"] = "depth_only" if r["source"] == "cnv" else "breakpoints_only"
    used: set[int] = set()
    n = 0
    for ro, _cid, _sid, c, s in sorted(pairs, key=lambda p: (-p[0], p[1], p[2])):
        if id(c) in used or id(s) in used:
            continue
        used.update((id(c), id(s)))
        n += 1
        c["merged_with"], s["merged_with"] = s["sv_id"], c["sv_id"]
        c["merged_overlap"] = s["merged_overlap"] = round(ro, 3)
        c["also_called_by"], s["also_called_by"] = [s["caller"]], [c["caller"]]
        c["support"] = s["support"] = "both_callers"
        sv_pass = s["filter"] == "PASS" and s["sample_filter"] in (None, "PASS")
        rep, other = (s, c) if sv_pass or c["filter"] != "PASS" else (c, s)
        other["is_representative"] = False
        if rep is s:
            s["copy_number"], s["copy_number_from"] = c["copy_number"], "cnv_match"
            s["copy_ratio"], s["bins"] = c["copy_ratio"], c["bins"]
    return {"n_merged_pairs": n, "n_merge_candidates": len(pairs)}


def depth_reference_share(rows: list[dict[str, Any]], segs: list[dict[str, Any]]) -> None:
    """For a breakpoint-caller DEL or DUP at least DEPTH_MIN_LEN long, the share of it that the depth caller
    measured and found at the expected copy number (`depth_ref_share`). At or above DEPTH_CONTRADICTS_SHARE the
    row is flagged `depth_contradicts`. Shorter events, other types and depth-caller rows: NULL."""
    usable: dict[str, list[tuple[int, int]]] = {}
    for s in segs:
        if s["filter"] == "PASS" and s["cn_matches_expected"]:
            usable.setdefault(s["chrom"], []).append((s["start_pos"], s["end_pos"]))
    for v in usable.values():
        v.sort()
    for r in rows:
        r["depth_ref_share"] = None
        if r["source"] != "sv" or r["svtype"] not in ("DEL", "DUP") or (r["svlen"] or 0) < DEPTH_MIN_LEN:
            continue
        a, b = r["start_pos"], r["end_pos"]
        cov = sum(max(0, min(b, e) - max(a, s) + 1) for s, e in usable.get(r["chrom"], []) if s <= b and e >= a)
        r["depth_ref_share"] = round(cov / (b - a + 1), 3)
        if r["depth_ref_share"] >= DEPTH_CONTRADICTS_SHARE:
            r["flags"] = [*r["flags"], "depth_contradicts"]


def confidence(row: dict[str, Any], both_files: bool = True) -> list[str]:
    """Why a row is not confident; an empty list means confident. Rules in the module docstring.
    `both_files`: the breakpoint and the depth caller's files were both read."""
    why: list[str] = []
    if row["filter"] != "PASS":
        why.append(f"filter:{row['filter']}")
    if row["source"] == "sv":
        if row["sample_filter"] not in (None, "PASS"):
            why.append(f"sample_filter:{row['sample_filter']}")
        if row["gq"] is not None and row["gq"] < MIN_GQ:
            why.append("low_gq")
    else:
        if row["copies"] is None:
            why.append("copies_unknown")
        if row["zygosity"] == "unknown" and any(f.startswith("copy_number_not") for f in row["flags"]):
            why.append("copy_number_unchanged")
    if row["svtype"] in ("DEL", "DUP") and (row["svlen"] or 0) >= DEPTH_MIN_LEN and row["merged_with"] is None:
        why.append("single_caller" if both_files else "second_caller_not_read")
    for f in ("het_on_one_copy", "on_absent_chromosome", "depth_contradicts"):
        if f in row["flags"]:
            why.append(f)
    return why


# ----------------------------------------------------------------------------------------------
# Genes hit
# ----------------------------------------------------------------------------------------------

# Event geometry for the gene join: one interval per span, insertion point or breakend.
GEOMETRY_SQL = """
    SELECT sv_id, chrom, start_pos AS a, end_pos AS b, 'span' AS via, 0 AS breakend, svtype, ins_len
    FROM ev WHERE svtype IN ('DEL', 'DUP', 'INV')
    UNION ALL
    SELECT sv_id, chrom, start_pos, start_pos + 1, 'insertion', 0, svtype, ins_len FROM ev WHERE svtype = 'INS'
    UNION ALL
    SELECT sv_id, chrom, start_pos, start_pos, 'breakend', 1, svtype, ins_len FROM ev WHERE svtype = 'BND'
    UNION ALL
    SELECT sv_id, mate_chrom, mate_pos, mate_pos, 'breakend', 2, svtype, ins_len FROM ev
    WHERE svtype = 'BND' AND mate_chrom IS NOT NULL AND mate_pos IS NOT NULL
"""

GENE_HITS_SQL = """
WITH g AS (""" + GEOMETRY_SQL + """),
hit AS (
  SELECT g.*, t.gene_id, t.symbol, t.biotype, t.strand, t.transcript_id, t.tx_start, t.tx_end
  FROM g JOIN tx t ON t.chrom = g.chrom AND t.tx_start <= g.b AND t.tx_end >= g.a
),
exo AS (
  SELECT h.sv_id, h.via, h.breakend, h.gene_id,
         count(*) AS n_exons_hit,
         list(e.rank ORDER BY e.rank) AS exons_hit,
         count(*) FILTER (WHERE e.start_pos >= h.a AND e.end_pos <= h.b) AS n_exons_whole,
         bool_or(NOT (e.start_pos >= h.a AND e.end_pos <= h.b)) AS partial_exon
  FROM hit h JOIN ex e ON e.transcript_id = h.transcript_id AND e.start_pos <= h.b AND e.end_pos >= h.a
  GROUP BY ALL
),
cod AS (
  SELECT h.sv_id, h.via, h.breakend, h.gene_id,
         sum(least(h.b, c.end_pos) - greatest(h.a, c.start_pos) + 1) AS cds_bp_hit,
         count(*) AS n_cds_segments_hit,
         bool_or(h.a >= c.start_pos AND h.b <= c.end_pos) AS inside_one_cds_segment
  FROM hit h JOIN cd c ON c.transcript_id = h.transcript_id AND c.start_pos <= h.b AND c.end_pos >= h.a
  GROUP BY ALL
),
cdsum AS (
  SELECT transcript_id, sum(end_pos - start_pos + 1) AS cds_bp, min(start_pos) AS cds_lo, max(end_pos) AS cds_hi,
         count(*) AS n_coding_exons
  FROM cd GROUP BY 1
),
exsum AS (SELECT transcript_id, count(*) AS n_exons FROM ex GROUP BY 1),
shaped AS (
  SELECT h.*, coalesce(x.n_exons_hit, 0) AS n_exons_hit, x.exons_hit, coalesce(x.n_exons_whole, 0) AS n_exons_whole,
         coalesce(x.partial_exon, false) AS partial_exon,
         coalesce(c.cds_bp_hit, 0) AS cds_bp_hit, coalesce(c.n_cds_segments_hit, 0) AS coding_exons_hit,
         coalesce(c.inside_one_cds_segment, false) AS inside_one_cds_segment,
         s.cds_bp, s.cds_lo, s.cds_hi, s.n_coding_exons, es.n_exons
  FROM hit h
  LEFT JOIN exo x USING (sv_id, via, breakend, gene_id)
  LEFT JOIN cod c USING (sv_id, via, breakend, gene_id)
  LEFT JOIN cdsum s ON s.transcript_id = h.transcript_id
  LEFT JOIN exsum es ON es.transcript_id = h.transcript_id
)
SELECT sv_id, via, breakend, gene_id, symbol, biotype, strand, transcript_id,
  CASE WHEN via = 'span' AND a <= tx_start AND b >= tx_end THEN 'whole_gene'
       WHEN cds_bp_hit > 0 THEN 'coding'
       WHEN n_exons_hit > 0 AND cds_bp IS NOT NULL THEN 'utr'
       WHEN n_exons_hit > 0 THEN 'exonic'
       ELSE 'intronic' END AS hit,
  n_exons, n_coding_exons, n_exons_hit, exons_hit, n_exons_whole, coding_exons_hit,
  cds_bp, CASE WHEN via = 'span' THEN cds_bp_hit END AS cds_bp_hit,
  CASE WHEN via = 'span' AND cds_bp > 0 THEN round(cds_bp_hit / cds_bp, 4) END AS cds_share,
  CASE WHEN via = 'span' THEN (CASE WHEN a > tx_start AND a <= tx_end THEN 1 ELSE 0 END)
                           + (CASE WHEN b >= tx_start AND b < tx_end THEN 1 ELSE 0 END)
       ELSE 1 END AS breakpoints_in_transcript,
  list_filter([CASE WHEN cds_lo BETWEEN a AND b THEN (CASE WHEN strand = '-' THEN 'stop' ELSE 'start' END) END,
               CASE WHEN cds_hi BETWEEN a AND b THEN (CASE WHEN strand = '-' THEN 'start' ELSE 'stop' END) END],
              lambda x: x IS NOT NULL) AS cds_ends_hit,
  CASE
    WHEN via = 'insertion' AND cds_bp_hit > 0 THEN
      CASE WHEN ins_len IS NULL THEN 'unknown' WHEN ins_len % 3 = 0 THEN 'in_frame' ELSE 'frameshift' END
    WHEN via <> 'span' OR svtype NOT IN ('DEL', 'DUP') OR cds_bp_hit = 0 OR cds_bp_hit >= cds_bp THEN NULL
    WHEN cds_lo BETWEEN a AND b OR cds_hi BETWEEN a AND b THEN 'unknown'
    WHEN inside_one_cds_segment THEN CASE WHEN (b - a + 1) % 3 = 0 THEN 'in_frame' ELSE 'frameshift' END
    WHEN NOT partial_exon THEN CASE WHEN cds_bp_hit % 3 = 0 THEN 'in_frame' ELSE 'frameshift' END
    ELSE 'unknown' END AS frame
FROM shaped
"""


def gene_hits(con) -> list[dict[str, Any]]:
    """Event x gene rows from temp tables `ev` (sv rows), `tx` (gene_id, symbol, biotype, strand, chrom,
    transcript_id, tx_start, tx_end), `ex` (transcript_id, start_pos, end_pos, rank) and `cd` (transcript_id,
    start_pos, end_pos)."""
    cur = con.execute(GENE_HITS_SQL + " ORDER BY sv_id, symbol, breakend")
    cols = [d[0] for d in cur.description]
    return [dict(zip(cols, r)) for r in cur.fetchall()]


# ----------------------------------------------------------------------------------------------
# Population frequency
# ----------------------------------------------------------------------------------------------

FREQ_MATCH_SQL = """
WITH e AS (
  SELECT sv_id, chrom, start_pos, end_pos, svtype, coalesce(ins_len, dup_len) AS ins_len, dup_len FROM ev
  WHERE chrom <> 'chrM' AND svtype IN ('DEL', 'DUP', 'INS')
),
p AS (SELECT * FROM pop WHERE list_contains($filters, filter)),
spans AS (
  SELECT e.sv_id, p.source, p.site_id, p.svtype AS site_type, p.af, p.af_eas, p.an_eas, p.nhomalt,
         greatest(0, least(e.end_pos, p.end_pos) - greatest(e.start_pos, p.start_pos) + 1)::DOUBLE
           / greatest(e.end_pos - e.start_pos + 1, p.end_pos - p.start_pos + 1) AS overlap,
         abs(p.start_pos - e.start_pos)::INTEGER AS dist,
         least(e.end_pos - e.start_pos + 1, p.end_pos - p.start_pos + 1)::DOUBLE
           / greatest(e.end_pos - e.start_pos + 1, p.end_pos - p.start_pos + 1) AS len_ratio
  FROM e JOIN p ON p.chrom = e.chrom AND p.start_pos <= e.end_pos + $window AND p.end_pos >= e.start_pos - $window
  WHERE e.svtype IN ('DEL', 'DUP') AND (p.svtype = e.svtype OR p.svtype = 'CNV')
),
ins AS (
  SELECT e.sv_id, p.source, p.site_id, p.svtype AS site_type, p.af, p.af_eas, p.an_eas, p.nhomalt,
         NULL::DOUBLE AS overlap, abs(p.start_pos - e.start_pos)::INTEGER AS dist,
         CASE WHEN e.ins_len IS NULL OR p.svlen IS NULL THEN NULL
              ELSE least(e.ins_len, p.svlen)::DOUBLE / greatest(e.ins_len, p.svlen) END AS len_ratio
  FROM e JOIN p ON p.chrom = e.chrom AND p.start_pos BETWEEN e.start_pos - $window AND e.start_pos + $window
  WHERE e.svtype = 'INS' AND (p.svtype = 'INS' OR (p.svtype = 'DUP' AND e.dup_len IS NOT NULL))
),
m AS (
  SELECT * FROM spans WHERE overlap >= $min_ro OR (dist <= $window AND len_ratio >= $min_len_ratio)
  UNION ALL
  SELECT * FROM ins WHERE len_ratio IS NULL OR len_ratio >= $min_len_ratio
)
SELECT sv_id, source, count(*) AS n_matches, max(af) AS af_max,
       arg_max(site_id, rank_key) AS site_id, arg_max(site_type, rank_key) AS site_type,
       arg_max(overlap, rank_key) AS overlap, arg_max(dist, rank_key) AS dist,
       arg_max(len_ratio, rank_key) AS len_ratio,
       arg_max(af, rank_key) AS af, arg_max(af_eas, rank_key) AS af_eas, arg_max(an_eas, rank_key) AS an_eas,
       arg_max(nhomalt, rank_key) AS nhomalt
FROM (SELECT *, [coalesce(overlap, 0), -coalesce(dist, 0)::DOUBLE, coalesce(len_ratio, 0), coalesce(af, 0)] AS rank_key FROM m)
GROUP BY sv_id, source
"""


def match_frequencies(
    con, window: int = INS_WINDOW, min_ro: float = FREQ_MIN_RO, min_len_ratio: float = INS_MIN_LEN_RATIO,
    filters: tuple[str, ...] = POP_FILTERS,
) -> dict[tuple[str, str], dict[str, Any]]:
    """Best population site per (sv_id, source) from temp tables `ev` and `pop`. Rules in the docstring; the
    keyword arguments exist so the validation can measure other settings."""
    cur = con.execute(FREQ_MATCH_SQL, {"filters": list(filters), "window": window, "min_ro": min_ro,
                                       "min_len_ratio": min_len_ratio})
    cols = [d[0] for d in cur.description]
    out = {}
    for r in cur.fetchall():
        d = dict(zip(cols, r))
        out[(d["sv_id"], d["source"])] = d
    return out


POP_SOURCES = {"gnomad": "gnomad_sv_v4.1", "kg": "1kg_sv_freeze_v3"}
FREQ_COLS = ("match", "site_id", "overlap", "dist", "af", "af_eas", "an_eas", "nhomalt", "af_max", "n_matches")


def apply_frequencies(rows: list[dict[str, Any]], matches: dict[tuple[str, str], dict[str, Any]],
                      available: set[str]) -> None:
    """Write `<prefix>_match` and the matched site's numbers into each row. `match` is matched | no_match |
    not_assessed; no_match means no site met the rule, which is not the same as rare."""
    for r in rows:
        matchable = r["chrom"] != "chrM" and r["svtype"] in ("DEL", "DUP", "INS")
        for prefix, source in POP_SOURCES.items():
            m = matches.get((r["sv_id"], source))
            for c in FREQ_COLS:
                r[f"{prefix}_{c}"] = None
            if source not in available or not matchable:
                r[f"{prefix}_match"] = "not_assessed"
            elif m is None:
                r[f"{prefix}_match"] = "no_match"
            else:
                r[f"{prefix}_match"] = "matched"
                for c in FREQ_COLS[1:]:
                    r[f"{prefix}_{c}"] = m[c]


# ----------------------------------------------------------------------------------------------
# Schemas and writing
# ----------------------------------------------------------------------------------------------

SV_SCHEMA = [
    ("sv_id", "VARCHAR"), ("source", "VARCHAR"), ("caller", "VARCHAR"), ("chrom", "VARCHAR"),
    ("start_pos", "INTEGER"), ("end_pos", "INTEGER"), ("svtype", "VARCHAR"), ("svlen", "INTEGER"),
    ("ins_len", "INTEGER"), ("ins_len_min", "INTEGER"), ("ins_kind", "VARCHAR"), ("dup_len", "INTEGER"),
    ("gt", "VARCHAR"), ("zygosity", "VARCHAR"), ("copies", "INTEGER"), ("copy_number", "INTEGER"),
    ("copy_number_from", "VARCHAR"), ("copy_ratio", "DOUBLE"), ("bins", "INTEGER"), ("qual", "DOUBLE"),
    ("filter", "VARCHAR"), ("sample_filter", "VARCHAR"), ("gq", "INTEGER"), ("pr_ref", "INTEGER"),
    ("pr_alt", "INTEGER"), ("sr_ref", "INTEGER"), ("sr_alt", "INTEGER"), ("pe_start", "INTEGER"),
    ("pe_end", "INTEGER"), ("imprecise", "BOOLEAN"), ("cipos_width", "INTEGER"), ("ciend_width", "INTEGER"),
    ("homlen", "INTEGER"), ("mate_chrom", "VARCHAR"), ("mate_pos", "INTEGER"), ("mate_id", "VARCHAR"),
    ("bnd_kind", "VARCHAR"), ("event", "VARCHAR"), ("flags", "VARCHAR[]"), ("depth_ref_share", "DOUBLE"),
    ("segdup_share", "DOUBLE"), ("ends_in_segdup", "INTEGER"),
    ("merged_with", "VARCHAR"), ("merged_overlap", "DOUBLE"), ("also_called_by", "VARCHAR[]"), ("support", "VARCHAR"),
    ("is_representative", "BOOLEAN"), ("confident", "BOOLEAN"), ("not_confident", "VARCHAR[]"),
    *[(f"{p}_{c}", t) for p in POP_SOURCES for c, t in zip(FREQ_COLS, (
        "VARCHAR", "VARCHAR", "DOUBLE", "INTEGER", "DOUBLE", "DOUBLE", "INTEGER", "INTEGER", "DOUBLE", "INTEGER"))],
]  # fmt: skip

REF_SCHEMA = [
    ("chrom", "VARCHAR"), ("start_pos", "INTEGER"), ("end_pos", "INTEGER"), ("length", "INTEGER"),
    ("copy_number", "INTEGER"), ("copies", "INTEGER"), ("cn_matches_expected", "BOOLEAN"),
    ("copy_ratio", "DOUBLE"), ("bins", "INTEGER"), ("qual", "DOUBLE"), ("filter", "VARCHAR"),
    ("cnv_id", "VARCHAR"), ("caller", "VARCHAR"),
]  # fmt: skip

GENE_SCHEMA = [
    ("sv_id", "VARCHAR"), ("via", "VARCHAR"), ("breakend", "INTEGER"), ("gene_id", "VARCHAR"), ("symbol", "VARCHAR"),
    ("biotype", "VARCHAR"), ("strand", "VARCHAR"), ("transcript_id", "VARCHAR"), ("hit", "VARCHAR"),
    ("n_exons", "INTEGER"), ("n_coding_exons", "INTEGER"), ("n_exons_hit", "INTEGER"), ("exons_hit", "INTEGER[]"),
    ("n_exons_whole", "INTEGER"), ("coding_exons_hit", "INTEGER"), ("cds_bp", "INTEGER"), ("cds_bp_hit", "INTEGER"),
    ("cds_share", "DOUBLE"), ("breakpoints_in_transcript", "INTEGER"), ("cds_ends_hit", "VARCHAR[]"),
    ("frame", "VARCHAR"), ("hi_score", "INTEGER"), ("ts_score", "INTEGER"), ("loeuf", "DOUBLE"), ("pli", "DOUBLE"),
    ("moi_set", "VARCHAR[]"), ("in_acmg_sf", "BOOLEAN"), ("n_diseases", "INTEGER"),
]  # fmt: skip

REGION_SCHEMA = [
    ("sv_id", "VARCHAR"), ("via", "VARCHAR"), ("isca_id", "VARCHAR"), ("region_name", "VARCHAR"),
    ("region_start", "INTEGER"), ("region_end", "INTEGER"), ("overlap_bp", "INTEGER"), ("region_cover", "DOUBLE"),
    ("event_cover", "DOUBLE"), ("hi_score", "INTEGER"), ("ts_score", "INTEGER"),
]  # fmt: skip


def load_rows(con, name: str, rows: list[dict[str, Any]], schema: list[tuple[str, str]]) -> None:
    """Temp table `name` with exactly `schema`, filled from dicts (missing keys read as NULL)."""
    import pyarrow as pa

    cols = ", ".join(f'"{c}" {t}' for c, t in schema)
    con.execute(f'CREATE OR REPLACE TEMP TABLE "{name}" ({cols})')
    if not rows:
        return
    tbl = pa.table({c: [r.get(c) for r in rows] for c, _ in schema})
    con.register("_arrow", tbl)
    casts = ", ".join(f'CAST("{c}" AS {t})' for c, t in schema)
    con.execute(f'INSERT INTO "{name}" SELECT {casts} FROM _arrow')
    con.unregister("_arrow")


def _write(con, rows: list[dict[str, Any]], schema: list[tuple[str, str]], out: Path) -> int:
    out.parent.mkdir(parents=True, exist_ok=True)
    load_rows(con, "_w", rows, schema)
    con.execute(f"COPY _w TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return len(rows)


def _sample_dir(lake: Path, table: str, sample_id: str) -> Path:
    d = lake / table / f"sample={sample_id}"
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    return d


# ----------------------------------------------------------------------------------------------
# Reference inputs: genes, exons, ClinGen regions, population sites
# ----------------------------------------------------------------------------------------------


def _has(path: Path) -> bool:
    return path.exists() and (next(path.glob("*.parquet"), None) or next(path.glob("*/*.parquet"), None)) is not None


def _pq(path: Path) -> str:
    if next(path.glob("*/*.parquet"), None):
        return f"read_parquet('{path}/*/*.parquet', hive_partitioning=true, union_by_name=true)"
    return f"read_parquet('{path}/*.parquet')"


def canonical_exons(ref_lake: Path = LAKE) -> Path:
    """Exons of every gene's canonical transcript, from the GFF `genomemo ingest genes` writes, cached as
    data/lake/_sv/canonical_exons.parquet (rebuilt when the GFF is newer)."""
    from .genes import CANONICAL_GFF

    out = ref_lake / "_sv" / "canonical_exons.parquet"
    if out.exists() and (not CANONICAL_GFF.exists() or out.stat().st_mtime >= CANONICAL_GFF.stat().st_mtime):
        return out
    if not CANONICAL_GFF.exists():
        raise FileNotFoundError(f"{CANONICAL_GFF} is missing: run `genomemo ingest genes` first")
    out.parent.mkdir(parents=True, exist_ok=True)
    con = db.scratch()
    con.execute(
        f"""
        COPY (
          SELECT regexp_extract(attrs, 'Parent=transcript:([^;]+)', 1) AS transcript_id, chrom, start_pos, end_pos,
                 TRY_CAST(regexp_extract(attrs, 'rank=([0-9]+)', 1) AS INTEGER) AS rank
          FROM read_csv('{CANONICAL_GFF}', delim='\t', header=false, quote='', escape='', auto_detect=false,
            columns={{'chrom':'VARCHAR','src':'VARCHAR','type':'VARCHAR','start_pos':'INTEGER','end_pos':'INTEGER',
                     'score':'VARCHAR','strand':'VARCHAR','phase':'VARCHAR','attrs':'VARCHAR'}})
          WHERE type = 'exon'
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    con.close()
    return out


def load_gene_tables(con, ref_lake: Path = LAKE) -> bool:
    """Temp tables `tx`, `ex`, `cd` and `gann` for gene_hits. False when the gene tables are missing.

    Genes considered: protein-coding ones, and any other gene ClinGen scored for dosage or GenCC ties to a
    disease. Each through its canonical transcript (MANE Select where one exists)."""
    if not all(_has(ref_lake / t) for t in ("genes", "transcripts", "cds")):
        return False
    exons = canonical_exons(ref_lake)
    dosage = _has(ref_lake / "gene_dosage")
    moi = _has(ref_lake / "gene_moi")
    constraint = _has(ref_lake / "gene_constraint")
    keep = ["g.biotype = 'protein_coding'"]
    if dosage:
        keep.append(f"g.symbol IN (SELECT gene FROM {_pq(ref_lake / 'gene_dosage')})")
    if moi:
        keep.append(f"g.symbol IN (SELECT gene FROM {_pq(ref_lake / 'gene_moi')} WHERE len(moi_set) > 0)")
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE tx AS
        SELECT g.gene_id, g.symbol, g.biotype, g.strand, g.chrom, t.transcript_id,
               t.start_pos AS tx_start, t.end_pos AS tx_end
        FROM {_pq(ref_lake / 'genes')} g
        JOIN {_pq(ref_lake / 'transcripts')} t ON t.transcript_id = g.canonical_transcript
        WHERE {' OR '.join(keep)}
        """
    )
    con.execute(
        f"CREATE OR REPLACE TEMP TABLE ex AS SELECT transcript_id, start_pos, end_pos, rank FROM read_parquet('{exons}') "
        "WHERE transcript_id IN (SELECT transcript_id FROM tx)"
    )
    con.execute(
        f"CREATE OR REPLACE TEMP TABLE cd AS SELECT DISTINCT transcript_id, start_pos, end_pos "
        f"FROM {_pq(ref_lake / 'cds')} WHERE transcript_id IN (SELECT transcript_id FROM tx)"
    )
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE gann AS
        SELECT t.gene_id,
               {'d.hi_score, d.ts_score' if dosage else 'NULL::INTEGER AS hi_score, NULL::INTEGER AS ts_score'},
               {'c.loeuf, c.pli' if constraint else 'NULL::DOUBLE AS loeuf, NULL::DOUBLE AS pli'},
               {'m.moi_set, m.in_acmg_sf, m.n_diseases' if moi else
                'NULL::VARCHAR[] AS moi_set, NULL::BOOLEAN AS in_acmg_sf, NULL::INTEGER AS n_diseases'}
        FROM tx t
        {f"LEFT JOIN (SELECT gene, any_value(hi_score) AS hi_score, any_value(ts_score) AS ts_score FROM {_pq(ref_lake / 'gene_dosage')} GROUP BY gene) d ON d.gene = t.symbol" if dosage else ''}
        {f"LEFT JOIN (SELECT gene_id, any_value(loeuf) AS loeuf, any_value(pli) AS pli FROM {_pq(ref_lake / 'gene_constraint')} GROUP BY gene_id) c ON c.gene_id = t.gene_id" if constraint else ''}
        {f"LEFT JOIN {_pq(ref_lake / 'gene_moi')} m ON m.gene = t.symbol" if moi else ''}
        """
    )  # fmt: skip
    return True


def _parse_location(loc: str) -> tuple[str, int, int] | None:
    m = re.match(r"^\s*(chr[0-9XYM]+):\s*([\d,]+)\s*-\s*([\d,]+)\s*$", loc or "")
    if not m:
        return None
    return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))


def _pmids(f: dict[str, str], cols: list[str], prefix: str) -> list[str]:
    return [f[k] for k in cols if k.startswith(prefix) and f.get(k)]


def clingen_regions_rows(path: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Rows of `clingen_regions` from ClinGen's region curation list (GRCh38 TSV, as published)."""
    rows, n_bad, version = [], 0, None
    cols: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#ISCA ID"):
            cols = line[1:].split("\t")
            continue
        if line.startswith("#"):
            if re.match(r"^#\d{2} \w{3},\d{4}", line):
                version = line[1:].strip()
            continue
        if not line.strip() or not cols:
            continue
        f = dict(zip(cols, line.split("\t")))
        loc = _parse_location(f.get("Genomic Location", ""))
        if loc is None or loc[0] not in CHROM_RANK:
            n_bad += 1
            continue

        rows.append({
            "isca_id": f.get("ISCA ID"), "region_name": f.get("ISCA Region Name"), "cytoband": f.get("cytoBand") or None,
            "chrom": loc[0], "start_pos": loc[1], "end_pos": loc[2],
            "hi_score": _int(f.get("Haploinsufficiency Score")), "hi_description": f.get("Haploinsufficiency Description"),
            "ts_score": _int(f.get("Triplosensitivity Score")), "ts_description": f.get("Triplosensitivity Description"),
            "hi_pmids": _pmids(f, cols, "Haploinsufficiency PMID"), "ts_pmids": _pmids(f, cols, "Triplosensitivity PMID"),
            "hi_disease_id": f.get("Haploinsufficiency Disease ID") or None,
            "ts_disease_id": f.get("Triplosensitivity Disease ID") or None,
            "date_last_evaluated": f.get("Date Last Evaluated") or None,
        })  # fmt: skip
    return rows, {"n_regions": len(rows), "n_without_grch38_location": n_bad, "list_date": version}


CLINGEN_SCHEMA = [
    ("isca_id", "VARCHAR"), ("region_name", "VARCHAR"), ("cytoband", "VARCHAR"), ("chrom", "VARCHAR"),
    ("start_pos", "INTEGER"), ("end_pos", "INTEGER"), ("hi_score", "INTEGER"), ("hi_description", "VARCHAR"),
    ("ts_score", "INTEGER"), ("ts_description", "VARCHAR"), ("hi_pmids", "VARCHAR[]"), ("ts_pmids", "VARCHAR[]"),
    ("hi_disease_id", "VARCHAR"), ("ts_disease_id", "VARCHAR"), ("date_last_evaluated", "VARCHAR"),
]  # fmt: skip

CLINGEN_FILE = "ClinGen_region_curation_list_GRCh38.tsv"
GNOMAD_SV_FILE = "gnomad.v4.1.sv.sites.vcf.gz"
KG_SV_FILE = "1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz"


def _newest(name: str, filename: str) -> Path | None:
    found = sorted((SOURCES / name).glob(f"*/{filename}"))
    return found[-1] if found else None


def build_clingen_regions(path: Path | None = None) -> dict[str, Any]:
    """Write the sample-independent table `clingen_regions` from the downloaded list."""
    path = path or _newest("clingen_regions", CLINGEN_FILE)
    if path is None or not path.exists():
        raise FileNotFoundError("ClinGen region list not found: run `genomemo fetch clingen_regions`")
    rows, stats = clingen_regions_rows(path)
    out_dir = LAKE / T_CLINGEN
    if out_dir.exists():
        shutil.rmtree(out_dir)
    con = db.scratch()
    _write(con, sorted(rows, key=lambda r: (CHROM_RANK[r["chrom"]], r["start_pos"])), CLINGEN_SCHEMA,
           out_dir / f"{T_CLINGEN}.parquet")  # fmt: skip
    con.close()
    db.record_source(T_CLINGEN, "reference", version=stats["list_date"] or path.parent.name, source=path,
                     url="https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv",
                     n_rows=len(rows), details=stats)  # fmt: skip
    return stats


# What each population VCF calls its fields. AF_eas etc. per source; a missing tag reads as NULL.
POP_FIELDS = {
    "gnomad_sv_v4.1": {"af": "AF", "an": "AN", "af_eas": "AF_eas", "an_eas": "AN_eas", "nhomalt": "N_HOMALT",
                       "nhomalt_eas": "N_HOMALT_eas", "cn_nonref_freq": "CN_NONREF_FREQ"},
    # This callset names the East Asian superpopulation ASN (and South Asian SAN): checked against the 1000 Genomes
    # panel by AN (twice the number of East Asian people genotyped) when it was built.
    "1kg_sv_freeze_v3": {"af": "AF", "an": "AN", "af_eas": "ASN_AF", "an_eas": "ASN_AN", "nhomalt": "N_HOMALT",
                         "nhomalt_eas": "ASN_N_HOMALT", "cn_nonref_freq": "CN_NONREF_FREQ"},
}  # fmt: skip


POP_DOWNLOADS = {  # source -> (fetch catalogue name, file, version label, URL of the published file)
    "gnomad_sv_v4.1": ("gnomad_sv", GNOMAD_SV_FILE, "gnomAD-SV v4.1 sites",
                       "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/" + GNOMAD_SV_FILE),
    "1kg_sv_freeze_v3": ("1kg_sv", KG_SV_FILE, "1000 Genomes high-coverage SV callset, freeze V3 (3,202 genomes)",
                         "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
                         "20210124.SV_Illumina_Integration/" + KG_SV_FILE),
}  # fmt: skip


def build_popfreq(source: str, vcf: Path | None = None) -> dict[str, Any]:
    """Write one source's partition of `sv_popfreq` (lake/sv_popfreq/source=<source>/) by streaming the sites
    VCF through `bcftools query` into DuckDB. Every site is kept with its FILTER; matching uses PASS and
    MULTIALLELIC sites only (POP_FILTERS). Coordinates as in `sv`: start_pos = POS + 1 for spans, the anchor base
    for an insertion."""
    from ..vcftools import header_tags, require, run_pipeline, vcf_header

    require("bcftools")
    name, filename, label, url = POP_DOWNLOADS[source]
    vcf = vcf or _newest(name, filename)
    if vcf is None or not Path(vcf).exists():
        raise FileNotFoundError(f"{filename} not found: run `genomemo fetch {name}`")
    vcf = Path(vcf).resolve()
    header = vcf_header(vcf)
    info = header_tags(header, "INFO")
    fields = POP_FIELDS[source]
    names = ["SVTYPE", "SVLEN", "END", "CHR2", *fields.values()]
    fmt = "%CHROM\\t%POS\\t%ID\\t%ALT\\t%FILTER\\t" + "\\t".join(
        f"%INFO/{t}" if t in info else "." for t in names) + "\\n"  # fmt: skip
    TMP.mkdir(parents=True, exist_ok=True)
    tsv = TMP / f"sv_popfreq.{source}.tsv"
    log = TMP / f"sv_popfreq.{source}.log"
    t0 = time.time()
    run_pipeline([["bcftools", "query", "-f", fmt, str(vcf)]], tsv, log)
    out_dir = LAKE / T_POP / f"source={source}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / "sv_popfreq.parquet"
    keys = ["chrom", "pos", "site_id", "alt", "filter", "svtype_raw", "svlen_raw", "end_raw", "chr2", *fields]
    types = ["VARCHAR", "BIGINT", "VARCHAR", "VARCHAR", "VARCHAR", "VARCHAR", "VARCHAR", "BIGINT", "VARCHAR",
             "VARCHAR", "VARCHAR", "VARCHAR", "VARCHAR", "VARCHAR", "VARCHAR", "VARCHAR"]  # fmt: skip
    columns = ", ".join(f"'{k}':'{t}'" for k, t in zip(keys, types))
    chroms = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"
    con = db.scratch()

    def num(col: str, cast: str = "DOUBLE") -> str:
        # Number=A fields hold one value per ALT; these files are split, so the first is the one.
        return f"TRY_CAST(split_part({col}, ',', 1) AS {cast})"

    con.execute(
        f"""
        COPY (
          WITH raw AS (
            SELECT *, CASE WHEN starts_with(chrom, 'chr') THEN chrom ELSE 'chr' || chrom END AS c,
                   upper(coalesce(svtype_raw, regexp_extract(alt, '^<([A-Za-z]+)', 1))) AS t
            FROM read_csv('{tsv}', delim='\t', header=false, quote='', escape='', nullstr='.', auto_detect=false,
                          columns={{{columns}}})
          )
          SELECT c AS chrom,
                 CASE WHEN t IN ('INS', 'BND', 'CTX') THEN pos ELSE pos + 1 END::INTEGER AS start_pos,
                 CASE WHEN t IN ('INS', 'BND', 'CTX') OR end_raw IS NULL OR end_raw < pos + 1 THEN pos
                      ELSE end_raw END::INTEGER AS end_pos,
                 CASE WHEN t LIKE 'INS%' THEN 'INS' ELSE t END AS svtype, alt AS site_alt,
                 abs({num('svlen_raw', 'BIGINT')})::INTEGER AS svlen, coalesce(filter, 'PASS') AS filter, site_id,
                 coalesce({num('af')}, {num('cn_nonref_freq')}) AS af, {num('an', 'INTEGER')} AS an,
                 {num('af_eas')} AS af_eas, {num('an_eas', 'INTEGER')} AS an_eas,
                 {num('nhomalt', 'INTEGER')} AS nhomalt, {num('nhomalt_eas', 'INTEGER')} AS nhomalt_eas,
                 {num('cn_nonref_freq')} AS cn_nonref_freq, chr2
          FROM raw WHERE list_contains({chroms}, c)
          ORDER BY list_position({chroms}, chrom), start_pos
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 200000)
        """
    )
    stats = dict(zip(
        ["n_sites", "n_pass", "n_del", "n_dup", "n_ins", "n_cnv", "n_with_eas_af"],
        con.execute(f"""SELECT count(*), count(*) FILTER (WHERE filter = 'PASS'), count(*) FILTER (WHERE svtype = 'DEL'),
                           count(*) FILTER (WHERE svtype = 'DUP'), count(*) FILTER (WHERE svtype = 'INS'),
                           count(*) FILTER (WHERE svtype = 'CNV'), count(*) FILTER (WHERE af_eas IS NOT NULL)
                    FROM read_parquet('{out}')""").fetchone()))  # fmt: skip
    con.close()
    tsv.unlink(missing_ok=True)
    stats["seconds"] = round(time.time() - t0, 1)
    stats["fields"] = {k: v for k, v in fields.items() if v in info}
    db.record_source(f"{T_POP}_{source}", "reference", version=label, source=vcf, url=url, n_rows=stats["n_sites"],
                     details=stats)  # fmt: skip
    return stats


def ig_tr_flag(con, rows: list[dict[str, Any]], ref_lake: Path) -> None:
    """Flag `ig_tr_locus` on rows that touch an immunoglobulin or T-cell receptor gene (Ensembl biotypes IG_* and
    TR_*): there B and T cells rearrange their own DNA, and DNA from a cell line or a clonal cell population shows
    those somatic deletions as if inherited (seen in the trio: the depth caller's events in the IGH cluster are in
    neither parent)."""
    if not _has(ref_lake / "genes"):
        return
    loci: dict[str, list[tuple[int, int]]] = {}
    for c, a, b in con.execute(
        f"SELECT chrom, start_pos, end_pos FROM {_pq(ref_lake / 'genes')} "
        "WHERE regexp_matches(biotype, '^(IG|TR)_')"
    ).fetchall():
        loci.setdefault(c, []).append((a, b))
    for r in rows:
        a, b = r["start_pos"], r["end_pos"]
        hit = any(s <= b and e >= a for s, e in loci.get(r["chrom"], []))
        if not hit and r["mate_chrom"]:
            hit = any(s <= r["mate_pos"] <= e for s, e in loci.get(r["mate_chrom"], []))
        if hit:
            r["flags"] = [*r["flags"], "ig_tr_locus"]


SEGDUP_END_SLACK = 2_000


def segdup_overlap(con, rows: list[dict[str, Any]], ref_lake: Path) -> bool:
    """`segdup_share`: the share of a DEL / DUP / INV span that lies in segmental duplications (lake table
    hard_to_map, kind segdup: GIAB's merged UCSC genomicSuperDups); NULL for other types. `ends_in_segdup`: how many
    of the event's ends lie in one or within SEGDUP_END_SLACK of one (a span's two ends, a breakend and its mate, an
    insertion point), so 0-2 (an insertion 0-1). The slack covers the depth caller's ends, which stop at bins it
    can measure, often just outside the duplicated stretch. NULL in both when the table is missing (returns False)."""
    for r in rows:
        r["segdup_share"] = r["ends_in_segdup"] = None
    path = ref_lake / "hard_to_map"
    if not _has(path) or not rows:
        return False
    con.execute(f"CREATE OR REPLACE TEMP TABLE sd AS SELECT chrom, start_pos, end_pos FROM {_pq(path)} "
                "WHERE kind = 'segdup'")
    load_rows(con, "geo", rows, [("sv_id", "VARCHAR"), ("chrom", "VARCHAR"), ("start_pos", "INTEGER"),
                                 ("end_pos", "INTEGER"), ("svtype", "VARCHAR"), ("mate_chrom", "VARCHAR"),
                                 ("mate_pos", "INTEGER")])  # fmt: skip
    got = con.execute(
        f"""
        WITH sp AS (
          SELECT g.sv_id, round(sum(least(g.end_pos, s.end_pos) - greatest(g.start_pos, s.start_pos) + 1)
                                / any_value(g.end_pos - g.start_pos + 1), 4) AS share
          FROM geo g JOIN sd s ON s.chrom = g.chrom AND s.start_pos <= g.end_pos AND s.end_pos >= g.start_pos
          WHERE g.svtype IN ('DEL', 'DUP', 'INV') GROUP BY g.sv_id),
        pts AS (
          SELECT sv_id, 1 AS k, chrom, start_pos AS p FROM geo
          UNION ALL SELECT sv_id, 2, chrom, end_pos FROM geo WHERE svtype IN ('DEL', 'DUP', 'INV')
          UNION ALL SELECT sv_id, 2, mate_chrom, mate_pos FROM geo WHERE svtype = 'BND' AND mate_pos IS NOT NULL),
        hit AS (
          SELECT DISTINCT pts.sv_id, pts.k FROM pts JOIN sd ON sd.chrom = pts.chrom
            AND sd.start_pos - {SEGDUP_END_SLACK} <= pts.p AND sd.end_pos + {SEGDUP_END_SLACK} >= pts.p),
        n AS (SELECT sv_id, count(*) AS ends FROM hit GROUP BY sv_id)
        SELECT g.sv_id, CASE WHEN g.svtype IN ('DEL', 'DUP', 'INV') THEN coalesce(sp.share, 0) END,
               coalesce(n.ends, 0)
        FROM geo g LEFT JOIN sp ON sp.sv_id = g.sv_id LEFT JOIN n ON n.sv_id = g.sv_id
        """
    ).fetchall()
    by_id = {r[0]: r[1:] for r in got}
    for r in rows:
        r["segdup_share"], r["ends_in_segdup"] = by_id.get(r["sv_id"], (None, None))
    return True


# ----------------------------------------------------------------------------------------------
# Cross-check against what the project reads from the reads
# ----------------------------------------------------------------------------------------------

CROSS_CHECK_GENES = ("CYP2A6", "GSTM1", "UGT2B17", "CYP2D6", "HBA1", "HBA2", "SMN1", "SMN2")


def _passes(r: dict[str, Any]) -> bool:
    return r["filter"] == "PASS" and r["sample_filter"] in (None, "PASS")


def _usable(r: dict[str, Any], tier: str) -> bool:
    if not r.get("is_representative", True):
        return False
    return bool(r.get("confident")) if tier == "confident" else _passes(r)


def files_copies(rows: list[dict[str, Any]], segs: list[dict[str, Any]], chrom: str, start: int, end: int,
                 copies: int | None, tier: str = "confident") -> tuple[int | None, str, list[str]]:
    """What the two files say about the copies of [start, end]: (copies, basis, sv_ids). basis: deletion |
    duplication | reference_segment (the depth caller found no change of its size class there: says nothing about
    a deletion shorter than DEPTH_MIN_LEN) | gain_copies_unknown | not_assessed. Only representative events of the
    tier (confident, or pass: passed the caller's filters) that cover at least half of the stretch count."""
    length = end - start + 1
    cand = [r for r in rows if _usable(r, tier) and r["svtype"] in ("DEL", "DUP")
            and r["chrom"] == chrom and min(r["end_pos"], end) - max(r["start_pos"], start) + 1 >= 0.5 * length]
    dels = [r for r in cand if r["svtype"] == "DEL"]
    dups = [r for r in cand if r["svtype"] == "DUP"]
    if dels and copies is not None:
        with_cn = [r for r in dels if r["copy_number"] is not None]
        if with_cn:
            return min(r["copy_number"] for r in with_cn), "deletion", [r["sv_id"] for r in dels]
        loss = sum(2 if r["zygosity"] == "hom" else 1 if r["zygosity"] in ("het", "hemi") else 0 for r in dels)
        return max(0, copies - loss), "deletion", [r["sv_id"] for r in dels]
    if dups:
        with_cn = [r for r in dups if r["copy_number"] is not None]
        if with_cn:
            return max(r["copy_number"] for r in with_cn), "duplication", [r["sv_id"] for r in dups]
        return None, "gain_copies_unknown", [r["sv_id"] for r in dups]
    mid = (start + end) // 2
    for sg in segs:
        if sg["chrom"] == chrom and sg["start_pos"] <= mid <= sg["end_pos"] and sg["filter"] == "PASS":
            return sg["copy_number"], "reference_segment", []
    return None, "not_assessed", []


def _direction(status: str | None, reads: int | None, files: int | None) -> str:
    if status not in ("called", "low_confidence") or reads is None or files is None:
        return "not_comparable"
    return "agree" if files == reads else "files_lower" if files < reads else "files_higher"


def cross_check(rows: list[dict[str, Any]], segs: list[dict[str, Any]], loci: dict[str, tuple[str, int, int]],
                readouts: dict[str, Any], sex: str | None = None) -> list[dict[str, Any]]:
    """Compare the files with the read-based answers the project already has for the same person. Nothing is merged:
    each row says what each side says, for confident events (`files_*`) and for every event that passed the callers'
    filters (`pass_*`), and how they compare: agree | files_lower | files_higher (copy numbers) | files_missed |
    files_extra (alpha-globin deletions) | not_comparable | reported_only.

    readouts: gene_copies [(gene, status, copies)], hba (status, alpha_genes), cyp2d6 (status, copy_number),
    smn (status, smn1_copies, smn2_copies); any may be missing."""
    out: list[dict[str, Any]] = []
    by_id = {r["sv_id"]: r for r in rows}

    def support(ids: list[str]) -> list[str]:
        return sorted({by_id[i].get("support") or "" for i in ids if i in by_id})

    def files(gene: str, tier: str) -> dict[str, Any]:
        c, a, b = loci[gene]
        fc, basis, ids = files_copies(rows, segs, c, a, b, expected_copies(sex, c, a), tier)
        p = "files" if tier == "confident" else "pass"
        return {f"{p}_copies": fc, f"{p}_basis": basis, f"{p}_events": ids, f"{p}_support": support(ids)}

    for gene, status, copies in readouts.get("gene_copies") or []:
        row = {"check": "gene_copies", "gene": gene, "reads_status": status, "reads_value": copies}
        if gene not in loci:
            out.append({**row, "agreement": "not_comparable", "pass_agreement": "not_comparable",
                        "why": "gene not on the primary assembly"})
            continue
        row |= files(gene, "confident") | files(gene, "pass")
        row["agreement"] = _direction(status, copies, row["files_copies"])
        row["pass_agreement"] = _direction(status, copies, row["pass_copies"])
        out.append(row)
    hba = readouts.get("hba")
    if hba and "HBA1" in loci and "HBA2" in loci:
        status, alpha = hba
        c = loci["HBA2"][0]
        a, b = min(loci["HBA1"][1], loci["HBA2"][1]), max(loci["HBA1"][2], loci["HBA2"][2])
        reads_del = None if status not in ("called", "low_confidence") or alpha is None else alpha < 4
        row = {"check": "hba", "gene": "HBA1/HBA2", "reads_status": status, "reads_value": alpha}
        for tier, p in (("confident", "files"), ("pass", "pass")):
            hit = [r for r in rows if _usable(r, tier) and r["chrom"] == c and r["start_pos"] <= b and r["end_pos"] >= a]
            dels = [r["sv_id"] for r in hit if r["svtype"] == "DEL"]
            dups = [r["sv_id"] for r in hit if r["svtype"] == "DUP"]
            row |= {f"{p}_deletion": bool(dels), f"{p}_duplication": bool(dups), f"{p}_events": dels + dups,
                    f"{p}_support": support(dels + dups),
                    f"{'agreement' if p == 'files' else 'pass_agreement'}":
                        "not_comparable" if reads_del is None else "agree" if reads_del == bool(dels)
                        else "files_missed" if reads_del else "files_extra"}  # fmt: skip
        out.append(row)
    cyp = readouts.get("cyp2d6")
    if cyp and "CYP2D6" in loci:
        status, cn = cyp
        row = {"check": "cyp2d6", "gene": "CYP2D6", "reads_status": status, "reads_value": cn}
        row |= files("CYP2D6", "confident") | files("CYP2D6", "pass")
        # A reference segment says nothing here: the gene is 4.4 kb, under the depth caller's size class.
        for p, k in (("files", "agreement"), ("pass", "pass_agreement")):
            row[k] = ("not_comparable" if status != "called" or row[f"{p}_basis"] == "reference_segment"
                      else _direction(status, cn, row[f"{p}_copies"]))
        out.append(row)
    smn = readouts.get("smn")
    if smn and "SMN1" in loci and "SMN2" in loci:
        status, s1, s2 = smn
        f1, f2 = files("SMN1", "pass"), files("SMN2", "pass")
        out.append({"check": "smn", "gene": "SMN1/SMN2", "reads_status": status, "reads_value": [s1, s2],
                    "pass_copies": [f1["pass_copies"], f2["pass_copies"]],
                    "pass_basis": [f1["pass_basis"], f2["pass_basis"]],
                    "pass_events": f1["pass_events"] + f2["pass_events"], "agreement": "reported_only",
                    "pass_agreement": "reported_only",
                    "why": "SMN1 and SMN2 are near-identical: depth over one is not that gene's copy number"})
    return out


def _readouts(ref_lake: Path, sample_id: str) -> tuple[dict[str, tuple[str, int, int]], dict[str, Any]]:
    import duckdb

    con = duckdb.connect()
    loci: dict[str, tuple[str, int, int]] = {}
    if _has(ref_lake / "genes") and _has(ref_lake / "transcripts"):
        # The canonical transcript, not the gene: a gene's span can include long readthrough transcripts.
        genes = ", ".join(f"'{g}'" for g in CROSS_CHECK_GENES)
        for sym, c, a, b in con.execute(
            f"SELECT g.symbol, t.chrom, t.start_pos, t.end_pos FROM {_pq(ref_lake / 'genes')} g "
            f"JOIN {_pq(ref_lake / 'transcripts')} t ON t.transcript_id = g.canonical_transcript "
            f"WHERE g.symbol IN ({genes})"
        ).fetchall():
            loci[sym] = (c, a, b)
    out: dict[str, Any] = {}

    def q(table: str, cols: str) -> list[tuple]:
        d = ref_lake / table / f"sample={sample_id}"
        if not d.exists() or not next(d.glob("*.parquet"), None):
            return []
        return con.execute(f"SELECT {cols} FROM read_parquet('{d}/*.parquet')").fetchall()

    out["gene_copies"] = q("gene_copies", "gene, status, copies")
    for table, cols in (("hba", "status, alpha_genes"), ("cyp2d6", "status, copy_number"),
                        ("smn", "status, smn1_copies, smn2_copies")):
        got = q(table, cols)
        out[table] = got[0] if got else None
    con.close()
    return loci, out


# ----------------------------------------------------------------------------------------------
# One sample
# ----------------------------------------------------------------------------------------------


def build_sv(
    sample_id: str,
    sv_vcf: Path | None = None,
    cnv_vcf: Path | None = None,
    sex: str | None = None,
    out_lake: Path | None = None,
    ref_lake: Path | None = None,
    record: bool = True,
) -> dict[str, Any]:
    """Read one sample's SV and/or CNV VCF into `sv`, `cnv_ref_segments`, `sv_genes` and `sv_regions`.

    `sex` defaults to the registered one. `out_lake` (default: the lake) is where the per-sample tables go;
    `ref_lake` (default: the lake) is where the gene, region and population tables are read from."""
    if sv_vcf is None and cnv_vcf is None:
        raise ValueError("Give at least one of sv_vcf, cnv_vcf")
    t0 = time.time()
    out_lake = out_lake or LAKE
    ref_lake = ref_lake or LAKE
    sex = sex if sex is not None else sample_sex(sample_id)
    rows: list[dict[str, Any]] = []
    segs: list[dict[str, Any]] = []
    stats: dict[str, Any] = {"sample": sample_id, "sex": sex}
    if sv_vcf is not None:
        sv_rows, s = parse_sv_vcf(Path(sv_vcf), sex)
        rows += sv_rows
        stats["sv_file"] = s
    if cnv_vcf is not None:
        cnv_rows, segs, s = parse_cnv_vcf(Path(cnv_vcf), sex)
        rows += cnv_rows
        stats["cnv_file"] = s
    stats["merge"] = merge_callers(rows)
    depth_reference_share(rows, segs)
    for r in rows:
        r["not_confident"] = confidence(r, both_files=sv_vcf is not None and cnv_vcf is not None)
        r["confident"] = not r["not_confident"]
    con = db.scratch()
    ig_tr_flag(con, rows, ref_lake)
    stats["segdup_annotated"] = segdup_overlap(con, rows, ref_lake)
    load_rows(con, "ev", rows, [c for c in SV_SCHEMA if not c[0].startswith(("gnomad_", "kg_"))])

    available: set[str] = set()
    pop_dir = ref_lake / T_POP
    if pop_dir.exists():
        available = {d.name.split("=", 1)[1] for d in pop_dir.iterdir() if d.is_dir() and d.name.startswith("source=")
                     and next(d.glob("*.parquet"), None)}  # fmt: skip
    matches: dict[tuple[str, str], dict[str, Any]] = {}
    if available:
        con.execute(f"CREATE OR REPLACE TEMP TABLE pop AS SELECT * FROM {_pq(pop_dir)}")
        matches = match_frequencies(con)
    apply_frequencies(rows, matches, available)

    genes: list[dict[str, Any]] = []
    if load_gene_tables(con, ref_lake):
        genes = gene_hits(con)
        ann = {r[0]: r[1:] for r in con.execute(
            "SELECT gene_id, hi_score, ts_score, loeuf, pli, moi_set, in_acmg_sf, n_diseases FROM gann").fetchall()}
        for g in genes:
            a = ann.get(g["gene_id"], (None,) * 7)
            g.update(zip(("hi_score", "ts_score", "loeuf", "pli", "moi_set", "in_acmg_sf", "n_diseases"), a))
    regions: list[dict[str, Any]] = []
    if _has(ref_lake / T_CLINGEN):
        con.execute(f"CREATE OR REPLACE TEMP TABLE reg AS SELECT * FROM {_pq(ref_lake / T_CLINGEN)}")
        cur = con.execute(
            f"""
            WITH g AS ({GEOMETRY_SQL})
            SELECT g.sv_id, g.via, r.isca_id, r.region_name, r.start_pos AS region_start, r.end_pos AS region_end,
                   (least(g.b, r.end_pos) - greatest(g.a, r.start_pos) + 1)::INTEGER AS overlap_bp,
                   round((least(g.b, r.end_pos) - greatest(g.a, r.start_pos) + 1) / (r.end_pos - r.start_pos + 1), 4)
                     AS region_cover,
                   CASE WHEN g.via = 'span' THEN round((least(g.b, r.end_pos) - greatest(g.a, r.start_pos) + 1)
                                                     / (g.b - g.a + 1), 4) END AS event_cover,
                   r.hi_score, r.ts_score
            FROM g JOIN reg r ON r.chrom = g.chrom AND r.start_pos <= g.b AND r.end_pos >= g.a
            ORDER BY g.sv_id, r.isca_id
            """
        )
        cols = [d[0] for d in cur.description]
        regions = [dict(zip(cols, r)) for r in cur.fetchall()]

    rows.sort(key=lambda r: (CHROM_RANK[r["chrom"]], r["start_pos"], r["end_pos"], r["source"], r["sv_id"]))
    segs.sort(key=lambda r: (CHROM_RANK[r["chrom"]], r["start_pos"]))
    _write(con, rows, SV_SCHEMA, _sample_dir(out_lake, T_SV, sample_id) / f"{T_SV}.parquet")
    _write(con, segs, REF_SCHEMA, _sample_dir(out_lake, T_REF, sample_id) / f"{T_REF}.parquet")
    _write(con, genes, GENE_SCHEMA, _sample_dir(out_lake, T_GENES, sample_id) / f"{T_GENES}.parquet")
    _write(con, regions, REGION_SCHEMA, _sample_dir(out_lake, T_REGIONS, sample_id) / f"{T_REGIONS}.parquet")
    con.close()

    loci, readouts = _readouts(ref_lake, sample_id)
    stats["cross_check"] = cross_check(rows, segs, loci, readouts, sex)
    stats["n_rows"] = len(rows)
    stats["n_events"] = sum(r["is_representative"] for r in rows)
    stats["n_ref_segments"] = len(segs)
    stats["n_gene_rows"] = len(genes)
    stats["n_region_rows"] = len(regions)
    stats["population_sources"] = sorted(available)
    stats["seconds"] = round(time.time() - t0, 2)
    if record:
        db.record_source(
            f"sv_{sample_id}", T_SV, version=f"{METHOD} {METHOD_VERSION}", source=sv_vcf or cnv_vcf, n_rows=len(rows),
            details={**stats, "sv_vcf": str(sv_vcf) if sv_vcf else None, "cnv_vcf": str(cnv_vcf) if cnv_vcf else None,
                     "rules": {"merge_min_ro": MERGE_MIN_RO, "depth_min_len": DEPTH_MIN_LEN,
                               "depth_contradicts_share": DEPTH_CONTRADICTS_SHARE, "min_gq": MIN_GQ,
                               "freq_min_ro": FREQ_MIN_RO, "ins_window": INS_WINDOW,
                               "ins_min_len_ratio": INS_MIN_LEN_RATIO, "pop_filters": list(POP_FILTERS)}},
        )  # fmt: skip
    return stats


def summary_json(stats: dict[str, Any]) -> str:
    return json.dumps(stats, indent=1, default=str)
