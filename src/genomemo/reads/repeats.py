"""Disease-causing repeat expansions (HTT, FMR1, DMPK, C9orf72, FXN, AR, the spinocerebellar ataxia genes and
others), sized from the reads.

A short-tandem-repeat expansion is invisible to a small-variant VCF: the caller sees reads that do not fit
the reference and drops them. This step sizes each repeat of a fixed catalogue (panels/repeats.yaml) from
the sample's CRAM with Illumina's ExpansionHunter (Dolzhenko et al. 2019, Bioinformatics, PMID 31134279),
classifies every allele by the size ranges the catalogue cites for that locus, and writes one row per sample
and locus to the lake table `repeats`; the tool's raw output goes to data/results/repeats/<sample>/.

Tool
  ExpansionHunter v5.0.0 (Illumina, release of 2021-08-20). It realigns the reads near each repeat to a small
  graph of the locus (flank - repeat unit loop - flank) and counts three kinds of read: spanning reads (both
  flanks inside the read: the allele is no longer than the read), flanking reads (one flank and part of the
  repeat: the allele is at least that long) and in-repeat reads (nothing but repeat; for the catalogue's rare
  repeats, FMR1 and C9orf72, also those the aligner put at the off-target places listed in the tool's own
  catalogue). Found as $GENOMEMO_EXPANSIONHUNTER (the binary or its release folder), then the newest
  data/tools/expansionhunter/*/bin/ExpansionHunter, then `ExpansionHunter` on PATH. genomemo bundles and
  changes nothing of it; the user installs it.
  Licence: the v5.0.0 tag of the repository carries Apache-2.0 in LICENSE.txt (read 2026-12-07); the main
  branch changed to PolyForm Strict 1.0.0 on 2022-12-08 (commit 0c9864d229) with no release since. The release
  tarballs ship no licence file, so the module states the tag's licence for 5.0.0 and reads a LICENSE file
  beside the binary for anything else. The tag's COPYRIGHT.txt still carries the 2016 notice "GNU General Public
  License ... version 3 ... or any later version" (read 2026-12-07); under either text genomemo only runs the
  unmodified binary as a separate program and never redistributes it.
  macOS: the release's macOS build is an x86_64 binary; on Apple Silicon it runs through Rosetta 2. Its htslib
  reads BAM and CRAM 3.0 but not CRAM 3.1 (samtools 1.25's default output); see INPUT.

Catalogue (panels/repeats.yaml, sample-independent, in git)
  For each assessed locus: GRCh38 coordinates of every repeat component (1-based, closed; checked against
  this project's FASTA), the structure handed to the tool, which component the size ranges apply to, the
  ranges with their sources (GeneReviews, guidelines, primary papers, each with how it was read and when),
  what short reads can and cannot size there, an evidence grade, and whether the locus is sensitive
  (adult-onset neurodegeneration without a disease-modifying treatment: hidden by default in the report).
  Loci whose pathogenic allele is another motif or an insertion (RFC1, FGF14, the SCA31, SCA37 and FAME
  insertions, PRNP octapeptide insertions) are listed there as not assessed, with the reason; they get no row. So
  are five loci of the tool's own catalogue (CBL, DIP2B, GIPC1, GLS, NIPA1): the sources read give them no size
  classes that a short-read size could be judged against (reasons per locus in the file). AFF2 (FRAXE) was added
  on 2026-12-09 with its own validation (item 7 below).

INPUT
  The tool needs a local, indexed BAM or CRAM 3.0 on this project's GRCh38 (`callable.check_reference`). A
  CRAM 3.1, or a URL (validation runs), is first cut down with samtools to the reads within SLICE_PAD of every
  locus and of the rare repeats' off-target regions, plus their mates (`samtools view -P`), written as BAM: the
  tool's htslib reloads a chromosome's sequence for every CRAM container it seeks to, which made a CRAM slice
  60 times slower. On one 30x genome a BAM slice with mates and off-target regions gave the same genotypes,
  intervals and read counts as the whole file at every locus. A slice still loses in-repeat pairs mapped
  elsewhere for the loci that are not rare repeats, so a long allele can come out shorter: those rows carry
  the flag `input_sliced`, and an allele that is not sized exactly is low_confidence anyway. Contigs missing
  from the FASTA are looked up by checksum in data/ref/cram_cache only (the direct run), or there and then at
  the EBI CRAM registry unless GENOMEMO_OFFLINE=1 (the slice, like the HLA step: only the checksum of a public
  sequence is sent).

Sizes (per allele; change the rules here, with a test in tests/test_reads_repeats.py)
  count       the tool counts motif units over the catalogue's region; the catalogue's `count_offset` is added to
              give the count its size ranges use (ATXN3 +3, TBP +1, ATXN1 -1: worked out from the reference
              sequence and the sources' description of the repeat, see each `count_note`). `repeats`,
              `repeat_min` and `repeat_max` are in that count; `tool_genotype` keeps the tool's own numbers.
  exact       the allele is spanned: at least MIN_SPANNING spanning reads have exactly the tool's size and the
              tool's interval is at most MAX_EXACT_CI repeat units wide. `repeats` is the number.
  weak        short enough to be spanned (size x unit + 2 x MIN_ANCHOR <= read length) and spanned by at least one
              read whose size lies in the tool's interval, but without the support of `exact`: no `repeats`,
              only the tool's interval; the class comes from the interval (reason `few_spanning_reads`).
  at_least    longer than a read can span (reason `allele_longer_than_reads`), or short by the tool's estimate but
              spanned by no read inside its interval (reason `allele_not_spanned`): the estimate then rests on
              flanking and in-repeat reads, which give a lower bound and a rough length at best (GC-rich repeats
              are under-sequenced, and in-repeat pairs mapped far away are only recovered for the rare repeats or
              as mates the tool fetches). The second case was added after the validation found an ATXN10 allele
              that the tool put within read length from flanking reads alone on a slice without mates, while long
              reads of the same person put it in the full-penetrance range (Validation 5). `repeats` is empty,
              `repeat_min` is the lower end of the tool's interval, `repeat_max` its upper end, and the class is
              judged on [repeat_min, infinity): every class that range touches is in `possible_classes`.
              `repeat_max` is not an upper bound: a long allele can be far longer (Ibañez et al. 2022, Lancet
              Neurol, PMID 35182509, full text read 2026-12-07 by this build's research pass: FMR1 full mutations
              of more than 200 repeats by PCR had a mean ExpansionHunter estimate of 92.6).
  class       normal | intermediate | reduced_penetrance | full | uncertain_size. The first four are the
              locus's own ranges from the catalogue (`class_terms` gives the locus's own word: premutation,
              mutable normal, intermediate allele ...); uncertain_size means the allele can lie in more than
              one class, and `possible_classes` says which, so a report can say what it can be told from
              (everything below `repeat_min`) and what it cannot.

Status (per locus)
  no_call         no allele size at all, never "normal": the tool gave no genotype; locus coverage below
                  MIN_COVERAGE (MIN_COVERAGE_ONE_COPY where the person has one copy); a chrX locus when the
                  sex is not registered (one copy or two cannot be told).
  low_confidence  sizes given; each reason is listed: an allele that is not exact (`few_spanning_reads`,
                  `allele_longer_than_reads`, `allele_not_spanned`); an allele outside the normal range
                  (`expansion_not_validated`: no public genome with a laboratory-confirmed expansion could be
                  run, see Validation); more than MAX_MAPQ0_SHARE of the reads at the locus with mapping
                  quality 0 (`reads_ambiguously_mapped`: a paralog may supply them); the catalogue's ceiling
                  for the locus (`locus_ceiling`, e.g. NOTCH2NLC, which has near-identical paralogs); an exact
                  allele that would fall in a lower class if the interruptions this count includes were left
                  out, where the sources do not say whether they count them (`count_convention_uncertain`;
                  the catalogue's `count_uncertainty`: AR, ATXN1, ATN1, NOTCH2NLC).
  called          every allele exact and normal, coverage and mapping fine. Still an inferred genotype, and "no
                  expansion seen" rather than "no expansion": when the reads of a long allele are lost (GC-rich
                  repeats, a slice without mates: Validation 4 and 5), the tool can report the short allele alone or
                  twice, and two alleles of one size cannot be told from one allele plus an unseen long one. A
                  report words it 比较确定 at most, and any expansion needs a clinical laboratory (PCR,
                  repeat-primed PCR, Southern blot) before anything is decided.
  copies          from the registered sex (`config.expected_copies`): one allele on chrX in a man.

Validation (2026-12-07; per-person tables and scripts stay under data/results/repeats_validation/, and every count
below can be recounted from the table named with it. Public genomes only; ExpansionHunter 5.0.0 with this catalogue.
Items 1-6 are the 23 loci of 2026-12-07; AFF2, added 2026-12-09, is item 7, measured on the same people and slices.)
  Reads: slices of the 1000 Genomes DRAGEN 4.2.7 CRAMs (30x Illumina, PCR-free, hg38_alt_masked_graph_v3) over every
  locus +-3 kb for 509 people, 99 of them East Asian (465 chosen for assembly truth and trios, 44 for long alleles),
  and of the New York Genome Center's BWA-MEM CRAMs for 60 of them (48 East Asian). These slices carry no mates on
  other contigs and no off-target regions, so a long allele can only come out shorter than on a whole file (item 5
  shows the effect). MIN_SPANNING, MAX_EXACT_CI and the count offsets were set before any truth was compared;
  MIN_SPANNING was checked against the assemblies afterwards and kept. The `allele_not_spanned` rule was added
  after item 4, and every number here is recounted with it.
  1. Assembly truth (`asm_vs_module_dragen_summary.tsv`; the strongest check: long-read phased assemblies, no
     short-read caller involved). HPRC release 2, 223 people (50 East Asian), both haplotypes' Winnowmap alignments
     to GRCh38; the repeat is measured in the assembly's own sequence between reference flank anchors by this
     project's script (a self-test grows and shrinks each target repeat by -2 to +150 units). Of 4,797 person-loci
     with a complete truth and no variant next to the repeat: no_call 0, called 4,535, low_confidence 262. Exactly
     sized alleles: 9,254 agree, 38 off by one unit, 35 differ (NOTCH2NLC 12, which is capped at low_confidence;
     AR 7, all in women, 0 of the 111 exactly sized alleles of men; TBP 6; CNBP 3; TCF4 2; HTT, DMPK, ATXN2, ATXN3, ATXN10 1 each).
     Intervals (weak): truth inside 28 of 30. Lower bounds (at_least): truth at or above 16 of 16. Class: same
     9,360, among the possible classes 13, wrong 0. East Asian people alone: 2,065 agree, 13 off by one, 12 differ;
     class wrong 0 (`asm_vs_module_dragen_eas_summary.tsv`). Where a variant lies within 24 bp of the repeat
     (266 person-loci, 218 of them CSTB, where GRCh38 differs from nearly every haplotype beside the repeat) the
     truth is less certain and is counted apart: 505 agree, 7 off by one, 15 differ (11 at C9orf72), class wrong 0.
     Discordance by spanning support (`support_vs_truth.tsv`): 3 of 63 alleles with 2 reads, 3 of 126 with 3,
     21 of 8,742 with 6 or more, so a higher MIN_SPANNING would not remove most of them. Long reads (1KG ONT) of
     the same people exist for 7 discordant cases (`long_tiebreak.tsv`): they side with the assembly in 2, with
     the module in 2 (both NOTCH2NLC), with neither in 1, and cannot tell in 2. Reads and assemblies come from
     different cultures of the same cell lines, so which side is wrong is not settled.
  2. Second aligner (`arms_bwa_vs_dragen_summary.tsv`). 60 people, 48 East Asian: status the same in 1,377 of
     1,380 person-loci (the 3 others called on DRAGEN, low_confidence on BWA); alleles exact on both sides 2,653
     agree, 1 differs (NOTCH2NLC). Against the assemblies the BWA input gives 2,479 agree, 12 off by one, 11
     differ, class wrong 0, one lower bound 3 units too high (NOTCH2NLC) (`asm_vs_module_bwa_summary.tsv`).
  3. Trios (`trios_dragen_summary.tsv`; exact sizes only). 121 trios (23 East Asian children), 2,783 trio-loci:
     consistent 2,675, consistent within one unit 13, inconsistent 21, not exact in someone 74, no_call 0. Of the
     inconsistent, 12 are NOTCH2NLC; the other 9 had all three rows `called` (TBP 5, AR, ATN1, CNBP, TCF4 1 each),
     most of them a child's short second allele found in neither parent, the same pattern as the TBP and CNBP
     assembly discordances: an interrupted repeat where the tool reports a spurious short allele on 2-3 spanning
     reads. The class was right in each (the spurious allele is short and normal), but a `called` size can be
     wrong by several units at these loci.
  4. DRAGEN's own repeat calls on the same CRAMs (`dragen_vs_module_summary.tsv`; agreement, not truth: the same
     method family). 509 people: exact 22,720 agree, 1 differs; weak 94 of 94 overlap; at_least 81 of 81 overlap;
     class same 22,843, among the possible 52, wrong 1. Every disagreement is ATXN10 in admixed American people,
     where DRAGEN on the whole file saw a long allele: before the `allele_not_spanned` rule three, now one (the
     differing exact allele and the wrong class are the same person, whom the slice called normal; item 5).
  5. Long alleles (`long_vs_module_slice_summary.tsv`). 50 people whose DRAGEN call lay outside the normal range
     and who have an assembly or long reads (1KG ONT, measured per read by this project's script): 53 person-loci
     (10 assembly, 43 ONT; 7 East Asian). Truth class: full 6, reduced penetrance 35 (31 of them TCF4),
     intermediate 10, normal 2. The module made every one low_confidence (none called). Lower bounds held in 43 of
     45 (the 2 others one unit above the ONT value, inside ONT's miscount); exact sizes agreed in 5 and were within
     2 units of ONT in 3. Class same 40, among the possible 11, wrong 0; the 2 truth-normal cases are PABPN1, where
     ONT cannot resolve one codon. Four ATXN10 alleles are large expansions by long reads or assembly (two in the
     full-penetrance range, one reduced penetrance, one just below it; all in admixed American people): the
     module gave each as at_least with the right class among the possible ones, one of them only through the
     `allele_not_spanned` rule (the slice had lost the reads that showed the expansion).
     The module's own path for a remote file (`samtools view -P`, mates on any contig and the off-target regions)
     was rerun on the 25 person-loci of 22 of these people outside TCF4 (`long_vs_module_mates_summary.tsv`):
     every one low_confidence; lower bounds held in 15 of 17, one FMR1 lower end 2 units above the assembly (the
     tool's interval is a confidence interval, not a guarantee) and one weak ATXN3 interval 1 unit above ONT;
     class same 12, among the possible 11, wrong 0. With mates, the slice's ATXN10 miss of item 4 (an allele the
     slice called normal) became at_least with the expansion's classes among the possible ones.
  6. One whole 30x genome, the project's real-format test genome (CRAM 3.0, direct run): the module's estimates
     equal DRAGEN's own calls at 23 of 23 loci (24 of 24 with AFF2, 2026-12-09), and a slice with mates and
     off-target regions gave the same genotypes, intervals and read counts as the whole file at the 31 loci of the
     tool's own catalogue.
  7. AFF2 (FRAXE; tables in tables/with_aff2/, where the rows of the 23 other loci equal the tables of items 1-4).
     Assemblies (`asm_vs_module_dragen_summary.tsv`): 219 people with a complete truth (49 East Asian; 4 more
     incomplete), no variant next to the repeat in any: no_call 0, called 217, low_confidence 2. Exactly sized
     alleles 317 agree, 6 off by one, 2 differ (both in women where the assembly has two equal alleles and the reads
     two different ones, the pattern of the AR discordances); weak 1 of 1 inside; class same 326, wrong 0. The one
     assembly allele outside the normal range (grey zone) was sized exactly and made low_confidence. East Asian
     people: 62 agree, 1 differs. BWA input against the assemblies: 58 people, 77 agree, 1 differs (the same woman).
     Second aligner (`arms_bwa_vs_dragen_summary.tsv`): 60 people, status the same in 60, 82 of 82 exact alleles
     agree. Trios (`trios_dragen_summary.tsv`): 121 trios, consistent 116, within one unit 1, inconsistent 1 (a
     daughter read as two copies of her father's allele and her mother as two copies of one 2 units longer: an
     allele missed on one side), not exact in someone 3, no_call 0. DRAGEN's own calls
     (`dragen_vs_module_summary.tsv`, 509 people): exact 752 agree, 0 differ; weak 5 of 5 and at_least 2 of 2
     overlap; class same 757, among the possible 2, wrong 0.
     How often it can be read (`aff2_callability_dragen.tsv`, the 465 of the cohort; FMR1 on the same people beside
     it): no_call 0 (FMR1 0); spanning reads per person median 13, 5th percentile 5, minimum 2 (FMR1 9, 3, 0);
     low_confidence 4 (2 few_spanning_reads, 1 allele longer than the reads, 1 grey-zone allele; FMR1 31). The BWA
     input (60 people): every row called. So on these PCR-free 30x genomes this GC-rich repeat is read as well as
     FMR1's or better; a library made with PCR was not tested and may lose it.
     Long alleles (`long_vs_module_mates_aff2_summary.tsv`): DRAGEN's own calls on 3,199 people put 42 AFF2 alleles
     (42 people, 1 East Asian) outside the normal range, all in the grey zone (at most 51 in this count), none in the
     premutation range. 16 of them have 1KG ONT long reads (none East Asian; the truth is the assembly for 1 of
     them, ONT for 15); the module's own path with mates gave low_confidence for all 16. Exact sizes agreed in 7
     and were within 2 units of ONT in 2; lower bounds or intervals held in 5 and failed in 2 (a weak allele 1.7
     units above an ONT allele read on 2 reads; and a man whose long reads put his only allele at 14 in this count,
     normal, where DRAGEN and the module, from flanking reads alone, put it at 31 or more: a false hint, made
     uncertain_size). Class same 13, among the possible 2, wrong 0, truth normal 1.
     Count: the tool's count is checked above, the offset (-5) is not: it rests on the reference sequence and the
     sources' description (the panel's `count_note`). In DRAGEN's own calls on 3,199 people the most common allele in
     this count is 15 in every continental group but East Asians (EUR 37% of 961 alleles), 18 in East Asians (33% of
     878): the European mode the sources report is 15 and the Chinese one 18 (Zhong 1996, whose New York and Finnish
     mode is 16). No premutation or full mutation, East Asian expanded allele, interruption pattern or methylation
     was in any data: every allele outside the normal range stays `expansion_not_validated`.
  Never validated: no genome with a laboratory-confirmed expansion could be run. The open set found (SRA SRP148723,
  ten PCR-free genomes with PCR-sized expansions; Dashnow et al. 2018, PMID 30129428, abstract read by this build's
  data research pass 2026-12-07) is FASTQ only, 28-35 GB a person (ENA file report), and was not run in this build;
  the Coriell sets of Dolzhenko 2017 and Ibañez 2022 and Genomics England are controlled access (same pass). So
  no laboratory size, no FMR1 full mutation or premutation by PCR, no mosaicism, no methylation (FMR1 and C9orf72
  silencing), no interruption pattern (ATXN1 CAT, FMR1 AGG), and no East Asian large expansion (the four large
  ones are ATXN10 in admixed American people) was checked; every allele outside the normal range stays
  `expansion_not_validated`. Off-target recruitment of in-repeat reads was exercised on one whole genome and 5
  long-allele cases only. The binary is the macOS x86_64 build under Rosetta 2; the Linux build was not run.
  Cost: on one 30x genome (CRAM 3.0, read directly; Apple Silicon, 8 cores, 8 GB, load average about 5) the whole
  step took 12.7 s wall and at most 0.2 GB of RAM (11.3 s inside the module: the tool on 2 threads and the
  read checks); with AFF2 (24 loci, 2026-12-09, load average about 15) 17.7 s wall and 0.15 GB. Disk: about
  0.6 MB of raw output per sample (most of it the tool's realigned reads) and 28 kB in the lake. A file that must be
  sliced first (CRAM 3.1, or a URL) adds the slice: not timed for a local file; over the network 4-12 minutes in
  these runs when the rare repeats' off-target regions were fetched with mates. The tool is 9 MB.
"""

from __future__ import annotations

import itertools
import json
import os
import re
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from .. import db, staging
from ..config import DATA, LAKE, REF_FASTA, ROOT, Sample, expected_copies

TABLE = "repeats"
RESULTS = DATA / "results" / "repeats"
PANEL_PATH = ROOT / "panels" / "repeats.yaml"
TOOL = "ExpansionHunter"
TOOL_URL = "https://github.com/Illumina/ExpansionHunter"
TOOLS = DATA / "tools" / "expansionhunter"
ENV_TOOL = "GENOMEMO_EXPANSIONHUNTER"
BINARY = "ExpansionHunter"
CRAM_CACHE = DATA / "ref" / "cram_cache"
EBI_CRAM_REFS = "https://www.ebi.ac.uk/ena/cram/md5/%s"

MIN_COVERAGE = 10.0  # locus coverage (the tool's own estimate) below this: no_call
MIN_COVERAGE_ONE_COPY = 5.0  # ... where the person has one copy (chrX in a man)
MIN_SPANNING = 2  # spanning reads with exactly the allele's size needed for an exact size
MAX_EXACT_CI = 1  # repeat units: a wider interval is not an exact size
MIN_ANCHOR = 10  # bases of flank a spanning read needs on each side (an assumption, not the tool's constant)
MAX_MAPQ0_SHARE = 0.5  # reads at the locus with mapping quality 0 above this share: low_confidence
SLICE_PAD = 3000  # bases around each locus kept in a slice
OFFTARGET_PAD = 1000  # bases around each off-target region kept in a slice
THREADS = 2
TOOL_LICENCES = {"5.0.0": "Apache-2.0 (LICENSE.txt of the v5.0.0 tag, whose COPYRIGHT.txt still has a GPL-3.0-or-later "
                          "notice; the release tarball ships no licence file)"}  # fmt: skip

CLASSES = ("normal", "intermediate", "reduced_penetrance", "full")
STATUSES = {
    "called": "every allele sized exactly by reads that span it, all in the normal range",
    "low_confidence": "sizes given, but an allele is not exact, lies outside the normal range, or the locus is "
                      "hard to read; see `reasons`",
    "no_call": "no size at all: never to be read as normal",
}  # fmt: skip
REASONS = {
    "tool_gave_no_genotype": "ExpansionHunter gave no genotype for the locus",
    "low_coverage": "too few reads at the locus",
    "sex_unknown": "a chrX locus and no registered sex: one copy or two cannot be told",
    "few_spanning_reads": "an allele short enough to be read across has too few reads across it",
    "allele_longer_than_reads": "an allele is longer than a read can span: only a lower bound is known",
    "allele_not_spanned": "no read spans an allele: its size rests on reads that end inside the repeat, which give "
                          "only a lower bound (it may be far longer than the estimate)",
    "expansion_not_validated": "an allele lies outside the normal range, and no public genome with a "
                               "laboratory-confirmed expansion could be checked",
    "reads_ambiguously_mapped": "most reads at the locus have mapping quality 0 (a paralog may supply them)",
    "locus_ceiling": "the catalogue caps this locus at low_confidence",
    "count_convention_uncertain": "an allele would fall in a lower class if the interruptions this count includes "
                                  "were left out, and the sources do not say whether they count them",
}  # fmt: skip
FLAGS = {
    "input_sliced": "the tool read a slice of the file (CRAM 3.1 or a URL): in-repeat pairs mapped elsewhere "
                    "are missing, so a long allele can come out shorter",
    "mates_not_fetched": "the slice could not fetch mates on other contigs",
    "no_offtarget_regions": "the tool's own catalogue was not found, so in-repeat reads mapped elsewhere were not "
                            "recruited for a rare repeat",
    "one_copy": "the person has one copy of this locus (chrX in a man)",
}  # fmt: skip

TOOL_HINT = (
    "ExpansionHunter not found. Install the v5.0.0 release (Apache-2.0) into data/tools/:\n"
    "  mkdir -p data/tools/expansionhunter && cd data/tools/expansionhunter\n"
    "  curl -LO https://github.com/Illumina/ExpansionHunter/releases/download/v5.0.0/"
    "ExpansionHunter-v5.0.0-macOS.tar.gz   (or ...-linux_x86_64.tar.gz)\n"
    "  tar xzf ExpansionHunter-v5.0.0-*.tar.gz\n"
    f"or point {ENV_TOOL} at the binary. The macOS build is x86_64 and needs Rosetta 2 on Apple Silicon. Later "
    "code on the repository's main branch is PolyForm Strict 1.0.0 (noncommercial use, no redistribution)."
)


# --- the catalogue ------------------------------------------------------------------------------


class PanelError(ValueError):
    """panels/repeats.yaml does not follow the schema."""


@dataclass(frozen=True)
class Component:
    id: str
    start: int  # 1-based, closed
    end: int
    motif: str  # plus strand, as handed to the tool


@dataclass(frozen=True)
class SizeClass:
    name: str  # one of CLASSES
    low: int
    high: int | None  # None: no upper end
    term: str  # the locus's own word


@dataclass(frozen=True)
class Locus:
    id: str
    gene: str
    disease: str
    inheritance: str
    chrom: str
    structure: str
    components: tuple[Component, ...]
    classify: str  # the component id the ranges apply to
    classes: tuple[SizeClass, ...]
    gene_motif: str
    count_note: str
    short_reads: str
    sensitive: bool
    sensitive_why: str
    evidence: str
    sources: tuple[str, ...]
    not_assessed: tuple[str, ...] = ()
    rare_repeat: bool = False
    tool_locus_id: str = ""
    ceiling: str = "called"
    count_offset: int = 0  # added to the tool's count to get the count the ranges use
    count_uncertainty: int = 0  # units by which that count may exceed the count behind the ranges
    notes: tuple[str, ...] = ()

    @property
    def target(self) -> Component:
        return next(c for c in self.components if c.id == self.classify)

    def size_class(self, n: int) -> SizeClass:
        for c in self.classes:
            if n >= c.low and (c.high is None or n <= c.high):
                return c
        raise ValueError(f"{self.id}: {n} repeats fall in no class")  # the loader makes this impossible

    def classes_from(self, low: int, high: int | None) -> list[SizeClass]:
        """Every class that [low, high] touches (high None: no upper end)."""
        return [c for c in self.classes if (high is None or c.low <= high) and (c.high is None or c.high >= low)]


@dataclass(frozen=True)
class Panel:
    version: str
    loci: tuple[Locus, ...]
    not_assessed: tuple[dict[str, Any], ...]
    path: Path = PANEL_PATH


LOCUS_FIELDS = {
    "id", "gene", "disease", "inheritance", "chrom", "structure", "components", "classify", "classes",
    "gene_motif", "count_note", "short_reads", "sensitive", "sensitive_why", "evidence", "sources",
    "not_assessed", "rare_repeat", "tool_locus_id", "ceiling", "count_offset", "count_uncertainty", "notes",
}  # fmt: skip
EVIDENCE = ("strong", "moderate", "limited")
_STRUCTURE = re.compile(r"\(([ACGTNRYSWKM]+)\)[*+]|([ACGTN]+)")


def structure_units(structure: str) -> list[str]:
    """The repeat units of a structure, in order: '(CAG)*CAACAG(CCG)*' -> ['CAG', 'CCG']."""
    pos, units = 0, []
    for m in _STRUCTURE.finditer(structure):
        if m.start() != pos:
            raise PanelError(f"structure {structure!r} is not (UNIT)* / (UNIT)+ / literal bases")
        pos = m.end()
        if m.group(1):
            units.append(m.group(1))
    if pos != len(structure) or not units:
        raise PanelError(f"structure {structure!r} is not (UNIT)* / (UNIT)+ / literal bases")
    return units


def _classes(locus_id: str, raw: Any) -> tuple[SizeClass, ...]:
    """Size classes must cover 0..infinity in order, without gap or overlap, starting with normal."""
    if not isinstance(raw, list) or not raw:
        raise PanelError(f"{locus_id}: `classes` must be a non-empty list")
    out, expect = [], 0
    for item in raw:
        name, low, high, term = item.get("class"), item.get("min", 0), item.get("max"), item.get("term")
        if name not in CLASSES:
            raise PanelError(f"{locus_id}: unknown class {name!r}")
        if not isinstance(low, int) or low != expect:
            raise PanelError(f"{locus_id}: class {name} starts at {low}, expected {expect} (no gaps, no overlaps)")
        if high is not None and (not isinstance(high, int) or high < low):
            raise PanelError(f"{locus_id}: class {name} has max {high!r}")
        if not term:
            raise PanelError(f"{locus_id}: class {name} needs `term`, the locus's own word for it")
        out.append(SizeClass(name, low, high, str(term)))
        if high is None:
            break
        expect = high + 1
    if out[0].name != "normal" or out[-1].high is not None or len(out) != len(raw):
        raise PanelError(f"{locus_id}: classes must start with normal and end with an open range")
    order = [CLASSES.index(c.name) for c in out]
    if order != sorted(order):
        raise PanelError(f"{locus_id}: classes out of order")
    return tuple(out)


def _text(v: Any) -> str:
    return " ".join(str(v).split()) if v is not None else ""


def load_panel(path: Path = PANEL_PATH) -> Panel:
    """Read and check panels/repeats.yaml. Raises PanelError on any departure from the schema."""
    raw = yaml.safe_load(path.read_text())
    if not isinstance(raw, dict) or raw.get("schema") != 1:
        raise PanelError(f"{path}: expected `schema: 1`")
    loci, seen = [], set()
    for entry in raw.get("loci") or []:
        lid = entry.get("id")
        extra = set(entry) - LOCUS_FIELDS
        if extra:
            raise PanelError(f"{lid}: unknown fields {sorted(extra)}")
        if not lid or lid in seen:
            raise PanelError(f"locus id {lid!r} missing or repeated")
        seen.add(lid)
        units = structure_units(entry["structure"])
        comps = tuple(Component(c["id"], int(c["start"]), int(c["end"]), c["motif"]) for c in entry["components"])
        if [c.motif for c in comps] != units:
            raise PanelError(f"{lid}: component motifs {[c.motif for c in comps]} differ from the structure {units}")
        for c in comps:
            if c.end < c.start or (c.end - c.start + 1) % len(c.motif):
                raise PanelError(f"{lid}: component {c.id} is not a whole number of {c.motif} units")
        for a, b in itertools.pairwise(comps):
            if b.start <= a.end:
                raise PanelError(f"{lid}: components overlap or are out of order")
        if entry["classify"] not in {c.id for c in comps}:
            raise PanelError(f"{lid}: `classify` names no component")
        if entry.get("evidence") not in EVIDENCE:
            raise PanelError(f"{lid}: evidence must be one of {EVIDENCE}")
        if not isinstance(entry.get("sensitive"), bool) or not entry.get("sensitive_why"):
            raise PanelError(f"{lid}: `sensitive` (true/false) and `sensitive_why` are required")
        if not entry.get("sources"):
            raise PanelError(f"{lid}: every locus needs its sources")
        ceiling = entry.get("ceiling", "called")
        if ceiling not in ("called", "low_confidence"):
            raise PanelError(f"{lid}: ceiling must be called or low_confidence")
        offset, uncertainty = entry.get("count_offset", 0), entry.get("count_uncertainty", 0)
        if not isinstance(offset, int) or isinstance(offset, bool):
            raise PanelError(f"{lid}: count_offset must be a whole number")
        if not isinstance(uncertainty, int) or isinstance(uncertainty, bool) or uncertainty < 0:
            raise PanelError(f"{lid}: count_uncertainty must be a whole number >= 0")
        if (offset or uncertainty) and not entry.get("count_note"):
            raise PanelError(f"{lid}: a count_offset or count_uncertainty needs a count_note saying why")
        loci.append(Locus(
            id=lid, gene=entry["gene"], disease=_text(entry["disease"]), inheritance=entry["inheritance"],
            chrom=entry["chrom"], structure=entry["structure"], components=comps, classify=entry["classify"],
            classes=_classes(lid, entry["classes"]), gene_motif=entry["gene_motif"],
            count_note=_text(entry.get("count_note")), short_reads=_text(entry["short_reads"]),
            sensitive=entry["sensitive"], sensitive_why=_text(entry["sensitive_why"]), evidence=entry["evidence"],
            sources=tuple(_text(s) for s in entry["sources"]),
            not_assessed=tuple(_text(s) for s in entry.get("not_assessed") or ()),
            rare_repeat=bool(entry.get("rare_repeat", False)), tool_locus_id=entry.get("tool_locus_id", lid),
            ceiling=ceiling, count_offset=offset, count_uncertainty=uncertainty,
            notes=tuple(_text(s) for s in entry.get("notes") or ()),
        ))  # fmt: skip
    if not loci:
        raise PanelError(f"{path}: no loci")
    skipped = tuple(raw.get("not_assessed") or ())
    for item in skipped:
        if not item.get("id") or not item.get("why") or not item.get("sources"):
            raise PanelError(f"not_assessed entry {item!r} needs id, why and sources")
    return Panel(version=str(raw.get("version", "")), loci=tuple(loci), not_assessed=skipped, path=path)


def tool_catalog(loci: tuple[Locus, ...], offtarget: dict[str, list[str]] | None = None) -> list[dict[str, Any]]:
    """The catalogue in ExpansionHunter's JSON format. Its regions are 0-based, half-open: chr:start-1-end.
    `offtarget` maps a rare repeat's id to the tool's own off-target regions."""
    out = []
    for locus in loci:
        regions = [f"{locus.chrom}:{c.start - 1}-{c.end}" for c in locus.components]
        entry: dict[str, Any] = {"LocusId": locus.id, "LocusStructure": locus.structure}
        if len(regions) == 1:
            entry |= {"ReferenceRegion": regions[0], "VariantId": locus.components[0].id,
                      "VariantType": "RareRepeat" if locus.rare_repeat else "Repeat"}  # fmt: skip
        else:
            entry |= {"ReferenceRegion": regions, "VariantId": [c.id for c in locus.components],
                      "VariantType": ["Repeat"] * len(regions)}  # fmt: skip
        if locus.rare_repeat and offtarget and offtarget.get(locus.id):
            entry["OfftargetRegions"] = offtarget[locus.id]
        out.append(entry)
    return out


# --- finding the tool ---------------------------------------------------------------------------


def _version_key(name: str) -> tuple:
    m = re.search(r"(\d+(?:\.\d+)+)", name)
    return tuple(int(x) for x in m.group(1).split(".")) if m else ()


def _binary_in(path: Path) -> Path | None:
    for cand in (path, path / "bin" / BINARY, path / BINARY):
        if cand.is_file() and cand.name == BINARY:
            return cand
    return None


def find_tool() -> Path:
    """The ExpansionHunter binary: $GENOMEMO_EXPANSIONHUNTER, the newest release under data/tools/expansionhunter/,
    or ExpansionHunter on PATH. RuntimeError with the install commands when there is none."""
    env = os.environ.get(ENV_TOOL)
    if env:
        found = _binary_in(Path(env))
        if found is None:
            raise RuntimeError(f"{ENV_TOOL} points at {env}, which holds no {BINARY}.\n{TOOL_HINT}")
        return found.resolve()
    releases = sorted((p for p in TOOLS.glob(f"*/bin/{BINARY}") if p.is_file()),
                      key=lambda p: _version_key(p.parent.parent.name), reverse=True)  # fmt: skip
    if releases:
        return releases[0].resolve()
    found = shutil.which(BINARY)
    if found:
        return Path(found).resolve()
    raise RuntimeError(TOOL_HINT)


def tool_version(binary: Path) -> str:
    """'5.0.0' from `ExpansionHunter --version` ("Starting ExpansionHunter v5.0.0"), else 'unknown'."""
    try:
        proc = subprocess.run([str(binary), "--version"], capture_output=True, text=True, timeout=60, check=False)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(f"{binary} does not run ({exc}). On Apple Silicon the macOS build needs Rosetta 2 "
                           "(softwareupdate --install-rosetta).") from exc  # fmt: skip
    m = re.search(r"ExpansionHunter v(\d+(?:\.\d+)+)", proc.stdout + proc.stderr)
    if proc.returncode != 0 or not m:
        raise RuntimeError(f"{binary} --version failed (exit {proc.returncode}): {(proc.stderr or '')[-300:]}")
    return m.group(1)


def tool_licence(binary: Path, version: str) -> str:
    """The licence of the installed copy: a LICENSE file beside it, else what the release tag carries."""
    for folder in (binary.parent, binary.parent.parent):
        for name in ("LICENSE.txt", "LICENSE", "LICENSE.md"):
            path = folder / name
            if path.is_file():
                head = path.read_text(errors="replace")[:2000]
                if "PolyForm Strict" in head:
                    return "PolyForm Strict 1.0.0"
                if "Apache License" in head and "Version 2.0" in head:
                    return "Apache-2.0"
                return f"see {path.name}"
    return TOOL_LICENCES.get(version, "unknown (no LICENSE file beside the tool)")


def offtarget_regions(binary: Path, loci: tuple[Locus, ...]) -> dict[str, list[str]]:
    """Off-target regions of the rare repeats, from the tool's own GRCh38 catalogue beside the binary, used only
    where that catalogue's repeat region is ours. Empty when the catalogue is not there."""
    for sub in ("hg38", "grch38"):
        path = binary.parent.parent / "variant_catalog" / sub / "variant_catalog.json"
        if path.is_file():
            break
    else:
        return {}
    try:
        theirs = {e.get("LocusId"): e for e in json.loads(path.read_text())}
    except (ValueError, OSError):
        return {}
    out = {}
    for locus in loci:
        e = theirs.get(locus.tool_locus_id)
        if not locus.rare_repeat or not e:
            continue
        region = f"{locus.chrom}:{locus.target.start - 1}-{locus.target.end}"
        regions = e.get("ReferenceRegion")
        regions = regions if isinstance(regions, list) else [regions]
        off = [r for r in e.get("OfftargetRegions") or [] if isinstance(r, str) and re.fullmatch(r"chr\w+:\d+-\d+", r)]
        if region in regions and off:
            out[locus.id] = off
    return out


# --- the input file -----------------------------------------------------------------------------


def cram_version(path: Path) -> tuple[int, int] | None:
    """(major, minor) of a CRAM file; None for anything else (BAM)."""
    with open(path, "rb") as fh:
        head = fh.read(6)
    return (head[4], head[5]) if head[:4] == b"CRAM" and len(head) == 6 else None


def direct_readable(reads: str) -> bool:
    """Whether ExpansionHunter 5.0.0 can read the file itself: a local BAM, or a CRAM up to version 3.0."""
    if "://" in reads:
        return False
    version = cram_version(Path(reads))
    return version is None or version <= (3, 0)


def _env(*, remote_refs: bool) -> dict[str, str]:
    """htslib finds a contig missing from the FASTA by checksum in data/ref/cram_cache; only a slice may also ask
    the EBI registry (a public checksum), and not with GENOMEMO_OFFLINE=1."""
    CRAM_CACHE.mkdir(parents=True, exist_ok=True)
    local = f"{CRAM_CACHE}/%2s/%2s/%s"
    offline = os.environ.get("GENOMEMO_OFFLINE", "") not in ("", "0")
    ref_path = local if offline or not remote_refs else f"{local}:{EBI_CRAM_REFS}"
    env = {**os.environ, "REF_CACHE": local, "REF_PATH": ref_path}
    env.pop("VIRTUAL_ENV", None)
    return env


def slice_regions(loci: tuple[Locus, ...], offtarget: dict[str, list[str]]) -> list[tuple[str, int, int]]:
    """0-based half-open BED intervals, merged: every locus +- SLICE_PAD, every off-target region +- OFFTARGET_PAD."""
    raw = []
    for locus in loci:
        start, end = locus.components[0].start - 1, locus.components[-1].end
        raw.append((locus.chrom, max(0, start - SLICE_PAD), end + SLICE_PAD))
        for r in offtarget.get(locus.id, []):
            c, se = r.split(":")
            s, e = (int(x) for x in se.split("-"))
            raw.append((c, max(0, s - OFFTARGET_PAD), e + OFFTARGET_PAD))
    raw.sort()
    merged: list[list[Any]] = []
    for c, s, e in raw:
        if merged and merged[-1][0] == c and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e])
    return [(c, s, e) for c, s, e in merged]


def make_slice(reads: str, work: Path, regions: list[tuple[str, int, int]]) -> tuple[Path, list[str]]:
    """The reads near every locus and their mates, as BAM under `work` (BAM, not CRAM: the tool's htslib reloads
    a chromosome's sequence for every CRAM container it seeks to, which made a CRAM slice 60 times slower).
    Returns (path, flags)."""
    from ..vcftools import require

    require("samtools")
    bed = work / "slice.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in regions))
    out = work / "slice.bam"
    env = _env(remote_refs=True)
    base = ["samtools", "view", "-b", "-T", str(REF_FASTA.resolve()), "-L", str(bed), "-o", str(out)]  # fmt: skip
    flags = ["input_sliced"]
    proc = subprocess.run([*base, "-P", reads], capture_output=True, text=True, env=env, cwd=work, check=False)
    if proc.returncode != 0:
        flags.append("mates_not_fetched")
        proc = subprocess.run([*base, "-M", reads], capture_output=True, text=True, env=env, cwd=work, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"samtools could not cut the loci out of {reads}: {proc.stderr.strip()[-800:]}")
    subprocess.run(["samtools", "index", str(out)], check=True, capture_output=True, env=env)
    return out, flags


# --- running the tool ---------------------------------------------------------------------------


def run_tool(binary: Path, reads: Path, catalog: list[dict[str, Any]], out_dir: Path, sex: str,
             *, remote_refs: bool) -> Path:  # fmt: skip
    """ExpansionHunter on one local BAM/CRAM; returns its JSON. The catalogue and the log stay beside it."""
    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cat = out_dir / "catalog.json"
    cat.write_text(json.dumps(catalog, indent=1))
    prefix = out_dir / "expansionhunter"
    cmd = [str(binary), "--reads", str(reads.resolve()), "--reference", str(REF_FASTA.resolve()),
           "--variant-catalog", str(cat), "--output-prefix", str(prefix), "--sex", sex,
           "--threads", str(THREADS)]  # fmt: skip
    log = out_dir / "expansionhunter.log"
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=out_dir,
                              env=_env(remote_refs=remote_refs), check=False)  # fmt: skip
    result = out_dir / "expansionhunter.json"
    if proc.returncode != 0 or not result.exists():
        tail = log.read_text()[-2000:]
        hint = ""
        if "Failed to decode" in tail or "Failed to extract a record" in tail:
            hint = ("\nThe file could not be decoded by the tool's htslib (CRAM 3.1, or a contig whose sequence is "
                    "neither in the FASTA nor in data/ref/cram_cache).")  # fmt: skip
        raise RuntimeError(f"{TOOL} failed (exit {proc.returncode}); see {log}:{hint}\n{tail}")
    return result


# --- reading the tool's output ------------------------------------------------------------------


def parse_counts(text: Any) -> list[tuple[int, int]]:
    """'(16, 2), (17, 21)' -> [(16, 2), (17, 21)]; '()' or nothing -> []."""
    if not isinstance(text, str):
        return []
    return [(int(a), int(b)) for a, b in re.findall(r"\((\d+),\s*(\d+)\)", text)]


def parse_genotype(gt: Any, ci: Any) -> list[tuple[int, int, int]]:
    """'17/19', '17-17/18-21' -> [(17, 17, 17), (19, 18, 21)] as (estimate, low, high); [] when not a genotype."""
    if not isinstance(gt, str) or not isinstance(ci, str):
        return []
    sizes = gt.split("/")
    ranges = ci.split("/")
    if len(sizes) != len(ranges) or not all(s.isdigit() for s in sizes):
        return []
    out = []
    for s, r in zip(sizes, ranges, strict=True):
        m = re.fullmatch(r"(\d+)-(\d+)", r)
        if not m:
            return []
        out.append((int(s), int(m.group(1)), int(m.group(2))))
    return out


def parse_output(data: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """The tool's JSON -> {locus id: {coverage, read_length, fragment_length, allele_count, variants: {...}}}."""
    out = {}
    for lid, res in (data.get("LocusResults") or {}).items():
        variants = {}
        for vid, v in (res.get("Variants") or {}).items():
            variants[vid] = {
                "genotype": v.get("Genotype"), "ci": v.get("GenotypeConfidenceInterval"),
                "alleles": parse_genotype(v.get("Genotype"), v.get("GenotypeConfidenceInterval")),
                "spanning": parse_counts(v.get("CountsOfSpanningReads")),
                "flanking": parse_counts(v.get("CountsOfFlankingReads")),
                "inrepeat": parse_counts(v.get("CountsOfInrepeatReads")),
                "unit": v.get("RepeatUnit"), "region": v.get("ReferenceRegion"),
            }  # fmt: skip
        out[lid] = {
            "coverage": res.get("Coverage"), "read_length": res.get("ReadLength"),
            "fragment_length": res.get("FragmentLength"), "allele_count": res.get("AlleleCount"),
            "variants": variants,
        }  # fmt: skip
    return out


# --- sizes and classes --------------------------------------------------------------------------


@dataclass
class Allele:
    estimate: int  # in the ranges' count (the tool's count + the locus's count_offset)
    low: int
    high: int
    sizing: str  # exact | weak | at_least
    spanning: int  # spanning reads with exactly the tool's estimate
    classes: list[SizeClass] = field(default_factory=list)
    near_boundary: bool = False  # exact, but count_uncertainty units lower would be another class
    unspanned: bool = False  # at_least although the estimate is short: no read spans the allele

    @property
    def size_class(self) -> str:
        """The class, or uncertain_size when the allele can lie in classes of different names (two ranges of one
        name, such as FMR1's gray zone and premutation, are both intermediate: `class_terms` tells them apart)."""
        names = {c.name for c in self.classes}
        return self.classes[0].name if len(names) == 1 else "uncertain_size"


def size_allele(locus: Locus, est: int, low: int, high: int, spanning: list[tuple[int, int]],
                read_length: int | None) -> Allele:  # fmt: skip
    """How well one allele is sized, and the classes it can lie in. `est`, `low`, `high` and `spanning` are in the
    tool's units; the result is in the count the ranges use (count_offset added). See the module rules."""
    k = len(locus.target.motif)
    support = sum(n for size, n in spanning if size == est)
    spanned = any(n > 0 and low <= size <= high for size, n in spanning)  # a read spans it inside the interval
    spannable = read_length is not None and est * k + 2 * MIN_ANCHOR <= read_length
    off = locus.count_offset
    n, lo, hi = max(0, est + off), max(0, low + off), max(0, high + off)
    near = False
    if support >= MIN_SPANNING and high - low <= MAX_EXACT_CI:
        sizing, classes = "exact", [locus.size_class(n)]
        u = locus.count_uncertainty
        near = u > 0 and len(locus.classes_from(max(0, n - u), n)) > 1  # this count is never below theirs
    elif spannable and spanned:
        sizing, classes = "weak", locus.classes_from(lo, hi)
    else:
        sizing, classes = "at_least", locus.classes_from(lo, None)
    return Allele(n, lo, hi, sizing, support, classes, near, sizing == "at_least" and spannable)


SCHEMA = [
    ("locus", "VARCHAR"), ("gene", "VARCHAR"), ("disease", "VARCHAR"), ("inheritance", "VARCHAR"),
    ("chrom", "VARCHAR"), ("start_pos", "BIGINT"), ("end_pos", "BIGINT"), ("motif", "VARCHAR"),
    ("gene_motif", "VARCHAR"), ("copies", "INTEGER"), ("status", "VARCHAR"), ("reasons", "VARCHAR[]"),
    ("flags", "VARCHAR[]"), ("allele_count", "INTEGER"), ("repeats", "INTEGER[]"), ("repeat_min", "INTEGER[]"),
    ("repeat_max", "INTEGER[]"), ("sizing", "VARCHAR[]"), ("allele_class", "VARCHAR[]"),
    ("possible_classes", "VARCHAR[][]"), ("class_terms", "VARCHAR[]"), ("finding", "VARCHAR"),
    ("expanded_alleles", "INTEGER"), ("ranges", "VARCHAR"), ("spanning_support", "INTEGER[]"),
    ("reads_spanning", "INTEGER"), ("reads_flanking", "INTEGER"), ("reads_inrepeat", "INTEGER"),
    ("coverage", "DOUBLE"), ("read_length", "INTEGER"), ("fragment_length", "INTEGER"), ("mapq0_share", "DOUBLE"),
    ("tool_genotype", "VARCHAR"), ("tool_interval", "VARCHAR"), ("other_components", "VARCHAR[]"),
    ("count_offset", "INTEGER"), ("sensitive", "BOOLEAN"), ("sensitive_why", "VARCHAR"), ("evidence", "VARCHAR"),
    ("count_note", "VARCHAR"), ("short_reads", "VARCHAR"), ("notes", "VARCHAR[]"), ("sources", "VARCHAR[]"),
    ("not_assessed", "VARCHAR[]"), ("tool", "VARCHAR"), ("tool_version", "VARCHAR"), ("panel_version", "VARCHAR"),
]  # fmt: skip

NOT_ASSESSED_ALL = (
    "phase between loci and the parent of origin of each allele",
    "somatic mosaicism and instability (blood DNA; the size in other tissues can differ)",
    ("interruptions inside the repeat (AGG in FMR1, CAT in ATXN1, CAA in ATXN2 ...) as a separate measure: "
     "they count as repeat units here"),
    "methylation (what separates an FMR1 full mutation that silences the gene from one that does not)",
    "point variants and deletions of the gene itself (they are in the VCF, or not seen at all)",
)


def ranges_text(locus: Locus) -> str:
    parts = []
    for c in locus.classes:
        span = f">={c.low}" if c.high is None else (f"<={c.high}" if c.low == 0 else f"{c.low}-{c.high}")
        parts.append(f"{c.name} {span} ({c.term})")
    return "; ".join(parts)


def _finding(alleles: list[Allele]) -> tuple[str, int]:
    """(the most notable class among the alleles, how many alleles may lie outside normal)."""
    expanded = sum(1 for a in alleles if any(c.name != "normal" for c in a.classes))
    if not expanded:
        return "none", 0
    if any(a.size_class == "uncertain_size" for a in alleles):
        definite = [CLASSES.index(a.size_class) for a in alleles if a.size_class != "uncertain_size"]
        lowest_uncertain = min(CLASSES.index(a.classes[0].name) for a in alleles if a.size_class == "uncertain_size")
        if definite and max(definite) > 0 and max(definite) >= lowest_uncertain:
            return CLASSES[max(definite)], expanded
        return "uncertain_size", expanded
    return CLASSES[max(CLASSES.index(a.size_class) for a in alleles)], expanded


def assess_locus(locus: Locus, result: dict[str, Any] | None, *, copies: int | None, mapq0_share: float | None,
                 flags: list[str], version: str, panel_version: str) -> dict[str, Any]:  # fmt: skip
    """The `repeats` row for one locus."""
    target = locus.target
    reasons: list[str] = []
    flags = list(flags)
    variant = (result or {}).get("variants", {}).get(target.id) or {}
    coverage = (result or {}).get("coverage")
    read_length = (result or {}).get("read_length")
    raw = variant.get("alleles") or []
    if copies == 1:
        flags.append("one_copy")
    if locus.chrom == "chrX" and copies is None:
        reasons.append("sex_unknown")
    if not raw:
        reasons.append("tool_gave_no_genotype")
    floor = MIN_COVERAGE_ONE_COPY if copies == 1 else MIN_COVERAGE
    if coverage is not None and coverage < floor:
        reasons.append("low_coverage")
    if copies is not None and raw and len(raw) != copies:
        reasons.append("tool_gave_no_genotype")  # the tool and the registered sex disagree on the copies
    alleles: list[Allele] = []
    if not reasons:
        for est, low, high in raw:
            alleles.append(size_allele(locus, est, low, high, variant.get("spanning") or [], read_length))
        if any(a.sizing == "weak" for a in alleles):
            reasons.append("few_spanning_reads")
        if any(a.sizing == "at_least" and not a.unspanned for a in alleles):
            reasons.append("allele_longer_than_reads")
        if any(a.unspanned for a in alleles):
            reasons.append("allele_not_spanned")
        if any(c.name != "normal" for a in alleles for c in a.classes):
            reasons.append("expansion_not_validated")
        if mapq0_share is not None and mapq0_share > MAX_MAPQ0_SHARE:
            reasons.append("reads_ambiguously_mapped")
        if locus.ceiling == "low_confidence":
            reasons.append("locus_ceiling")
        if any(a.near_boundary for a in alleles):
            reasons.append("count_convention_uncertain")
        status = "low_confidence" if reasons else "called"
    else:
        status = "no_call"
    finding, expanded = _finding(alleles) if alleles else (None, None)
    others = []
    for comp in locus.components:
        if comp.id != target.id:
            v = (result or {}).get("variants", {}).get(comp.id) or {}
            if v.get("genotype") and status != "no_call":
                others.append(f"{comp.id} ({comp.motif}): {v['genotype']} [{v.get('ci')}]")
    has = status != "no_call"
    return {
        "locus": locus.id, "gene": locus.gene, "disease": locus.disease, "inheritance": locus.inheritance,
        "chrom": locus.chrom, "start_pos": target.start, "end_pos": target.end, "motif": target.motif,
        "gene_motif": locus.gene_motif, "copies": copies, "status": status,
        "reasons": sorted(set(reasons)), "flags": sorted(set(flags)),
        "allele_count": len(alleles) if has else None,
        "repeats": [a.estimate if a.sizing == "exact" else None for a in alleles] if has else None,
        "repeat_min": [a.low for a in alleles] if has else None,
        "repeat_max": [a.high for a in alleles] if has else None,
        "sizing": [a.sizing for a in alleles] if has else None,
        "allele_class": [a.size_class for a in alleles] if has else None,
        "possible_classes": [list(dict.fromkeys(c.name for c in a.classes)) for a in alleles] if has else None,
        "class_terms": [" or ".join(c.term for c in a.classes) for a in alleles] if has else None,
        "finding": finding, "expanded_alleles": expanded, "ranges": ranges_text(locus),
        "spanning_support": [a.spanning for a in alleles] if has else None,
        "reads_spanning": sum(n for _, n in variant.get("spanning") or []),
        "reads_flanking": sum(n for _, n in variant.get("flanking") or []),
        "reads_inrepeat": sum(n for _, n in variant.get("inrepeat") or []),
        "coverage": round(coverage, 2) if isinstance(coverage, int | float) else None,
        "read_length": read_length if isinstance(read_length, int) else None,
        "fragment_length": fragment if isinstance(fragment := (result or {}).get("fragment_length"), int) else None,
        "mapq0_share": mapq0_share,
        "tool_genotype": variant.get("genotype") if has else None,
        "tool_interval": variant.get("ci") if has else None,
        "other_components": others,
        "count_offset": locus.count_offset, "sensitive": locus.sensitive, "sensitive_why": locus.sensitive_why,
        "evidence": locus.evidence, "count_note": locus.count_note, "short_reads": locus.short_reads,
        "notes": list(locus.notes), "sources": list(locus.sources),
        "not_assessed": list(locus.not_assessed) + list(NOT_ASSESSED_ALL),
        "tool": TOOL, "tool_version": version, "panel_version": panel_version,
    }  # fmt: skip


# --- reads at each locus ------------------------------------------------------------------------


def mapq0_shares(reads: Path, loci: tuple[Locus, ...], *, remote_refs: bool) -> dict[str, float | None]:
    """Share of primary reads over each repeat (+-150 bp) that have mapping quality 0. Needs no sequence decoding
    beyond the locus itself."""
    env = _env(remote_refs=remote_refs)
    out: dict[str, float | None] = {}
    for locus in loci:
        region = f"{locus.chrom}:{max(1, locus.components[0].start - 150)}-{locus.components[-1].end + 150}"
        counts = []
        for extra in ([], ["-q", "1"]):
            cmd = ["samtools", "view", "-c", "-F", "0xF04", *extra, "-T", str(REF_FASTA), str(reads), region]
            proc = subprocess.run(cmd, capture_output=True, text=True, env=env, check=False)
            counts.append(int(proc.stdout.strip()) if proc.returncode == 0 and proc.stdout.strip().isdigit() else None)
        total, unique = counts
        out[locus.id] = round((total - unique) / total, 4) if total and unique is not None else None
    return out


# --- the command --------------------------------------------------------------------------------


def call_reads(reads: str | Path, out_dir: Path, sex: str | None, panel: Panel | None = None) -> dict[str, Any]:
    """Size every catalogue repeat in one BAM/CRAM (a path, or a URL that is sliced first). Writes the tool's raw
    output to `out_dir` and returns {"rows", "tool_version", "licence", "input", "seconds"}. Writes nothing to the
    lake, so it also serves validation runs on files outside the sample registry."""
    from ..vcftools import require

    require("samtools")
    panel = panel or load_panel()
    binary = find_tool()
    version = tool_version(binary)
    licence = tool_licence(binary, version)
    t0 = time.time()
    reads = str(reads) if "://" in str(reads) else str(Path(reads).resolve())
    out_dir = out_dir.resolve()
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    offtarget = offtarget_regions(binary, panel.loci)
    flags = [] if offtarget or not any(lc.rare_repeat for lc in panel.loci) else ["no_offtarget_regions"]
    if direct_readable(reads):
        local, how, remote_refs = Path(reads), "direct", False
    else:
        local, slice_flags = make_slice(reads, out_dir, slice_regions(panel.loci, offtarget))
        flags += slice_flags
        how, remote_refs = "slice", True
    tool_sex = sex if sex in ("male", "female") else "female"
    raw = run_tool(binary, local, tool_catalog(panel.loci, offtarget), out_dir, tool_sex, remote_refs=remote_refs)
    parsed = parse_output(json.loads(raw.read_text()))
    shares = mapq0_shares(local, panel.loci, remote_refs=remote_refs)
    rows = []
    for locus in panel.loci:
        copies = expected_copies(sex, locus.chrom, locus.target.start)
        row_flags = list(flags)
        if locus.rare_repeat and locus.id not in offtarget and "no_offtarget_regions" not in row_flags:
            row_flags.append("no_offtarget_regions")
        rows.append(assess_locus(locus, parsed.get(locus.id), copies=copies, mapq0_share=shares.get(locus.id),
                                 flags=row_flags, version=version, panel_version=panel.version))  # fmt: skip
    if how == "slice":
        (out_dir / "slice.bam").unlink(missing_ok=True)
        (out_dir / "slice.bam.bai").unlink(missing_ok=True)
    return {"rows": rows, "tool_version": version, "licence": licence, "input": how,
            "offtarget_loci": sorted(offtarget), "seconds": round(time.time() - t0, 1)}  # fmt: skip


def write_table(sample_id: str, rows: list[dict[str, Any]]) -> Path:
    import duckdb

    out_dir = staging.stage(LAKE / TABLE / f"sample={sample_id}")
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    for row in rows:
        con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [row[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return staging.publish(out_dir) / out.name


def build_repeats(sample: Sample) -> dict[str, Any]:
    """Size the catalogue's repeats for one registered sample; writes the lake table, data/results/repeats/<id>/
    and a `sources` row."""
    from .callable import alignment_header, check_reference, reference_checksums

    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: repeat expansions can only be sized from reads.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    panel = load_panel()
    header = alignment_header(sample.cram)
    chroms = check_reference(header, reference_checksums())
    missing = sorted({lc.chrom for lc in panel.loci} - set(chroms))
    if missing:
        raise RuntimeError(f"The alignment file has no {', '.join(missing)}, where catalogue loci lie.")
    sex = (sample.sex or "").lower() or None
    out_dir = RESULTS / sample.id
    result = call_reads(sample.cram, out_dir, sex if sex in ("male", "female") else None, panel)
    rows = result["rows"]
    write_table(sample.id, rows)
    counts: dict[str, int] = {}
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    summary = {
        "sample": sample.id, "status_counts": counts,
        "loci": [{k: row[k] for k in ("locus", "status", "reasons", "flags", "finding", "allele_class", "sizing")}
                 for row in rows],
        "not_assessed": [{"id": x["id"], "why": _text(x["why"])} for x in panel.not_assessed],
        "tool": TOOL, "tool_version": result["tool_version"], "licence": result["licence"],
        "input": result["input"], "seconds": result["seconds"],
    }  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"repeats_{sample.id}", TABLE, version=f"{TOOL} {result['tool_version']}; panel {panel.version}",
        source=sample.cram, url=TOOL_URL, n_rows=len(rows),
        details={"tool": TOOL, "tool_version": result["tool_version"], "licence": result["licence"],
                 "panel": str(panel.path.name), "panel_version": panel.version, "input": result["input"],
                 "offtarget_loci": result["offtarget_loci"], "status_counts": counts,
                 "not_assessed": [x["id"] for x in panel.not_assessed],
                 "rules": {"min_coverage": MIN_COVERAGE, "min_coverage_one_copy": MIN_COVERAGE_ONE_COPY,
                           "min_spanning": MIN_SPANNING, "max_exact_ci": MAX_EXACT_CI, "min_anchor": MIN_ANCHOR,
                           "max_mapq0_share": MAX_MAPQ0_SHARE},
                 "results_dir": str(out_dir), "seconds": result["seconds"]},
    )  # fmt: skip
    return summary
