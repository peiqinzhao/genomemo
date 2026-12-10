"""Callable regions from a gVCF: where the caller itself says "reference, and I am sure".

A VCF lists differences only. A gVCF from the same run also covers the rest of the genome, as
blocks of positions the caller genotyped as reference, each with a quality and a depth. Where a
sequencing company ships one it is the best answer to "does no record mean reference?", better
than what `genomemo reads callable` can work out from the reads afterwards (numbers below). This
step turns it into the same BED that `genomemo ingest sample` loads as the sample's `callable` table.

Rules (change them here, with a test in tests/test_ingest_gvcf.py)
  reference block  a record whose only ALT is the symbolic "any other allele" (`<NON_REF>`, `<*>`) or
                   `.`. It is callable when FILTER is PASS or empty, every allele of the genotype is 0,
                   GQ >= MIN_GQ, and the block's lowest depth (MIN_DP, else DP) reaches the floor for
                   the copies the person has there: MIN_DP, MIN_DP_HAPLOID where there is one (men:
                   chrX outside the pseudo-autosomal regions, and chrY), MIN_DP_MITO on chrM. These are
                   the floors `genotype.py` and `reads/callable.py` use. A woman has no callable chrY.
                   Without a registered sex chrX and chrY take the two-copy floor. On chrM a block
                   without GQ is judged by FILTER and depth (DRAGEN writes no GQ there).
  ceiling          a block whose depth (DP, else MIN_DP) is above CEILING x the depth expected for its
                   copy number is left out, as in `reads/callable.py`: far too many reads means reads
                   of similar sequences elsewhere were piled onto it. The expected depth is the median
                   over the reference blocks of one autosome. chrM has no ceiling.
  one copy         where the person has one copy, a block the caller is sure of often fails on its lowest
                   depth alone: with half the reads, one dip to 3 or 4 takes a block of a thousand bases
                   with it, although nearly all of them have reads enough (a man's chrX loses a sixth that
                   way). Such blocks are kept apart in `depth_only.bed.gz`, and `genomemo ingest sample`
                   adds the bases of them that `genomemo reads callable` holds too, when that was run:
                   the gVCF says the caller was sure, the reads say which bases had enough of them.
                   Without the reads they stay out. Not done where there are two copies: there the
                   reads would give back 0.14 Mb of 5.5 Mb, and those blocks are the worst of the file.
  variant record   a record that lists a real allele. When the genotype carries an allele other than 0
                   and the record passes the same FILTER, GQ and depth rules (DP), the part of its REF
                   span that a record of the sample's VCF, kept or filtered, also covers is callable.
                   The rest of it is not, and neither is any other variant-shaped record, also where a
                   reference block overlaps it: the caller saw something there, so "no record in the
                   VCF" would not mean reference. (A gVCF record can be longer than its VCF twin: the
                   VCF drops the alleles the genotype does not use and shortens REF with them.)
  same run         the gVCF must describe the same person and run as the VCF, or its confident blocks
                   would vouch for positions the VCF never looked at properly. Of the gVCF's variant
                   records that pass the rules, SAME_RUN_MIN_SHARED must have a VCF record at the same
                   position, and of those SAME_RUN_MIN_SAME_GENOTYPE must carry the same number of
                   non-reference alleles; otherwise nothing is written. (Measured: the true pair 100.0% and
                   99.99%; the same gVCF with a parent's VCF 82% and 74%.)
  sex              read from the depth of chrX and chrY against one autosome and compared with the
                   registry: a clear contradiction stops the run, as in `reads/callable.py`. A sample
                   registered as male whose chrX has X_TWO_COPIES of the autosomal depth or more is refused
                   too, whatever chrY shows: a woman's DRAGEN gVCF writes chrY blocks only where reads of
                   similar sequences land (a public genome: 0.4 Mb at 0.15 of the autosomal depth), so the
                   depths settle on no sex, and the one-copy rules would then take 48 of her 147 Mb of chrX
                   away as "too deep" and halve the depth floor on the rest. A man with two X chromosomes
                   (47,XXY) is refused by the same rule, and the message says so: his chrX fits neither set
                   of rules.
  reference        contig lengths in the gVCF header must be those of this project's GRCh38 FASTA.
  other contigs    decoys, alternate haplotypes and HLA contigs are never read.

What it does not do: this step reads no reads. A chromosome the gVCF has no record on (some pipelines
leave out chrM) is left without regions; `genomemo ingest sample` then takes that chromosome from
`genomemo reads callable` when that was run. It takes chrM from there in any case, whatever this step wrote
for it (why is measured below and in `ingest.sample.callable_sources`). The file must be bgzip-compressed; an index is built under
data/tmp when none lies beside it. An index written by htsjdk (the .tbi GATK ships beside its gVCF) holds no
record counts: the chromosomes with records are then found by one region query each.

Layouts: written against DRAGEN 4.2.7 (`<NON_REF>`, FORMAT GT:AD:DP:GQ:MIN_DP) and checked on it with
real data. Also run on public whole-genome files of three more layouts (numbers under "Other callers"):
DeepVariant 1.10.0 and 0.8.0 (`<*>`; blocks GT:GQ:MIN_DP:PL, no DP; RefCall records, which stay holes;
`./.` blocks), GATK HaplotypeCaller 3.5 (`<NON_REF>`; GQ bands one wide below 60, each block written with
its band's lowest GQ; GT:DP:GQ:MIN_DP:PL; FILTER `.`) with the VCF GenotypeGVCFs 4.0 made from it, and the
same caller's file after ReblockGVCF 4.2.2 (bands 0, 20, 30, 40 written as their lower bound, so GQ >= 20
still means what it says; DP is the median of the merged blocks and there is no MIN_DP, so the floor reads a
median there; low-quality variant records become GQ 0 blocks). All were taken as they are; only the index
GATK writes needed the fallback above. A gVCF without FORMAT/GQ is refused.

How good it is, measured once on the genome `reads/callable.py` was measured on (1000 Genomes HG00465, a
man, 30x, DRAGEN 4.2.7, whose parents are public too) and by the same test: where a parent is homozygous
for an allele the child must carry it, so a child site with no record that the regions call callable is a
false "reference". Autosomes:
                              sites checked   from the reads   this step
  SNV, both parents homozygous      972,172                3           0
  SNV, one parent homozygous      1,228,116            1,184         899
  indel, both parents homozygous    161,541                6           1
  indel, one parent homozygous      278,811              669         179
("One parent" also counts real biology, a parent with one copy deleted, so no method reaches zero.)
  * Which blocks carry the errors (the same sites by the class of the gVCF record): of the SNV sites with
    one homozygous parent and no record in the child (6,283; recounted 2026-12-09), 5,271 lie in blocks that
    fail FILTER, genotype or GQ or where the gVCF holds no record at all, 899 in blocks that pass everything
    (2,639.6 Mb), 84 in blocks that fail on depth alone (5.5 Mb), 10 in blocks above the ceiling (3.8 Mb)
    and 19 inside a variant-shaped record. Per megabase the low-depth blocks are about 44 times and the
    too-deep ones about 8 times worse than the passing ones: both rules earn their cost (0.2% and 0.14%
    of the regions).
  * The one-copy rule, on his chrX outside the pseudo-autosomal regions against his mother (64,160 sites
    she is homozygous for): the gVCF alone 120.2 Mb with 10 false "reference" (3 SNVs, 7 indels); with the
    reads settling the depth-only blocks 144.6 Mb and the same 10; the read-based regions alone 144.5 Mb
    and 20. The depth-only blocks are 25.8 Mb there (7.3 Mb on chrY), and the reads give back 24.4 Mb
    (6.2 Mb): none of the 64,160 sites went unreported inside them. chrY against his father (2,288 sites):
    no false "reference" by any of the three. One mother and son, one father and son.
  * Carried calls: of his 4,575,316 calls that pass FILTER, GQ and depth themselves, 99.98% lie inside
    these regions (95.9% inside the read-based ones, which leave out a position whose well-mapped depth is
    low whatever the call says); of the 409,316 that do not, 1,842 do (259,734).
  * Sites: 2,778.7 Mb from the gVCF alone, 2,809.3 Mb with the reads on chrX and chrY (read-based:
    2,810.7 Mb; 99.2% of those lie inside these and 99.3% of these inside those), in 8.8 million intervals against 0.75 million: the
    `callable` table grows from about 5 MB to 60 MB, and a point lookup stays an ASOF join (0.35 s for every
    ClinVar P/LP site). Of 105,887 ClinVar P/LP alleles with two stars or more (release 2026-11-29, recounted
    2026-12-09), 105,305 are callable (read-based 105,603): the gVCF route is the stricter one, and what it
    drops are mostly blocks the caller itself was not sure of.
  * Same run: see the rule above. Two runs gave the same BED.
A woman's genome (his mother's own files, same caller, 2026-12-10): chrX with two copies goes by the autosomal
rules, and her son's one X tests them. Of the 93,206 alleles he carries on chrX outside the pseudo-autosomal
regions with a confident call (78,120 SNVs, 15,086 indels), she has no record on a callable site, a false
"reference", at 3 (1 SNV, 2 indels); 90 are unknown and 52 show another allele at the site. 94.5% of her chrX
outside those regions is callable (his, with the reads settling the depth-only blocks: 94.6%). The other
direction, her homozygous alleles in him, gave the 10 of the one-copy rule above again. Her file reads chrX at
0.91 and chrY at 0.09 of the autosomal depth; registered as a man's it was refused by the chrX rule, and nothing
was written. No chrY region is written for a woman: her VCF holds 3,459 records there, every one with the
caller's own PloidyConflict filter. One mother and son.
Not measured by this test: any caller but DRAGEN 4.2.7, any other depth.

The whole pipeline on these regions and on the read-based ones (same genome, 2026-12-09; every result table
compared row by row):
  * Time: the steps took what they take on the read-based table (ancestry 40 s, polygenic scores about 3
    minutes, everything after the read steps and this one 6 minutes; peak memory 1.8 GB).
  * Unchanged: the rows of the clinical screen, the carrier statuses, the traits, the statuses of the polygenic
    scores, the structural-variant leads and every read-based module. One lead moved from check to carrier: a
    90-base deletion whose span these regions hold whole (it is the caller's own passing record) and the
    read-based ones had a one-base hole in.
  * Stricter, and visibly so: of PharmCAT's 1,226 positions, 4 (in three genes) lie on bases that DRAGEN gives
    GQ 0 (FILTER LowGQ), although every read over them (23 to 35, all at a mapping quality of 20 or more) shows
    the reference base, bar one read at one of them. They are `unknown` on this route, so two of those genes
    come out `incomplete` and one `ambiguous`, where the read-based regions had every gene called. Such bases
    come one to a few at a time between passing ones, through whole stretches; they are much
    of why this route has 12 times the intervals.
  * The rule stays as it is, and why was measured on the trio (2026-12-09; the per-site table is under
    data/results/gvcf_gq_validation). The bases this route leaves out for GQ alone and the read-based regions
    hold are 17.5 Mb (0.62% of the regions; 9.7 Mb of them at GQ 0). Counting them callable adds 341 false
    "reference" SNVs and 392 indels where one parent is homozygous, to the 899 and 179 above: 19.5 and 22.4
    per Mb against 0.34 and 0.07 inside the regions, 57 and 330 times as dense. No part of them comes near:
    outside the `tandem_repeats` stretches 7.6 and 3.3 per Mb (11.0 Mb); GQ 1-19 outside them 3.8 and 0.8
    (5.1 Mb, none of the 4 positions); GQ 0 outside them 10.9 and 4.9 (5.9 Mb, all 4). Short runs are no
    better than long ones. So the caller's GQ 0 means something even where a pileup looks clean, and the 4
    positions stay unknown.
  * What is done with them instead (2026-12-09): they are kept apart as a hint. This step writes the blocks that
    fail on their genotype quality alone (`low_gq.bed.gz`: an all-reference genotype, enough depth, not too
    deep, FILTER passed or one of GQ_ONLY_FILTERS, never chrM; 19.0 Mb on this genome), `ingest sample` keeps
    what the read-based regions also hold as the table `callable_weak` (17,524,964 bases in 7.5 million
    intervals: the same bases the measurement above counted, reached by other code), and `genotype_sites`
    reads a missing record there as `unknown` with `reference_hint`. PharmCAT is given such a position as
    reference with the doubt kept (`pgx/prepare.py`, `ref_fill_weak`). On this genome 5 of the 1,226 positions
    are such a hint (the 4 above and one at GQ 19); the three genes come out with the diplotypes of the
    read-based run, every gene's status, diplotype and phenotype is the same as there, and the three carry
    `n_ref_weak` and are worded as a hint. Nothing else reads the table: every panel and screen still counts
    such a base as unknown. No truth exists for these three calls beyond the reads themselves.
  * What the trio test counts as an error is partly none: 451 of this route's 899 SNV errors (and 62 of the
    179 indel errors) lie inside a deletion that the child's own structural-variant files call. There the
    "homozygous" parent has one copy, the child inherited the deleted one, and "reference" is right for the
    copy that is left. Without them 448 remain (0.17 per Mb), and the low-GQ bases are about 90 times as dense.
  * A higher GQ floor inside `hard_to_map` stretches, same trio: 40 instead of 20 takes out 9.9 Mb (0.37% of
    the autosomal regions) and with them 206 of the 899 SNV errors and 38 of the 179 indel errors (83 and 6
    of these inside a called deletion), 57 of ClinVar's two-star P/LP alleles and 1 PharmCAT position; 30
    takes 1.5 Mb with 36 and 13; 50 takes 22.5 Mb with 422 and 60, 133 ClinVar alleles and 10 PharmCAT
    positions. Not adopted so far (ROADMAP.md says what is open).
  * The test sees a missed variant only where a parent is confidently homozygous for it: about a third of the
    child's heterozygous calls and four in five of the homozygous ones. A miss that all three share, and a
    new mutation, it cannot see.
  * chrM: these regions had 40 gaps there (79 bases; the read-based ones 2 gaps, 3 bases). The gaps are the
    `weak_evidence` reference blocks of DRAGEN's mitochondrial caller (40 blocks, 72 bases) and its filtered
    variant records. Of the blocks, 33 had under a tenth of non-reference reads by the caller's own count, 4 lay
    beside an insertion or deletion that the VCF calls (the non-reference reads are that call), and 3 showed
    under 2% of other bases in a pileup at base quality 20: none hides a base at 10% of the reads, which is what
    the chrM modules need to know. With these regions a position that the maternal haplogroup's definition
    needs cannot be read, and 40 gaps are above the limit of the rule that reads many gaps as two people's DNA,
    which lowers MT-RNR1 and the maternal line to low_confidence. Hence two rules. `ingest sample` takes chrM from the read-based regions whenever
    they hold any of it, and the chrM modules count gaps only in regions made from the reads
    (`ingest.sample.callable_origin`). With both, the chrM results are the read-based ones again. A gVCF with
    no CRAM keeps its gaps (a position there is unknown), and the mixture check by gaps is not made.

Other callers, measured by a different test (2026-12-09), which cannot be set beside the one above: the
alleles of a GIAB v4.2.1 benchmark (chr1-22) that lie inside its benchmark regions and inside these regions
and that the VCF does not carry, i.e. a false "reference" as `genotype_sites` reports it, per Mb of
benchmark sequence covered. Five pairs of public files, two people (a woman with four of them; 30-35x of
short reads), so the caller is not the only thing that differs; DeepVariant 0.8.0 and DRAGEN read the same
sequencing data. For DeepVariant 0.8.0 and the reblocked file no VCF was published, and the VCF was made from
the gVCF's own variant records:
                                false "reference" (SNV, indel)   per Mb (SNV, indel)   benchmark covered
  DRAGEN 4.2.7                           640     178                0.26   0.07              99.3%
  DeepVariant 0.8.0                    4,369     743                1.75   0.30              99.5%
  DeepVariant 1.10.0 (the man)         4,551     617                1.81   0.25              99.4%
  GATK HaplotypeCaller 3.5             4,716     700                1.89   0.28              99.4%
  the same, after ReblockGVCF          4,908     756                1.97   0.30              99.4%
  * Nearly all of the difference lies in GIAB's hard-to-map stretches (table `hard_to_map`: 128-134 Mb of
    the covered benchmark): SNVs per Mb there 4.6 for DRAGEN against 30-35 for the others, and outside them
    0.016 against 0.04-0.21. 88-98% of the SNV errors of every caller lie in those stretches. The caller is
    sure there because the reads it kept agree with the reference while the reads of the variant copy were
    placed on the other copy; neither GQ nor depth shows it.
  * GQ: in every file the false "reference" per Mb falls with the block's GQ (DeepVariant 1.10.0: 150, 71,
    3.0 and 0.8 per Mb for GQ 20-29, 30-39, 40-49, 50 and up; DRAGEN 11, 11, 4.3, 0.08; GATK 91, 76, 32,
    0.7; reblocked GATK 99, 77 and 1.2 for 40 and up). The blocks of GQ 20-39 inside the hard-to-map
    stretches are 2.7-4.5 Mb of the benchmark and hold 32-39% of all false "reference" of the DeepVariant and
    GATK files; genome-wide they are 7.7-10.9 Mb of the autosomal regions (DRAGEN 9.9 Mb), so GQ >= 40 there
    would cost 0.3-0.4%. GQ >= 40 everywhere costs 20-31 Mb for 5-15% more. Every file has a band boundary at
    40. Lower floors cost more than they give: GQ 0 or 10 adds 5-9 Mb at about 30 errors per Mb for DRAGEN,
    2.6-4.9 Mb at 230-300 for DeepVariant and GATK's GQ 10, and GQ 0 adds 10.5-10.9 Mb at about 560 in both
    GATK files (in the reblocked one that band also holds the variant records ReblockGVCF judged too weak).
  * Depth: dropping the floor adds 5.0-7.5 Mb at 11-126 errors per Mb; dropping the ceiling adds 3.2-6.8 Mb
    at 1-2 per Mb inside a benchmark (most too-deep stretches lie outside one, so this says little).
    Reading DP (the block's median) instead of MIN_DP: DRAGEN +0.8 Mb and 9 errors, GATK +0.7 Mb and 99
    (140 per Mb). That is what the floor lets in on a reblocked file, which has no MIN_DP: about 2% more
    false "reference" than with a minimum, measured on the GATK file that has both.
  * Variant records whose genotype is all reference (DeepVariant's RefCall, GATK's 0/0): taking those with
    GQ >= 20 and enough depth as reference would add 2.6 Mb at about 50 errors per Mb (DeepVariant) and
    0.7 Mb at 220 (GATK), so they stay holes.
  * Carried calls: of the VCF's autosomal calls that pass FILTER, GQ and depth themselves, 99.89-100.00%
    lie inside these regions.
  * Same run: every true pair 100.0% and 99.99-100.00% (GenotypeGVCFs moved 9 of 4.8 million records and
    changed 14 genotypes); a DeepVariant gVCF with the VCF of the man's son 82.8% and 71.2%, with an
    unrelated woman's 66.6% and 65.3%: both refused. The same person's VCF from another GATK run passes
    (99.7% and 99.96%): the check tells people apart, not runs of one person. Where two such runs disagree
    the variant-record rule leaves the position out (12,909 of the gVCF's passing variant records have no
    VCF record at their position here).
  * Sex: a man's DeepVariant file (chrX written with two copies) reads 0.57 and 0.57, and is refused when
    registered as a woman. The women read 0.92-0.97 on chrX and 0.03-0.16 on chrY; at 0.15-0.16 (DRAGEN,
    DeepVariant 0.8.0) the depths settle on no sex, which the chrX rule above now catches.
  * chrM: the GATK and DeepVariant 0.8.0 files hold none, so chrM is left to `genomemo reads callable`.
  * Size and time (8-core laptop under load, 3 or 4 chromosomes at once): DeepVariant 1.10.0 2,816 Mb in
    11.8 million intervals, 3.7 min; DeepVariant 0.8.0 2,804 Mb, 7.1 million, 2.7 min; DRAGEN 2,791 Mb, 10.1
    million, 15 min; GATK 2,794 Mb, 5.7 million, 23 min for its 8.4 GB file; reblocked 2,796 Mb, 5.5 million,
    2.0 min. Memory 0.2-0.5 GB.

Cost for a 30x genome (193 million records) on an 8-core laptop, measured while other jobs ran: 4.5 and 12
minutes in two runs, six chromosomes at once; this process took 0.35 GB of memory. The work files (about
400 MB) go under data/tmp and are removed unless `--keep-work`.
"""

from __future__ import annotations

import gzip
import itertools
import json
import os
import shlex
import shutil
import subprocess
import time
from array import array
from collections.abc import Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from .. import db
from ..config import CHROMS, DATA, PAR, REF_FASTA, TMP, Sample
from ..genotype import MIN_DP, MIN_DP_HAPLOID, MIN_GQ
from ..vcftools import header_samples, header_tags, require, vcf_header

MIN_DP_MITO = 100  # as in reads/callable.py
CEILING = 2.0  # as in reads/callable.py
SAME_RUN_MIN_SHARED = 0.95
SAME_RUN_MIN_SAME_GENOTYPE = 0.98
SAME_RUN_MIN_RECORDS = 200  # fewer passing variant records than this cannot be judged (a test file, one small contig)
X_TWO_COPIES = 0.8  # chrX depth / autosomal depth from which chrX has two copies (reads/callable.infer_sex: female)
RESULTS = DATA / "results" / "callable_gvcf"
AUTOSOMES = [c for c in CHROMS if c not in ("chrX", "chrY", "chrM")]
DEPTH_PROBE = ["chr20", "chr19", "chr21", "chr22", "chr1"]  # the autosome whose depth stands for all of them: first present
# FILTER values that say nothing but "the genotype quality is low": DRAGEN writes LowGQ on the reference blocks it
# gives GQ 0. A block that fails on such a FILTER alone fails on its genotype quality alone (`low_gq_bed`).
GQ_ONLY_FILTERS = ("LowGQ",)
ORIGIN = "reference blocks of the gVCF (genomemo ingest gvcf)"
REFINED_ORIGIN = ORIGIN + ", with the reads settling the one-copy blocks that fail on their lowest depth alone"


class NotAGvcf(ValueError):
    pass


class DifferentRun(RuntimeError):
    pass


def built_bed(sample_id: str) -> Path:
    """Where `build_callable` writes the BED for a sample."""
    return RESULTS / sample_id / "callable.bed.gz"


def depth_only_bed(sample_id: str) -> Path:
    """One-copy blocks the caller is sure of that fail on nothing but their lowest depth (see `refine_with_reads`)."""
    return RESULTS / sample_id / "depth_only.bed.gz"


def low_gq_bed(sample_id: str) -> Path:
    """The reference blocks that fail on their genotype quality and on nothing else, less everything a
    variant-shaped record spans. Not callable. Where the read-based regions hold such a base as well, a missing
    record is read as a hint of reference (`low_gq_held_by_reads`, table `callable_weak`)."""
    return RESULTS / sample_id / "low_gq.bed.gz"


def summary_path(sample_id: str) -> Path:
    return RESULTS / sample_id / "summary.json"


def built_chroms(sample_id: str) -> list[str] | None:
    """The chromosomes the built BED speaks for (those the gVCF has records on), or None when not built."""
    path = summary_path(sample_id)
    if not path.exists() or not built_bed(sample_id).exists():
        return None
    return list(json.loads(path.read_text()).get("chromosomes") or [])


# --- the file ---------------------------------------------------------------------------------


def chrom_name(contig: str) -> str:
    """The project's name for a contig: 1 -> chr1, MT -> chrM. Names that already start with chr are kept."""
    if contig.startswith("chr"):
        return contig
    return "chrM" if contig in ("MT", "M") else "chr" + contig


def header_contigs(header: str) -> dict[str, tuple[str, int | None]]:
    """{project chromosome: (name in the file, length or None)} for the 25 chromosomes the header declares."""
    out: dict[str, tuple[str, int | None]] = {}
    for line in header.splitlines():
        if not line.startswith("##contig=<"):
            continue
        fields = dict(f.split("=", 1) for f in line[len("##contig=<") : -1].split(",") if "=" in f)
        name = fields.get("ID")
        if name is None:
            continue
        c = chrom_name(name)
        if c in CHROMS and c not in out:
            length = fields.get("length")
            out[c] = (name, int(length) if length and length.isdigit() else None)
    return out


def check_layout(header: str) -> set[str]:
    """The FORMAT tags of a single-sample gVCF. Raises when the file is something else."""
    samples = header_samples(header)
    if len(samples) != 1:
        raise NotAGvcf(f"Expected a single-sample gVCF, found samples: {samples}")
    tags = header_tags(header, "FORMAT")
    alts = header_tags(header, "ALT")
    if not ({"NON_REF", "*"} & alts) and "MIN_DP" not in tags:
        raise NotAGvcf(
            "This file does not look like a gVCF: its header declares neither a <NON_REF> / <*> allele nor "
            "FORMAT/MIN_DP. A plain VCF has no reference blocks to read."
        )
    missing = {"GT", "GQ"} - tags
    if missing:
        raise NotAGvcf(
            f"The gVCF has no FORMAT/{' or FORMAT/'.join(sorted(missing))}: its reference blocks cannot be judged "
            "by these rules (they need a genotype and a genotype quality)."
        )
    return tags


def check_reference(contigs: dict[str, tuple[str, int | None]], fasta: Path = REF_FASTA) -> None:
    """Contig lengths of the header against the project's reference. A header without lengths passes."""
    fai = Path(str(fasta) + ".fai")
    if not fai.exists():
        return
    ref = {line.split("\t")[0]: int(line.split("\t")[1]) for line in fai.read_text().splitlines() if line}
    problems = [f"{c}: length {n} in the gVCF, {ref[c]} in the reference"
                for c, (_, n) in contigs.items() if n is not None and c in ref and n != ref[c]]  # fmt: skip
    if problems:
        raise NotAGvcf(
            "The gVCF was made against a different reference than this project's GRCh38 FASTA:\n  "
            + "\n  ".join(problems[:6])
            + "\nNothing was computed: its positions would not be this project's positions."
        )


def index_of(gvcf: Path) -> Path | None:
    for suffix in (".tbi", ".csi"):
        p = Path(str(gvcf) + suffix)
        if p.exists():
            return p
    return None


def indexed_name(gvcf: Path, work: Path) -> str:
    """What to hand bcftools so that it can jump to a chromosome: the file when an index lies beside it,
    else the file together with an index built under `work` (the raw folder is never written to)."""
    if index_of(gvcf) is not None:
        return str(gvcf)
    idx = work / (gvcf.name + ".csi")
    proc = subprocess.run(["bcftools", "index", "--csi", "-o", str(idx), str(gvcf)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise NotAGvcf(
            f"{gvcf.name} could not be indexed ({proc.stderr.strip()[-300:]}). A gVCF must be compressed with bgzip "
            "(plain gzip will not do): `bgzip -d` it and `bgzip` it again, or ask for the .g.vcf.gz and its .tbi."
        )
    return f"{gvcf}##idx##{idx}"


def contigs_with_records(name: str) -> dict[str, str]:
    """{project chromosome: name in the file} for the chromosomes that hold records, from the index.
    `name` is what `indexed_name` returned.

    An index written by htsjdk (GATK, Picard: the .tbi beside a GATK gVCF) holds no record counts, and
    `bcftools index -s` refuses it; then each chromosome the header declares is asked for its first record."""
    proc = subprocess.run(["bcftools", "index", "-s", name], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        return _contigs_by_query(name, proc.stderr)
    out: dict[str, str] = {}
    for line in proc.stdout.splitlines():
        contig, _, n = (line.split("\t") + ["", ""])[:3]
        if chrom_name(contig) in CHROMS and n.isdigit() and int(n) > 0:
            out[chrom_name(contig)] = contig
    return out


def _contigs_by_query(name: str, why: str) -> dict[str, str]:
    """`contigs_with_records` for an index without record counts: one region query per declared chromosome."""
    path = Path(name.split("##idx##")[0])
    out: dict[str, str] = {}
    for c, (contig, _) in header_contigs(vcf_header(path)).items():
        proc = subprocess.Popen(["bcftools", "query", "-r", contig, "-f", "%POS\\n", name],
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)  # fmt: skip
        assert proc.stdout is not None and proc.stderr is not None
        first = proc.stdout.readline()
        if first.strip():
            out[c] = contig
            proc.kill()
            proc.wait()
            continue
        err = proc.stderr.read()  # to its end before waiting: a full pipe would hold the program back
        if proc.wait() != 0:
            raise RuntimeError(f"The index of {path.name} could not be read ({why.strip()[-300:]}; "
                               f"{err.strip()[-300:]})")  # fmt: skip
    return out


def caller_of(header: str) -> str | None:
    """The program that wrote the file, from its header: `##source` (DRAGEN, GATK 4), else DeepVariant's version
    line, else GATK 3's command line (neither of the last two writes a `##source`)."""
    lines = header.splitlines()
    for line in lines:
        if line.startswith("##source="):
            return line[len("##source=") :]
    for line in lines:
        if line.startswith("##DeepVariant_version="):
            return "DeepVariant " + line.split("=", 1)[1]
    for line in lines:
        if line.startswith("##GATKCommandLine") and "<ID=HaplotypeCaller," in line:
            version = line.split("Version=", 1)[1].split(",", 1)[0].strip('"') if "Version=" in line else "?"
            return "GATK HaplotypeCaller " + version
    return None


def query_format(tags: set[str]) -> str:
    """bcftools query format of one record; FORMAT tags the file lacks come out as '.'."""
    per_sample = "".join(f"\\t%{t}" if t in tags else "\\t." for t in ("GT", "GQ", "DP", "MIN_DP"))
    return f"%CHROM\\t%POS0\\t%END\\t%ALT\\t%FILTER[{per_sample}]\\n"


# --- one pass over the records, in awk --------------------------------------------------------
#
# Nearly 200 million records in a 30x genome: the per-record work is done in awk, and Python sees only the
# merged blocks and the variant records.

_AWK_COMMON = r"""
function chrname(c) { if (c ~ /^chr/) return c; if (c == "MT" || c == "M") return "chrM"; return "chr" c }
# Reads needed at a block: the floor for the copies the person has there; -1 where there is none.
# s is 0-based, e the last position (1-based): the block is [s, e).
function floor_for(c, s, e) {
  if (c == "chrM") return FM
  if (c == "chrX") {
    if (SEX != "male") return F2
    if ((s >= PX1S && e <= PX1E) || (s >= PX2S && e <= PX2E)) return F2
    if (e <= PX1S || (s >= PX1E && e <= PX2S) || s >= PX2E) return F1
    return F2                       # across a boundary: the stricter floor
  }
  if (c == "chrY") return (SEX == "female") ? -1 : ((SEX == "male") ? F1 : F2)
  return F2
}
"""

AWK_CLASSIFY = (
    r"""# Input (tab): contig, start0, end, ALT, FILTER, GT, GQ, DP, MIN_DP   one gVCF record per line, sorted.
# Output per chromosome under OUT: <chrom>.ref.bed (callable reference blocks, neighbours merged),
# <chrom>.var.tsv (start0, end, passes the rules 0|1, GT), <chrom>.dp.bed (one-copy blocks that fail on their
# lowest depth and on nothing else), <chrom>.lq.bed (blocks that fail on their genotype quality and on nothing
# else: all-reference genotype, FILTER passed or one of GQF, depth at the floor, not above the ceiling; never
# chrM) and <chrom>.stats (key, value).
BEGIN {
  FS = OFS = "\t"; split(CHROMS, names, ","); for (i in names) want[names[i]] = 1
  split(GQF, gqnames, ","); for (i in gqnames) gqf[gqnames[i]] = 1
}
"""
    + _AWK_COMMON
    + r"""
function flush_block() { if (have) { print bc, bs, be > ref; have = 0 } }
function finish(   k) {
  flush_block()
  print "records", n_rec > stats; print "reference_records", n_ref > stats; print "variant_records", n_var > stats
  print "callable_reference_bp", ok_bp > stats; print "low_gq_only_bp", lq_bp > stats
  for (k in bp) print "not_callable_bp:" k, bp[k] > stats
  close(ref); close(var); close(dpf); close(lqf); close(stats)
  n_rec = n_ref = n_var = ok_bp = lq_bp = 0; split("", bp)
}
{
  c = chrname($1)
  if (!(c in want)) next
  if (c != cur) {
    if (cur != "") finish()
    cur = c; ref = OUT "/" c ".ref.bed"; var = OUT "/" c ".var.tsv"; dpf = OUT "/" c ".dp.bed"; stats = OUT "/" c ".stats"
    lqf = OUT "/" c ".lq.bed"
    printf "" > ref; printf "" > var; printf "" > dpf; printf "" > lqf
  }
  s = $2 + 0; e = $3 + 0; alt = $4; filt = $5; gt = $6; gq = $7; dp = $8; mdp = $9
  n_rec++
  pass = (filt == "PASS" || filt == ".")
  okq = (gq == ".") ? (c == "chrM") : (gq + 0 >= MINGQ)
  fl = floor_for(c, s, e)
  if (alt == "<NON_REF>" || alt == "<*>" || alt == ".") {
    n_ref++
    d = (mdp == "." ? dp : mdp); d = (d == "." ? -1 : d + 0)
    high = (c != "chrM" && HI2 > 0 && (dp == "." ? d : dp + 0) > ((fl == F1) ? HI1 : HI2))
    allref = (gt ~ /^0([\/|]0)*$/)
    if (fl < 0) why = "no_copy"
    else if (!allref) why = "no_call"
    else if (!pass) why = "filter"
    else if (!okq) why = "low_gq"
    else if (d < fl) why = "low_depth"
    else if (high) why = "high_depth"
    else why = ""
    if (why == "low_depth" && fl == F1 && c != "chrM" && !(HI2 > 0 && dp != "." && dp + 0 > HI1)) print c, s, e > dpf
    if (why != "") {
      # the genotype quality and nothing else: a caller's own name for a low GQ in FILTER counts as that
      if (c != "chrM" && fl >= 0 && allref && (pass || (filt in gqf)) && gq != "." && gq + 0 < MINGQ && d >= fl && !high) {
        print c, s, e > lqf; lq_bp += e - s
      }
      bp[why] += e - s; next
    }
    ok_bp += e - s
    if (have && s <= be) { if (e > be) be = e }
    else { flush_block(); bc = c; bs = s; be = e; have = 1 }
  } else {
    n_var++
    d = (dp == "." ? -1 : dp + 0)
    print s, e, ((fl >= 0 && pass && okq && d >= fl && gt ~ /[1-9]/) ? 1 : 0), gt > var
  }
}
END { if (cur != "") finish() }
"""
)

AWK_DEPTH = (
    r"""# Depth of the reference blocks of one chromosome: bases by depth (capped at 1000), for blocks with any read.
# On chrX and chrY only the part outside the pseudo-autosomal regions counts.
BEGIN { FS = OFS = "\t" }
"""
    + _AWK_COMMON
    + r"""
{
  c = chrname($1); s = $2 + 0; e = $3 + 0; dp = ($8 == "." ? $9 : $8)
  if (!($4 == "<NON_REF>" || $4 == "<*>" || $4 == ".") || dp == "." || dp + 0 <= 0) next
  if ((c == "chrX" || c == "chrY") && !(e <= PX1S || (s >= PX1E && e <= PX2S) || s >= PX2E)) next
  d = (dp + 0 > 1000) ? 1000 : dp + 0
  h[d] += e - s
}
END { for (d in h) print d, h[d] }
"""
)


def _awk_vars(sex: str | None, chrom: str, expected_depth: float | None = None) -> list[str]:
    """`expected_depth`: the depth of a stretch with two copies; None or 0 switches the ceiling off."""
    par = PAR["chrY"] if chrom == "chrY" else PAR["chrX"]
    hi = CEILING * expected_depth if expected_depth else 0
    values = {
        "SEX": (sex or "").lower() if (sex or "").lower() in ("male", "female") else "",
        "F2": MIN_DP, "F1": MIN_DP_HAPLOID, "FM": MIN_DP_MITO, "MINGQ": MIN_GQ, "HI2": hi, "HI1": hi / 2,
        "GQF": ",".join(GQ_ONLY_FILTERS),
        "PX1S": par[0][0] - 1, "PX1E": par[0][1], "PX2S": par[1][0] - 1, "PX2E": par[1][1],
    }  # fmt: skip
    return [x for k, v in values.items() for x in ("-v", f"{k}={v}")]


def _pipeline(name: str, fmt: str, contig: str, awk: list[str], stdout: Path | None) -> None:
    """bcftools query of one contig piped into awk; raises when either fails."""
    query = ["bcftools", "query", "-f", fmt, "-r", contig, name]
    cmd = "set -o pipefail; " + " ".join(shlex.quote(x) for x in query) + " | " + " ".join(shlex.quote(x) for x in awk)
    with open(stdout, "w") if stdout else open(os.devnull, "w") as out:
        proc = subprocess.run(["bash", "-c", cmd], stdout=out, stderr=subprocess.PIPE, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Reading {contig} of the gVCF failed:\n{proc.stderr.strip()[-800:]}")


def median_depth(hist: Path) -> float:
    """Median over bases of a `depth<TAB>bases` histogram; 0.0 when it is empty."""
    rows = sorted((int(a), int(b)) for a, b in (line.split("\t") for line in hist.read_text().splitlines() if line))
    total = sum(n for _, n in rows)
    seen = 0
    for d, n in rows:
        seen += n
        if seen * 2 >= total:
            return float(d)
    return 0.0


def default_jobs() -> int:
    return max(1, min(6, (os.cpu_count() or 4) - 2))


# --- putting the spans together ---------------------------------------------------------------


def merge_spans(spans: Iterable[tuple[int, int]]) -> Iterator[tuple[int, int]]:
    """Sorted [start0, end) spans, joined where they touch or overlap."""
    cur: tuple[int, int] | None = None
    for s, e in spans:
        if e <= s:
            continue
        if cur is not None and s <= cur[1]:
            if e > cur[1]:
                cur = (cur[0], e)
        else:
            if cur is not None:
                yield cur
            cur = (s, e)
    if cur is not None:
        yield cur


def union_sorted(a: Iterable[tuple[int, int]], b: Iterable[tuple[int, int]]) -> Iterator[tuple[int, int]]:
    """Two streams of spans, each sorted by start, as one sorted stream."""
    import heapq

    return heapq.merge(a, b)


def subtract(spans: Iterable[tuple[int, int]], holes: list[tuple[int, int]]) -> Iterator[tuple[int, int]]:
    """Merged sorted spans minus merged sorted holes."""
    k = 0
    n = len(holes)
    for s, e in spans:
        while k < n and holes[k][1] <= s:
            k += 1
        pos = s
        j = k
        while pos < e and j < n and holes[j][0] < e:
            if holes[j][0] > pos:
                yield pos, holes[j][0]
            pos = max(pos, holes[j][1])
            j += 1
        if pos < e:
            yield pos, e


def intersect(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """The parts two lists of merged sorted spans have in common."""
    out: list[tuple[int, int]] = []
    i = j = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo < hi:
            out.append((lo, hi))
        if a[i][1] <= b[j][1]:
            i += 1
        else:
            j += 1
    return out


def dosage(gt: str) -> int:
    """How many alleles of a genotype are not the reference ('.' is not counted)."""
    return sum(1 for a in gt.replace("|", "/").split("/") if a not in ("0", ".", ""))


def vcf_records(vcf: Path) -> dict[str, dict[str, Any]]:
    """Every record of the sample's VCF, kept or filtered, per chromosome and sorted by start:
    `starts` (0-based), `ends`, `reach` (running maximum of the ends), `dosage` and `passed`."""
    import numpy as np

    require("bcftools")
    proc = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS0\t%END\t%FILTER[\t%GT]\n", str(vcf)],
                            stdout=subprocess.PIPE, text=True, bufsize=1 << 20)  # fmt: skip
    by: dict[str, tuple[array, array, array, array]] = {}
    assert proc.stdout is not None
    for line in proc.stdout:
        c, s, e, filt, gt = line.rstrip("\n").split("\t")[:5]
        cols = by.get(c)
        if cols is None:
            cols = by[c] = (array("q"), array("q"), array("b"), array("b"))
        cols[0].append(int(s))
        cols[1].append(int(e))
        cols[2].append(min(dosage(gt), 100))
        cols[3].append(filt in ("PASS", "."))
    if proc.wait() != 0:
        raise RuntimeError(f"bcftools could not read {vcf}")
    out: dict[str, dict[str, Any]] = {}
    for c, (starts, ends, dose, passed) in by.items():
        s_, e_ = np.asarray(starts, dtype=np.int64), np.asarray(ends, dtype=np.int64)
        order = np.argsort(s_, kind="stable")
        out[chrom_name(c)] = {
            "starts": s_[order],
            "ends": e_[order],
            "reach": np.maximum.accumulate(e_[order]),
            "dosage": np.asarray(dose, dtype=np.int8)[order],
            "passed": np.asarray(passed, dtype=np.int8)[order].astype(bool),
        }
    return out


def assemble_chrom(ref_bed: Path, var_tsv: Path, vcf: dict[str, Any] | None) -> tuple[Iterator[tuple[int, int]], dict[str, int]]:
    """The callable [start0, end) spans of one chromosome, as a stream, and the counts behind them.

    Reference blocks, plus what the VCF's records cover of the variant records that pass the rules, minus
    everything else a variant-shaped record spans.
    """
    import numpy as np

    blocks_s, blocks_e = array("q"), array("q")
    with open(ref_bed) as f:
        for line in f:
            _, s, e = line.split("\t")
            blocks_s.append(int(s))
            blocks_e.append(int(e))
    v_s, v_e, v_ok, v_dose = array("q"), array("q"), array("b"), array("b")
    with open(var_tsv) as f:
        for line in f:
            s, e, ok, gt = line.rstrip("\n").split("\t")
            v_s.append(int(s))
            v_e.append(int(e))
            v_ok.append(int(ok))
            v_dose.append(min(dosage(gt), 100))
    vs, ve = np.asarray(v_s, dtype=np.int64), np.asarray(v_e, dtype=np.int64)
    ok = np.asarray(v_ok, dtype=np.int8).astype(bool)
    dose = np.asarray(v_dose, dtype=np.int8)
    n_var = len(vs)
    if vcf is not None and len(vcf["starts"]) and n_var:
        i = np.searchsorted(vcf["starts"], ve, side="left") - 1  # last VCF record starting before the span ends
        covered = (i >= 0) & (vcf["reach"][np.maximum(i, 0)] > vs)
        j = np.minimum(np.searchsorted(vcf["starts"], vs, side="left"), len(vcf["starts"]) - 1)
        same_pos = vcf["starts"][j] == vs
        same_gt = same_pos & (vcf["dosage"][j] == dose)
    else:
        covered = same_pos = same_gt = np.zeros(n_var, dtype=bool)
    keep = ok & covered

    def sorted_spans(starts: Any, ends: Any) -> list[tuple[int, int]]:
        order = np.argsort(starts, kind="stable")
        return list(merge_spans(zip(starts[order].tolist(), ends[order].tolist())))

    in_vcf = sorted_spans(vcf["starts"], vcf["ends"]) if vcf is not None else []
    kept = intersect(sorted_spans(vs[keep], ve[keep]), in_vcf)
    holes = list(subtract(sorted_spans(vs, ve), kept))
    spans = merge_spans(union_sorted(subtract(zip(blocks_s, blocks_e), holes), kept))

    # the other direction, as a figure only: carried calls of the VCF that sit wholly inside a reference block
    calls_in_blocks = 0
    if vcf is not None and len(blocks_s) and len(vcf["starts"]):
        bs, be = np.asarray(blocks_s, dtype=np.int64), np.asarray(blocks_e, dtype=np.int64)
        carried = vcf["passed"] & (vcf["dosage"] > 0)
        cs, ce = vcf["starts"][carried], vcf["ends"][carried]
        k = np.searchsorted(bs, cs, side="right") - 1
        calls_in_blocks = int(((k >= 0) & (be[np.maximum(k, 0)] >= ce)).sum())
    counts = {
        "variant_records": n_var,
        "variant_records_passing": int(ok.sum()),
        "variant_records_kept": int(keep.sum()),
        "passing_not_in_vcf": int((ok & ~covered).sum()),
        "passing_same_position_in_vcf": int((ok & same_pos).sum()),
        "passing_same_genotype_in_vcf": int((ok & same_gt).sum()),
        "vcf_calls_inside_reference_blocks": calls_in_blocks,
    }
    return spans, counts


def depth_only_spans(dp_bed: Path, var_tsv: Path) -> list[tuple[int, int]]:
    """The blocks of one chromosome that the pass kept apart (the one-copy blocks that fail on their lowest
    depth alone, or the blocks that fail on their genotype quality alone), less everything a variant-shaped
    record spans (what is callable of those records is in the regions already)."""
    if not dp_bed.exists():
        return []
    with open(dp_bed) as f:
        blocks = list(merge_spans((int(s), int(e)) for _, s, e in (line.split("\t") for line in f)))
    if not blocks:
        return []
    with open(var_tsv) as f:
        variants = sorted((int(a[0]), int(a[1])) for a in (line.split("\t") for line in f))
    return list(subtract(blocks, list(merge_spans(variants))))


def _bed_rows(path: Path, chroms: set[str]) -> dict[str, list[tuple[int, int]]]:
    """The rows of a BED (plain or gzip) on the given chromosomes, as they come (sorted by start in each)."""
    out: dict[str, list[tuple[int, int]]] = {c: [] for c in chroms}
    with (gzip.open(path, "rt") if path.suffix == ".gz" else open(path)) as f:
        for line in f:
            c, s, e = line.split("\t")[:3]
            c = chrom_name(c)
            if c in chroms:
                out[c].append((int(s), int(e)))
    return out


def low_gq_held_by_reads(sample_id: str, reads_bed: Path) -> Iterator[tuple[str, int, int]]:
    """(chromosome, start0, end) of the bases that this route leaves out for the genotype quality alone and that
    the read-based regions hold: enough well-mapped reads, and no allele in them that the VCF leaves unreported.
    Nothing when either file is missing. One chromosome is held in memory at a time (a 30x DRAGEN genome has
    about 10 million such blocks)."""
    low_file = low_gq_bed(sample_id)
    if not low_file.exists() or not reads_bed.exists():
        return
    reads = _bed_rows(reads_bed, set(CHROMS) - {"chrM"})

    def rows() -> Iterator[tuple[str, int, int]]:
        with gzip.open(low_file, "rt") as f:
            for line in f:
                c, s, e = line.split("\t")[:3]
                yield chrom_name(c), int(s), int(e)

    for c, group in itertools.groupby(rows(), key=lambda r: r[0]):
        if not reads.get(c):
            continue
        low = list(merge_spans((s, e) for _, s, e in group))
        for s, e in intersect(low, list(merge_spans(reads[c]))):
            yield c, s, e


def refine_with_reads(sample_id: str, reads_bed: Path, out: Path) -> dict[str, int]:
    """Settle the one-copy blocks that fail on their lowest depth alone, base by base, from the reads.

    Writes to `out` the regions of the chromosomes that have such blocks: the gVCF's own, plus the bases of
    those blocks that the read-based regions (`reads_bed`) hold as well. Returns {chromosome: bases added};
    empty, and nothing written, when there is no such block.
    """
    pending_file = depth_only_bed(sample_id)
    if not pending_file.exists() or not reads_bed.exists():
        return {}
    pending = {c: rows for c, rows in _bed_rows(pending_file, set(CHROMS)).items() if rows}
    if not pending:
        return {}
    own = _bed_rows(built_bed(sample_id), set(pending))
    reads = _bed_rows(reads_bed, set(pending))
    added: dict[str, int] = {}
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        for c in (c for c in CHROMS if c in pending):
            extra = intersect(list(merge_spans(pending[c])), list(merge_spans(reads[c])))
            added[c] = sum(e - s for s, e in extra)
            f.writelines(f"{c}\t{s}\t{e}\n" for s, e in merge_spans(union_sorted(own[c], extra)))
    return added


def same_run(passing: int, same_position: int, same_genotype: int) -> tuple[bool | None, str]:
    """Do the gVCF and the VCF describe one person and one run? (verdict, sentence); None = too few records to say."""
    if passing < SAME_RUN_MIN_RECORDS:
        return None, f"only {passing} passing variant records in the gVCF: too few to compare with the VCF"
    shared = same_position / passing
    agree = same_genotype / same_position if same_position else 0.0
    text = (f"{shared:.1%} of the gVCF's {passing:,} passing variant records have a VCF record at the same position, "
            f"and {agree:.2%} of those carry the same number of non-reference alleles")  # fmt: skip
    return (shared >= SAME_RUN_MIN_SHARED and agree >= SAME_RUN_MIN_SAME_GENOTYPE), text


# --- the command ------------------------------------------------------------------------------


def build_callable(sample: Sample, *, jobs: int | None = None, keep_work: bool = False) -> dict[str, Any]:
    from ..reads.callable import SexMismatch, infer_sex, resolve_sex

    if sample.gvcf is None:
        raise ValueError(f"{sample.id} has no `gvcf` in samples.toml.")
    if not sample.gvcf.exists():
        raise FileNotFoundError(sample.gvcf)
    for tool in ("bcftools", "awk", "bash"):
        require(tool)
    t0 = time.time()
    header = vcf_header(sample.gvcf)
    tags = check_layout(header)
    declared = header_contigs(header)
    check_reference(declared)
    fmt = query_format(tags)

    work = TMP / f"gvcf_{sample.id}"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    programs = {"classify": work / "classify.awk", "depth": work / "depth.awk"}
    programs["classify"].write_text(AWK_CLASSIFY)
    programs["depth"].write_text(AWK_DEPTH)
    jobs = jobs or default_jobs()
    name = indexed_name(sample.gvcf, work)
    present = contigs_with_records(name)
    chroms = [c for c in CHROMS if c in present]
    if not chroms:
        raise NotAGvcf("The gVCF holds no record on chr1..chr22, chrX, chrY or chrM.")

    # Depth first: it gives the ceiling, and the sex, before the floors are applied.
    probe = next((c for c in DEPTH_PROBE if c in present), next((c for c in AUTOSOMES if c in present), None))

    def measure(c: str) -> tuple[str, float]:
        out = work / f"{c}.depth"
        _pipeline(name, fmt, present[c], ["awk", *_awk_vars(None, c), "-f", str(programs["depth"])], out)
        return c, median_depth(out)

    with ThreadPoolExecutor(max_workers=min(jobs, 3)) as pool:
        med = dict(pool.map(measure, [c for c in (probe, "chrX", "chrY") if c is not None and c in present]))
    auto = med.get(probe) if probe else None
    registered = (sample.sex or "").lower() or None
    depth: dict[str, Any] = {"autosome": probe, "autosomal_median": auto or None, "x_ratio": None, "y_ratio": None}
    if auto and "chrX" in med:
        depth["x_ratio"] = round(med["chrX"] / auto, 3)
        depth["y_ratio"] = round(med.get("chrY", 0.0) / auto, 3)
    inferred = infer_sex(depth["x_ratio"], depth["y_ratio"])
    try:
        sex = resolve_sex(registered, inferred, depth["x_ratio"], depth["y_ratio"])
    except SexMismatch as e:
        raise SexMismatch(str(e).replace("the reads look", "the gVCF looks")) from None
    if sex == "male" and depth["x_ratio"] is not None and depth["x_ratio"] >= X_TWO_COPIES:
        raise SexMismatch(
            f"The sample is registered as male, but chrX in the gVCF has {depth['x_ratio']} of the autosomal depth: two "
            f"copies, not one (chrY {depth['y_ratio']}). Check that the files belong to this sample and correct `sex` in "
            "samples.toml. Nothing was written: the one-copy rules would halve the depth floor on chrX and cut away "
            "every block deeper than one copy's. (A man who does have two X chromosomes, 47,XXY, is refused as well: "
            "the one-copy rules do not fit his chrX and this project has no other rule for it.)"
        )
    t_depth = time.time()

    def classify(chrom: str) -> None:
        awk = ["awk", "-v", f"OUT={work}", "-v", "CHROMS=" + ",".join(CHROMS), *_awk_vars(sex, chrom, auto)]
        _pipeline(name, fmt, present[chrom], [*awk, "-f", str(programs["classify"])], None)

    # the largest chromosomes first, so the pool is never left with one long job at the end
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(classify, sorted(chroms, key=lambda c: -(declared.get(c, (c, 0))[1] or 0))))
    chroms = [c for c in chroms if (work / f"{c}.stats").exists()]
    t_pass = time.time()

    vcf = vcf_records(sample.vcf)
    out_dir = RESULTS / sample.id
    out_dir.mkdir(parents=True, exist_ok=True)
    bed = built_bed(sample.id)
    tmp_bed = bed.with_suffix(".tmp.gz")
    pending_bed = depth_only_bed(sample.id)
    tmp_pending = pending_bed.with_suffix(".tmp.gz")
    low_bed = low_gq_bed(sample.id)
    tmp_low = low_bed.with_suffix(".tmp.gz")
    per_chrom: dict[str, dict[str, Any]] = {}
    with (gzip.open(tmp_bed, "wt", compresslevel=4) as out, gzip.open(tmp_pending, "wt", compresslevel=4) as out_pending,
          gzip.open(tmp_low, "wt", compresslevel=4) as out_low):  # fmt: skip
        for c in chroms:
            spans, counts = assemble_chrom(work / f"{c}.ref.bed", work / f"{c}.var.tsv", vcf.get(c))
            n = bp = 0
            for s, e in spans:
                out.write(f"{c}\t{s}\t{e}\n")
                n += 1
                bp += e - s
            pending = depth_only_spans(work / f"{c}.dp.bed", work / f"{c}.var.tsv")
            out_pending.writelines(f"{c}\t{s}\t{e}\n" for s, e in pending)
            low = depth_only_spans(work / f"{c}.lq.bed", work / f"{c}.var.tsv")
            out_low.writelines(f"{c}\t{s}\t{e}\n" for s, e in low)
            stats = dict(line.split("\t") for line in (work / f"{c}.stats").read_text().splitlines() if line)
            per_chrom[c] = {
                "intervals": n, "callable_bp": bp, "depth_only_bp": sum(e - s for s, e in pending),
                "low_gq_only_bp": sum(e - s for s, e in low), **counts,
                "records": int(stats.get("records", 0)), "reference_records": int(stats.get("reference_records", 0)),
                "not_callable_bp": {k.split(":", 1)[1]: int(v) for k, v in stats.items() if k.startswith("not_callable_bp:")},
            }  # fmt: skip

    def total(key: str) -> int:
        return sum(v[key] for v in per_chrom.values())

    verdict, sentence = same_run(total("variant_records_passing"), total("passing_same_position_in_vcf"),
                                 total("passing_same_genotype_in_vcf"))  # fmt: skip
    if verdict is False:
        tmp_bed.unlink(missing_ok=True)
        tmp_pending.unlink(missing_ok=True)
        tmp_low.unlink(missing_ok=True)
        if not keep_work:
            shutil.rmtree(work, ignore_errors=True)
        raise DifferentRun(
            f"The gVCF and the VCF of {sample.id} do not look like one person and one run: {sentence} "
            f"(needed: {SAME_RUN_MIN_SHARED:.0%} and {SAME_RUN_MIN_SAME_GENOTYPE:.0%}). Nothing was written: the gVCF's "
            "confident blocks would vouch for positions this VCF may never have genotyped. Check `gvcf` in samples.toml."
        )
    tmp_bed.replace(bed)
    tmp_pending.replace(pending_bed)
    tmp_low.replace(low_bed)

    reasons: dict[str, int] = {}
    for v in per_chrom.values():
        for k, n in v["not_callable_bp"].items():
            reasons[k] = reasons.get(k, 0) + n
    version = subprocess.run(["bcftools", "--version"], capture_output=True, text=True, check=False).stdout.splitlines()
    summary = {
        "sample": sample.id,
        "method": ORIGIN,
        "tool": version[0] if version else "bcftools",
        "caller": caller_of(header),
        "rules": {"min_gq": MIN_GQ, "min_dp": MIN_DP, "min_dp_one_copy": MIN_DP_HAPLOID, "min_dp_mito": MIN_DP_MITO,
                  "ceiling": CEILING,
                  "same_run": {"min_shared": SAME_RUN_MIN_SHARED, "min_same_genotype": SAME_RUN_MIN_SAME_GENOTYPE}},
        "index_beside_file": index_of(sample.gvcf) is not None,
        "depth": depth,
        "sex": {"registered": registered, "from_gvcf": inferred, "used": sex},
        "chromosomes": chroms,
        "chromosomes_without_records": [c for c in CHROMS if c not in chroms],
        "callable_bp": total("callable_bp"),
        "intervals": total("intervals"),
        "not_callable_reference_bp": reasons,
        "depth_only_bp": total("depth_only_bp"),
        "low_gq_only_bp": total("low_gq_only_bp"),
        "variant_records": total("variant_records"),
        "variant_records_kept": total("variant_records_kept"),
        "variant_records_left_out": total("variant_records") - total("variant_records_kept"),
        "passing_not_in_vcf": total("passing_not_in_vcf"),
        "vcf_calls_inside_reference_blocks": total("vcf_calls_inside_reference_blocks"),
        "same_run": {"verdict": verdict, "text": sentence,
                     "passing": total("variant_records_passing"),
                     "same_position": total("passing_same_position_in_vcf"),
                     "same_genotype": total("passing_same_genotype_in_vcf")},
        "per_chrom": per_chrom,
        "seconds": round(time.time() - t0),
        "seconds_depth": round(t_depth - t0),
        "seconds_records": round(t_pass - t_depth),
    }
    summary_path(sample.id).write_text(json.dumps(summary, indent=1))
    db.record_source(
        f"callable_gvcf_{sample.id}", "callable", version=summary["tool"], source=sample.gvcf, n_rows=summary["intervals"],
        details={k: summary[k] for k in ("method", "caller", "rules", "depth", "sex", "chromosomes_without_records",
                                         "callable_bp", "not_callable_reference_bp", "depth_only_bp", "low_gq_only_bp",
                                         "variant_records_left_out",
                                         "passing_not_in_vcf", "vcf_calls_inside_reference_blocks", "same_run")},
    )  # fmt: skip
    if not keep_work:
        shutil.rmtree(work, ignore_errors=True)
    return summary
