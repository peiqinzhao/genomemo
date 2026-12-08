"""GBA1 from the reads: Gaucher-disease variants where the pseudogene GBAP1 hides them, and GBA1/GBAP1 copy changes.

GBA1 (glucocerebrosidase; recessive Gaucher disease, and heterozygous variants raise the risk of Parkinson's
disease) has a pseudogene, GBAP1, about 16 kb downstream. Over exons 9-11 the two are 98% identical, and the
common severe allele p.Leu483Pro (legacy L444P) and the recombinant alleles (RecNciI, RecTL, c.1263del+RecTL)
are GBAP1 sequence copied into GBA1 by gene conversion or by a crossover that deletes or duplicates the 20.6 kb
between the genes. A short-read small-variant VCF misses most of them: reads that carry the GBAP1 bases are
placed on GBAP1. This step calls the locus from the sample's CRAM with Gauchian and stores one row per sample in
the lake table `gba1`; the tool's output and a summary go to data/results/gba1/<sample>/.

Tool
  Gauchian (Illumina; Toffoli, Chen et al. 2022, Commun Biol 5:670, PMID 35794204). CN(GBA1+GBAP1) from read
  depth over the 10 kb between the two homology blocks (chr1:155,220,430-155,230,539), normalised over 3,000
  stable regions of the genome with GC correction; GBA1 copy number at 82 GBA1/GBAP1 differentiating sites;
  then the reads and read pairs over the 10 differentiating sites of exons 9-11 are phased into haplotypes, so a
  GBAP1-like variant is called from linked bases, not from where the aligner put the read. It also counts reads
  at about 100 known ClinVar pathogenic or likely pathogenic GBA1 variants (and the Parkinson's-risk variants
  p.Glu365Lys and p.Thr408Met). Every read counts whatever its mapping quality.
  Found as $GENOMEMO_GAUCHIAN (a checkout, i.e. the folder holding gauchian/gauchian.py, or the package folder),
  then the newest data/tools/gauchian/*/ checkout, then a `gauchian` console script on PATH. It runs under
  $GENOMEMO_GAUCHIAN_PYTHON, else a venv beside the checkout (data/tools/gauchian/venv), else the script's own
  Python, else python3; that Python must import numpy, scipy, statsmodels and pysam. genomemo bundles and
  changes nothing of it; the user installs it as published.
  Licence: the v1.0.2 release (January 2022; the PyPI package 1.0.2) carries GPL-3.0 in its LICENSE.txt. The
  repository's master branch changed the licence to PolyForm Strict 1.0.0 in February 2024 (noncommercial and
  personal use, no redistribution, no changes) without changing what the code does. GPL-3.0 code is run here
  as a separate program, never imported into genomemo. The licence of the installed copy is read from its
  LICENSE file and stored with the result.

Rules (change them here, with a test in tests/test_reads_gba1.py)
  reference   the CRAM must be on this project's GRCh38 (`callable.check_reference`): the stable regions sit on
              every autosome.
  reads       two checks before the tool's answer is used (no_call when one fails):
              ambiguous reads kept: at least MIN_MAPQ0_SHARE of the reads over the exon 9-11 stretch of GBA1
                and of GBAP1 have mapping quality 0. A file filtered by mapping quality would lose the reads
                that fit both copies (see the validation for the shares seen with two aligners).
              no reads on the ALT copy: GRCh38's ALT contig chr1_GL383519v1_alt holds a second copy of the whole
                locus; an aligner that is not ALT-aware can split the reads between it and chr1, and the tool
                counts chr1 only. At most MAX_ALT_SHARE of the reads may lie on it.
  status      called          the tool gave CN(GBA1+GBAP1) and its exon 9-11 haplotypes; coverage MAD <=
                              MAX_MAD (the tool's own threshold, above which it warns that copy numbers may be
                              unreliable); median depth >= MIN_DEPTH (the tool's README: 30x or more, lower
                              coverage "can lead to false calls"); no targeted site with uncalled evidence;
                              every called variant of the pooled list placed on a copy (rule `pooled`).
              low_confidence  a call, but one of those conditions fails (each is a reason): uneven coverage,
                              shallow depth, a targeted variant site where at least UNCALLED_MIN_READS reads
                              and UNCALLED_MIN_SHARE of them show the variant base but the tool called nothing
                              (it leaves a site out silently when its copy-number model cannot decide), or an
                              assembled exon 9-11 stretch that looks like GBA1 but carries a GBAP1 base at a site
                              that names an allele while the tool called no allele (`unresolved_stretches`: its
                              phasing left a possible conversion unresolved). In a gain the extra copy is a
                              hybrid ("a partial duplication of pseudogene sequence merged with a variable part of
                              the gene", Toffoli et al. 2022) and can show such a stretch, so as many stretches as extra
                              copies are taken to be those copies (flag hybrid_stretch_in_gain, status kept); only
                              more than that lowers the status. A conversion on a GBA1 copy of a person with a gain
                              therefore rests on the tool's own calls. Also low_confidence: a called
                              variant of the pooled list that the reads cannot place on GBA1 or GBAP1.
              no_call         no CN(GBA1+GBAP1): the tool then does no variant calling at all (its README); or a
                              read check failed. A no_call row carries no verdict: never "no variant", never
                              "four copies".
  gaucher     none_found | carrier | biallelic | phase_unknown, from the tool's calls. The exon 9-11 alleles come
              phased (the tool's is_carrier / is_biallelic); the other targeted variants are unphased, each listed
              once per called copy. carrier = one Gaucher-causing allele; biallelic = the tool phased two in exons
              9-11, or one variant has two copies (for a variant of the pooled list: two copies that the reads
              place on GBA1); phase_unknown = two or more alleles that the reads cannot place
              on the same or different chromosomes (two hets are never called compound heterozygous here).
              none_found means none of the assessed variants (NOT_ASSESSED says what is not), never "normal".
  pooled      for ten of its targeted variants the tool's list (POOLED_LIST) gives a GBAP1 position beside the GBA1
              one: they lie between chr1:155,235,002 and 155,235,303, where GRCh38's GBA1 and GBAP1 are identical
              for 1.6 kb up to the p.Leu483Pro site, and the tool counts the reads of both positions together. Its
              call then says that some copy carries the variant, not which one, and a GBAP1 copy that carries it
              is no Gaucher allele (validation point 9: both such calls in 3,202 genomes lie on GBAP1). So the
              read pairs that show a called variant of this list are placed (`place_pooled_variants`): a pair
              counts for GBA1 or for GBAP1 by the bases it shows, on either mate, where the two reference copies
              differ within PLACE_REACH of the variant, whatever the aligner did with it. With at least
              PLACE_MIN_FRAGMENTS placed pairs:
                PLACE_SHARE of them or more on GBA1    the call stands;
                PLACE_SHARE of them or more on GBAP1   the variant is on the pseudogene: it leaves `variants` and
                                                       the verdict and is listed in `gbap1_variants` (flag
                                                       variant_on_gbap1; the status is kept);
                in between, the variant called twice   one copy on each: one stays, one goes to `gbap1_variants`.
              Anything else (too few placed pairs, or pairs on both copies for another copy count) leaves the
              call in place and makes the status low_confidence (flag variant_copy_unplaced). When the tool also
              calls an exon 9-11 allele nothing is removed: GBAP1 bases next to the variant may then be that
              conversion on GBA1 itself. `placement` keeps the counts for every placed variant.
  variants    `variants` lists every called variant once per copy, the exon 9-11 ones by the tool's short name
              (L483P, A495P, D448H, c.1263del, RecNciI, RecTL, c.1263del+RecTL), the others by HGVS c. and p.
              names on NM_000157.4. `legacy_names` gives the old protein numbering (minus 39: L483P = L444P,
              N409S = N370S, E365K = E326K, T408M = T369M), which most papers use. `variant_classes`:
              gaucher_pathogenic (the tool's ClinVar P/LP list and the GBAP1-like alleles) | pd_risk_only
              (PD_RISK_ONLY: raise the risk of Parkinson's disease but do not cause Gaucher disease, Toffoli et
              al. 2022). `variant_ids` gives chrom:pos:ref:alt (GRCh38, plus strand) where the tool's data file
              defines one position; the recombinant alleles have several and carry their constituent sites.
  copies      total_cn = CN(GBA1+GBAP1), 4 in most people. cnv: loss (3: the 20.6 kb between the genes deleted
              on one chromosome, which fuses GBA1 to GBAP1) | gain (5 or more: duplicated, a GBA1/GBAP1 hybrid
              stretch added; GBA1 itself stays intact) | none. deletion_in_gene, for a loss: the fusion point lies
              inside GBA1 (a pathogenic fusion allele, e.g. RecNciI) or not (non-pathogenic: the coding sequence
              stays GBA1). A gain is not pathogenic by itself (Toffoli et al. 2022 found gains in 0.6% of
              "Europeans" and 10.8% of "Africans" among controls, and no excess in Parkinson's disease); a
              possible modifying effect is unproven. Six or more copies are flagged high_copy_gain: the exact
              count rests on depth alone and the tool notes that it is noisier there.

Parkinson's disease, a population-level statement (abstracts read, full texts not): across 16 centres in the
Americas, Europe, Israel and Asia (5,691 patients, 4,898 controls), L444P (= L483P) or N370S (= N409S) was found in
15% of Ashkenazi Jewish patients and 3% of controls, and in 3% of other patients and under 1% of other controls;
the odds ratio for any GBA1 mutation was 5.43 (Sidransky et al. 2009, NEJM, PMID 19846850). In Japan, 50 of 534
patients (9.4%) and 2 of 544 controls (0.37%) carried a Gaucher-causing variant, odds ratio 28.0, an imprecise
figure that rests on two controls (Mitsui et al. 2009, Arch Neurol, PMID 19433656). These are odds ratios from
case-control samples: not a personal probability, and no absolute risk without a cited baseline.
`pd_risk_variant` is true when any variant was called: both classes are reported as Parkinson's risk factors
(pd_risk_only ones as milder, Toffoli et al. 2022); it says nothing about the size of the risk.

What it cannot see (NOT_ASSESSED): variants the tool does not target (it calls known variants only; novel or
unlisted variants inside exons 9-11 cannot be called reliably from short reads by any method here, and those
outside the homology are left to the small-variant VCF); the phase between an unphased variant and an exon 9-11
allele; on which chromosome a copy gain sits; deletions of the whole locus or larger rearrangements; deep
intronic and regulatory variants. The result is an inferred genotype from short reads, not a clinical test:
a carrier or biallelic result needs confirmation in a clinical laboratory (long-range PCR and sequencing, MLPA)
before any decision.

Validation (2026-12-06; the per-person answer key stays under data/results/gba_validation/. Every number below is
in tables/summary_counts.tsv there, except point 2 (tables/cmp_hprc_points.tsv) and point 9, and was counted a
second time at acceptance from the module's rows and the truth tables)
  Public 1000 Genomes genomes only. DRAGEN 4.2.7's own GBA call (targeted.json) was read for all 3,202 people
  first, to choose 162: every person with a GBAP1-like exon 9-11 allele or a copy loss in DRAGEN, the 15 people
  of Toffoli et al. 2022 Table 1, 50 East Asians with an HPRC release 2 assembly, point-variant carriers, trio
  members and copy gains. Run: 127 of them on extracts of the DRAGEN 4.2.7 CRAMs (71 East Asian; the locus and
  the tool's 3,000 normalisation regions: the tool gives the same output on such an extract as on the full CRAM),
  and 60 of those also on the New York Genome Center's BWA-MEM CRAMs (28 East Asian). Not run: 35 people chosen
  only for a copy gain in DRAGEN, where agreement with DRAGEN's caller was all there was to learn. Counts are
  people. Status: DRAGEN reads 125 called, 1 low_confidence, 1 no_call; BWA-MEM 58, 1, 1 (the same two people).
  1. Assemblies, copy number and exon 9-11 alleles (independent truth): HPRC release 2 haplotypes, the copies of
     the GBA1/GBAP1 block and their bases at the tool's sites read off the sequence; 60 of 61 people resolved (49
     East Asian), 1 carrier (A495P, not East Asian), 8 with a gain. DRAGEN reads, all 60: CN exact 60/60 (gains
     8/8), the carrier called 1/1, non-carriers called non-carrier 59/59, no no_call or low_confidence. BWA-MEM,
     15 of them (13 East Asian): CN exact 15/15 (gains 2/2), carrier 1/1, non-carriers 14/14.
  2. Assemblies, the tool's 111 other variants (added at acceptance): each variant's window of 20 bases either
     side, with the reference and with the variant base, looked for in both assembled haplotypes; for the three
     variants that are GBAP1's own base (c.115+1G>A, c.475C>T, c.754T>A) a haplotype carries the variant when it
     holds no reference window at all. 3 carriers among the 60: N409S in two people, not East Asian, and
     c.115+1G>A in one East Asian. DRAGEN reads: the three called exactly, no such variant called in the other
     57. BWA-MEM, 15: 1/1 (the East Asian) and 14/14. Seven of 13,431 haplotype-site pairs could not be read
     this way (another difference inside the window).
  3. Toffoli et al. 2022 Table 1 (the tool on the same New York Genome Center data, each call confirmed by
     targeted long reads; chosen because the tool called something, so not a test of what it misses): 15 people
     on both alignments, 1 no_call on both (a gain of three copies), the other 14 exact in CN and exon 9-11
     allele on both (c.1263del+RecTL 2/2, a RecNciI fusion in an East Asian 1/1, non-pathogenic losses 2/2, gains
     9/9).
  4. Long reads at the allele-naming sites (1000 Genomes ONT, 28 people with CN 4 or less, 12 East Asian): no
     long read on GBA1 carried a GBAP1 base there in any of them, and the module called no allele in 28/28
     (BWA-MEM: 4/4). ONT depth is no copy-number truth (it matched assembly or paper CN in 8 of 18).
  5. Aligner: 60 people run on both alignments (28 East Asian): same status 60/60; same CN, variants, verdict
     and flags 59/59 (one no_call in both).
  6. DRAGEN's own caller (the same method family, so agreement, not truth): CN 126/126; exon 9-11 allele 125/126,
     the one difference being low_confidence here (the unresolved-stretch rule), where DRAGEN calls RecNciI in a
     child whose parents carry no such allele by DRAGEN; other variants 124/126, the two differences being
     point 9. Its trios over all 1000 Genomes: CN consistent in 602/602, a child's variant found in a parent 8 of
     9. This module on 9 complete trios: CN consistent 9/9; both children with a variant have it from a parent.
  7. What the plain lookup said at these sites before `genotype.PARALOG_REGIONS`: for 11 people with a conversion
     or point allele in exons 9-11 (paper truth or this module), callable regions + VCF gave `hom_ref` at a site
     of their allele for 4 (every carrier of c.1263del, alone or with RecTL), `unknown` for 5 and the variant
     for 2 (tables/callable_rule_summary.tsv). That is why a missing record in that stretch now reads `unknown`.
  8. Read checks: reads of mapping quality 0 over the two exon 9-11 stretches 18-34% (DRAGEN), 26-38% (BWA-MEM);
     reads on the ALT contig: none on DRAGEN, at most 0.01% on BWA-MEM. A file filtered by mapping quality was
     not tested, only reasoned (the rule's threshold is 5%).
  9. The ten variants counted over both copies (rule `pooled`, added at acceptance after reading the reads
     behind the only two-copy call). DRAGEN's caller reports one of them, c.1504C>T (p.Arg502Cys), in 2 of 585
     East Asians and in nobody else among the 3,202; gnomAD v4.1 has no East Asian copy of it among 44,720
     alleles. Both people were run on both alignments: every placed read pair with the variant lies on GBAP1 (22
     and 35 pairs, none on GBA1) and the pairs on GBA1 show the reference base. Without the rule the module
     called one a carrier and the other biallelic; with it both are none_found with the variant in
     `gbap1_variants`. How well pairs can be placed, on reference-base pairs of 40 people with four copies and no
     call (DRAGEN reads): at least 11 placed pairs per person at each of the ten sites, median share on GBA1 0.42 to 0.48 at
     nine of them (0.5 expected; the tenth, p.Leu483Arg, lies on the base that tells the copies apart and has
     no such control). No true GBA1 carrier of any of the ten was in the data: the branch that keeps a call, and
     the "one copy on each" branch, are tested on synthetic read pairs only.
  Rules set after seeing these people, so not held-out: unresolved_gbap1_like (one family), its exemption for
  gains (two people with assembly or paper truth) and `pooled` (two people). Truth carriers among East Asians:
  one in the assemblies (c.115+1G>A) and the paper's RecNciI fusion. No truth carrier of L483P alone, A495P+L483P
  without a loss, D448H alone, RecTL or a biallelic genotype (the module's remaining calls of L483P, c.1263del,
  E365K and others agree with DRAGEN's caller only). Not checked against a laboratory method on these people.

Cost for a 30x genome, measured on an 8-core laptop: about 45 s and 0.19 GB of RAM for the whole step on the full
CRAM (the tool with one thread; the read checks and the placement under 1 s). On the validation extracts the
tool took 31 to 48 s at the median and at most 3 minutes, with at most 0.34 GB.
Disk: under 1 MB of results per sample; the tool 9 MB and its environment 0.2 GB once (data/tools/).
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

TABLE = "gba1"
RESULTS = DATA / "results" / "gba1"
TOOL = "Gauchian"
TOOL_URL = "https://github.com/Illumina/Gauchian"
TOOLS = DATA / "tools" / "gauchian"
ENV_TOOL = "GENOMEMO_GAUCHIAN"
ENV_PYTHON = "GENOMEMO_GAUCHIAN_PYTHON"
MODULE_FILE = Path("gauchian") / "gauchian.py"  # inside a checkout
MAX_MAD = 0.11  # gauchian.py MAD_THRESHOLD: above it the tool warns that copy numbers may be unreliable
MIN_DEPTH = 30.0  # the tool's README: "designed to work on WGS data with standard depth (30X or higher)"
MIN_MAPQ0_SHARE = 0.05
MAX_ALT_SHARE = 0.05
UNCALLED_MIN_READS = 4
UNCALLED_MIN_SHARE = 0.2
# Placing a variant that the tool counts over GBA1 and GBAP1 together (see "Variants counted over both copies").
POOLED_LIST = "GBA_target_variant_homology_region_38.txt"
PLACE_MIN_FRAGMENTS = 4  # read pairs with the variant whose copy the neighbouring bases tell
PLACE_SHARE = 0.9  # of them on one copy, to say that copy carries it
PLACE_REACH = 600  # bases beyond the variant where a base that tells the copies apart can still be on its mate
HIGH_COPY_GAIN = 6

CHROM = "chr1"
# The exon 9-11 stretch of GBA1 (Gauchian's 10 differentiating sites with ~300 bp each side) and the same stretch
# of GBAP1 (20,627 bp lower; Gauchian's data/GBA_haplotype_38.txt pairs the sites), GRCh38, 1-based, closed.
HOMOLOGY_REGIONS = [(CHROM, 155_234_601, 155_236_200), (CHROM, 155_213_974, 155_215_573)]
# GRCh38's ALT contig over the locus and the chr1 span it replaces (the GRCh38 analysis set's ALT map).
ALT_CONTIG = ("chr1_GL383519v1_alt", 110_268)
ALT_SPAN = (ALT_CONTIG[0], 15_377, 110_268)
CHR1_SPAN = (CHROM, 155_210_381, 155_305_245)

TOOL_HINT = (
    "Gauchian not found. Install the v1.0.2 release (GPL-3.0) into data/tools/ with its own environment:\n"
    "  git clone --depth 1 --branch v1.0.2 https://github.com/Illumina/Gauchian data/tools/gauchian/v1.0.2\n"
    "  uv venv --python 3.13 data/tools/gauchian/venv\n"
    "  uv pip install --python data/tools/gauchian/venv/bin/python numpy scipy statsmodels pysam\n"
    f"or point {ENV_TOOL} at a checkout (and {ENV_PYTHON} at a Python that imports numpy, scipy, statsmodels "
    "and pysam). Licence: v1.0.2 is GPL-3.0; the master branch has been PolyForm Strict 1.0.0 (noncommercial "
    "use, no redistribution) since February 2024."
)

STATUSES = {
    "called": "the tool gave the copy number and the exon 9-11 haplotypes, and the alignment shows no problem",
    "low_confidence": "a call, but coverage is uneven or shallow, or a variant site has reads the tool did not call",
    "no_call": "no copy number, so no variant calling: unsettled, never to be read as no variant or four copies",
}
GAUCHER = {
    "none_found": "none of the assessed Gaucher-causing variants was found (not a statement about the rest)",
    "carrier": "one Gaucher-causing allele: carrier status for a recessive disease",
    "biallelic": "two Gaucher-causing alleles on different chromosomes, or one on both",
    "phase_unknown": "two or more Gaucher-causing alleles whose chromosomes the reads cannot tell apart",
}
FLAGS = {
    "read_check_failed": "the alignment fails a read check (no_call): see `reasons`",
    "uneven_coverage": f"coverage MAD above {MAX_MAD}",
    "low_depth": f"median depth below {MIN_DEPTH:g}x",
    "uncalled_evidence": "a targeted variant site has reads with the variant base that the tool did not call",
    "high_copy_gain": f"{HIGH_COPY_GAIN} or more copies of GBA1+GBAP1: the exact count rests on depth alone",
    "pd_risk_only_variant": "a variant that raises Parkinson's risk without causing Gaucher disease",
    "unresolved_gbap1_like": ("a GBA1-like exon 9-11 stretch carries a GBAP1 base at a site that names an allele, "
                              "the tool called nothing, and no extra copy explains it (low_confidence)"),
    "hybrid_stretch_in_gain": ("a GBA1-like exon 9-11 stretch with a GBAP1 base where an allele is named, no more of "
                               "them than the extra copies of a gain: taken as the extra hybrid copy, though a "
                               "conversion on a GBA1 copy cannot be excluded from these reads"),
    "variant_on_gbap1": ("a variant the tool counts over GBA1 and GBAP1 together was called, and the reads that carry "
                         "it lie on GBAP1: it is in `gbap1_variants` and not counted (see `placement`)"),
    "variant_copy_unplaced": ("such a variant was called and the reads cannot tell which copy carries it "
                              "(low_confidence): it may lie on the pseudogene"),
    "gbap1_like_not_called": ("the tool assembled an exon 9-11 stretch with GBAP1 bases but did not call it: by "
                              "depth it is not one of the two GBA1 copies (expected on an extra copy in a gain)"),
}
# Raise the risk of Parkinson's disease but do not cause Gaucher disease (Toffoli et al. 2022, PMID 35794204:
# "the PD risk alleles p.E365K ... and p.T408M"; p.T408M "is a mild PD risk allele but does not cause GD").
PD_RISK_ONLY = ("c.1093G>A(p.Glu365Lys)", "c.1223C>T(p.Thr408Met)")
# The tool's exon 9-11 alleles as the GBAP1 bases its naming reads (caller/phasing_gba.py: sites 2, 3, 6, 7 of
# data/GBA_haplotype_38.txt), normalised GRCh38 plus-strand alleles. c.1263del (c.1263_1317del, 55 bp) is written
# left-aligned (HGVS shifts it 3': g.155235752_155235806del). The published RecNciI also carries p.Val499= at
# chr1:155235203, which the tool does not use for the name.
VARIANT_SITES = (2, 3, 6, 7)  # positions in the tool's 10-site exon 9-11 strings: A495P, L483P, D448H, c.1263del
_A495P, _L483P, _D448H = "chr1:155235217:C:G", "chr1:155235252:A:G", "chr1:155235727:C:G"
_DEL55 = "chr1:155235749:GGGACTGTCGACAAAGTTACGCACCCAATTGGGTCCTCCTTCGGGGTTCAGGGCAA:G"
RECOMBINANT_SITES = {
    "A495P": [_A495P], "L483P": [_L483P], "D448H": [_D448H], "c.1263del": [_DEL55],
    "RecNciI": [_A495P, _L483P], "RecTL": [_A495P, _L483P, _D448H],
    "c.1263del+RecTL": [_A495P, _L483P, _D448H, _DEL55],
}  # fmt: skip
NOT_ASSESSED = (
    ("variants the tool does not target: it calls known ClinVar pathogenic or likely pathogenic variants and the "
     "GBAP1-like alleles only. Novel or unlisted variants inside exons 9-11 cannot be called reliably from short "
     "reads here; those outside the homology are left to the small-variant VCF"),
    "the phase between an unphased variant and an exon 9-11 allele, and on which chromosome a copy gain sits",
    "deletions of the whole locus and larger rearrangements beyond the GBA1/GBAP1 crossovers",
    "deep intronic and regulatory variants",
)  # fmt: skip


# --- finding and running the tool -------------------------------------------------------------


def _checkout_of(path: Path) -> Path | None:
    """The checkout folder (the one holding gauchian/gauchian.py) for a checkout or package path."""
    for cand in (path, path.parent):
        if (cand / MODULE_FILE).is_file():
            return cand
    return None


def _version_key(name: str) -> tuple:
    return tuple(int(x) if x.isdigit() else -1 for x in re.split(r"[.\-_]", name.lstrip("v")))


def find_tool() -> tuple[Path, Path | None]:
    """(python, checkout) to run the tool with; checkout None means the package is installed in that Python.
    Order: $GENOMEMO_GAUCHIAN, the newest checkout under data/tools/gauchian/, a `gauchian` script on PATH."""
    env = os.environ.get(ENV_TOOL)
    if env:
        checkout = _checkout_of(Path(env))
        if checkout is None:
            raise RuntimeError(f"{ENV_TOOL} points at {env}, which holds no {MODULE_FILE}.\n{TOOL_HINT}")
        return find_python(checkout), checkout.resolve()
    found = sorted((p.parent.parent for p in TOOLS.glob(f"*/{MODULE_FILE}")),
                   key=lambda p: _version_key(p.name), reverse=True)  # fmt: skip
    if found:
        return find_python(found[0]), found[0].resolve()
    script = shutil.which("gauchian")
    if script:
        first = Path(script).read_text(errors="replace").splitlines()[:1]
        shebang = first[0][2:].strip().split()[0] if first and first[0].startswith("#!") else ""
        python = Path(os.environ.get(ENV_PYTHON) or shebang or shutil.which("python3") or "python3")
        return python, None
    raise RuntimeError(TOOL_HINT)


def find_python(checkout: Path) -> Path:
    env = os.environ.get(ENV_PYTHON)
    candidates = [Path(env)] if env else []
    candidates += [checkout / "venv" / "bin" / "python", checkout.parent / "venv" / "bin" / "python"]
    for cand in candidates:
        if cand.is_file():
            return cand
    if env:
        raise RuntimeError(f"{ENV_PYTHON} points at {env}, which does not exist.\n{TOOL_HINT}")
    found = shutil.which("python3")
    if not found:
        raise RuntimeError(TOOL_HINT)
    return Path(found)


def _bootstrap(checkout: Path | None) -> str:
    """The -c program that starts the tool: its own entry point, imported from the checkout when there is one."""
    path = f"sys.path.insert(0, {str(checkout)!r}); " if checkout else ""
    return f"import sys; {path}sys.argv[0] = 'gauchian'; from gauchian.gauchian import run; run()"


def check_python(python: Path, checkout: Path | None) -> None:
    path = f"import sys; sys.path.insert(0, {str(checkout)!r}); " if checkout else ""
    proc = subprocess.run([str(python), "-I", "-c", f"{path}import numpy, scipy, statsmodels, pysam, gauchian"],
                          capture_output=True, text=True, check=False)  # fmt: skip
    if proc.returncode != 0:
        last = proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else "unknown error"
        raise RuntimeError(f"{python} cannot import the tool or its dependencies ({last}).\n{TOOL_HINT}")


def tool_dir(python: Path, checkout: Path | None) -> Path:
    """The installed package folder (holding data/ with the tool's variant lists)."""
    if checkout:
        return checkout / "gauchian"
    proc = subprocess.run([str(python), "-I", "-c", "import gauchian, os; print(os.path.dirname(gauchian.__file__))"],
                          capture_output=True, text=True, check=True)  # fmt: skip
    return Path(proc.stdout.strip())


def _git_tag(checkout: Path) -> str | None:
    """The release tag the checkout sits on, read from its .git files (git itself is not run in a downloaded
    repository). setup.py of v1.0.2 still says 1.0, so it is not used."""
    git = checkout / ".git"
    try:
        head = (git / "HEAD").read_text().strip()
    except OSError:
        return None
    if not re.fullmatch(r"[0-9a-f]{40}", head):
        return None
    tags = []
    packed = git / "packed-refs"
    if packed.is_file():
        last = None
        for line in packed.read_text(errors="replace").splitlines():
            if line.startswith("^") and last and line[1:].strip() == head:
                tags.append(last)  # an annotated tag, peeled to the commit
            parts = line.split()
            last = parts[1] if len(parts) == 2 and parts[1].startswith("refs/tags/") else None
            if last and parts[0] == head:
                tags.append(last)
    for ref in (git / "refs" / "tags").glob("*") if (git / "refs" / "tags").is_dir() else []:
        if ref.is_file() and ref.read_text().strip() == head:
            tags.append(f"refs/tags/{ref.name}")
    names = [t.removeprefix("refs/tags/") for t in tags if re.fullmatch(r"refs/tags/v?\d+(\.\d+)+", t)]
    return names[0].lstrip("v") if names else None


def tool_version(checkout: Path | None, package: Path) -> str:
    """The release, from the checkout's git tag, its folder name (v1.0.2) or the installed package's metadata."""
    if checkout:
        tag = _git_tag(checkout)
        if tag:
            return tag
        m = re.search(r"(\d+\.\d+(?:\.\d+)?)$", checkout.name)
        if m:
            return m.group(1)
    for meta in package.parent.glob("gauchian-*.dist-info/METADATA"):
        m = re.search(r"^Version:\s*(\S+)", meta.read_text(errors="replace"), re.MULTILINE)
        if m:
            return m.group(1)
    return "unknown"


def tool_licence(checkout: Path | None, package: Path) -> str:
    """The licence named by the installed copy's LICENSE file (the release's terms, not the repository's)."""
    folders = [checkout] if checkout else []
    for info in package.parent.glob("gauchian-*.dist-info"):
        folders += [info, info / "licenses"]
    folders.append(package)
    for folder in folders:
        for name in ("LICENSE.txt", "LICENSE", "LICENSE.md"):
            path = folder / name
            if path.is_file():
                return licence_of(path.read_text(errors="replace"), name)
    return "unknown (no LICENSE file beside the tool)"


def licence_of(text: str, name: str = "LICENSE") -> str:
    head = text[:3000]
    if "PolyForm Strict" in head:
        return "PolyForm Strict 1.0.0"
    if "GNU GENERAL PUBLIC LICENSE" in head and "Version 3" in head:
        return "GPL-3.0"
    return f"see {name}"


def _local_env() -> dict[str, str]:
    """htslib finds a contig missing from this project's FASTA only in a local cache, never online. The tool
    reads chr1 and the autosomes, which the FASTA has."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    env = {**os.environ, "REF_PATH": local, "REF_CACHE": local}
    env.pop("VIRTUAL_ENV", None)
    return env


def run_tool(reads: Path, out_dir: Path, prefix: str, python: Path, checkout: Path | None) -> Path:
    """The tool on one CRAM/BAM; returns its JSON. Its log stays beside it under data/."""
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = out_dir / "manifest.txt"
    manifest.write_text(f"{reads.resolve()}\n")
    cmd = [str(python), "-I", "-c", _bootstrap(checkout), "--manifest", manifest.name, "--genome", "38",
           "--prefix", prefix, "--outDir", ".", "--threads", "1", "--reference", str(REF_FASTA.resolve())]  # fmt: skip
    log = out_dir / "gauchian.log"
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=out_dir, env=_local_env(), check=False)
    result = out_dir / f"{prefix}.json"
    if proc.returncode != 0 or not result.exists():
        raise RuntimeError(f"{TOOL} failed (exit {proc.returncode}); see {log}:\n" + log.read_text()[-2000:])
    return result


# --- the tool's variant list ------------------------------------------------------------------


TARGET_LISTS = ("GBA_target_variant_38.txt", "GBA_target_variant_homology_region_38.txt")


def parse_target_list(text: str) -> list[tuple[str, str, int, str, str]]:
    """(name, chrom, pos, ref, alt) from one of the tool's GRCh38 variant lists. Columns: chrom, pos, the variant
    base(s), "GBAP" or the GBAP1 position, the reference base(s), the name; plus strand, VCF-style indels with
    an anchor base but not always trimmed. In the homology-region list the fifth column can name two accepted
    non-variant bases ("A,G": GBA1's and GBAP1's); the first is the reference."""
    out = []
    for line in text.splitlines():
        f = line.split()
        if len(f) < 6 or line.startswith("#") or not f[1].isdigit():
            continue
        out.append((f[5], f[0], int(f[1]), f[4].upper().split(",")[0], f[2].upper()))
    return out


def target_variants(package: Path) -> dict[str, str]:
    """{tool variant name: 'chrom:pos:ref:alt'}, normalised like every allele in the lake (`rsid.normalise`:
    left-aligned and trimmed against this project's FASTA). Raises when an allele does not match the reference,
    which would mean the tool's data and this GRCh38 disagree."""
    from ..genotype import Site
    from ..rsid import normalise

    entries = []
    for name in TARGET_LISTS:
        path = package / "data" / name
        if path.is_file():
            entries += parse_target_list(path.read_text())
    sites = normalise([Site(chrom, pos, ref, alt, name) for name, chrom, pos, ref, alt in entries])
    return {s.site_id: f"{s.chrom}:{s.pos}:{s.ref}:{s.alt}" for s in sites}


_SHORT = re.compile(r"^([A-Z])(\d+)([A-Z=])$")
_AA_POS = re.compile(r"([A-Z][a-z]{2})(\d+)")


def legacy_name(name: str) -> str:
    """The protein change in the old numbering (without the 39-residue signal peptide) that most papers use:
    L483P -> L444P, c.1226A>G(p.Asn409Ser) -> p.Asn370Ser. "" when the name holds no protein position or one
    inside the signal peptide (no legacy number exists there)."""
    m = _SHORT.match(name)
    if m:
        pos = int(m.group(2)) - 39
        return f"{m.group(1)}{pos}{m.group(3)}" if pos > 0 else ""
    if "(p." not in name:
        return ""
    prot = name[name.index("(p.") + 1:].rstrip(")")
    positions = [int(p) for _, p in _AA_POS.findall(prot)]
    if not positions or min(positions) <= 39:
        return ""
    return _AA_POS.sub(lambda m: f"{m.group(1)}{int(m.group(2)) - 39}", prot)


# --- checking the alignment -------------------------------------------------------------------


def _count(reads: Path, regions: list[tuple[str, int, int]], *extra: str) -> int:
    """Primary alignments (no secondary or supplementary) overlapping the regions, each read once."""
    cmd = ["samtools", "view", "-c", "-F", "0x904", *extra, "-T", str(REF_FASTA), str(reads),
           *(f"{c}:{s}-{e}" for c, s, e in regions)]  # fmt: skip
    proc = subprocess.run(cmd, capture_output=True, text=True, env=_local_env(), check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"samtools could not count reads in {reads.name}: {proc.stderr.strip()[-500:]}")
    return int(proc.stdout.strip().splitlines()[-1])


def read_checks(reads: Path, header: dict[str, tuple[int, str]]) -> dict[str, Any]:
    """Reads over the exon 9-11 stretch of GBA1 and GBAP1, the share with mapping quality 0, and the reads on the
    ALT copy of the locus when the file has that contig. Counting needs no ALT sequence."""
    n = _count(reads, HOMOLOGY_REGIONS)
    unique = _count(reads, HOMOLOGY_REGIONS, "-q", "1") if n else 0
    alt_name, alt_len = ALT_CONTIG
    has_alt = alt_name in header and header[alt_name][0] == alt_len
    alt = _count(reads, [ALT_SPAN]) if has_alt else None
    chr1 = _count(reads, [CHR1_SPAN]) if has_alt else None
    return {"homology_reads": n, "mapq0_share": round((n - unique) / n, 4) if n else None,
            "alt_contig": has_alt, "alt_reads": alt,
            "alt_share": round(alt / (chr1 + alt), 5) if alt is not None and chr1 is not None and (chr1 + alt)
            else None}  # fmt: skip


def check_problems(checks: dict[str, Any]) -> list[str]:
    """Why the alignment cannot give unbiased calls (empty when it can)."""
    problems = []
    if not checks.get("homology_reads"):
        return ["there are no reads over exons 9-11 of GBA1 or GBAP1"]
    share = checks.get("mapq0_share")
    if share is not None and share < MIN_MAPQ0_SHARE:
        problems.append(f"only {share:.1%} of the reads over GBA1/GBAP1 exons 9-11 have mapping quality 0 (at least "
                        f"{MIN_MAPQ0_SHARE:.0%} needed): reads that fit both copies seem to have been removed")  # fmt: skip
    alt = checks.get("alt_share")
    if alt is not None and alt > MAX_ALT_SHARE:
        problems.append(f"{alt:.1%} of the reads over the locus lie on the ALT contig {ALT_CONTIG[0]} (at most "
                        f"{MAX_ALT_SHARE:.0%} allowed): the tool counts chr1 only")  # fmt: skip
    return problems


# --- variants counted over both copies --------------------------------------------------------


def parse_pooled_list(text: str) -> dict[str, tuple[int, int, str]]:
    """{name: (GBA1 position, GBAP1 position, variant base)} from the tool's homology-region list: the variants
    whose reads it counts at both positions, because the two copies are identical around them."""
    out = {}
    for line in text.splitlines():
        f = line.split()
        if len(f) >= 6 and f[1].isdigit() and f[3].isdigit() and len(f[2]) == 1:
            out[f[5]] = (int(f[1]), int(f[3]), f[2].upper())
    return out


def pooled_variants(package: Path) -> dict[str, tuple[int, int, str]]:
    path = package / "data" / POOLED_LIST
    return parse_pooled_list(path.read_text()) if path.is_file() else {}


def _reference(chrom: str, start: int, end: int) -> str:
    proc = subprocess.run(["samtools", "faidx", str(REF_FASTA), f"{chrom}:{start}-{end}"], capture_output=True,
                          text=True, env=_local_env(), check=False)  # fmt: skip
    if proc.returncode != 0:
        raise RuntimeError(f"samtools could not read the reference: {proc.stderr.strip()[-300:]}")
    return "".join(proc.stdout.splitlines()[1:]).upper()


def differing_sites(gba1: str, gbap1: str, start: int, around: int) -> dict[int, tuple[str, str]]:
    """{GBA1 position: (GBA1 base, GBAP1 base)} where the two reference stretches differ, read at the same
    offset outwards from `around` and only as far as they still line up (the 55-bp gap of GBAP1 and the end of
    the homology end it: 4 differences within 12 bases)."""
    out: dict[int, tuple[str, str]] = {}
    origin = around - start
    for step in (1, -1):
        recent: list[int] = []
        i = origin + step
        while 0 <= i < min(len(gba1), len(gbap1)):
            if gba1[i] != gbap1[i]:
                recent = [j for j in recent if abs(i - j) < 12] + [i]
                if len(recent) >= 4:
                    for j in recent:
                        out.pop(start + j, None)
                    break
                out[start + i] = (gba1[i], gbap1[i])
            i += step
    return out


def _bases_at(pos: int, cigar: str, seq: str, wanted: set[int]) -> dict[int, str]:
    """Read bases at the wanted reference positions (1-based), from a SAM position, CIGAR and sequence."""
    out: dict[int, str] = {}
    ref, query = pos, 0
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            for want in wanted:
                if ref <= want < ref + n:
                    out[want] = seq[query + want - ref]
            ref += n
            query += n
        elif op in "DN":
            ref += n
        elif op in "IS":
            query += n
    return out


def read_pairs(sam: str, shift: int, wanted: set[int]) -> dict[str, dict[int, set[str]]]:
    """{read pair: {GBA1 position: bases seen}} from SAM lines. A read lying on the GBAP1 stretch is read at the
    homologous positions (`shift` = GBA1 position - GBAP1 position), so both copies share one coordinate."""
    lo, hi = min(wanted), max(wanted)
    pairs: dict[str, dict[int, set[str]]] = {}
    for line in sam.splitlines():
        f = line.split("\t")
        if len(f) < 10 or f[5] == "*" or f[9] == "*":
            continue
        pos = int(f[3])
        on_gbap1 = pos + shift <= hi + 200 and pos + shift + len(f[9]) + 200 >= lo and not (lo - 200 <= pos <= hi + 200)
        local = {w - shift for w in wanted} if on_gbap1 else wanted
        for where, base in _bases_at(pos, f[5], f[9].upper(), local).items():
            pairs.setdefault(f[0], {}).setdefault(where + shift if on_gbap1 else where, set()).add(base)
    return pairs


def place(pairs: dict[str, dict[int, set[str]]], where: int, alt: str,
          sites: dict[int, tuple[str, str]]) -> dict[str, Any]:  # fmt: skip
    """On which copy do the read pairs with the variant lie? A pair counts for GBA1 or for GBAP1 by the bases it
    shows at the sites where the copies differ (the majority; a tie or no site: untyped)."""
    counts = {"gba1": 0, "gbap1": 0, "untyped": 0}
    for seen in pairs.values():
        if seen.get(where) != {alt}:
            continue
        one = sum(seen[p] == {a} for p, (a, _) in sites.items() if p in seen and p != where)
        two = sum(seen[p] == {b} for p, (_, b) in sites.items() if p in seen and p != where)
        counts["gba1" if one > two else "gbap1" if two > one else "untyped"] += 1
    typed = counts["gba1"] + counts["gbap1"]
    if typed < PLACE_MIN_FRAGMENTS:
        verdict = "unplaced"
    elif counts["gba1"] >= PLACE_SHARE * typed:
        verdict = "gba1"
    elif counts["gbap1"] >= PLACE_SHARE * typed:
        verdict = "gbap1"
    else:
        verdict = "both"
    return {**counts, "verdict": verdict}


def place_pooled_variants(reads: Path, called: list[str], pooled: dict[str, tuple[int, int, str]]) -> dict[str, dict[str, Any]]:
    """{variant: {"gba1", "gbap1", "untyped", "verdict"}} for every called variant that the tool counts over both
    copies. verdict: gba1 | gbap1 | both | unplaced."""
    out: dict[str, dict[str, Any]] = {}
    for name in dict.fromkeys(called):
        if name not in pooled:
            continue
        here, there, alt = pooled[name]
        shift = here - there
        lo, hi = here - PLACE_REACH, here + PLACE_REACH
        sites = differing_sites(_reference(CHROM, lo, hi), _reference(CHROM, lo - shift, hi - shift), lo, here)
        wanted = {here, *sites}
        span = (min(wanted) - 150, max(wanted) + 150)
        cmd = ["samtools", "view", "-F", "0xF04", "-T", str(REF_FASTA), str(reads),
               f"{CHROM}:{span[0]}-{span[1]}", f"{CHROM}:{span[0] - shift}-{span[1] - shift}"]  # fmt: skip
        proc = subprocess.run(cmd, capture_output=True, text=True, env=_local_env(), check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"samtools could not read {reads.name}: {proc.stderr.strip()[-500:]}")
        out[name] = {**place(read_pairs(proc.stdout, shift, wanted), here, alt, sites), "sites": len(sites)}
    return out


def apply_placement(parsed: dict[str, Any], placed: dict[str, dict[str, Any]] | None) -> tuple[dict[str, Any], list[str], list[str], list[str]]:
    """(the parsed calls without the copies that lie on GBAP1, those variants, reasons, flags).

    gbap1     every copy is on the pseudogene: the variant leaves the calls (kept in `gbap1_variants`).
    both      called twice with reads on both copies: one copy stays; any other count is unplaced.
    unplaced  too few read pairs reach a base that tells the copies apart: the call stays and is low_confidence.
    When the tool also calls an exon 9-11 allele, GBAP1 bases next to the variant may be that allele's on GBA1, so
    nothing is removed and the variant is unplaced."""
    if not placed:
        return parsed, [], [], []
    others = list(parsed.get("other_variants", []))
    on_gbap1: list[str] = []
    reasons: list[str] = []
    flags: list[str] = []
    converted = any(parsed.get("alleles", []))
    for name, res in placed.items():
        copies = others.count(name)
        if not copies:
            continue
        verdict = res["verdict"]
        count = f"{res['gba1']} read pairs with it on GBA1, {res['gbap1']} on GBAP1"
        if verdict in ("gbap1", "both") and converted:
            verdict = "unplaced"
        if verdict == "both" and copies != 2:
            verdict = "unplaced"
        if verdict == "gbap1":
            others = [v for v in others if v != name]
            on_gbap1.append(name)
        elif verdict == "both":
            others.remove(name)
            on_gbap1.append(name)
        elif verdict == "unplaced":
            reasons.append(f"the tool counts {name} over GBA1 and GBAP1 together, and the reads do not tell which "
                           f"copy carries it ({count})")
            if "variant_copy_unplaced" not in flags:
                flags.append("variant_copy_unplaced")
    if on_gbap1:
        flags.append("variant_on_gbap1")
    return {**parsed, "other_variants": others, "on_gbap1": on_gbap1}, on_gbap1, reasons, flags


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


def _names(v: Any) -> list[str]:
    return [x for x in v.split(",") if x] if isinstance(v, str) else []


def parse_output(data: dict[str, Any]) -> dict[str, Any]:
    """The tool's JSON (one sample, keyed by the file's base name) -> its fields, renamed."""
    if len(data) != 1:
        raise ValueError(f"expected one sample in the {TOOL} output, found {len(data)}")
    (call,) = data.values()
    haps = call.get("haplotypes") if isinstance(call.get("haplotypes"), dict) else None
    del_cn = _int(call.get("deletion_CN"))
    total = _int(haps.get("total_cn")) if haps else None
    # The tool's call: "allele1/allele2", filled only when it finds the sample a carrier or biallelic (its TSV).
    reported = call.get("GBAP1_like_variant_exon9_11")
    alleles = [a for a in reported.split("/") if a] if isinstance(reported, str) else []
    # What its haplotype assembly saw, called or not (a GBAP1-like stretch on an extra copy is not called).
    seen = sorted({v for key in ("variants_allele1", "variants_allele2") for v in (haps or {}).get(key) or []})
    raw = call.get("variant_raw_count") if isinstance(call.get("variant_raw_count"), dict) else {}
    counts = {}
    for name, v in raw.items():
        parts = str(v).split(",")
        if len(parts) == 2 and all(p.strip().lstrip("-").isdigit() for p in parts):
            counts[name] = (int(parts[0]), int(parts[1]))
    full = (haps or {}).get("full_haplotypes") or {}
    return {
        "coverage_mad": _num(call.get("Coverage_MAD")),
        "median_depth": _num(call.get("Median_depth")),
        "deletion_cn": del_cn,
        "deletion_cn_raw": _num(call.get("deletion_CN_raw")),
        "total_cn": total,
        "has_haplotypes": haps is not None,
        "is_carrier": haps.get("is_carrier") if haps and isinstance(haps.get("is_carrier"), bool) else None,
        "is_biallelic": haps.get("is_biallelic") if haps and isinstance(haps.get("is_biallelic"), bool) else None,
        "deletion_in_gene": haps.get("deletion_bp_in_gene") if haps and isinstance(haps.get("deletion_bp_in_gene"), bool)
        else None,
        "alleles": alleles,
        "exon9_11_seen": seen,
        "other_variants": _names(call.get("other_variants")),
        "raw_counts": counts,
        "haplotypes": [str(h) for h in (full.get("full_haplotypes") or [])] if isinstance(full, dict) else [],
        "partial_haplotypes": [str(h) for key in ("hap_5p", "hap_3p") for h in (full.get(key) or [])]
        if isinstance(full, dict) else [],
        "depth_per_site": (haps or {}).get("depth_per_site"),
        "snp_cn": call.get("snp_call") if isinstance(call.get("snp_call"), str) else None,
    }  # fmt: skip


def uncalled_evidence(parsed: dict[str, Any], called: set[str]) -> list[str]:
    """Targeted sites where reads show the variant base but the tool called nothing."""
    out = []
    for name, (alt, ref) in parsed.get("raw_counts", {}).items():
        if name in called:
            continue
        tot = alt + ref
        if alt >= UNCALLED_MIN_READS and tot and alt / tot >= UNCALLED_MIN_SHARE:
            out.append(f"{name}: {alt} of {tot} reads")
    return out


def _gba1_like_with_gbap1_base(hap: str) -> bool:
    """More GBA1 than GBAP1 bases among the sites covered, and a GBAP1 base at a site that names an allele."""
    return hap.count("1") > hap.count("2") and any(hap[i] == "2" for i in VARIANT_SITES)


def _compatible(partial: str, full: str) -> bool:
    """A partial stretch that agrees with a full one wherever it has a base ('x' = site not covered)."""
    return all(a == "x" or a == b for a, b in zip(partial, full, strict=True))


def unresolved_stretches(parsed: dict[str, Any]) -> list[str]:
    """Assembled exon 9-11 stretches that look like GBA1 but carry a GBAP1 base at a site that names an allele
    (`_gba1_like_with_gbap1_base`), when the tool called no exon 9-11 allele. Full stretches come first; a partial
    one (the tool's 5' or 3' pieces) counts only when it fits no full stretch, since a piece of an assembled stretch
    is judged on that stretch's ten sites. A mostly-GBAP1 stretch with GBA1 bases (a conversion into the
    pseudogene) is not counted."""
    if parsed.get("alleles"):
        return []
    full = [h for h in dict.fromkeys(parsed.get("haplotypes", [])) if len(h) == 10]
    out = [h for h in full if _gba1_like_with_gbap1_base(h)]
    for hap in dict.fromkeys(parsed.get("partial_haplotypes", [])):
        if len(hap) == 10 and not any(_compatible(hap, f) for f in full) and _gba1_like_with_gbap1_base(hap):
            out.append(hap)
    return out


def stretch_molecules(stretches: list[str]) -> int:
    """How many copies the stretches stand for at least: each full stretch is one; the partial ones are pieces
    from the 5' side (first site covered) or the 3' side, and a 5' and a 3' piece may be the same copy."""
    full = sum("x" not in h for h in stretches)
    five = sum("x" in h and h[0] != "x" for h in stretches)
    three = sum("x" in h and h[0] == "x" for h in stretches)
    return full + max(five, three)


def interpret(parsed: dict[str, Any], positions: dict[str, str] | None = None) -> dict[str, Any]:
    """Variants, their classes and the Gaucher verdict from the tool's calls (see `gaucher` in the rules)."""
    positions = positions or {}
    homology = [a for a in parsed.get("alleles", []) if a]
    variants: list[str] = []
    for allele in homology:
        variants += allele.split(",")
    variants += parsed.get("other_variants", [])
    classes = ["pd_risk_only" if v in PD_RISK_ONLY else "gaucher_pathogenic" for v in variants]
    ids = [";".join(RECOMBINANT_SITES[v]) if v in RECOMBINANT_SITES else positions.get(v, "") for v in variants]
    if parsed.get("is_biallelic"):
        home = 2
    elif parsed.get("is_carrier"):
        home = 1
    else:
        home = 0
    others = [v for v in parsed.get("other_variants", []) if v not in PD_RISK_ONLY]
    total = home + len(others)
    if total == 0:
        gaucher = "none_found"
    elif total == 1:
        gaucher = "carrier"
    elif (home == 2 and not others) or (home == 0 and len(others) == 2 and len(set(others)) == 1):
        gaucher = "biallelic"
    else:
        gaucher = "phase_unknown"
    return {"variants": variants, "legacy_names": [legacy_name(v) for v in variants], "variant_classes": classes,
            "variant_ids": ids, "gaucher": gaucher, "gaucher_alleles": total,
            "pd_risk_variant": bool(variants)}  # fmt: skip


def classify(parsed: dict[str, Any], problems: list[str] | None = None, placed_reasons: list[str] | None = None,
             placed_flags: list[str] | None = None) -> tuple[str, list[str], list[str]]:  # fmt: skip
    """(status, reasons, flags) from the parsed output, the read-check problems and what `apply_placement` found.
    See the module rules."""
    flags: list[str] = []
    if problems:
        return "no_call", list(problems), ["read_check_failed"]
    if parsed.get("deletion_cn") is None or parsed.get("total_cn") is None:
        reason = "the tool could not call the copy number of GBA1+GBAP1 from depth, so it called no variants"
        return "no_call", [reason], flags
    if not parsed.get("has_haplotypes"):
        return "no_call", ["the tool gave no exon 9-11 haplotypes"], flags
    reasons: list[str] = []
    mad, depth = parsed.get("coverage_mad"), parsed.get("median_depth")
    if mad is not None and mad > MAX_MAD:
        reasons.append(f"coverage is uneven (MAD {mad} > {MAX_MAD})")
        flags.append("uneven_coverage")
    if depth is not None and depth < MIN_DEPTH:
        reasons.append(f"median depth {depth:g} is below {MIN_DEPTH:g}x, the depth the tool was built for")
        flags.append("low_depth")
    called = set(parsed.get("other_variants", [])) | set(parsed.get("on_gbap1", []))  # the latter: called, then placed
    for allele in parsed.get("alleles", []):
        called |= set(allele.split(","))
    seen = uncalled_evidence(parsed, called)
    if set(parsed.get("exon9_11_seen", [])) - called:
        flags.append("gbap1_like_not_called")
    stretches = unresolved_stretches(parsed)
    extra = max((parsed.get("total_cn") or 0) - 4, 0)  # copies beyond two of GBA1 and two of GBAP1
    if stretch_molecules(stretches) > extra:
        beyond = f", more than the {extra} extra cop{'y' if extra == 1 else 'ies'} of the gain explain" if extra else ""
        reasons.append("the reads hold a GBA1-like exon 9-11 stretch with a GBAP1 base where an allele is named "
                       f"({', '.join(stretches)}; sites in the tool's order){beyond}, which the tool did not resolve")
        flags.append("unresolved_gbap1_like")
    elif stretches:
        flags.append("hybrid_stretch_in_gain")
    if seen:
        reasons.append("reads show a targeted variant the tool did not call (" + "; ".join(seen) + ")")
        flags.append("uncalled_evidence")
    if (parsed.get("total_cn") or 0) >= HIGH_COPY_GAIN:
        flags.append("high_copy_gain")
    if any(v in PD_RISK_ONLY for v in parsed.get("other_variants", [])):
        flags.append("pd_risk_only_variant")
    reasons += placed_reasons or []
    flags += placed_flags or []
    return ("low_confidence" if reasons else "called"), reasons, flags


# --- the row ----------------------------------------------------------------------------------

SCHEMA = [
    ("status", "VARCHAR"), ("reasons", "VARCHAR[]"), ("flags", "VARCHAR[]"),
    ("gaucher", "VARCHAR"), ("gaucher_alleles", "INTEGER"), ("pd_risk_variant", "BOOLEAN"),
    ("variants", "VARCHAR[]"), ("legacy_names", "VARCHAR[]"), ("variant_classes", "VARCHAR[]"),
    ("variant_ids", "VARCHAR[]"), ("gbap1_variants", "VARCHAR[]"), ("placement", "VARCHAR[]"),
    ("exon9_11_alleles", "VARCHAR[]"), ("exon9_11_seen", "VARCHAR[]"),
    ("total_cn", "INTEGER"), ("cnv", "VARCHAR"), ("cnv_copies", "INTEGER"), ("deletion_in_gene", "BOOLEAN"),
    ("tool_carrier", "BOOLEAN"), ("tool_biallelic", "BOOLEAN"),
    ("deletion_cn_raw", "DOUBLE"), ("coverage_mad", "DOUBLE"), ("median_depth", "DOUBLE"),
    ("variant_reads", "VARCHAR[]"), ("haplotypes", "VARCHAR[]"), ("snp_cn", "VARCHAR"),
    ("homology_reads", "INTEGER"), ("mapq0_share", "DOUBLE"), ("alt_reads", "INTEGER"), ("alt_share", "DOUBLE"),
    ("not_assessed", "VARCHAR[]"), ("tool", "VARCHAR"), ("tool_version", "VARCHAR"), ("licence", "VARCHAR"),
]  # fmt: skip


def build_row(parsed: dict[str, Any], checks: dict[str, Any], version: str, licence: str = "",
              positions: dict[str, str] | None = None,
              placed: dict[str, dict[str, Any]] | None = None) -> dict[str, Any]:  # fmt: skip
    """One `gba1` row. Verdicts, variants and copy numbers only when the status is not no_call. `placed` is what
    `place_pooled_variants` read for the called variants that the tool counts over both copies."""
    parsed, on_gbap1, placed_reasons, placed_flags = apply_placement(parsed, placed)
    status, reasons, flags = classify(parsed, check_problems(checks), placed_reasons, placed_flags)
    has_call = status != "no_call"
    inter = interpret(parsed, positions) if has_call else {}
    total = parsed.get("total_cn") if has_call else None
    cnv = None if total is None else "loss" if total < 4 else "gain" if total > 4 else "none"
    called = set(inter.get("variants", []))
    reads = [f"{n}: {a},{r}" for n, (a, r) in parsed.get("raw_counts", {}).items() if n in called]
    return {
        "status": status, "reasons": reasons, "flags": flags,
        "gaucher": inter.get("gaucher"), "gaucher_alleles": inter.get("gaucher_alleles"),
        "pd_risk_variant": inter.get("pd_risk_variant"),
        "variants": inter.get("variants", []), "legacy_names": inter.get("legacy_names", []),
        "variant_classes": inter.get("variant_classes", []), "variant_ids": inter.get("variant_ids", []),
        "gbap1_variants": on_gbap1 if has_call else [],
        "placement": [f"{n}: {r['verdict']} ({r['gba1']} read pairs on GBA1, {r['gbap1']} on GBAP1, {r['untyped']} "
                      "untyped)" for n, r in (placed or {}).items()] if has_call else [],
        "exon9_11_alleles": [a for a in parsed.get("alleles", []) if a] if has_call else [],
        "exon9_11_seen": parsed.get("exon9_11_seen", []) if has_call else [],
        "total_cn": total, "cnv": cnv, "cnv_copies": None if total is None else total - 4,
        "deletion_in_gene": parsed.get("deletion_in_gene") if cnv == "loss" else None,
        "tool_carrier": parsed.get("is_carrier") if has_call else None,
        "tool_biallelic": parsed.get("is_biallelic") if has_call else None,
        "deletion_cn_raw": parsed.get("deletion_cn_raw"), "coverage_mad": parsed.get("coverage_mad"),
        "median_depth": parsed.get("median_depth"), "variant_reads": reads,
        "haplotypes": parsed.get("haplotypes", []), "snp_cn": parsed.get("snp_cn"),
        **{k: checks.get(k) for k in ("homology_reads", "mapq0_share", "alt_reads", "alt_share")},
        "not_assessed": list(NOT_ASSESSED), "tool": TOOL, "tool_version": version, "licence": licence,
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
    """GBA1 from one CRAM/BAM on this project's GRCh38. Writes the tool's raw output to `out_dir` and returns
    {"row", "checks", "tool_version", "licence", "seconds"}. Writes nothing to the lake, so it serves
    validation runs on files outside the sample registry too."""
    from .callable import alignment_header, check_reference, reference_checksums

    if not reads.exists():
        raise FileNotFoundError(reads)
    python, checkout = find_tool()
    check_python(python, checkout)
    package = tool_dir(python, checkout)
    version, licence = tool_version(checkout, package), tool_licence(checkout, package)
    t0 = time.time()
    header = alignment_header(reads)
    chroms = check_reference(header, reference_checksums())
    if CHROM not in chroms:
        raise RuntimeError(f"The alignment file has no {CHROM}, where GBA1 and GBAP1 lie.")
    positions = target_variants(package)  # before the tool runs: a list that disagrees with GRCh38 stops here
    if out_dir.exists():
        shutil.rmtree(out_dir)
    raw = run_tool(reads, out_dir, prefix, python, checkout)
    parsed = parse_output(json.loads(raw.read_text()))
    checks = read_checks(reads, header)
    placed = place_pooled_variants(reads, parsed.get("other_variants", []), pooled_variants(package))
    row = build_row(parsed, checks, version, licence, positions, placed)
    return {"row": row, "checks": checks, "tool_version": version, "licence": licence,
            "seconds": round(time.time() - t0)}  # fmt: skip


def build_gba1(sample: Sample) -> dict[str, Any]:
    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: there are no reads to call GBA1 from.")
    out_dir = RESULTS / sample.id
    result = call_reads(sample.cram, out_dir, sample.id)
    row = result["row"]
    write_table(sample.id, row)
    summary = {"sample": sample.id, **{k: row[k] for k in (
        "status", "reasons", "flags", "gaucher", "gaucher_alleles", "pd_risk_variant", "variants", "legacy_names",
        "variant_classes", "gbap1_variants", "placement", "exon9_11_alleles", "total_cn", "cnv", "deletion_in_gene", "coverage_mad",
        "median_depth", "homology_reads", "mapq0_share", "alt_share", "tool", "tool_version")},
        "licence": result["licence"], "seconds": result["seconds"]}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"gba1_{sample.id}", TABLE, version=f"{TOOL} {result['tool_version']}", source=sample.cram, url=TOOL_URL,
        n_rows=1,
        details={"tool": TOOL, "tool_version": result["tool_version"], "licence": result["licence"],
                 "rules": {"max_mad": MAX_MAD, "min_depth": MIN_DEPTH, "min_mapq0_share": MIN_MAPQ0_SHARE,
                           "max_alt_share": MAX_ALT_SHARE, "uncalled_min_reads": UNCALLED_MIN_READS,
                           "uncalled_min_share": UNCALLED_MIN_SHARE, "place_min_fragments": PLACE_MIN_FRAGMENTS,
                           "place_share": PLACE_SHARE},
                 "status": row["status"], "results_dir": str(out_dir), "seconds": result["seconds"]},
    )  # fmt: skip
    return summary
