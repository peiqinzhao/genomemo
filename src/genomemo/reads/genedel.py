"""Whole-gene deletions that a small-variant VCF cannot show: CYP2A6, GSTM1, GSTT1 and UGT2B17, read from
the CRAM.

All four genes are deleted outright on a large share of chromosomes, most of all in East Asians, and all four
sit next to a near-identical paralog that the deletion arises from (CYP2A7, GSTM2, GSTT2/GSTT2B, UGT2B15).
A VCF says nothing about them: a deleted gene has no record, and a record inside the gene says nothing about
how many copies carry it. This step reads depth over segments that lie wholly inside or wholly outside each
deletion, turns the depth into a copy number against stretches of the same locus that no assessed deletion
reaches, and writes one row per sample and gene to the lake table `gene_copies`; the scan and a summary go
to data/results/genedel/<sample>/. No outside tool: samtools only, and `samtools depth` needs no reference
sequence, so the step is offline even for the contig GRCh38 keeps GSTT1 on.

Each of these deletions arose by recombination between the repeats that flank the gene, and the common
allele removes the whole gene, which is why a copy number of the gene's own sequence answers the question
(every PMID here was read as its abstract):
  CYP2A6   an unequal crossover between the 3'-flanking regions of CYP2A6 and CYP2A7, so the breakpoint
           falls at the gene's 3' end; the deletion allele was 15.1% in 96 Chinese subjects against 1.0%
           in 100 Finns (Oscarson 1999, PMID 10217419).
  GSTM1    recombination between two 2.3 kb repeats, one 5 kb upstream of the gene and one 5 kb
           downstream, which are over 99% identical to each other and to the junction they leave, so the
           crossover cannot be placed inside that 2.3 kb; the same junction was found in all 20 null
           alleles of 13 unrelated people, so one allele accounts for most of them (Xu 1998, PMID 9452477).
  GSTT1    54,251 bp between two highly homologous stretches either side of the gene, again one defined
           allele in the population (Sprenger 2000, PMID 10975610).
  UGT2B17  117 kb by non-allelic homologous recombination between 4.9 kb segmental duplications, carried
           in East Asia on a single predominant haplotype (Xue 2008, PMID 18760392).
Partial events do exist, this method does not resolve them, and they come out as a no_call (validation 9.).

GSTT1 is a special case of the reference itself. GRCh38's primary chr22 carries the GSTT1-**deleted**
haplotype: the gene is annotated only on chr22_KI270879v1_alt (NT_187633.1:270,308-278,486), inside a
54,247 bp stretch of that scaffold which has no place on chr22 (the scaffold's own alignment to chr22 joins
its two sides at chr22:24,002,548/24,002,549; Sprenger 2000, PMID 10975610, sequenced the same junction and
gives 54,251 bp). HGNC:4641 records the gene's location as "22q11.23 alternate reference locus", and on
T2T-CHM13v2.0 it is back on the chromosome, so this is a property of GRCh38, not of the gene. Two
consequences: depth over "the GSTT1 region" of primary chr22 is zero for everyone, carrier or not, and a
GSTT1 copy number can only come from reads that the aligner put on the ALT contig, or from the extra depth a
GSTT1-bearing chromosome leaves on the homologous flank around chr22:24.00 Mb. This step uses both. It is
also why a 2,504-genome star-allele survey of the 1000 Genomes data left GSTT1 out altogether, "because it
is located on an alternative contig" (Sherman 2024, PMID 39354004; checked in the open-access full text, PMC11445439).

Method
  depth       samtools depth twice over the regions below (every read, then reads with mapping quality 10 or
              more), summed per segment part. Nothing is written by samtools; no reference sequence is needed,
              so a contig missing from this project's FASTA (the chr22 ALT) can still be read.
  copies      segment depth over the median depth of that gene's control stretches, divided by the segment's
              calibrated depth-ratio per copy (CALIBRATION), minus the copies the segment has whatever the
              gene's state (`base_copies`, 2 for the GSTT1 flank junction and 0 everywhere else). The copy
              number is the integer 0..MAX_COPIES that best fits every fitted segment, scored with a normal
              distribution: SD = the segment's calibrated SD, widened by sqrt(panel depth / this depth) below
              the panel's depth, at least MIN_SIGMA. quality = 4.343 x the log-likelihood margin over the
              next integer (Phred-like: 20 means 100 to 1).
  segments    GRCh38, 1-based, closed, 500 bp boundaries; chosen from the depth profile of 428 public genomes
              so that each lies wholly inside or wholly outside every change seen there (the profile is in
              data/results/genedel_validation/tables/segment_bins.tsv). Fitted segments are uniquely mappable
              (median bin's share of depth from reads with mapping quality 10 or more: 0.99-1.00, lowest
              single bin 0.80), so a file filtered by mapping quality gives the same copy number. The paralog
              segments are not, and are measured only to notice such a file: GSTT2B's 500 bp bins get that
              share 0.000 in every genome tested, because GSTT2 and GSTT2B are identical there whatever a
              person carries, so a file that kept its ambiguous reads always shows a large mapping-quality-0
              share somewhere in the four loci. The largest share over all four loci goes in every row
              (`mapq0_share`), and below MAPQ_SHARE_FLOOR (0.25) the file is flagged `mapq_filtered`. It is
              asked of the file, not of the gene, because how much of a gene is left changes how ambiguous
              its own neighbourhood is (a GSTM1-null chromosome fuses the two flanking repeats, and then
              their reads do become ambiguous).
                CYP2A6   fitted  cyp2a6_3p 40,844,001-40,847,500, cyp2a6_5p 40,848,001-40,849,500
                         (the gene body between the two breakpoint zones: the *4 deletion's left end varies
                         inside the 3' end of the gene, and the CYP2A7-side deletion below starts at the
                         gene's 5' end)
                         reported cyp2a6_exon9 40,842,001-40,843,500 (where *4's left breakpoint falls),
                         cyp2a6_promoter 40,850,501-40,855,500, cyp2a6_intergenic 40,856,001-40,868,000,
                         cyp2a7_5p 40,869,001-40,874,000, cyp2a7 40,876,001-40,880,500
                GSTM1    fitted  gstm1 109,685,501-109,692,000
                         reported gstm2 109,668,001-109,673,000, gstm1_flank_repeat 109,692,501-109,700,000
                GSTT1    fitted  gstt1 (ALT) 268,001-280,000 = the gene body, gstt1_insert_5 (ALT)
                         248,001-255,500 = the same insertion 20 kb away
                         fallback gstt4_junction (chr22) 23,998,001-24,008,000 = the homologous flank,
                         which holds 2 copies plus one per GSTT1 copy (the two bins over the junction
                         itself are left out). It is fitted only when the ALT contig cannot be read, and
                         otherwise is a cross-check (`flank_junction_disagrees`), because an ALT-aware
                         aligner takes some of these reads to the ALT contig and lowers the flank by up to
                         half a copy without touching the gene body.
                         reported gstt2b 23,957,001-23,962,000 (GSTT2B, deleted independently)
                UGT2B17  fitted  ugt2b17_gene 68,540,001-68,570,000, ugt2b17_3p 68,580,001-68,620,000 (inside
                         the deletion but outside the 94%-identical duplication with UGT2B15),
                         ugt2b17_5p 68,530,001-68,538,000
                         reported ugt2b15 68,646,501-68,670,000, ugt2b17_breakpoint 68,505,001-68,512,000
  controls    CYP2A6 chr19:40,780,001-40,835,000 + 40,890,001-40,960,000; GSTM1 chr1:109,600,001-109,665,000
              + 109,716,001-109,800,000 (GSTM2 and GSTM5 left out); GSTT1 chr22:23,600,001-23,750,000 +
              24,030,001-24,180,000 (between the two chr22 ALT regions and past the second);
              UGT2B17 chr4:68,400,001-68,500,000 + 68,672,001-68,700,000. The mean depth over the two
              sides (weighted by their length) is the depth of two copies; the ratio of the two sides is
              the balance check.
  structure   the reported segments say what kind of change it is, and are the reason the CYP2A6 answer is
              not read off the gene alone: a ~31 kb deletion on the CYP2A7 side removes CYP2A6's promoter,
              the region between the two genes and CYP2A7 while leaving the CYP2A6 gene body at two copies.
              A fit that used the region downstream would call those people CYP2A6 one-copy. It is in 5 of
              the 293 people with a long-read assembly (3 American, 2 European, none East Asian) and is
              flagged `cyp2a7_side_deletion` in the cohort scanned here
              (data/results/genedel_validation/tables/cyp2a7_side_deletion.tsv).

Why no outside tool. PyPGx 0.28.0 (MIT), which this project already keeps for a CYP2D6 second opinion,
ships a WGS copy-number model for each of these four genes, and its own GRCh38 regions
(`pypgx create-regions-bed`) put GSTT1 on 22_KI270879v1_alt:267,307-281,486, which is independent
confirmation that the gene can only be read there. It is not used here, for four reasons. Its answer is a
trained classifier's label (WholeDel1, Hybrid1, ...) whose training set the bundle does not record
(`Samples=None` in the model metadata), where this project needs a copy number with a stated uncertainty
and a no_call that is never a number. Its control is a distant gene (VDR on chr12) rather than stretches of
the same locus. Its CYP2A6 window is the whole CYP2A6 + CYP2A7 locus (chr19:40,833,540-40,890,447), so
separating a real CYP2A6 deletion from the CYP2A7-side deletion above rests on what the classifier learned,
while fitting the gene body alone separates them by measurement. And it has no fallback for GSTT1 when the
alignment has no ALT contig. No agreement number against it is claimed either: scoring it would need its
own depth over chr12, which the slices used for the validation do not contain.

Rules (change them here, with a test in tests/test_reads_genedel.py)
  no_call       no copy number is given, and the row is never read as two copies or "no deletion":
                - control depth below MIN_DEPTH (15);
                - the two control sides outside CONTROL_BALANCE (0.80-1.25): a copy-number change next to
                  the gene leaves no reference to measure against;
                - a fitted segment more than NO_CALL_Z (6) SD from the best integer: no whole number of
                  copies explains the depth (a partial deletion, a duplication of part of the gene, or a
                  depth pattern this method does not model);
                - reads on the paralogous ALT contig above ALT_SHARE_NO_CALL (0.25 of the control depth
                  per base): the alignment split the locus between the primary assembly and an ALT contig,
                  so neither depth is the gene's. Both ALT thresholds are argued, not measured: the share
                  is 0.000 in all 549 files tested, DRAGEN's alt-masked graph and ALT-aware BWA-MEM alike,
                  because BWA puts only supplementary alignments on chr4_GL000257v2_alt and this check
                  counts primary, non-duplicate reads;
                - GSTT1 only: neither chr22_KI270879v1_alt nor a usable flank junction could be read;
                - GSTT1 only: no reads at all over the gene while the flank on primary chr22 says it is
                  there (1.5 copies or more above its own two). That is not a deletion but a file whose
                  reads for the gene are missing, which is how an aligner that maps to ALT contigs and then
                  drops them would look. It did not happen in any file tested, and without this rule such a
                  file would read as "both copies deleted".
  low_confidence  a copy number is given; every reason is listed in `reasons`:
                - quality below MIN_QUALITY (20): the next integer fits nearly as well;
                - a fitted segment more than MAX_Z (3.5) SD from the called integer;
                - more than two copies: a duplication. 46 of the 484 genomes scanned carry a CYP2A6 one and
                  15 a GSTM1 one, but no assembly or laboratory truth for a duplication was available, so a
                  gain is a lead, never a result;
                - CYP2A6 with the gene lost but the region downstream of it intact (`deletion_limited_to_gene`):
                  a CYP2A6/CYP2A7 hybrid rather than the plain *4 deletion, which depth cannot tell apart;
                - GSTT1 where the flank junction rounds to a different number from the gene body
                  (`flank_junction_disagrees`): two measurements of one count disagree. 3 of 484 genomes,
                  each within half a copy of the boundary. Where the gene's own segments show no reads at
                  all the rule above makes it a no_call instead;
                - GSTT1 read from the flank junction alone, because the alignment has no
                  chr22_KI270879v1_alt (`gene_not_in_reference`): the number is inferred from the depth of
                  the homologous flank, not from the gene, and with one measurement there is nothing left
                  to cross-check, so the no-whole-number guard above cannot fire;
  called        otherwise. Reads on the paralogous ALT contig between ALT_SHARE_FLAG (0.02) and the
                no_call threshold are a flag, not a lower confidence.
  segment_*     every segment measured, with `segment_fitted` marking the ones this file's copy number was
                actually fitted on (the GSTT1 flank only when the ALT contig could not be read), and
                `segment_copies`, `segment_ratios` and `segment_z` in the same order.
  copies        0, 1, 2, 3 or 4, and `deletion_state` says it in words: two_copies (no sign of the assessed
                deletion) | one_copy_deleted | both_copies_deleted | more_than_two_copies. A no_call row
                carries no number at all.
  flags         structure notes from the reported segments: `cyp2a7_side_deletion` (the CYP2A7-side deletion
                above; it does not change CYP2A6's copy number), `deletion_limited_to_gene`, `cyp2a7_gain`
                (with it: CYP2A7 one copy more, which is what a swap between the two genes looks like),
                `whole_region_deleted` (gene and downstream region lost together: the *4 pattern),
                `duplication`, `gstm2_copy_change` / `ugt2b15_copy_change` / `cyp2a7_copy_change` (that
                paralog away from two copies, which this step does not try to resolve),
                `flank_junction_disagrees` (GSTT1: the chr22 flank gives a different whole number from the
                gene body), `mapq_filtered`, `reads_on_alt_contig`, `gene_not_in_reference`.
  star_alleles  the star-allele reading where a nomenclature exists, with `star_source` naming it and
                `star_meaning` saying what the count does and does not settle. None of the four genes can be
                fully typed from depth: CYP2A6*4 cannot be told from the hybrid alleles, and no
                sub-allele or SNV allele is read here. GSTM1*0, GSTT1*0 and UGT2B17*2 name the deletion only.

Assessed: the whole-gene deletion of each of the four genes, as a copy number of the gene's own sequence,
and the direction of the three structures the calibration panel showed (the *4 pattern, the CYP2A7-side
deletion, a duplication). NOT_ASSESSED lists what the row does not cover: phase (which chromosome carries
what), the SNV alleles of all four genes (they are in the VCF where the gene is present: `genomemo gene`),
which sub-allele of CYP2A6*4, a hybrid's exact structure, partial deletions (none of the four has a
published breakpoint; where the depth shows one the row is a no_call), function (a copy number is not an
enzyme measurement), and mosaicism. What the gene does, and what having none of it means, belongs to the
report, not here; this module answers only "how many copies".

Validation (2026-12-07; the per-sample answer key stays under data/results/genedel_validation/)
  Public genomes only; counts are people, and every count is reproducible from a table under
  data/results/genedel_validation/tables/ (named per item). 3,202 DRAGEN 4.2.7 CNV call files were read
  first to choose a cohort: every genome whose CNV caller put GSTM1, CYP2A6 or UGT2B17 away from two copies
  or left a gap there, plus others enriched for East Asian groups, 18 complete trios and everyone with
  assembly or laboratory truth. Reads: slices of the 1000 Genomes DRAGEN 4.2.7 CRAMs (30x Illumina,
  PCR-free, hg38_alt_masked_graph_v3) for 484 people, 159 of them East Asian, and of the New York Genome
  Center's BWA-MEM CRAMs (GRCh38 full analysis set, ALT contigs present) for 65 people, 61 of them in the
  DRAGEN set and 36 of those East Asian; 549 alignment files in all. The segment coordinates and the rules were chosen while looking at the depth profile of
  428 of these 484, so they are **not** held out; the calibration numbers were fitted without any truth and
  without any other caller's copy number (the integer lattice, 1.), the truth comparisons were run once the
  rules were fixed, and each item below gives the count for the people outside that panel of 428 as well.
  1. Calibration without truth (`segment_calibration.tsv`, `segment_bins.tsv`, `segment_agreement.tsv`).
     The depth-ratio per copy of each segment is the value that puts all 428 ratios closest to an integer
     multiple of itself (a grid search over 0.40-0.65, no labels of any kind). The residual spread around
     that lattice is 0.010-0.013 of a copy for GSTM1, UGT2B17 and GSTT1 and 0.047-0.065 for CYP2A6's two
     short gene segments; the median distance of a person to the nearest whole copy is 0.013 (GSTM1),
     0.009-0.017 (UGT2B17), 0.017-0.018 (GSTT1's two ALT segments) and 0.064-0.094 (CYP2A6). The segments
     of one gene give the same integer in 428/428 (UGT2B17 gene vs 5' flank; GSTT1 gene body vs the second
     ALT segment), 426/428 (UGT2B17 gene vs 3') and 423/428 (CYP2A6 3' vs 5' of the gene body).
  2. Assembly truth (`truth_summary.tsv`, rows assembly_pav and assembly_kmer; the strongest check here:
     long-read phased assemblies, no depth involved). HPRC release 2 and HGSVC3, read two ways.
     a. The published PAV calls on GRCh38_no_alt, 229 people (52 East Asian): CYP2A6 224/224 (truth 3
        people with no copies, 23 with one, 203 with two), GSTM1 224/224 (103, 95, 29), GSTT1 226/226
        (71, 106, 49) and UGT2B17 227/227 (70, 82, 75) agree, with 2-3 people a gene left out as a no_call
        here. CYP2A6 is recomputed from the records so
        that a deletion counts only if it covers the gene body; that changed 5 of 297 published rows, and
        all 5 are the CYP2A7-side deletion. 8 further people agree once a co-located insertion the
        deletion-based count does not add up is taken into account (5 CYP2A6, 3 GSTM1: the module gives
        one copy more, and the 31-mer count in b. gives the module's number for the 5 of them it could
        read). Stated without either adjustment, the published rows agree in 219 of 229 for CYP2A6 (the 10:
        5 CYP2A7-side deletions and 5 gains) and 224 of 227 for GSTM1.
     b. This project's own count of the gene's unique 31-mers in the assembly's own sequence, per
        haplotype: CYP2A6 203/203 (34 East Asian), GSTM1 219/219 (47), GSTT1 220/220 (50), UGT2B17
        159/159 (23). This is the one truth here that counts copies rather than deletions, and it is where
        the three-copy people of a. are confirmed. The
        copy number of the region downstream of CYP2A6, which separates the *4 pattern from the CYP2A7-side
        deletion, matches the assembly's 31-mer count of that region in 223/223.
     Only 2 people with assembly truth fall outside the calibration panel (the panel was chosen to include
     them), so this item is strong on independence of method and weak on independence of sample; item 3 is
     the other way round.
  3. Laboratory truth (`truth_summary.tsv`, rows getrm_*; GeT-RM consensus genotypes, Pratt 2016,
     PMID 26621101, read as the published supplementary tables). A homozygous deletion is what that
     consensus resolves: GSTM1 29/29 (26 of them outside the calibration panel), GSTT1 15/15 (14 outside),
     UGT2B17 20/20 (15 outside), CYP2A6 2/2 agree, and GSTT1's published one-copy rows 16/16 (15 outside).
     Published two-copy rows are not truth for this question: for every gene but GSTT1 the platforms
     behind them "do not distinguish between one or more copies of a gene", and GSTT1's own copy-number
     rows are a single unconfirmed assay. Of those, GSTM1 5/5 and CYP2A6 55/59 agree; each of the four
     CYP2A6 differences is a state that consensus does not resolve (two heterozygous *4 patterns, one of
     which a long-read assembly confirms; one duplication, which the set says it does not report; one
     CYP2A6/CYP2A7 hybrid, which the module itself marks low_confidence). GSTT1's unconfirmed two-copy
     rows agree 13/25; in the other 12 all three measurements (both ALT segments and the chr22 flank) give
     one copy, and for the one of the 12 with a long-read assembly the assembly gives one copy too.
  4. An array measurement (`truth_summary.tsv`, rows acgh; 1000 Genomes aCGH probe log ratios, GEO
     GSE70188). Not a copy number and only 5-58 probes a gene, so it can only order the classes: the
     median log ratio rises with every step of the module's copy number for all four genes, with Spearman
     rho 0.93 (UGT2B17, 297 people), 0.92 (GSTM1, 296), 0.81 (GSTT1, 294) and 0.65 (CYP2A6, 294). Single
     people overlap between neighbouring classes, as the probe counts imply.
  5. Trios (`truth_summary.tsv`, rows trio; a necessary condition, not truth). 18 complete trios, 17 for
     GSTT1. Under the weaker rule a copy number alone supports - a parent may carry all its copies on one
     chromosome - 71/71 gene-trios are consistent. Under the usual even-split assumption 70/71 are, and
     the exception is a child and parent both called three copies (low_confidence duplications) where the
     even split is the assumption that fails, not the data.
  6. The same people in two alignments (`aligner_agreement.tsv`, `aligner_pairs.tsv`). 61 people (36 East
     Asian), DRAGEN's alt-masked graph against ALT-aware BWA-MEM: the copy number is the same in all 241
     rows where both arms give one (3 rows are a no_call in both arms, none in one arm only), and the
     status differs in 1 of 244. Control depth agrees to within 0.3% (median ratio 1.000-1.003).
  7. A file that lost its ambiguous reads (`mapq_filter_test.tsv`). 24 people's slices refiltered at
     mapping quality 1 and 10: the copy number is unchanged in all 96 gene calls at each filter, one row
     falls from called to low_confidence at each, and the file is flagged `mapq_filtered` in 24/24 files at
     quality 10 and 18/24 at quality 1 (at quality 1 some aligners still leave reads with quality 1-9 on
     the paralogs). In the 549 unfiltered files it never fires: the lowest share seen is 0.33 against the
     0.25 floor.
  8. An alignment without the chr22 ALT contig (`no_alt_dragen.tsv`). The ALT segments were taken away from
     all 484 scans, leaving GSTT1 to the chr22 flank junction: of the 478 people with a copy number both
     ways 475 get the same one and 3 differ by one copy, and the 6 that are a no_call with the contig
     become a low_confidence two-copy call without it, because one measurement has nothing to disagree
     with. No other gene changed. This is why that case is low_confidence and never `called`.
  9. What the module refuses (`status_reasons.tsv`, 484 people, 1,936 rows: 1,825 called, 96
     low_confidence, 15 no_call). Every no_call is because no whole number of copies fits: CYP2A6 4,
     GSTM1 3, GSTT1 6, UGT2B17 2. Where those people
     have assembly truth it shows why - a partial 13.9 kb deletion inside UGT2B17, a chromosome with a
     partial deletion opposite one with the whole-gene event, a 6 kb insertion inside GSTM1 - except for
     the GSTT1 ones: there the two assemblies and the 31-mer count both say an ordinary two copies, while
     the depth says 2.03-2.26 and the share of reads on the GSTT1 ALT contig is above every called
     two-copy person's (`truth_summary.tsv`, row gstt1_alt_contig_share: 0.0001 at zero copies, 0.0505 at
     one, 0.1003 at two, 0.1127 for these six), which a published assembly call of "insertion present on
     both haplotypes" cannot settle either way. A no_call is a refusal, never a negative.
  The 96 low_confidence rows are: 46 CYP2A6 and 15 GSTM1 duplications; 16 GSTM1 rows whose single fitted
  segment lies between whole numbers; 12 GSTT1 and 7 UGT2B17 rows whose two or three segments disagree;
  3 GSTT1 rows where the chr22 flank rounds to another number; 1 CYP2A6 hybrid; 1 CYP2A6 row whose two gene
  segments disagree. 39 of the 484 carry the CYP2A7-side deletion and are called two copies of CYP2A6 with
  that flag (`cyp2a7_side_deletion.tsv`: 17 European, 15 American, 6 South Asian, 1 East Asian).
  Not verified: a call above two copies has truth in 5 people only (the 31-mer count of 2b.: 3 for CYP2A6
  and 2 for GSTM1, all in agreement; the assemblies' deletion-based counts cannot show a duplication and
  the laboratory set does not report one), so every call above two copies stays a lead; no
  CYP2A6/CYP2A7 hybrid has truth either; GSTT1's partial events have none; chrX, chrY and chrM are not
  involved; no PCR-amplified or non-Illumina library, no exome and no genome below 30x was tested; and
  the ALT-contig thresholds never fired in any file, so they rest on argument alone.

Cost for a 30x genome, measured on an 8-core laptop (2026-12-07): 2.2 seconds and 104 MB of peak RSS for
the whole step, reference check included (samtools is asked for 0.89 Mb of depth twice, one region at a
time through the index, and writes nothing); 93 kB of results, most of it the scan's raw depths.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .. import db
from ..config import DATA, LAKE, Sample

TABLE = "gene_copies"
RESULTS = DATA / "results" / "genedel"
METHOD = "genomemo genedel"
METHOD_VERSION = "1"

MIN_DEPTH = 15.0  # control depth below this: no_call
CONTROL_BALANCE = (0.80, 1.25)  # left control over right control
MIN_QUALITY = 20.0  # Phred-like margin to the next integer
MAX_Z = 3.5  # a fitted segment further than this from the called integer: low_confidence
NO_CALL_Z = 6.0  # ... further than this: no_call
MAX_COPIES = 4
MIN_SIGMA = 0.04  # copies; no segment is treated as more precise than this
MIN_MAPQ = 10  # the second depth pass counts only reads at least this well mapped
MAPQ_SHARE_FLOOR = 0.25  # the largest mapping-quality-0 share of the paralog segments below this: mapq_filtered
ALT_SHARE_FLAG = 0.02  # reads per base on the paralogous ALT contig over control depth: flagged
ALT_SHARE_NO_CALL = 0.25  # ... no_call (argued, not measured)
PANEL_DEPTH = 36.0  # median control depth of the calibration panel

# The ALT contigs GRCh38 keeps a haplotype of these loci on. chr22_KI270879v1_alt carries GSTT1 itself;
# chr4_GL000257v2_alt is the UGT2B17-deleted haplotype (GenBank GL000257.2: "This scaffold represents the
# deletion allele at the UGT2B17 locus on chr. 4"), so reads it takes are reads the primary assembly loses.
GSTT1_ALT = "chr22_KI270879v1_alt"
UGT2B17_ALT = "chr4_GL000257v2_alt"
ALT_CONTIGS = {GSTT1_ALT: (304_135, "9fb8076a6ca93af66b2878d5cf07ebb0"),
               UGT2B17_ALT: (586_476, "03c6c36060cd6c9f9b4fd0b096ff40e2")}  # fmt: skip


@dataclass(frozen=True)
class Segment:
    """A stretch whose depth is measured. `parts` are 1-based closed intervals on 500 bp boundaries."""

    name: str
    contig: str
    parts: tuple[tuple[int, int], ...]
    fit: bool = True  # False: measured and reported, never part of the copy-number fit
    fallback: bool = False  # fitted only when none of the locus's fitted segments could be measured
    base_copies: int = 0  # copies present whatever the gene's copy number
    ratio_per_copy: float = 0.0  # calibrated depth ratio of one copy (0: no copy number is given)
    sd: float = 0.0  # calibrated robust SD of that ratio in the panel
    paralog: bool = False  # mapping-quality-0 reads carry this segment: used only to notice a filtered file
    what: str = ""

    @property
    def length(self) -> int:
        return sum(b - a + 1 for a, b in self.parts)


@dataclass(frozen=True)
class Locus:
    gene: str
    contig: str
    controls: tuple[tuple[int, int], ...]
    segments: tuple[Segment, ...]
    alt_contig: str | None = None
    star_allele: str = ""
    star_source: str = ""
    evidence: str = "limited"
    guideline: str = ""
    not_assessed: tuple[str, ...] = ()

    def segment(self, name: str) -> Segment:
        return next(s for s in self.segments if s.name == name)


NOT_ASSESSED_ALL = (
    "phase (which chromosome carries which allele)",
    "the SNV alleles of the gene (they are in the VCF where the gene is present)",
    "function (a copy number is not an enzyme measurement)",
    "mosaicism",
)

LOCI = (
    Locus(
        gene="CYP2A6",
        contig="chr19",
        controls=((40_780_001, 40_835_000), (40_890_001, 40_960_000)),
        segments=(
            Segment("cyp2a6_3p", "chr19", ((40_844_001, 40_847_500),), ratio_per_copy=0.5015, sd=0.0473,
                    what="CYP2A6 exons 3-9, inside every assessed deletion"),
            Segment("cyp2a6_5p", "chr19", ((40_848_001, 40_849_500),), ratio_per_copy=0.4865, sd=0.0650,
                    what="CYP2A6 exons 1-2"),
            Segment("cyp2a6_exon9", "chr19", ((40_842_001, 40_843_500),), fit=False, ratio_per_copy=0.4915,
                    sd=0.0733, what="the gene's 3' end, where *4's left breakpoint falls"),
            Segment("cyp2a6_promoter", "chr19", ((40_850_501, 40_855_500),), fit=False, ratio_per_copy=0.4860,
                    sd=0.0409, what="upstream of CYP2A6; the CYP2A7-side deletion starts here"),
            Segment("cyp2a6_intergenic", "chr19", ((40_856_001, 40_868_000),), fit=False, ratio_per_copy=0.4750,
                    sd=0.0283, what="between the genes; lost by *4 and by the CYP2A7-side deletion"),
            Segment("cyp2a7_5p", "chr19", ((40_869_001, 40_874_000),), fit=False, ratio_per_copy=0.4880,
                    sd=0.0410, what="CYP2A7's 3' side; lost by *4, not gained by the duplication"),
            Segment("cyp2a7", "chr19", ((40_876_001, 40_880_500),), fit=False, ratio_per_copy=0.5035,
                    sd=0.0406, what="CYP2A7 gene body"),
        ),
        star_allele="*4",
        star_source="PharmVar CYP2A6: *4 is the whole-gene deletion. Read from PharmVar's archived table "
                    "(pharmvar.org/htdocs/archive/cyp2a6.htm, the page says updated 2014-01-21), which "
                    "lists *4A to *4H, every one of them 'CYP2A6 deleted'; and from PyPGx 0.28.0's allele "
                    "table, which calls *4 no-function. No version is quoted: PharmVar's current gene page "
                    "serves no data without an account, so the release could not be checked",
        evidence="moderate",
        guideline="none. CPIC lists no CYP2A6 gene-drug pair and the gene is not in the FDA Table of "
                  "Pharmacogenetic Associations; ClinPGx returns no guideline annotation for it. Of "
                  "ClinPGx's 45 clinical annotations one is level 1B (nicotine metabolism, star alleles "
                  "including *4), 42 are level 3 and 2 are level 4: the effect on how fast nicotine is "
                  "cleared is well supported, a dosing consequence is not. Checked 2026-12-08",
        not_assessed=(("which sub-allele of *4 (*4A to *4H in the archived PharmVar table, which gives no "
                       "breakpoint coordinates)"),
                      ("*4 against the CYP2A6/CYP2A7 hybrid alleles, which also remove CYP2A6-specific "
                       "sequence (*12 and *34 carry CYP2A7-origin exons in that table; PyPGx 0.28.0 "
                       "models two hybrid structures)"),
                      ("the identity of a duplicated allele (the archived table has *1X2A and *1X2B; "
                       "PyPGx 0.28.0 models three duplication structures)")),
    ),
    Locus(
        gene="GSTM1",
        contig="chr1",
        controls=((109_600_001, 109_665_000), (109_716_001, 109_800_000)),
        segments=(
            Segment("gstm1", "chr1", ((109_685_501, 109_692_000),), ratio_per_copy=0.5110, sd=0.0097,
                    what="GSTM1, inside the deletion"),
            Segment("gstm2", "chr1", ((109_668_001, 109_673_000),), fit=False, ratio_per_copy=0.5000,
                    sd=0.0377, what="GSTM2, the paralog the deletion recombines with"),
            Segment("gstm1_flank_repeat", "chr1", ((109_692_501, 109_700_000),), fit=False, paralog=True,
                    what="the repeat on the gene's right; most of its reads have mapping quality 0"),
        ),
        star_allele="*0",
        star_source="legacy literature nomenclature (GSTM1*A/*B/*0), as PyPGx 0.28.0's allele table also "
                    "lists it; no nomenclature body maintains it and PharmVar does not cover the gene",
        evidence="moderate",
        guideline="none. CPIC lists GSTM1 with cisplatin and with oxaliplatin at its level D (no "
                  "prescribing action) and has no guideline; the gene is not in the FDA Table of "
                  "Pharmacogenetic Associations; ClinPGx has 8 clinical annotations, 7 at level 3 and 1 at "
                  "level 4. One label is informative and asks for nothing: lazertinib (FDA) states that "
                  "people with at least one normal-function allele have 44% lower drug levels than those "
                  "with two no-function alleles, and that no clinically significant difference in safety "
                  "or efficacy was seen by GSTM1 genotype. Checked 2026-12-08",
        not_assessed=(("partial deletions (the flanking repeats are over 99% identical over 2.3 kb, so the "
                       "crossover has never been placed to the base: PMID 9452477; PyPGx 0.28.0 models a "
                       "second whole deletion, a non-coding deletion and a partial duplication, which "
                       "this step does not)"),
                      "the *A/*B SNV, which is inside the gene and readable from the VCF"),
    ),
    Locus(
        gene="GSTT1",
        contig="chr22",
        controls=((23_600_001, 23_750_000), (24_030_001, 24_180_000)),
        segments=(
            Segment("gstt1", GSTT1_ALT, ((268_001, 280_000),), ratio_per_copy=0.5200, sd=0.0134,
                    what="the GSTT1 gene body, which only this ALT contig carries"),
            Segment("gstt1_insert_5", GSTT1_ALT, ((248_001, 255_500),), ratio_per_copy=0.4885, sd=0.0129,
                    what="the same ALT-only insertion, 20 kb from the gene"),
            Segment("gstt4_junction", "chr22", ((23_998_001, 24_000_000), (24_001_001, 24_002_000),
                                                (24_003_001, 24_008_000)),
                    fit=False, fallback=True, base_copies=2, ratio_per_copy=0.5150, sd=0.0536,
                    what="the homologous flank on primary chr22: two copies plus one per GSTT1 copy; "
                         "fitted only when the ALT contig cannot be read"),
            Segment("gstt2b", "chr22", ((23_957_001, 23_962_000),), fit=False, paralog=True,
                    what="GSTT2B, which is deleted independently of GSTT1"),
        ),
        alt_contig=GSTT1_ALT,
        star_allele="*0",
        star_source="legacy literature nomenclature (GSTT1*A/*0), the only two alleles PyPGx 0.28.0's "
                    "table has for this gene; no nomenclature body maintains it and PharmVar does not "
                    "cover the gene",
        evidence="limited",
        guideline="none: CPIC lists no GSTT1 gene-drug pair, the gene is not in the FDA Table of "
                  "Pharmacogenetic Associations, and ClinPGx's six clinical annotations are level 3 (4) "
                  "or level 4 (2). Checked 2026-12-08",
        not_assessed=(("partial deletions (no nomenclature or caller defines one for this gene: PyPGx "
                       "0.28.0 models only the whole-gene deletion)"),
                      ("SNV alleles inside the gene, which no VCF aligned to GRCh38's primary chromosome "
                       "can show either, because the gene is not on it"),
                      ("GSTT2 and GSTT2B, whose own deletion is reported separately and is a different "
                       "event")),
    ),
    Locus(
        gene="UGT2B17",
        contig="chr4",
        controls=((68_400_001, 68_500_000), (68_672_001, 68_700_000)),
        segments=(
            Segment("ugt2b17_gene", "chr4", ((68_540_001, 68_570_000),), ratio_per_copy=0.5110, sd=0.0131,
                    what="the UGT2B17 gene body"),
            Segment("ugt2b17_3p", "chr4", ((68_580_001, 68_620_000),), ratio_per_copy=0.5075, sd=0.0070,
                    what="inside the deletion, outside the duplication with UGT2B15"),
            Segment("ugt2b17_5p", "chr4", ((68_530_001, 68_538_000),), ratio_per_copy=0.5070, sd=0.0102,
                    what="inside the deletion, upstream of the gene"),
            Segment("ugt2b15", "chr4", ((68_646_501, 68_670_000),), fit=False, ratio_per_copy=0.4955,
                    sd=0.0210, what="UGT2B15, the 94%-identical paralog, outside the deletion"),
            Segment("ugt2b17_breakpoint", "chr4", ((68_505_001, 68_508_000), (68_509_501, 68_512_000)),
                    fit=False, paralog=True,
                    what="the duplication the deletion recombines in; a deletion removes one of its two copies"),
        ),
        alt_contig=UGT2B17_ALT,
        star_allele="*2",
        star_source="UGT2B17*2 is the whole-gene deletion: the UGT Nomenclature Committee's name, the one "
                    "the US label of belzutifan uses ('homozygous for the UGT2B17*2 allele') and the one "
                    "PyPGx 0.28.0's allele table lists as no-function; CPIC lists no pair for the gene, and "
                    "PharmVar and PharmCAT do not cover it",
        evidence="moderate",
        guideline="the one of these four genes a regulator acts on. Section 1 of the FDA Table of "
                  "Pharmacogenetic Associations lists belzutifan with 'CYP2C19 and/or UGT2B17' poor "
                  "metabolizers: 'Results in higher systemic concentrations and may result in higher "
                  "adverse reaction risk (anemia, hypoxia). Monitor patients who are poor metabolizers "
                  "for both genes for adverse reactions.' The US label (DailyMed, version of 2026-11-23) "
                  "estimates 2.5-fold higher exposure for a UGT2B17 poor metabolizer, 1.3-fold for a "
                  "CYP2C19 one and 3.2-fold for both, and says that people homozygous for UGT2B17*2 have "
                  "no UGT2B17 enzyme activity. CPIC lists no UGT2B17 pair and ClinPGx no clinical "
                  "annotation. Checked 2026-12-08",
        not_assessed=(("partial deletions (PyPGx 0.28.0 names three, *S1 to *S3, and models four partial "
                       "structures; none has a published breakpoint)"),
                      "point variants in the gene",
                      "UGT2B15, whose copy number is reported separately"),
    ),
)

DELETION_STATE = {0: "both_copies_deleted", 1: "one_copy_deleted", 2: "two_copies",
                  3: "more_than_two_copies", 4: "more_than_two_copies"}  # fmt: skip

STAR_MEANING = {
    ("CYP2A6", 0): "both chromosomes have lost CYP2A6, the *4/*4 pattern: no CYP2A6 enzyme is made, and "
                   "nicotine and a few drugs are cleared by other routes. It is uncommon even in East "
                   "Asians (about 2% of the East Asians of the 1000 Genomes Project). Depth cannot tell "
                   "*4 from the CYP2A6/CYP2A7 hybrids that also remove the gene, and names no sub-allele.",
    ("CYP2A6", 1): "one chromosome has lost CYP2A6, the *4 pattern, which about one East Asian in five "
                   "carries (1000 Genomes Project): less CYP2A6 enzyme than average, not none. Depth cannot tell "
                   "*4 from the CYP2A6/CYP2A7 hybrid alleles, and says nothing about the other "
                   "chromosome's SNV alleles.",
    ("CYP2A6", 2): "no sign of the whole-gene deletion. The function-changing SNV alleles (*9, *17, *21 and "
                   "others) are not read here; they are in the VCF.",
    ("CYP2A6", 3): "more copies of CYP2A6 than two: a duplication. PharmVar names no allele for it, and no "
                   "truth for a duplication was available in the validation.",
    ("GSTM1", 0): "both chromosomes have lost GSTM1 (*0/*0): no GSTM1 enzyme is made. It is the commonest "
                  "state in East Asians, where a little over half of people have it (1000 Genomes Project), "
                  "and it is not a disease by itself.",
    ("GSTM1", 1): "one chromosome has lost GSTM1 (*0 on one chromosome). Activity falls with the number of "
                  "copies, so one copy is not the same as two.",
    ("GSTM1", 2): "no sign of the deletion: two copies of GSTM1.",
    ("GSTM1", 3): "more copies of GSTM1 than two. Duplications are reported at well under 1% and no truth "
                  "for one was available in the validation.",
    ("GSTT1", 0): "both chromosomes have lost GSTT1 (*0/*0): no GSTT1 enzyme is made. It is common in East "
                  "Asians (70 of the 154 East Asians called in this module's validation, who were not a "
                  "random sample) and not a disease by itself; GRCh38's own primary chromosome 22 carries "
                  "this version of the chromosome.",
    ("GSTT1", 1): "one chromosome carries GSTT1 and the other has lost it (*A/*0). Activity falls with "
                  "the number of copies: in red blood cells one active allele gives significantly less "
                  "enzyme activity than two (PMID 10975610, 180 people).",
    ("GSTT1", 2): "both chromosomes carry GSTT1: no sign of the deletion.",
    ("GSTT1", 3): "more copies of GSTT1 than two. No truth for a gain was available in the validation.",
    ("UGT2B17", 0): "both chromosomes have lost UGT2B17 (*2/*2): no UGT2B17 enzyme is made, which is the "
                    "commonest state in East Asians, about two thirds of people (1000 Genomes Project; "
                    "66.7% of 74 Korean men in PMID 16332934), and not a disease by itself. It is the "
                    "state the belzutifan label calls a UGT2B17 poor metabolizer.",
    ("UGT2B17", 1): "one chromosome has lost UGT2B17 (*2 on one chromosome).",
    ("UGT2B17", 2): "no sign of the deletion: two copies of UGT2B17.",
    ("UGT2B17", 3): "more copies of UGT2B17 than two. No truth for a gain was available in the validation.",
}


# --- reading the depth ---------------------------------------------------------------------------


@dataclass
class Scan:
    """Mean depth of every region, with and without a mapping-quality floor, and the ALT-contig counts."""

    depth: dict[str, float] = field(default_factory=dict)  # region name -> mean depth, every read
    depth_mapq: dict[str, float] = field(default_factory=dict)  # ... reads with mapping quality >= MIN_MAPQ
    contigs: list[str] = field(default_factory=list)  # contigs the alignment file has
    alt_reads: dict[str, int] = field(default_factory=dict)  # ALT contig -> reads on it
    aligner: str | None = None
    seconds: float = 0.0


def _local_env() -> dict[str, str]:
    """htslib looks a reference up only in a local cache, never online. `samtools depth` needs no reference
    sequence at all, which is what lets this step read the contig GRCh38 keeps GSTT1 on."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    return {**os.environ, "REF_PATH": local, "REF_CACHE": local}


def regions(contigs: list[str] | None = None) -> list[tuple[str, str, int, int]]:
    """[(region name, contig, start, end)] to measure: every control side and every segment part whose
    contig the alignment file has."""
    out = []
    for locus in LOCI:
        for i, (a, b) in enumerate(locus.controls):
            out.append((f"{locus.gene}:control{i}", locus.contig, a, b))
        for seg in locus.segments:
            if contigs is not None and seg.contig not in contigs:
                continue
            for j, (a, b) in enumerate(seg.parts):
                out.append((f"{locus.gene}:{seg.name}#{j}", seg.contig, a, b))
    return out


def parse_depth(lines, start: int, end: int) -> float:
    """`samtools depth` output of one region (contig, position, depth) -> mean depth over [start, end].
    Positions samtools leaves out have no read over them and count as zero."""
    total = 0
    for line in lines:
        f = line.split("\t")
        if len(f) >= 3 and start <= int(f[1]) <= end:
            total += int(f[2])
    return total / (end - start + 1)


def _region_depth(reads: str, contig: str, start: int, end: int, min_mapq: int,
                  env: dict[str, str]) -> float | None:
    """Mean depth of one region, or None when the alignment file has no such contig."""
    proc = subprocess.run(["samtools", "depth", "-r", f"{contig}:{start}-{end}", "-q", "0",
                           "-Q", str(min_mapq), reads],
                          check=False, capture_output=True, text=True, env=env)  # fmt: skip
    if proc.returncode != 0:
        if contig in ALT_CONTIGS:
            return None  # a reference without this ALT contig: the gene on it cannot be measured
        raise RuntimeError(f"samtools depth failed on {contig}:{start}-{end}:\n{proc.stderr[-2000:]}")
    return parse_depth(proc.stdout.splitlines(), start, end)


def scan_reads(reads: str, contigs: list[str] | None = None) -> Scan:
    """Read the depth of every region from a CRAM/BAM (a path or a URL samtools can read with its index).
    Nothing is written: samtools is asked for one region at a time, through the file's index."""
    from ..vcftools import require

    require("samtools")
    env = _local_env()
    t0 = time.time()
    scan = Scan()
    for name, contig, a, b in regions(contigs):
        both = _region_depth(reads, contig, a, b, 0, env)
        if both is None:
            continue
        mapq = _region_depth(reads, contig, a, b, MIN_MAPQ, env)
        scan.depth[name] = round(both, 3)
        scan.depth_mapq[name] = round(mapq or 0.0, 3)
    scan.contigs = list(contigs) if contigs is not None else []
    for contig in ALT_CONTIGS:
        if contigs is not None and contig not in contigs:
            continue
        proc = subprocess.run(["samtools", "view", "-c", "-F", "0xF04", reads, contig],
                              check=False, capture_output=True, text=True, env=env)  # fmt: skip
        if proc.returncode == 0 and proc.stdout.strip().isdigit():
            scan.alt_reads[contig] = int(proc.stdout.strip())
    scan.seconds = round(time.time() - t0, 1)
    return scan


# --- the copy number that fits -------------------------------------------------------------------


def control_depth(scan: Scan, locus: Locus) -> tuple[float, float]:
    """(depth of two copies, the two sides' balance). The sides are weighted by their length."""
    sides = []
    for i, (a, b) in enumerate(locus.controls):
        sides.append((scan.depth.get(f"{locus.gene}:control{i}", 0.0), b - a + 1))
    total = sum(d * n for d, n in sides) / sum(n for _, n in sides)
    left, right = sides[0][0], sides[1][0]
    return total, (left / right if right > 0 else float("inf"))


def segment_depth(scan: Scan, locus: Locus, seg: Segment, mapq: bool = False) -> float | None:
    """Mean depth of a segment over its parts, weighted by length; None when it was not measured."""
    source = scan.depth_mapq if mapq else scan.depth
    vals = []
    for j, (a, b) in enumerate(seg.parts):
        key = f"{locus.gene}:{seg.name}#{j}"
        if key not in source:
            return None
        vals.append((source[key], b - a + 1))
    return sum(d * n for d, n in vals) / sum(n for _, n in vals)


def segment_copies(scan: Scan, locus: Locus, seg: Segment, base: float) -> float | None:
    """The segment's copy number: depth over the control depth, over the calibrated ratio of one copy,
    minus the copies it holds whatever the gene's state. None when it has no calibration."""
    if not seg.ratio_per_copy:
        return None
    depth = segment_depth(scan, locus, seg)
    if depth is None or base <= 0:
        return None
    return depth / base / seg.ratio_per_copy - seg.base_copies


def _sigma(seg: Segment, base: float) -> float:
    """The SD of a segment's copy number at this depth, in copies."""
    sd = seg.sd / seg.ratio_per_copy
    if base < PANEL_DEPTH:
        sd *= math.sqrt(PANEL_DEPTH / max(base, 1.0))
    return max(sd, MIN_SIGMA)


def fit_copies(measured: dict[str, float], sigmas: dict[str, float]) -> tuple[int, float, dict[str, float]]:
    """(the integer copy number that fits best, the Phred-like margin over the next one, z per segment)."""
    scores = []
    for k in range(MAX_COPIES + 1):
        ll = -0.5 * sum(((measured[n] - k) / sigmas[n]) ** 2 for n in measured)
        scores.append((ll, k))
    scores.sort(reverse=True)
    best, second = scores[0], scores[1]
    quality = 4.343 * (best[0] - second[0])
    z = {n: (measured[n] - best[1]) / sigmas[n] for n in measured}
    return best[1], round(min(quality, 999.0), 1), z


# --- what the segments say about the structure ---------------------------------------------------


def structure_notes(locus: Locus, copies: int | None, cn: dict[str, float | None]) -> tuple[list[str], str]:
    """(flags, a one-line structure) from the reported segments."""
    flags: list[str] = []
    note = ""

    def near(name: str, value: float, slack: float = 0.4) -> bool:
        got = cn.get(name)
        return got is not None and abs(got - value) <= slack

    if copies is not None and copies > 2:
        flags.append("duplication")
    if locus.gene == "CYP2A6" and copies is not None:
        inter = cn.get("cyp2a6_intergenic")
        a7 = cn.get("cyp2a7")
        if copies < 2 and inter is not None:
            if abs(inter - copies) <= 0.4:
                flags.append("whole_region_deleted")
                note = "the gene and the region downstream of it are lost together: the *4 pattern"
            elif inter > copies + 0.6:
                flags.append("deletion_limited_to_gene")
                note = ("the gene is lost but the region downstream of it is not: a CYP2A6/CYP2A7 hybrid "
                        "rather than the plain *4 deletion")
                if a7 is not None and a7 > copies + 1.6:
                    flags.append("cyp2a7_gain")
                    note += (", and CYP2A7 is there one copy more, which is what a swap between the two "
                             "genes looks like")
        if copies == 2 and inter is not None and inter < 1.6 and a7 is not None and a7 < 1.6:
            flags.append("cyp2a7_side_deletion")
            note = ("a deletion on one chromosome has removed CYP2A7 and the region between the genes but "
                    "not the CYP2A6 gene body; it does not change CYP2A6's copy number")
        if copies > 2 and inter is not None and inter > 2.4:
            note = "the gene and the region downstream of it are duplicated together"
    if locus.gene == "GSTT1" and copies is not None and copies > 0:
        note = "the gene is present on the ALT haplotype of chr22; GRCh38's primary chromosome has it deleted"
    if locus.gene == "GSTT1" and copies is not None and cn.get("gstt1") is not None:
        junction = cn.get("gstt4_junction")
        if junction is not None and round(junction) != copies:
            flags.append("flank_junction_disagrees")  # the second, independent reading of the same count
    for name in ("gstm2", "ugt2b15", "cyp2a7"):
        if name == "cyp2a7" and {"cyp2a7_side_deletion", "cyp2a7_gain"} & set(flags):
            continue  # a flag above already says what happened to CYP2A7
        if name in [s.name for s in locus.segments] and cn.get(name) is not None and not near(name, 2.0, 0.5):
            flags.append(f"{name}_copy_change")
    return flags, note


def read_checks(scan: Scan, locus: Locus, base: float) -> tuple[list[str], list[str], dict[str, float]]:
    """(flags, reasons that force a no_call, the measurements they rest on): reads the alignment may have
    put on an ALT contig instead of the primary assembly, and whether the reads that fit two copies at once
    are still in the file."""
    flags: list[str] = []
    stop: list[str] = []
    measures: dict[str, float] = {}
    if locus.alt_contig and locus.alt_contig in scan.alt_reads and base > 0:
        length = ALT_CONTIGS[locus.alt_contig][0]
        # reads per base on the ALT contig, against the depth of two copies; a read is ~150 bases
        share = scan.alt_reads[locus.alt_contig] * 150.0 / length / base
        measures["alt_contig_share"] = round(share, 4)
        if locus.alt_contig != GSTT1_ALT:  # the GSTT1 ALT is where that gene's reads belong
            if share >= ALT_SHARE_NO_CALL:
                stop.append("reads_on_alt_contig")
            elif share >= ALT_SHARE_FLAG:
                flags.append("reads_on_alt_contig")
    # Whether the reads that fit two copies at once are still in the file. The question is about the file,
    # not about this gene, so it is asked of every paralog segment of all four loci: how much of a gene is
    # left changes how ambiguous its own neighbourhood is (a GSTM1-null chromosome fuses the two flanking
    # repeats, and then their reads do become ambiguous), while GSTT2/GSTT2B are identical in everyone and
    # give a share near 1 in every file tested.
    shares = []
    for other in LOCI:
        for seg in other.segments:
            if not seg.paralog:
                continue
            both = segment_depth(scan, other, seg)
            mapq = segment_depth(scan, other, seg, mapq=True)
            if both and both > 1 and mapq is not None:
                shares.append(1 - mapq / both)
    if shares:
        measures["mapq0_share"] = round(max(shares), 4)
        if max(shares) < MAPQ_SHARE_FLOOR:
            flags.append("mapq_filtered")
    return flags, stop, measures


# --- one row per gene ----------------------------------------------------------------------------


def assess_locus(scan: Scan, locus: Locus) -> dict[str, Any]:
    """The `gene_copies` row for one gene."""
    base, balance = control_depth(scan, locus)
    reasons: list[str] = []
    flags, stop, measures = read_checks(scan, locus, base)
    reasons += stop
    cn = {s.name: segment_copies(scan, locus, s, base) for s in locus.segments}
    ratios = {s.name: (None if base <= 0 or segment_depth(scan, locus, s) is None
                       else segment_depth(scan, locus, s) / base) for s in locus.segments}
    fitted = {s.name: cn[s.name] for s in locus.segments
              if s.fit and cn[s.name] is not None}  # fmt: skip
    if not fitted:  # e.g. GSTT1 from an alignment without its ALT contig: the flank junction alone
        fitted = {s.name: cn[s.name] for s in locus.segments
                  if s.fallback and cn[s.name] is not None}  # fmt: skip
        if fitted and locus.alt_contig == GSTT1_ALT:
            flags.append("gene_not_in_reference")
    if base < MIN_DEPTH:
        reasons.append("low_depth")
    if not CONTROL_BALANCE[0] <= balance <= CONTROL_BALANCE[1]:
        reasons.append("control_regions_unbalanced")
    if not fitted:
        reasons.append("nothing_to_measure")

    copies: int | None = None
    quality = 0.0
    z: dict[str, float] = {}
    if fitted and not reasons:
        sigmas = {n: _sigma(locus.segment(n), base) for n in fitted}
        copies, quality, z = fit_copies(fitted, sigmas)
        worst = max((abs(v) for v in z.values()), default=0.0)
        if worst > NO_CALL_Z:
            reasons.append("segments_do_not_fit_a_whole_number_of_copies")
            copies = None
        else:
            if worst > MAX_Z:  # one fitted segment: its depth lies between two whole numbers of copies
                reasons.append("segments_disagree" if len(fitted) > 1 else "depth_between_whole_numbers")
            if quality < MIN_QUALITY:
                reasons.append("another_copy_number_fits_nearly_as_well")
    if copies is None:
        status = "no_call"
    else:
        status = "low_confidence" if reasons or "gene_not_in_reference" in flags else "called"
    if copies is not None:
        notes, structure = structure_notes(locus, copies, cn)
        flags += [f for f in notes if f not in flags]
        if "duplication" in flags:
            reasons.append("more_than_two_copies_without_truth_in_the_validation")
            status = "low_confidence"
        if "deletion_limited_to_gene" in flags:
            reasons.append("the_deletion_does_not_reach_past_the_gene")
            status = "low_confidence"
        if "gene_not_in_reference" in flags:
            reasons.append("read_from_the_homologous_flank_only")
            status = "low_confidence"
        if "flank_junction_disagrees" in flags:
            # The flank is measured on the primary assembly, so it still holds when the ALT contig's own
            # reads do not. No GSTT1 at all with a flank that says otherwise is not a deletion: it is a
            # file whose reads for the gene are not there (an aligner that drops ALT contigs after mapping).
            junction = cn.get("gstt4_junction")
            if copies == 0 and junction is not None and junction >= 1.5:
                reasons.append("the_gene_has_no_reads_but_its_flank_says_it_is_there")
                copies, status, structure = None, "no_call", ""
            else:
                reasons.append("the_homologous_flank_gives_a_different_count")
                status = "low_confidence"
    else:
        structure = ""
    names = [s.name for s in locus.segments]
    return {
        "gene": locus.gene,
        "status": status,
        "copies": copies,
        "deletion_state": DELETION_STATE.get(copies) if copies is not None else None,
        "quality": quality if copies is not None else None,
        "reasons": sorted(set(reasons)),
        "flags": sorted(set(flags)),
        "structure": structure,
        "star_alleles": locus.star_allele if copies is not None and copies < 2 else "",
        "star_meaning": STAR_MEANING.get((locus.gene, min(copies, 3)), "") if copies is not None else "",
        "star_source": locus.star_source,
        "segments": names,
        "segment_fitted": [n in fitted for n in names],  # what this file's copy number was fitted on
        "segment_copies": [None if cn[n] is None else round(cn[n], 3) for n in names],
        "segment_ratios": [None if ratios[n] is None else round(ratios[n], 4) for n in names],
        "segment_z": [round(z[n], 2) if n in z else None for n in names],
        "control_depth": round(base, 1),
        "control_balance": round(balance, 3) if balance != float("inf") else None,
        "alt_contig": locus.alt_contig,
        "alt_contig_share": measures.get("alt_contig_share"),
        "mapq0_share": measures.get("mapq0_share"),
        "evidence": locus.evidence,
        "guideline": locus.guideline,
        "not_assessed": list(locus.not_assessed) + list(NOT_ASSESSED_ALL),
        "aligner": scan.aligner,
        "method": METHOD,
        "method_version": METHOD_VERSION,
        "calibration": CALIBRATION_PANEL,
    }


def assess(scan: Scan) -> list[dict[str, Any]]:
    """One row per gene, in the order of LOCI."""
    return [assess_locus(scan, locus) for locus in LOCI]


CALIBRATION_PANEL = "428 public 1000 Genomes genomes, DRAGEN 4.2.7, integer lattice, 2026-12-06"

SCHEMA = [
    ("gene", "VARCHAR"), ("status", "VARCHAR"), ("copies", "INTEGER"), ("deletion_state", "VARCHAR"),
    ("quality", "DOUBLE"), ("reasons", "VARCHAR[]"), ("flags", "VARCHAR[]"), ("structure", "VARCHAR"),
    ("star_alleles", "VARCHAR"), ("star_meaning", "VARCHAR"), ("star_source", "VARCHAR"),
    ("segments", "VARCHAR[]"), ("segment_fitted", "BOOLEAN[]"), ("segment_copies", "DOUBLE[]"),
    ("segment_ratios", "DOUBLE[]"), ("segment_z", "DOUBLE[]"), ("control_depth", "DOUBLE"),
    ("control_balance", "DOUBLE"),
    ("alt_contig", "VARCHAR"), ("alt_contig_share", "DOUBLE"), ("mapq0_share", "DOUBLE"),
    ("evidence", "VARCHAR"), ("guideline", "VARCHAR"), ("not_assessed", "VARCHAR[]"), ("aligner", "VARCHAR"),
    ("method", "VARCHAR"), ("method_version", "VARCHAR"), ("calibration", "VARCHAR"),
]  # fmt: skip


def call_reads(reads: str | Path, contigs: list[str] | None = None) -> tuple[list[dict[str, Any]], Scan]:
    """The `gene_copies` rows for one CRAM/BAM (a path, or a URL samtools can read with its index) and the
    scan they rest on. The file's reference is not checked here; `build_genedel` does that for a registered
    sample."""
    scan = scan_reads(str(reads), contigs)
    return assess(scan), scan


def write_table(sample_id: str, rows: list[dict[str, Any]]) -> Path:
    import duckdb

    out_dir = LAKE / TABLE / f"sample={sample_id}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    for row in rows:
        con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [row[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return out


def build_genedel(sample: Sample) -> dict[str, Any]:
    """Assess one registered sample from its CRAM; writes the lake table, data/results/genedel/<id>/ and a
    `sources` row."""
    from dataclasses import asdict

    from .callable import alignment_header, check_reference, reference_checksums

    if sample.cram is None:
        raise ValueError(
            f"{sample.id} has no `cram` in samples.toml: whole-gene deletions can only be read from reads."
        )
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    t0 = time.time()
    header = alignment_header(sample.cram)
    chroms = check_reference(header, reference_checksums())
    for gene_contig in {locus.contig for locus in LOCI}:
        if gene_contig not in chroms:
            raise RuntimeError(f"The alignment file has no {gene_contig}, where one of the genes lies.")
    for contig, (length, md5) in ALT_CONTIGS.items():
        if contig in header and header[contig][0] != length:
            raise RuntimeError(
                f"{contig} in the alignment file is {header[contig][0]} bases, not GRCh38's {length}."
            )
        if contig in header and md5 and header[contig][1] and header[contig][1] != md5:
            raise RuntimeError(f"{contig} in the alignment file is not GRCh38's sequence.")
    rows, scan = call_reads(sample.cram, contigs=list(header))
    scan.aligner = _aligner(sample.cram)
    for row in rows:
        row["aligner"] = scan.aligner
    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    (out_dir / "scan.json").write_text(json.dumps(asdict(scan)))
    write_table(sample.id, rows)
    summary = {"sample": sample.id, "genes": [
        {k: row[k] for k, _ in SCHEMA if k not in ("not_assessed", "guideline", "star_source", "star_meaning")}
        for row in rows], "seconds": round(time.time() - t0, 1)}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"gene_copies_{sample.id}", TABLE, version=f"{METHOD} {METHOD_VERSION}", source=sample.cram,
        n_rows=len(rows),
        details={"method": "depth over segments of four loci (every read, any mapping quality), against "
                           "control stretches of the same locus",
                 "genes": {row["gene"]: row["status"] for row in rows},
                 "calibration": CALIBRATION_PANEL, "aligner": scan.aligner,
                 "rules": {"min_depth": MIN_DEPTH, "control_balance": list(CONTROL_BALANCE),
                           "min_quality": MIN_QUALITY, "max_z": MAX_Z, "no_call_z": NO_CALL_Z,
                           "alt_share_flag": ALT_SHARE_FLAG, "alt_share_no_call": ALT_SHARE_NO_CALL},
                 "gstt1_contig": GSTT1_ALT, "results_dir": str(out_dir)},
    )  # fmt: skip
    return summary


def _aligner(reads: Path) -> str | None:
    from .hba import aligner_of

    proc = subprocess.run(["samtools", "view", "-H", str(reads)], check=False, capture_output=True,
                          text=True, env=_local_env())  # fmt: skip
    return aligner_of(proc.stdout) if proc.returncode == 0 else None
