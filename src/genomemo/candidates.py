"""Rare, predicted-damaging variants that ClinVar does not classify: leads, not diagnoses.

Output: lake table `candidates` (per sample), one row per carried allele and gene. Run after
`genomemo screen` (it reads `findings` for second hits in recessive genes).

`screen.py` reads what ClinVar already says. This module looks at what ClinVar does not cover:
alleles that are predicted to break a protein, are rare everywhere we can look, and sit in a gene
with an established disease. Nothing here is an ACMG classification. Even the top tier is a lead
to bring to a clinical geneticist, who would weigh it against symptoms, family history and a
clinical-grade test.

Rules (each row records why it landed where it did, as codes in `reasons[]`)
  predicted damage  loss of function (LoF): stop_gained, frameshift, splice_acceptor, splice_donor
               (the two intronic bases at each end of an exon) or start_lost on a protein-coding,
               GENCODE-basic, non-readthrough transcript (`csq_all`); or missense that
               AlphaMissense classes likely_pathogenic (score > 0.564), on the transcript it
               scored where Ensembl still has it; or (kind 'splice') a SpliceAI prediction near an
               exon junction, see "splice" below; or (kind 'inframe') a change of the protein's length
               that keeps the reading frame, see "inframe" below; or (kind 'uorf') a 5' UTR allele that
               makes an upstream start codon run into the coding sequence, see "uorf" below. In-frame
               changes that replace bases and change the length at once ("delins": bcftools csq does
               not name them in-frame), other regulatory variants (what "uorf" does not read), and
               splicing beyond what "splice" reads (deep intronic, exonic
               outside the coding sequence, single-exon genes; all of it when `splice_pred` is
               missing) are not assessed. `kind` is 'lof' unless the LoF is only on a minor
               transcript while the canonical one carries an AlphaMissense-pathogenic missense.
  chrM         left out: the frequency table holds no mitochondrial allele (every one would look
               "never seen"), and a chrM call is a share of reads, not one of two copies. Mitochondrial
               variants are read by `genomemo mito run`.
  disease gene GenCC Definitive/Strong/Moderate with an inheritance mode (`gene_moi`, the same
               set screen.py uses). Other genes are counted, never listed.
  ClinVar      anything screen.py lists (P, LP, conflicting with a P/LP submitter, risk,
               protective, drug response) is left to the 临床发现 page. Benign / likely benign
               with >= 1 star is dropped (counted); with 0 stars it is kept and demoted. VUS and
               other conflicts are kept, and the ClinVar status is shown.
  frequency    the highest of gnomAD (all), gnomAD East Asian (an_eas >= 2000) and WBBC Han;
               never observed counts as 0. A dominant reading (AD, X-linked, semidominant or a
               single copy in a gene with both AD and AR conditions) needs <= 1e-4; a recessive
               reading <= 1%. Above both: dropped (counted). Absence from a database is weak
               evidence: the slim gnomAD files cannot tell an unobserved allele from an
               uncovered site.
  pattern      genotype against inheritance, as screen.py, and nothing is called compound
               heterozygous without phase:
                 biallelic                hom in a recessive gene, or two hits shown in trans:
                                          two different ALT alleles at one site (het_alt), or both
                                          phased in the same phase set on different copies.
                                          Phase comes from the VCF's own phased genotypes (those
                                          without PS share one set) and from the reads where
                                          `genomemo reads phase` ran (table `phase`, reason
                                          phase_from_reads); the reads are relied on only for two
                                          SNVs less than 500 bases apart (`phasing.py`)
                 two_hits_phase_unknown   two hits in a recessive gene, phase not known. What the
                                          reads suggest for a pair they often get wrong (an indel,
                                          or further apart) is a reason only: reads_suggest_trans
                                          or reads_suggest_cis. A hit is
                                          another candidate here (<= 1%) or a ClinVar P/LP from
                                          `findings` that is not common.
                 carrier                  one hit in a recessive gene, or two hits on one copy
                 dominant                 one copy in a dominant gene
                 dominant_or_carrier      one copy in a gene with AD and AR conditions
                 semidominant, hemizygous (X-linked, male), x_linked_het (X-linked, female)
  mechanism    a LoF on one copy matters only if losing one copy causes disease. ClinGen
               haploinsufficiency 3 = established; 2 = some evidence; 30 (one copy is not
               enough, recessive phenotype) or 40 (dosage sensitivity unlikely) = argues
               against; 0 / 1 / not curated = use gnomAD constraint, LOEUF < 0.45 (gnomAD's
               suggested cut-off for Mendelian work) = supported, otherwise not established.
  quality      trusted = FILTER PASS, GQ >= 20, DP >= 10, inside the callable regions, allele
               balance 0.25-0.75 for a het and >= 0.8 for a hom. Untrusted calls go to `check`.
               Where the sample has one copy (a man's chrX outside the pseudo-autosomal regions,
               chrY) 5 reads are enough, and a heterozygous call is untrusted (one_copy_het);
               a call on chrY in a woman is untrusted (no_copy).

tier (levels: lead 3, look 2, weak 1)
  base         biallelic / hemizygous LoF 3; biallelic missense 2; two_hits_phase_unknown 2;
               dominant LoF 3 established, 2 some evidence or constrained, 1 otherwise; dominant
               missense 2; dominant_or_carrier 2 (LoF whose dominant reading is not supported
               becomes carrier); semidominant 2; x_linked_het 2; carrier = `carrier`.
  demotions    one level each (a carrier with any demotion becomes weak):
                 LoF may not remove the protein: stop/frameshift in the last exon, within 50 bp of
                   the last exon junction, or in the last 5% of the protein (nmd_escape,
                   late_truncation); start_lost (a later start codon may be used)
                 LoF only on non-canonical transcripts (lof_non_canonical_only:k/n)
                 biallelic, but gnomAD has homozygotes for the allele
                 every gnomAD dataset that has the site filters it (likely artefact-prone site)
                 gene with a near-identical copy or common copy-number change (calls unreliable)
                 the allele lies where short reads cannot be placed with certainty (table `hard_to_map`:
                   a segmental duplication, or a stretch that matches another place of GRCh38; reason
                   hard_to_map:<kinds>). Not taken off a second time in a gene of the rule above. The
                   quality rule cannot see these: the call passes it. Measured below
                 ClinVar benign / likely benign with 0 stars
                 kind splice: an insertion or deletion (splice_indel); see "splice" below
                 kind inframe: a repeat stretch, the ends of the protein, an insertion, a minor
                   transcript only; see "inframe" below
                 kind uorf: in frame with the CDS, a UTR that already holds such a start, one copy in
                   a recessive gene; see "uorf" below
  lead      worth bringing to a clinical geneticist: biallelic LoF in a recessive gene, or a
            single LoF in a gene where loss of one copy is an established cause, no caveat
  look      plausible but weaker: missense, splice prediction (never higher), in-frame change
            (never higher), upstream start (never higher), phase unknown, mechanism only
            supported, one caveat
  carrier   one copy in a recessive gene: no expected effect on the carrier's own health
  check     the call itself is low quality; confirm before reading anything into it
  weak      kept for completeness; the evidence argues against or is thin. Hidden by default.

Why a hard-to-map stretch takes a level off (measured on one public 30x genome whose parents are public too:
DRAGEN calls, coding sequence of canonical transcripts on the autosomes, only calls that pass `quality`)
  * alleles at <= 1e-4 or never observed: 30 in the 2.45 Mb of coding sequence inside such stretches (12.2 per
    Mb) against 88 in the 30.06 Mb outside (2.9 per Mb). Common alleles are 1.5 times as dense inside, so real
    diversity explains about 4.4 per Mb of the 12.2: roughly two in three are artefacts of read placement.
  * 13 of the 14 alleles that no population table has ever seen are inside.
  * 10 of the 30 are carried by both parents, which a real allele that rare almost never is (3 of 88 outside):
    the same reads are misplaced in each person, so a trio does not catch these.
  * By kind: segmental duplication that is not low-mappability, 11 alleles in 0.82 Mb, 2 in both parents;
    both, 17 in 1.40 Mb, 7 in both parents; low-mappability only, 2 in 0.23 Mb. The same direction on thin
    numbers, so every kind demotes and none removes: about one in three is real.
  One genome, one caller, no long-read truth. Without the table (`genomemo ingest regions`) nothing is demoted
  and the run records `inputs_present.hard_to_map` false.

splice (kind 'splice'; table `splice_pred`, `genomemo ingest splice`, SpliceAI 1.3.1: see ingest/splice.py)
  gathered  a carried allele whose largest raw SpliceAI delta score (window 50) is >= 0.2 (SPLICE_MIN) on the canonical
            transcript of a disease gene, in the scored regions: donor_region (last 3 exonic bases, intronic +3 to
            +6), acceptor_region (first exonic base, intronic -3 to -20), intron_near (intronic up to 50 bases) or
            exon (an exonic base inside the coding sequence). 0.2 is the ClinGen SVI cut-off for supporting splicing
            evidence (Walker et al. 2023, PMID 37352859); the canonical +-1, 2 stay with the LoF rule above. An allele
            that is already a LoF or missense row of the same gene keeps that kind (`details.splice.n_left_to_other_kind`).
  rules     every rule above, unchanged: ClinVar, frequency, pattern, quality, demotions. A dominant reading takes the
            LoF mechanism rule (a splicing change is read as a possible loss of function: argued, not measured). A
            splice row takes the other hits of its gene as second hits; a LoF or missense row never takes a splice
            row, and splice exclusions are counted apart (`details.splice.excluded`), so the rows and counts of the
            other kinds are the same with and without the table.
  cap       level 2 at most (look, reason splice_score / splice_change / splice_region): the assays below give a
            share of flagged alleles that are real far from what a LoF reading assumes, so nothing measured here
            supports lead.
  indel     one level off (splice_indel). Precautionary, on mixed evidence: in ClinVar's intronic splice regions the
            re-weighted P/LP share of flagged indels is 35.7% against 52.5% for SNVs, but over all regions it is
            35.6% against 32.4%; in the Walker assays (in scope) indels are found less often (sensitivity 0.533,
            16 of 30) at a specificity no worse than SNVs (0.977, 4 of 174 flagged).
  not assessed  deep intronic alleles (more than 50 bases from an exon; measured and left out, see the docstring of
            ingest/splice.py), exonic alleles outside the coding sequence
            and outside the junction regions, single-exon genes, alleles SpliceAI does not score (REF and ALT both
            longer than one base; a REF longer than 100 bases), chrM, and everything when SpliceAI or the table is
            missing (`details.splice.assessed` false). `details.splice` counts each sample's rare alleles by where
            they fall. A score below 0.2 is "no predicted effect", never "no effect on splicing".

Why these numbers (SpliceAI raw scores at window 50; all at the 0.2 cut-off unless stated; files under
data/results/splice_validation/)
  * Laboratory assays, independent of any predictor: Walker et al. 2023 Table S3 (RNA or minigene result per variant,
    seven genes; 1,951 rows mapped to GRCh38, every stated reference base equal to the FASTA). In scope, 385 rows
    with an abnormal splicing event and 1,173 without: sensitivity 0.735, specificity 0.957 (283 and 50 flagged);
    SNVs 0.752 / 0.954 (355 / 999), indels 0.533 / 0.977 (30 / 174). By region: donor_region 0.926 / 0.824
    (175 / 34), acceptor_region 0.890 / 0.965 (73 / 113), exon 0.410 / 0.962 (134 / 938), intron_near 0.333 / 0.955
    (3 / 88). walker_metrics.json, walker_metrics.tsv (scores d50, groups scope:in and region:*).
  * Smith & Kitzman 2023 (Genome Biology 24:294, PMID 38129864), assays in BRCA1, MLH1 and minigenes of FAS exon 6,
    RON exon 11, POU1F1 exon 2, WT1 exon 9, with the authors' own SpliceAI 1.3.1 scores (their annotation, window =
    exon length; this project did not run the model on them). Leaving out the canonical sites: 822 disruptive and
    2,844 not, sensitivity 0.381, specificity 0.947; without FAS and RON, 308 and 2,581: 0.841 / 0.945. In FAS and
    RON SpliceAI finds 0.304 and 0.071 of the disruptive variants; they hold 314 of the 372 disruptive deep-exonic
    variants (sensitivity 0.188 with them, 0.741 without). In those minigene exons most changes that alter how the
    exon is recognised are missed: a low score inside an exon says little. smith_kitzman_metrics.tsv / .json.
  * ClinVar, two stars and up (circular: submitters use SpliceAI as evidence, PP3 / BP4, and BP7 for a synonymous
    variant requires a splice prediction, so these are upper bounds, the synonymous B/LB most of all). Every P/LP;
    rare B/LB sampled to at most 600 per group (seed 20261208), so the specificities come from that subsample:
    SNVs in intronic splice regions 0.931 / 0.926 (1,193 P/LP, 1,200 B/LB of 25,289), synonymous in exonic
    splice regions 0.957 / 0.922 (235, 772 of 929), other synonymous 0.873 / 0.988 (118, 600 of 162,423),
    intronic 7-50 bases 0.744 / 0.983 (82, 600 of 24,947); indels in intronic splice regions 0.911 / 0.945 (90, 855
    of 3,479), intronic 7-50 0.444 / 0.982 (18, 600 of 1,888). Re-weighted to all rare B/LB, the share of flagged
    alleles that are P/LP is 52.5% (intronic splice regions), 5.2% (other synonymous), 12.8% (intronic 7-50): in an
    ordinary genome most flagged alleles are expected to be benign. clinvar_metrics.tsv / .json.
  * Burden: six genomes (the four registered samples and two public parents of one), 351 to 467 rare alleles in the
    scored regions per person, all scored. At >= 0.2, 10 to 18 per person at <= 1% and 2 to 6 at <= 1e-4 (at >= 0.5,
    2 to 4 and 1 to 2). Through these rules: lead 0, look 0 to 1, carrier 5 to 10, check 0 to 1, weak 1 to 2 rows
    per person. First an emulation: for the four registered samples `run_candidates` itself on a temporary
    `splice_pred` built from those scores (rows of the other kinds compared with the previous rules: none missing,
    none changed, the same exclusion counts); for the two parents only the splice rows (no LoF or missense rows to
    take precedence, no second hits from them). burden_final_scope.tsv, burden_final_raw.tsv, burden_final_tiers.tsv,
    before_after_emulated.json. Then the real run for the four registered samples (`ingest splice`: 1,163 alleles in
    scope, all scored, 13 minutes with two processes; then `candidates run`): 6 to 11 splice rows per person, every
    count inside the ranges above, none above tier look, and no row of another kind changed in any column.
  No genome here has an RNA test: whether any flagged allele changes splicing in these people is not known.

inframe (kind 'inframe'; ACMG/AMP 2015, Richards et al., PMID 25741868: PM4, a length change in a non-repeat region or a
stop loss, moderate evidence; BP3, an in-frame change in a repeat without known function, supporting benign)
  gathered  a carried allele that bcftools csq calls inframe_deletion, inframe_insertion, inframe_altering or stop_lost
            (INFRAME_TERMS) on a protein-coding, GENCODE-basic, non-readthrough transcript (`csq_all`). An allele that is
            already a LoF, missense or splice row of the same gene keeps that kind (`details.inframe.n_left_to_other_kind`:
            mostly an allele that is in-frame on one transcript and a frameshift, a start loss or a splice-site change on
            another). The row shows the canonical transcript when the change is in-frame there.
  rules     every rule above, unchanged: ClinVar, frequency, pattern, quality, the general demotions. The base level is the
            missense one (2 for every pattern but carrier): no predictor of an in-frame change's effect is used, and
            the length change is moderate evidence at best.
  cap       level 2 at most (look). Under PM4 alone an in-frame change is one moderate criterion; in the Bayesian
            reading of the ACMG rules (Tavtigian et al. 2018, PMID 29300386) that is odds of pathogenicity of about
            4.3, below the strong (18.7) that a LoF reading carries. Nothing measured here supports lead.
  demotions one level each (INFRAME demotions, on top of the general ones):
              inframe_repeat            an insertion or deletion whose stretch (the anchor base to the base after the
                                        change) touches GIAB's tandem repeats and homopolymers (table `tandem_repeats`);
                                        inframe_repeat_unknown when that table is missing (nothing can be ruled out)
              inframe_terminal          the last exon of a multi-exon transcript (:last_exon) or the first 10% of the
                                        protein (:start:<share>); not for a stop loss, which is at the end by definition
              inframe_insertion         an insertion (amino acids added) rather than a deletion
              inframe_non_canonical_only:k/n  in-frame on minor transcripts only
            A stop loss by a changed base takes neither the repeat nor the position rule. So tier look needs a deletion
            (or a stop loss) outside every repeat stretch, away from the last exon and the first tenth of the protein, on
            the canonical transcript, rare enough for its pattern (<= 1e-4 for a dominant reading), and none of the
            general demotions; the rest is weak, and one copy in a recessive gene is carrier (weak with any demotion).
            Gene constraint (LOEUF, missense Z, ClinGen HI) is not read: it did not separate the classes (below).
  not assessed  in-frame "delins" (REF and ALT both longer than one base, counted in `details.inframe.n_delins_not_
            assessed` for rare alleles over a disease gene's canonical coding sequence; none in the four registered
            genomes), in-frame changes in genes without a GenCC disease, chrM. `details.inframe` counts each sample's
            in-frame alleles (all, rare in a disease gene), what was left to another kind and why the rest was set aside.
  Wording: every in-frame row is 仅是线索; no row says the change is harmful, only that it changes the protein's length.

Why these rules (ClinVar in the lake; scripts and tables under data/results/inframe_validation/)
  * Set: ClinVar P / LP / P/LP against B / LB / B/LB, two stars and up, in-frame by bcftools csq on such a transcript
    (the same annotation run as `csq_all`, on every ClinVar allele with an in-frame length change), with no LoF term on
    any transcript of the gene; one row per allele. 924 P/LP and 1,486 B/LB; at <= 1% (the recessive cut-off) 923 and
    1,105, in 465 genes each side. clinvar_metrics.tsv / .json, analyze_clinvar.py; one star and up in *_stars1.*.
  * Repeat (rare, <= 1%): inside GIAB's tandem repeats and homopolymers 76 of 923 P/LP (8.2%) against 833 of 1,105 B/LB
    (75.4%), likelihood ratio 0.11 (0.12 with at most three alleles per gene and class). Counting copies of the
    repeating unit in the FASTA separates less well (4 copies or more: 0.08 but only 30 P/LP; 3 or more: 0.27), so
    the GIAB file is read, not the FASTA.
  * Outside the repeats, canonical transcript, rare (844 P/LP, 243 B/LB): last exon or first 10% of the protein 140
    (16.6%) against 106 (43.6%), ratio 0.38; insertion 83 (9.8%) against 58 (23.9%), 0.41; at <= 1e-4 (798 / 55): 0.37
    and 0.39. The last 10% of the protein did not separate (0.58 rare, 0.66 very rare; adjusted odds ratio 1.08, 95%
    interval 0.50-2.33) and is not used. In-frame on minor transcripts only: 3 P/LP against 67 B/LB (0.05).
    Adjusted odds ratios (logistic, the same 1,087 alleles): insertion 0.37 (0.19-0.73), last exon 0.24 (0.12-0.48),
    first 10% 0.31 (0.14-0.65).
  * Not used, measured: length (3 bases 1.6, 6-12 bases 0.5, 15 or more 0.8 over all rare; 1.8 outside repeats, a
    possible promotion left out on 19 benign alleles), ClinGen HI 3 (0.96), LOEUF < 0.45 (0.53: reversed, an effect
    of which genes ClinVar's benign in-frame alleles come from), missense Z >= 3.09 (0.88).
  * The rule as a whole, rare indels: no in-frame demotion for 635 of 923 P/LP (69%) and 112 of 1,105 B/LB (10%),
    ratio 6.8 kept and 0.35 demoted; at <= 1e-4, 602 of 873 against 22 of 216. Stop losses by one base: 52 of 53 P/LP
    kept against 17 of 30 B/LB rare, 51 of 52 against 0 of 6 at <= 1e-4 (3 P/LP and no B/LB lie in a repeat stretch,
    which is why the repeat rule leaves them alone).
  * Bias: ClinVar's benign in-frame alleles are mostly common repeat-length changes, and submitters use BS1, BP3 and PM4
    themselves, so the repeat and frequency ratios are partly circular and larger than in an unselected genome; the
    shares are ClinVar's mix, not a chance that a given allele is pathogenic. Outside the repeats only 243 rare benign
    alleles remain, so those ratios carry wide intervals. What the measurement does support: an in-frame change in a
    repeat stretch, near the ends of the protein or adding amino acids is, in ClinVar, mostly benign.
  * Burden: six genomes (the four registered samples and two public parents of one). Through these rules 1 to 6
    in-frame rows per person (median 2): lead 0, look 0, carrier 0 to 1, check 0 to 3, weak 0 to 3. For the four
    registered samples `run_candidates` itself, with the rows of the other kinds compared with the previous rules:
    none missing, none with a changed tier, the same exclusion and splice counts (one row of one sample once showed a
    different consequence text, a tie in the transcript order of `gather` that is not new). For the parents the
    gather functions and `evaluate` with the same precedence, without callable regions or read-backed phase.
    burden_rule_tiers.tsv, burden_rule.json, before_after.json, burden_rule.py. Then the real run for the four registered
    samples (`candidates run` with the table `tandem_repeats`): the same in-frame rows by tier as the emulation (none at
    look or lead), and no in-frame "delins" in any of them.
  No genome here has a functional test or family data for any in-frame allele: whether any of them matters is not known.

uorf (kind 'uorf'; Whiffin et al. 2020, Nat Commun 11:2523, PMID 32461616; definitions and classifier in utr5.py)
  gathered  a carried allele (not chrM) every base of which lies in the 5' UTR of the canonical (MANE Select) transcript
            of a disease gene, on one exon, that is not already a row of another kind in that gene
            (`details.uorf.n_left_to_other_kind`), and that
              (a) creates an ATG wholly in the UTR with a strong or moderate Kozak (-3 A/G, +4 G) whose reading frame has
                  no stop wholly inside the UTR (it runs into the CDS out of frame, or in frame: an N-terminal
                  extension), and that is not in frame inside an ORF already open upstream; or
              (b) changes (SNV, MNV) or bypasses (insertion, deletion) the stop of an existing upstream ORF whose ATG, the
                  strongest of those converging on that stop, has a strong or moderate Kozak, so that it now runs into
                  the CDS.
            Where an allele does several such things, the row shows one: out of frame before in frame, then the stronger
            Kozak, a gained start before a lost stop, the most upstream. Gathered at any frequency; the frequency rule
            below drops the common ones (`details.uorf.excluded.too_common`). Set aside and counted for the rare alleles
            (<= 1%) in `details.uorf.rare_set_aside`: a uORF created or elongated that stops inside the UTR
            (stops_in_utr), a weak or unreadable Kozak (kozak_weak, kozak_unknown), an ATG inside an open ORF
            (inside_open_orf); the event that gets furthest through the rule decides. Rare alleles that cannot be
            assessed are counted in `details.uorf.rare_not_assessed` (across the UTR boundary or an exon junction, a REF
            that is not the FASTA's).
  rules     every rule above, unchanged: ClinVar, frequency (1e-4 for a dominant reading, 1% for a recessive one),
            pattern, quality, the general demotions. A dominant reading takes the LoF mechanism rule, as a splice row
            does: less normal protein is a partial loss of function (argued by the paper, not measured here). A uorf row
            takes the other hits of its gene, of every kind, as second hits; no other row takes it (SOURCE_RANK), so no
            row of another kind changes with or without this kind.
  cap       level 2 at most (look; UORF_MAX_LEVEL), never lead: the ClinVar separation below is ClinVar's world and partly
            circular, the paper's MAPS puts these starts at the selection level of an average missense change, not of a
            LoF, and no genome here has a functional test.
  demotions one level each (on top of the general ones; a carrier with any demotion becomes weak):
              uorf_n_terminal_extension  the start is in frame with the CDS (a longer protein rather than less protein;
                                         precautionary, see below)
              uorf_existing_oorf         the reference UTR already holds an ATG with a strong or moderate Kozak that
                                         runs into the CDS (the paper's genes where one more such start matters less;
                                         argued by the paper, not significant here)
              uorf_carrier_only          one copy in a recessive gene (pattern carrier, or dominant_or_carrier read as
                                         carrier): tier carrier becomes weak. Two copies (biallelic) keep look.
            Insertions and deletions are not demoted. Reasons: uorf_effect:<uaug_oorf | uaug_extension | ustop_oorf |
            ustop_extension>, uorf_kozak:<strong | moderate>, uorf_distance:<bases from the A of the start to the CDS;
            for a lost stop, from the start whose Kozak is shown>. Row columns: uorf_effect, uorf_kozak, uorf_distance;
            transcript_id is the canonical transcript, consequence its bcftools csq consequence.
  not assessed  other transcripts' 5' UTRs; changes inside a uORF that keep its start and stop; the loss of an upstream
            ATG; a change of the bases around an existing start; iron-responsive elements and other structural
            elements; promoters; 5' UTR repeats (FMR1: the repeats module); splicing of UTR exons; 3' UTRs; alleles
            across the UTR boundary or an exon junction; an ATG in the first 3 bases of the annotated UTR (Kozak
            unreadable, set aside); sorfs.org evidence of translation; chrM; everything when the gene models, the
            reference FASTA or samtools are missing (`details.uorf.assessed` false, with a reason).
  Wording: every uorf row is 仅是线索; no row says the change is harmful or that it lowers the protein, only that
  ribosomes may start there and that in some genes such a start lowers the amount of normal protein.

Why these rules (measured before the build: ClinVar in the lake, release 2026-11-29; gnomAD v4.1; six genomes; numbers
from data/results/utr5_validation/NOTES.md, aggregate only)
  * ClinVar, 18,174 alleles in the canonical 5' UTRs of disease genes: the gathered class (the paper's high-impact
    class) holds 40 of 281 P/LP (14.2%) against 68 of 5,624 rare B/LB (1.21%), ratio 11.8 [95% 8.1-17.1]; two stars and
    up 18.4 [9.4-36.0]. A weak or unreadable Kozak does not separate (1.5 [0.5-4.7]); a uORF created or elongated
    inside the UTR weakly (3.2 [1.7-6.2]; 0 of 83 two-star P/LP). Inside the class: an ATG inside an open ORF 0 of 40
    P/LP against 8 of 68 B/LB (p 0.025: set aside); an N-terminal extension 8 against 25 (ratio 0.54 [0.27-1.09],
    p 0.08: a precautionary demotion, as splice_indel); an existing oORF 2 against 8 (0.43 [0.09-1.9]); a ClinGen HI 3
    gene 19 against 9 (3.6 [1.8-7.2]: the mechanism rule); indels 11 against 10 (1.9 [0.9-4.0]: not demoted).
    Biased: partly circular, ascertained (57 of the 68 B/LB lie within 50 bases of the CDS), ClinVar's mix.
  * ClinVar's own class alleles read through this rule as if unknown (one trusted heterozygous call each, gnomAD
    frequencies): P/LP 11 look, 6 carrier, 23 weak of 40; rare B/LB 2 look, 22 carrier, 32 weak, 8 not gathered, 4 too
    common of 68. Tier look separates (11 against 2); one copy in a recessive gene does not (6 against 22), hence
    uorf_carrier_only. As a homozygous call 16 of 40 against 18 of 68 reach look: separates poorly, but expected in at
    most about 1 genome in 3,000. Those counts are the measurement's; the classifier as built gathers 39 of the 40
    P/LP (one insertion holds N bases: not assessed) and 59 of the 68 (8 inside an open ORF, and one in-frame copy of
    an existing ATG, read as an internal ATG since the review: utr5.py, "Two changes made at review").
  * Burden: six genomes, 30 to 46 rare 5' UTR alleles in disease genes each, none of the class (0 of 236). From every
    possible class SNV in gnomAD v4.1: 0.11 rows per genome expected for East Asians (weak 0.108, look 0.003, lead 0),
    0.16 over all of gnomAD; about 1 genome in 10 would get a row, nearly always weak, about 1 in 300 a look row. A
    known pathogenic allele of the class: about 0.00005 per East Asian genome.
  No genome here has a ribosome-profiling, reporter or expression test: whether any flagged allele changes how much
  protein is made is not known.
"""

from __future__ import annotations

from typing import Any

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import typer

from . import db, phasing, staging
from .config import LAKE, expected_copies, get_sample, sample_sex
from .genotype import copy_conflict, depth_floor
from .queries import _rows, has_table
from .screen import MIN_AN_EAS

LOF_TERMS = ["stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost"]
AM_LIKELY_PATHOGENIC = 0.564  # AlphaMissense authors' cut-off (ingest/alphamissense.py)
RARE_DOMINANT = 1e-4
RARE_RECESSIVE = 0.01
MIN_GQ = 20
MIN_DP = 10
HET_VAF = (0.25, 0.75)
HOM_MIN_VAF = 0.8
LOEUF_CONSTRAINED = 0.45  # gnomAD help (constraint): "LOEUF < 0.45 ... if a hard threshold is needed"
MIS_Z_CONSTRAINED = 3.09  # Samocha et al. 2014; shown as context only, never decides a tier
LATE_TRUNCATION = 0.95
# Genes whose small variants a short-read VCF cannot call reliably: the pseudogene and copy-number entries of
# tools.BLIND_SPOT_GENES. Its repeat loci are not here: other variants of those genes are read normally.
BLIND_SPOT_GENES = {"GBA1", "GBA", "PMS2", "CYP21A2", "CYP2D6", "SMN1", "SMN2", "HBA1", "HBA2"}
SCREEN_SIGS = ("risk", "protective", "drug_response")  # screen.py lists these as well as P/LP
BENIGN = ("B", "LB", "B/LB")
TIER_ORDER = ["lead", "look", "carrier", "check", "weak"]
TIER_MEANING = {
    "lead": "a lead worth bringing to a clinical geneticist (not a diagnosis): biallelic LoF in a recessive "
            "gene, or one LoF in a gene where losing one copy is an established cause, with no caveat",
    "look": "plausible but weaker: AlphaMissense missense, two hits with phase unknown, LoF mechanism only "
            "supported, or one caveat",
    "carrier": "one copy in a recessive gene: no expected effect on the person's own health",
    "check": "the call itself is low quality; confirm before reading anything into it",
    "weak": "evidence argues against or is thin (several caveats, mechanism unlikely); hidden by default",
}  # fmt: skip
LEVEL_TIER = {3: "lead", 2: "look", 1: "weak"}
RECESSIVE_PATTERNS = ("biallelic", "two_hits_phase_unknown", "carrier")
KIND_ORDER = ["lof", "missense", "splice", "inframe", "uorf"]
SPLICE_MIN = 0.2  # SpliceAI raw delta score that makes a splice row (see "splice" in the docstring)
SPLICE_MAX_LEVEL = 2  # a splice prediction alone never reaches tier lead
# In-frame changes of the protein's length (see "inframe" in the docstring): bcftools csq's names on csq_all.
INFRAME_TERMS = ["inframe_insertion", "inframe_deletion", "inframe_altering", "stop_lost"]
INFRAME_MAX_LEVEL = 2  # no predictor for this kind: never above tier look
INFRAME_START_FRACTION = 0.10  # an in-frame change in the first 10% of the protein loses a level (measured)
INFRAME_FIELDS = ["inframe_change", "inframe_aa", "in_tandem_repeat"]
# 5' UTR alleles that make an upstream start run into the coding sequence (see "uorf" in the docstring; utr5.py).
UORF_MAX_LEVEL = 2  # never above tier look
UORF_FIELDS = ["uorf_effect", "uorf_kozak", "uorf_distance"]
# A row takes as second hits only the rows of kinds read before its own, so adding a kind never changes another row.
SOURCE_RANK = {"candidate": 0, "clinvar_plp": 0, "splice": 1, "inframe": 2, "uorf": 3}


# --------------------------------------------------------------------------- gathering


def _optional(con, table: str, cols: str) -> str:
    """The table if it exists, else an empty relation with the given columns (`name TYPE, ...`)."""
    if has_table(con, table):
        return table
    nulls = ", ".join(f"NULL::{c.split()[1]} AS {c.split()[0]}" for c in cols.split(","))
    return f"(SELECT {nulls} WHERE false)"


def gather(con, sample: str) -> list[dict[str, Any]]:
    """Every carried allele with a predicted LoF or AlphaMissense-pathogenic missense, per gene,
    with the context the rules need. No filtering by gene, frequency or ClinVar yet."""
    lof = "[" + ", ".join(f"'{t}'" for t in LOF_TERMS) + "]"
    am = _optional(con, "alphamissense", "chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, "
                   "transcript_id VARCHAR, am_pathogenicity FLOAT, am_class VARCHAR")  # fmt: skip
    dosage = _optional(con, "gene_dosage", "gene VARCHAR, hi_score INTEGER, ts_score INTEGER")
    constraint = _optional(con, "gene_constraint", "gene_id VARCHAR, loeuf DOUBLE, pli DOUBLE, mis_z DOUBLE")
    hard = _optional(con, "hard_to_map", "chrom VARCHAR, start_pos INTEGER, end_pos INTEGER, kind VARCHAR")
    have = {t: {r[0] for r in con.execute(f'DESCRIBE "{t}"').fetchall()} for t in ("freq", "clinvar")}

    def col(alias: str, table: str, name: str, typ: str, as_: str) -> str:
        # Columns a minimal (older or synthetic) table may lack are read as NULL.
        return f"{alias}.{name} AS {as_}" if name in have[table] else f"NULL::{typ} AS {as_}"

    optional_cols = ", ".join([
        col("f", "freq", "nhomalt", "DOUBLE", "nhomalt_gnomad"),
        col("f", "freq", "filter_exomes", "VARCHAR", "gnomad_filter_exomes"),
        col("f", "freq", "filter_genomes", "VARCHAR", "gnomad_filter_genomes"),
        col("v", "clinvar", "review_status", "VARCHAR", "clinvar_review_status"),
        col("v", "clinvar", "clnsigconf", "VARCHAR", "clinvar_clnsigconf"),
        col("v", "clinvar", "conflicting_with_plp", "BOOLEAN", "clinvar_conflicting_with_plp"),
    ])
    return _rows(
        con,
        f"""
        WITH mine AS (SELECT * FROM calls WHERE sample = $sample AND chrom <> 'chrM'),
        q AS (
          SELECT q.*,
                 q.biotype = 'protein_coding' AND q.is_basic AND NOT q.is_readthrough
                   AND list_has_any(string_split(q.consequence, '&'), {lof}) AS is_lof,
                 q.biotype = 'protein_coding' AND q.is_basic AND NOT q.is_readthrough
                   AND list_contains(string_split(q.consequence, '&'), 'missense') AS is_mis,
                 q.is_canonical OR q.is_mane_select AS is_main
          FROM csq_all q SEMI JOIN mine m USING (chrom, pos, ref, alt)
        ),
        a AS (SELECT a.* FROM {am} a SEMI JOIN mine m USING (chrom, pos, ref, alt)),
        am_tx AS (  -- AlphaMissense on a transcript where Ensembl also calls the allele missense
          SELECT q.chrom, q.pos, q.ref, q.alt, q.gene, max(a.am_pathogenicity) AS am_score,
                 bool_or(q.is_main) AS am_on_main
          FROM q JOIN a ON a.chrom = q.chrom AND a.pos = q.pos AND a.ref = q.ref AND a.alt = q.alt
                       AND a.transcript_id = q.transcript_id
          WHERE q.is_mis GROUP BY ALL
        ),
        am_any AS (SELECT chrom, pos, ref, alt, max(am_pathogenicity) AS am_score FROM a GROUP BY ALL),
        per_gene AS (
          SELECT chrom, pos, ref, alt, gene, any_value(gene_id) AS gene_id,
                 bool_or(is_lof) AS any_lof,
                 bool_or(is_lof AND is_main) AS lof_on_canonical,
                 count(DISTINCT transcript_id) FILTER (WHERE is_lof) AS n_tx_lof,
                 list(DISTINCT transcript_id ORDER BY transcript_id) FILTER (WHERE is_lof) AS lof_transcripts,
                 max(n_coding_tx_spanning) AS n_coding_tx_spanning,
                 bool_or(is_mis) AS any_missense,
                 first(struct_pack(transcript_id, consequence, aa_change, dna_change, exon_rank, n_exons, nmd_escape,
                                   protein_pos, protein_length, is_main)
                       ORDER BY is_lof DESC, is_mis DESC, is_main DESC, is_mane_plus_clinical DESC,
                                coalesce(tsl, 9), transcript_id) AS lof_or_mis,
                 first(struct_pack(transcript_id, consequence, aa_change, dna_change, exon_rank, n_exons, nmd_escape,
                                   protein_pos, protein_length, is_main)
                       ORDER BY is_mis DESC, is_main DESC, coalesce(tsl, 9), transcript_id) AS mis_row,
                 first(consequence ORDER BY is_main DESC, transcript_id) FILTER (WHERE is_main) AS consequence_canonical
          FROM q GROUP BY chrom, pos, ref, alt, gene
        ),
        scored AS (
          SELECT p.*, coalesce(t.am_score, CASE WHEN p.any_missense THEN x.am_score END) AS am_score,
                 t.am_score IS NOT NULL AS am_transcript_matched, coalesce(t.am_on_main, false) AS am_on_main
          FROM per_gene p
          LEFT JOIN am_tx t USING (chrom, pos, ref, alt, gene)
          LEFT JOIN am_any x USING (chrom, pos, ref, alt)
        )
        SELECT s.*, c.vtype, c.zygosity, c.gt, c.phased, c.ps, c.dp, c.gq, c.vaf, c.filter, c.in_callable,
               f.af AS af_gnomad, CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END AS af_gnomad_eas,
               f.an_eas AS an_gnomad_eas, f.af_wbbc, {optional_cols},
               v.sig AS clinvar_sig, v.stars AS clinvar_stars,
               v.variation_id AS clinvar_variation_id, v.rsid, v.conditions AS clinvar_conditions,
               coalesce(v.is_plp, false) AS clinvar_is_plp,
               m.moi_set, coalesce(m.in_acmg_sf, false) AS in_acmg_sf,
               d.hi_score, d.ts_score, k.loeuf, k.pli, k.mis_z,
               (SELECT list(DISTINCT h.kind ORDER BY h.kind) FROM {hard} h  -- any base of REF inside a stretch
                WHERE h.chrom = s.chrom AND h.start_pos <= s.pos + length(s.ref) - 1 AND h.end_pos >= s.pos) AS hard_to_map,
               (SELECT list(DISTINCT g.disease ORDER BY g.disease) FROM gene_disease g
                WHERE g.gene = s.gene AND g.classification IN ('Definitive', 'Strong', 'Moderate')) AS diseases
        FROM scored s
        JOIN mine c USING (chrom, pos, ref, alt)
        LEFT JOIN freq f USING (chrom, pos, ref, alt)
        LEFT JOIN clinvar v USING (chrom, pos, ref, alt)
        LEFT JOIN gene_moi m ON m.gene = s.gene
        LEFT JOIN {dosage} d ON d.gene = s.gene
        LEFT JOIN {constraint} k ON k.gene_id = s.gene_id
        WHERE s.any_lof OR (s.any_missense AND s.am_score > {AM_LIKELY_PATHOGENIC})
        ORDER BY chrom_rank(chrom), pos, ref, alt, gene
        """,
        {"sample": sample},
    )


def gather_splice(con, sample: str) -> list[dict[str, Any]]:
    """Carried alleles whose SpliceAI score (table `splice_pred`) reaches SPLICE_MIN inside the scored regions, per
    gene, with the same context columns as `gather`. Empty when the table does not exist (then nothing is assessed this
    way). A row outside the scope (`ingest.splice.scope_sql`: written under a wider rule) is never read."""
    from .ingest.splice import scope_sql

    if not has_table(con, "splice_pred"):
        return []
    if "in_cds" not in {r[0] for r in con.execute('DESCRIBE "splice_pred"').fetchall()}:
        return []  # written before the scope rule: which exonic rows are coding cannot be told
    dosage = _optional(con, "gene_dosage", "gene VARCHAR, hi_score INTEGER, ts_score INTEGER")
    constraint = _optional(con, "gene_constraint", "gene_id VARCHAR, loeuf DOUBLE, pli DOUBLE, mis_z DOUBLE")
    hard = _optional(con, "hard_to_map", "chrom VARCHAR, start_pos INTEGER, end_pos INTEGER, kind VARCHAR")
    csq = _optional(con, "csq", "chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, transcript_id VARCHAR, "
                    "consequence VARCHAR, aa_change VARCHAR")  # fmt: skip
    have = {t: {r[0] for r in con.execute(f'DESCRIBE "{t}"').fetchall()} for t in ("freq", "clinvar")}

    def col(alias: str, table: str, name: str, typ: str, as_: str) -> str:
        return f"{alias}.{name} AS {as_}" if name in have[table] else f"NULL::{typ} AS {as_}"

    optional_cols = ", ".join([
        col("f", "freq", "nhomalt", "DOUBLE", "nhomalt_gnomad"),
        col("f", "freq", "filter_exomes", "VARCHAR", "gnomad_filter_exomes"),
        col("f", "freq", "filter_genomes", "VARCHAR", "gnomad_filter_genomes"),
        col("v", "clinvar", "review_status", "VARCHAR", "clinvar_review_status"),
        col("v", "clinvar", "clnsigconf", "VARCHAR", "clinvar_clnsigconf"),
        col("v", "clinvar", "conflicting_with_plp", "BOOLEAN", "clinvar_conflicting_with_plp"),
    ])
    return _rows(
        con,
        f"""
        WITH mine AS (SELECT * FROM calls WHERE sample = $sample AND chrom <> 'chrM'),
        s AS (SELECT sp.* FROM splice_pred sp SEMI JOIN mine m USING (chrom, pos, ref, alt)
              WHERE sp.status = 'scored' AND sp.ds_max >= {SPLICE_MIN} AND {scope_sql("sp")})
        SELECT s.chrom, s.pos, s.ref, s.alt, s.gene, s.gene_id, true AS is_splice,
               s.transcript_id AS splice_transcript, s.ds_max::DOUBLE AS splice_score, s.ds_max_kind AS splice_change,
               s.ds_max_pos AS splice_change_pos, s.ds_max_masked::DOUBLE AS splice_score_masked, s.region AS splice_region,
               s.junction_distance AS splice_junction_distance, s.junction_side AS splice_junction_side,
               s.in_exon AS splice_in_exon, s.tool || ' ' || s.tool_version || ', window ' || s.max_distance AS splice_tool,
               s.ds_ag::DOUBLE AS splice_ds_ag, s.ds_al::DOUBLE AS splice_ds_al, s.ds_dg::DOUBLE AS splice_ds_dg,
               s.ds_dl::DOUBLE AS splice_ds_dl,
               q.consequence AS consequence_canonical, q.aa_change AS splice_aa_change,
               c.vtype, c.zygosity, c.gt, c.phased, c.ps, c.dp, c.gq, c.vaf, c.filter, c.in_callable,
               f.af AS af_gnomad, CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END AS af_gnomad_eas,
               f.an_eas AS an_gnomad_eas, f.af_wbbc, {optional_cols},
               v.sig AS clinvar_sig, v.stars AS clinvar_stars,
               v.variation_id AS clinvar_variation_id, v.rsid, v.conditions AS clinvar_conditions,
               coalesce(v.is_plp, false) AS clinvar_is_plp,
               m.moi_set, coalesce(m.in_acmg_sf, false) AS in_acmg_sf,
               d.hi_score, d.ts_score, k.loeuf, k.pli, k.mis_z,
               (SELECT list(DISTINCT h.kind ORDER BY h.kind) FROM {hard} h
                WHERE h.chrom = s.chrom AND h.start_pos <= s.pos + length(s.ref) - 1 AND h.end_pos >= s.pos) AS hard_to_map,
               (SELECT list(DISTINCT g.disease ORDER BY g.disease) FROM gene_disease g
                WHERE g.gene = s.gene AND g.classification IN ('Definitive', 'Strong', 'Moderate')) AS diseases
        FROM s
        JOIN mine c USING (chrom, pos, ref, alt)
        LEFT JOIN {csq} q ON q.chrom = s.chrom AND q.pos = s.pos AND q.ref = s.ref AND q.alt = s.alt
                           AND q.transcript_id = s.transcript_id
        LEFT JOIN freq f USING (chrom, pos, ref, alt)
        LEFT JOIN clinvar v USING (chrom, pos, ref, alt)
        LEFT JOIN gene_moi m ON m.gene = s.gene
        LEFT JOIN {dosage} d ON d.gene = s.gene
        LEFT JOIN {constraint} k ON k.gene_id = s.gene_id
        ORDER BY chrom_rank(chrom), pos, ref, alt, gene
        """,
        {"sample": sample},
    )


def gather_inframe(con, sample: str) -> list[dict[str, Any]]:
    """Carried alleles that change the protein's length without shifting the reading frame (INFRAME_TERMS on a
    protein-coding, GENCODE-basic, non-readthrough transcript of `csq_all`), per gene, with the same context columns as
    `gather`, the transcript row to show (`inframe_row`: canonical first) and `in_tandem_repeat` (True | False, None
    when the table `tandem_repeats` is missing). The caller drops alleles that are already a row of another kind."""
    terms = "[" + ", ".join(f"'{t}'" for t in INFRAME_TERMS) + "]"
    dosage = _optional(con, "gene_dosage", "gene VARCHAR, hi_score INTEGER, ts_score INTEGER")
    constraint = _optional(con, "gene_constraint", "gene_id VARCHAR, loeuf DOUBLE, pli DOUBLE, mis_z DOUBLE")
    hard = _optional(con, "hard_to_map", "chrom VARCHAR, start_pos INTEGER, end_pos INTEGER, kind VARCHAR")
    # the anchor base through the base after the change: an insertion sits between pos and pos + 1
    repeat = ("(SELECT count(*) > 0 FROM tandem_repeats t WHERE t.chrom = p.chrom AND t.start_pos <= p.pos + length(p.ref) "
              "AND t.end_pos >= p.pos)") if has_table(con, "tandem_repeats") else "NULL::BOOLEAN"  # fmt: skip
    have = {t: {r[0] for r in con.execute(f'DESCRIBE "{t}"').fetchall()} for t in ("freq", "clinvar")}

    def col(alias: str, table: str, name: str, typ: str, as_: str) -> str:
        return f"{alias}.{name} AS {as_}" if name in have[table] else f"NULL::{typ} AS {as_}"

    optional_cols = ", ".join([
        col("f", "freq", "nhomalt", "DOUBLE", "nhomalt_gnomad"),
        col("f", "freq", "filter_exomes", "VARCHAR", "gnomad_filter_exomes"),
        col("f", "freq", "filter_genomes", "VARCHAR", "gnomad_filter_genomes"),
        col("v", "clinvar", "review_status", "VARCHAR", "clinvar_review_status"),
        col("v", "clinvar", "clnsigconf", "VARCHAR", "clinvar_clnsigconf"),
        col("v", "clinvar", "conflicting_with_plp", "BOOLEAN", "clinvar_conflicting_with_plp"),
    ])
    return _rows(
        con,
        f"""
        WITH mine AS (SELECT * FROM calls WHERE sample = $sample AND chrom <> 'chrM'),
        q AS (
          SELECT q.*, q.is_canonical OR q.is_mane_select AS is_main,
                 list_has_any(string_split(q.consequence, '&'), {terms}) AS is_inframe_tx
          FROM csq_all q SEMI JOIN mine m USING (chrom, pos, ref, alt)
          WHERE q.biotype = 'protein_coding' AND q.is_basic AND NOT q.is_readthrough
        ),
        p AS (
          SELECT chrom, pos, ref, alt, gene, any_value(gene_id) AS gene_id,
                 bool_or(is_inframe_tx AND is_main) AS inframe_on_canonical,
                 count(DISTINCT transcript_id) FILTER (WHERE is_inframe_tx) AS n_tx_inframe,
                 max(n_coding_tx_spanning) AS n_coding_tx_spanning,
                 first(struct_pack(transcript_id, consequence, aa_change, dna_change, exon_rank, n_exons, protein_pos,
                                   protein_length, is_main)
                       ORDER BY is_inframe_tx DESC, is_main DESC, is_mane_plus_clinical DESC, coalesce(tsl, 9),
                                transcript_id, consequence, aa_change) AS inframe_row,
                 first(consequence ORDER BY transcript_id, consequence) FILTER (WHERE is_main) AS consequence_canonical
          FROM q GROUP BY chrom, pos, ref, alt, gene
          HAVING bool_or(is_inframe_tx)
        )
        SELECT p.*, true AS is_inframe, {repeat} AS in_tandem_repeat,
               c.vtype, c.zygosity, c.gt, c.phased, c.ps, c.dp, c.gq, c.vaf, c.filter, c.in_callable,
               f.af AS af_gnomad, CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END AS af_gnomad_eas,
               f.an_eas AS an_gnomad_eas, f.af_wbbc, {optional_cols},
               v.sig AS clinvar_sig, v.stars AS clinvar_stars,
               v.variation_id AS clinvar_variation_id, v.rsid, v.conditions AS clinvar_conditions,
               coalesce(v.is_plp, false) AS clinvar_is_plp,
               m.moi_set, coalesce(m.in_acmg_sf, false) AS in_acmg_sf,
               d.hi_score, d.ts_score, k.loeuf, k.pli, k.mis_z,
               (SELECT list(DISTINCT h.kind ORDER BY h.kind) FROM {hard} h
                WHERE h.chrom = p.chrom AND h.start_pos <= p.pos + length(p.ref) - 1 AND h.end_pos >= p.pos) AS hard_to_map,
               (SELECT list(DISTINCT g.disease ORDER BY g.disease) FROM gene_disease g
                WHERE g.gene = p.gene AND g.classification IN ('Definitive', 'Strong', 'Moderate')) AS diseases
        FROM p
        JOIN mine c USING (chrom, pos, ref, alt)
        LEFT JOIN freq f USING (chrom, pos, ref, alt)
        LEFT JOIN clinvar v USING (chrom, pos, ref, alt)
        LEFT JOIN gene_moi m ON m.gene = p.gene
        LEFT JOIN {dosage} d ON d.gene = p.gene
        LEFT JOIN {constraint} k ON k.gene_id = p.gene_id
        ORDER BY chrom_rank(chrom), pos, ref, alt, gene
        """,
        {"sample": sample},
    )


def gather_uorf(con, sample: str) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Carried alleles in the 5' UTR of a disease gene's canonical transcript that the uorf rule reads (`utr5.py`: an
    upstream ATG gained, or the stop of an upstream ORF lost, so that a start with a strong or moderate Kozak runs into
    the coding sequence; a gained ATG not inside an ORF already open), per gene, at any frequency (the frequency rule is
    `classify`'s), with the same context columns as `gather` and the reading (`uorf_effect`, `uorf_kozak`,
    `uorf_distance`, `uorf_existing_oorf`, `uorf_transcript`). The caller drops alleles that are already a row of another
    kind.

    Also returns what was assessed (`details.uorf`), counted as allele x gene pairs (one canonical transcript per gene):
    every carried allele touching such a UTR (`n_alleles`), and of those at or below 1% (`n_rare`) how many were not
    assessed and why (`rare_not_assessed`), how many changed no upstream start or stop (`n_rare_no_event`), how many were
    set aside and by which rule (`rare_set_aside`: the event that gets furthest through the rule decides), and how many
    were gathered (`n_rare_gathered`). `assessed` is False, with a reason, when the gene models, the reference FASTA or
    samtools are missing."""
    from . import utr5

    why = utr5.missing_inputs(con)
    if why:
        return [], {"assessed": False, "reason": why}
    models = {m.transcript_id: m for m in utr5.load_models(con)}
    con.execute("CREATE OR REPLACE TEMP TABLE _utr5 (transcript_id VARCHAR, chrom VARCHAR, start_pos INTEGER, "
                "end_pos INTEGER)")  # fmt: skip
    con.executemany("INSERT INTO _utr5 VALUES (?, ?, ?, ?)",
                    [(m.transcript_id, m.chrom, s, e) for m in models.values() for s, e in m.segments])  # fmt: skip
    # Every allele that touches a UTR base: its REF bases, and for an insertion the anchor and the base after it.
    touching = con.execute(
        f"""
        WITH mine AS (SELECT chrom, pos, ref, alt FROM calls WHERE sample = ? AND chrom <> 'chrM')
        SELECT DISTINCT m.chrom, m.pos, m.ref, m.alt, u.transcript_id,
               greatest(coalesce(f.af, 0), coalesce(CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END, 0),
                        coalesce(f.af_wbbc, 0)) AS af
        FROM mine m
        JOIN _utr5 u ON u.chrom = m.chrom AND u.end_pos >= m.pos
                    AND u.start_pos <= m.pos + length(m.ref) - 1 + (length(m.ref) = 1 AND length(m.alt) > 1)::INTEGER
        LEFT JOIN freq f ON f.chrom = m.chrom AND f.pos = m.pos AND f.ref = m.ref AND f.alt = m.alt
        ORDER BY m.chrom, m.pos, m.ref, m.alt, u.transcript_id
        """,
        [sample],
    ).fetchall()
    not_assessed: dict[str, int] = {}
    set_aside: dict[str, int] = {}
    n_rare = n_rare_assessed = n_rare_gathered = 0
    hits = []
    for chrom, pos, ref, alt, tid, af in touching:
        m = models[tid]
        found = utr5.classify(m, pos, ref, alt)
        reading = found.reading
        if reading is not None:
            hits.append((chrom, pos, ref, alt, m.gene, m.gene_id, tid, reading.label, reading.kozak, reading.distance,
                         m.existing_oorf))  # fmt: skip
        if af > RARE_RECESSIVE:
            continue
        n_rare += 1
        if not found.assessed:
            not_assessed[found.reason or "unknown"] = not_assessed.get(found.reason or "unknown", 0) + 1
            continue
        n_rare_assessed += 1
        best = found.best
        if reading is not None:
            n_rare_gathered += 1
        elif best is not None and best.set_aside:
            set_aside[best.set_aside] = set_aside.get(best.set_aside, 0) + 1
    coverage = {
        "assessed": True, "max_tier": LEVEL_TIER[UORF_MAX_LEVEL], "kozak_read": list(utr5.READ_KOZAK),
        "n_transcripts": len(models), "utr_bases": sum(m.length for m in models.values()),
        "n_alleles": len(touching), "n_rare": n_rare, "n_rare_assessed": n_rare_assessed,
        "rare_not_assessed": not_assessed, "n_rare_no_event": n_rare_assessed - n_rare_gathered - sum(set_aside.values()),
        "rare_set_aside": set_aside, "n_rare_gathered": n_rare_gathered, "n_gathered": len(hits),
    }  # fmt: skip
    con.execute("DROP TABLE _utr5")
    if not hits:
        return [], coverage
    con.execute("CREATE OR REPLACE TEMP TABLE _uorf_hits (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, "
                "gene VARCHAR, gene_id VARCHAR, transcript_id VARCHAR, effect VARCHAR, kozak VARCHAR, distance INTEGER, "
                "existing_oorf BOOLEAN)")  # fmt: skip
    con.executemany("INSERT INTO _uorf_hits VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", hits)
    dosage = _optional(con, "gene_dosage", "gene VARCHAR, hi_score INTEGER, ts_score INTEGER")
    constraint = _optional(con, "gene_constraint", "gene_id VARCHAR, loeuf DOUBLE, pli DOUBLE, mis_z DOUBLE")
    hard = _optional(con, "hard_to_map", "chrom VARCHAR, start_pos INTEGER, end_pos INTEGER, kind VARCHAR")
    csq = _optional(con, "csq", "chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, transcript_id VARCHAR, "
                    "consequence VARCHAR, aa_change VARCHAR")  # fmt: skip
    have = {t: {r[0] for r in con.execute(f'DESCRIBE "{t}"').fetchall()} for t in ("freq", "clinvar")}

    def col(alias: str, table: str, name: str, typ: str, as_: str) -> str:
        return f"{alias}.{name} AS {as_}" if name in have[table] else f"NULL::{typ} AS {as_}"

    optional_cols = ", ".join([
        col("f", "freq", "nhomalt", "DOUBLE", "nhomalt_gnomad"),
        col("f", "freq", "filter_exomes", "VARCHAR", "gnomad_filter_exomes"),
        col("f", "freq", "filter_genomes", "VARCHAR", "gnomad_filter_genomes"),
        col("v", "clinvar", "review_status", "VARCHAR", "clinvar_review_status"),
        col("v", "clinvar", "clnsigconf", "VARCHAR", "clinvar_clnsigconf"),
        col("v", "clinvar", "conflicting_with_plp", "BOOLEAN", "clinvar_conflicting_with_plp"),
    ])
    rows = _rows(
        con,
        f"""
        WITH mine AS (SELECT * FROM calls WHERE sample = $sample AND chrom <> 'chrM')
        SELECT u.chrom, u.pos, u.ref, u.alt, u.gene, u.gene_id, true AS is_uorf, u.transcript_id AS uorf_transcript,
               u.effect AS uorf_effect, u.kozak AS uorf_kozak, u.distance AS uorf_distance,
               u.existing_oorf AS uorf_existing_oorf, q.consequence AS consequence_canonical,
               c.vtype, c.zygosity, c.gt, c.phased, c.ps, c.dp, c.gq, c.vaf, c.filter, c.in_callable,
               f.af AS af_gnomad, CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END AS af_gnomad_eas,
               f.an_eas AS an_gnomad_eas, f.af_wbbc, {optional_cols},
               v.sig AS clinvar_sig, v.stars AS clinvar_stars,
               v.variation_id AS clinvar_variation_id, v.rsid, v.conditions AS clinvar_conditions,
               coalesce(v.is_plp, false) AS clinvar_is_plp,
               m.moi_set, coalesce(m.in_acmg_sf, false) AS in_acmg_sf,
               d.hi_score, d.ts_score, k.loeuf, k.pli, k.mis_z,
               (SELECT list(DISTINCT h.kind ORDER BY h.kind) FROM {hard} h
                WHERE h.chrom = u.chrom AND h.start_pos <= u.pos + length(u.ref) - 1 AND h.end_pos >= u.pos) AS hard_to_map,
               (SELECT list(DISTINCT g.disease ORDER BY g.disease) FROM gene_disease g
                WHERE g.gene = u.gene AND g.classification IN ('Definitive', 'Strong', 'Moderate')) AS diseases
        FROM _uorf_hits u
        JOIN mine c USING (chrom, pos, ref, alt)
        LEFT JOIN {csq} q ON q.chrom = u.chrom AND q.pos = u.pos AND q.ref = u.ref AND q.alt = u.alt
                           AND q.transcript_id = u.transcript_id
        LEFT JOIN freq f USING (chrom, pos, ref, alt)
        LEFT JOIN clinvar v USING (chrom, pos, ref, alt)
        LEFT JOIN gene_moi m ON m.gene = u.gene
        LEFT JOIN {dosage} d ON d.gene = u.gene
        LEFT JOIN {constraint} k ON k.gene_id = u.gene_id
        ORDER BY chrom_rank(chrom), pos, ref, alt, gene
        """,
        {"sample": sample},
    )
    con.execute("DROP TABLE _uorf_hits")
    return rows, coverage


def _screen_plp_hits(con, sample: str) -> list[dict[str, Any]]:
    """ClinVar P/LP alleles the screen found for this sample (not common), as possible second hits."""
    if not has_table(con, "findings"):
        return []
    cols = {r[0] for r in con.execute("DESCRIBE findings").fetchall()}
    common = "AND NOT coalesce(f.common, false)" if "common" in cols else ""
    # a listed mild allele (panels/mild_alleles.yaml) is never "common" to the screen, so it is a possible second
    # hit here; the lead then says that the other variant is a mild one (`second_hit_is_mild_allele`)
    mild = "f.mild_allele" if "mild_allele" in cols else "NULL"
    return _rows(
        con,
        f"""
        SELECT f.chrom, f.pos, f.ref, f.alt, f.gene, f.sig, f.tier, c.zygosity, c.gt, c.phased, c.ps,
               {mild} AS mild_allele
        FROM findings f JOIN calls c ON c.sample = f.sample AND c.chrom = f.chrom AND c.pos = f.pos
                                    AND c.ref = f.ref AND c.alt = f.alt
        WHERE f.sample = $sample AND f.sig IN ('P', 'LP', 'P/LP') {common}
        """,
        {"sample": sample},
    )


# --------------------------------------------------------------------------- rules


def af_max(row: dict[str, Any]) -> float:
    return max([x for x in (row.get("af_gnomad"), row.get("af_gnomad_eas"), row.get("af_wbbc")) if x is not None],
               default=0.0)  # fmt: skip


def moi_class(moi: set[str]) -> str | None:
    if not moi:
        return None
    rec, dom = "AR" in moi, bool(moi & {"AD", "XL", "SD"})
    if rec and dom:
        return "both"
    if rec:
        return "recessive"
    if moi == {"SD"}:
        return "semidominant"
    if "XL" in moi and not moi & {"AD"}:
        return "x_linked"
    if dom:
        return "dominant"
    return "other"  # e.g. mitochondrial only


def exclusion(row: dict[str, Any]) -> str | None:
    """Why an allele is not a candidate at all, before genotype and frequency rules."""
    if row.get("clinvar_is_plp") or row.get("clinvar_conflicting_with_plp") or row.get("clinvar_sig") in SCREEN_SIGS:
        return "in_clinical_screen"
    if row.get("clinvar_sig") in BENIGN and (row.get("clinvar_stars") or 0) >= 1:
        return "clinvar_benign"
    if not moi_class(set(row.get("moi_set") or [])):
        return "no_disease_gene"
    return None


def quality(row: dict[str, Any]) -> list[str]:
    out = []
    if row.get("filter") not in (None, "PASS"):
        out.append(f"filter:{row['filter']}")
    if row.get("gq") is not None and row["gq"] < MIN_GQ:
        out.append(f"low_gq:{row['gq']}")
    # `copies`: how many copies of this position the sample has (1 on a man's chrX and chrY).
    copies = row.get("copies", 2)
    if row.get("dp") is not None and row["dp"] < min(MIN_DP, depth_floor(copies, row.get("zygosity"))):
        out.append(f"low_dp:{row['dp']}")
    if row.get("in_callable") is False:
        out.append("outside_callable")
    conflict = copy_conflict(copies, row.get("zygosity"))
    if conflict:
        out.append(conflict)
    vaf, zyg = row.get("vaf"), row.get("zygosity")
    if vaf is not None and ((zyg == "het" and not HET_VAF[0] <= vaf <= HET_VAF[1]) or (zyg == "hom" and vaf < HOM_MIN_VAF)):
        out.append(f"allele_balance:{vaf:.2f}")
    return out


phase_relation = phasing.relation  # cis | trans | unknown; read-backed phase where the reads were phased

SPLICE_FIELDS = ["splice_score", "splice_change", "splice_change_pos", "splice_score_masked", "splice_region",
                 "splice_junction_distance", "splice_junction_side", "splice_tool", "splice_ds_ag", "splice_ds_al",
                 "splice_ds_dg", "splice_ds_dl"]  # fmt: skip


def splice_reasons(row: dict[str, Any]) -> list[str]:
    """What the splice prediction says, as reason codes (the score, which change, where the allele sits)."""
    out = [f"splice_score:{row['splice_score']:.2f}"]
    if row.get("splice_change"):
        out.append(f"splice_change:{row['splice_change']}")
    if row.get("splice_region"):
        out.append(f"splice_region:{row['splice_region']}")
    return out


def splice_demotions(row: dict[str, Any]) -> tuple[int, list[str]]:
    """Levels taken off a splice row for what the validation showed to be weaker (see "splice" in the docstring): an
    insertion or deletion (splice_indel)."""
    if row.get("vtype") not in (None, "snv"):
        return 1, ["splice_indel"]
    return 0, []


def inframe_change(row: dict[str, Any]) -> tuple[str, int | None]:
    """What an in-frame row does to the protein: ('deletion' | 'insertion', amino acids removed / added), ('stop_lost',
    None: the stop codon is gone and the protein runs on into the next one), or ('other', None)."""
    terms = set(((row.get("inframe_row") or {}).get("consequence") or "").split("&"))
    ref, alt = row.get("ref") or "", row.get("alt") or ""
    if "stop_lost" in terms:
        return "stop_lost", None
    if len(ref) > len(alt) and (len(ref) - len(alt)) % 3 == 0:
        return "deletion", (len(ref) - len(alt)) // 3
    if len(alt) > len(ref) and (len(alt) - len(ref)) % 3 == 0:
        return "insertion", (len(alt) - len(ref)) // 3
    return "other", None


def inframe_reasons(row: dict[str, Any]) -> list[str]:
    """What the change does, as a reason code (inframe_change:deletion:2, inframe_change:insertion:1,
    inframe_change:stop_lost)."""
    change, n = inframe_change(row)
    return [f"inframe_change:{change}" + (f":{n}" if n is not None else "")]


def inframe_demotions(row: dict[str, Any]) -> tuple[int, list[str]]:
    """Levels taken off an in-frame row for what the ClinVar measurement showed to lean benign (see "inframe" in the
    docstring), one each: an insertion or deletion in a tandem repeat or homopolymer stretch (or no `tandem_repeats`
    table, so one cannot be ruled out), the last exon of a multi-exon transcript or the first 10% of the protein, an
    insertion, an in-frame change on non-canonical transcripts only. The repeat rule reads insertions and deletions
    only (a stop loss by a changed base keeps its level there), and a stop loss, at the end of the protein by
    definition, does not take the position rule."""
    n, why = 0, []
    shown = row.get("inframe_row") or {}
    change, _ = inframe_change(row)
    indel = len(row.get("ref") or "") != len(row.get("alt") or "")
    if indel and row.get("in_tandem_repeat") is None:
        n, why = n + 1, [*why, "inframe_repeat_unknown"]
    elif indel and row.get("in_tandem_repeat"):
        n, why = n + 1, [*why, "inframe_repeat"]
    if change != "stop_lost":
        n_exons, rank = shown.get("n_exons"), shown.get("exon_rank")
        pos, length = shown.get("protein_pos"), shown.get("protein_length")
        frac = pos / length if pos and length else None
        if n_exons and n_exons > 1 and rank == n_exons:
            n, why = n + 1, [*why, "inframe_terminal:last_exon"]
        elif frac is not None and frac < INFRAME_START_FRACTION:
            n, why = n + 1, [*why, f"inframe_terminal:start:{frac:.0%}"]
    if change == "insertion":
        n, why = n + 1, [*why, "inframe_insertion"]
    if not row.get("inframe_on_canonical"):
        n, why = n + 1, [*why, f"inframe_non_canonical_only:{row.get('n_tx_inframe') or 0}/{row.get('n_coding_tx_spanning') or 0}"]
    return n, why


def uorf_reasons(row: dict[str, Any]) -> list[str]:
    """What the 5' UTR allele does, as reason codes: uorf_effect:<uaug_oorf | uaug_extension | ustop_oorf |
    ustop_extension>, uorf_kozak:<strong | moderate>, uorf_distance:<bases from the A of the start to the CDS>."""
    return [f"uorf_effect:{row['uorf_effect']}", f"uorf_kozak:{row['uorf_kozak']}", f"uorf_distance:{row['uorf_distance']}"]


def uorf_demotions(row: dict[str, Any], carrier: bool) -> tuple[int, list[str]]:
    """Levels taken off a uorf row (see "uorf" in the docstring), one each: the start is in frame with the CDS (an
    N-terminal extension rather than less protein), the UTR already holds a start with a strong or moderate Kozak that
    runs into the CDS, one copy in a recessive gene (a carrier reading; with any demotion it becomes weak)."""
    n, why = 0, []
    if (row.get("uorf_effect") or "").endswith("_extension"):
        n, why = n + 1, [*why, "uorf_n_terminal_extension"]
    if row.get("uorf_existing_oorf"):
        n, why = n + 1, [*why, "uorf_existing_oorf"]
    if carrier:
        n, why = n + 1, [*why, "uorf_carrier_only"]
    return n, why


def lof_mechanism(hi: int | None, loeuf: float | None) -> tuple[int, list[str]]:
    """The `mechanism` rule of the docstring: how well losing one copy of the gene is known to cause disease, as
    (level 3 established | 2 some evidence or constrained | 1 otherwise, reason codes). Shared with sv_leads, which
    reads a deletion of one copy the same way."""
    if hi == 3:
        level, why = 3, ["lof_mechanism_established"]
    elif hi == 2:
        level, why = 2, ["lof_mechanism_some_evidence"]
    elif hi in (30, 40):
        level, why = 1, [f"lof_mechanism_unlikely:hi={hi}"]
    elif loeuf is not None and loeuf < LOEUF_CONSTRAINED:
        level, why = 2, [f"lof_constrained_gene:loeuf={loeuf:.2f}"]
    else:
        level, why = 1, ["lof_mechanism_not_established"]
    if hi in (0, 1):
        why.append(f"clingen_hi_little_or_no_evidence:hi={hi}")
    return level, why


def _label(h: dict[str, Any]) -> str:
    return f"{h['chrom']}:{h['pos']} {h['ref']}>{h['alt']}"


def classify(row: dict[str, Any], others: list[dict[str, Any]]) -> dict[str, Any] | None:
    """Pattern, tier and reasons for one allele-gene row that passed `exclusion`. `others` are
    the other hits in the same gene (candidates <= 1% and the screen's P/LP alleles), each with
    `source` 'candidate' or 'clinvar_plp'. Returns None when the allele is too common for every
    reading of the gene."""
    reasons: list[str] = []
    moi = set(row.get("moi_set") or [])
    mc = moi_class(moi)
    af = af_max(row)
    zyg = row.get("zygosity")
    two_copies = zyg in ("hom", "hemi")
    lof_main = bool(row.get("lof_on_canonical"))
    am = row.get("am_score")
    am_lp = am is not None and am > AM_LIKELY_PATHOGENIC
    if row.get("is_splice"):
        kind = "splice"  # gathered by gather_splice: neither a LoF nor an AlphaMissense-pathogenic missense in this gene
    elif row.get("is_inframe"):
        kind = "inframe"  # gathered by gather_inframe: no row of another kind in this gene
    elif row.get("is_uorf"):
        kind = "uorf"  # gathered by gather_uorf: no row of another kind in this gene
    else:
        kind = "lof" if row.get("any_lof") and (lof_main or not am_lp) else "missense"
    on_x = row.get("chrom") == "chrX"

    # ---- pattern, and the frequency the pattern allows
    phase = None
    if mc in ("recessive", "both") and not two_copies and others:
        rel = [phase_relation(row, o) for o in others]
        phase = "in_trans" if "trans" in rel else "in_cis" if all(r == "cis" for r in rel) else "unknown"
    if mc == "recessive" or (mc == "both" and (two_copies or phase)):
        if two_copies:
            pattern = "biallelic"
        elif phase == "in_trans":
            pattern = "biallelic"
            partner = others[[phase_relation(row, o) for o in others].index("trans")]
            reasons.append(f"in_trans:{_label(partner)}")
            if phasing.source_text(row, partner) == "reads" and row.get("zygosity") != "het_alt":
                reasons.append("phase_from_reads")
        elif phase == "in_cis":
            pattern = "carrier"
            reasons.append("second_hit_same_copy")
            if any(phasing.source_text(row, o) == "reads" for o in others):
                reasons.append("phase_from_reads")
        elif phase == "unknown":
            pattern = "two_hits_phase_unknown"
            reasons += [f"second_hit:{_label(o)}" for o in others[:3]]
            weak = [phasing.hint(row, o) or phase_relation(row, o) for o in others]
            if "trans" in weak:
                reasons.append(f"reads_suggest_trans:{_label(others[weak.index('trans')])}")
            elif all(w == "cis" for w in weak):
                reasons.append("reads_suggest_cis")
        else:
            pattern = "carrier"
        if any(o.get("source") == "clinvar_plp" for o in others):
            reasons.append("second_hit_is_clinvar_plp")
        if any(o.get("mild_allele") for o in others):
            reasons.append("second_hit_is_mild_allele")
        limit = RARE_RECESSIVE
    elif mc == "both":
        pattern, limit = "dominant_or_carrier", RARE_DOMINANT
        if af > RARE_DOMINANT:
            pattern, limit = "carrier", RARE_RECESSIVE
            reasons.append("too_common_for_dominant_reading")
    elif mc == "x_linked" and on_x:
        pattern = "hemizygous" if zyg == "hemi" else "biallelic" if zyg == "hom" else "x_linked_het"
        limit = RARE_DOMINANT
    elif mc == "semidominant":
        pattern = "biallelic" if two_copies else "semidominant"
        limit = RARE_RECESSIVE if two_copies else RARE_DOMINANT
    else:  # dominant, x-linked gene off chrX (pseudoautosomal / annotation), other
        pattern, limit = "dominant", RARE_DOMINANT
    if af > limit:
        return None

    # ---- base level
    carrier, level = False, 1
    hi, loeuf = row.get("hi_score"), row.get("loeuf")
    if pattern in ("biallelic", "hemizygous"):
        level = 3 if kind == "lof" else 2
    elif pattern == "two_hits_phase_unknown":
        level = 2
    elif pattern == "carrier":
        carrier = True
    elif pattern in ("dominant", "dominant_or_carrier") and kind in ("lof", "splice", "uorf"):
        level, why = lof_mechanism(hi, loeuf)
        reasons += why
        if pattern == "dominant_or_carrier":
            level = min(level, 2)
        if pattern == "dominant_or_carrier" and level == 1:
            carrier = True
            reasons.append("dominant_reading_not_supported")
    else:  # dominant / dominant_or_carrier missense, semidominant, x_linked_het
        level = 2
    if kind == "splice":
        level = min(level, SPLICE_MAX_LEVEL)
        reasons += splice_reasons(row)
    if kind == "inframe":
        level = min(level, INFRAME_MAX_LEVEL)
        reasons += inframe_reasons(row)
    if kind == "uorf":
        level = min(level, UORF_MAX_LEVEL)
        reasons += uorf_reasons(row)
    if kind == "missense":
        if row.get("mis_z") is not None and row["mis_z"] >= MIS_Z_CONSTRAINED:
            reasons.append(f"missense_constrained_gene:mis_z={row['mis_z']:.1f}")
        if not row.get("am_transcript_matched"):
            reasons.append("am_transcript_not_in_ensembl")

    # ---- demotions
    demote = 0
    chosen = row.get("lof_or_mis") or {}
    if kind == "lof":
        terms = set((chosen.get("consequence") or "").split("&"))
        frac = (chosen["protein_pos"] / chosen["protein_length"]
                if chosen.get("protein_pos") and chosen.get("protein_length") else None)  # fmt: skip
        if chosen.get("nmd_escape"):
            reasons.append(f"nmd_escape:{chosen['nmd_escape']}")
        if frac is not None and frac > LATE_TRUNCATION and terms & {"stop_gained", "frameshift"}:
            reasons.append(f"late_truncation:{frac:.0%}")
        if chosen.get("nmd_escape") or (frac is not None and frac > LATE_TRUNCATION and terms & {"stop_gained", "frameshift"}):
            demote += 1
        if not lof_main:
            demote += 1
            reasons.append(f"lof_non_canonical_only:{row.get('n_tx_lof') or 0}/{row.get('n_coding_tx_spanning') or 0}")
        if terms & set(LOF_TERMS) == {"start_lost"}:
            demote += 1
            reasons.append("start_lost")
    if pattern in ("biallelic", "hemizygous") and (row.get("nhomalt_gnomad") or 0) > 0:
        demote += 1
        reasons.append(f"gnomad_homozygotes:{int(row['nhomalt_gnomad'])}")
    filters = [x for x in (row.get("gnomad_filter_exomes"), row.get("gnomad_filter_genomes")) if x]
    if filters and "PASS" not in filters:
        demote += 1
        reasons.append("gnomad_site_filtered:" + "/".join(filters))
    hard = list(row.get("hard_to_map") or [])
    if row.get("gene") in BLIND_SPOT_GENES:
        demote += 1
        reasons.append("pseudogene_or_cnv_gene")
    elif hard:
        demote += 1
    if hard:
        reasons.append("hard_to_map:" + "+".join(hard))
    if kind == "splice":
        n, why = splice_demotions(row)
        demote += n
        reasons += why
    if kind == "inframe":
        n, why = inframe_demotions(row)
        demote += n
        reasons += why
    if kind == "uorf":
        n, why = uorf_demotions(row, carrier)
        demote += n
        reasons += why
    if row.get("clinvar_sig") in BENIGN:
        demote += 1
        reasons.append("clinvar_benign_no_criteria")
    if row.get("clinvar_sig") == "VUS":
        reasons.append("clinvar_vus")
    elif row.get("clinvar_sig") == "conflicting":
        reasons.append("clinvar_conflicting")
    if row.get("af_gnomad") is None and row.get("af_gnomad_eas") is None and row.get("af_wbbc") is None:
        reasons.append("not_in_population_databases")

    bad = quality(row)
    if bad:
        tier = "check"
        reasons += bad
    elif carrier:
        tier = "weak" if demote else "carrier"
    else:
        tier = LEVEL_TIER[max(1, level - demote)]

    if kind == "missense":
        shown = row.get("mis_row") or chosen
    elif kind == "splice":
        shown = {"transcript_id": row.get("splice_transcript"), "consequence": row.get("consequence_canonical"),
                 "aa_change": row.get("splice_aa_change"), "is_main": True}
    elif kind == "inframe":
        shown = row.get("inframe_row") or {}
    elif kind == "uorf":
        shown = {"transcript_id": row.get("uorf_transcript"), "consequence": row.get("consequence_canonical"),
                 "is_main": True}
    else:
        shown = chosen
    change, n_aa = inframe_change(row) if kind == "inframe" else (None, None)
    return {
        **{k: row.get(k) for k in (
            "chrom", "pos", "ref", "alt", "vtype", "gene", "gene_id", "rsid", "zygosity", "gt", "phased", "dp", "gq",
            "vaf", "filter", "in_callable", "lof_on_canonical", "n_tx_lof", "n_coding_tx_spanning", "consequence_canonical",
            "af_gnomad", "af_gnomad_eas", "an_gnomad_eas", "af_wbbc", "nhomalt_gnomad", "clinvar_sig", "clinvar_stars",
            "clinvar_review_status", "clinvar_variation_id", "clinvar_conditions", "clinvar_clnsigconf", "in_acmg_sf",
            "hi_score", "loeuf", "pli", "mis_z",
        )},
        "lof_transcripts": list(row.get("lof_transcripts") or [])[:20],
        "kind": kind,
        "consequence": shown.get("consequence"),
        "transcript_id": shown.get("transcript_id"),
        "on_canonical_transcript": bool(shown.get("is_main")),
        "aa_change": shown.get("aa_change"),
        "exon_rank": shown.get("exon_rank"),
        "n_exons": shown.get("n_exons"),
        "nmd_escape": chosen.get("nmd_escape") if kind == "lof" else None,
        "protein_pos": shown.get("protein_pos"),
        "protein_length": shown.get("protein_length"),
        "am_score": float(am) if am is not None else None,
        "am_class": None if am is None else "likely_pathogenic" if am_lp else "ambiguous" if am >= 0.34 else "likely_benign",
        "af_max": af,
        "moi": ",".join(sorted(moi)) or None,
        "moi_class": mc,
        "diseases": list(row.get("diseases") or [])[:8],
        "n_diseases": len(row.get("diseases") or []),
        "n_hits_in_gene": 1 + len(others),
        "phase": phase,
        "pattern": pattern,
        "trusted_call": not bad,
        "tier": tier,
        "reasons": reasons,
        **{k: row.get(k) if kind == "splice" else None for k in SPLICE_FIELDS},
        "inframe_change": change, "inframe_aa": n_aa,
        "in_tandem_repeat": row.get("in_tandem_repeat") if kind == "inframe" else None,
        **{k: row.get(k) if kind == "uorf" else None for k in UORF_FIELDS},
    }  # fmt: skip


def _source(r: dict[str, Any]) -> str:
    if r.get("is_splice"):
        return "splice"
    if r.get("is_inframe"):
        return "inframe"
    return "uorf" if r.get("is_uorf") else "candidate"


def evaluate(rows: list[dict[str, Any]], screen_hits: list[dict[str, Any]],
             splice_excluded: dict[str, int] | None = None,
             inframe_excluded: dict[str, int] | None = None,
             uorf_excluded: dict[str, int] | None = None) -> tuple[list[dict], dict[str, int]]:
    """Apply the rules to gathered rows. Returns (candidates, excluded counts by reason). Splice rows (`is_splice`),
    in-frame rows (`is_inframe`) and uorf rows (`is_uorf`) count their exclusions in `splice_excluded` /
    `inframe_excluded` / `uorf_excluded` when given, so the counts of the other kinds stay as they were. A row takes as
    second hits the other hits of its gene of the kinds read before its own (SOURCE_RANK: LoF and missense rows and the
    screen's P/LP alleles, then splice, then in-frame, then uorf): a LoF or missense row never takes a row of a later
    kind, a splice row never an in-frame or uorf row, an in-frame row never a uorf row (a prediction of a later kind is
    not allowed to change an earlier row)."""
    excluded: dict[str, int] = {}
    buckets = {"splice": splice_excluded, "inframe": inframe_excluded, "uorf": uorf_excluded}

    def count(r: dict[str, Any], why: str) -> None:
        bucket = buckets.get(_source(r))
        bucket = excluded if bucket is None else bucket
        bucket[why] = bucket.get(why, 0) + 1

    kept = []
    for r in rows:
        why = exclusion(r)
        if why:
            count(r, why)
        else:
            kept.append(r)
    # Hits that can pair up in a recessive gene: candidates rare enough for a recessive reading,
    # and the screen's P/LP alleles in the same gene.
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for r in kept:
        if af_max(r) <= RARE_RECESSIVE:
            by_gene.setdefault(r["gene"], []).append({**r, "source": _source(r)})
    for h in screen_hits:
        by_gene.setdefault(h["gene"], []).append({**h, "source": "clinvar_plp"})
    out = []
    for r in kept:
        key = (r["chrom"], r["pos"], r["ref"], r["alt"])
        seen, others = {key}, []
        rank = SOURCE_RANK[_source(r)]
        for o in by_gene.get(r["gene"], []):
            if SOURCE_RANK[o["source"]] > rank:
                continue
            k = (o["chrom"], o["pos"], o["ref"], o["alt"])
            if k not in seen:
                seen.add(k)
                others.append(o)
        c = classify(r, others)
        if c is None:
            count(r, "too_common")
            continue
        out.append(c)
    out.sort(key=lambda c: (TIER_ORDER.index(c["tier"]), KIND_ORDER.index(c["kind"]), c["af_max"], c["gene"] or "",
                            c["pos"]))  # fmt: skip
    return out, excluded


# --------------------------------------------------------------------------- coverage of gene sets


def splice_coverage(con, sample: str) -> dict[str, Any]:
    """How much of this sample's splice question was assessed: its rare alleles in disease genes, how many lie in the
    scored regions, and of those how many `splice_pred` holds scored, not scored (with why) or not at all (the ingest
    has not run since they were added). Alleles outside the scored regions are not assessed and are counted by region
    (`not_assessed_by_region`); those at the canonical +-1, 2 are left to the loss-of-function rule. `assessed` is
    False when the table does not exist or predates the scope rule. The allele counts are None when the gene models
    they need (genes, transcripts, cds) are missing."""
    from .ingest.splice import (
        NOT_SCORED_REGIONS,
        SCORED_REGIONS,
        load_transcripts,
        rare_alleles,
        scope_counts,
        scope_sql,
    )

    if not has_table(con, "splice_pred"):
        return {"assessed": False, "reason": "table splice_pred missing: `genomemo ingest splice` has not run "
                "(or SpliceAI is not installed)"}  # fmt: skip
    if "in_cds" not in {r[0] for r in con.execute('DESCRIBE "splice_pred"').fetchall()}:
        return {"assessed": False, "reason": "table splice_pred predates the scope rule: run `genomemo ingest splice` "
                "again"}  # fmt: skip
    got = con.execute(
        f"""
        SELECT s.chrom, s.pos, s.ref, s.alt, bool_or(s.status = 'scored') AS scored,
               any_value(s.not_scored_reason) FILTER (WHERE s.status = 'not_scored') AS why
        FROM splice_pred s SEMI JOIN (SELECT chrom, pos, ref, alt FROM calls WHERE sample = ?) m USING (chrom, pos, ref, alt)
        WHERE {scope_sql("s")}
        GROUP BY ALL
        """,
        [sample],
    ).fetchall()
    not_scored: dict[str, int] = {}
    for *_, scored, why in got:
        if not scored:
            not_scored[why or "unknown"] = not_scored.get(why or "unknown", 0) + 1
    n_scored = sum(1 for g in got if g[4])
    found = None
    if all(has_table(con, t) for t in ("transcripts", "genes", "cds")):
        try:
            found = rare_alleles(con, load_transcripts(con), sample)
        except (duckdb.Error, OSError):
            found = None
    scope = scope_counts(found) if found is not None else None
    want = {a for a, _t, _af, region in found if region in SCORED_REGIONS} if found is not None else None
    return {"assessed": True, "scored_regions": list(SCORED_REGIONS),
            "n_rare_alleles_in_disease_genes": scope["n_rare_alleles"] if scope else None,
            "n_in_scope": scope["n_in_scope"] if scope else None,
            "n_canonical_left_to_lof_rule": scope["n_canonical_left_to_lof_rule"] if scope else None,
            "not_assessed_by_region": scope["not_assessed_by_region"] if scope else dict.fromkeys(NOT_SCORED_REGIONS),
            "n_scored": n_scored, "n_not_scored": len(got) - n_scored, "not_scored_by_reason": not_scored,
            "n_not_in_table": None if want is None else len(want - {tuple(g[:4]) for g in got})}  # fmt: skip


def inframe_coverage(con, sample: str, gathered: list[dict[str, Any]], kept: list[dict[str, Any]],
                     cands: list[dict[str, Any]], excluded: dict[str, int]) -> dict[str, Any]:
    """How much of this sample's in-frame question was assessed: the alleles `gather_inframe` found (any gene, any
    frequency), how many of them are rare (<= 1%) in a disease gene, how many were left to a row of another kind, why
    the rest were set aside, the rows by tier, and how many rare alleles in the coding sequence of a disease gene's
    canonical transcript change both REF and ALT with an in-frame net change (an in-frame "delins": bcftools csq does not
    name them in-frame, so they are not assessed; None when the gene models are missing)."""
    def key(r: dict[str, Any]) -> tuple:
        return (r["chrom"], r["pos"], r["ref"], r["alt"])

    rare = {key(r) for r in gathered if af_max(r) <= RARE_RECESSIVE and moi_class(set(r.get("moi_set") or []))}
    delins = None
    if has_table(con, "cds") and {"symbol", "start_pos", "end_pos"} <= {r[0] for r in con.execute('DESCRIBE "cds"').fetchall()}:
        delins = con.execute(
            f"""
            WITH d AS (
              SELECT c.chrom, c.pos, c.ref, c.alt FROM calls c
              WHERE c.sample = ? AND c.chrom <> 'chrM' AND length(c.ref) > 1 AND length(c.alt) > 1
                AND length(c.ref) <> length(c.alt) AND (length(c.ref) - length(c.alt)) % 3 = 0
            )
            SELECT count(DISTINCT (d.chrom, d.pos, d.ref, d.alt)) FROM d
            JOIN cds x ON x.chrom = d.chrom AND x.start_pos <= d.pos + length(d.ref) - 1 AND x.end_pos >= d.pos
            JOIN gene_moi m ON m.gene = x.symbol AND len(m.moi_set) > 0
            LEFT JOIN freq f ON f.chrom = d.chrom AND f.pos = d.pos AND f.ref = d.ref AND f.alt = d.alt
            WHERE greatest(coalesce(f.af, 0), coalesce(CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END, 0),
                           coalesce(f.af_wbbc, 0)) <= {RARE_RECESSIVE}
            """,
            [sample],
        ).fetchone()[0]
    rows = [c for c in cands if c["kind"] == "inframe"]
    return {"assessed": True, "terms": INFRAME_TERMS, "max_tier": LEVEL_TIER[INFRAME_MAX_LEVEL],
            "tandem_repeats_present": has_table(con, "tandem_repeats"),
            "n_alleles": len({key(r) for r in gathered}), "n_rare_alleles_in_disease_genes": len(rare),
            "n_left_to_other_kind": len(gathered) - len(kept), "excluded": excluded,
            "by_tier": {t: sum(c["tier"] == t for c in rows) for t in TIER_ORDER},
            "n_rows_in_tandem_repeat": sum(1 for c in rows if c.get("in_tandem_repeat")),
            "n_delins_not_assessed": delins}  # fmt: skip


def gene_set_coverage(con, sample: str) -> dict[str, Any] | None:
    """Share of the canonical coding bases of each relevant gene set inside the sample's callable
    regions. None when the sample has no callable-region data (then nothing can be called absent)."""
    if not (has_table(con, "callable") and has_table(con, "cds") and has_table(con, "genes")):
        return None
    if not con.execute("SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample]).fetchone()[0]:
        return None
    dosage = "SELECT gene FROM gene_dosage WHERE hi_score = 3" if has_table(con, "gene_dosage") else "SELECT NULL AS gene WHERE false"
    rows = _rows(
        con,
        f"""
        WITH sets AS (
          SELECT gene, 'disease_genes' AS gene_set FROM gene_moi WHERE len(moi_set) > 0
          UNION ALL SELECT gene, 'recessive_genes' FROM gene_moi WHERE list_contains(moi_set, 'AR')
          UNION ALL SELECT gene, 'acmg_sf' FROM gene_moi WHERE in_acmg_sf
          UNION ALL SELECT gene, 'haploinsufficient' FROM ({dosage})
        ),
        tx AS (SELECT symbol, canonical_transcript FROM genes WHERE canonical_transcript IS NOT NULL
               AND symbol IN (SELECT gene FROM sets)),
        c AS (SELECT DISTINCT tx.symbol, c.chrom, c.start_pos, c.end_pos FROM cds c
              JOIN tx ON tx.canonical_transcript = c.transcript_id),
        ov AS (
          SELECT c.symbol, c.chrom, c.start_pos, c.end_pos,
                 coalesce(sum(least(c.end_pos, r.end_pos) - greatest(c.start_pos, r.start_pos) + 1), 0) AS cb
          FROM c LEFT JOIN (SELECT * FROM callable WHERE sample = $sample) r
            ON r.chrom = c.chrom AND r.start_pos <= c.end_pos AND r.end_pos >= c.start_pos
          GROUP BY ALL
        ),
        per_gene AS (
          SELECT symbol, sum(end_pos - start_pos + 1) AS cds_bp, sum(cb) AS callable_bp FROM ov GROUP BY symbol
        )
        SELECT s.gene_set, count(DISTINCT s.gene) AS n_genes, count(DISTINCT p.symbol) AS n_with_cds,
               sum(p.cds_bp) AS cds_bp, sum(p.callable_bp) AS callable_bp,
               count(DISTINCT p.symbol) FILTER (WHERE p.callable_bp < 0.9 * p.cds_bp) AS n_genes_under_90pct
        FROM sets s LEFT JOIN per_gene p ON p.symbol = s.gene
        GROUP BY s.gene_set ORDER BY s.gene_set
        """,
        {"sample": sample},
    )
    out = {}
    for r in rows:
        bp, cb = r["cds_bp"] or 0, r["callable_bp"] or 0
        out[r["gene_set"]] = {"n_genes": r["n_genes"], "n_with_cds": r["n_with_cds"], "cds_bp": int(bp),
                              "callable_bp": int(cb), "callable_pct": round(100.0 * cb / bp, 1) if bp else None,
                              "n_genes_under_90pct": r["n_genes_under_90pct"]}  # fmt: skip
    return out


# --------------------------------------------------------------------------- run


SCHEMA_HINT = {
    "af_gnomad": pa.float64(), "af_gnomad_eas": pa.float64(), "af_wbbc": pa.float64(), "af_max": pa.float64(),
    "an_gnomad_eas": pa.int64(), "nhomalt_gnomad": pa.int64(), "am_score": pa.float64(), "loeuf": pa.float64(),
    "pli": pa.float64(), "mis_z": pa.float64(), "hi_score": pa.int32(), "clinvar_sig": pa.string(),
    "clinvar_stars": pa.int64(), "clinvar_review_status": pa.string(), "clinvar_variation_id": pa.int64(),
    "clinvar_conditions": pa.string(), "clinvar_clnsigconf": pa.string(), "rsid": pa.string(), "phase": pa.string(),
    "nmd_escape": pa.string(), "am_class": pa.string(), "consequence_canonical": pa.string(), "aa_change": pa.string(),
    "exon_rank": pa.int32(), "n_exons": pa.int32(), "protein_pos": pa.int32(), "protein_length": pa.int32(),
    "moi": pa.string(), "moi_class": pa.string(), "transcript_id": pa.string(), "gene_id": pa.string(),
    "splice_score": pa.float64(), "splice_change": pa.string(), "splice_change_pos": pa.int32(),
    "splice_score_masked": pa.float64(), "splice_region": pa.string(), "splice_junction_distance": pa.int32(),
    "splice_junction_side": pa.string(), "splice_tool": pa.string(), "splice_ds_ag": pa.float64(),
    "splice_ds_al": pa.float64(), "splice_ds_dg": pa.float64(), "splice_ds_dl": pa.float64(),
    "inframe_change": pa.string(), "inframe_aa": pa.int32(), "in_tandem_repeat": pa.bool_(),
    "uorf_effect": pa.string(), "uorf_kozak": pa.string(), "uorf_distance": pa.int32(),
}  # fmt: skip


def _write(sample: str, rows: list[dict[str, Any]]) -> None:
    out_dir = staging.stage(LAKE / "candidates" / f"sample={sample}")
    table = pa.Table.from_pylist(rows) if rows else pa.table({"tier": pa.array([], pa.string())})
    for name, typ in SCHEMA_HINT.items():
        if name in table.column_names and table.schema.field(name).type == pa.null():
            table = table.set_column(table.column_names.index(name), name, pa.array([None] * len(table), typ))
    pq.write_table(table, out_dir / "candidates.parquet", compression="zstd")
    staging.publish(out_dir)


def run_candidates(sample: str) -> dict[str, Any]:
    con = db.connect()
    missing = [t for t in ("calls", "csq_all", "freq", "clinvar", "gene_moi", "gene_disease") if not has_table(con, t)]
    if missing:
        raise RuntimeError(
            f"Missing lake tables: {', '.join(missing)}. Needed first: genomemo ingest csq-all / freq / clinvar / genelists.")
    rows = gather(con, sample)
    sex = sample_sex(sample)
    for r in rows:
        r["copies"] = expected_copies(sex, r["chrom"], r["pos"])
    # Splice rows: alleles that SpliceAI scores at or above SPLICE_MIN and that are not already a LoF or missense row
    # of the same gene (those keep their kind; see "splice" in the docstring).
    taken = {(r["chrom"], r["pos"], r["ref"], r["alt"], r["gene"]) for r in rows}
    splice_all = gather_splice(con, sample)
    splice_rows = [r for r in splice_all if (r["chrom"], r["pos"], r["ref"], r["alt"], r["gene"]) not in taken]
    for r in splice_rows:
        r["copies"] = expected_copies(sex, r["chrom"], r["pos"])
    # In-frame rows: alleles that change the protein's length without a frameshift and are not already a row of
    # another kind of the same gene (see "inframe" in the docstring).
    taken |= {(r["chrom"], r["pos"], r["ref"], r["alt"], r["gene"]) for r in splice_rows}
    inframe_all = gather_inframe(con, sample)
    inframe_rows = [r for r in inframe_all if (r["chrom"], r["pos"], r["ref"], r["alt"], r["gene"]) not in taken]
    for r in inframe_rows:
        r["copies"] = expected_copies(sex, r["chrom"], r["pos"])
    # uorf rows: 5' UTR alleles whose upstream start runs into the coding sequence, not already a row of another kind of
    # the same gene (see "uorf" in the docstring).
    taken |= {(r["chrom"], r["pos"], r["ref"], r["alt"], r["gene"]) for r in inframe_rows}
    uorf_all, uorf = gather_uorf(con, sample)
    uorf_rows = [r for r in uorf_all if (r["chrom"], r["pos"], r["ref"], r["alt"], r["gene"]) not in taken]
    for r in uorf_rows:
        r["copies"] = expected_copies(sex, r["chrom"], r["pos"])
    screen_hits = _screen_plp_hits(con, sample)
    phasing.attach(con, sample, rows + splice_rows + inframe_rows + uorf_rows)
    phasing.attach(con, sample, screen_hits)
    splice_excluded: dict[str, int] = {}
    inframe_excluded: dict[str, int] = {}
    uorf_excluded: dict[str, int] = {}
    cands, excluded = evaluate(rows + splice_rows + inframe_rows + uorf_rows, screen_hits, splice_excluded,
                               inframe_excluded, uorf_excluded)  # fmt: skip
    _write(sample, cands)
    by_tier = {t: sum(c["tier"] == t for c in cands) for t in TIER_ORDER}
    n_lof_alleles = len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows if r["any_lof"]})
    n_lof_canonical = len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows if r["lof_on_canonical"]})
    coverage = gene_set_coverage(con, sample)
    inputs = {t: has_table(con, t) for t in ("alphamissense", "gene_dosage", "gene_constraint", "findings", "hard_to_map",
                                             "splice_pred", "tandem_repeats")}  # fmt: skip
    versions = dict(con.execute(
        "SELECT name, version FROM sources WHERE name IN ('csq_all', 'freq', 'clinvar', 'gencc', 'alphamissense', "
        "'clingen_dosage', 'gnomad_constraint', 'giab_strat', 'splice_pred', 'tandem_repeats')").fetchall()) if has_table(con, "sources") else {}  # fmt: skip
    splice = splice_coverage(con, sample)
    inframe = inframe_coverage(con, sample, inframe_all, inframe_rows, cands, inframe_excluded)
    con.close()
    splice.update({
        "min_score": SPLICE_MIN, "max_tier": LEVEL_TIER[SPLICE_MAX_LEVEL],
        "n_alleles_at_or_above": len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in splice_all}),
        "n_left_to_other_kind": len(splice_all) - len(splice_rows), "excluded": splice_excluded,
        "by_tier": {t: sum(c["tier"] == t and c["kind"] == "splice" for c in cands) for t in TIER_ORDER},
    })  # fmt: skip
    if uorf["assessed"]:
        uorf.update({
            "n_left_to_other_kind": len(uorf_all) - len(uorf_rows), "excluded": uorf_excluded,
            "by_tier": {t: sum(c["tier"] == t and c["kind"] == "uorf" for c in cands) for t in TIER_ORDER},
        })  # fmt: skip
    details = {
        "by_tier": by_tier, "excluded": excluded, "n_alleles_predicted_damaging": len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows}),
        "n_lof_alleles_any_transcript": n_lof_alleles, "n_lof_alleles_canonical": n_lof_canonical,
        "gene_set_coverage": coverage, "inputs_present": inputs, "input_versions": versions, "splice": splice,
        "inframe": inframe, "uorf": uorf,
        "rules": {"rare_dominant": RARE_DOMINANT, "rare_recessive": RARE_RECESSIVE, "min_gq": MIN_GQ, "min_dp": MIN_DP,
                  "loeuf_constrained": LOEUF_CONSTRAINED, "am_likely_pathogenic": AM_LIKELY_PATHOGENIC,
                  "splice_min_score": SPLICE_MIN, "inframe_start_fraction": INFRAME_START_FRACTION},
    }  # fmt: skip
    db.record_source(f"candidates_{sample}", "analysis", version="candidates v1", source=None, n_rows=len(cands),
                     details=details)  # fmt: skip
    return {"sample": sample, "n_candidates": len(cands), **details}


app = typer.Typer(add_completion=False, no_args_is_help=True,
                  help="Rare predicted-damaging variants that ClinVar does not classify (leads, not diagnoses).")  # fmt: skip


@app.command("run")
def run_cmd(sample_id: str) -> None:
    """Find rare predicted-damaging variants in disease genes for one sample -> `candidates`."""
    import json

    get_sample(sample_id)
    print(json.dumps(run_candidates(sample_id), indent=2, default=str))


@app.command("sv")
def sv_cmd(sample_id: str) -> None:
    """Structural-variant leads: the provider's deletions, duplications and insertions read against disease genes and
    ClinGen regions -> `sv_leads` (after `genomemo ingest sv`, `screen` and `candidates run`). Prints counts only."""
    import json

    from .sv_leads import run_sv_leads

    s = get_sample(sample_id)
    if s.sv_vcf is None and s.cnv_vcf is None:
        raise typer.BadParameter(f"{sample_id}: no `sv_vcf` or `cnv_vcf` in data/samples.toml")
    try:
        stats = run_sv_leads(sample_id)
    except RuntimeError as e:
        raise typer.BadParameter(str(e)) from e
    keep = ("sample", "n_events", "events_by_type", "excluded", "n_rows", "by_tier", "read_module_pointers", "seconds")
    print(json.dumps({k: stats.get(k) for k in keep}, indent=2, default=str))
