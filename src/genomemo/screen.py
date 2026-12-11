"""Clinical screen: every ClinVar-noted variant a sample carries, sorted into what it means.

Output: lake table `findings` (per sample), one row per variant.

Rules (kept deliberately conservative and visible; each row records why it landed where it did)
  candidates   ClinVar P / LP / P+LP, "conflicting" entries where at least one submitter says
               P or LP, and risk-factor / protective / drug-response entries.
  quality      trusted when FILTER is PASS, GQ >= 30, DP >= 10 and the site is not outside the
               callable regions. Untrusted calls stay listed but drop to tier 'check'.
  placement    a call can pass every quality rule and still not be the person's sequence where short reads
               cannot be relied on to place or to read it: the stretches of a gene that are nearly identical
               to another copy (`genotype.PARALOG_REGIONS`: GBA1 exons 9-11, PMS2 exons 9 and 11-15, all of
               CYP21A2) and the repetitive middle of RPGR's exon ORF15 (`genotype.MISREAD_REGIONS`). A call
               there that would land at act, look or carrier drops to tier 'check' with the reason; in any
               other tier it keeps the tier and carries the reason. `trusted_call` is false either way, and
               such a call never counts as the second hit of a pair. The read modules answer for GBA1 and
               CYP21A2 (tables `gba1`, `cyp21a2`); PMS2 and ORF15 need a clinical test. Not measured on a
               carrier: no local sample has a P/LP call in one of these stretches (ClinVar holds 1,185 P/LP
               records there, 2 of them under the neighbouring gene TNXB), so the rule was checked on synthetic
               rows only.
  copies       where the sample has one copy (a man's chrX outside the pseudo-autosomal regions,
               and chrY) the depth floor is 5 reads, and a heterozygous call there is untrusted:
               two alleles cannot both be real on one copy. A call on chrY in a woman is untrusted.
  phase        two heterozygous P/LP alleles in one recessive gene. Whether they sit on different copies
               comes from `phasing.py`: the VCF's own phased genotypes, and the reads where
               `genomemo reads phase` ran (table `phase`). In trans with a partner that would itself stand
               (sound call, at least one star, not common): `two_variants_in_trans`, tier act: the genotype
               of a recessive disease (compound heterozygous). All partners in cis: `two_variants_in_cis`,
               tier carrier: one affected copy. Anything else stays `two_variants_phase_unknown`, tier look.
               Read-backed phase is relied on only where it was measured to be right (two SNVs less than
               500 bases apart); for a pair with an insertion or deletion, or further apart, what the reads
               suggest is kept as `phase_hint` (trans | cis) with a reason, and the pattern stays unknown.
               Short reads reach about a kilobase, so unknown is the usual answer; it is never turned
               into either.
  alpha globin a stretch that one chromosome lacks by a called read-based deletion (table `hba`;
               `reads/hba.py`: LOST) has one copy too. A P/LP variant there that the VCF writes as
               homozygous is one copy opposite the deletion: `zygosity` becomes hemi, and instead of
               "biallelic" the pattern says what the two chromosomes add up to. Opposite a
               chromosome with both alpha genes deleted, `over_alpha0_deletion`: three of the four
               genes out, the genotype of non-deletional haemoglobin H disease, tier act. Opposite a
               single-gene deletion, `over_alpha_plus_deletion`: two of four, tier carrier. A
               low-confidence deletion changes nothing and only adds a reason. Without the reads
               (no `hba` row) such a variant stays "biallelic": the VCF alone cannot tell.
  inheritance  read from the first of: a listed mild allele's entry (below, "mild alleles"); the mode ClinGen's
               expert panels state for this very variant (table `panel_moi`); GenCC for the variant's own condition
               when ClinVar's MONDO id matches a curated gene-disease pair; everything curated for the gene.
               Expert panel (`moi_source` expert_panel; `ingest/erepo.py`): with each P/LP classification in the
               ClinGen Evidence Repository the panel names the disease it classified the variant for and that
               disease's mode of inheritance. It is read for a P/LP record only, from the statements whose gene is
               the row's gene (ClinVar's `gene`: where two genes overlap, a panel can have classified the allele
               under the other one, and its mode is that gene's), and only when they give exactly one mode and that
               mode is AR, AD, XL or SD. Several modes (RYR1: the Congenital Myopathies panel states AR for a
               myopathy where the Malignant Hyperthermia Susceptibility panel states AD), MT or other: not read, and
               the next source decides. A stated AR in a gene that is curated with dominant-like modes only is not
               read either, and the row says so: it would lower the reading against everything known of the gene
               (one record today, a RUNX1 frameshift that the Myeloid Malignancy panel states AR for the disease it
               states AD in its other 220 classifications). The other way round, a stated AD in a gene curated as
               recessive, raises the reading and is read.
               What the statement means: this allele was judged pathogenic for a disease inherited that way. That
               settles what the record's conditions cannot (which of the gene's diseases the allele was judged
               for), so it comes before them. It does not say that one copy is harmless: each panel classifies
               against its own disease. A panel-stated AR allele is therefore held to rule (a) below (a gene ClinGen
               scores as haploinsufficient), and to one half of rule (b) with a higher bar: a loss-of-function
               allele is not read as carrier status only where at least PANEL_LOF_MIN (3) and at least a quarter
               (PANEL_LOF_SHARE) of the gene's loss-of-function P/LP records with a star and a matched condition
               name dominant conditions only. One broken copy does there what the other broken copies do, whatever
               disease the panel looked at (LZTR1: the RASopathy panel states AR for 9 alleles, 8 of them losses of
               function, in a gene where 107 of 204 such records name dominant conditions only). The rest of rule
               (b) is not applied: what other alleles do is no argument against a statement about this one. Either
               way the pattern is dominant_or_recessive, with a reason that names the statement and what stands
               against it. The bar lies in a gap: among the 22 genes with both modes and a panel-stated AR allele
               the share is 0.86 (SCN1B), 0.52 (LZTR1), 0.50 (VWF) and at most 0.08 in the other 19.
               A panel-stated AD or XL allele follows the rules of its pattern, unchanged (dominant: tier act needs
               two stars, no low-penetrance flag and a frequency at most DOMINANT_MAX_AF). A panel-stated SD allele
               keeps the pattern semidominant and takes those same level rules: the panel classified this very
               variant for a condition in which one copy has an effect, a milder form (GCK, LDLR, FOXN1). A gene
               that is semidominant by its curation alone says nothing of the allele and stays at tier look.
               Such rows carry `panel`, `panel_disease` and a reason that quotes the statement; the run's details
               count them (`expert_panel`); without the table every mode is read as before, and the details say so.
               Measured (2026-12-10; ERepo export of that date, ClinVar 2026-11-29; one made-up heterozygous carrier
               of each ClinVar P/LP record with a statement, sound call, only P/LP variant of its gene; counted by
               two scripts written apart, tables in data/results/panel_moi_build; recounted by one of them after the
               rule for GenCC's Supportive rows, below, and these are the numbers after it): 5,623 such records,
               108 on chrM left out; of 5,515, the mode was read for 5,494 (AR 2,456, AD 1,988, XL 574, SD 476) and
               not for 21 (11 another gene's statement, 4 several modes, 3 MT or other, 2 listed mild alleles, 1
               recessive against the gene). 1,298 patterns change: 481 records in 20 genes to carrier (RPE65 137,
               ITGB3 78, CAPN3 76, GUCY2D 35 first; GJB2 20, among them c.235delC), 417 in 26 genes to dominant
               (ATM 91, FBN1 82, SERPINC1 37, RYR1 36 first), 399 to semidominant (LDLR 203, GCK 171, FOXN1 23, 2
               more) and 1 to dominant_or_recessive. Levels: 468 look to carrier, 327 look to act (GCK 99, ATM 89
               first), 1 act to carrier (VWF: a record whose own conditions read dominant, of an allele a panel
               states AR) and 1 act to look (an LZTR1 loss of function whose record names dominant conditions
               only: the loss-of-function bar). That bar sets 9 panel-stated AR alleles aside (LZTR1 8, SCN1B 1);
               the score sets none aside, because no allele that is read as panel-stated AR lies in a gene with
               score 3. In the 630 genes with both modes, 631 records are stated AR (488 read
               dominant_or_recessive before, 141 carrier, 2 dominant; now 622 carrier, 9 dominant_or_recessive) and
               1,082 AD, SD or XL (now 810 dominant, 272 semidominant). (While every Supportive row was still read,
               1,464 patterns changed, 647 of them to carrier, and 6 readings went from act to carrier: the
               panels were then also correcting what that rule now reads correctly without them.) Not measured:
               whether one copy of a
               panel-stated AR allele that is no loss of function can matter in a gene where other alleles are
               dominant; the statement is taken at its word there.
               GenCC rows (`MOI_CONDITION_SQL`): a record's conditions are read from the rows classified
               Definitive, Strong or Moderate (the curated rows), and from a row classified Supportive unless it
               contradicts them. Every Supportive row is Orphanet's (6,538 of 6,538 in the export of 2026-12, and
               Orphanet submits nothing else), and it carries the mode of a disease into each gene listed under
               it. Held against the curated rows that other submitters give the same gene, Orphanet's dominant
               rows are of a kind none of them has in 555 of 3,061 cases (18%), the other submitters' dominant
               rows in 114 of 7,303 (1.6%). A kind is what a mode says about one copy: AD and SD are one kind
               (one copy has an effect), AR, XL and MT each their own. A Supportive row is read
               - for a disease that curated rows name for the gene: only when it is of a kind they give that
                 disease, whichever way it differs;
               - for any other disease: when it says that one copy has an effect, only if the curated rows give
                 the gene that kind; any other row as it is. A recessive row claims nothing more than the
                 curated rows do, and the disease can be a second, recessive one of the gene;
               - in a gene without a curated row: as it is.
               Of the 6,478 with a mode, 597 are not read (91 against the curated rows of their own disease, 72
               of them saying that one copy has an effect; 506 saying so in one of 432 genes whose curated rows
               do not, 436 of them in 378 genes curated as recessive only), 331 lie in genes without a curated
               row and 5,550 are read beside curated rows.
               Until 2026-12-10 every Supportive row was read, and one copy of a recessive allele read
               "dominant or recessive", or "dominant" at tier act, because its record names a disease that
               Orphanet lists as dominant (MUTYH: four curated rows give familial adenomatous polyposis 2 as
               recessive, the Supportive row as dominant; the ACMG rule for the gene asks for both copies).
               Measured as above, on every P/LP record with a star outside chrM (338,590; the whole screen,
               the panels' statements included; tables in data/results/supportive_rows; two neighbouring
               rules were counted by two scripts written apart, which agree, this one by one of them): 5,156
               readings change in 166 genes. 4,982 in 154 genes go to carrier (DNAH5 782, DNAH11 480, MUTYH
               320, CEP290 244, EVC 209 first; 2,440 with two stars or more): 2,978 from
               dominant_or_recessive at look, 1,673 from dominant at look, 329 from dominant at act (48 genes;
               DNAH5 90, ABCA4 50, DNAH11 33 first) and 2 from review. 147 in 12 genes go from
               dominant_or_recessive to dominant, where the curated rows of the record's own disease say
               dominant or X-linked and the Supportive row said recessive (CSNK2B 67, PHKA1 40, PSMB8 14
               first; 53 of them from look to act). 27 go from carrier to dominant_or_recessive (COG4 16,
               GDAP1 9, PSMB8 2: the guard below, whose evidence is read the same way). No reading leaves
               tier act except for carrier, and none of the 4,982 lies in a gene ClinGen scores as
               haploinsufficient.
               Truth the rule did not see, the mode an expert panel states (5,494 records, read here without
               the statement): of 2,456 stated AR, 1,800 read carrier before and 1,966 after, 14 read dominant
               before (DNAH5 10 of them) and 2 after (LZTR1, VWF); of 3,038 stated AD, SD or XL none reads
               carrier before or after, and 503 are left open before and after.
               Three other rules were measured and not taken. Reading no Supportive row at all loses 3,261
               dominant readings to "dominant or recessive" (BRCA2 1,261, BRCA1 633, COL1A2 371, FBN1 260
               first; 288 fall from act to look): for many dominant diseases the one row that matches a
               record's condition is Orphanet's. Comparing exact modes instead of kinds lowers 16 readings
               from act to look where Orphanet says dominant and a curated row semidominant (MC4R, GDF5, MME).
               Holding a recessive Supportive row for another disease to the gene's curated kinds as well
               reads 136 more records as dominant (LDLR 70, OFD1 47 first), and with them an allele recorded
               under a recessive disease of a gene whose one curated disease is dominant (ATRIP: carrier
               before, dominant at act with it).
               Not measured: whether one copy matters in a gene curated as recessive only. 4,733 of the 4,982
               lie in 149 such genes; the guard below does not look at them, expert panels have classified
               alleles of 6 of them (276 alleles, all as recessive), ClinGen has scored 48 (47 as "associated
               with an autosomal recessive phenotype", none as haploinsufficient), and nothing else in the lake
               could show it. The other 249 (SPG7 162, GNE 62, GP1BB 22, 3 more) rest on the curated rows of
               the record's own disease.
               A record's conditions name what its submitters looked at, not everything the allele does:
               conditions that GenCC does not hold for the gene are ignored, so "recessive" read this way
               can be wrong. In a gene that also has a dominant condition, one copy is therefore not read
               as carrier status only (`moi_guard`; pattern dominant_or_recessive, tier look, with the
               reason) when (a) ClinGen scores the gene as haploinsufficient (score 3), or (b) ClinVar
               holds a P/LP record with one star or more, of the same kind of allele in that gene (loss
               of function, or not), whose matched conditions are all dominant. A loss of function is
               ClinVar's own consequence (nonsense, frameshift, splice donor or acceptor; where it gives
               none, a change of length that shifts the frame) or this project's HIGH impact. The guard
               only lifts a carrier reading: both copies, and two variants in trans or of unknown phase,
               keep theirs; a listed mild allele is read by its entry. Measured on all of ClinVar
               (2026-12-10; 630 genes with both modes, 105,359 P/LP records; the panels' statements not
               used; the numbers are those on the reading of GenCC's rows above, by the screen's own code
               and by plain SQL, which agree; while every Supportive row was read they were 15,097, 1,410,
               8,221 and 6,876): 15,526 records read as recessive from their conditions, of which 1,413
               are loss-of-function alleles of a gene with score 3 (ATM above all: its truncating alleles
               raise the risk of breast cancer in carriers, PMID 33471991, abstract read). Rule (b) alone,
               which does not read the scores, sets all 1,413 aside; the two together send 8,405 of the
               15,526 back to "dominant or recessive" (1,526 by the score, 5,347 and 1,532 by a record of
               the same kind, loss of function and not), and 7,121 in 182 genes stay recessive. Against the
               mode of inheritance that ClinGen's expert panels state for their own classifications
               (Evidence Repository, export of 2026-12-10; 311 of these records): the reading was right 310
               times and called one dominant allele recessive (in KCNQ1, an ACMG gene, so tier act either
               way); the guard sets that one aside, and with it 169 of the 310 that were right, which is
               its price. Not measured: genes where one broken copy causes a dominant condition that
               ClinGen has not scored and ClinVar barely records (ClinGen scores 172 of the 630 genes,
               57 of them at 3). The other direction is closed only where an expert panel states the
               mode: an allele that is recessive but whose record lists a dominant condition of the gene
               too reads carrier when a panel states AR (GJB2 c.235delC: the Hearing Loss panel), and
               "dominant or recessive" where no panel classified it.
  zygosity     het in a recessive-only gene = carrier. hom / hemi, or two different P/LP hets in
               the same gene, = possible biallelic. Phase is unknown without reads or parents,
               so two hets are reported as "two variants, phase not determined".
  evidence     ClinVar stars: >= 2 strong, 1 single submitter, 0 no criteria.
  frequency    the highest of gnomAD (all), gnomAD East Asian and WBBC Han. "Common" means
               above 1%, or above 5% for a recessive pattern (founder alleles are real at a few
               percent); a dominant-gene P/LP above 1e-4 is demoted, not dismissed.
  ACMG SF      the gene's v3.3 reporting rule must be met by the genotype.
  splice note  a pathogenic record can show a consequence that leaves the protein as it is (synonymous, intronic
               away from the two bases at the exon end, a UTR), and then nothing on the page says what makes it
               pathogenic. Of ClinVar's 338,590 P/LP records with a star outside chrM, 5,213 are of this kind by the
               record's own term (4,096 intronic, 694 synonymous, 423 UTR or non-coding). Every row therefore takes
               the splice prediction made on this machine for its allele (`splice_pred`, in scope and scored, on the
               row's transcript or gene: `splice_score`, `splice_change`, `splice_region`, `splice_tool`; NULL =
               not assessed, never "no effect"), and a P/LP row of this kind (`protein_unchanged`: the canonical
               transcript's consequence and ClinVar's own term both without a protein change) gets one reason:
               "protein unchanged, splice prediction S (kind)" from 0.2 up, "protein unchanged, no predicted splice
               effect (S)" below, "protein unchanged, no splice prediction" when none was made (the tool is not
               installed, the allele is above 1%, the gene is no GenCC disease gene, or the position is outside what
               is scored). A listed mild allele is left to its entry. No level, pattern or confidence changes: the
               prediction is one possible explanation, never the basis of the record, and submitters themselves
               use it as evidence, so it is no independent support either (candidates.py, "splice": on ClinVar's
               two-star records of these classes it flags 74% to 96% of the pathogenic ones, an upper bound).
               `details.splice` of the run counts the rows scored and the three cases; `table` false means the
               predictions were not there. Run `ingest splice` before the screen (the pipeline does).
  x-linked     a record whose mode is X-linked and nothing else is not "dominant": what one copy means follows how
               many copies of the X chromosome there are. The pattern says which case it is: `x_linked_het` (one of
               two copies: a woman), `hemizygous` (the sample's one copy: a man, however the caller wrote the
               genotype) and `x_linked_hom` (every copy read carries it). Each brings its reason
               (`X_LINKED_WHY`). GenCC records these conditions as plain "X-linked" (1,521 of its 1,580 X-linked
               rows; 59 say recessive, none dominant), so the tables cannot say whether a woman with one copy is
               usually a carrier only or affected herself: the reason and the report leave that open and name
               who can settle it. The levels are untouched: all three take the rules of a dominant reading (act
               needs two stars, no low-penetrance flag and a rare allele), as they did while they were called
               "dominant", so a woman's one copy stays a health item here; the carrier screen reads the same row
               as carrier status for its 16 X-linked genes (`carrier.py`). A gene with another mode beside the
               X-linked one keeps its reading (AD and XL: dominant; AR and XL: dominant_or_recessive, or
               biallelic when no copy is left). Measured on a made-up carrier of every ClinVar P/LP record with
               a star on chrX outside the pseudo-autosomal regions (23,694 records in 259 genes; listed mild
               alleles aside), read five ways (a woman's one copy, a woman's two, a man's one, a man's written
               with two alleles, one copy with no sex registered; 118,470 readings): no level changes, and
               116,605 patterns go from dominant to one of the three. As a woman's one copy, 23,321 records in
               228 genes read x_linked_het (6,584 at act; DMD 2,134, COL4A5 1,502, GLA 1,173, PHEX 867 first);
               83 stay dominant (AD beside XL), 236 dominant_or_recessive and 54 have no curated mode. No local
               sample carries such an allele: synthetic rows, and that made-up carrier of public records.
  mild alleles a few pathogenic alleles are common, give a mild condition and do not affect everyone who has the
               genotype. An expert panel or a professional standard says so; ClinVar's low-penetrance label does
               not. They are listed in panels/mild_alleles.yaml (`mild.py`: GJB2 p.Val37Ile and p.Met34Thr, the
               5T alleles of CFTR with 11, 12 or 13 TG repeats), and a row that stands for one is read by its
               entry, because the rules above misread it: the entry's inheritance (recessive) replaces the
               gene's, the frequency rule is not applied, and the ACMG rule is not looked at.
               One copy and no other P/LP variant in the gene: tier carrier, for every entry (it matters for
               children when the partner carries a pathogenic variant of the gene). Both copies, or
               another P/LP variant in the gene in trans or with phase unknown: tier look, never act: a genotype
               that can have an effect, usually a mild one, not the genotype of the classic disease. The other
               variant's row follows: it is read as one of a pair even where the gene also has dominant
               conditions, and a pair in trans with a listed allele is tier look (two alleles that are not on
               the list keep tier act). In cis: tier carrier.
               Rows carry `mild_allele` (the entry the row stands for), `mild_case` (one_copy | two_copies |
               with_another | with_mild, one per gene) and, on the gene's other P/LP rows, `mild_partner`.
               An allele that the caller spells in several records (TG13-5T: two one-base insertions, each
               "conflicting" in ClinVar) is one row: the last record of the form stands for it and shows the
               ClinVar record of the allele itself; the others are left out, or kept with a reason when they
               have a copy that the allele does not explain. An entry whose own ClinVar record is no longer P/LP
               is not applied and is named in the run's details (`mild.inactive`): the list says how a
               pathogenic allele is to be read, it does not make one. How the forms were checked against reads
               is in the docstring of `mild.py`. Not measured on a carrier: no local sample has a listed allele,
               so the rule was checked on synthetic rows only.
  5T tract     the three CFTR 5T entries have a second route that does not depend on how a caller spells the repeat:
               the TG and T counts read in the sample's own reads (`genomemo reads cftr-tract`, table `cftr_tract`;
               rule and validation in `reads/cftr_tract.py`). With V what the VCF's records spell (above) and R that
               table's row, every row of such an entry carries `mild_evidence` (NULL on every other row):
                 no table, no row, or R no_call   today's reading; `mild_evidence` vcf.
                 R called, same entry and copies  vcf+reads, with a reason. The same reads read twice, not a second
                                                  test: nothing is worded as confirmed.
                 R called, V's entry missing from R or with other copies
                                                  differ: the row is not relied on, as a call that lies where short
                                                  reads cannot be relied on (`_doubt`: tier check, `trusted_call`
                                                  false; it never makes a pair "one on each copy", and the gene's
                                                  other P/LP variant still reads as one of two, phase unknown), with a
                                                  reason that names both readings. When one of V's entries differs,
                                                  every row of V's entries is differ (one repeat, two readings of it),
                                                  and no row is made from the reads alone.
                 R called with an entry V lacks   a row is made from the entry's own ClinVar record (`_candidates` with
                                                  `keys`): zygosity from R's copies, `dp` the fragments used, `vaf` the
                                                  share that carry the allele, no GT, GQ or FILTER (no VCF record);
                                                  trusted. `mild_evidence` reads; the reasons say where it was counted,
                                                  that the site look-up (VCF only) may show the allele as reference, and
                                                  name any other VCF record in the repeat (no conclusion is drawn).
                                                  When the lake lacks that record, no row is made and the details say
                                                  `reads_without_record`.
                 R called with no listed allele and V empty, or an unlisted short T allele: no row.
               Two different listed alleles of this repeat are two versions of one stretch, so each copy of the
               gene carries one: such a pair is in_trans with `phase_source` same_repeat, whatever route read
               them (level look: the partner is a listed mild allele), and never "phase unknown". A row made
               from the reads is het when the other allele is the reference's (TG11-T7), het_alt otherwise.
               The run's details say which applied (`mild.tract`: not_run | no_call | called; `mild.evidence` per
               entry). Synthetic rows only: no local sample carries a listed 5T allele.
  chrM         left out. Mitochondrial DNA has many copies and is inherited from the mother only, so
               the zygosity and inheritance rules above do not apply: `genomemo mito run` reads ClinVar
               on chrM by share of reads (tables `mito`, `mito_variants`).

tier
  act       worth taking to a clinician: ACMG rule met, a dominant-gene P/LP with >= 2 stars,
            or a biallelic genotype in a recessive gene (trusted call, not common)
  look      plausible but weaker: single-submitter dominant findings, low-penetrance alleles,
            two hets with unknown phase, genes with no curated inheritance
  carrier   one P/LP copy in a recessive gene: no expected effect on the carrier's own health,
            relevant for family planning
  info      risk-factor, protective and drug-response entries with at least one star
  weak      the same kinds of entry with 0 stars (old single-study associations); kept for
            completeness, hidden by default
  review    conflicting classifications, 0-star P/LP, common "pathogenic" alleles
  check     the call itself is low quality, lies where short reads cannot be relied on (placement), or is a 5T
            reading that the reads counted over the repeat contradict (5T tract); confirm before reading anything
            into it
"""

from __future__ import annotations

from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from . import db, phasing, staging
from .config import LAKE, expected_copies, sample_sex
from .genotype import (
    alpha_globin_arrangements,
    alpha_globin_copies,
    copy_conflict,
    depth_floor,
    misread_region,
    paralog_region,
)
from .queries import _rows, has_table

MIN_GQ = 30
MIN_DP = 10
COMMON_AF = 0.01
# Recessive founder alleles are genuinely pathogenic at carrier frequencies of a few percent
# (SERPINB7 R266* and GJB2 c.235delC in East Asia, CFTR F508del in Europe), so the "too common
# to matter" cut-off for a recessive pattern is higher. Same value Talos uses for ClinVar P/LP.
COMMON_AF_RECESSIVE = 0.05
# A fully penetrant dominant condition cannot be frequent. Talos uses 5e-5 for ClinVar P/LP in
# dominant genes; founder alleles in one population can exceed that, so this only demotes.
DOMINANT_MAX_AF = 1e-4
# An X-linked condition and nothing else (rule "x-linked" in the docstring): the pattern says how many copies of the
# X carry the variant, and each brings its reason. The level rules are those of "dominant".
X_LINKED_WHY = {
    "x_linked_het": "X-linked condition, one of two copies: whether one copy affects a woman differs between "
                    "conditions, and for many it is carrier status only",
    "x_linked_hom": "X-linked condition, and both copies carry the variant",
    "hemizygous": "X-linked condition, and there is one copy of the X chromosome here: no second copy to stand in",
}
MIN_AN_EAS = 2000
RECESSIVE = {"AR"}
DOMINANT_LIKE = {"AD", "SD", "XL", "MT"}
# GenCC's rows with a mode, each with the kinds of inheritance that the curated rows (Definitive, Strong, Moderate)
# give the same gene: for the row's own disease (`kinds_here`) and over all the gene's diseases (`kinds_gene`). A
# kind is what a mode says about one copy: AD and SD are one kind (one copy has an effect), AR, XL and MT their own.
GENCC_ROWS_SQL = """(SELECT gene, disease_id, moi, curated, kind,
                       coalesce(list(kind) FILTER (WHERE curated) OVER (PARTITION BY gene, disease_id), []) AS kinds_here,
                       coalesce(list(kind) FILTER (WHERE curated) OVER (PARTITION BY gene), []) AS kinds_gene
                FROM (SELECT gene, disease_id, moi, classification <> 'Supportive' AS curated,
                             CASE moi WHEN 'SD' THEN 'AD' ELSE moi END AS kind
                      FROM gene_disease WHERE moi IS NOT NULL
                        AND classification IN ('Definitive', 'Strong', 'Moderate', 'Supportive')))"""
# The modes GenCC gives for the conditions of ClinVar record `{a}` that it holds for the record's gene. A row
# classified Supportive is not read where it contradicts the curated rows (the docstring's "inheritance" has why
# and the numbers): for a disease that curated rows name for the gene it must be of a kind they give that disease;
# for any other disease, one that says one copy has an effect (AD, SD) must find that kind among the gene's curated
# rows, and any other is read as it is; in a gene without a curated row every one is read.
MOI_CONDITION_SQL = f"""(SELECT list_sort(list(DISTINCT d.moi)) FROM {GENCC_ROWS_SQL} d
                WHERE d.gene = {{a}}.gene
                  AND (d.curated OR len(d.kinds_gene) = 0
                       OR (len(d.kinds_here) > 0 AND list_contains(d.kinds_here, d.kind))
                       OR (len(d.kinds_here) = 0 AND (d.kind <> 'AD' OR list_contains(d.kinds_gene, 'AD'))))
                  AND list_contains(regexp_extract_all(coalesce({{a}}.disease_ids, ''), 'MONDO:(MONDO:[0-9]+)', 1),
                                    d.disease_id))"""
# ClinVar record `{a}` is a loss of function: by ClinVar's own consequence, or, where it gives none, by a change
# of length that shifts the reading frame.
LOF_SQL = ("(regexp_matches(coalesce({a}.consequence, ''), 'nonsense|frameshift|splice_donor|splice_acceptor') "
           "OR (coalesce({a}.consequence, '') = '' AND (length({a}.ref) - length({a}.alt)) % 3 <> 0))")
# Why one copy is not read as carrier status only (`_recessive_guard`), as the reason says it.
GUARD_WHY = {
    "haploinsufficient": "ClinGen scores this gene as haploinsufficient (one working copy can be too little)",
    "dominant_lof_records": "this is a loss-of-function variant, and ClinVar holds another one of this gene under a "
                            "dominant condition only",
    "dominant_other_records": "ClinVar holds another variant of this gene that is not a loss of function, as this "
                              "one, under a dominant condition only",
}
# The modes of an expert panel's statement (`panel_moi`, `ingest/erepo.py`) that the screen reads; MT and other never.
PANEL_MODES = {"AR", "AD", "XL", "SD"}
# A panel-stated recessive allele that is a loss of function is still not read as carrier status only where the
# gene's loss-of-function P/LP records are, to this share and in at least this number, under a dominant condition
# only: one broken copy does there what the other broken copies do, whatever disease the panel looked at.
PANEL_LOF_SHARE = 0.25
PANEL_LOF_MIN = 3
# Per ClinVar variation id: each statement of ClinGen's expert panels (gene, mode, panel, disease, ERepo's words).
PANEL_JOIN = """LEFT JOIN (
          SELECT variation_id,
                 list(DISTINCT {'gene': gene, 'moi': coalesce(moi, 'other'), 'panel': panel, 'disease': disease,
                                'moi_text': moi_text}) AS panel_calls
          FROM panel_moi WHERE variation_id IS NOT NULL GROUP BY variation_id
        ) pm ON pm.variation_id = v.variation_id"""
NO_PANEL_COLUMNS = ("NULL::STRUCT(gene VARCHAR, moi VARCHAR, panel VARCHAR, disease VARCHAR, moi_text VARCHAR)[] "
                    "AS panel_calls")


CALL_COLUMNS = "c.vtype, c.zygosity, c.gt, c.phased, c.ps, c.dp, c.gq, c.vaf, c.filter, c.in_callable"
# an allele no VCF record spells (a listed mild allele counted in the reads): no call fields, never a VCF record's
NO_CALL_COLUMNS = ("NULL::VARCHAR AS vtype, NULL::VARCHAR AS zygosity, NULL::VARCHAR AS gt, false AS phased, "
                   "NULL::BIGINT AS ps, NULL::INTEGER AS dp, NULL::INTEGER AS gq, NULL::DOUBLE AS vaf, "
                   "NULL::VARCHAR AS filter, NULL::BOOLEAN AS in_callable")


def _candidates(con, sample: str, keys: list[tuple[str, int, str, str]] | None = None) -> list[dict[str, Any]]:
    """The sample's carried alleles with a ClinVar record the screen reads, annotated. `keys`: annotate these
    alleles instead, with empty call fields (an allele counted in the reads that no VCF record spells)."""
    af_join, af_cols = "", "NULL::DOUBLE AS af_gnomad, NULL::DOUBLE AS af_gnomad_eas, NULL::DOUBLE AS af_wbbc"
    if has_table(con, "freq"):
        af_join = "LEFT JOIN freq g USING (chrom, pos, ref, alt)"
        # An East Asian frequency from very few chromosomes is noise, not evidence.
        af_cols = (f"g.af AS af_gnomad, CASE WHEN g.an_eas >= {MIN_AN_EAS} THEN g.af_eas END AS af_gnomad_eas, "
                   "g.af_wbbc AS af_wbbc")
    panel_join, panel_cols = "", NO_PANEL_COLUMNS  # no table: no statement, and the run's details say so
    if has_table(con, "panel_moi"):
        panel_join, panel_cols = PANEL_JOIN, "pm.panel_calls"
    if keys is None:
        source, call_cols, where, order = "calls c", CALL_COLUMNS, "c.sample = $sample AND", \
            "ORDER BY chrom_rank(c.chrom), c.pos"
        params: dict[str, Any] = {"sample": sample}
    else:
        source = "(SELECT k.chrom AS chrom, k.pos AS pos, k.ref AS ref, k.alt AS alt FROM (SELECT unnest($keys) AS k)) c"
        call_cols, where, order = NO_CALL_COLUMNS, "", ""
        params = {"keys": [{"chrom": c, "pos": p, "ref": r, "alt": a} for c, p, r, a in keys]}
    return _rows(
        con,
        f"""
        SELECT c.chrom, c.pos, c.ref, c.alt, {call_cols},
               v.gene, v.genes, v.rsid, v.variation_id, v.sig, v.is_plp, v.conflicting_with_plp, v.low_penetrance,
               v.stars, v.clnsig, v.clnsigconf, v.review_status, v.conditions, v.consequence AS clinvar_consequence,
               v.af_max_legacy, {af_cols},
               q.consequence, q.impact, q.aa_change, q.dna_change, q.transcript_id,
               m.moi_set, coalesce(m.in_acmg_sf, false) AS in_acmg_sf, m.acmg_rules, m.acmg_conditions,
               {MOI_CONDITION_SQL.format(a="v")} AS moi_condition, {LOF_SQL.format(a="v")} AS clinvar_lof,
               {panel_cols}
        FROM {source}
        JOIN clinvar v USING (chrom, pos, ref, alt)
        {panel_join}
        LEFT JOIN (
          -- One allele can have several consequences on the same transcript (a frameshift that also
          -- touches a splice region): keep the most severe, or the finding would be listed twice.
          SELECT * FROM csq
          QUALIFY row_number() OVER (
            PARTITION BY chrom, pos, ref, alt, gene
            ORDER BY CASE impact WHEN 'HIGH' THEN 0 WHEN 'MODERATE' THEN 1 WHEN 'LOW' THEN 2 ELSE 3 END, consequence
          ) = 1
        ) q ON q.chrom = c.chrom AND q.pos = c.pos AND q.ref = c.ref AND q.alt = c.alt AND q.gene = v.gene
        LEFT JOIN gene_moi m ON m.gene = v.gene
        {af_join}
        WHERE {where} c.chrom <> 'chrM'
          AND (v.is_plp OR v.conflicting_with_plp OR v.sig IN ('risk', 'protective', 'drug_response'))
        {order}
        """,
        params,
    )


def _same_gene(row: dict[str, Any]) -> list[dict[str, Any]]:
    """The panels' statements of this row's variant that name the row's gene (ClinVar's `gene`, which the screen
    reads by): a statement under an overlapping gene speaks of that gene's disease."""
    return [c for c in row.get("panel_calls") or [] if row.get("gene") and c.get("gene") == row["gene"]]


def stated_mode(row: dict[str, Any]) -> str | None:
    """The mode of inheritance ClinGen's expert panels state for this row's variant (`panel_moi`), when the screen
    reads it (rule: module docstring, "inheritance"): a P/LP row that is no listed mild allele, whose statements
    under the row's gene give exactly one distinct mode, and that mode AR, AD, XL or SD. Otherwise None."""
    if not row.get("is_plp") or row.get("mild") is not None:
        return None
    modes = {c.get("moi") for c in _same_gene(row)}
    if len(modes) != 1 or not modes <= PANEL_MODES or _recessive_against_the_gene(row):
        return None
    return next(iter(modes))


def _recessive_against_the_gene(row: dict[str, Any]) -> bool:
    """The panels state recessive inheritance and nothing else for this row's variant, in a gene that is curated
    with dominant-like modes only. The statement would lower the reading against everything known of the gene, so it
    is not read (the other way round, a dominant statement in a recessive gene, is read: it raises the reading)."""
    curated = set(row.get("moi_set") or [])
    return ({c.get("moi") for c in _same_gene(row)} == {"AR"} and bool(curated) and not curated & RECESSIVE
            and bool(row.get("is_plp")) and row.get("mild") is None)


def _panel_calls(row: dict[str, Any]) -> list[tuple[str, str, str]]:
    """The statements a read mode rests on: (panel, disease, ERepo's words for the mode), sorted."""
    return sorted({(c.get("panel") or "panel not named", c.get("disease") or "disease not named",
                    c.get("moi_text") or "mode not given") for c in _same_gene(row)})  # fmt: skip


def _panel_statement(row: dict[str, Any]) -> str:
    """The statements as a reason names them: "<panel>, <disease>, <mode>", several joined by "; "."""
    return "; ".join(", ".join(c) for c in _panel_calls(row))


def _classify(row: dict[str, Any], n_plp_in_gene: int) -> dict[str, Any]:
    reasons: list[str] = []
    moi_source = "condition" if row["moi_condition"] else "gene"
    moi = set(row["moi_condition"] or row["moi_set"] or [])
    mild = row.get("mild")  # the entry of panels/mild_alleles.yaml this row stands for (`_mild_alleles`), or None
    stated = stated_mode(row)  # the mode an expert panel states for this very variant, when it is read
    if mild is not None:
        moi_source, moi = "mild_allele_list", {mild.inheritance}
    elif stated is not None:
        moi_source, moi = "expert_panel", {stated}
    guard = None  # why one copy is not read as carrier status only (`_recessive_guard`), in a gene with both modes
    if mild is None and set(row["moi_set"] or []) & DOMINANT_LIKE:
        if moi_source == "condition":
            guard = row.get("moi_guard")
        elif moi_source == "expert_panel" and row.get("moi_guard") in ("haploinsufficient", "dominant_lof_records"):
            # the panel speaks for this allele, so what other alleles do is no argument, with two exceptions: the
            # gene's own score, and a loss of function where the gene's losses of function are mostly dominant
            guard = row["moi_guard"]
    af = _af(row)
    # `copies`: how many copies of this position the sample has (1 on a man's chrX and chrY).
    copies = row.get("copies", 2)
    conflict = copy_conflict(copies, row["zygosity"])
    trusted = _trusted(row)
    two_copies = row["zygosity"] in ("hom", "hemi") if mild is None else row["mild_copies"] >= 2
    multi_het = not two_copies and n_plp_in_gene >= 2
    phase = row.get("phase") if multi_het else None  # in_trans | in_cis | unknown, set by `_phase_pairs`
    over = row.get("over_deletion") if row["zygosity"] == "hemi" else None  # (deletion name, its kind)

    guarded = None  # the pattern a guarded row had by its conditions
    if row["is_plp"]:
        if not moi:
            pattern = "unknown_inheritance"
        elif moi <= RECESSIVE or (moi & RECESSIVE and multi_het and row.get("mild_partner")):
            # the second case: the gene also has dominant conditions, but its other P/LP allele is a listed mild
            # allele, which is recessive, so the two are read as a pair
            pattern = "biallelic" if two_copies else ("two_variants_phase_unknown" if multi_het else "carrier")
            pattern = {"in_trans": "two_variants_in_trans", "in_cis": "two_variants_in_cis"}.get(phase or "", pattern)
            if guard and pattern in ("carrier", "two_variants_in_cis"):
                # one affected copy, and the record names a recessive condition only: yet one copy may not be
                # harmless in this gene, so the reading is the gene's (`_recessive_guard`)
                guarded, pattern = pattern, "dominant_or_recessive"
                moi_source, moi = "gene", set(row["moi_set"] or [])
        elif moi & RECESSIVE:
            pattern = "biallelic" if two_copies else "dominant_or_recessive"
        elif moi == {"SD"}:
            pattern = "biallelic" if two_copies else "semidominant"
        elif moi == {"XL"}:
            # what one copy means follows how many copies of the X there are, which "dominant" does not say
            pattern = ("x_linked_het" if row["zygosity"] in ("het", "het_alt") else
                       "hemizygous" if copies == 1 or row["zygosity"] == "hemi" else "x_linked_hom")
        else:
            pattern = "dominant"
    elif row["conflicting_with_plp"]:
        pattern = "conflicting"
    else:
        pattern = row["sig"]
    if over and pattern == "biallelic":
        pattern = "over_alpha0_deletion" if over[1] == "alpha_zero" else "over_alpha_plus_deletion"

    recessive_pattern = pattern in ("carrier", "biallelic", "two_variants_phase_unknown", "two_variants_in_trans",
                                    "two_variants_in_cis", "over_alpha0_deletion", "over_alpha_plus_deletion")
    # a guarded row keeps the recessive cut-off: its record names a recessive condition, and founder alleles are real
    common_cutoff = COMMON_AF_RECESSIVE if recessive_pattern or guarded else COMMON_AF
    # a listed mild allele was classified by people who knew its frequency
    common = mild is None and af is not None and af > common_cutoff

    acmg_met = False
    if row["is_plp"] and row["in_acmg_sf"] and mild is None:
        rules = set(row["acmg_rules"] or [])
        biallelic = two_copies or (multi_het and phase != "in_cis")
        if "any" in rules:
            acmg_met = True
        if "biallelic" in rules or "biallelic_or_hemi" in rules:
            acmg_met = acmg_met or biallelic
        if "truncating_only" in rules:
            acmg_met = acmg_met or row["impact"] == "HIGH"
        if rules == {"hfe_c282y_hom"}:
            acmg_met = two_copies and (row["aa_change"] or "").startswith("282C>282Y")
        if multi_het and phase not in ("in_trans", "in_cis") and rules <= {"biallelic", "biallelic_or_hemi"}:
            reasons.append("ACMG rule needs both copies affected; two variants found but phase is not determined")

    if pattern in ("risk", "protective", "drug_response") and row["stars"] == 0:
        tier = "weak"
    elif not trusted:
        tier = "check"
        if conflict == "one_copy_het":
            reasons.append("heterozygous call where this sample has one copy (possible artefact)")
        elif conflict == "no_copy" and row["chrom"] != "chrY":
            reasons.append("call where the read-based check finds no copy of this stretch (possible artefact)")
        elif conflict == "no_copy":
            reasons.append("call on chrY in a female sample (possible artefact)")
        else:
            reasons.append(f"call quality: FILTER={row['filter']}, GQ={row['gq']}, DP={row['dp']}, in_callable={row['in_callable']}")
    elif pattern in ("risk", "protective", "drug_response"):
        tier = "info"
    elif pattern == "conflicting":
        tier = "review"
        reasons.append(f"submitters disagree: {row['clnsigconf']}")
    elif common:
        tier = "review"
        reasons.append(f"population frequency {af:.3g} is above {common_cutoff:.0%}: "
                       "too common for a variant that usually causes disease")
    elif row["stars"] == 0:
        tier = "review"
        reasons.append("ClinVar entry has no assertion criteria (0 stars)")
    elif acmg_met:
        tier = "act"
        reasons.append("meets the ACMG SF v3.3 reporting rule for this gene")
    elif mild is not None and pattern in ("carrier", "two_variants_in_cis"):
        tier = "carrier"
    elif mild is not None:
        tier = "look"
        reasons.append({
            "two_copies": "both copies carry it: a genotype that can have an effect, usually a mild one, not the "
                          "genotype of the classic disease",
            "with_mild": ("two different listed alleles of the one repeat: each copy of the gene carries one of "
                          "them" if row.get("phase_source") == "same_repeat" else
                          "two different listed mild alleles in the gene; whether they sit on different copies "
                          "decides what they mean together"),
        }.get(row.get("mild_case") or "", "together with another P/LP variant of the gene: on different copies "
              "this is a genotype that can have an effect, usually a mild one, not the genotype of the classic disease"))
    elif pattern == "carrier":
        tier = "carrier"
    elif pattern == "over_alpha0_deletion":
        tier = "act"
        reasons.append(f"read as homozygous, but the other chromosome lacks this stretch ({over[0]}, table hba): one "
                       "copy of the variant opposite a chromosome with both alpha-globin genes deleted")
    elif pattern == "over_alpha_plus_deletion":
        tier = "carrier"
        reasons.append(f"read as homozygous, but the other chromosome lacks this stretch ({over[0]}, table hba): one "
                       "copy of the variant opposite a single-gene deletion")
    elif pattern == "biallelic":
        tier = "act"
        reasons.append("both copies carry the variant in a recessive gene")
    elif pattern == "two_variants_in_trans":
        # in trans with a listed mild allele (and with nothing else): not the genotype of the classic disease
        tier = "look" if row.get("phase_partner_mild") else "act"
    elif pattern == "two_variants_in_cis":
        tier = "carrier"
    elif pattern == "two_variants_phase_unknown":
        tier = "look"
        reasons.append("two P/LP variants in a recessive gene; whether they sit on different copies is not determined")
    elif pattern == "dominant" or pattern in X_LINKED_WHY or (pattern == "semidominant" and stated is not None):
        # semidominant by a panel's statement for this very variant: one copy has an effect, as in a dominant
        # condition (a gene-level "semidominant" says nothing of this allele and stays at look, below).
        # X-linked: the same level rules, whatever the number of copies (rule "x-linked")
        too_frequent = af is not None and af > DOMINANT_MAX_AF
        tier = "act" if row["stars"] >= 2 and not row["low_penetrance"] and not too_frequent else "look"
        if pattern in X_LINKED_WHY:
            reasons.append(X_LINKED_WHY[pattern])
        if pattern == "semidominant":
            reasons.append("semidominant condition: one copy gives a milder form, two copies the full condition")
        if row["low_penetrance"]:
            reasons.append("ClinVar marks this allele as low penetrance")
        if row["stars"] < 2:
            reasons.append("single-submitter classification")
        if too_frequent:
            kind = "X-linked" if pattern in X_LINKED_WHY else "dominant"
            reasons.append(f"population frequency {af:.3g} is high for a fully penetrant {kind} condition")
    elif pattern == "dominant_or_recessive" and guarded:
        tier = "look"
        head = "one copy found" if guarded == "carrier" else "two variants on the same copy, so one affected copy"
        if stated is not None:
            reasons.append(f"{head}; the expert panel states recessive inheritance for this variant "
                           f"({_panel_statement(row)}), but {GUARD_WHY[guard]}: not read as carrier status only")
        else:
            reasons.append(f"{head}; the record names a recessive condition only, but {GUARD_WHY[guard]}: not read as "
                           "carrier status only")
    elif pattern == "dominant_or_recessive":
        tier = "look"
        reasons.append("one copy found; the gene has both dominant and recessive conditions, so this may be "
                       "carrier status only: check which condition this variant causes")
    elif pattern == "semidominant":
        tier = "look"
        reasons.append("semidominant gene: one copy may give a milder form, two copies the full condition")
    else:
        tier = "look"
        reasons.append("no curated inheritance mode for this gene")

    if mild is not None:
        reasons.insert(0, f"listed mild allele ({mild.name}): pathogenic, with a mild effect that not everyone with "
                          "the genotype shows; read by its entry in panels/mild_alleles.yaml, not by the frequency "
                          "rule or the gene's other inheritance modes")
        if row.get("mild_spelled"):
            reasons.append(f"the caller writes this allele as {row['mild_spelled']}; the ClinVar fields shown are "
                           "those of the allele's own record")
        reasons += _tract_reasons(row)
    elif row.get("mild_partner"):
        reasons.append(f"the other P/LP variant of the gene is a listed mild allele ({row['mild_partner_name']}): "
                       "together they are not read as the genotype of the classic disease")
    if row.get("mild_part_of"):
        reasons.append(f"one copy of this record is part of the listed mild allele {row['mild_part_of'][0]}, which "
                       f"is read at {row['mild_part_of'][1]}")
    if stated is not None and not guarded:
        reasons.insert(0, f"inheritance as the expert panel states it for this variant: {_panel_statement(row)}")
    elif _recessive_against_the_gene(row):
        reasons.append(f"an expert panel states recessive inheritance for this variant ({_panel_statement(row)}), but "
                       "no recessive condition is curated for this gene: the statement is not read")

    doubt = _doubt(row)
    if doubt and tier in ("act", "look", "carrier"):
        tier = "check"
        reasons.insert(0, doubt)
    elif doubt:
        reasons.append(doubt)

    if pattern in ("two_variants_in_trans", "two_variants_in_cis"):
        how = "the reads" if row.get("phase_source") == "reads" else "the VCF's phased genotypes"
        where = ("on different copies of a recessive gene" if pattern == "two_variants_in_trans"
                 else "on the same copy: one affected copy, carrier status")
        reasons.append(f"two P/LP variants {where} (phase from {how}); the other is {row.get('phase_partner')}")
    hinted = row.get("phase_hint") if pattern == "two_variants_phase_unknown" else None
    if hinted:
        where = "on different copies" if hinted == "trans" else "on the same copy"
        reasons.append(f"the reads suggest the two P/LP variants are {where}, but read-backed phase is often wrong "
                       f"for such a pair (an insertion or deletion, or {phasing.STRONG_REACH} bases or more apart): "
                       f"still unknown; the other is {row.get('phase_partner')}")
    if row.get("deletion_hint") and two_copies:
        reasons.append(f"may be one copy, not two: the read-based check hints at {row['deletion_hint']} "
                       "(low confidence, table hba)")
    return {
        **{k: row[k] for k in (
            "chrom", "pos", "ref", "alt", "vtype", "zygosity", "gt", "phased", "dp", "gq", "vaf", "filter",
            "in_callable", "gene", "rsid", "variation_id", "sig", "stars", "clnsig", "clnsigconf", "review_status",
            "conditions", "low_penetrance", "impact", "aa_change", "dna_change", "transcript_id", "in_acmg_sf",
        )},
        "consequence": row["consequence"] or row["clinvar_consequence"],
        "clinvar_consequence": row["clinvar_consequence"],
        "moi": ",".join(sorted(moi)) or None,
        "moi_source": moi_source if moi else None,
        "moi_guard": guard if guarded else None,
        # the expert panels whose statement of this variant's mode was read (also where the gene's score set it aside)
        "panel": "; ".join(dict.fromkeys(c[0] for c in _panel_calls(row))) if stated is not None else None,
        "panel_disease": "; ".join(dict.fromkeys(c[1] for c in _panel_calls(row))) if stated is not None else None,
        "acmg_conditions": row["acmg_conditions"],
        "acmg_rule_met": acmg_met,
        "af_max": af,
        "af_gnomad": row["af_gnomad"],
        "af_gnomad_eas": row["af_gnomad_eas"],
        "af_wbbc": row["af_wbbc"],
        "common": common,
        "trusted_call": trusted and doubt is None,
        "n_plp_in_gene": n_plp_in_gene,
        "phase": phase,
        "phase_hint": hinted,
        "phase_partner": row.get("phase_partner") if phase in ("in_trans", "in_cis") or hinted else None,
        "phase_source": row.get("phase_source") if phase in ("in_trans", "in_cis") or hinted else None,
        "mild_allele": mild.id if mild is not None else None,
        "mild_case": row.get("mild_case"),
        "mild_partner": row.get("mild_partner"),
        "mild_evidence": row.get("mild_evidence"),
        "tract_fragments": row.get("tract_fragments"),
        "tract_allele_fragments": row.get("tract_allele_fragments"),
        "pattern": pattern,
        "tier": tier,
        "reasons": reasons,
    }  # fmt: skip


TIER_ORDER = ["act", "look", "carrier", "info", "review", "check", "weak"]


def _af(row: dict[str, Any]) -> float | None:
    return max(
        [x for x in (row["af_gnomad"], row["af_gnomad_eas"], row["af_wbbc"], row["af_max_legacy"]) if x is not None],
        default=None,
    )


def _trusted(row: dict[str, Any]) -> bool:
    if row.get("mild_evidence") == "reads":
        return True  # counted in the reads by a called `cftr_tract` row: no VCF record, so no FILTER, GQ or DP of one
    copies = row.get("copies", 2)
    return (
        row["filter"] == "PASS"
        and (row["gq"] is None or row["gq"] >= MIN_GQ)
        and (row["dp"] is None or row["dp"] >= min(MIN_DP, depth_floor(copies, row["zygosity"])))
        and row["in_callable"] is not False
        and copy_conflict(copies, row["zygosity"]) is None
    )


def placement_doubt(row: dict[str, Any]) -> str | None:
    """Why a call cannot be relied on for where it lies, whatever its quality (rule: module docstring,
    "placement"), or None."""
    ref_len = len(row["ref"])
    near = paralog_region(row["chrom"], row["pos"], ref_len)
    if near:
        return (f"call where {near[0]} is nearly identical to {near[1]}: a read from one copy can be placed on the "
                "other, so the VCF alone does not settle it")
    odd = misread_region(row["chrom"], row["pos"], ref_len)
    if odd:
        return f"call in {odd[1]} of {odd[0]}, where short-read calls often give another sequence than the person has"
    return None


def _doubt(row: dict[str, Any]) -> str | None:
    """Why a call that passes the quality rules is still not relied on: where it lies (`placement_doubt`), or two
    readings of the CFTR tract that differ (`evidence_doubt`, set by `_mild_alleles`)."""
    return placement_doubt(row) or row.get("evidence_doubt")


def _tract_reasons(row: dict[str, Any]) -> list[str]:
    """What the CFTR tract counted in the reads adds to a listed 5T row (`mild_evidence`; a differ row says it in its
    doubt)."""
    how, n, m = row.get("mild_evidence"), row.get("tract_allele_fragments"), row.get("tract_fragments")
    if how == "vcf+reads":
        return [(f"counted directly in the reads over the repeat (table cftr_tract): the same allele in the same number "
                 f"of copies, {n} of {m} fragments; the same reads as the VCF's, read a second way, not a second test")]
    if how != "reads":
        return []
    out = [(f"counted in the reads over the repeat (table cftr_tract: {row['tract_alleles']}, {n} of {m} fragments); "
            "no VCF record in the list's forms spells it"),
           "the site look-up reads the VCF's records only: there this allele can read as reference"]
    if row.get("tract_vcf_records"):
        out.append(f"the VCF holds other records in this repeat, which spell no allele of the list: "
                   f"{row['tract_vcf_records']}")
    return out


def _tract_row(con, sample: str) -> dict[str, Any] | None:
    if not has_table(con, "cftr_tract"):
        return None
    rows = _rows(con, "SELECT status, alleles, counts, n_fragments FROM cftr_tract WHERE sample = ?", [sample])
    return rows[0] if rows else None


def _vtype(ref: str, alt: str) -> str:
    """The `calls.vtype` of an allele (the rule of `ingest.sample`)."""
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) == len(alt):
        return "mnv"
    if len(ref) < len(alt) and alt.startswith(ref):
        return "ins"
    if len(ref) > len(alt) and ref.startswith(alt):
        return "del"
    return "complex"


def _tract_evidence(con, sample: str, rows: list[dict[str, Any]], panel: Any, live: dict[str, dict[str, Any]],
                    matched_keys: set[tuple[str, int, str, str]]) -> dict[str, Any]:
    """Read the CFTR tract counted in the reads (`reads/cftr_tract.py`) beside what the VCF spells (rule: module
    docstring, "mild alleles"): sets `mild_evidence` on the rows of the listed 5T alleles, marks a row whose two
    readings differ (`evidence_doubt`), and adds a row for a listed allele the reads count and no VCF record spells.
    `matched_keys`: the VCF records that spell a listed allele. Returns the details of the run."""
    from .reads import cftr_tract

    tract = _tract_row(con, sample)
    state = "not_run" if tract is None else "called" if tract["status"] == "called" else "no_call"
    in_tract = {e: a for e, a in cftr_tract.entry_alleles(panel).items() if e in live}
    vcf = {r["mild"].id: r for r in rows if r.get("mild") is not None and r["mild"].id in in_tract}
    out: dict[str, Any] = {"tract": state, "evidence": {}, "reads_rows": 0}
    for r in vcf.values():
        r["tract_entry"] = True  # one of the versions of this repeat (`_same_repeat`)
    if state != "called":
        for e, r in vcf.items():
            r["mild_evidence"] = out["evidence"][e] = "vcf"
        return out
    by_allele = {a: e for e, a in in_tract.items()}
    alleles = list(tract["alleles"] or [])
    counted = {e: alleles.count(a) for a, e in by_allele.items() if a in alleles}
    total = tract["n_fragments"]
    seen = {c["allele"]: c["n"] for c in tract["counts"] or []}
    pair = "/".join(alleles)
    differ = [e for e, r in vcf.items() if counted.get(e) != r["mild_copies"]]
    for e, r in vcf.items():
        r["tract_fragments"], r["tract_allele_fragments"] = total, seen.get(in_tract[e], 0)
        r["mild_evidence"] = out["evidence"][e] = "differ" if differ else "vcf+reads"
        if differ:
            spelled = ", ".join(f"{x['mild'].name} x{x['mild_copies']}" for x in vcf.values())
            r["evidence_doubt"] = (f"the VCF's records give {spelled} and the reads counted over the repeat give {pair} "
                                   "(table cftr_tract): the two readings of this repeat differ, so neither is relied on")
    if differ:
        return out  # nothing is concluded from either reading: no row is made from the reads alone
    by_key = {(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows}
    others = [k for k in _tract_records(con, sample) if k not in matched_keys]
    entries = panel.by_id()
    for e, copies in counted.items():
        if e in vcf:
            continue
        own = live[e]
        key = (own["chrom"], own["pos"], own["ref"], own["alt"])
        found = _candidates(con, sample, keys=[key]) if key not in by_key else []
        if not found:
            out["evidence"][e] = "reads_without_record"  # the lake lacks the record, or the VCF has it unmatched
            continue
        row = found[0]
        rest = [a for a in alleles if a != in_tract[e]]  # the allele on the other copy, when there is one copy
        zygosity = "hom" if copies == 2 else "het" if rest == [cftr_tract.REF_ALLELE] else "het_alt"
        row.update(vtype=_vtype(key[2], key[3]), zygosity=zygosity, copies=2, tract_entry=True,
                   dp=total, vaf=round(seen.get(in_tract[e], 0) / total, 3) if total else None,
                   mild=entries[e], mild_copies=copies, mild_evidence="reads", tract_fragments=total,
                   tract_allele_fragments=seen.get(in_tract[e], 0), tract_alleles=pair,
                   tract_vcf_records=", ".join(f"{c}:{p} {r}>{a}" for c, p, r, a in others))  # fmt: skip
        row["is_plp"], row["conflicting_with_plp"] = True, False
        rows.append(row)
        out["evidence"][e] = "reads"
        out["reads_rows"] += 1
    return out


def _tract_records(con, sample: str) -> list[tuple[str, int, str, str]]:
    """The sample's VCF records that touch the CFTR tract (an insertion left-aligned onto the base before it too)."""
    from .reads.cftr_tract import CHROM, TRACT

    if not has_table(con, "calls"):
        return []
    got = con.execute("""SELECT chrom, pos, ref, alt FROM calls WHERE sample = ? AND chrom = ?
                         AND pos <= ? AND pos + length(ref) - 1 >= ? ORDER BY pos, ref, alt""",
                      [sample, CHROM, TRACT[1], TRACT[0] - 1]).fetchall()  # fmt: skip
    return [(c, int(p), r, a) for c, p, r, a in got]


def _mild_alleles(con, sample: str, rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Read the listed mild alleles (rule: module docstring, "mild alleles"). Marks the row that stands for each
    carried allele (`mild`, `mild_copies`), takes out the records that only help to spell it, and gives the P/LP
    rows of such a gene their `mild_case` (the others also `mild_partner`). Returns the run's details."""
    from . import mild

    try:
        panel = mild.load_panel(lang="zh")
    except (OSError, mild.PanelError) as e:
        return {"assessed": False, "reason": str(e)}
    live = mild.active(mild.clinvar_records(con, panel), panel)
    details: dict[str, Any] = {
        "assessed": True, "panel_version": panel.version, "n_entries": len(panel.alleles),
        "inactive": sorted(a.id for a in panel.alleles if a.id not in live),
        "matched": [], "form_without_row": [], "merged_records": 0,
    }  # fmt: skip
    by_key = {(r["chrom"], r["pos"], r["ref"], r["alt"]): r for r in rows}
    merged: set[int] = set()
    matched_keys: set[tuple[str, int, str, str]] = set()
    for m in mild.match(panel, mild.carried(con, sample, panel)):
        entry, row = m.allele, by_key.get(m.standing)
        if entry.id not in live:
            continue
        if row is None or row["gene"] != entry.gene:
            details["form_without_row"].append(entry.id)  # ClinVar no longer lists the record: nothing to stand on
            continue
        own = live[entry.id]
        if row["variation_id"] != own["variation_id"]:
            # the caller's spelling is another ClinVar record than the allele's own: the row stands for the allele
            row.update({k: own[k] for k in ("variation_id", "rsid", "sig", "stars", "clnsig", "clnsigconf",
                                            "review_status", "conditions")})  # fmt: skip
            row["mild_spelled"] = " + ".join(f"{c}:{pos} {ref}>{alt}" for c, pos, ref, alt in (*m.helpers, m.standing))
        row["is_plp"], row["conflicting_with_plp"] = True, False
        row["mild"], row["mild_copies"] = entry, m.copies
        for key in m.helpers:
            helper = by_key.get(key)
            if helper is None:
                continue
            if (2 if helper["zygosity"] in ("hom", "hemi") else 1) <= m.copies:
                merged.add(id(helper))
            else:  # one of its copies is not part of the allele: it stays, and says so
                helper["mild_part_of"] = (entry.name, f"{m.standing[0]}:{m.standing[1]} {m.standing[2]}>{m.standing[3]}")
        details["matched"].append(entry.id)
        matched_keys.update((m.standing, *m.helpers))
    if merged:
        rows[:] = [r for r in rows if id(r) not in merged]
        details["merged_records"] = len(merged)
    details.update(_tract_evidence(con, sample, rows, panel, live, matched_keys))
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        if r.get("mild") is not None:
            by_gene.setdefault(r["gene"], []).append(r)
    for gene, listed in by_gene.items():
        listed.sort(key=lambda r: -r["mild_copies"])
        others = [r for r in rows if r["gene"] == gene and r["is_plp"] and r.get("mild") is None]
        case = mild.gene_case([r["mild_copies"] for r in listed], len(others))
        for r in listed:
            r["mild_case"] = case
        for r in others:
            r["mild_case"], r["mild_partner"] = case, listed[0]["mild"].id
            r["mild_partner_name"] = listed[0]["mild"].name
    return details


def _same_repeat(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """Two rows that stand for two different listed alleles of CFTR's tract (`_tract_evidence`): two versions of
    one stretch, so they cannot share a copy of the gene."""
    return bool(a.get("tract_entry") and b.get("tract_entry")) and a.get("mild") is not b.get("mild")


def _phase_pairs(con, sample: str, rows: list[dict[str, Any]]) -> None:
    """For each heterozygous P/LP allele that shares its gene with another one, say whether the two are on
    different copies (rule: module docstring, "phase"). Sets `phase` in_trans | in_cis | unknown, with
    `phase_partner` and `phase_source` for the first two; for unknown, `phase_hint` trans | cis (with the same
    two fields) when the reads suggest one but the pair is of a kind they often get wrong."""
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        if r["is_plp"] and r["gene"] and r["zygosity"] in ("het", "het_alt"):
            by_gene.setdefault(r["gene"], []).append(r)
    groups = [g for g in by_gene.values() if len(g) >= 2]
    if not groups:
        return
    phasing.attach(con, sample, [r for g in groups for r in g])
    for group in groups:
        for r in group:
            partners = [o for o in group if o is not r]
            rel = ["trans" if _same_repeat(r, o) else phasing.relation(r, o) for o in partners]
            # a partner counts as the second hit only when it would itself stand: a sound call of an allele
            # that is neither unreviewed nor too common for a recessive disease (a listed mild allele is common
            # and stands; a partner that is not on the list is preferred, so that such a pair keeps its reading)
            solid = [o.get("stars", 0) and _trusted(o) and _doubt(o) is None
                     and (o.get("mild") is not None or not ((_af(o) or 0) > COMMON_AF_RECESSIVE)) for o in partners]  # fmt: skip
            trans = sorted((o for o, how, ok in zip(partners, rel, solid) if how == "trans" and ok),
                           key=lambda o: o.get("mild") is not None)  # fmt: skip
            if trans:
                chosen, r["phase"] = trans[0], "in_trans"
            elif all(how == "cis" for how in rel):
                chosen, r["phase"] = partners[0], "in_cis"
            else:
                # no answer that can be relied on; keep what the reads suggest as a hint, with the same rules
                r["phase"] = "unknown"
                weak = [phasing.hint(r, o) or how for o, how in zip(partners, rel)]
                maybe = sorted((o for o, how, ok in zip(partners, weak, solid) if how == "trans" and ok),
                               key=lambda o: o.get("mild") is not None)  # fmt: skip
                if maybe:
                    chosen, r["phase_hint"] = maybe[0], "trans"
                elif all(how == "cis" for how in weak):
                    chosen, r["phase_hint"] = partners[0], "cis"
                else:
                    continue
            r["phase_partner"] = f"{chosen['chrom']}:{chosen['pos']} {chosen['ref']}>{chosen['alt']}"
            r["phase_partner_mild"] = chosen.get("mild") is not None
            r["phase_source"] = "same_repeat" if _same_repeat(r, chosen) else phasing.source_text(r, chosen)


def _alpha_globin(con, sample: str, rows: list[dict[str, Any]]) -> None:
    """Read the alpha-globin cluster by the deletions the reads show (rule: module docstring). Sets `copies`,
    turns a homozygous call opposite a deletion into `hemi` with `over_deletion` (name, kind), and leaves a
    `deletion_hint` when the deletion call is only low-confidence."""
    if not any(r["chrom"] == "chr16" for r in rows):
        return
    from .reads import hba

    arrangements = alpha_globin_arrangements(con, sample)
    hint = None
    if arrangements is None and has_table(con, "hba"):
        doubt = _rows(con, "SELECT genotype, haplotypes FROM hba WHERE sample = ? AND status = 'low_confidence'", [sample])
        hint = doubt[0] if doubt and len(doubt[0]["haplotypes"] or []) == 2 else None
    for r in rows:
        if arrangements:
            found = alpha_globin_copies(arrangements, r["chrom"], r["pos"], len(r["ref"]))
            if found is None:
                continue
            r["copies"], name = found
            if r["copies"] == 1 and r["zygosity"] == "hom":
                r["zygosity"], r["over_deletion"] = "hemi", (name, hba.HAPLOTYPE[name].kind)
        elif hint and alpha_globin_copies(list(hint["haplotypes"]), r["chrom"], r["pos"], len(r["ref"])):
            r["deletion_hint"] = hint["genotype"]


def _recessive_guard(con, rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Mark the rows whose record names a recessive condition only, in a gene where one copy may not be harmless
    (rule: module docstring, "inheritance"): `moi_guard` haploinsufficient | dominant_lof_records |
    dominant_other_records. `_classify` then does not read one copy as carrier status only. A row whose recessive
    mode an expert panel states for the variant itself (`stated_mode`) is held to rule (a), and of rule (b) only to
    its loss-of-function half with a higher bar (PANEL_LOF_SHARE, PANEL_LOF_MIN): what other alleles do is no
    argument against a statement about this one, unless this one is a broken copy like them. Returns the run's
    details; `dosage` false
    means the ClinGen scores are not in the lake and rule (a) was not applied (the panel-stated rows are counted in
    the details' `expert_panel` block, `_panel_details`)."""
    def recessive(r: dict[str, Any]) -> bool:
        stated = stated_mode(r)
        if stated is not None:
            return stated == "AR"
        return bool(r.get("moi_condition")) and set(r["moi_condition"]) <= RECESSIVE

    need = [r for r in rows if r["is_plp"] and r.get("mild") is None and recessive(r)
            and set(r.get("moi_set") or []) & DOMINANT_LIKE]  # fmt: skip
    details: dict[str, Any] = {"dosage": has_table(con, "gene_dosage"), "checked": len(need), "guarded": 0, "by": {}}
    if not need:
        return details
    genes = sorted({r["gene"] for r in need})
    scored: set[str] = set()
    if details["dosage"]:
        scored = {g for (g,) in con.execute(
            "SELECT DISTINCT gene FROM gene_dosage WHERE hi_score = 3 AND gene IN (SELECT unnest($genes))",
            {"genes": genes}).fetchall()}  # fmt: skip
    # per gene and kind of allele: its P/LP records with a star and a matched condition, and how many of them name
    # dominant conditions only
    seen: dict[tuple[str, bool], tuple[int, int]] = {}
    if has_table(con, "clinvar") and has_table(con, "gene_disease"):
        seen = {(g, bool(lof)): (n_dominant, n) for g, lof, n_dominant, n in con.execute(f"""
            SELECT gene, lof, count(*) FILTER (WHERE NOT list_has_any(m, $recessive)), count(*) FROM (
              SELECT e.gene, {LOF_SQL.format(a="e")} AS lof, {MOI_CONDITION_SQL.format(a="e")} AS m
              FROM clinvar e WHERE e.is_plp AND e.stars >= 1 AND e.gene IN (SELECT unnest($genes)))
            WHERE len(m) > 0 GROUP BY 1, 2""",
            {"genes": genes, "recessive": sorted(RECESSIVE)}).fetchall()}  # fmt: skip
    for r in need:
        lof = bool(r.get("clinvar_lof")) or r.get("impact") == "HIGH"
        n_dominant, n = seen.get((r["gene"], lof), (0, 0))
        if r["gene"] in scored:
            r["moi_guard"] = "haploinsufficient"
        elif stated_mode(r) is None and n_dominant:  # rule (b)
            r["moi_guard"] = "dominant_lof_records" if lof else "dominant_other_records"
        elif stated_mode(r) is not None and lof and n_dominant >= max(PANEL_LOF_MIN, PANEL_LOF_SHARE * n):
            r["moi_guard"] = "dominant_lof_records"  # rule (b) for a panel-stated loss of function: the higher bar
        else:
            continue
        details["guarded"] += 1
        details["by"][r["moi_guard"]] = details["by"].get(r["moi_guard"], 0) + 1
    return details


def _findings(con, sample: str, rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, Any], dict[str, Any]]:
    """The candidate rows (each with its `copies`) through the pre-passes and the classification, in the order
    the rules need; returns the findings, the details of the mild-allele pass and those of the recessive guard."""
    _alpha_globin(con, sample, rows)
    mild_details = _mild_alleles(con, sample, rows)  # before the pairs: it decides which rows are P/LP alleles
    guard_details = _recessive_guard(con, rows)  # after the list: a listed allele is read by its entry
    _phase_pairs(con, sample, rows)
    per_gene: dict[str, int] = {}
    for r in rows:
        if r["is_plp"]:
            per_gene[r["gene"]] = per_gene.get(r["gene"], 0) + 1
    findings = [_classify(r, per_gene.get(r["gene"], 0)) for r in rows]
    findings.sort(key=lambda f: (TIER_ORDER.index(f["tier"]), -(f["stars"] or 0), f["gene"] or ""))
    return findings, mild_details, guard_details


SPLICE_NOTE_MIN = 0.2  # = candidates.SPLICE_MIN: the raw SpliceAI delta score from which an effect is predicted
PLP_SIGS = ("P", "LP", "P/LP")
# a consequence term with one of these in it changes the protein, in bcftools csq's words or in ClinVar's
PROTEIN_CHANGING = ("frameshift", "stop_gained", "stop_lost", "start_lost", "nonsense", "initiat", "splice_donor",
                    "splice_acceptor", "missense", "inframe", "coding_sequence", "protein_altering")  # fmt: skip


def protein_unchanged(f: dict[str, Any]) -> bool:
    """The consequence shown for this row leaves the protein's amino acids as they are (synonymous, intronic away
    from the two bases at the exon end, a UTR): so the page shows a pathogenic record without showing what makes it
    one. Both descriptions must agree: the canonical transcript's (`impact`, `consequence`) and ClinVar's own
    (`clinvar_consequence`), which can be on another transcript. No description at all is not "unchanged"."""
    if f.get("impact") in ("HIGH", "MODERATE"):
        return False
    terms = [str(t).lower() for t in (f.get("consequence"), f.get("clinvar_consequence")) if t and str(t).strip()]
    return bool(terms) and not any(w in t for t in terms for w in PROTEIN_CHANGING)


def _splice_notes(con, findings: list[dict[str, Any]]) -> dict[str, Any]:
    """Rule "splice note" of the docstring: every row takes the local splice prediction of its allele (`splice_score`,
    `splice_change`, `splice_region`, `splice_tool`; NULL = not assessed), and a P/LP row whose consequence leaves the
    protein as it is gets one reason saying what the prediction shows. No level and no pattern changes. Returns the
    run's `splice` block."""
    for f in findings:
        f.update(splice_score=None, splice_change=None, splice_region=None, splice_tool=None)
    details: dict[str, Any] = {"table": False, "min_score": SPLICE_NOTE_MIN, "rows_scored": 0, "protein_unchanged": 0,
                               "predicted": 0, "no_predicted_effect": 0, "not_assessed": 0}  # fmt: skip
    scores: dict[tuple, list[dict[str, Any]]] = {}
    if has_table(con, "splice_pred") and "in_cds" in {r[0] for r in con.execute('DESCRIBE "splice_pred"').fetchall()}:
        from .ingest.splice import scope_sql

        details["table"] = True
        con.execute("CREATE OR REPLACE TEMP TABLE _splice_keys (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR)")
        keys = sorted({(f["chrom"], f["pos"], f["ref"], f["alt"]) for f in findings})
        if keys:
            con.executemany("INSERT INTO _splice_keys VALUES (?, ?, ?, ?)", keys)
        cols = ("chrom", "pos", "ref", "alt", "gene", "transcript_id", "score", "change", "region", "tool")
        for row in con.execute(
            f"""
            SELECT s.chrom, s.pos, s.ref, s.alt, s.gene, s.transcript_id, s.ds_max::DOUBLE, s.ds_max_kind, s.region,
                   s.tool || ' ' || s.tool_version
            FROM splice_pred s SEMI JOIN _splice_keys k USING (chrom, pos, ref, alt)
            WHERE s.status = 'scored' AND s.ds_max IS NOT NULL AND {scope_sql("s")}
            ORDER BY s.gene, s.transcript_id
            """
        ).fetchall():
            d = dict(zip(cols, row, strict=True))
            scores.setdefault((d["chrom"], d["pos"], d["ref"], d["alt"]), []).append(d)
    for f in findings:
        mine = scores.get((f["chrom"], f["pos"], f["ref"], f["alt"]), [])
        # the prediction made on this row's own transcript, else on its gene: an allele inside two genes has two
        hit = next((d for d in mine if f.get("transcript_id") and d["transcript_id"] == f["transcript_id"]), None) \
            or next((d for d in mine if f.get("gene") and d["gene"] == f["gene"]), None)  # fmt: skip
        if hit is not None:
            f.update(splice_score=hit["score"], splice_change=hit["change"], splice_region=hit["region"],
                     splice_tool=hit["tool"])  # fmt: skip
            details["rows_scored"] += 1
        # said only where the row is read as pathogenic and nothing shown explains it; a listed mild allele is
        # worded by its own entry, which says what the allele does
        if f.get("sig") not in PLP_SIGS or f.get("mild_allele") or not protein_unchanged(f):
            continue
        details["protein_unchanged"] += 1
        if hit is None:
            details["not_assessed"] += 1
            f["reasons"].append("protein unchanged, no splice prediction")
        elif hit["score"] >= SPLICE_NOTE_MIN:
            details["predicted"] += 1
            f["reasons"].append(f"protein unchanged, splice prediction {hit['score']:.2f} ({hit['change'] or 'change'})")
        else:
            details["no_predicted_effect"] += 1
            f["reasons"].append(f"protein unchanged, no predicted splice effect ({hit['score']:.2f})")
    return details


def _panel_details(con, rows: list[dict[str, Any]], findings: list[dict[str, Any]]) -> dict[str, Any]:
    """The run's `expert_panel` block: whether `panel_moi` was there, how many candidate rows its statements matched,
    how many were read (by mode, and how many the guard then set aside), and why the others were not."""
    if not has_table(con, "panel_moi"):
        return {"table": False, "note": "no table panel_moi: every mode was read from the record's conditions or the "
                                        "gene (genomemo fetch clingen_erepo, then genomemo ingest erepo)"}
    version = con.execute("SELECT max(version) FROM sources WHERE name = 'clingen_erepo'").fetchone() \
        if has_table(con, "sources") else None  # fmt: skip
    matched = [r for r in rows if r.get("panel_calls")]
    used = [r for r in matched if stated_mode(r) is not None]
    not_used: dict[str, int] = {}
    for r in matched:
        if stated_mode(r) is not None:
            continue
        modes = {c.get("moi") for c in _same_gene(r)}
        why = ("mild_allele" if r.get("mild") is not None else "not_plp" if not r.get("is_plp")
               else "other_gene" if not modes else "several_modes" if len(modes) > 1
               else "recessive_against_the_gene" if _recessive_against_the_gene(r) else "mode_not_read")  # fmt: skip
        not_used[why] = not_used.get(why, 0) + 1
    by_mode: dict[str, int] = {}
    for r in used:
        by_mode[stated_mode(r)] = by_mode.get(stated_mode(r), 0) + 1
    return {"table": True, "version": version[0] if version else None, "rows_matched": len(matched),
            "rows_read": len(used), "by_mode": dict(sorted(by_mode.items())), "not_read": dict(sorted(not_used.items())),
            "set_aside": sum(1 for f in findings if f.get("panel") and f.get("moi_guard"))}  # fmt: skip


def run_screen(sample: str) -> dict[str, Any]:
    con = db.connect()
    rows = _candidates(con, sample)
    sex = sample_sex(sample)
    for r in rows:
        r["copies"] = expected_copies(sex, r["chrom"], r["pos"])
    findings, mild_details, guard_details = _findings(con, sample, rows)
    panel_details = _panel_details(con, rows, findings)
    splice_details = _splice_notes(con, findings)
    out_dir = staging.stage(LAKE / "findings" / f"sample={sample}")
    schema_hint = {"af_gnomad": pa.float64(), "af_gnomad_eas": pa.float64(), "af_wbbc": pa.float64(),
                   "af_max": pa.float64(), "phase": pa.string(), "phase_partner": pa.string(),
                   "phase_source": pa.string(), "phase_hint": pa.string(), "moi_guard": pa.string(),
                   "panel": pa.string(), "panel_disease": pa.string(), "mild_allele": pa.string(),
                   "mild_case": pa.string(), "mild_partner": pa.string(), "mild_evidence": pa.string(),
                   "tract_fragments": pa.int64(), "tract_allele_fragments": pa.int64(),
                   "clinvar_consequence": pa.string(), "splice_score": pa.float64(), "splice_change": pa.string(),
                   "splice_region": pa.string(), "splice_tool": pa.string()}
    table = pa.Table.from_pylist(findings) if findings else pa.table({"tier": pa.array([], pa.string())})
    for name, typ in schema_hint.items():
        if name in table.column_names and table.schema.field(name).type == pa.null():
            table = table.set_column(table.column_names.index(name), name, pa.array([None] * len(table), typ))
    pq.write_table(table, out_dir / "findings.parquet", compression="zstd")
    staging.publish(out_dir)
    by_tier = {t: sum(f["tier"] == t for f in findings) for t in TIER_ORDER}
    clinvar_version = con.execute("SELECT version FROM sources WHERE name = 'clinvar'").fetchone()[0]
    con.close()
    db.record_source(
        f"findings_{sample}", "analysis", version=f"screen v1 on ClinVar {clinvar_version}", source=None,
        n_rows=len(findings), details={"by_tier": by_tier, "min_gq": MIN_GQ, "min_dp": MIN_DP, "common_af": COMMON_AF,
                                       "mild": mild_details, "recessive_guard": guard_details,
                                       "expert_panel": panel_details, "splice": splice_details},
    )  # fmt: skip
    return {"sample": sample, "n_findings": len(findings), "by_tier": by_tier}
