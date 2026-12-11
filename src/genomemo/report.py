"""Plain-language report: one page that says, in plain Chinese, what the results mean.

    build_report(con, sample, sample_info=None) -> dict

Rule-built and deterministic: the same lake gives the same JSON (no timestamps, no network, no
LLM). It only composes what other modules already wrote: `findings`, `pgx_genes`, `pgx_drugs`,
`traits`, `candidates`, `sv_leads`, `ancestry`, `prs`, `calls` / `callable` and `sources`. Curated wording the lake lacks (glossary, what a
pharmacogene does, Chinese drug names) lives in `panels/plain_language.yaml`.

Rules (the project's core, see CLAUDE.md "How to write the answer")
  missing      a module that has not run for the sample is reported as `not_run`, never as
               "nothing found". An empty group says "在能评估的范围内没有发现" and the blind
               spots are stated next to it.
  confidence   every item gets one of three groups from two levels, each 0..3:
                 genotype  3 direct call / callable reference (trusted quality)
                           2 inferred: star-allele call, multi-site haplotype rule
                           1 partial: phase assumed, PGx gene `incomplete` / `ambiguous` /
                             not effectively phased, or resting on a position that was read as
                             reference on a hint only (`n_ref_weak`: the variant caller's own
                             genotype quality is low there; genotype.py, "Reference as a hint")
                           a pharmacogene called from the reads by another tool (`call_from =
                           'reads'`: CYP2D6, HLA-A, HLA-B) is 2, or 1 when it was passed on with
                           a doubt still open (`call_doubt`); never 3. MT-RNR1 read from the
                           mitochondrial calls (`call_from = 'mito'`) follows the same rule: no
                           real carrier of m.1555A>G or m.1494C>T was available to check it on
                           0 low-quality call
                 evidence  3 strong: ClinVar >= 2 stars; CPIC "Strong", or a guideline and an
                             FDA label both asking for a change; trait panel "strong"
                           2 moderate: ClinVar 1 star; any other guideline or FDA label
                           1 limited: FDA PGx association table only, CPIC "Optional", 0 stars
               group = min(genotype, evidence): 3 solid (确定), 2 fairly (比较确定), <= 1 hint
               (仅是线索). `look` findings are capped at fairly. Only `solid` is worded as plain
               fact; the others as a tendency or possibility.
  health       findings tiers act and look; carrier = tier carrier (a het P/LP in a recessive
               gene is carrier status, not a diagnosis). Lower tiers get one line with counts.
               A finding whose mode of inheritance a ClinGen expert panel states for the variant
               (`moi_source` expert_panel; screen.py, "inheritance") adds one sentence to `what` that
               says so, with the panel and the disease quoted in English as the Evidence Repository
               gives them, and, when the gene has diseases of other modes (`gene_moi`), that this is why
               the item is read the way it is. Where such a recessive reading was set aside
               (`moi_guard`: the gene's ClinGen score, or a loss of function in a gene whose losses of
               function are mostly dominant), a caveat names both. The statement never changes the
               confidence: that stays the lower of the genotype and the ClinVar stars.
               A pathogenic record whose consequence leaves the protein as it is (synonymous, intronic,
               a UTR; screen.py, "splice note") adds what the splice prediction made on this machine
               shows (`_splice_note`): a predicted effect as one possible explanation and a prediction
               only, a low score as "not the same as normal splicing", or that no prediction was made;
               and that the submitters' own evidence is not in these data. Never a reason to trust or
               doubt the record more: the level and the confidence stay as they are. Not added to an
               item about two variants, nor to a listed mild allele (the list's entry says what it does).
  drugs        starts from `pgx_drugs.actionable` (a heuristic, not a judgement). Rows whose text
               says no change is needed ("no need to avoid", "no action is needed") are kept as
               "知道即可", never as something to act on. Rows are grouped by the gene(s) whose
               result is not PharmCAT's default phenotype; genes sharing a recommendation are
               merged (e.g. NUDT15 + TPMT). Default phenotypes (CFTR "ivacaftor non-responsive",
               RYR1/CACNA1S "Uncertain Susceptibility") are never findings. Recommendation text
               is quoted in the original English. An HLA result reads "*15:02 positive / *57:01
               negative": a gene is notable when it carries one of the alleles, and "negative"
               is a typed result (shown as 未见), which exists only when the gene was typed from
               the reads; an untyped gene stays 没能判定. A call from the reads says so, names
               the tool and says it is not a clinical test.
  traits       readings from `traits`; `sensitive` rows are flagged so the page can hide them
               (browser setting `lg.traits.revealSensitive`) and are never in the top list or
               in the main counts.
  top          up to five items, by how much they could matter for a decision: act findings,
               drug genes whose advice is to avoid or drastically change, look findings,
               carrier status, other drug genes, then drug genes that could not be called, then
               candidates of tier lead (never look or lower).
  leads        rows of `candidates` (`genomemo candidates run`): rare variants predicted to damage a
               protein that ClinVar does not classify. Always 仅是线索 (hint), whatever the tier:
               the damage is a prediction and no lab or expert panel has classified the variant.
               At most three items, from tiers lead and look; carrier / check / weak are only
               counted in one line. Each item says the variant is a lead for a clinical
               geneticist, not a diagnosis, and that without matching symptoms in the person or
               the family it usually means little. Within a tier: loss of function, then
               missense, then splice. A splice item (`kind` splice, SpliceAI run locally) says
               where the variant sits, which change is predicted and the score, that splicing
               predictions miss and over-call and a healthy person carries ten or so (10 to 18 in the
               six genomes measured, docstring of candidates.py), and that only an RNA test or a
               clinical laboratory can confirm a splicing effect. The scope line and the blind spot
               name the splice predictions when the leads read them (`details.splice.assessed` of
               the run), say what they cover (near exon boundaries: introns up to 50 bases, coding
               exon bases) and that deep intronic, non-coding exonic and single-exon alleles were
               not assessed; when the leads did not read them, that splicing beyond the two
               canonical bases was not assessed. A low score is "no predicted effect".
               An in-frame item (`kind` inframe, after splice within a tier) says how many amino
               acids the change removes or adds, or that the stop codon is lost, and never calls it
               harmful: whether it is harmful is "not settled"; that no predictor is reliable for it
               and that ACMG gives a length change moderate weight only; that a healthy person
               carries one to a few (1 to 6 in the six genomes measured, docstring of
               candidates.py); and that family testing or a functional test of the protein is what
               settles such a variant. Its caveats name the in-frame demotions (repeat, the ends of
               the protein, insertion, minor transcript). The scope line and the blind spot say
               whether the run read in-frame changes (`details.inframe.assessed`) and that in-frame
               "delins" were not assessed; a run from before the rule says in-frame changes were not
               assessed.
               A uorf item (`kind` uorf, after in-frame within a tier; only ever tier look) says,
               before any term, that the change lies in the stretch before the start of the gene's
               coding sequence ([[utr5|5' UTR]]) and creates a new start signal (or removes the stop of
               a small upstream reading frame), so ribosomes may start there and read into the coding
               sequence out of frame (or add a stretch to the front of the protein); that in some
               genes that lowers the amount of normal protein; that such changes are known to cause
               disease in only a few genes and whether this one does cannot be told from the data; and
               that only a clinical laboratory, with a functional test or family data, can confirm it.
               Never "harmful", never that this variant lowers the protein. The scope line and the
               blind spot say whether the run read this class (`details.uorf.assessed`) and that other
               regulatory variants were not assessed.
  sv_leads     rows of `sv_leads` (`genomemo candidates sv`): the provider's deletions, duplications and insertions
               read against disease genes and ClinGen regions; a block of its own, `report["sv_leads"]`. Always
               仅是线索, whatever the tier: the call comes from short reads and its effect is inferred by rule. At
               most two items, from tiers lead and look, one per event with its genes listed; carrier and weak rows
               are counted in one line. The block keeps its own counts (never added to `leads`); its items count as
               hints in the summary, like the candidates' items. Only tier lead may enter the top list, at the rank
               of a candidate lead. A small variant in the same recessive gene is "phase unknown", never compound
               heterozygous; one written homozygous inside the deleted stretch is said to sit on the copy that is
               left (both copies affected if both calls are right), still at the row's tier. Every item names how a clinical laboratory would confirm it (CMA, MLPA, long reads).
               Ran with nothing to show: "nothing found in what could be assessed" with the detection rates of
               the import's validation beside it, never "no structural variant". Files registered but not imported
               or not interpreted: `not_run` with the commands. No SV or CNV file registered: the block is absent
               (None) and the blind spot on copy number says so.

  repeats      repeat expansions sized from the reads (`repeats`, from `genomemo reads repeats`) are a block of the
               health section, `report["repeats"]`. A locus where every allele was read as normal is listed as
               "no expansion seen" (`clear`), 比较确定 at most, with what that does not rule out (a long expansion
               can be missed; two alleles that look alike). Anything else is an item and 仅是线索 whatever the
               size, because no laboratory-confirmed expansion was available to validate the method: `finding`
               (an allele read across and sized in the reduced-penetrance or full range), `unclear` (an allele
               that could not be sized and may lie there: "at least N", never a number), `info` (intermediate:
               the person is usually not affected), `unknown` (no_call, never normal). Only a non-sensitive
               `finding`, `unclear` or `unknown` is counted, and only a non-sensitive full-range `finding` can
               enter the top list (not one expanded allele of a recessive locus, which is worded as possible
               carrier status). A sensitive locus (adult-onset neurodegeneration without a treatment that
               changes its course: HTT and others, flagged in panels/repeats.yaml) is hidden by default whatever
               its result, clear ones included, and is outside the counts whether shown or not, so that neither
               a count nor a list gives a result away. Every item says such results are common in healthy
               people (the validation cohort's own count) and asks for a clinical laboratory before anything
               is decided; a sensitive one suggests genetic counselling before the confirming test. Not run:
               absent from the page, named in the blind spots and next steps.

  gene copies  the four genes that are often deleted outright (`gene_copies`: CYP2A6, UGT2B17, GSTM1, GSTT1,
               from `genomemo reads genedel`) are a block of the drug section, `report["gene_copies"]`. They are
               information, not findings: none is counted, none enters the top list, and no sentence calls a
               deletion a disease. A called copy number is 比较确定 at most, a low_confidence one 仅是线索
               with the module's reasons in plain words, a no_call 无法判断 and never "two copies". Zero
               copies reads "no enzyme", one copy "less, not none", two copies "no whole-gene deletion",
               which does not cover small variants inside the gene. A frequency names where it was counted;
               a disease association carries its effect size, the populations and PMIDs and says it does
               not predict one person; only UGT2B17 at zero copies has something to tell a doctor
               (belzutifan, from the FDA table and the US label). Drug names stay in English (no name
               confirmed in an NMPA document). More than two copies is always a hint. Not run is absent
               from the page and named in the blind spots and next steps, never worded as a negative.

  phase        two variants of one recessive gene that the screen places on different copies
               (`two_variants_in_trans`) are one health item, worded as "one on each copy" with how that is
               known (the reads, or the VCF's phase) and a request to confirm the phase too; on the same
               copy (`two_variants_in_cis`) they are one carrier item. Both are 比较确定 at most: phase is an
               inference. Unknown phase keeps the wording that asks for the parents or a phase-aware test;
               when the reads only suggest an arrangement (`phase_hint`: a pair they often get wrong) the
               item says so as a clue and stays unknown. The blind spots carry one entry on phase
               (`_phase_spot`): how far it reaches and whether the reads were used; not run is named there
               and in the next steps.
  alpha globin a variant the screen places opposite an alpha-globin deletion (`pattern`
               over_alpha0_deletion | over_alpha_plus_deletion) is worded by both chromosomes: the VCF wrote
               "two copies" and there is one; with both genes gone on the other chromosome it is the
               genotype of non-deletional haemoglobin H disease (a health item that asks for a blood count,
               haemoglobin analysis and clinical confirmation; its severity sentence follows the summary of
               GeneReviews "Alpha-Thalassemia", PMID 20301608, revised 2026-04-23), with one gene gone it sits in the carrier
               section (two of four genes, mild for the person, what matters is the partner). Both are
               比较确定 at most, because the deletion is inferred from the reads, and the `hba` item points
               to them.
  mild alleles a finding that involves a listed mild allele (`findings.mild_allele`, or `mild_partner` on the
               other P/LP variant of the gene; panels/mild_alleles.yaml: GJB2 p.Val37Ile and p.Met34Thr, the 5T
               alleles of CFTR) is worded from the list, never by the general sentences: what the allele is,
               then what this genotype means (`mild_case`: one copy; both copies; together with another P/LP
               variant; two different listed alleles), with the list's own next step. The title says "mild
               pathogenic variant"; no sentence calls one copy plain carrier status of the classic disease or
               two copies its genotype. One copy is an item of the carrier section, both copies or a pair an
               item of the health section (the screen's level look, so never 确定 and never ahead of an act
               item in the top list). An allele inside a repeat (the CFTR ones) is
               比较确定 at most and says that the reading was checked on one caller. The "how sure" line names
               the list's frequency sentence and the papers it rests on, each with how much of it was read.
               No local sample carries a listed allele: synthetic rows only.
               A 5T row says where its allele was read (`findings.mild_evidence`, `mild.evidence_wording`): from the
               VCF only (the reads were not counted), from the VCF and the count in the reads (the same allele and
               copies, n of m fragments: a second reading of the same reads, never "confirmed"), or from the reads
               alone (n of m fragments, no VCF record in a form of the list, so the site look-up may show reference);
               the caveat then gives the count's validation instead of, or after, the one-caller sentence. Still
               比较确定 at most. A row whose two readings differ is tier check, so no item: the 5T check of the reads
               (next block) says 无法判断.

  reads        carrier checks made from the reads (`smn`: SMN1 copy number; `hba`: alpha-thalassaemia
               deletions; `gba1`: Gaucher-disease variants that the pseudogene GBAP1 hides; one row per
               sample each) join the carrier section. For `gba1`: one allele is a carrier item; two phased
               alleles are a health item (tier act) that asks for confirmation; two unphased ones are a
               health item (tier look) that says carrier and affected cannot be told apart; none found is
               listed as checked with what the tool's list does not cover; no_call is 无法判断. When any
               variant was called, the Parkinson's-disease statement is a second item (`reads:gba1_pd`,
               `sensitive`, section health): odds ratios and the cumulative risk by about age 80 with their
               PMIDs, "most carriers never develop it", nothing to do about it, never a personal
               probability; the carrier item itself does not mention it. A variant that only raises
               Parkinson's risk (p.Glu365Lys, p.Thr408Met) gets that item without numbers and no carrier
               item. A GBA1 item of the clinical screen next to a carrier result gets a note that both are
               probably the same variant. A copy number from read depth is an inferred genotype: 比较确定 at most
               when the module's status is called, 仅是线索 when low_confidence, and a no_call reads
               无法判断, never "two copies". One SMN1 copy is a carrier item (tier carrier); zero copies is
               a health item (tier act) that asks for clinical confirmation before any conclusion; two
               or more is listed as checked with the remaining chance stated (both copies on one
               chromosome, small variants inside the gene) and is not counted. The silent-carrier
               marker g.27134T>G is mentioned only when present, as a hint: in East Asians it is rare
               and weakly linked. For `hba` the wording follows the chromosomes, not the gene count:
               a chromosome with both alpha genes deleted (alpha-zero) is what matters for children
               and is said first; one gene left is a health item (the HbH genotype); a deletion of one
               gene on one or both chromosomes is a carrier item; no deletion found is listed as
               checked with what was not assessed (point mutations, rarer deletions, a deletion on one
               chromosome with a triplication on the other); extra genes alone are not a finding; no
               gene at all is never believed and reads 无法判断. A sample with no row says nothing here
               and stays in the blind spots.
               CFTR's 5T tract counted in the reads (`cftr_tract`, `_cftr_tract_check`; item `reads:cftr_tract`) is a
               check of this section, never an item of its own: called with no listed 5T allele, one line listed as
               checked (比较确定 at most, not counted) with what it does not rule out; a shorter T tract outside the
               list is said to be seen and not interpreted. Called with a listed 5T allele: no second item, the
               finding's own item carries it (above). The two routes differ, or the reads count a listed allele that
               the screen holds no row for (it ran before the count, or the entry is not applied): 无法判断, counted.
               no_call: 无法判断 with the reason in plain words (usually too few reads across the repeat), counted.
               Not run while the sample has a CRAM: the blind spots and next steps name the command.

  carrier list the stored result of `genomemo carrier run` (table `carrier_screen`, one row per gene of the ACMG
               Tier 3 list) adds one line to the carrier section (`carrier.screen`): genes per status with a link
               to the 临床发现 page (`/findings#carrier`), worded by `carrier_plain.report_line`. It adds no item,
               changes no count and enters no top list: every carrier result in it is already an item of this
               section or the health section, worded there. A carrier item of this section in a gene the list does
               not hold is named as outside the list, so a count of 0 never reads as contradicting it. Sensitive rows (FMR1 when the repeats were sized) are
               left out of its numbers. Not run: the line names the command and says it is not a result.

  exon copies  deletions and duplications of whole exons in 108 genes of the carrier list, read from read depth
               (`exon_copies`, `genomemo reads exons`; added 2026-12-09), a block at the end of the carrier section
               (`carrier.exons`). Run with nothing seen: one line listed as checked, with the measured detection
               limits, not counted. A confident deletion is an item (kind exon_cnv): 仅是线索, counted like the leads'
               items, never in the top list. It is 仅是线索 rather than 比较确定 because what the item says is what the
               deletion means (carrier status, or for no copy left an effect on the person), and neither the deletion
               of these exons nor its effect on the gene has had an independent test; the carrier page reads the same
               gene as unclear at the same level. Worded as "if real, one copy lacks exons a-b: that is how a carrier
               looks", or "may affect you, not only children" when no copy is left; it asks for MLPA or qPCR in a
               clinical laboratory. One event is one item: a deletion that overlaps an `sv_leads` deletion shown in the
               leads part becomes a pointer to that item (`pointers`), not a second item. Duplications and weak events
               are one information line, not counted. FMR1 (sensitive on the carrier page) is left out entirely. Not
               run: no block; the blind spots and next steps name the command when the sample has reads.

  mito         mitochondrial DNA (`mito`, `mito_variants`, written by `genomemo mito run`). A chrM call is a
               share of reads, so nothing here is worded as one or two copies. A ClinVar P/LP variant of
               tier act or look is a health item: 确定 only when nearly every read carries it and ClinVar
               has >= 2 stars; one carried by part of the copies (heteroplasmy) is 比较确定 at most when the
               reads were checked, 仅是线索 from a VCF alone, and always says that the share in blood
               neither confirms nor excludes disease. With no such variant one entry is listed as
               checked (not counted): nothing found at 10% of reads or more, with what is not assessed.
               Mixed positions without a disease record are listed as information, never as a health
               finding and never counted. No chrM data, no callable chrM or a caller that skipped chrM
               reads 无法判断 (counted); a module that never ran is named in the blind spots. A suspected
               two-person mixture turns every mitochondrial entry into 仅是线索. MT-RNR1 is a drug gene:
               it is worded in the drugs section, and this part only points there.

  frequency    findings and leads quote the allele's frequency in the closest population that has
               it (WBBC, then gnomAD East Asian, then gnomAD all). When it rests on five or fewer
               observed copies it is worded as that count among N people, never as "1 in N".

  ancestry     the stored result of `genomemo ancestry run`, as up to three sentences, each with its own
               group: the continental share is solid when the top group is above 90% (fairly above
               60%, else hint); the nearest East Asian reference group is fairly at best; the
               position on the Han north-south direction is fairly when the nearest group is a Han
               one, else hint. No sentence names a province. Ancestry is not a health item: it is
               left out of the summary counts and of the top list. A sample that could not be
               estimated (too few assessable sites, no callable regions) reads 无法判断.

  groups       the stored result of `genomemo ancestry groups` (table `ancestry_group_match`), worded by
               `groups_plain` for the report and the 祖源 page alike: one line about which cluster of a wider
               set of reference groups (gnomAD's HGDP + 1000 Genomes callset) the genome is most similar to.
               Only a cluster is ever named, with every group in it, because single groups cannot be told
               apart (the numbers are in `ancestry/groups.py`); the dataset is named in the sentence. A named
               cluster is fairly (比较确定) at most, and only a hint when the continental answer is not at
               least 90% one group or is missing, because the comparison is with single groups. unclear, too
               few sites and no callable regions read 无法判断, never a negative, and no group is named there.
               No sentence says the reader is of a group, names an ethnicity, a share of ancestry, a place of
               origin or a province. Like the rest of ancestry, out of the counts and the top list.

  lineages     the stored rows of `genomemo ancestry haplogroups` (table `haplogroups`): the maternal line
               (mitochondrial DNA) and the paternal line (Y chromosome), worded by `lineages_plain` for the
               report and the 祖源 page alike. Each is one line of ancestors out of thousands: no sentence
               words it as ethnicity, a share of ancestry, a place of origin or a health fact, and none
               quotes how common a haplogroup is. A called haplogroup is a tool's inference with no
               laboratory check, so fairly (比较确定) at most; low_confidence is hint (仅是线索) with the
               reasons in plain words; a deeper branch the tool points at is a hint beside the call, never
               the call. no_call, no_data and sex_unknown read 无法判断; a woman's paternal line reads
               "not applicable"; a line whose tool is missing reads "not run". None of them is a negative.
               Like the rest of ancestry, out of the counts and the top list.

  prs          the stored result of `genomemo prs run`, worded by `prs.plain.prs_plain` (shared with the 多基因评分
               page). Every placed score is hint (仅是线索): a percentile among the reference people plus the
               published effect per standard deviation with the cohort it was measured in. Absolute risk
               only from the panel's `context` (lifetime risk by score fifth in the validation study),
               otherwise the item says none is given and why; where that context exists it also says how
               many people in the top fifth did not get the disease. A score that cannot be placed
               (too_few_sites, reference_mismatch, sex_unknown, no_callable) reads 无法判断 with the
               reason; a score for the other sex is listed as not applicable. A score of something a
               routine check measures (blood pressure, body weight, blood lipids, bone density) says in
               every reading that the measurement is the answer and a low score no reason to skip it. Items
               carry the panel's group (cardiometabolic, cancer, other, check) and the page lists them by
               group. Like ancestry, polygenic scores are left out of the summary counts and the top list.

Text may carry glossary markup `[[key|shown text]]`; the web UI turns it into a <Term>.

Both languages: every sentence is written in Chinese and in English (`genomemo.i18n.T`), the same claims at the
same strength; the language is read when the report is built. Module-level tables hold (Chinese, English)
pairs, resolved with `T(*TABLE[key])` when a sentence is built. Chinese sentences run together; English ones
are joined with a space (`_sentences`), and every English sentence ends with a full stop (the page picks the
top-list line at ". "). In English, `panels/plain_language.yaml` is read with its English overlay
(`panels/en/plain_language.yaml`, per language in the cache), and no Chinese drug name is given: `drug_zh` is
None, so the page shows the English name.
"""

from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

from . import phasing
from .config import CHROMS, ROOT
from .i18n import T, english_path, get_lang, keep, localise, plural
from .pgx.parse import DEFAULT_PHENOTYPES
from .queries import _rows, has_table

PANEL_PATH = ROOT / "panels" / "plain_language.yaml"
TRAITS_PANEL_PATH = ROOT / "panels" / "traits.yaml"
GENOME_BP = 3_099_734_149  # GRCh38 primary assembly incl. N gaps, X, Y, MT (same as the summary API)
TOP_N = 5

GROUPS = ("solid", "fairly", "hint")
# Module-level tables hold (Chinese, English) pairs, resolved with T(*TABLE[key]) when a sentence is built.
GROUP_LABEL = {"solid": ("确定", "Certain"), "fairly": ("比较确定", "Fairly certain"), "hint": ("仅是线索", "A hint only"),
               "unknown": ("无法判断", "Cannot tell")}  # fmt: skip
TIER_ORDER = ["act", "look", "carrier", "info", "review", "check", "weak"]
_DEFAULT_PHENOS = {p.lower() for p in DEFAULT_PHENOTYPES}
# Recommendation texts that PharmCAT's `actionable` heuristic flags but that change nothing.
NO_CHANGE = re.compile(
    r"no need to avoid|no action is (needed|required)|no indication to change|"
    r"no (dose|dosing) (adjustment|change)s? (is|are) (needed|required|necessary)",
    re.IGNORECASE,
)
HIGH_IMPACT = re.compile(r"\bavoid|alternative|contraindicated|10-fold|10% of", re.IGNORECASE)
TERM_RE = re.compile(r"\[\[([a-z0-9_]+)\|([^\]]+)\]\]")

SOURCE_LABEL = {
    ("CPIC", "guideline"): ("CPIC 指南", "CPIC guideline"),
    ("DPWG", "guideline"): ("DPWG 指南", "DPWG guideline"),
    ("FDA", "label"): ("FDA 药品说明书", "FDA drug label"),
    ("FDA", "pgx_association"): ("FDA 药物基因组关联表", "FDA Table of Pharmacogenetic Associations"),
}
SOURCE_ORDER = [("CPIC", "guideline"), ("DPWG", "guideline"), ("FDA", "label"), ("FDA", "pgx_association")]
CLASS_LABEL = {"Strong": ("强推荐", "Strong recommendation"), "Moderate": ("中等推荐", "Moderate recommendation"),
               "Optional": ("可选", "Optional")}  # fmt: skip
PHENO_SHORT = {
    "normal metabolizer": ("正常代谢型", "normal metabolizer"),
    "intermediate metabolizer": ("中间代谢型", "intermediate metabolizer"),
    "likely intermediate metabolizer": ("可能为中间代谢型", "likely intermediate metabolizer"),
    "poor metabolizer": ("慢代谢型", "poor metabolizer"),
    "likely poor metabolizer": ("可能为慢代谢型", "likely poor metabolizer"),
    "rapid metabolizer": ("快代谢型", "rapid metabolizer"),
    "ultrarapid metabolizer": ("超快代谢型", "ultrarapid metabolizer"),
    "normal function": ("功能正常", "normal function"),
    "decreased function": ("功能降低", "decreased function"),
    "possible decreased function": ("可能功能降低", "possibly decreased function"),
    "poor function": ("功能很低", "very low function"),
    "increased function": ("功能增强", "increased function"),
    "indeterminate": ("无法确定", "cannot be determined"),
    "uncertain susceptibility": ("未发现已知易感变异（默认结果）", "no known susceptibility variant found (default result)"),
    "malignant hyperthermia susceptibility": ("恶性高热易感", "susceptible to malignant hyperthermia"),
    "ivacaftor non-responsive in cf patients": ("无 ivacaftor 适用变异（默认结果）",
                                                "no variant that ivacaftor is used for (default result)"),
    "ivacaftor responsive in cf patients": ("有 ivacaftor 适用变异", "a variant that ivacaftor is used for"),
    "normal": ("正常", "normal"), "deficient": ("缺乏", "deficient"),
    "variable": ("可能正常也可能偏低（要靠酶活性检测确定）",
                 "may be normal or may be reduced (only an enzyme activity test can tell)"),
    "deficient with cnsha": ("缺乏，并伴慢性非球形红细胞溶血性贫血",
                             "deficient, with chronic non-spherocytic haemolytic anaemia"),
}  # fmt: skip
SIG_TEXT = {"P": ("致病", "pathogenic"), "LP": ("可能致病", "likely pathogenic"),
            "P/LP": ("致病或可能致病", "pathogenic or likely pathogenic")}  # fmt: skip
SIG_DEFAULT = ("致病", "pathogenic")
MOI_TEXT = {"AR": ("隐性遗传", "recessive"), "AD": ("显性遗传", "dominant"), "SD": ("半显性", "semidominant"),
            "XL": ("X 连锁", "X-linked"), "MT": ("线粒体遗传", "mitochondrial")}  # fmt: skip
GENERIC_CONDITIONS = {"not provided", "not specified", "inborn genetic diseases", "see cases",
                      "hereditary disease", "none provided"}  # fmt: skip
CHROM_NAME = {"chrX": ("X 染色体", "the X chromosome"), "chrY": ("Y 染色体", "the Y chromosome"),
              "chrM": ("线粒体 DNA", "mitochondrial DNA")}  # fmt: skip

NOTICE = (
    ("这不是临床检测。结果来自研究级的测序数据和公开数据库，没有经过临床实验室的验证，"
    "不能作为诊断依据。任何可能影响医疗决定的结果，都要先在有资质的临床实验室复核，"
    "再与医生或遗传咨询师讨论；不要据此自行开始、停止或调整任何药物。"),
    ("This is not a clinical test. The results come from research-grade sequencing data and public databases, "
    "have not been validated by a clinical laboratory, and cannot be used for a diagnosis. Any result that could "
    "affect a medical decision must first be confirmed in an accredited clinical laboratory and then discussed "
    "with a doctor or genetic counsellor. Do not start, stop or change any medicine on your own because of it."),
)
MITO_REASON_PREFIX = "MT-RNR1 from the mitochondrial calls: "  # mito.REASON_PREFIX (a test keeps them equal)
MT_RNR1_REASONS = (  # (text found in the module's reason, plain wording); a test checks each still occurs in mito.py
    ("no mitochondrial DNA", ("这份数据里没有[[mito|线粒体 DNA]]", "these data hold no [[mito|mitochondrial DNA]]")),
    ("no chrM call at all", ("变异列表里没有任何[[mito|线粒体 DNA]] 的记录，看起来检测流程跳过了它",
                             ("the variant list has no record at all for [[mito|mitochondrial DNA]]; the analysis "
                             "pipeline seems to have skipped it"))),
    ("looks like an artefact", ("读段里看到了会增加耳聋风险的变异，但这条检出更像测序假象，本工具分不清真假",
                                ("the reads show a variant that raises the risk of deafness, but this call looks more "
                                "like a sequencing artefact, and this tool cannot tell whether it is real"))),
    ("no callable region on chrM", ("这份数据没有[[mito|线粒体 DNA]] 的[[callable|可评估区域]]信息，没看到变异不能当作没有",
                                    ("these data have no [[callable|callable regions]] for [[mito|mitochondrial DNA]], "
                                    "so not seeing a variant cannot be taken to mean there is none"))),
    ("could not be read", ("决定用药建议的关键位置不在[[callable|可评估区域]]内，读不到",
                           ("the key position that decides the prescribing advice is outside the "
                           "[[callable|callable regions]] and could not be read"))),
    ("allele list is not installed", ("用药分析工具的 MT-RNR1 位点表没有安装",
                                      "the drug-analysis tool's MT-RNR1 site list is not installed")),
)
ACT_TODO = ("带着这份报告咨询医生或遗传咨询师。采取任何措施之前，先请临床实验室用独立的方法复核这个变异。",
            ("Take this report to a doctor or genetic counsellor. Before taking any step, ask a clinical laboratory to "
            "confirm the variant with an independent method."))
LOOK_TODO = (("了解即可，不宜单凭它做医疗决定。如果你或家人有相关症状，或者有生育计划，"
             "可以带着它咨询医生或遗传咨询师。"),
             ("This is good to know, but not a basis for a medical decision on its own. If you or your family have "
             "related symptoms, or you are planning children, you can take it to a doctor or genetic counsellor."))
DRUG_TODO = (("以后需要用到这些药时，把这一部分给开药的医生看。不要自己开始、停止或调整任何药物；"
             "医生可能会先安排临床检测确认。"),
             ("If you ever need one of these medicines, show this part to the doctor who prescribes it. Do not start, "
             "stop or change any medicine on your own; the doctor may first arrange a clinical test to confirm it."))
NOT_RUN = ("这项分析还没有为这个样本运行，所以这里没有任何结果：这既不是“正常”，也不是“异常”。",
           ("This analysis has not been run for this sample yet, so there is no result here at all: this is neither "
           "\"normal\" nor \"abnormal\"."))


def _sentences(*parts: str) -> str:
    """Sentences in a row: run together in Chinese, a space between them in English."""
    return (" " if get_lang() == "en" else "").join(p for p in parts if p)


def _join(items: Any, zh: str = "、", en: str = ", ") -> str:
    """List items joined with the separator of the language (、 / ", " by default; ；/ "; " for clauses)."""
    return (en if get_lang() == "en" else zh).join(items)


def _and(items: Any) -> str:
    """A list in running text: 甲、乙、丙 / A, B and C."""
    items = list(items)
    if get_lang() != "en" or len(items) < 2:
        return "、".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def _sig(code: str | None) -> str:
    return T(*SIG_TEXT.get(code or "", SIG_DEFAULT))


def _moi(code: str) -> str:
    return T(*MOI_TEXT[code]) if code in MOI_TEXT else code


# --------------------------------------------------------------------------- curated text


@lru_cache(maxsize=4)
def _load(path: str, mtime: float) -> dict[str, Any]:
    return yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}


@lru_cache(maxsize=8)
def _load_localised(path: str, mtime: float, en_mtime: float | None, lang: str) -> dict[str, Any]:
    """The curated wording in one language: one cache entry per language and per version of both files."""
    return localise(Path(path), _load(path, mtime), lang)  # type: ignore[return-value]


def load_plain_language(path: Path = PANEL_PATH) -> dict[str, Any]:
    """The curated wording in the current language (re-read when either file changes): in English, the texts of
    panels/en/plain_language.yaml laid over the Chinese file."""
    en = english_path(path)
    return _load_localised(str(path), path.stat().st_mtime, en.stat().st_mtime if en.exists() else None, get_lang())


def glossary(path: Path = PANEL_PATH) -> dict[str, dict[str, str]]:
    return dict(load_plain_language(path).get("glossary") or {})


def drug_zh(name: str, drugs: dict[str, str]) -> str | None:
    """Chinese generic name; combinations are translated part by part, or not at all. In English there is no
    Chinese name to show: None, and the page shows the English name."""
    if get_lang() == "en":
        return None
    key = name.strip().lower()
    if key in drugs:
        return drugs[key]
    parts = [p.strip() for p in re.split(r"\s+/\s+|\s+and\s+", key) if p.strip()]
    if len(parts) > 1 and all(p in drugs for p in parts):
        return " / ".join(drugs[p] for p in parts)
    return None


def _traits_order() -> dict[str, tuple[int, int]]:
    """(category position, entry position) from panels/traits.yaml, for a stable order."""
    try:
        panel = _load(str(TRAITS_PANEL_PATH), TRAITS_PANEL_PATH.stat().st_mtime)
    except OSError:
        return {}
    cats = list((panel.get("categories") or {}).keys())
    out = {}
    for i, e in enumerate(panel.get("entries") or []):
        c = e.get("category")
        out[e.get("id")] = (cats.index(c) if c in cats else len(cats), i)
    return out


# --------------------------------------------------------------------------- small helpers


def _group(level: int) -> str:
    return "solid" if level >= 3 else "fairly" if level == 2 else "hint"


def _one_in(x: float) -> str:
    n = 1 / x
    digits = len(str(int(n))) - 2
    rounded = int(round(n, -digits)) if digits > 0 else round(n)
    return f"{rounded:,}"


def _af_text(x: float | None) -> str | None:
    if x is None or x <= 0:
        return None
    if x >= 0.01:
        return f"{x * 100:.1f}%"
    return T(f"1/{_one_in(x)}", f"1 in {_one_in(x)}")


FEW_OBSERVATIONS = 5  # at or below this many copies seen, a frequency is a count, not a rate


def _freq_sentence(f: dict[str, Any]) -> str:
    """The frequency in the closest population that has the allele. A frequency resting on a
    handful of observed copies is worded as that count ("seen twice among N people"): a "1 in
    45,000" computed from one or two copies reads as far more exact than it is."""
    for col, an_col, pop in (("af_wbbc", "an_wbbc", ("中国人群（WBBC）", "the Chinese population (WBBC)")),
                             ("af_gnomad_eas", "an_gnomad_eas", ("东亚人群（gnomAD）", "East Asian populations (gnomAD)")),
                             ("af_gnomad", "an_gnomad", ("全球人群（gnomAD）", "the worldwide population (gnomAD)"))):  # fmt: skip
        af, an = f.get(col), f.get(an_col)
        t = _af_text(af)
        if not t:
            continue
        copies = round(af * an) if an else None
        if copies is not None and copies <= FEW_OBSERVATIONS:
            seen = max(copies, 1)
            return T(f"它在{pop[0]}的约 {_round_people(an / 2)} 人中只见到过 {seen} 次："
                     "非常罕见，但次数太少，算不出可靠的[[frequency|人群频率]]。",
                     f"Among about {_round_people(an / 2)} people of {pop[1]} it was seen only "
                     f"{'once' if seen == 1 else 'twice' if seen == 2 else f'{seen} times'}: very rare, but too few times "
                     "to give a reliable [[frequency|population frequency]].")
        return T(f"它在{pop[0]}中的[[frequency|人群频率]]约为 {t}。",
                 f"Its [[frequency|population frequency]] in {pop[1]} is about {t}.")
    return T("人群频率数据库里没有它的记录（非常罕见，或尚未被收录）。",
             "The population frequency databases have no record of it (very rare, or not yet included).")


def _round_people(n: float) -> str:
    """4,480 -> "4,500"; 22,345 -> "22,000": two significant digits, enough for "among N people"."""
    digits = max(len(str(int(n))) - 2, 0)
    return f"{int(round(n, -digits)):,}"


def _with_allele_numbers(con, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Add how many chromosomes each frequency was measured on (`freq`), for `_freq_sentence`."""
    if not rows or not has_table(con, "freq"):
        return rows
    if not {"an_wbbc", "an_eas", "an"} <= {c[0] for c in con.execute("DESCRIBE freq").fetchall()}:
        return rows  # a lake built before the allele numbers were kept: frequencies read as rates
    con.execute("CREATE OR REPLACE TEMP TABLE _report_alleles (chrom VARCHAR, pos BIGINT, ref VARCHAR, alt VARCHAR)")
    con.executemany("INSERT INTO _report_alleles VALUES (?, ?, ?, ?)", [[r["chrom"], r["pos"], r["ref"], r["alt"]] for r in rows])
    numbers = {tuple(x[:4]): x[4:] for x in con.execute(
        "SELECT f.chrom, f.pos, f.ref, f.alt, f.an_wbbc, f.an_eas, f.an FROM freq f "
        "SEMI JOIN _report_alleles a USING (chrom, pos, ref, alt)").fetchall()}  # fmt: skip
    con.execute("DROP TABLE _report_alleles")
    for r in rows:
        an_wbbc, an_eas, an = numbers.get((r["chrom"], r["pos"], r["ref"], r["alt"]), (None, None, None))
        r.update(an_wbbc=an_wbbc, an_gnomad_eas=an_eas, an_gnomad=an)
    return rows


def _condition(raw: str | None, gene: str | None) -> tuple[str | None, list[str]]:
    """Most specific ClinVar condition name, and the full cleaned list."""
    names = [c.strip().replace("_", " ") for c in re.split(r"[|;]", raw or "") if c.strip()]
    keep = [c for c in names if c.lower() not in GENERIC_CONDITIONS]
    specific = [c for c in keep if not (gene and c.lower() == f"{gene.lower()}-related disorder")]
    best = (specific or keep or [None])[0]
    return best, keep


def _terms_in(obj: Any, out: list[str]) -> None:
    if isinstance(obj, str):
        for m in TERM_RE.finditer(obj):
            if m.group(1) not in out:
                out.append(m.group(1))
    elif isinstance(obj, dict):
        for v in obj.values():
            _terms_in(v, out)
    elif isinstance(obj, list):
        for v in obj:
            _terms_in(v, out)


def _module(con, table: str, source: str, sample: str, sources: dict[str, dict]) -> dict[str, Any]:
    n = 0
    if has_table(con, table):
        cols = [r[0] for r in con.execute(f'DESCRIBE "{table}"').fetchall()]
        if "sample" in cols:
            n = con.execute(f'SELECT count(*) FROM "{table}" WHERE sample = ?', [sample]).fetchone()[0]
    src = sources.get(source)
    return {"ran": bool(n) or src is not None, "n_rows": n, "version": (src or {}).get("version")}


def _sp(text: str) -> str:
    """Pad Latin text that sits between Chinese characters with spaces ("没有 X 染色体的")."""
    if not text:
        return text
    return (" " if text[0].isascii() else "") + text + (" " if text[-1].isascii() else "")


def _link(to: str, label: str) -> dict[str, str]:
    return {"to": to, "label": label}


# --------------------------------------------------------------------------- findings


# a lead whose possible second hit is a listed mild allele (reason second_hit_is_mild_allele)
MILD_SECOND_HIT = (
    ("那个变异在已知的轻型致病变异清单上（见临床发现页上它自己的那一条）：即使两者分别在两份拷贝上，"
     "通常也不是典型的发病基因型，影响往往较轻。"),
    ("That variant is on the list of known mild pathogenic variants (see its own entry on the Clinical findings "
     "page): even with the two on different copies, this is usually not the typical disease genotype, and the "
     "effect is often a mild one."),
)


def _mild_text(f: dict[str, Any], w: dict[str, Any], gene: str, level: int) -> dict[str, Any]:
    """Title, text, next step, level, caveats and the frequency-and-sources sentence of a finding that involves a
    listed mild allele (docstring, "mild alleles"): `w` is `mild.row_wording` of the row. The sentences about what
    the allele is and what the genotype means are the list's own (panels/mild_alleles.yaml)."""
    name, case, pattern = w["name"], w["case"], f.get("pattern")
    if case == "one_copy":
        title = T(f"{gene} 基因：带一份轻型致病变异 {name}", f"{gene}: one copy of the mild pathogenic variant {name}")
    elif case == "two_copies":
        title = T(f"{gene} 基因：两份拷贝都带有轻型致病变异 {name}",
                  f"{gene}: both copies carry the mild pathogenic variant {name}")
    elif case == "with_mild":
        title = T(f"{gene} 基因：两个不同的轻型致病变异", f"{gene}: two different mild pathogenic variants")
    elif pattern == "two_variants_in_cis":
        title = T(f"{gene} 基因：携带者（轻型变异 {name} 和另一个致病变异在同一份拷贝上）",
                  f"{gene}: carrier (the mild variant {name} and another pathogenic variant on the same copy)")
    elif pattern == "two_variants_in_trans":
        title = T(f"{gene} 基因：轻型变异 {name} 和另一个致病变异，分别在两份拷贝上",
                  f"{gene}: the mild variant {name} and another pathogenic variant, one on each copy")
    else:
        title = T(f"{gene} 基因：轻型变异 {name} 和另一个致病变异，是否在同一份拷贝上未知",
                  f"{gene}: the mild variant {name} and another pathogenic variant; whether they are on the same "
                  "copy is unknown")
    what, todo = _sentences(w["what"], w["meaning"]), w["todo"]
    if case in ("with_another", "with_mild"):
        level = min(level, 2)
        how = (T("依据原始测序读段", "read from the raw sequencing reads") if f.get("phase_source") == "reads"
               else T("它们是同一段重复的两种版本", "they are two versions of the same repeat")
               if f.get("phase_source") == "same_repeat"
               else T("依据变异列表自带的相位", "from the phase that the variant list (VCF) itself carries"))
        if pattern == "two_variants_in_trans":
            what = _sentences(what, T(f"这份数据显示两个变异分别在两份拷贝上（{how}）。",
                                      f"These data show the two variants on different copies ({how})."))
        elif pattern == "two_variants_in_cis":
            what = _sentences(what, T(f"这份数据显示两个变异在同一份拷贝上（{how}），所以你只是[[carrier|携带者]]。",
                                      f"These data show the two variants on the same copy ({how}), so you are only "
                                      "a [[carrier|carrier]]."))
        else:
            what = _sentences(what, T("这份数据分不清两个变异是否在同一份拷贝上（[[phase|相位]]未知）。",
                                      "These data cannot tell whether the two variants are on the same copy (the "
                                      "[[phase|phase]] is unknown)."))
            if f.get("phase_hint"):
                where = (T("分别在两份拷贝上", "one on each copy") if f["phase_hint"] == "trans"
                         else T("在同一份拷贝上", "on the same copy"))
                what = _sentences(what, T(f"原始测序读段提示它们{where}，但读段在这种情况下判断错的比例有百分之几，只能当作线索。",
                                          f"The raw sequencing reads suggest that they are {where}, but in such "
                                          "cases the reads are wrong a few per cent of the time, so this is a hint "
                                          "only."))
            todo = _sentences(todo, T("检测父母，或用能读出相位的测序方法，可以分清两个变异是否在同一份拷贝上。",
                                      "Testing the parents, or a sequencing method that can read the phase, can "
                                      "tell whether the two variants are on the same copy."))
    elif case == "two_copies" and (f.get("n_plp_in_gene") or 0) >= 2:
        what = _sentences(what, T("这个基因里还有另一个被报告为致病的变异，见临床发现页。",
                                  "There is also another variant in this gene that is reported as pathogenic; see "
                                  "the clinical findings page."))
    caveats = []
    if w["in_repeat"]:
        level = min(level, 2)
        caveats.append(w["caveat"])
    read = {"full_text": T("全文", "full text"), "abstract": T("摘要", "abstract")}
    sources = _join(T(f"PMID {x['pmid']}（{read[x['read']]}）", f"PMID {x['pmid']} ({read[x['read']]})")
                    for x in w["sources"])  # fmt: skip
    tail = T(f"{name}：{w['frequency']}它的含义依据的文献：{sources}。",
             f"{name}: {w['frequency']} What it means rests on: {sources}.")
    return {"title": title, "what": what, "todo": todo, "level": level, "caveats": caveats, "tail": tail}


def _tract_genotype_text(f: dict[str, Any], gk: str) -> str:
    """How the genotype of a listed 5T row is known, by where its allele was read (`findings.mild_evidence`;
    docstring, "mild alleles"); other rows keep `gk`."""
    how, n, m = f.get("mild_evidence"), f.get("tract_allele_fragments"), f.get("tract_fragments")
    if how == "reads":
        return T(f"这个变异是从原始测序读段里直接数出来的（这段重复上 {m} 个片段里有 {n} 个带它），变异列表（VCF）里没有它的记录",
                 f"This variant was counted directly in the raw sequencing reads ({n} of {m} fragments over the repeat "
                 "carry it); the variant list (VCF) holds no record of it")
    if how == "vcf+reads":
        return T(f"{gk}；从原始测序读段直接数这段重复，结果相同（{m} 个片段里有 {n} 个带它），但那是同一批读段的第二种读法，不是独立的第二次检测",
                 f"{gk}; counting the repeat directly in the raw sequencing reads gives the same result ({n} of {m} "
                 "fragments carry it), but that is a second reading of the same reads, not a second, independent test")
    if how == "vcf":
        return T(f"{gk}；这段重复没有另外从原始测序读段直接数过", f"{gk}; the repeat was not also counted directly in the raw sequencing reads")
    return gk


# Why one copy is not read as carrier status only (`findings.moi_guard`; rule in the docstring of screen.py).
GUARD_WHY = {
    "haploinsufficient": ("ClinGen 的评估认为，这个基因只剩一份正常拷贝就可能不够",
                          "ClinGen's assessment is that one working copy of this gene can be too little"),
    "dominant_lof_records": ("这是一个让基因失去功能的变异，而 ClinVar 里这个基因另有同类的变异只记在显性遗传的病名下",
                             ("this variant makes the gene lose its function, and ClinVar holds another variant of "
                              "that kind in this gene under a dominant disease only")),
    "dominant_other_records": ("ClinVar 里这个基因另有同类的变异（不让基因失去功能的那一类）只记在显性遗传的病名下",
                               ("ClinVar holds another variant of the same kind in this gene (the kind that does not "
                                "make the gene lose its function) under a dominant disease only")),
}

# How a mode that an expert panel states is said (`findings.moi_source` expert_panel), after "这种病是" / "which is".
PANEL_MODE = {"AR": ("[[recessive|隐性遗传]]", "inherited [[recessive|recessively]]"),
              "AD": ("[[dominant|显性遗传]]", "inherited [[dominant|dominantly]]"),
              "XL": ("按 X 连锁方式遗传", "X-linked"),
              "SD": ("[[semidominant|半显性]]遗传", "inherited [[semidominant|semidominantly]]")}  # fmt: skip


def _panel_said(f: dict[str, Any]) -> str:
    """"ClinGen's expert panel (P) classified this variant for D": the statement a finding's mode rests on, with
    the panel and disease names quoted in English as ERepo gives them."""
    panel, disease = f.get("panel") or "", f.get("panel_disease") or T("所述疾病", "the disease it names")
    return T(f"ClinGen 的专家组（{panel}）是针对 {disease} 评定这个变异的",
             f"ClinGen's expert panel ({panel}) classified this variant for {disease}")


def _panel_sentence(f: dict[str, Any]) -> str:
    """Where the mode of a finding comes from when an expert panel states it (docstring, "health"); "" otherwise.
    `_gene_modes`: the gene's curated modes (`gene_moi`), added by `_findings_part`, to say that the gene has
    others."""
    mode = f.get("moi")
    if f.get("moi_source") != "expert_panel" or not f.get("panel") or mode not in PANEL_MODE:
        return ""
    how_zh, how_en = PANEL_MODE[mode]
    others = sorted(set(f.get("_gene_modes") or []) - {mode} - ({"SD"} if mode == "AD" else set())
                    - ({"AD"} if mode == "SD" else set()))  # fmt: skip
    said = _panel_said(f)
    if not others:
        return T(f"{said}，这种病是{how_zh}的。", f"{said}, which is {how_en}.")
    modes = _and(_moi(m) for m in others)
    if mode == "AR" and f.get("pattern") in ("carrier", "two_variants_in_cis"):
        tail = T("所以一份只按[[carrier|携带者]]状态来读", "so one copy is read as [[carrier|carrier]] status")
    elif mode == "AR":
        tail = T("所以这里按隐性遗传病的规则来读", "so it is read here by the rules of a recessive disease")
    else:
        tail = T("所以这里按这种遗传方式来读", "so it is read here by that mode of inheritance")
    return T(f"这个基因还有按其他方式遗传的病（{modes}），但 {said}，这种病是{how_zh}的，{tail}。",
             f"This gene also has diseases inherited in other ways ({modes}), but {said}, which is {how_en}, {tail}.")


def _not_enough_yet(f: dict[str, Any], stars: int, reasons: list[str], kind: str) -> str:
    """Why a dominant or X-linked finding stays at the lower level: the sentence added to its item, or ""."""
    why = []
    if f.get("low_penetrance"):
        why.append(T("ClinVar 标注它为低外显，多数携带者不会发病",
                     "ClinVar marks it as low penetrance, and most carriers do not develop the disease"))
    if stars < 2:
        why.append(T("这个分类只来自一个提交者", "this classification comes from a single submitter"))
    if any(r.startswith("population frequency") and kind in r for r in reasons):
        why.append(T("它在人群中的频率对一种高外显的显性遗传病来说偏高",
                     "its frequency in the population is high for a highly penetrant dominant disease")
                   if kind == "dominant" else
                   T("它在人群中的频率对一种带有者人人发病的 X 连锁遗传病来说偏高",
                     "its frequency in the population is high for an X-linked disease that affects everyone who "
                     "carries it"))
    if not why:
        return ""
    why_text = _join(why, "；", "; ")
    return T(f"目前的证据还不足以下结论：{why_text}。", f" The evidence so far is not enough for a conclusion: {why_text}.")


def _splice_note(f: dict[str, Any]) -> str:
    """The sentences for a pathogenic record whose consequence leaves the protein as it is (screen.py, rule "splice
    note"): what the splice prediction made on this machine shows, or that none was made. "" for any other row."""
    reason = next((r for r in f.get("reasons") or [] if r.startswith("protein unchanged")), None)
    if reason is None:
        return ""
    score = f.get("splice_score")
    scored = isinstance(score, (int, float))
    first = T("这个变异本身不改变蛋白质的氨基酸，所以单看它的后果，看不出它为什么会被判为致病。",
              "This variant itself leaves the protein's amino acids as they are, so its consequence alone does not show "
              "why it is classified as pathogenic.")
    basis = T("ClinVar 的提交者依据什么做出判定，这份数据里没有。",
              "What ClinVar's submitters based the classification on is not in these data.")
    if scored and reason.startswith("protein unchanged, splice prediction"):
        change = T(*SPLICE_CHANGE.get(f.get("splice_change") or "", ("可能改变剪接", "it may change splicing")))
        mid = T(f"在本机运行的[[splicing|剪接]]预测（[[spliceai|SpliceAI]]）认为它{change}（打分 {score:.2f}，满分 1；"
                "0.2 以上算有预测影响），这是一种可能的解释。这只是预测，不是实验结果。",
                f"The [[splicing|splicing]] prediction run on this machine ([[spliceai|SpliceAI]]) says that {change} "
                f"(score {score:.2f} out of 1; an effect is predicted from 0.2 up), which is one possible explanation. "
                "It is a prediction only, not a laboratory result.")
    elif scored and reason.startswith("protein unchanged, no predicted splice effect"):
        mid = T(f"在本机运行的[[splicing|剪接]]预测（[[spliceai|SpliceAI]]）没有显示它影响剪接（打分 {score:.2f}，"
                "0.2 以上才算有预测影响），但分数低不等于剪接正常。",
                f"The [[splicing|splicing]] prediction run on this machine ([[spliceai|SpliceAI]]) shows no effect on "
                f"splicing (score {score:.2f}; an effect is predicted only from 0.2 up), but a low score does not mean "
                "that splicing is normal.")
    else:
        mid = T("这份数据没有对它做[[splicing|剪接]]预测。",
                "No [[splicing|splicing]] prediction was made for it in these data.")
    return _sentences(first, mid, basis)


def _finding_item(f: dict[str, Any], n_in_gene: int) -> dict[str, Any]:
    gene_id = f.get("gene") or keep("未注明基因")  # the item's id, the same in both languages
    gene = f.get("gene") or T("未注明基因", "Gene not given")
    tier, pattern = f["tier"], f.get("pattern")
    cond, conds = _condition(f.get("conditions"), f.get("gene"))
    c_of = T(f"与 {cond} 相关的", f" linked to {cond}") if cond else ""
    c_it = T(cond or "相关疾病", cond or "the related disease")
    c_It = T(cond or "相关疾病", cond or "The related disease")  # the same, to begin an English sentence
    sig = _sig(f.get("sig"))
    stars = int(f.get("stars") or 0)
    trusted = f.get("trusted_call") is not False
    zyg = f.get("zygosity")
    copies_pair = {"het": ("一份", "one copy"), "hom": ("两份", "two copies"),
                   "hemi": ("一份（该区域只有一份拷贝）", "one copy (this region has only one copy)")}.get(zyg)  # fmt: skip
    copies = T(*copies_pair) if copies_pair else ""
    carry = T(f"你携带{copies}", f"You carry {copies} of a variant" if copies else "You carry a variant")
    moi = [m for m in (f.get("moi") or "").split(",") if m]
    reasons = f.get("reasons") or []

    level = min(3 if trusted else 0, 3 if stars >= 2 else 2 if stars == 1 else 1)
    if tier == "look":
        level = min(level, 2)
    todo = T(*ACT_TODO) if tier == "act" else T(*LOOK_TODO)
    caveats: list[str] = []
    not_sure = T("这不等于一定已经患病或会发病：是否发病、轻重如何，需要医生结合症状和检查判断。",
                 "This does not necessarily mean that you already have the disease or will develop it: whether it "
                 "develops, and how severe it is, is for a doctor to judge from symptoms and tests.")
    for_children = T(f"它和生育有关：如果伴侣也携带 {gene} 基因的致病变异，每个孩子有 1/4 的概率患病。",
                     f"It matters for children: if your partner also carries a disease-causing variant in {gene}, "
                     "each child has a 1 in 4 chance of being affected.")
    partner_todo = T(f"如有生育计划，可以告诉医生或遗传咨询师，考虑让伴侣做 {gene} 基因的携带者检测。"
                     "这个结果本身也需要先在临床实验室确认。",
                     f"If you are planning children, you can tell a doctor or genetic counsellor and consider a carrier "
                     f"test of {gene} for your partner. This result itself also needs to be confirmed in a clinical "
                     "laboratory first.")

    if pattern in ("over_alpha0_deletion", "over_alpha_plus_deletion"):
        # one copy of the variant opposite a deletion the reads show: the wording follows both chromosomes
        deletion = next((m.group(1) for r in reasons if (m := re.search(r"lacks this stretch \((\S+),", r))),
                        T("一个缺失", "a deletion"))
        level = min(level, 2)  # it rests on a deletion inferred from the reads
        seen = T(f"变异列表把这个变异写成了“两份”，其实只有一份：另一条染色体上这一段整个缺失了（{deletion}，"
                 "见“携带者状态”里的 α-地中海贫血一项），读段里只剩下带变异的那一条，所以看起来像两份。",
                 f"The variant list (VCF) wrote this variant as \"two copies\", but there is only one: on the other "
                 f"chromosome this whole stretch is deleted ({deletion}; see the α-thalassaemia entry under \"Carrier "
                 "status\"), so the reads show only the chromosome that carries the variant, and it looks like two "
                 "copies.")
        caveats.append(T("“只有一份”依据的是从原始测序读段推断出的缺失，不是临床检测；缺失和点突变都需要由临床实验室确认。",
                         "\"Only one copy\" rests on a deletion inferred from the raw sequencing reads, not on a clinical "
                         "test; both the deletion and the point mutation need to be confirmed by a clinical laboratory."))
        if pattern == "over_alpha0_deletion":
            title = T(f"{gene} 基因：一条染色体带{sig}变异，另一条染色体上两个 α 基因都缺失",
                      f"{gene}: a {sig} variant on one chromosome, both α genes deleted on the other")
            what = T(f"{seen}两者合起来，四个 α 珠蛋白基因里有三个不能正常工作，这是血红蛋白 H 病（非缺失型）的基因型。"
                     "血红蛋白 H 病的轻重差别很大：多数人平时没有明显不适、不需要治疗，有的人成年后或体检时才被发现，"
                     "感染或用了某些氧化性药物时可能出现急性溶血；带点突变的这一型可能更重一些，其中一部分人需要输血"
                     "（GeneReviews“Alpha-Thalassemia”，PMID 20301608）。这不等于一定已经患病或会发病：需要医生结合"
                     "血常规和血红蛋白分析判断。",
                     f"{seen} Together, three of the four α-globin genes do not work normally: this is the genotype of "
                     "haemoglobin H disease (non-deletional type). Haemoglobin H disease varies widely in severity: most "
                     "people have no obvious symptoms in daily life and need no treatment, some are found only as adults "
                     "or at a health check, and an infection or certain oxidising medicines can bring on acute "
                     "haemolysis; the type with a point mutation may be somewhat more severe, and some of these people "
                     "need blood transfusions (GeneReviews \"Alpha-Thalassemia\", PMID 20301608). This does not "
                     "necessarily mean that you already have the disease or will develop it: a doctor needs to judge "
                     "it together with a blood count and haemoglobin analysis.")
            todo = T("带着这份报告咨询血液科医生或遗传咨询师：先查血常规和血红蛋白分析，再由临床实验室同时确认缺失和点突变。"
                     "有生育计划时，伴侣也需要做 α-地中海贫血的基因检测。",
                     "Take this report to a haematologist or genetic counsellor: first a blood count and haemoglobin "
                     "analysis, then a clinical laboratory confirms both the deletion and the point mutation. If you are "
                     "planning children, your partner also needs a genetic test for α-thalassaemia.")
        else:
            self_mild = T(*HBA_SELF_MILD)
            title = T(f"{gene} 基因：一条染色体带{sig}变异，另一条染色体少一个 α 基因",
                      f"{gene}: a {sig} variant on one chromosome, one α gene missing on the other")
            what = T(f"{seen}两者合起来，四个 α 珠蛋白基因里有两个受影响，分别在两条染色体上。{self_mild}"
                     "它主要和生育有关：每个孩子会得到其中一条染色体；如果伴侣带有“一条染色体上两个 α 基因都缺失”的类型"
                     "（例如 --SEA），孩子有可能患血红蛋白 H 病。",
                     f"{seen} Together, two of the four α-globin genes are affected, one on each chromosome. {self_mild} "
                     "It matters mainly for children: each child receives one of these two chromosomes; if your partner "
                     "carries a type with \"both α genes deleted on one chromosome\" (such as --SEA), a child could have "
                     "haemoglobin H disease.")
            todo = T("有生育计划时，把这一条和 α-地中海贫血的结果一起告诉医生或遗传咨询师，伴侣可以做 α-地中海贫血的基因检测。"
                     "这个结果本身也需要先在临床实验室确认。",
                     "If you are planning children, tell a doctor or genetic counsellor about this together with the "
                     "α-thalassaemia result; your partner can have a genetic test for α-thalassaemia. This result itself "
                     "also needs to be confirmed in a clinical laboratory first.")
    elif pattern in ("two_variants_in_trans", "two_variants_in_cis"):
        # which copy each variant is on was read from the reads (or the VCF's phase): an inference, so 比较确定 at most
        level = min(level, 2)
        how = (T("这一点是从原始测序读段直接读出来的：有读段同时盖住这两个位置",
                 "this was read directly from the raw sequencing reads: some reads cover both positions at once")
               if f.get("phase_source") == "reads"
               else T("这一点来自变异列表里自带的[[phase|相位]]信息",
                      "this comes from the [[phase|phase]] information that the variant list (VCF) itself carries"))
        if pattern == "two_variants_in_trans":
            title = T(f"{gene} 基因：两个{sig}变异，分别在两份拷贝上", f"{gene}: two {sig} variants, one on each copy")
            what = T(f"你在 {gene} 基因中有两个被报告为[[pathogenic|{sig}]]的变异，而且它们分别在两份拷贝上（{how}）。"
                     f"{c_it}是[[recessive|隐性遗传]]的，两份拷贝各有一个致病变异，符合发病条件。"
                     f"{not_sure}",
                     f"You have two variants in {gene} reported as [[pathogenic|{sig}]], and they are one on each copy "
                     f"({how}). {c_It} is [[recessive|recessive]], and a disease-causing variant on each of the two "
                     f"copies fits the conditions for the disease. {not_sure}")
            todo = _sentences(T(*ACT_TODO), T("两个变异是否真的分处两份拷贝，也要由临床实验室确认（常用的办法是检测父母）。",
                                              "Whether the two variants really sit on different copies also needs to "
                                              "be confirmed by a clinical laboratory (the usual way is to test the "
                                              "parents)."))
        else:
            title = T(f"{gene} 基因：携带者（两个{sig}变异在同一份拷贝上）",
                      f"{gene}: carrier (two {sig} variants on the same copy)")
            what = T(f"你在 {gene} 基因中有两个被报告为[[pathogenic|{sig}]]的变异，它们在同一份拷贝上（{how}），"
                     f"另一份拷贝上没有发现致病变异。{c_it}是[[recessive|隐性遗传]]的，所以你是[[carrier|携带者]]，"
                     f"通常不影响你自己的健康。{for_children}",
                     f"You have two variants in {gene} reported as [[pathogenic|{sig}]], and they are on the same copy "
                     f"({how}); no disease-causing variant was found on the other copy. {c_It} is "
                     "[[recessive|recessive]], so you are a [[carrier|carrier]], which usually does not affect your own "
                     f"health. {for_children}")
            todo = partner_todo
    elif tier == "carrier":
        title = T(f"{gene} 基因：携带者", f"{gene}: carrier")
        what = T(f"你携带一份{c_of}[[pathogenic|{sig}]]变异。这种病是[[recessive|隐性遗传]]的，"
                 f"两份拷贝都有致病变异才会发病，所以它通常不影响你自己的健康。{for_children}",
                 f"You carry one copy of a [[pathogenic|{sig}]] variant{c_of}. This disease is [[recessive|recessive]]: "
                 "it develops only when both copies carry a disease-causing variant, so it usually does not affect your "
                 f"own health. {for_children}")
        todo = partner_todo
    elif pattern == "biallelic":
        how = {"hom": T("两份拷贝都带有同一个[[pathogenic|致病]]变异",
                        "both copies carry the same [[pathogenic|disease-causing]] variant"),
               "hemi": T("只有一份拷贝，而它带有[[pathogenic|致病]]变异",
                         "there is only one copy, and it carries a [[pathogenic|disease-causing]] variant")}.get(
            zyg, T("两份拷贝都受影响", "both copies are affected"))  # fmt: skip
        title = (T(f"{gene} 基因：两份拷贝都受影响", f"{gene}: both copies affected") if zyg != "hemi"
                 else T(f"{gene} 基因：唯一的一份拷贝受影响", f"{gene}: the only copy affected"))
        what = T(f"你在 {gene} 基因上{how}。{c_it}是[[recessive|隐性遗传]]的，这样的基因型符合发病条件。{not_sure}",
                 f"In {gene}, {how}. {c_It} is [[recessive|recessive]], and this genotype fits the conditions for "
                 f"the disease. {not_sure}")
        if tier == "look":
            todo = T(*ACT_TODO)
    elif pattern in ("x_linked_het", "x_linked_hom", "hemizygous"):
        # An X-linked condition (screen.py, rule "x-linked"): the words follow how many copies carry the variant.
        # GenCC records these conditions as plain "X-linked", so nothing here says whether a woman with one copy
        # is usually affected: the sentence leaves it open and says who can settle it.
        x_linked = T(f"{c_it}是 X 连锁遗传的：这个基因在 X 染色体上，女性有两份，男性只有一份。",
                     f"{c_It} is X-linked: the gene is on the X chromosome, of which women have two copies and men one.")
        if pattern == "x_linked_het":
            title = T(f"{gene} 基因（X 染色体）：两份拷贝中的一份带有{sig}变异",
                      f"{gene} (X chromosome): one of the two copies carries a {sig} variant")
            what = T(f"你携带一份 {gene} 基因中被报告为[[pathogenic|{sig}]]的变异。{x_linked}"
                     "带一份这类变异的女性受不受影响，因病而异：有的病女性通常只是[[carrier|携带者]]，没有症状或症状较轻；"
                     "有的病女性同样会发病。这份数据分不清是哪一种，需要专业人员确认。"
                     "它也和生育有关：每个孩子有 1/2 的可能得到带这个变异的那条 X 染色体，得到它的儿子没有第二份可以替补。",
                     f"You carry one copy of a variant in {gene} reported as [[pathogenic|{sig}]]. {x_linked} Whether a "
                     "woman with one copy of such a variant is affected differs between conditions: in some, women are "
                     "usually only [[carrier|carriers]], with no symptoms or mild ones; in others, women develop the "
                     "disease too. These data cannot tell which this is, and a specialist needs to confirm it. It also "
                     "matters for children: each child has a 1 in 2 chance of receiving the X chromosome that carries "
                     "this variant, and a son who receives it has no second copy to stand in.")
        elif pattern == "hemizygous":
            title = T(f"{gene} 基因（X 染色体）：唯一的一份拷贝带有{sig}变异",
                      f"{gene} (X chromosome): the only copy carries a {sig} variant")
            what = T(f"你在 {gene} 基因上只有一份拷贝，而它带有被报告为[[pathogenic|{sig}]]的变异。{x_linked}"
                     f"男性没有第二份可以替补，所以这样的基因型符合发病条件。{not_sure}",
                     f"You have only one copy of {gene}, and it carries a variant reported as [[pathogenic|{sig}]]. "
                     f"{x_linked} A man has no second copy to stand in, so this genotype fits the conditions for the "
                     f"disease. {not_sure}")
        else:
            title = T(f"{gene} 基因（X 染色体）：每一份拷贝都带有{sig}变异",
                      f"{gene} (X chromosome): every copy carries a {sig} variant")
            what = T(f"你在 {gene} 基因上没有读到不带这个变异的拷贝：被报告为[[pathogenic|{sig}]]的变异出现在每一份拷贝上。"
                     f"{x_linked}没有正常的拷贝可以替补，所以这样的基因型符合发病条件。{not_sure}",
                     f"No copy of {gene} without this variant was read: the variant reported as [[pathogenic|{sig}]] is "
                     f"on every copy. {x_linked} There is no normal copy to stand in, so this genotype fits the "
                     f"conditions for the disease. {not_sure}")
        if tier == "look":
            what += _not_enough_yet(f, stars, reasons, "X-linked")
    elif pattern == "dominant":
        title = T(f"{gene} 基因：一份{sig}变异（显性遗传）", f"{gene}: one copy of a {sig} variant (dominant)")
        what = T(f"你携带一份 {gene} 基因中被报告为[[pathogenic|{sig}]]的变异。{c_it}是[[dominant|显性遗传]]的，"
                 "一份就可能发病；但这类变异的[[penetrance|外显率]]通常不是 100%，是否发病、何时发病和轻重因人而异。",
                 f"You carry one copy of a variant in {gene} reported as [[pathogenic|{sig}]]. {c_It} is "
                 "[[dominant|dominant]]: one copy can be enough to cause it; but the [[penetrance|penetrance]] of such "
                 "variants is usually not 100%, and whether, when and how severely the disease develops differs from "
                 "person to person.")
        if tier == "look":
            what += _not_enough_yet(f, stars, reasons, "dominant")
    elif pattern == "dominant_or_recessive":
        modes = _and(_moi(m) for m in moi) or T("多种", "several")
        title = T(f"{gene} 基因：一份{sig}变异，含义取决于具体疾病",
                  f"{gene}: one copy of a {sig} variant; what it means depends on the disease")
        what = T(f"你携带一份 {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}）。"
                 f"这个基因相关的疾病有不同的遗传方式（{modes}）：如果这个变异对应的是[[recessive|隐性遗传]]的疾病，"
                 "你只是[[carrier|携带者]]，通常不受影响；如果对应的是一份就可能有影响的类型，可能有较轻的表现。"
                 "需要专业人员确认它对应的是哪一种。",
                 f"You carry one copy of a variant in {gene} reported as [[pathogenic|{sig}]] ({c_it}). The diseases "
                 f"linked to this gene are inherited in different ways ({modes}): if this variant belongs to a "
                 "[[recessive|recessive]] disease, you are only a [[carrier|carrier]] and usually not affected; if it "
                 "belongs to a type where one copy can have an effect, there may be milder signs. A specialist needs "
                 "to confirm which one it belongs to.")
    elif pattern == "semidominant":
        title = T(f"{gene} 基因：一份{sig}变异（半显性）", f"{gene}: one copy of a {sig} variant (semidominant)")
        what = T(f"你携带一份 {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}）。这个基因是[[semidominant|半显性]]的："
                 "一份可能表现为较轻的形式，两份才是完整的形式。",
                 f"You carry one copy of a variant in {gene} reported as [[pathogenic|{sig}]] ({c_it}). This gene is "
                 "[[semidominant|semidominant]]: one copy may show as a milder form, and only two copies give the full "
                 "form.")
    elif pattern == "two_variants_phase_unknown":
        title = T(f"{gene} 基因：两个{sig}变异，是否在同一份拷贝上未知",
                  f"{gene}: two {sig} variants; whether they are on the same copy is unknown")
        what = T(f"你在 {gene} 基因中有 {n_in_gene} 个被报告为[[pathogenic|{sig}]]的变异。{c_it}是[[recessive|隐性遗传]]的："
                 "如果这些变异分别在两份拷贝上，就符合发病条件；如果在同一份拷贝上，你只是[[carrier|携带者]]。"
                 "这份数据分不清是哪一种（[[phase|相位]]未知）。",
                 f"You have {plural(n_in_gene, 'variant', 'variants')} in {gene} reported as [[pathogenic|{sig}]]. "
                 f"{c_It} is [[recessive|recessive]]: if these variants are on different copies, the genotype fits the "
                 "conditions for the disease; if they are on the same copy, you are only a [[carrier|carrier]]. "
                 "These data cannot tell which (the [[phase|phase]] is unknown).")
        if f.get("phase_hint"):
            # the reads phase this pair, but it is of a kind they get wrong too often to rely on (phasing.py)
            where = (T("分别在两份拷贝上", "one on each copy") if f["phase_hint"] == "trans"
                     else T("在同一份拷贝上", "on the same copy"))
            what += T(f"原始测序读段提示它们{where}，但这一对变异里有插入或缺失，或者相距较远，"
                      "读段在这种情况下判断错的比例有百分之几，所以这里只把它当作线索，不当作结论。",
                      f" The raw sequencing reads suggest that they are {where}, but this pair includes an insertion "
                      "or deletion, or the two lie far apart, and in such cases the reads are wrong a few per cent of "
                      "the time, so it is taken here only as a hint, not as a conclusion.")
        todo = T("咨询医生或遗传咨询师。检测父母，或用能读出相位的测序方法，可以分清这两种情况。",
                 "Consult a doctor or genetic counsellor. Testing the parents, or a sequencing method that can read "
                 "the phase, can tell the two cases apart.")
    elif tier == "act" and f.get("acmg_rule_met"):
        title = T(f"{gene} 基因：符合 ACMG 主动报告条件的{sig}变异",
                  f"{gene}: a {sig} variant that meets the ACMG reporting rule")
        what = T(f"{carry} {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}），"
                 "符合[[acmg_sf|ACMG 主动报告基因]]对这个基因的报告条件。",
                 f"{carry} in {gene} reported as [[pathogenic|{sig}]] ({c_it}); it meets the reporting rule that the "
                 "[[acmg_sf|ACMG secondary-findings genes]] list sets for this gene.")
    else:
        title = T(f"{gene} 基因：一份{sig}变异，遗传方式未知", f"{gene}: one copy of a {sig} variant, inheritance unknown")
        what = T(f"{carry} {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}）。"
                 "这个基因没有经过整理的遗传方式，所以无法判断它对你意味着什么。",
                 f"{carry} in {gene} reported as [[pathogenic|{sig}]] ({c_it}). This gene has no curated mode of "
                 "inheritance, so it cannot be told what it means for you.")
    if f.get("in_acmg_sf") and tier == "act":
        what += T(f" {gene} 在[[acmg_sf|ACMG 主动报告基因]]名单上，意味着有明确的预防或监测手段。",
                  f" {gene} is on the list of [[acmg_sf|ACMG secondary-findings genes]], which means there are clear "
                  "ways to prevent the disease or watch for it.")
    what = _sentences(what, _panel_sentence(f))
    if pattern not in ("two_variants_phase_unknown", "two_variants_in_trans", "two_variants_in_cis"):
        what = _sentences(what, _splice_note(f))  # an item about one variant; a pair's item speaks of two
    if f.get("moi_guard") in GUARD_WHY and tier in ("act", "look") and f.get("panel"):
        # the panel states a recessive disease for this variant, and the gene's own score, or the gene's other
        # loss-of-function variants, set one copy aside
        why_zh, why_en = GUARD_WHY[f["moi_guard"]]
        said, (how_zh, how_en) = _panel_said(f), PANEL_MODE["AR"]
        caveats.append(T(f"{said}，这种病是{how_zh}的。但{why_zh}，所以这里没有把它读成“只是携带者”。",
                         f"{said}, which is {how_en}. But {why_en}, so it is not read here as carrier status only."))
    elif f.get("moi_guard") in GUARD_WHY and tier in ("act", "look"):
        why_zh, why_en = GUARD_WHY[f["moi_guard"]]
        caveats.append(T(f"ClinVar 的这条记录只写了隐性遗传的病。但{why_zh}，所以这里没有把它读成“只是携带者”。",
                         f"This ClinVar record names a recessive disease only. But {why_en}, so it is not read here "
                         "as carrier status only."))
    elif f.get("moi_source") == "gene" and tier in ("act", "look"):
        caveats.append(T("这个基因的遗传方式是按基因的全部记录判断的，没能确认这个变异对应的具体疾病。",
                         "The mode of inheritance of this gene was judged from all of the gene's records; which specific "
                         "disease this variant belongs to could not be confirmed."))

    # a listed mild allele, or the other variant of its gene: worded from the list, never by the sentences above
    listed = None
    if f.get("mild_allele") or f.get("mild_partner"):
        from . import mild

        listed = f.get("_mild") or mild.row_wording(f)
    if listed is not None:
        text = _mild_text(f, listed, gene, level)
        title, what, todo, level, caveats = text["title"], text["what"], text["todo"], text["level"], text["caveats"]

    gk = (T("这个变异是直接测到的，检测质量达标", "This variant was measured directly, and its call quality meets the standard")
          if trusted else T("这个变异的检测质量不足，需要复核", "The call quality of this variant is not sufficient and "
                                                               "needs to be confirmed"))
    gk = _tract_genotype_text(f, gk) if listed is not None and f.get("mild_allele") else gk
    if stars >= 3:
        ev = T(f"[[clinvar|ClinVar]] 中由专家组审核认定它{sig}（{stars} [[stars|星]]）",
               f"in [[clinvar|ClinVar]], an expert panel reviewed it and found it {sig} ({stars} [[stars|stars]])")
    elif stars == 2:
        ev = T(f"[[clinvar|ClinVar]] 中多个来源一致认为它{sig}（2 [[stars|星]]）",
               f"in [[clinvar|ClinVar]], several sources agree that it is {sig} (2 [[stars|stars]])")
    elif stars == 1:
        ev = T("[[clinvar|ClinVar]] 中只有一个来源给出这个分类（1 [[stars|星]]）",
               "in [[clinvar|ClinVar]], only one source gives this classification (1 [[stars|star]])")
    else:
        ev = T("[[clinvar|ClinVar]] 中这个分类没有说明依据（0 [[stars|星]]）",
               "in [[clinvar|ClinVar]], this classification gives no supporting evidence (0 [[stars|stars]])")
    variant = f"{f['chrom']}:{f['pos']} {f['ref']}>{f['alt']}"
    q = f"/variant?chrom={f['chrom']}&pos={f['pos']}&ref={f['ref']}&alt={f['alt']}"
    freq = _freq_sentence(f) if listed is None else text["tail"]
    if listed is not None:
        cond = listed["condition"]
    return {
        "id": (f"finding:{gene_id}:two" if pattern in ("two_variants_phase_unknown", "two_variants_in_trans",
                                                       "two_variants_in_cis") else f"finding:{gene_id}:{variant}"),
        "kind": "finding",
        "section": "carrier" if tier == "carrier" else "health",
        "tier": tier,
        "title": title,
        "what": what,
        "sure": T(f"{gk}；{ev}。{freq}", f"{gk}; {ev}. {freq}"),
        "confidence": _group(level),
        "todo": todo,
        "caveats": caveats,
        "sensitive": False,
        "facts": {
            "gene": f.get("gene"), "condition": cond, "conditions": conds, "copies": copies or None,
            "sig": f.get("sig"), "stars": stars, "rsid": f.get("rsid"), "variant": variant, "pattern": pattern,
            **({"mild_allele": listed["id"], "mild_case": listed["case"]} if listed is not None else {}),
        },
        "links": [_link(f"/findings#tier-{tier}", T("临床发现页", "Clinical findings page")),
                  *([_link(f"/gene/{f['gene']}", T(f"{f['gene']} 基因页", f"{f['gene']} gene page"))] if f.get("gene") else []),
                  _link(q, T("位点详情", "Site details"))],
    }  # fmt: skip


def _carrier_screen_line(con, sample: str, items: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    """One line about the gene-by-gene carrier screen (docstring, "carrier list"): no item, no count. A carrier
    item of this section in a gene the list does not hold is named, so "0" never reads as contradicting it."""
    from .carrier import stored
    from .carrier_plain import report_line

    got = stored(con, sample)
    if got is None:
        return {"status": "not_run", "command": f"uv run genomemo carrier run {sample}",
                "text": T("按 ACMG 推荐的基因清单逐个查携带者状态的这一步还没有运行：这不是结果。",
                          "The step that checks carrier status gene by gene on the list ACMG recommends has not been "
                          "run yet: this is not a result.")}  # fmt: skip
    genes = [str((i.get("facts") or {}).get("gene") or "") for i in items or []]
    return {"status": "ok", "text": report_line(got[0], genes),
            "link": _link("/findings#carrier", T("临床发现页的携带者筛查", "Carrier screening on the clinical findings page"))}


def _exons_part(con, sample: str, sex: str | None, sv_items: list[dict[str, Any]]) -> dict[str, Any] | None:
    """Exon-level copy number of the carrier genes (docstring, "exon copies"). None when the step never ran: the
    block is absent and the blind spots and next steps name it."""
    from .carrier import EXON_TABLE, PanelError, load_panel, sensitive_repeat_genes
    from .carrier_plain import exon_event_text, exon_limits

    if not has_table(con, EXON_TABLE) or not has_table(con, "sources") or not con.execute(
            "SELECT count(*) FROM sources WHERE name = ?", [f"{EXON_TABLE}_{sample}"]).fetchone()[0]:
        return None
    rows = _rows(con, f"SELECT * FROM {EXON_TABLE} WHERE sample = ?", [sample])
    try:
        panel = load_panel().by_symbol()
    except (OSError, PanelError):
        panel = {}
    hidden = sensitive_repeat_genes()  # FMR1: hidden as a whole row on the carrier page, so nothing of it here
    rows = [r for r in rows if r["gene"] not in hidden]
    shown_sv = [i["id"].split(":", 1)[1] for i in sv_items if str(i.get("id", "")).startswith("sv_lead:")]
    sv_rows = _rows(con, """SELECT sv_id, chrom, start_pos, end_pos, svtype FROM sv_leads
                            WHERE sample = $s AND sv_id IN (SELECT unnest($ids))""",
                    {"s": sample, "ids": shown_sv}) if shown_sv and has_table(con, "sv_leads") else []  # fmt: skip
    items, pointers, info = [], [], []
    for r in rows:
        if r["status"] == "no_call":
            continue
        gene = r["gene"]
        g = panel.get(gene)
        cond = g.condition_zh if g else gene
        xl = bool(g and g.inheritance == "XL")
        for e in r.get("segments") or []:
            text = exon_event_text(e, gene)
            if not (e["kind"] == "deletion" and e["level"] == "confident"):
                info.append(text)
                continue
            same = next((x for x in sv_rows if x["svtype"] == "DEL" and x["chrom"] == r["chrom"]
                         and x["start_pos"] <= e["end_pos"] and x["end_pos"] >= e["start_pos"]), None)  # fmt: skip
            if same is not None:
                pointers.append({"id": f"exons:{gene}:{e['first_rank']}-{e['last_rank']}", "to": f"sv_lead:{same['sv_id']}",
                                 "text": T(f"测序深度也看到了“罕见变异线索”里那一处 {gene} 的缺失（{text}）：是同一处变化，那里已经写了，这里不重复。",
                                           f"The read depth also shows the {gene} deletion listed under the rare-variant "
                                           f"leads ({text}): it is the same change, described there and not repeated "
                                           "here.")})  # fmt: skip
                continue
            no_copy = e["copies"] == 0
            if no_copy:
                mean = T("如果是真的，这可能影响你本人，而不只关系到孩子：请尽快把这一条给医生或遗传咨询师看。",
                         "If it is real, it may affect you yourself and not only your children: show this item to a "
                         "doctor or genetic counsellor soon.")  # fmt: skip
            elif xl and sex == "female":
                mean = T(f"如果是真的，这就是{cond}携带者的样子：{cond}是 X 连锁遗传的，你的每个儿子有一半的可能受影响，每个女儿有一半的可能成为携带者。",
                         f"If it is real, this is how a carrier looks ({cond}): the condition is X-linked, so each of "
                         "your sons has a one-in-two chance of being affected and each daughter a one-in-two chance of "
                         "being a carrier.")  # fmt: skip
            else:
                mean = T(f"如果是真的，这就是{cond}携带者的样子：通常不影响本人，关系的是孩子（伴侣的同一个基因也带有致病变异时）。",
                         f"If it is real, this is how a carrier looks ({cond}): usually no effect on yourself; it "
                         "matters for children when your partner also carries a pathogenic variant in the same gene.")  # fmt: skip
            items.append({
                "id": f"exons:{gene}:{e['first_rank']}-{e['last_rank']}", "kind": "exon_cnv", "section": "carrier",
                "tier": "look" if no_copy else "carrier",
                "title": T(f"{gene}（{cond}）：测序深度显示{text}，需要确认",
                           f"{gene} ({cond}): the read depth suggests that {text}; to be confirmed"),
                "what": mean,
                "sure": T("只算[[confidence_hint|线索]]：拷贝数是从测序深度（读段的多少）推断的，这一处没有经过任何独立的检测；"
                          "缺了这几个外显子是否让基因失去作用，也没有核实。",
                          "Counts only as [[confidence_hint|a hint]]: the copy number is inferred from read depth (how "
                          "many reads there are), and this change has had no independent test; whether losing these "
                          "exons stops the gene working has not been checked either."),
                "confidence": "hint",
                "todo": T("请临床实验室用 MLPA 或 qPCR 确认这一处缺失；有生育计划时，把结果告诉医生或遗传咨询师。",
                          "Ask a clinical laboratory to confirm this deletion by MLPA or qPCR; if you plan to have "
                          "children, tell a doctor or genetic counsellor the result."),
                "caveats": [exon_limits()], "sensitive": False,
                "facts": {"gene": gene, "first_rank": e["first_rank"], "last_rank": e["last_rank"],
                          "copies": e["copies"], "expected": e["expected"], "condition": cond},
                "links": [_link("/findings#carrier", T("临床发现页的携带者筛查", "Carrier screening on the clinical findings page"))],
            })  # fmt: skip
    read = [r for r in rows if r["status"] != "no_call"]
    n_ex, m_ex = sum(r.get("n_read") or 0 for r in read), sum(r.get("n_exons") or 0 for r in read)
    line = T(f"携带者筛查清单上 {len(read)} 个基因的整段外显子缺失和重复，已经从测序深度读过（{n_ex}/{m_ex} 个编码外显子）",
             f"Deletions and duplications of whole exons in {plural(len(read), 'gene', 'genes')} of the carrier "
             f"screening list were read from the read depth ({n_ex} of {m_ex} coding exons)")  # fmt: skip
    if not items and not pointers and not info:
        line += T("，没有看到拷贝数变化。这不等于没有：", ", and no copy-number change was seen. This does not mean there is none: ") + exon_limits()
    else:
        line += T("。", ".")
    out: dict[str, Any] = {"status": "ok", "line": line, "items": items, "pointers": pointers,
                           "link": _link("/findings#carrier", T("临床发现页的携带者筛查", "Carrier screening on the clinical findings page"))}  # fmt: skip
    if info:
        out["info"] = T(f"另外有 {len(info)} 处只能算线索的变化（多出的拷贝，或证据较弱的缺失），列在临床发现页的携带者筛查里，不算发现，也不计数。",
                        f"There {'is' if len(info) == 1 else 'are'} also {plural(len(info), 'change', 'changes')} that "
                        "count only as hints (an extra copy, or a deletion with weaker evidence); they are listed in "
                        "the carrier screening on the clinical findings page and are neither findings nor counted.")  # fmt: skip
    return out


def _findings_part(con, sample: str, module: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {"health": {"status": "not_run"}, "carrier": {"status": "not_run"},
                           "lower": {"status": "not_run"}}  # fmt: skip
    if not module["ran"]:
        for part in out.values():
            part["text"] = T(*NOT_RUN)
            part["command"] = f"uv run genomemo screen -s {sample}"
        return out
    rows = _rows(con, "SELECT * FROM findings WHERE sample = ?", [sample]) if module["n_rows"] else []
    rows = _with_allele_numbers(con, rows)
    rows = [r for r in rows if r.get("tier")]
    panel_genes = sorted({r["gene"] for r in rows if r.get("panel") and r.get("gene")})
    if panel_genes and has_table(con, "gene_moi"):  # to say that a gene whose mode a panel states has others
        modes = dict(con.execute("SELECT gene, moi_set FROM gene_moi WHERE gene IN (SELECT unnest($g))",
                                 {"g": panel_genes}).fetchall())  # fmt: skip
        for r in rows:
            if r.get("panel"):
                r["_gene_modes"] = list(modes.get(r.get("gene")) or [])
    if any(r.get("mild_allele") or r.get("mild_partner") for r in rows):
        from . import mild

        for r in rows:
            r["_mild"] = mild.row_wording(r, rows)
    rows.sort(key=lambda r: (TIER_ORDER.index(r["tier"]) if r["tier"] in TIER_ORDER else 99,
                             -(r.get("stars") or 0), r.get("gene") or "", CHROMS.index(r["chrom"])
                             if r.get("chrom") in CHROMS else 99, r.get("pos") or 0))  # fmt: skip
    per_gene: dict[str, int] = {}
    for r in rows:
        if r["tier"] in ("act", "look", "carrier"):
            per_gene[r.get("gene") or ""] = per_gene.get(r.get("gene") or "", 0) + 1
    health, carrier, seen = [], [], set()
    for r in rows:
        if r["tier"] not in ("act", "look", "carrier"):
            continue
        item = _finding_item(r, r.get("n_plp_in_gene") or per_gene.get(r.get("gene") or "", 1))
        if item["id"] in seen:
            continue
        seen.add(item["id"])
        (carrier if r["tier"] == "carrier" else health).append(item)
    scope = T("这里只覆盖 [[clinvar|ClinVar]] 已收录、而且位于[[callable|可评估区域]]内的变异。"
              "ClinVar 还没有收录的新变异，以及这份数据看不到的类型（见“这份数据回答不了什么”），都不在其中。",
              "This covers only variants that [[clinvar|ClinVar]] lists and that lie within the "
              "[[callable|callable regions]]. New variants ClinVar does not list yet, and the kinds these data cannot "
              "see (see \"What these data cannot answer\"), are not included.")
    out["health"] = {
        "status": "ok", "items": health, "scope": scope,
        "empty": T("在能评估的范围内，没有发现需要与医生讨论或值得留意的致病变异。这不等于没有风险。",
                   "Nothing found in what could be assessed: no disease-causing variant to discuss with a doctor or "
                   "worth a look. This does not mean there is no risk."),
    }
    out["carrier"] = {
        "status": "ok", "items": carrier, "scope": scope,
        "empty": T("在能评估的范围内，没有发现隐性遗传病的致病变异。很多常见的携带者检测项目"
                   "（例如脊髓性肌萎缩症 SMN1、α-地中海贫血的大片段缺失）需要看拷贝数，这份数据做不到。",
                   "Nothing found in what could be assessed: no disease-causing variant for a recessive disease. Many "
                   "common carrier tests (such as SMN1 for spinal muscular atrophy, or the large deletions of "
                   "α-thalassaemia) need the copy number, which these data cannot give."),
    }
    counts = {t: sum(r["tier"] == t for r in rows) for t in ("info", "review", "check", "weak")}
    parts = []
    if counts["info"]:
        parts.append(T(f"{counts['info']} 条常见的风险、保护或药物反应位点（单个影响通常很小）",
                       f"{plural(counts['info'], 'common risk, protective or drug-response site', 'common risk, protective or drug-response sites')}"
                       " (each usually with a very small effect)"))
    if counts["review"]:
        parts.append(T(f"{counts['review']} 条证据有争议或在人群中太常见的条目",
                       f"{plural(counts['review'], 'entry', 'entries')} with disputed evidence or too common in the "
                       "population"))
    if counts["check"]:
        parts.append(T(f"{counts['check']} 条检测质量不足、或落在短读长读不准的区段里、需要复核才能解读的条目",
                       f"{plural(counts['check'], 'entry', 'entries')} whose call quality is not sufficient, or that "
                       "lie in a stretch short reads cannot be relied on, and need to be confirmed before they can be read"))
    if counts["weak"]:
        parts.append(T(f"{counts['weak']} 条证据薄弱（0 [[stars|星]]）的条目",
                       f"{plural(counts['weak'], 'entry', 'entries')} with weak evidence (0 [[stars|stars]])"))
    listed = _join(parts, "，", "; ")
    text = (T("临床筛查还列出了 " + listed + "。它们单个的意义很小或还不可靠，所以这里不逐条列出。",
              "The clinical screen also lists " + listed + ". Each of them means very little on its own or is not yet "
              "reliable, so they are not listed one by one here.")
            if parts else T("临床筛查没有其他级别的条目。", "The clinical screen has no entries at other levels."))
    labels = {"info": ("风险与药物反应位点", "Risk and drug-response sites"), "review": ("证据有争议", "Disputed evidence"),
              "check": ("检测质量待确认", "Call quality to be confirmed"), "weak": ("证据薄弱", "Weak evidence")}  # fmt: skip
    out["lower"] = {"status": "ok", "counts": counts, "text": text,
                    "links": [_link(f"/findings#tier-{t}", T(*labels[t])) for t in counts if counts[t]]}
    return out


# --------------------------------------------------------------------------- carrier checks from the reads

READS_NOT_CLINICAL = ("不是从变异列表读出来的，也不是临床检测",
                      "it was not read from the variant list (VCF), and it is not a clinical test")
SMN_RATE = ("在中国人群里，大约每 50 到 60 人中有 1 名携带者（台湾 10.7 万名、大陆 1.3 万名孕妇的筛查，PMID 21364876、32205292）",
            ("In the Chinese population, about 1 in every 50 to 60 people is a carrier (screening of 107,000 pregnant "
            "women in Taiwan and 13,000 in mainland China, PMIDs 21364876 and 32205292)"))
SMN_VALIDATED = (("在有实验室结果（MLPA）可以对照的公开样本上，这个方法判出的拷贝数全部一致；"
                 "不过其中一份拷贝的携带者都不是东亚人。"),
                 ("On the public samples with a laboratory result (MLPA) to compare against, every copy number this "
                 "method called agreed; but none of the carriers with one copy among them was East Asian."))
SMN_NO_CALL = {  # the flag or the tool's filter of a no_call row -> why, in plain words
    "read_check_failed": ("这份比对文件里，同时匹配 SMN1 和 SMN2 的读段不完整或被放到了别处，按它数出来的拷贝数会有偏差",
                          ("in this alignment file the reads that match both SMN1 and SMN2 are incomplete or were placed "
                          "elsewhere, so a copy number counted from it would be biased")),
    "Ambiguous": ("区分 SMN1 和 SMN2 的几个位点给出的拷贝数互相不一致",
                  "the sites that tell SMN1 from SMN2 give copy numbers that disagree with each other"),
    "SpliceDisagree": ("关键位点 c.840 附近和其他位点不一致，可能存在 SMN1 与 SMN2 的融合拷贝，这个方法分不清",
                       ("the key site c.840 disagrees with the other sites; there may be a fused SMN1-SMN2 copy, which "
                       "this method cannot tell apart")),
    "FLCNnoCall": ("从测序深度定不出拷贝总数", "the total number of copies could not be determined from the sequencing depth"),
}
SMN_DOUBT = {  # flags of a low_confidence row -> why
    "filter_not_pass": ("区分 SMN1 和 SMN2 的位点之间不够一致", "the sites that tell SMN1 from SMN2 do not agree well enough"),
    "full_length_not_called": ("拷贝总数没能定出来", "the total number of copies could not be determined"),
    "c840_disagrees": ("关键位点 c.840 的读段与其他位点的拷贝数对不上",
                       "the reads at the key site c.840 do not match the copy number of the other sites"),
    "uneven_coverage": ("这份数据的测序深度不够均匀", "the sequencing depth of these data is not even enough"),
    "low_depth": ("测序深度低于这个方法要求的 30x", "the sequencing depth is below the 30x this method needs"),
}
SMN_MARKER = (("读段里看到了 g.27134T>G 这个标记。在一些人群里，它常和“两份 SMN1 都在同一条染色体上”一起出现；"
              "在东亚人里它很少见，关联也弱（PMID 33724218），所以只是一条线索。有生育计划时可以向遗传咨询师提起。"),
              ("The reads show the marker g.27134T>G. In some populations it often comes with \"both copies of SMN1 on "
              "the same chromosome\"; in East Asians it is rare and the link is weak (PMID 33724218), so it is only a "
              "hint. If you are planning children, you can mention it to a genetic counsellor."))


def _cap(text: str) -> str:
    """English text that begins a sentence starts with a capital letter; Chinese is returned as it is."""
    return text[:1].upper() + text[1:] if get_lang() == "en" else text


def _not_confident(doubts: list[str]) -> str:
    """"This call is not confident enough: ... So it counts only as a hint." with the reasons joined."""
    listed = _join(doubts, "；", "; ")
    return T(f"这次判定的把握不足：{listed}。所以只能算线索。",
             f"This call is not confident enough: {listed}. So it counts only as a hint.")


def _reads_row(con, table: str, sample: str) -> dict[str, Any] | None:
    if not has_table(con, table):
        return None
    rows = _rows(con, f'SELECT * FROM "{table}" WHERE sample = ?', [sample])
    return rows[0] if rows else None


def _smn_check(row: dict[str, Any]) -> dict[str, Any]:
    """One `smn` row as a report item. `state`: carrier | finding (a health item) | clear | unknown."""
    status, flags, n1 = row.get("status"), row.get("flags") or [], row.get("smn1_copies")
    tool = f"{row.get('tool') or 'SMNCopyNumberCaller'} {row.get('tool_version') or ''}".strip()
    not_clinical = T(*READS_NOT_CLINICAL)
    method = T(f"拷贝数是用 {tool} 从原始测序读段的深度推断的，{not_clinical}。",
               f"The copy number was inferred with {tool} from the depth of the raw sequencing reads; {not_clinical}.")
    validated = T(*SMN_VALIDATED)
    item: dict[str, Any] = {
        "id": "reads:smn", "kind": "reads_carrier", "section": "carrier", "sensitive": False, "caveats": [],
        "links": [], "facts": {"gene": "SMN1", "tool": tool, "status": status, "smn1_copies": n1,
                               "smn2_copies": row.get("smn2_copies")},
    }  # fmt: skip
    if status == "no_call" or n1 is None:
        key = "read_check_failed" if "read_check_failed" in flags else row.get("tool_filter") or ""
        why = _cap(T(*SMN_NO_CALL[key]) if key in SMN_NO_CALL else T("工具没有给出 SMN1 的拷贝数", "the tool gave no SMN1 copy number"))
        return {**item, "state": "unknown", "confidence": "unknown",
                "title": T("脊髓性肌萎缩症（SMA）：SMN1 的拷贝数没能判定",
                           "Spinal muscular atrophy (SMA): the SMN1 copy number could not be called"),
                "what": T(f"{why}。这不是“两份拷贝”，也不是“不是携带者”，只能算不知道。",
                          f"{why}. This is not \"two copies\", and not \"not a carrier\": it can only count as not known."),
                "sure": T(f"试过用 {tool} 从原始测序读段判定，没有得到可靠的结果。",
                          f"A call with {tool} from the raw sequencing reads was tried and gave no reliable result."),
                "todo": T("需要知道时（例如有生育计划），请做临床的 SMA 携带者检测（MLPA 或 qPCR）。",
                          "When you need to know (for example when planning children), have a clinical SMA carrier test "
                          "(MLPA or qPCR).")}  # fmt: skip
    level = 2 if status == "called" else 1
    doubts = [T(*SMN_DOUBT[f]) for f in flags if f in SMN_DOUBT]
    if status != "called":
        listed = _join(doubts, "；", "; ")
        item["caveats"].append(T("这次判定的把握不足" + (f"：{listed}" if doubts else "") + "。所以只能算线索。",
                                 "This call is not confident enough" + (f": {listed}" if doubts else "")
                                 + ". So it counts only as a hint."))
    item["confidence"] = _group(level)
    if n1 == 0:
        return {**item, "state": "finding", "section": "health", "tier": "act",
                "title": T("读段里没有找到 SMN1 的拷贝：需要尽快由临床实验室复核",
                           "No copy of SMN1 found in the reads: to be confirmed by a clinical laboratory soon"),
                "what": T("两条染色体上都没有 SMN1，通常意味着脊髓性肌萎缩症（SMA）。也有成年人是这种结果却没有症状或症状很轻"
                          "（他们多半有 4 份以上的 SMN2），还可能是检测假象。这份数据分不清这几种情况。",
                          "No SMN1 on either chromosome usually means spinal muscular atrophy (SMA). Some adults have this "
                          "result with no symptoms or only mild ones (most of them have 4 or more copies of SMN2), and it "
                          "can also be a testing artefact. These data cannot tell these cases apart."),
                "sure": T(f"{method}这种结果在用来检验这个方法的公开样本里没有出现过，所以它在这里的可靠程度没有被检验。",
                          f"{method} This result did not occur in the public samples used to check this method, so how "
                          "reliable it is here has not been tested."),
                "todo": T("尽快带着这份报告咨询医生或遗传咨询师，请临床实验室用 MLPA 或 qPCR 复核。复核之前不要据此下任何结论。",
                          "Take this report to a doctor or genetic counsellor soon, and ask a clinical laboratory to "
                          "confirm it with MLPA or qPCR. Do not draw any conclusion from it before it is confirmed.")}  # fmt: skip
    if n1 == 1:
        n2 = row.get("smn2_copies")
        item["caveats"].append(T("SMN2 的拷贝数" + (f"（这份数据里是 {n2} 份）" if n2 is not None else "")
                                 + "不改变携带者状态，也不能用来预测将来孩子的病情轻重。",
                                 "The SMN2 copy number"
                                 + (f" ({plural(n2, 'copy', 'copies')} in these data)" if n2 is not None else "")
                                 + " does not change carrier status, and it cannot be used to predict how severe a "
                                 "future child's illness would be."))
        rate = T(*SMN_RATE)
        return {**item, "state": "carrier", "tier": "carrier",
                "title": T("SMN1 只有一份拷贝：脊髓性肌萎缩症（SMA）的[[carrier|携带者]]",
                           "Only one copy of SMN1: [[carrier|carrier]] of spinal muscular atrophy (SMA)"),
                "what": T("从原始测序读段看，这份基因组只有一份 SMN1（多数人有两份）。携带者自己不会因此得病，它只与生育有关："
                          f"如果伴侣也是携带者，每个孩子大约有四分之一的可能患病。{rate}。",
                          "The raw sequencing reads show only one copy of SMN1 in this genome (most people have two). "
                          "Carriers do not become ill from it themselves; it matters only for children: if your partner "
                          f"is also a carrier, each child has about a one in four chance of being affected. {rate}."),
                "sure": _sentences(method, validated),
                "todo": T("有生育计划时，把这一条告诉医生或遗传咨询师：先请临床实验室用 MLPA 或 qPCR 复核你的 SMN1 拷贝数，"
                          "再安排伴侣做 SMA 携带者检测。",
                          "If you are planning children, tell a doctor or genetic counsellor about this: first ask a "
                          "clinical laboratory to confirm your SMN1 copy number with MLPA or qPCR, then arrange an SMA "
                          "carrier test for your partner.")}  # fmt: skip
    if n1 == 2:
        rest = T("两份拷贝不能完全排除携带：少数携带者的两份 SMN1 都在同一条染色体上（另一条上没有），"
                 "还有少数携带的是 SMN1 内部的小变异，这两种情况拷贝数都显示为两份。按美国亚裔人群的数据，"
                 "查出两份拷贝之后仍是携带者的可能性大约是几百分之一（检测之前约为 1/55；PMID 19625283、21811307）。",
                 "Two copies do not fully rule out carrier status: a few carriers have both copies of SMN1 on the same "
                 "chromosome (and none on the other), and a few others carry a small variant inside SMN1; in both "
                 "cases the copy number shows as two. By the data of Asian Americans, the chance of still being a "
                 "carrier once two copies are found is about one in several hundred (before the test it is about 1 in "
                 "55; PMIDs 19625283 and 21811307).")
    else:
        rest = T("拷贝数比两份多时，携带的可能性比两份时更低，但同样不是零。",
                 "With more than two copies, the chance of being a carrier is lower than with two, but it is not zero "
                 "either.")
    if n1 == 2 and (row.get("g27134tg_copies") or 0) > 0:
        item["caveats"].append(T(*SMN_MARKER))
    return {**item, "state": "clear",
            "title": T(f"脊髓性肌萎缩症（SMA）：SMN1 有 {n1} 份拷贝，没有发现携带的迹象",
                       f"Spinal muscular atrophy (SMA): {n1} copies of SMN1, no sign of carrier status found"),
            "what": T(f"SMA 的携带者通常只有一份 SMN1。{rest}", f"Carriers of SMA usually have only one copy of SMN1. {rest}"),
            "sure": _sentences(method, validated),
            "todo": T("如果伴侣是 SMA 携带者，或者家族里有 SMA 患者，仍然建议做临床的携带者检测。",
                      "If your partner is an SMA carrier, or someone in your family has SMA, a clinical carrier test is "
                      "still advised.")}


HBA_RATE = ("α-地中海贫血在中国大陆的携带率合计约 8%，广东、广西等南方省份更高（PMID 28424478、15113860）",
            ("In mainland China the combined carrier rate of α-thalassaemia is about 8%, and it is higher in southern "
            "provinces such as Guangdong and Guangxi (PMIDs 28424478 and 15113860)"))
HBA_CONFIRM = ("确认的办法是先查血常规（看红细胞是不是偏小）和血红蛋白分析，再做基因检测（gap-PCR 或 MLPA）。",
               ("The way to confirm it is a blood count first (to see whether the red blood cells are small) and "
               "haemoglobin analysis, then a genetic test (gap-PCR or MLPA)."))
HBA_VALIDATED = (("在有长读长测序结果可以对照的 126 个公开样本上，这个方法给出明确结果的 123 个全部一致；"
                 "其中 -α4.2 只有 1 例可对照，--THAI、--FIL 等少见类型没有样本可以检验。"),
                 ("On 126 public samples with long-read sequencing results to compare against, all 123 for which this "
                 "method gave a clear result agreed; only 1 of them could be compared for -α4.2, and rare types such as "
                 "--THAI and --FIL had no sample to check them on."))
HBA_SELF_MILD = ("对你自己：通常只是红细胞偏小，可能有轻微贫血，容易被当成缺铁。",
                 ("For you yourself: usually just small red blood cells, perhaps mild anaemia, which is easily mistaken "
                 "for iron deficiency."))
HBA_NO_CALL = (  # (text found in the module's reason, plain wording)
    ("depth around the cluster", ("这一段的测序深度太低", "the sequencing depth over this stretch is too low")),
    ("mapping quality 0", ("这份比对文件删掉了同时匹配两个 α 基因的读段，基因的拷贝数读不出来",
                           ("this alignment file dropped the reads that match both α genes, so the copy number of the "
                           "genes cannot be read"))),
    ("two sides of the cluster", ("基因两侧的测序深度不一致，附近可能有更大的拷贝数变化，找不到可靠的参照",
                                  ("the sequencing depth on the two sides of the genes disagrees; there may be a larger "
                                  "copy-number change nearby, and no reliable reference level could be found"))),
    ("none of the assessed arrangements", ("拷贝数的样子不符合任何一种已知的缺失类型",
                                           "the pattern of copy numbers fits none of the known deletion types")),
)
HBA_DOUBT = (
    ("fits nearly as well", ("另一种排列和数据几乎一样吻合", "another arrangement fits the data almost as well")),
    ("between the expected values", ("有的片段的拷贝数落在两个整数之间",
                                     "the copy number of some segments falls between two whole numbers")),
    ("joins the published breakpoints", ("没有找到跨过缺失断点的读段，缺失的类型只是按拷贝数推断的",
                                         ("no reads across the deletion breakpoints were found, so the type of deletion "
                                         "was inferred from the copy number only"))),
    ("none of the named types", ("两个基因都缺失，但断点不符合任何一种已命名的类型",
                                 "both genes are deleted, but the breakpoints fit none of the named types")),
    ("that the copy numbers do not show", ("有读段提示存在两个基因的缺失，而拷贝数没有显示",
                                           ("some reads suggest a deletion of two genes that the copy numbers do not "
                                           "show"))),
    ("hint at a rearranged copy", ("有读段提示可能是“一条染色体少一个、另一条多一个”的组合",
                                   ("some reads suggest the combination \"one gene fewer on one chromosome, one more on "
                                   "the other\""))),
    ("a rare combination", ("这是少见的组合，同样的拷贝数也可能来自别的排列",
                            ("this is a rare combination, and the same copy numbers could also come from another "
                            "arrangement"))),
    ("not among the validation samples", ("这种类型在检验这个方法的样本里没有出现过",
                                          "this type did not occur in the samples used to check this method")),
)


def _hba_reasons(reasons: list[str], table: tuple[tuple[str, tuple[str, str]], ...], default: str) -> list[str]:
    out = [T(*pair) for needle, pair in table if any(needle in r for r in reasons)]
    return out or ([default] if reasons else [])


def _hba_check(row: dict[str, Any]) -> dict[str, Any]:
    """One `hba` row as a report item. `state`: carrier | finding (a health item) | clear | unknown."""
    status, gt, reasons = row.get("status"), row.get("genotype"), row.get("reasons") or []
    genes, a0 = row.get("alpha_genes"), row.get("alpha0_chromosomes") or 0
    plus, trip = row.get("alpha_plus_chromosomes") or 0, row.get("triplication_chromosomes") or 0
    tool = f"{row.get('method') or 'genomemo hba'} {row.get('method_version') or ''}".strip()
    not_clinical = T(*READS_NOT_CLINICAL)
    method = T("结果是用本项目自带的方法从原始测序读段推断的（数每一段的测序深度，并寻找跨过缺失断点的读段），"
               f"{not_clinical}。",
               "The result was inferred from the raw sequencing reads with this project's own method (counting the "
               "sequencing depth of each segment and looking for reads across the deletion breakpoints); "
               f"{not_clinical}.")
    confirm, rate, self_mild = T(*HBA_CONFIRM), T(*HBA_RATE), T(*HBA_SELF_MILD)
    item: dict[str, Any] = {
        "id": "reads:hba", "kind": "reads_carrier", "section": "carrier", "sensitive": False, "caveats": [],
        "links": [], "facts": {"gene": "HBA1/HBA2", "tool": tool, "status": status, "genotype": gt,
                               "alpha_genes": genes},
    }  # fmt: skip
    unknown = {**item, "state": "unknown", "confidence": "unknown",
               "title": T("α-地中海贫血：基因缺失没能判定", "α-Thalassaemia: gene deletions could not be called"),
               "sure": T("试过从原始测序读段判定，没有得到可靠的结果。",
                         "A call from the raw sequencing reads was tried and gave no reliable result."),
               "todo": T(f"需要知道时（例如有生育计划），请做临床的地中海贫血筛查。{confirm}",
                         f"When you need to know (for example when planning children), have a clinical thalassaemia "
                         f"screen. {confirm}")}  # fmt: skip
    if status == "no_call" or genes is None or not gt:
        why = _cap(_join(_hba_reasons(reasons, HBA_NO_CALL, T("方法没有给出结果", "the method gave no result")), "；", "; "))
        return {**unknown, "what": T(f"{why}。这不是“四个基因都在”，也不是“没有缺失”，只能算不知道。",
                                     f"{why}. This is not \"all four genes present\", and not \"no deletion\": it can "
                                     "only count as not known.")}
    if genes == 0:
        return {**unknown, "title": T("α-地中海贫血：结果不可信，没能判定",
                                      "α-Thalassaemia: the result cannot be trusted and could not be called"),
                "what": T("读段显示两条染色体上都没有 α 珠蛋白基因。这在活着的成年人身上几乎不可能出现，更可能是文件不属于"
                          "这个人、没有覆盖 16 号染色体，或者方法出了问题。只能算不知道。",
                          "The reads show no α-globin gene on either chromosome. This is almost impossible in a living "
                          "adult; more likely the file does not belong to this person, does not cover chromosome 16, or "
                          "the method went wrong. It can only count as not known.")}
    level = 2 if status == "called" else 1
    item["confidence"] = _group(level)
    if status != "called":
        doubts = _hba_reasons(reasons, HBA_DOUBT, T("判定时有疑点", "there were doubts in the call"))
        item["caveats"].append(_not_confident(doubts))
    if trip and (a0 or plus):
        item["caveats"].append(T("另一条染色体上多了一份 α 基因。它不改变下面关于缺失的说明，但这种组合少见，更需要临床复核。",
                                 "The other chromosome has one extra α gene. It does not change what is said below about "
                                 "the deletion, but this combination is rare and needs clinical confirmation all the "
                                 "more."))
    sure = _sentences(method, T(*HBA_VALIDATED))
    if a0 and plus:
        return {**item, "state": "finding", "section": "health", "tier": "act",
                "title": T(f"只找到一个 α 珠蛋白基因（{gt}）：HbH 病的基因型，需要由医生确认",
                           f"Only one α-globin gene found ({gt}): the genotype of HbH disease, to be confirmed by a "
                           "doctor"),
                "what": T("多数人有四个 α 珠蛋白基因，读段显示这份基因组只剩一个。这种基因型通常对应 HbH 病："
                          "多数人有长期的轻到中度贫血，也有人到成年才被发现（PMID 20301608）。",
                          "Most people have four α-globin genes; the reads show only one left in this genome. This "
                          "genotype usually means HbH disease: most people with it have long-term mild to moderate "
                          "anaemia, and some are found only as adults (PMID 20301608)."),
                "sure": sure, "todo": T(f"带着这份报告看血液科医生。{confirm}",
                                        f"Take this report to a haematologist. {confirm}")}  # fmt: skip
    if a0:
        return {**item, "state": "carrier", "tier": "carrier",
                "title": T(f"α-地中海贫血的[[carrier|携带者]]（{gt}）：一条染色体上两个 α 基因都缺失",
                           f"[[carrier|Carrier]] of α-thalassaemia ({gt}): both α genes deleted on one chromosome"),
                "what": T(f"四个 α 珠蛋白基因里少了两个，而且缺的两个在同一条染色体上。{self_mild}"
                          "对生育影响较大：如果伴侣也带有这一类缺失（一条染色体上两个基因都缺），每次怀孕有四分之一的可能是 "
                          "Hb Bart's 胎儿水肿综合征，胎儿通常无法存活，孕妇也有危险；如果伴侣只缺一个 α 基因，"
                          f"每个孩子有四分之一的可能患 HbH 病（PMID 20301608）。{rate}。",
                          "Two of the four α-globin genes are missing, and the two missing ones are on the same "
                          f"chromosome. {self_mild} It matters a lot for children: if your partner also carries this "
                          "kind of deletion (both genes missing on one chromosome), each pregnancy has a one in four "
                          "chance of Hb Bart's hydrops fetalis, in which the baby usually cannot survive and the "
                          "mother is also at risk; if your partner lacks only one α gene, each child has a one in four "
                          f"chance of HbH disease (PMID 20301608). {rate}."),
                "sure": sure,
                "todo": T(f"有生育计划时，务必在怀孕之前告诉医生或遗传咨询师，并让伴侣做地中海贫血筛查。{confirm}",
                          "If you are planning children, be sure to tell a doctor or genetic counsellor before a "
                          f"pregnancy, and have your partner screened for thalassaemia. {confirm}")}  # fmt: skip
    if plus == 2:
        return {**item, "state": "carrier", "tier": "carrier",
                "title": T(f"两条染色体各缺一个 α 珠蛋白基因（{gt}）：α-地中海贫血的[[carrier|携带者]]",
                           f"One α-globin gene missing on each chromosome ({gt}): [[carrier|carrier]] of "
                           "α-thalassaemia"),
                "what": T(f"四个 α 珠蛋白基因里少了两个，每条染色体各少一个。{self_mild}"
                          "对生育：你传给每个孩子的都是缺一个基因的染色体。只有当伴侣带有“一条染色体上两个基因都缺”的类型"
                          "（如 --SEA）时，孩子才有一半的可能患 HbH 病；伴侣没有缺失或只缺一个基因时，孩子不会有严重的 "
                          f"α-地中海贫血。{rate}。",
                          f"Two of the four α-globin genes are missing, one on each chromosome. {self_mild} For "
                          "children: every child receives from you a chromosome that lacks one gene. Only if your "
                          "partner carries a type with \"both genes missing on one chromosome\" (such as --SEA) does a "
                          "child have a one-in-two chance of HbH disease; if your partner has no deletion or lacks only "
                          f"one gene, a child will not have severe α-thalassaemia. {rate}."),
                "sure": sure,
                "todo": T(f"有生育计划时告诉医生或遗传咨询师，并让伴侣做地中海贫血筛查。{confirm}",
                          "If you are planning children, tell a doctor or genetic counsellor, and have your partner "
                          f"screened for thalassaemia. {confirm}")}  # fmt: skip
    if plus == 1:
        return {**item, "state": "carrier", "tier": "carrier",
                "title": T(f"α-地中海贫血的静止型[[carrier|携带者]]（{gt}）：缺一个 α 珠蛋白基因",
                           f"Silent [[carrier|carrier]] of α-thalassaemia ({gt}): one α-globin gene missing"),
                "what": T("四个 α 珠蛋白基因里少了一个。对你自己基本没有影响，血常规多半正常。对生育：只有当伴侣带有"
                          "“一条染色体上两个基因都缺”的类型（如 --SEA）时，孩子才有四分之一的可能患 HbH 病；"
                          f"其他情况下孩子不会有严重的 α-地中海贫血。{rate}。",
                          "One of the four α-globin genes is missing. It has almost no effect on you, and your blood "
                          "count is most likely normal. For children: only if your partner carries a type with \"both "
                          "genes missing on one chromosome\" (such as --SEA) does a child have a one in four chance of "
                          f"HbH disease; otherwise a child will not have severe α-thalassaemia. {rate}."),
                "sure": sure,
                "todo": T("有生育计划时可以告诉医生；伴侣如果来自地中海贫血高发地区，建议做筛查。",
                          "If you are planning children, you can tell a doctor; if your partner comes from an area "
                          "where thalassaemia is common, screening is advised.")}  # fmt: skip
    todo = T("如果血常规显示红细胞偏小而又不缺铁，或者伴侣是地中海贫血携带者，仍然建议做临床的地中海贫血检测。",
             "If a blood count shows small red blood cells without iron deficiency, or your partner is a thalassaemia "
             "carrier, a clinical thalassaemia test is still advised.")
    if trip:
        return {**item, "state": "clear", "todo": todo, "sure": sure,
                "title": T(f"α-地中海贫血：没有发现基因缺失；多了一份 α 珠蛋白基因（{gt}）",
                           f"α-Thalassaemia: no gene deletion found; one extra α-globin gene ({gt})"),
                "what": T("α 珠蛋白基因比通常的四个多。这不是 α-地中海贫血，单独存在时一般不影响健康；但如果同时是 "
                          "β-地中海贫血的携带者，多出来的 α 基因可能让贫血加重（PMID 27080228）。",
                          "You have more α-globin genes than the usual four. This is not α-thalassaemia, and on its own "
                          "it does not usually affect health; but if you are also a carrier of β-thalassaemia, the extra "
                          "α gene can make the anaemia worse (PMID 27080228).")}
    return {**item, "state": "clear", "todo": todo, "sure": sure,
            "title": T("α-地中海贫血：没有发现常见的基因缺失", "α-Thalassaemia: none of the common gene deletions found"),
            "what": T("四个 α 珠蛋白基因都在。检查的是 -α3.7、-α4.2、--SEA 这几种常见缺失，以及 --THAI、--FIL 等少见类型。"
                      "这一项查不到的：点突变型的 α-地中海贫血（如 Hb Constant Spring；这类变异由“临床发现”那一步负责，前提是那个位置测得到）、"
                      "更罕见的缺失，以及“一条染色体少一个、另一条多一个”的组合（基因总数仍是四个）。",
                      "All four α-globin genes are present. What was checked: the common deletions -α3.7, -α4.2 and "
                      "--SEA, and rare types such as --THAI and --FIL. What this check cannot find: α-thalassaemia "
                      "caused by point mutations (such as Hb Constant Spring; these variants are the job of the "
                      "\"Clinical findings\" step, provided that the position could be read), rarer deletions, and the "
                      "combination \"one gene fewer on one chromosome, one more on the other\" (the total is still four "
                      "genes).")}


GBA1_DISEASE = (("戈谢病是一种[[recessive|隐性遗传]]病：分解一种脂类的酶（葡萄糖脑苷脂酶）不足，常见的表现是肝脾肿大、贫血、"
                "血小板减少和骨骼病变，少数类型累及神经系统，轻重差别很大；现在有酶替代等治疗（PMID 20301446）"),
                ("Gaucher disease is a [[recessive|recessive]] disease: the enzyme that breaks down a kind of fat "
                "(glucocerebrosidase) is lacking; common signs are an enlarged liver and spleen, anaemia, a low "
                "platelet count and bone disease, a few types affect the nervous system, and severity varies widely; "
                "treatments such as enzyme replacement exist today (PMID 20301446)"))
GBA1_CONFIRM = (("确认的办法是请临床实验室专门检测 GBA1（长片段 PCR 加测序，必要时加 MLPA）；"
                "戈谢病本身可以靠测白细胞里这种酶的活性来诊断。"),
                ("The way to confirm it is a dedicated GBA1 test by a clinical laboratory (long-range PCR plus "
                "sequencing, with MLPA when needed); Gaucher disease itself can be diagnosed by measuring the activity "
                "of this enzyme in white blood cells."))
GBA1_SCOPE = (("查的是这个工具列出的约 100 个已知致病变异，以及被[[pseudogene|假基因]] GBAP1 遮住、普通变异列表常常漏掉的那几种"
              "（L483P，旧称 L444P；RecNciI 等重组型）。不在名单上的罕见变异和整个基因的缺失查不到。"),
              ("What was checked: the about 100 known disease-causing variants this tool lists, and the few that the "
              "[[pseudogene|pseudogene]] GBAP1 hides and an ordinary variant list often misses (L483P, formerly called "
              "L444P; recombinant types such as RecNciI). Rare variants not on the list, and a deletion of the whole "
              "gene, cannot be found."))
_GBA1_VALIDATED = (("在 60 个有完整组装序列可以对照的公开样本上（其中 49 个东亚人），这个方法判出的拷贝数和“带不带变异”全部一致，"
                   "但其中带变异的只有 4 人；最常见的 L444P 单独出现的情况没有样本可以对照。"),
                   ("On 60 public samples with complete assembled sequences to compare against (49 of them East Asian), "
                   "every copy number and every \"variant or no variant\" this method called agreed, but only 4 of these "
                   "people carried a variant; there was no sample to compare for the most common variant, L444P, on its "
                   "own."))
GBA1_VALIDATED = _GBA1_VALIDATED[0]  # the Chinese text as a plain string, for readers that compare it (tests)
GBA1_NO_CALL = (  # (text found in the module's reason, plain wording)
    ("mapping quality 0", ("这份比对文件删掉了同时匹配 GBA1 和假基因 GBAP1 的读段，按它判出来的结果会有偏差",
                           ("this alignment file dropped the reads that match both GBA1 and the pseudogene GBAP1, so a "
                           "result called from it would be biased"))),
    ("ALT contig", ("一部分读段被放到了参考序列里这一段的另一份拷贝上，工具数不到它们",
                    ("some reads were placed on another copy of this stretch in the reference sequence, where the tool "
                    "cannot count them"))),
    ("no reads over", ("这一段没有读段", "there are no reads over this stretch")),
    ("could not call the copy number", ("工具从测序深度定不出 GBA1 和 GBAP1 一共有几份，所以没有判定任何变异",
                                        ("the tool could not determine from the sequencing depth how many copies of GBA1 "
                                        "and GBAP1 there are in all, so it called no variant"))),
    ("no exon 9-11 haplotypes", ("工具没有给出关键区段的结果", "the tool gave no result for the key stretch")),
)
GBA1_DOUBT = (
    ("coverage is uneven", ("这份数据的测序深度不够均匀", "the sequencing depth of these data is not even enough")),
    ("median depth", ("测序深度低于这个工具要求的 30x", "the sequencing depth is below the 30x this tool needs")),
    ("did not resolve", ("读段里有一段像是换进了假基因的序列，工具没能定下来它是不是致病变异",
                         ("the reads hold a stretch that looks as if pseudogene sequence was swapped in, and the tool "
                         "could not settle whether it is a disease-causing variant"))),
    ("the tool did not call", ("有读段显示名单上的某个变异，而工具没有报告它",
                               "some reads show a variant on the list that the tool did not report")),
    ("the reads do not tell which", (("工具报告的一个变异落在 GBA1 和假基因完全相同的一小段里，读段分不清它在哪一份上；"
                                     "它有可能只在假基因上，那就不是 GBA1 的变异"),
                                     ("a variant the tool reported lies in a short stretch where GBA1 and the pseudogene "
                                     "are identical, and the reads cannot tell which copy it is on; it may be on the "
                                     "pseudogene only, and then it is not a GBA1 variant"))),
)
GBA1_PD_OR = (("在一项覆盖美洲、欧洲、以色列和亚洲 16 个中心的研究里，帕金森病患者带有 GBA1 变异的比例明显高于对照，"
              "比值比约 5.4（PMID 19846850）；日本的一项研究得到的比值比更高（28），但它只依据 2 位带变异的对照，很不精确"
              "（PMID 19433656）。"),
              ("In a study of 16 centres across the Americas, Europe, Israel and Asia, people with Parkinson's disease "
              "carried GBA1 variants clearly more often than controls, with an odds ratio of about 5.4 (PMID 19846850); "
              "a study in Japan found a higher odds ratio (28), but it rested on only 2 controls who carried a variant "
              "and is very imprecise (PMID 19433656)."))
GBA1_PD_LIFETIME = (("带有戈谢病致病变异的人，到 80 岁左右累计得帕金森病的估计在 10% 到 30% 之间，高低取决于研究对象是怎么找来的"
                    "（戈谢病患者的父母约 11%，帕金森病患者的亲属约 19% 到 30%；PMID 22935721、32767585、22282650）。"
                    "这些估计都来自欧美人群；按它们看，多数带有这类变异的人一生不会得帕金森病。"),
                    ("For people who carry a disease-causing variant for Gaucher disease, estimates of the cumulative "
                    "chance of getting Parkinson's disease by about age 80 lie between 10% and 30%, depending on how the "
                    "people studied were found (about 11% in parents of people with Gaucher disease, about 19% to 30% in "
                    "relatives of people with Parkinson's disease; PMIDs 22935721, 32767585 and 22282650). These "
                    "estimates all come from European and American populations; going by them, most people who carry "
                    "such a variant never get Parkinson's disease in their lifetime."))


def _gba1_names(variants: list[str], legacy: list[str], keep: set[str] | None = None) -> str:
    """The called variants in plain form, each once: its name, the old protein numbering most papers use, and
    "两份" when it was called on two copies."""
    old = {}
    for v, o in zip(variants, legacy, strict=False):
        old.setdefault(v, o)
    out = []
    for v, o in old.items():
        if keep is not None and v not in keep:
            continue
        out.append(v + (T(f"，旧称 {o}", f", formerly {o}") if o else "")
                   + (T("，两份", ", two copies") if variants.count(v) >= 2 else ""))
    return _join(out, "；", "; ")


def _gba1_checks(row: dict[str, Any]) -> list[dict[str, Any]]:
    """One `gba1` row as report items: the Gaucher result (`state` carrier | finding | clear | unknown), and,
    when any variant was called, the Parkinson's-disease statement as a second item that is `sensitive`."""
    status, flags, reasons = row.get("status"), row.get("flags") or [], row.get("reasons") or []
    gaucher, total = row.get("gaucher"), row.get("total_cn")
    variants, legacy = row.get("variants") or [], row.get("legacy_names") or []
    classes = row.get("variant_classes") or []
    tool = f"{row.get('tool') or 'Gauchian'} {row.get('tool_version') or ''}".strip()
    not_clinical = T(*READS_NOT_CLINICAL)
    method = T(f"结果是用 {tool} 从原始测序读段推断的（它把 GBA1 和假基因 GBAP1 的读段放在一起分析），"
               f"{not_clinical}。",
               f"The result was inferred with {tool} from the raw sequencing reads (it analyses the reads of GBA1 and "
               f"the pseudogene GBAP1 together); {not_clinical}.")
    confirm, disease = T(*GBA1_CONFIRM), T(*GBA1_DISEASE)
    item: dict[str, Any] = {
        "id": "reads:gba1", "kind": "reads_carrier", "section": "carrier", "sensitive": False, "caveats": [],
        "links": [], "facts": {"gene": "GBA1", "tool": tool, "status": status, "gaucher": gaucher,
                               "variants": variants, "total_cn": total},
    }  # fmt: skip
    if status == "no_call" or gaucher is None:
        no_result = T("工具没有给出结果", "the tool gave no result")
        why = _cap(_join(_hba_reasons(reasons, GBA1_NO_CALL, no_result), "；", "; ") or no_result)
        return [{**item, "state": "unknown", "confidence": "unknown",
                 "title": T("戈谢病（GBA1）：没能判定", "Gaucher disease (GBA1): could not be called"),
                 "what": T(f"{why}。这不是“没有致病变异”，只能算不知道。",
                           f"{why}. This is not \"no disease-causing variant\": it can only count as not known."),
                 "sure": T(f"试过用 {tool} 从原始测序读段判定，没有得到可靠的结果。",
                           f"A call with {tool} from the raw sequencing reads was tried and gave no reliable result."),
                 "todo": T(f"需要知道时（例如有生育计划，或者家族里有戈谢病患者），{confirm}",
                           "When you need to know (for example when planning children, or when someone in your family "
                           f"has Gaucher disease), {confirm[:1].lower() + confirm[1:]}")}]  # fmt: skip
    level = 2 if status == "called" else 1
    item["confidence"] = _group(level)
    if status != "called":
        doubts = _hba_reasons(reasons, GBA1_DOUBT, T("判定时有疑点", "there were doubts in the call"))
        item["caveats"].append(_not_confident(doubts))
    cnv = row.get("cnv")
    if cnv == "gain" and total is not None:
        item["caveats"].append(T(
            f"GBA1 和假基因之间的那一段多了 {total - 4} 份（两者合计 {total} 份，多数人是 4 份）。GBA1 本身是完整的；"
            "在已有的研究里，这种增加在帕金森病患者和对照中一样常见，没有显示出致病作用（PMID 35794204）。"
            + ("具体多了几份只是按测序深度估计的。" if "high_copy_gain" in flags else ""),
            f"The stretch between GBA1 and the pseudogene has {plural(total - 4, 'extra copy', 'extra copies')} "
            f"({total} copies of the two together; most people have 4). GBA1 itself is complete; in the studies so "
            "far, such a gain is as common in people with Parkinson's disease as in controls and has shown no "
            "disease-causing effect (PMID 35794204)."
            + (" The exact number of extra copies is only estimated from the sequencing depth."
               if "high_copy_gain" in flags else "")))
    elif cnv == "loss" and row.get("deletion_in_gene") is False:
        item["caveats"].append(T("GBA1 和假基因之间的那一段少了一份，断点不在 GBA1 里面，基因的编码序列是完整的，"
                                 "不算致病变异（PMID 35794204）。",
                                 "The stretch between GBA1 and the pseudogene has one copy fewer; the breakpoint is not "
                                 "inside GBA1, the gene's coding sequence is complete, and this does not count as a "
                                 "disease-causing variant (PMID 35794204)."))
    if "gbap1_like_not_called" in flags:
        item["caveats"].append(T("读段里还有一段带假基因序列的片段；按测序深度判断，它不在两份 GBA1 上（多出来的拷贝上常见），"
                                 "所以没有算作变异。",
                                 "The reads also hold a piece with pseudogene sequence; judged by the sequencing depth, "
                                 "it is not on the two copies of GBA1 (such pieces are common on extra copies), so it "
                                 "was not counted as a variant."))
    on_pseudogene = [str(v) for v in (row.get("gbap1_variants") or [])]
    if on_pseudogene:
        names = _and(dict.fromkeys(v.split("(")[0] for v in on_pseudogene))
        item["caveats"].append(T(f"工具在 GBA1 和假基因完全相同的一小段里报告了 {names}。带它的读段都落在假基因 GBAP1 上，"
                                 "GBA1 上的读段是正常序列，所以它不是 GBA1 的变异，没有计入结果。",
                                 f"The tool reported {names} in a short stretch where GBA1 and the pseudogene are "
                                 "identical. The reads that carry it all lie on the pseudogene GBAP1, and the reads on "
                                 "GBA1 have the normal sequence, so it is not a GBA1 variant and was not counted in the "
                                 "result."))
    if "hybrid_stretch_in_gain" in flags:
        item["caveats"].append(T("读段里有一段像 GBA1、却在致病位点上带着假基因序列的片段。这份基因组有多出来的拷贝，"
                                 "这样的片段通常就在多出来的那份上，所以没有算作变异；它也可能在 GBA1 上，短读长数据排除不了这一点。",
                                 "The reads hold a piece that looks like GBA1 but carries pseudogene sequence at a "
                                 "disease-causing site. This genome has extra copies, and such a piece is usually on the "
                                 "extra copy, so it was not counted as a variant; it may also be on GBA1, which "
                                 "short-read data cannot rule out."))
    causing = {v for v, c in zip(variants, classes, strict=False) if c != "pd_risk_only"}
    names = _gba1_names(variants, legacy, causing)
    sure = _sentences(method, T(*_GBA1_VALIDATED))
    if gaucher == "biallelic":
        main = {**item, "state": "finding", "section": "health", "tier": "act",
                "title": T(f"GBA1 的两条染色体上都读到致病变异（{names}）：戈谢病的基因型，需要由医生确认",
                           f"GBA1: disease-causing variants read on both chromosomes ({names}): the genotype of Gaucher "
                           "disease, to be confirmed by a doctor"),
                "what": T(f"{disease}。读段显示两条染色体上都带有致病变异，这通常对应戈谢病；"
                          "它从出生前后就很严重到没有症状都有可能，也可能是检测假象。",
                          f"{disease}. The reads show a disease-causing variant on each of the two chromosomes, which "
                          "usually means Gaucher disease; it can range from severe from around birth to no symptoms at "
                          "all, and it could also be a testing artefact."),
                "sure": sure,
                "todo": T(f"带着这份报告看医生（血液科或遗传代谢科）。{confirm}复核之前不要据此下结论。",
                          f"Take this report to a doctor (haematology or metabolic genetics). {confirm} Do not draw a "
                          "conclusion from it before it is confirmed.")}  # fmt: skip
    elif gaucher == "phase_unknown":
        main = {**item, "state": "finding", "section": "health", "tier": "look",
                "title": T(f"GBA1 读到不止一个致病变异（{names}），分不清是否在同一条染色体上",
                           f"GBA1: more than one disease-causing variant read ({names}); whether they are on the same "
                           "chromosome cannot be told"),
                "what": T("如果它们在同一条染色体上，你是戈谢病的[[carrier|携带者]]；如果分在两条染色体上，就是戈谢病的基因型。"
                          f"短读长数据分不清这两种情况。{disease}。",
                          "If they are on the same chromosome, you are a [[carrier|carrier]] of Gaucher disease; if "
                          "they are on different chromosomes, it is the genotype of Gaucher disease. Short-read data "
                          f"cannot tell these two cases apart. {disease}."),
                "sure": sure,
                "todo": T(f"带着这份报告咨询医生或遗传咨询师。{confirm}",
                          f"Take this report to a doctor or genetic counsellor. {confirm}")}  # fmt: skip
    elif gaucher == "carrier":
        main = {**item, "state": "carrier", "tier": "carrier",
                "title": T(f"GBA1 带有一个戈谢病的致病变异（{names}）：戈谢病的[[carrier|携带者]]",
                           f"GBA1: one disease-causing variant for Gaucher disease ({names}): [[carrier|carrier]] of "
                           "Gaucher disease"),
                "what": T(f"{disease}。携带者自己不会得戈谢病，它主要与生育有关：如果伴侣也是携带者，"
                          "每个孩子大约有四分之一的可能患病。",
                          f"{disease}. Carriers do not get Gaucher disease themselves; it matters mainly for children: "
                          "if your partner is also a carrier, each child has about a one in four chance of being "
                          "affected."),
                "sure": sure,
                "todo": _sentences(T("有生育计划时，把这一条告诉医生或遗传咨询师：先请临床实验室复核你的结果，再安排伴侣检测 GBA1。",
                                     "If you are planning children, tell a doctor or genetic counsellor about this: "
                                     "first ask a clinical laboratory to confirm your result, then arrange a GBA1 test "
                                     "for your partner."), confirm)}  # fmt: skip
    else:
        main = {**item, "state": "clear",
                "title": T("戈谢病（GBA1）：没有发现已知的致病变异", "Gaucher disease (GBA1): no known disease-causing variant found"),
                "what": T(*GBA1_SCOPE), "sure": sure,
                "todo": T("如果伴侣是戈谢病携带者，或者家族里有戈谢病患者，仍然建议做临床的 GBA1 检测。",
                          "If your partner is a carrier of Gaucher disease, or someone in your family has Gaucher "
                          "disease, a clinical GBA1 test is still advised.")}  # fmt: skip
    out = [main]
    if variants:
        if causing:
            pd_or, pd_lifetime = T(*GBA1_PD_OR), T(*GBA1_PD_LIFETIME)
            what = T(f"你带有的 GBA1 变异（{names}）除了与戈谢病有关，也是帕金森病已知的遗传风险因素。"
                     f"{pd_or}{pd_lifetime}",
                     f"Besides its link to Gaucher disease, the GBA1 variant you carry ({names}) is also a known "
                     f"genetic risk factor for Parkinson's disease. {pd_or} {pd_lifetime}")
        else:
            all_names = _gba1_names(variants, legacy)
            what = T(f"你带有 GBA1 的 {all_names}。它不属于戈谢病的致病变异，但被报告为帕金森病的风险因素"
                     "（PMID 35794204）。这份报告没有核对到它单独的风险数字，所以不给出幅度。",
                     f"You carry {all_names} in GBA1. It is not one of the disease-causing variants for Gaucher "
                     "disease, but it has been reported as a risk factor for Parkinson's disease (PMID 35794204). This "
                     "report could not check a risk figure for it on its own, so no size of risk is given.")
        out.append({
            "id": "reads:gba1_pd", "kind": "reads_carrier", "section": "health", "sensitive": True, "caveats": [],
            "links": [], "facts": {"gene": "GBA1", "tool": tool, "status": status, "variants": variants},
            "state": "finding", "tier": "info", "confidence": _group(level),
            "title": T("GBA1 变异与帕金森病：风险高于平均，但无法预测个人",
                       "GBA1 variants and Parkinson's disease: a risk above average, but no prediction for one person"),
            "what": what,
            "sure": _sentences(method, T("GBA1 变异与帕金森病的关联在多个人群里被重复看到；它说的是人群里的比例，不能预测某一个人会不会发病。",
                                         "The link between GBA1 variants and Parkinson's disease has been seen again "
                                         "and again in several populations; it describes proportions in a population "
                                         "and cannot predict whether any one person will develop the disease.")),
            "todo": T("目前没有公认的办法能据此预防帕金森病，所以这一条不需要你做什么。如果将来出现手抖、动作变慢等症状，就医时可以提到它。",
                      "There is at present no accepted way to prevent Parkinson's disease on the basis of this, so this "
                      "entry needs nothing from you. If symptoms such as a shaking hand or slower movements appear in "
                      "future, you can mention it when you see a doctor."),
        })  # fmt: skip
    return out


# --- CYP21A2 from the reads (reads/cyp21a2.py; the numbers are that module's validation, recounted 2026-12-09) ---

CYP21A2_NAME = ("先天性肾上腺皮质增生症（21-羟化酶缺乏症）", "congenital adrenal hyperplasia (21-hydroxylase deficiency)")
CYP21A2_METHOD = (("结果是本项目自己的方法从原始测序读段推断的：CYP21A2 和它的假基因 CYP21A1P 几乎一样，"
                  "所以把两者的读段放在一起数拷贝数，再看能把两者分开的碱基。"),
                  ("The result was inferred from the raw sequencing reads by this project's own method: CYP21A2 and its "
                  "pseudogene CYP21A1P are almost identical, so the reads of both are counted together for the copy "
                  "number, and the bases that tell the two apart are then read."))
CYP21A2_VALIDATED = (("检验用的是 280 位两条染色体都有完整组装序列的公开样本：拷贝数有 279 位与组装一致。"
                     "携带的迹象要弱得多：规则先定下来、再去看留作检验的 155 人，10 位携带者找到 8 位，"
                     "145 位非携带者里有 1 位被错判成携带者。没有实验室确诊的携带者可以对照。"),
                     ("It was checked on 280 public samples with both chromosomes fully assembled: the copy number "
                     "agreed with the assembly for 279. A sign of carrier status is much weaker: with the rules fixed "
                     "first and then run on the 155 people kept aside for testing, 8 of 10 carriers were found, and 1 of "
                     "145 non-carriers was wrongly read as a carrier. No laboratory-confirmed carrier was available to "
                     "compare against."))
CYP21A2_CONFIRM = (("确认要靠临床实验室的 CYP21A2 基因检测：按专业指南，基因测序和 MLPA 要一起做，"
                   "最好同时检测父母的样本（EMQN 指南，PMID 32616876）。"),
                   ("Confirmation takes a clinical laboratory's CYP21A2 genetic test: by the professional guideline, gene "
                   "sequencing and MLPA are done together, preferably with the parents' samples tested alongside (EMQN "
                   "guideline, PMID 32616876)."))
CYP21A2_BLIND = (("这个方法看不到三种情况：两份完好的拷贝都在同一条染色体上、另一条上一份都没有；评估清单以外的变异；"
                 "基因最后三分之一里的变异（那里没有能把基因和假基因分开的碱基）。"),
                 ("This method cannot see three cases: both intact copies on the same chromosome and none on the other; "
                 "variants outside the assessed list; and variants in the last third of the gene (where no base tells the "
                 "gene from the pseudogene)."))
CYP21A2_NO_CALL = {  # reason -> why no call was made
    "flank_depth_low": ("这一段的测序深度太低", "the sequencing depth over this stretch is too low"),
    "flank_balance": ("基因两侧的测序深度不一致，找不到可靠的参照",
                      ("the sequencing depth on the two sides of the gene disagrees, and no reliable reference level "
                       "could be found")),
    "mapq_filtered": ("这份比对文件删掉了同时匹配基因和假基因的读段，拷贝数读不出来",
                      ("this alignment file dropped the reads that match both the gene and the pseudogene, so the copy "
                       "number cannot be read")),
    "reads_on_alt_contig": ("这一段有不少读段被放到了参考基因组的备用序列上，主染色体上的深度不完整",
                            ("many reads of this stretch were placed on alternate sequences of the reference genome, so "
                             "the depth on the main chromosome is incomplete")),
    "no_block": ("能把基因和假基因分开的位置上没有读段", "no reads cover the positions that tell the gene from the pseudogene"),
}  # fmt: skip
CYP21A2_DOUBT = {  # low_confidence reason -> plain wording
    "copy_number_between_integers": ("拷贝数落在两个整数之间", "the copy number falls between two whole numbers"),
    "copy_number_below_two": ("拷贝数少于两份，这在检验用的样本里没有出现过",
                              ("the copy number is below two, which did not occur in the samples used to check this "
                               "method")),
    "aligner_not_validated": ("这份文件的比对软件不在检验过的两种之内",
                              "this file's alignment program is not one of the two that were checked"),
    "gene_like_copies_uncertain": ("像基因的拷贝有几份，把握不足", "how many copies look like the gene is not settled"),
    "weak_dip": ("有的位点上有微弱的变异迹象，不足以算数",
                 "some positions show a faint sign of a variant, too weak to count"),
    "variant_unplaced": ("有带致病碱基的读段说不出来自基因还是假基因",
                         "some reads with a disease base cannot be placed on the gene or on the pseudogene"),
    "variant_placement_weak": ("落在基因上的变异读段太少", "too few variant reads fall on the gene"),
    "variant_copies_uncertain": ("带变异的拷贝有几份定不下来", "how many copies carry the variant is not settled"),
}  # fmt: skip
CYP21A2_CLASS = {  # the EMQN guideline's label of a variant (never a statement about the person)
    "classic": ("指南把这个变异归在“经典型”一类", "The guideline lists this variant under the \"classic\" form"),
    "non_classic": ("指南把这个变异归在“非经典型”一类（较轻的一型，有的人没有症状）",
                    ("The guideline lists this variant under the \"non-classic\" form (the milder one; some people have no "
                     "symptoms)")),
    "mixed": ("指南里这个变异在经典型和非经典型里都出现过",
              "In the guideline this variant appears under both the classic and the non-classic form"),
}  # fmt: skip


def _cyp21a2_names(variants: list[str], legacy: list[str]) -> str:
    out = []
    for i, v in enumerate(variants):
        old = legacy[i] if i < len(legacy) and legacy[i] else ""
        out.append(T(f"{v}（旧称 {old}）", f"{v} (legacy name {old})") if old else v)
    return _join(out)


def _cyp21a2_check(row: dict[str, Any]) -> dict[str, Any]:
    """One `cyp21a2` row as a report item. `state`: carrier (a carrier pattern: an item of the carrier section) |
    finding (no intact copy seen: a health item) | clear | unknown (no call, or the copy number was read and carrier
    status cannot be told). Both items are a hint only whatever the row's status, and neither can enter the top list
    (tier weak): the carrier reading rests on a small truth set and no laboratory-confirmed carrier."""
    status, finding = row.get("status"), row.get("finding")
    reasons, flags = row.get("reasons") or [], row.get("flags") or []
    copies, g = row.get("copies"), row.get("gene_like_copies")
    variants, legacy = list(row.get("variants") or []), list(row.get("legacy_names") or [])
    nc = T(*READS_NOT_CLINICAL)
    method = _sentences(T(*CYP21A2_METHOD), T(f"它{nc}。", f"{_cap(nc)}."))
    validated, confirm, disease = T(*CYP21A2_VALIDATED), T(*CYP21A2_CONFIRM), T(*CYP21A2_NAME)
    item: dict[str, Any] = {
        "id": "reads:cyp21a2", "kind": "reads_carrier", "section": "carrier", "sensitive": False, "caveats": [],
        "links": [], "facts": {"gene": "CYP21A2", "tool": row.get("method") or "genomemo cyp21a2", "status": status,
                               "finding": finding, "copies": copies, "gene_like_copies": g, "variants": variants},
    }  # fmt: skip
    need = T("需要知道时（例如有生育计划，或者家族里有患者），", "When you need to know (for example when planning "
                                                                "children, or when someone in your family is affected), ")
    if status == "no_call" or finding is None:
        why = _cap(_join([T(*CYP21A2_NO_CALL[r]) for r in reasons if r in CYP21A2_NO_CALL], "；", "; ")
                   or T("没有得到可靠的结果", "no reliable result was obtained"))
        return {**item, "state": "unknown", "confidence": "unknown",
                "title": T("先天性肾上腺皮质增生症（CYP21A2）：没能判定",
                           "Congenital adrenal hyperplasia (CYP21A2): could not be called"),
                "what": T(f"{why}。这不是“没有致病变异”，也不是“不是携带者”，只能算不知道。",
                          f"{why}. This is not \"no disease-causing variant\", and not \"not a carrier\": it can only "
                          "count as not known."),
                "sure": T("试过从原始测序读段判定，没有得到可靠的结果。",
                          "A call from the raw sequencing reads was tried and gave no reliable result."),
                "todo": T(f"{need}{confirm}", f"{need}{confirm[:1].lower() + confirm[1:]}")}  # fmt: skip
    counted = T(f"基因和假基因合计 {copies} 份（多数人是 4 份），其中像基因的有 {g} 份",
                f"{plural(copies, 'copy', 'copies')} of the gene and the pseudogene together (most people have 4), of "
                f"which {g} look like the gene")
    doubts = [T(*CYP21A2_DOUBT[r]) for r in reasons if r in CYP21A2_DOUBT]
    if finding == "cannot_tell":
        if "variant_beside_two_or_more_gene_like_copies" in flags:
            why = T("读段里有带致病碱基的片段，但这份基因组里像基因的拷贝有 3 份以上：这个变异可能和一份完好的拷贝在同一条染色体上"
                    "（那就不算携带者），也可能不是，短读长分不开",
                    "Some reads carry a disease base, but this genome has 3 or more copies that look like the gene: the "
                    "variant may sit on the same chromosome as an intact copy (which would not make a carrier) or it "
                    "may not, and short reads cannot tell the two apart")
        elif "variant_tracts_phase_unknown" in flags:
            why = T("看到了两处变异，说不出它们在同一份拷贝上，还是各在一份上",
                    "Two variants were seen, and it cannot be told whether they are on the same copy or on one each")
        elif "variant_copies_uncertain" in reasons:
            why = T("看到了变异，但带它的拷贝有几份定不下来",
                    "A variant was seen, but how many copies carry it could not be settled")
        else:
            why = T("读段里有带致病碱基的片段，但说不出它们来自基因还是假基因（假基因上本来就带着这些碱基）",
                    "Some reads carry a disease base, but it cannot be told whether they come from the gene or from the "
                    "pseudogene (which carries these bases anyway)")
        return {**item, "state": "unknown", "confidence": "unknown",
                "title": T("先天性肾上腺皮质增生症（CYP21A2）：读到了拷贝数，是否携带判断不了",
                           "Congenital adrenal hyperplasia (CYP21A2): the copy number was read, carrier status cannot "
                           "be told"),
                "what": T(f"{why}。这种结果很常见：3,202 个公开基因组里大约每 8 人有 1 人（东亚人大约每 6 人有 1 人）；"
                          "其中有组装序列可以对照的 33 人里，1 人是携带者。它不是“携带者”，也不是“不是携带者”。"
                          f"拷贝数本身读到了：{counted}。",
                          f"{why}. This result is common: about 1 in 8 of 3,202 public genomes (about 1 in 6 East "
                          "Asians); of the 33 such people with an assembly to compare against, 1 was a carrier. It is "
                          "neither \"a carrier\" nor \"not a carrier\". The copy number itself was read: "
                          f"{counted}."),
                "sure": _sentences(method, validated),
                "todo": T(f"{need}{confirm}", f"{need}{confirm[:1].lower() + confirm[1:]}")}  # fmt: skip
    kinds = {c for c in row.get("variant_classes") or [] if c in CYP21A2_CLASS}
    about_class = ""
    if len(kinds) == 1:
        about_class = T(*CYP21A2_CLASS[next(iter(kinds))]) + T(
            "；这说的是两份拷贝都受影响时的病情类型，是变异的属性，不是对你的判断。",
            "; this is about the form of the disease when both copies are affected, a property of the variant and not "
            "a statement about you.")
    elif kinds:
        about_class = T("这几个变异在指南里分属不同的类型（经典型、非经典型）；那是变异的属性，不是对你的判断。",
                        "The guideline lists these variants under different forms (classic, non-classic); that is a "
                        "property of the variants, not a statement about you.")
    hint = T("这一条只能算线索：", "This counts only as a hint: ")
    if finding == "no_intact_copy_pattern":
        if doubts:
            item["caveats"].append(_not_confident(doubts))
        seen = (T("读段里没有看到像基因的拷贝", "The reads show no copy that looks like the gene") if not g else
                T(f"读段显示，{g} 份像基因的拷贝都带有 {_cyp21a2_names(variants, legacy)}，没有读段显示那里是正常的碱基",
                  f"The reads show {_cyp21a2_names(variants, legacy)} on every copy that looks like the gene ({g}), and no "
                  "read shows the normal base there"))
        return {**item, "state": "finding", "section": "health", "tier": "weak", "confidence": "hint",
                "title": T("CYP21A2：读段里没有看到完好的拷贝，需要临床确认",
                           "CYP21A2: the reads show no intact copy; to be confirmed clinically"),
                "what": _sentences(
                    T(f"{seen}。如果属实，两份拷贝都受影响，这是{disease}患者的基因型。",
                      f"{seen}. If real, both copies are affected, which is the genotype of people with {disease}."),
                    about_class,
                    T("它也可能是方法的假象：这种结果在 3,202 个公开基因组里出现过 2 次，都没有组装序列或实验室结果可以对照。",
                      "It may also be an artefact of the method: this result occurred 2 times in 3,202 public genomes, "
                      "and neither had an assembly or a laboratory result to compare against.")),
                "sure": _sentences(method, T(f"{hint}这种结果的可靠程度没有被检验过。",
                                             f"{hint}how reliable this result is has not been tested.")),
                "todo": T("带着这份报告咨询医生（内分泌科或遗传咨询）：先做血液检查（17-羟孕酮），"
                          f"再做临床的基因检测。{confirm}确认之前不要据此下任何结论。",
                          "Take this report to a doctor (endocrinology or genetic counselling): a blood test first "
                          f"(17-hydroxyprogesterone), then a clinical genetic test. {confirm} Do not draw any conclusion "
                          "from it before it is confirmed.")}  # fmt: skip
    if finding == "carrier_pattern":
        if doubts:
            item["caveats"].append(T("这次判定另有把握不足的地方：" + _join(doubts, "；", "; ") + "。",
                                     "This call has further doubts: " + _join(doubts, "；", "; ") + "."))
        seen = (T("读段里只看到 1 份像基因的拷贝（多数人有 2 份）：另一份可能整段缺失，或者和假基因融合了",
                  "The reads show only 1 copy that looks like the gene (most people have 2): the other may be deleted "
                  "outright, or fused with the pseudogene") if not variants else
                T(f"读段显示，{g} 份像基因的拷贝里有 1 份带有 {_cyp21a2_names(variants, legacy)}",
                  f"The reads show {_cyp21a2_names(variants, legacy)} on 1 of the {g} copies that look like the gene"))
        return {**item, "state": "carrier", "tier": "weak", "confidence": "hint",
                "title": T("CYP21A2：读段里有携带一个致病变异的迹象",
                           "CYP21A2: the reads show a sign of carrying one disease-causing variant"),
                "what": _sentences(
                    T(f"{seen}。如果属实，这就是{disease}携带者的样子：携带者自己不会因此得病，它只与生育有关——"
                      "伴侣也是携带者时，每个孩子大约有四分之一的可能患病。",
                      f"{seen}. If real, this is how a carrier of {disease} looks: carriers do not become ill from it "
                      "themselves; it matters only for children: if your partner is also a carrier, each child has "
                      "about a one in four chance of being affected."),
                    about_class),
                "sure": _sentences(method, validated, T("所以这一条只能算线索。", "So this counts only as a hint.")),
                "todo": T(f"有生育计划时，把这一条告诉医生或遗传咨询师。{confirm}确认之后，再安排伴侣做 CYP21A2 的携带者检测。",
                          "If you are planning children, tell a doctor or genetic counsellor about this. "
                          f"{confirm} Once it is confirmed, arrange a CYP21A2 carrier test for your partner.")}  # fmt: skip
    if doubts:
        item["caveats"].append(_not_confident(doubts))
    return {**item, "state": "clear", "confidence": _group(2 if status == "called" else 1),
            "title": T("先天性肾上腺皮质增生症（CYP21A2）：在能评估的范围内没有发现携带的迹象",
                       "Congenital adrenal hyperplasia (CYP21A2): no sign of carrier status found in what could be "
                       "assessed"),
            "what": _sentences(T(f"{counted}，评估的位点上没有看到致病变异。这不能读成“不是携带者”。",
                                 f"{_cap(counted)}, and no disease-causing variant was seen at the assessed positions. "
                                 "This cannot be read as \"not a carrier\"."), T(*CYP21A2_BLIND)),
            "sure": _sentences(method, validated,
                               T("留作检验的那一半里，读成“没有发现”的 125 人中有 1 人按组装序列是携带者。",
                                 "In the half kept aside for testing, 1 of the 125 people read as \"nothing found\" was "
                                 "a carrier by the assembly.")),
            "todo": T(f"如果伴侣是携带者，或者家族里有患者，仍然建议做临床检测。{confirm}",
                      "If your partner is a carrier, or someone in your family is affected, a clinical test is still "
                      f"advised. {confirm}")}  # fmt: skip


TRACT_VALIDATED = (("这个方法的规则先在 126 个公开样本上定好，再在另外 155 个有完整组装结果可以对照的公开样本上检验："
                    "152 人得到结果，其中 145 人两个等位基因都和组装一致；带清单上 5T 的 9 人全部读出，"
                    "143 名不带的人没有一个被读成 5T。"),
                   ("The method's rule was fixed on 126 public samples and then checked on another 155 public samples "
                    "with complete assemblies to compare against: 152 got a result, and in 145 of them both alleles "
                    "matched the assembly; all 9 people with a listed 5T were read as such, and none of the 143 "
                    "without one was read as 5T."))
TRACT_LIMITS = (("它看不到这段重复以外的 CFTR 变异（那些由变异列表负责），分不清两个等位基因各在哪一条染色体上，"
                 "也看不到比读段还长或两侧序列改变了的这段重复。"),
                ("It cannot see CFTR variants outside this repeat (the variant list covers those), cannot tell which "
                 "chromosome each allele is on, and cannot see a version of the repeat longer than a read or with "
                 "changed flanking sequence."))
TRACT_TITLE = ("CFTR 内含子 9 的 5T 重复（从原始测序读段直接数）",
               "The 5T repeat in CFTR intron 9 (counted directly in the raw sequencing reads)")


def _tract_findings(con, sample: str) -> list[dict[str, Any]]:
    """The sample's `findings` rows of the listed 5T alleles (`mild_evidence` set); [] for a screen made before it."""
    if not has_table(con, "findings"):
        return []
    cols = {r[0] for r in con.execute("DESCRIBE findings").fetchall()}
    if "mild_evidence" not in cols:
        return []
    return _rows(con, "SELECT mild_allele, mild_evidence, tier FROM findings WHERE sample = ? AND mild_evidence IS NOT NULL",
                 [sample])  # fmt: skip


def _cftr_tract_check(row: dict[str, Any], findings: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """One `cftr_tract` row as a check of the carrier section (docstring, "reads"); [] when a finding's own item
    carries what it says. `findings`: the sample's 5T rows (`_tract_findings`). `state`: clear | unknown."""
    status, alleles = row.get("status"), list(row.get("alleles") or [])
    not_clinical = T(*READS_NOT_CLINICAL)
    method = T(f"这是从原始测序读段里直接数 TG 和 T 的个数得到的，{not_clinical}。",
               f"This comes from counting the TGs and Ts directly in the raw sequencing reads; {not_clinical}.")
    item: dict[str, Any] = {
        "id": "reads:cftr_tract", "kind": "reads_carrier", "section": "carrier", "sensitive": False, "caveats": [],
        "links": [_link("/findings#carrier", T("临床发现页的携带者筛查", "Carrier screening on the Clinical findings page"))],
        "facts": {"gene": "CFTR", "status": status, "alleles": alleles, "n_fragments": row.get("n_fragments")},
        "title": T(*TRACT_TITLE),
    }  # fmt: skip
    unknown = {"state": "unknown", "confidence": "unknown",
               "todo": T("需要知道时（例如有生育计划，或伴侣带有 CFTR 的致病变异），请临床实验室专门检测这一段（TG 和 T 的个数）。",
                         "When you need to know (for example when planning children, or when your partner carries a "
                         "disease-causing CFTR variant), ask a clinical laboratory to test this stretch (the numbers "
                         "of TGs and Ts).")}  # fmt: skip
    if status != "called":
        from .reads.cftr_tract import NO_CALL_WORDS

        why = _join([T(*NO_CALL_WORDS[r]) for r in row.get("reasons") or [] if r in NO_CALL_WORDS]
                    or [T("没有得到可靠的结果", "no reliable result was obtained")], "；", "; ")
        return [{**item, **unknown,
                 "what": T(f"从原始测序读段数这段重复没有得到结果：{why}。这不是“没有 5T”，只能算不知道；临床发现里的 5T 只按变异列表读。",
                           f"Counting this repeat in the raw sequencing reads gave no result: {why}. This is not \"no "
                           "5T\": it can only count as not known; the clinical findings read 5T from the variant list "
                           "(VCF) only."),
                 "sure": T("试过从原始测序读段直接数，没有得到可靠的结果。",
                           "Counting it directly in the raw sequencing reads was tried and gave no reliable result.")}]
    pair = "/".join(alleles) + T("（每个等位基因写成“TG 的个数-T 的个数”）",
                                 " (each allele written as its number of TGs, then of Ts)")
    routes = {f.get("mild_evidence") for f in findings}
    if "differ" in routes:
        return [{**item, **unknown,
                 "what": T(f"从原始测序读段数这段重复得到 {pair}，和变异列表（VCF）里读到的 5T 不一样。两者都不采信：无法判断。"
                           "临床发现里那一条放在“检测质量待确认”一级。",
                           f"Counting this repeat in the raw sequencing reads gives {pair}, which differs from the 5T "
                           "read in the variant list (VCF). Neither is relied on: cannot tell. That entry of the "
                           "clinical findings sits at the \"Call quality to be confirmed\" level."),
                 "sure": method}]
    listed = list(row.get("listed") or [])
    if listed:
        shown = {f.get("mild_allele") for f in findings if f.get("mild_evidence") in ("reads", "vcf+reads")}
        if all(x["entry"] in shown for x in listed):
            return []  # the finding's own item says it, with where it was read
        return [{**item, **unknown,
                 "what": T(f"从原始测序读段数这段重复得到 {pair}，里面有清单上的 5T 等位基因，但临床筛查里没有对应的一条："
                           "临床筛查是在这一步之前运行的，或者清单上这一条目前不适用。重新运行 genomemo screen 再看。",
                           f"Counting this repeat in the raw sequencing reads gives {pair}, which includes a listed 5T "
                           "allele, but the clinical screen has no entry for it: the screen ran before this step, or "
                           "the list's entry does not apply at present. Run genomemo screen again, then look."),
                 "sure": method}]
    short = T("另外看到一个 T 只有 5 个或更少、但不在清单上的等位基因：它没有经过专家组或标准的解读，这里不解读。",
              "An allele with 5 or fewer Ts that is not on the list was also seen: no expert panel or standard has "
              "read it, so it is not interpreted here.") if row.get("unlisted_short_t") else ""
    return [{**item, "state": "clear", "confidence": _group(2),
             "title": T("CFTR 内含子 9 的 5T 重复：读段里没有看到清单上的 5T 等位基因",
                        "The 5T repeat in CFTR intron 9: no listed 5T allele seen in the reads"),
             "what": _sentences(T(f"从原始测序读段直接数这段重复，得到 {pair}，里面没有清单上的 5T 等位基因（TG11、TG12 或 TG13 接 5 个 T）。",
                                  f"Counting this repeat directly in the raw sequencing reads gives {pair}, with no "
                                  "listed 5T allele (TG11, TG12 or TG13 followed by 5 Ts)."), T(*TRACT_LIMITS), short),
             "sure": _sentences(method, T(*TRACT_VALIDATED)),
             "todo": T("如果伴侣带有 CFTR 的致病变异，或者家族里有相关的病，仍然建议做临床检测。",
                       "If your partner carries a disease-causing CFTR variant, or someone in your family has a related "
                       "condition, a clinical test is still advised.")}]


# (lake table, name, row -> item or items)
READS_CHECKS = (("smn", "SMN1", _smn_check), ("hba", "HBA", _hba_check), ("gba1", "GBA1", _gba1_checks),
                ("cyp21a2", "CYP21A2", _cyp21a2_check))
READS_CHECK_NAMES = {"SMN1": ("脊髓性肌萎缩症 SMN1", "SMN1 for spinal muscular atrophy"),
                     "HBA": ("α-地中海贫血的大片段缺失", "the large deletions of α-thalassaemia"),
                     "GBA1": ("戈谢病 GBA1 被假基因遮住的变异", "the GBA1 variants of Gaucher disease that the pseudogene hides"),
                     "CYP21A2": ("先天性肾上腺皮质增生症 CYP21A2", "CYP21A2 for congenital adrenal hyperplasia")}


def _reads_checks(con, sample: str) -> list[dict[str, Any]]:
    """The carrier checks made from this sample's reads; a check with no row is absent. GBA1 can give two
    items (the Gaucher result, and the Parkinson's-disease statement when a variant was called)."""
    out = []
    for table, name, make in READS_CHECKS:
        row = _reads_row(con, table, sample)
        if row is not None:
            made = make(row)
            out += [{**item, "check": name} for item in (made if isinstance(made, list) else [made])]
    tract = _reads_row(con, "cftr_tract", sample)  # read beside the clinical screen's 5T rows
    if tract is not None:
        out += [{**item, "check": "CFTR_TRACT"} for item in _cftr_tract_check(tract, _tract_findings(con, sample))]
    return out


def _add_reads_checks(fparts: dict[str, Any], checks: list[dict[str, Any]]) -> None:
    """A carrier or zero-copy result becomes an item of its section; what was checked and found clear, or
    could not be settled, is listed under the carrier section as `checks`."""
    carrier = fparts["carrier"]
    for c in checks:
        # the clinical screen can list the same GBA1 variant from the VCF: say so instead of counting it twice
        if c["id"] == "reads:gba1" and c["state"] in ("carrier", "finding"):
            for name, label in (("health", ("与健康相关的发现", "Findings about your health")),
                                ("carrier", ("携带者状态", "Carrier status"))):
                if any((i.get("facts") or {}).get("gene") == "GBA1" and i.get("kind") == "finding"
                       for i in fparts[name].get("items") or []):
                    zh = T(*label)
                    c["caveats"].append(T(f"“{zh}”一节里还有一条从变异列表读出来的 GBA1 条目。两条很可能说的是同一个变异，"
                                          "不要当成两个。",
                                          f"The \"{zh}\" section also has a GBA1 entry read from the variant list (VCF). "
                                          "The two very likely describe the same variant; do not count them as two."))
        if c["id"] == "reads:hba":
            for name in ("health", "carrier"):
                for i in fparts[name].get("items") or []:
                    if str((i.get("facts") or {}).get("pattern") or "").startswith("over_alpha"):
                        c["caveats"].append(T(f"变异列表里还有一个 {i['facts']['gene']} 基因的点突变，它在没有缺失的那条染色体上。"
                                              "两条要合起来看：见同一份报告里的“" + i["title"] + "”。",
                                              f"The variant list (VCF) also has a point mutation in {i['facts']['gene']}, "
                                              "on the chromosome without the deletion. The two have to be read "
                                              "together: see \"" + i["title"] + "\" in this same report."))
        part = fparts["health"] if c["section"] == "health" else carrier
        if c["state"] in ("carrier", "finding") and part.get("status") == "ok":
            part["items"].append(c)
        else:
            carrier.setdefault("checks", []).append(c)
    if carrier.get("status") == "ok":
        missing = [T(*label) for name, label in READS_CHECK_NAMES.items() if name not in {c["check"] for c in checks}]
        done = T("已经从原始测序读段补查的项目见下面。", " The checks already made further from the raw sequencing "
                                                         "reads are listed below.") if checks else ""
        carrier["empty"] = T("在能评估的范围内，没有发现隐性遗传病的致病变异。" + (
            f"有些常见的携带者检测项目（例如{'、'.join(missing)}）在变异列表里看不到，要回到原始测序读段去查，"
            f"这份数据还没有做。{done}"
            if missing else "变异列表里看不到的四个常见项目（SMN1、α-地中海贫血的缺失、GBA1、CYP21A2）已经从原始测序读段补查，"
                            "结果见下面。"),
            "Nothing found in what could be assessed: no disease-causing variant for a recessive disease." + (
            f" Some common carrier tests (such as {_and(missing)}) cannot be seen in the variant list (VCF) and need "
            f"the raw sequencing reads, which has not been done for these data yet.{done}"
            if missing else " The four common checks that the variant list (VCF) cannot show (SMN1, the deletions "
            "of α-thalassaemia, GBA1, CYP21A2) were checked further from the raw sequencing reads; see below."))


# --------------------------------------------------------------------------- mitochondrial DNA

MITO_FLOOR = ("占比低于 10% 的变异不评估，线粒体 DNA 的大片段缺失和拷贝数也看不到",
              ("Variants carried by less than 10% of the reads are not assessed, and large deletions in mitochondrial "
              "DNA and its copy number cannot be seen either"))
MITO_TISSUE = (("这个比例只代表取样的组织（通常是血液或唾液）。是否发病、有多重，要看肌肉、大脑、眼睛、耳朵等组织里的比例，"
               "它们和血液可能相差很大，血液里的比例还可能随年龄下降。"),
               ("This share only stands for the tissue that was sampled (usually blood or saliva). Whether the disease "
               "develops, and how severe it is, depends on the share in tissues such as muscle, brain, eyes and ears, "
               "which can differ greatly from blood, and the share in blood can also fall with age."))
MITO_VALIDATED = (("在公开的母子样本上检验过：母亲几乎全部拷贝都带有的变异，972 个里有 971 个在孩子身上同样读到；"
                  "混合位点的比例换一种比对软件后最多相差不到 1 个百分点。没有实验室测得的比例可以对照，"
                  "而且这些公开样本的 DNA 来自细胞系，不是血液。"),
                  ("Checked on public mother-child samples: of 972 variants carried by nearly all of a mother's copies, "
                  "971 were read in the child as well; with a different alignment program, the share at mixed positions "
                  "changed by less than 1 percentage point at most. There was no laboratory-measured share to compare "
                  "against, and the DNA of these public samples comes from cell lines, not blood."))
MITO_MIXTURE = ("这份样本看起来混有两个人的线粒体 DNA（可能是样本污染或弄混），所以线粒体相关的结果都只能当作线索。",
                ("This sample looks as if it holds the mitochondrial DNA of two people (perhaps contamination or a mix-up "
                "of samples), so every mitochondrial result can only be taken as a hint."))
MITO_UNKNOWN = {  # mito.status -> why nothing can be said
    "no_data": ("这份数据里没有[[mito|线粒体 DNA]]", "these data hold no [[mito|mitochondrial DNA]]"),
    "no_callable": ("这份数据没有[[mito|线粒体 DNA]] 的[[callable|可评估区域]]信息，没看到变异不能当作没有",
                    ("these data have no [[callable|callable regions]] for [[mito|mitochondrial DNA]], so not seeing a "
                    "variant cannot be taken to mean there is none")),
    "no_chrm_calls": ("变异列表里没有任何[[mito|线粒体 DNA]] 的记录，看起来检测流程跳过了它",
                      ("the variant list has no record at all for [[mito|mitochondrial DNA]]; the analysis pipeline seems "
                      "to have skipped it")),
}
MITO_UNREAD = ("线粒体 DNA 没能读出来", "mitochondrial DNA could not be read")
MITO_ACT_TODO = (("带着这份报告咨询医生或遗传咨询师，请临床实验室确认；只存在于一部分拷贝中的变异，常常需要检测尿液里的细胞"
                 "或肌肉等其他组织。确认之前不要据此下结论。线粒体 DNA 由母亲传给所有子女，所以它也关系到你的母系亲属。"),
                 ("Take this report to a doctor or genetic counsellor and ask a clinical laboratory to confirm it; a "
                 "variant present in only part of the copies often needs a test of other tissues, such as cells in "
                 "urine, or muscle. Do not draw a conclusion from it before it is confirmed. Mitochondrial DNA passes "
                 "from a mother to all her children, so it also concerns your relatives on your mother's side."))
MITO_LINK = ("/findings#mito", ("临床发现页的线粒体一节", "The mitochondrial section of the clinical findings page"))


def _mito_link() -> dict[str, str]:
    return _link(MITO_LINK[0], T(*MITO_LINK[1]))


def _mito_name(v: dict[str, Any]) -> str:
    return f"m.{v['pos']}{v['ref']}>{v['alt']}"


def _share_text(x: float | None) -> str:
    if x is None:
        return T("一部分", "part")
    return T(f"约 {x * 100:.0f}%", f"about {x * 100:.0f}%") if x >= 0.02 else T(f"约 {x * 100:.1f}%", f"about {x * 100:.1f}%")


def _mito_finding(v: dict[str, Any], mixture: bool) -> dict[str, Any]:
    """One `mito_variants` disease row of tier act or look as a health item."""
    gene, name, tier = v.get("gene") or T("线粒体 DNA", "mitochondrial DNA"), _mito_name(v), v["tier"]
    cond, conds = _condition(v.get("conditions"), v.get("gene"))
    c_it = T(cond or "线粒体病", cond or "mitochondrial disease")
    sig = _sig(v.get("sig"))
    stars = int(v.get("stars") or 0)
    whole = v.get("state") == "homoplasmic"
    genotype = 3 if whole else 2 if v.get("read_checked") else 1
    level = min(genotype, 3 if stars >= 2 else 2 if stars == 1 else 1)
    if tier == "look":
        level = min(level, 2)
    if mixture:
        level = min(level, 1)
    if whole:
        title = T(f"线粒体 DNA 变异 {name}（{gene}）：几乎所有拷贝都带有",
                  f"Mitochondrial DNA variant {name} ({gene}): carried by nearly all copies")
        what = T(f"你的[[mito|线粒体 DNA]] 几乎所有拷贝都带有 {name}，它被报告为[[pathogenic|{sig}]]变异（{c_it}）。"
                 "带有它不等于一定发病：线粒体变异是否发病、何时发病因人而异，有的携带者终身没有症状。"
                 "线粒体 DNA 由母亲传给所有子女，所以你的母亲、兄弟姐妹和其他母系亲属很可能也带有它。",
                 f"Nearly all copies of your [[mito|mitochondrial DNA]] carry {name}, which is reported as a "
                 f"[[pathogenic|{sig}]] variant ({c_it}). Carrying it does not mean that the disease will certainly "
                 "develop: whether and when a mitochondrial variant causes disease differs from person to person, and "
                 "some people who carry one never have symptoms in their lifetime. Mitochondrial DNA passes from a "
                 "mother to all her children, so your mother, your brothers and sisters and other relatives on your "
                 "mother's side very likely carry it too.")
        gk = T("这个变异是直接测到的，几乎所有读段都带有它", "This variant was measured directly, and nearly all reads carry it")
    else:
        share, tissue = _share_text(v.get("share")), T(*MITO_TISSUE)
        title = T(f"线粒体 DNA 变异 {name}（{gene}）：{share}的拷贝带有",
                  f"Mitochondrial DNA variant {name} ({gene}): carried by {share} of the copies")
        what = T(f"在这份样本里，{share}的[[mito|线粒体 DNA]] 拷贝带有 {name}，其余拷贝没有（这叫[[heteroplasmy|异质性]]）。"
                 f"它被报告为[[pathogenic|{sig}]]变异（{c_it}）。{tissue}所以这个结果既不能确诊，也不能排除。",
                 f"In this sample, {share} of the [[mito|mitochondrial DNA]] copies carry {name} and the other copies "
                 f"do not (this is called [[heteroplasmy|heteroplasmy]]). It is reported as a [[pathogenic|{sig}]] "
                 f"variant ({c_it}). {tissue} So this result can neither confirm nor rule out the disease.")
        gk = (T("这个比例是从读段数出来的，并且复查过读段的方向和来源，没有发现测序假象的迹象",
                "This share was counted from the reads, and the direction and origin of the reads were checked again, "
                "with no sign of a sequencing artefact") if v.get("read_checked") else
              T("这个比例来自变异列表；没有原始读段可以复查它是不是测序假象，所以只能算线索",
                "This share comes from the variant list (VCF); there are no raw reads to check whether it is a "
                "sequencing artefact, so it counts only as a hint"))
    if stars >= 3:
        ev = T(f"[[clinvar|ClinVar]] 中由专家组审核认定它{sig}（{stars} [[stars|星]]）",
               f"in [[clinvar|ClinVar]], an expert panel reviewed it and found it {sig} ({stars} [[stars|stars]])")
    elif stars == 2:
        ev = T(f"[[clinvar|ClinVar]] 中多个来源一致认为它{sig}（2 [[stars|星]]）",
               f"in [[clinvar|ClinVar]], several sources agree that it is {sig} (2 [[stars|stars]])")
    else:
        ev = T("[[clinvar|ClinVar]] 中只有一个来源给出这个分类（1 [[stars|星]]）",
               "in [[clinvar|ClinVar]], only one source gives this classification (1 [[stars|star]])")
    q = f"/variant?chrom=chrM&pos={v['pos']}&ref={v['ref']}&alt={v['alt']}"
    validated = T(*MITO_VALIDATED)
    return {
        "id": f"mito:{name}", "kind": "mito_finding", "section": "health", "tier": tier, "state": "finding",
        "title": title, "what": what, "sure": T(f"{gk}；{ev}。{validated}", f"{gk}; {ev}. {validated}"),
        "confidence": _group(level),
        "todo": T(*MITO_ACT_TODO) if tier == "act" else T(*LOOK_TODO), "caveats": [T(*MITO_MIXTURE)] if mixture else [],
        "sensitive": False,
        "facts": {"gene": v.get("gene"), "condition": cond, "conditions": conds, "variant": f"chrM:{v['pos']} {v['ref']}>{v['alt']}",
                  "share": v.get("share"), "state": v.get("state"), "sig": v.get("sig"), "stars": stars, "rsid": v.get("rsid"),
                  "read_checked": v.get("read_checked")},
        "links": [_mito_link(), _link(q, T("位点详情", "Site details"))],
    }  # fmt: skip


def mito_checks(row: dict[str, Any] | None, variants: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """The mitochondrial part of the report from the stored `mito` row and `mito_variants` rows: health items
    (`state` finding), then what was checked (`state` clear | info | unknown). Nothing when the module never ran."""
    if row is None:
        return []
    base: dict[str, Any] = {"kind": "mito_check", "section": "health", "sensitive": False, "caveats": [],
                            "links": [_mito_link()], "facts": {"status": row.get("status"), "input": row.get("input")}}  # fmt: skip
    mixture = bool(row.get("mixture_suspected"))
    disease = [v for v in variants if "disease" in (v.get("kinds") or [])]
    out = [_mito_finding(v, mixture) for v in disease if v.get("tier") in ("act", "look")]
    out.sort(key=lambda i: (i["tier"] != "act", i["id"]))
    if row.get("status") != "ok":
        why = _cap(T(*MITO_UNKNOWN.get(row.get("status") or "", MITO_UNREAD)))
        return [*out, {**base, "id": "mito:check", "state": "unknown", "confidence": "unknown",
                       "title": T("线粒体 DNA：无法判断", "Mitochondrial DNA: cannot tell"),
                       "what": T(f"{why}。线粒体上有没有致病变异因此不知道，这不代表没有。",
                                 f"{why}. So whether there is a disease-causing variant in the mitochondria is not "
                                 "known; this does not mean there is none."),
                       "sure": T("线粒体 DNA 只由母亲遗传，每个细胞里有很多份拷贝，需要数据里有它的读段才能分析。",
                                 "Mitochondrial DNA is inherited from the mother only, and each cell holds many copies "
                                 "of it; it can be analysed only when the data hold its reads."),
                       "todo": T("需要知道时（例如母系亲属里有人患线粒体病，或将要使用氨基糖苷类抗生素），请做临床检测。",
                                 "When you need to know (for example when a relative on your mother's side has a "
                                 "mitochondrial disease, or before you are given an aminoglycoside antibiotic), have a "
                                 "clinical test.")}]  # fmt: skip
    read_based = row.get("input") == "reads"
    how = (T("这里看的是带有某个变异的读段占多少比例，并回到原始读段复查了测序假象。",
             "What is looked at here is the share of reads that carry a variant, and the raw reads were checked again "
             "for sequencing artefacts.") if read_based else
           T("这里看的是变异列表里每个变异的读段占比；这个样本没有原始读段可以复查测序假象。",
             "What is looked at here is the share of reads for each variant in the variant list (VCF); this sample has "
             "no raw reads to check for sequencing artefacts."))
    floor, validated, mixture_note = T(*MITO_FLOOR), T(*MITO_VALIDATED), T(*MITO_MIXTURE)
    lower = [v for v in disease if v.get("tier") not in ("act", "look")]
    n_unsure = sum(v.get("tier") == "check" for v in lower)
    n_other = len(lower) - n_unsure
    if not out:
        extra = ""
        if n_unsure:
            one = n_unsure == 1
            extra += T(f"另有 {n_unsure} 条有致病记录的检出占比很低或像是测序假象，没有采用，本工具分不清它们的真假。",
                       f" {plural(n_unsure, 'other call', 'other calls')} with a disease record "
                       f"{'was' if one else 'were'} at a very low share or looked like a sequencing artefact and "
                       f"{'was' if one else 'were'} not used; this tool cannot tell whether "
                       f"{'it is' if one else 'they are'} real.")
        if n_other:
            one = n_other == 1
            extra += T(f"还有 {n_other} 条证据不足、有争议或在人群里常见的记录，没有列为发现。",
                       f" {plural(n_other, 'more record', 'more records')} with too little evidence, with disputed "
                       f"evidence or common in the population {'was' if one else 'were'} not listed as "
                       f"{'a finding' if one else 'findings'}.")
        out.append({
            **base, "id": "mito:check", "state": "clear", "confidence": _group(1 if mixture else 2),
            "title": T("线粒体 DNA：没有发现已知的致病变异", "Mitochondrial DNA: no known disease-causing variant found"),
            "what": T(f"在能评估的范围内，你的[[mito|线粒体 DNA]] 上没有读到被 [[clinvar|ClinVar]] 认定为致病的变异"
                      f"（按占比 10% 以上算）。{extra}与用药有关的 MT-RNR1 见“用药”一节。",
                      "Nothing found in what could be assessed: no variant that [[clinvar|ClinVar]] classifies as "
                      "disease-causing was read in your [[mito|mitochondrial DNA]] (counting shares of 10% and "
                      f"above).{extra} MT-RNR1, which matters for drugs, is covered in the \"Drugs\" section."),
            "sure": T(f"{how}{validated}{floor}。", f"{how} {validated} {floor}."),
            "todo": T("不需要做什么。如果母系亲属里有人患线粒体病，或者你有相符的症状，仍然应该做临床检测：血液里查不到，不等于其他组织里没有。",
                      "Nothing to do. If a relative on your mother's side has a mitochondrial disease, or you have "
                      "matching symptoms, you should still have a clinical test: not finding it in blood does not mean "
                      "it is absent from other tissues."),
            "caveats": [mixture_note] if mixture else [],
        })  # fmt: skip
    mixed = [v for v in variants if "heteroplasmy" in (v.get("kinds") or []) and v.get("status") == "heteroplasmy"
             and v.get("tier") not in ("act", "look")]  # fmt: skip
    if mixed:
        mixed.sort(key=lambda v: -(v.get("share") or 0))
        shown = _and(T(f"{_mito_name(v)}（{_share_text(v.get('share'))}）", f"{_mito_name(v)} ({_share_text(v.get('share'))})")
                     for v in mixed[:3])
        more = T(f"等 {len(mixed)} 个位置", f" and other positions ({len(mixed)} in all)") if len(mixed) > 3 else ""
        out.append({
            **base, "id": "mito:heteroplasmy", "state": "info", "confidence": _group(2 if read_based and not mixture else 1),
            "title": T(f"线粒体 DNA：{len(mixed)} 个位置上有两种版本混在一起",
                       f"Mitochondrial DNA: two versions mixed together at {plural(len(mixed), 'position', 'positions')}"),
            "what": T(f"在 {shown}{more}，你的[[mito|线粒体 DNA]] 有两种版本并存（[[heteroplasmy|异质性]]）。"
                      "这些位置没有已知的致病记录，这一条只是说明数据里看到了什么，不是健康发现。"
                      "这种情况并不少见：在用来检验这个方法的 3,202 份公开样本里，大约一半的人至少有一个这样的位置"
                      "（那些样本的 DNA 来自细胞系，不是血液）。",
                      f"At {shown}{more}, your [[mito|mitochondrial DNA]] has two versions side by side "
                      "([[heteroplasmy|heteroplasmy]]). These positions have no known disease record; this entry only "
                      "says what was seen in the data and is not a health finding. It is not unusual: among the 3,202 "
                      "public samples used to check this method, about half of the people had at least one such "
                      "position (the DNA of those samples comes from cell lines, not blood)."),
            "sure": T(f"{how}比例在不同组织之间、随年龄都会变化。{floor}。",
                      f"{how} The share changes between tissues and with age. {floor}."),
            "todo": T("不需要做什么。", "Nothing to do."),
            "caveats": [mixture_note] if mixture else [],
        })  # fmt: skip
    return out


def _mito_part(con, sample: str) -> tuple[str, list[dict[str, Any]]]:
    """(the module's state for this sample: not_run | ok | no_data | ..., its report entries)."""
    from .mito import stored_row, stored_variants

    row = stored_row(con, sample)
    if row is None:
        return "not_run", []
    return row.get("status") or "ok", mito_checks(row, stored_variants(con, sample))


def _add_mito_checks(fparts: dict[str, Any], entries: list[dict[str, Any]]) -> None:
    """A mitochondrial disease variant joins the health items; what was checked (clear, information, cannot
    tell) is listed under the health section as `checks`. With the screen not run everything is listed there."""
    health = fparts["health"]
    for e in entries:
        if e["state"] == "finding" and health.get("status") == "ok":
            health["items"].append(e)
        else:
            health.setdefault("checks", []).append(e)


# --------------------------------------------------------------------------- leads beyond ClinVar

LEADS_TOP_N = 3
LEAD_TODO = (("不需要因此做任何事。如果你或家人有与这些疾病相符的症状，或者正在做遗传咨询，可以把这一条给"
             "临床遗传科医生看；在那之前不要据此下任何结论。"),
             ("Nothing needs to be done because of this. If you or your family have symptoms that match these "
             "diseases, or you are having genetic counselling, you can show this entry to a clinical geneticist; until "
             "then, do not draw any conclusion from it."))
LOF_EFFECT = {
    "stop_gained": ("会让蛋白质在中途提前终止", "would stop the protein early, partway through"),
    "frameshift": ("会打乱其后的遗传密码（移码）", "would scramble the genetic code after it (a frameshift)"),
    "splice_acceptor": ("破坏了外显子边界上的剪接位点", "damages the splice site at an exon boundary"),
    "splice_donor": ("破坏了外显子边界上的剪接位点", "damages the splice site at an exon boundary"),
    "start_lost": ("破坏了蛋白质的起始密码子", "damages the protein's start codon"),
}  # fmt: skip
LOF_LOSS = ("预计会使这一份基因失去功能", "is expected to make this copy of the gene lose its function")
LEAD_CAVEATS = (  # (reason code prefix, plain wording); one line per prefix found in reasons[]
    ("nmd_escape", ("变异靠近基因的末端，细胞可能仍然能做出大部分蛋白质，影响可能比预测的小。",
                    ("The variant is near the end of the gene; the cell may still be able to make most of the protein, "
                    "and the effect may be smaller than predicted."))),
    ("late_truncation", ("变异靠近基因的末端，细胞可能仍然能做出大部分蛋白质，影响可能比预测的小。",
                         ("The variant is near the end of the gene; the cell may still be able to make most of the "
                         "protein, and the effect may be smaller than predicted."))),
    ("lof_non_canonical_only", ("它只在这个基因的次要版本（转录本）上造成截断，主要版本不受影响。",
                                ("It truncates only a minor version (transcript) of this gene; the main version is not "
                                "affected."))),
    ("start_lost", ("它破坏的是起始密码子；细胞有时会从下游另一个位置开始，影响可能比预测的小。",
                    ("It damages the start codon; the cell sometimes starts from another position further along, and "
                    "the effect may be smaller than predicted."))),
    ("gnomad_homozygotes", ("人群数据库里有人两份拷贝都带有它，说明它未必致病。",
                            ("Someone in the population database carries it on both copies, which suggests that it may "
                            "not cause disease."))),
    ("gnomad_site_filtered", ("人群数据库认为这个位置的检测容易出错。",
                              "The population database considers calls at this position error-prone.")),
    ("pseudogene_or_cnv_gene", ("这个基因有几乎相同的“复制品”或常见的拷贝数变化，短读长测序在这里容易出错。",
                                ("This gene has a near-identical \"copy\" elsewhere or common copy-number changes, and "
                                "short-read sequencing easily goes wrong here."))),
    ("hard_to_map", (("它所在的这一小段在基因组里另有几乎相同的序列，测序读段容易被放错位置而看起来像一个变异；"
                     "在一份公开基因组上，这类位置的罕见变异大约三个里有两个是这样的假象。"),
                     ("The short stretch it sits in has a near-identical sequence elsewhere in the genome, so sequencing "
                     "reads are easily put in the wrong place and look like a variant; in one public genome, about two "
                     "in three rare variants at such positions were artefacts of this kind."))),
    ("clinvar_benign_no_criteria", ("[[clinvar|ClinVar]] 中有人把它报为良性，但没有说明依据。",
                                    ("Someone in [[clinvar|ClinVar]] reported it as benign, but without giving the "
                                    "evidence."))),
    ("lof_constrained_gene", ("支持“少一份就可能致病”的主要是人群统计（这个基因的失效变异在人群中明显偏少），而不是病例证据。",
                              ("What supports \"one copy missing can cause disease\" is mainly population statistics "
                              "(variants that disable this gene are clearly rarer in the population than expected), "
                              "not evidence from patients."))),
    ("clingen_hi_little_or_no_evidence", ("ClinGen 评估过这个基因：少一份正常拷贝就致病的证据很少或没有。",
                                          ("ClinGen has assessed this gene: there is little or no evidence that missing "
                                          "one normal copy causes disease."))),
    # kind inframe (candidates.py, "inframe"): the shares are those of ClinVar's rare in-frame insertions and deletions
    # with two stars or more, measured there; never a chance for this variant
    ("inframe_repeat", (("它落在一段重复序列里。在 [[clinvar|ClinVar]] 有明确结论的罕见同类变异中，落在重复序列里的"
                        "十个里有九个被判为良性；这种位置的插入缺失也更容易测错。"),
                        ("It lies in a stretch of repeated sequence. Among the rare variants of this kind that "
                        "[[clinvar|ClinVar]] has a clear conclusion on, nine in ten of those in repeated sequence were "
                        "classified as benign, and insertions and deletions at such positions are also more often "
                        "miscalled."))),
    ("inframe_repeat_unknown", ("没有重复序列的数据，无法排除它落在重复序列里（在 ClinVar 中，那里的这类变异大多被判为良性）。",
                                ("There are no data on repeated sequence, so it cannot be ruled out that it lies in one "
                                "(in ClinVar, variants of this kind there are mostly classified as benign)."))),
    ("inframe_terminal", ("它在蛋白质的最前端或基因的最后一个[[exon|外显子]]里；在 ClinVar 中，这些位置的同类变异被判为良性的比例明显更高。",
                          ("It is at the very start of the protein or in the gene's last [[exon|exon]]; in ClinVar, "
                          "variants of this kind at these positions are classified as benign clearly more often."))),
    ("inframe_insertion", ("它多出几个氨基酸而不是少了几个；在 ClinVar 中，插入被判为良性的比例比缺失高。",
                           ("It adds amino acids rather than removing them; in ClinVar, insertions are classified as "
                           "benign more often than deletions."))),
    ("inframe_non_canonical_only", ("它只改变这个基因的次要版本（转录本），主要版本不受影响。",
                                    ("It changes only a minor version (transcript) of this gene; the main version is not "
                                    "affected."))),
)  # fmt: skip


SPLICE_CAVEAT = ("剪接预测有漏报也有误报，健康人身上通常也有十来个这样的预测。",
                 ("Splicing predictions both miss effects and over-call them, and a healthy person usually carries ten "
                  "or so such predictions too."))
SPLICE_CONFIRM = ("剪接是否真的被改变，只能用 RNA 检测（看这个基因转写出的 RNA 拼接得对不对）或临床实验室的检测来确认。",
                  ("Whether splicing is really changed can only be confirmed by an RNA test (which checks whether the "
                  "RNA copied from this gene is spliced correctly) or by a clinical laboratory test."))
SPLICE_WHERE = {  # region of `splice_pred`, as a place a reader can picture
    "canonical": ("紧挨着外显子边界", "sits right at an exon boundary"),
    "donor_region": ("靠近外显子边界", "sits near an exon boundary"),
    "acceptor_region": ("靠近外显子边界", "sits near an exon boundary"),
    "exon": ("在外显子中编码蛋白质的部分", "sits in the protein-coding part of an exon"),
    "intron_near": ("在内含子里、离外显子边界几十个碱基以内", "sits in an intron, within a few dozen bases of an exon boundary"),
}  # fmt: skip
SPLICE_CHANGE = {
    "acceptor_gain": ("可能新造出一个剪接位点", "it may create a new splice site"),
    "donor_gain": ("可能新造出一个剪接位点", "it may create a new splice site"),
    "acceptor_loss": ("可能削弱原有的剪接位点", "it may weaken the existing splice site"),
    "donor_loss": ("可能削弱原有的剪接位点", "it may weaken the existing splice site"),
}  # fmt: skip


def _splice_effect(c: dict[str, Any]) -> str:
    score = c.get("splice_score")
    where = T(*SPLICE_WHERE.get(c.get("splice_region") or "", ("在这个基因里", "sits in this gene")))
    change = T(*SPLICE_CHANGE.get(c.get("splice_change") or "", ("可能改变剪接", "it may change splicing")))
    scored = isinstance(score, (int, float))
    return T(f"{where}，[[spliceai|SpliceAI]] 预测它会影响[[splicing|剪接]]（{change}"
             + (f"，打分 {score:.2f}，满分 1" if scored else "") + "）；"
             "剪接一旦被打乱，这一份基因通常做不出正常的蛋白质",
             f"{where}; [[spliceai|SpliceAI]] predicts that it affects [[splicing|splicing]] ({change}"
             + (f", score {score:.2f} out of 1" if scored else "") + "); "
             "once splicing is disrupted, this copy of the gene usually cannot make a normal protein")


# kind inframe (candidates.py, "inframe"): the numbers are that docstring's (six genomes: 1 to 6 such rows per person)
INFRAME_CAVEAT = (("改变蛋白质长度、但不打乱其后遗传密码的变异，是否致病很难预测：没有像 AlphaMissense 那样可靠的预测工具，"
                   "按国际通行的解读标准（ACMG）这样的长度改变本身只算中等强度的证据。健康人通常也带有一到几个这样的变异。"),
                  ("Whether a variant that changes the protein's length without scrambling the genetic code after it "
                  "causes disease is hard to predict: there is no prediction tool as reliable as AlphaMissense, and "
                  "under the widely used interpretation standard (ACMG) such a length change counts only as moderate "
                  "evidence on its own. A healthy person usually carries one to a few such variants too."))
INFRAME_CONFIRM = ("这类变异是否致病，通常要靠家人的检测结果（看它是否随疾病在家族中出现）或蛋白质功能实验来判断，单凭测序看不出来。",
                   ("Whether a variant of this kind causes disease usually takes family members' test results (whether it "
                   "travels with the disease in the family) or a laboratory test of the protein's function; sequencing "
                   "alone cannot tell."))


def _inframe_effect(c: dict[str, Any]) -> str:
    change, n = c.get("inframe_change"), c.get("inframe_aa")
    if change == "stop_lost":
        return T("破坏了蛋白质的终止密码子，蛋白质会多出一段，直到遇到下一个终止信号",
                 "damages the protein's stop codon, so the protein runs on until it reaches the next stop signal")
    if change in ("deletion", "insertion") and isinstance(n, int):
        if change == "deletion":
            return T(f"会让蛋白质少掉 {n} 个氨基酸，但其后的遗传密码不受影响（不移码）",
                     f"would remove {plural(n, 'amino acid', 'amino acids')} from the protein, while the genetic code "
                     "after it stays in step (no frameshift)")
        return T(f"会在蛋白质中多加 {n} 个氨基酸，但其后的遗传密码不受影响（不移码）",
                 f"would add {plural(n, 'amino acid', 'amino acids')} to the protein, while the genetic code after it "
                 "stays in step (no frameshift)")
    return T("会改变蛋白质的长度，但其后的遗传密码不受影响（不移码）",
             "would change the length of the protein, while the genetic code after it stays in step (no frameshift)")


# kind uorf (candidates.py, "uorf"; utr5.py). Wording rule in the docstring: never "harmful", never that this variant
# lowers the protein; what is said of protein amounts is said of some genes.
UTR5_PLACE = ("位于基因编码序列开始之前的一段（[[utr5|5′ 非翻译区]]）",
              "lies in the stretch before the start of the gene's coding sequence (the [[utr5|5′ untranslated region]])")
UORF_EFFECT = {  # candidates uorf_effect -> what it does, after UTR5_PLACE
    "uaug_oorf": ("在那里新造出一个起始信号；核糖体可能从这里开始，错开原来的读码读进编码序列",
                  ("and creates a new start signal there; ribosomes may start there and read into the coding sequence "
                   "out of frame")),
    "uaug_extension": ("在那里新造出一个起始信号；核糖体可能从这里开始，按原来的读码读进编码序列，在蛋白质前端多加一段",
                       ("and creates a new start signal there; ribosomes may start there and read into the coding "
                        "sequence in frame, adding a stretch to the front of the protein")),
    "ustop_oorf": ("去掉了那里一段上游小阅读框的终止信号；从这段小阅读框开始的核糖体，可能一直读进编码序列，而且读码错开",
                   ("and removes the stop of a small upstream reading frame there; ribosomes that start in that small "
                    "frame may now read on into the coding sequence out of frame")),
    "ustop_extension": (("去掉了那里一段上游小阅读框的终止信号；从这段小阅读框开始的核糖体，可能一直读进编码序列，"
                         "在蛋白质前端多加一段"),
                        ("and removes the stop of a small upstream reading frame there; ribosomes that start in that "
                         "small frame may now read on into the coding sequence, adding a stretch to the front of the "
                         "protein")),
}  # fmt: skip
UORF_MEAN = (("在一些基因里，这样的上游起始会让正常蛋白质的量变少；已知这类变化只在少数基因中致病，"
              "这一个是否如此，从数据中看不出来。"),
             ("In some genes such an upstream start lowers the amount of normal protein; changes of this kind are known "
              "to cause disease in only a few genes, and whether this one does cannot be told from the data."))
UORF_CONFIRM = (("这类变异是否致病，只有临床实验室结合功能实验（例如测这个基因做出的蛋白质有多少）或家人的检测结果才能确认，"
                 "单凭测序看不出来。"),
                ("Whether a variant of this kind causes disease can be confirmed only by a clinical laboratory, with a "
                 "functional test (for example, measuring how much protein the gene makes) or family members' test "
                 "results; sequencing alone cannot tell."))


def _uorf_effect(c: dict[str, Any]) -> str:
    place = T(*UTR5_PLACE)
    what = UORF_EFFECT.get(c.get("uorf_effect") or "")
    if what is None:
        return T(f"{place}，可能改变核糖体开始读的位置", f"{place}, and may change where ribosomes start reading")
    return T(f"{place}，{what[0]}", f"{place}, {what[1]}")


def _lead_item(c: dict[str, Any]) -> dict[str, Any]:
    gene_id = c.get("gene") or keep("未注明基因")  # the item's id, the same in both languages
    gene = c.get("gene") or T("未注明基因", "Gene not given")
    pattern, reasons = c.get("pattern"), c.get("reasons") or []
    terms = set((c.get("consequence") or "").split("&"))
    lof = c.get("kind") == "lof"
    splice = c.get("kind") == "splice"
    inframe = c.get("kind") == "inframe"
    uorf = c.get("kind") == "uorf"
    if lof:
        # a named consequence is said, then what it does; with none, only what it does
        named = next((LOF_EFFECT[t] for t in LOF_EFFECT if t in terms), None)
        loss = T(*LOF_LOSS)
        effect = T(f"{named[0]}，{loss}", f"{named[1]}, and {loss}") if named else loss
        short, shorts = T("可能使基因失效", "may disable the gene"), T("可能使基因失效", "may disable the gene")
    elif splice:
        effect = _splice_effect(c)
        short, shorts = T("可能影响剪接", "may affect splicing"), T("可能影响剪接", "may affect splicing")
    elif inframe:
        effect = _inframe_effect(c)
        short = T("改变蛋白质长度", "changes the protein's length")
        shorts = T("改变蛋白质长度", "change the protein's length")
    elif uorf:
        effect = _uorf_effect(c)
        if (c.get("uorf_effect") or "").startswith("ustop"):
            short = T("去掉上游小阅读框终止信号", "removes the stop of a small upstream reading frame")
            shorts = T("去掉上游小阅读框终止信号", "remove the stop of a small upstream reading frame")
        else:
            short = T("在编码序列之前多出起始信号", "adds a start signal before the coding sequence")
            shorts = T("在编码序列之前多出起始信号", "add a start signal before the coding sequence")
    else:
        score = c.get("am_score")
        scored = isinstance(score, (int, float))
        effect = T("会改变蛋白质中的一个氨基酸，[[alphamissense|AlphaMissense]] 预测这种改变可能有害"
                   + (f"（打分 {score:.2f}，满分 1）" if scored else ""),
                   "changes one amino acid in the protein, and [[alphamissense|AlphaMissense]] predicts that this "
                   "change may be harmful" + (f" (score {score:.2f} out of 1)" if scored else ""))
        short, shorts = T("预测有害", "is predicted to be harmful"), T("预测有害", "are predicted to be harmful")
    diseases = c.get("diseases") or []
    n_dis = c.get("n_diseases") or len(diseases)
    dis = diseases[0] if diseases else None
    dis_text = (T(f"{dis}" + (f" 等 {n_dis} 种疾病" if n_dis > 1 else ""),
                  f"{dis}" + (f" and other diseases, {n_dis} in all" if n_dis > 1 else ""))
                if dis else T("已知的遗传病", "a known inherited disease"))
    moi = [m for m in (c.get("moi") or "").split(",") if m]
    moi_text = _and(_moi(m) for m in moi)
    sig = c.get("clinvar_sig")
    cv = (T("[[clinvar|ClinVar]] 中有人提交过它，结论是[[vus|意义不明]]",
            "Someone has submitted it to [[clinvar|ClinVar]], with the conclusion [[vus|of uncertain significance]]")
          if sig == "VUS"
          else T("[[clinvar|ClinVar]] 中对它的分类有分歧", "The classifications of it in [[clinvar|ClinVar]] disagree")
          if sig == "conflicting"
          else T("[[clinvar|ClinVar]] 中没有它的致病分类", "[[clinvar|ClinVar]] has no disease-causing classification for it"))  # fmt: skip
    copies_pair = {"het": ("一份", "one copy"), "hom": ("两份", "two copies"),
                   "hemi": ("一份（该区域只有一份拷贝）", "one copy (this region has only one copy)"),
                   "het_alt": ("一份", "one copy")}.get(c.get("zygosity") or "")  # fmt: skip
    copies = T(*copies_pair) if copies_pair else ""

    if pattern == "biallelic":
        title = T(f"{gene} 基因：两份拷贝都带有{short}的罕见变异", f"{gene}: both copies carry a rare variant that {short}")
        mean = [T("这种病是[[recessive|隐性遗传]]的，两份拷贝都受影响符合发病的条件，前提是预测正确。",
                  "This disease is [[recessive|recessive]], and both copies being affected fits the conditions for the "
                  "disease, provided that the prediction is right.")]
    elif pattern == "two_hits_phase_unknown":
        title = T(f"{gene} 基因：两个{short}的罕见变异，是否在同一份拷贝上未知",
                  f"{gene}: two rare variants that {shorts}; whether they are on the same copy is unknown")
        mean = [T("这种病是[[recessive|隐性遗传]]的：如果两个变异分别在两份拷贝上，就符合发病条件；如果在同一份拷贝上，"
                  "你只是[[carrier|携带者]]。这份数据分不清是哪一种（[[phase|相位]]未知）。",
                  "This disease is [[recessive|recessive]]: if the two variants are on different copies, that fits the "
                  "conditions for the disease; if they are on the same copy, you are only a [[carrier|carrier]]. These "
                  "data cannot tell which (the [[phase|phase]] is unknown).")]
        if "second_hit_is_clinvar_plp" in reasons:
            mean.append(T("另一个变异是 ClinVar 已收录的致病变异，见临床筛查的结果。",
                          "The other variant is a disease-causing variant that ClinVar lists; see the results of the "
                          "clinical screen."))
        if "second_hit_is_mild_allele" in reasons:
            mean.append(T(*MILD_SECOND_HIT))
    elif pattern == "dominant_or_carrier":
        title = T(f"{gene} 基因：一个{short}的罕见变异，含义取决于具体疾病",
                  f"{gene}: one rare variant that {short}; what it means depends on the disease")
        mean = [T("这个基因相关的疾病有[[dominant|显性]]和[[recessive|隐性]]两种遗传方式：如果对应的是隐性的那种，"
                  "你只是[[carrier|携带者]]，通常不受影响。",
                  "The diseases linked to this gene are inherited in two ways, [[dominant|dominant]] and "
                  "[[recessive|recessive]]: if this is the recessive kind, you are only a [[carrier|carrier]] and "
                  "usually not affected.")]
    else:
        title = T(f"{gene} 基因：一个{short}的罕见变异", f"{gene}: one rare variant that {short}")
        if (lof or splice or uorf) and "lof_mechanism_established" in reasons:
            mean = [T("已知这个基因少一份正常拷贝就可能致病，所以这类变异值得专业人员看一看。",
                      "Missing one normal copy of this gene is known to be able to cause disease, so a variant of this "
                      "kind is worth a specialist's look.")]
        elif lof or splice or uorf:
            mean = [T("有一些证据表明这个基因少一份正常拷贝可能致病，但还没有定论。",
                      "There is some evidence that missing one normal copy of this gene may cause disease, but it is "
                      "not settled.")]
        elif inframe:
            mean = [T("只有当这样的长度改变真的损害了蛋白质的功能，它才可能致病，而这一点目前无法可靠地预测。",
                      "It can cause disease only if such a length change really damages the protein's function, and "
                      "that cannot be reliably predicted at present.")]
        else:
            mean = [T("单个氨基酸的改变是否致病，计算机预测的准确度有限。",
                      "Computer predictions of whether a single amino-acid change causes disease have limited "
                      "accuracy.")]
    if splice:
        mean.append(T(*SPLICE_CAVEAT))
    if inframe:
        mean.append(T(*INFRAME_CAVEAT))
    if uorf:
        mean.append(T(*UORF_MEAN))
    means = _sentences(*mean)
    moi_zh = f"（{moi_text}）" if moi_text else ""
    moi_en = f" ({moi_text})" if moi_text else ""
    carry = (T(f"你携带{copies} {gene} 基因中的一个罕见变异，它{effect}。",
               f"You carry {copies} of a rare variant in {gene}, which {effect}.") if copies else
             T(f"你携带 {gene} 基因中的一个罕见变异，它{effect}。", f"You carry a rare variant in {gene}, which {effect}."))
    verdict = (T("所以它是否有害没有定论", "so whether it is harmful is not settled") if inframe else
               T("所以它对蛋白质有没有影响没有定论", "so whether it affects the protein is not settled") if uorf else
               T("所以“有害”只是预测", "so \"harmful\" is only a prediction"))
    what = T(f"{carry}{gene} 与{_sp(dis_text)}有关" + moi_zh + f"。{cv}，{verdict}，"
             f"没有实验室或专家给它下过结论。{means}如果你和家人都没有相关的症状，这条线索的实际意义通常很小。",
             f"{carry} {gene} is linked to {dis_text}" + moi_en + f". {cv}, {verdict}: no "
             f"laboratory or expert has reached a conclusion on it. {means} If neither you nor your family have "
             "related symptoms, this lead usually means little in practice.")
    trusted = c.get("trusted_call") is not False
    gk = (T("这个变异是直接测到的，检测质量达标", "This variant was measured directly, and its call quality meets the standard")
          if trusted else T("这个变异的检测质量不足，需要复核", "The call quality of this variant is not sufficient and "
                                                               "needs to be confirmed"))
    caveats: list[str] = []
    for prefix, pair in LEAD_CAVEATS:
        text = T(*pair)
        if any(r == prefix or r.startswith(prefix + ":") for r in reasons) and text not in caveats:
            caveats.append(text)
    variant = f"{c['chrom']}:{c['pos']} {c['ref']}>{c['alt']}"
    q = f"/variant?chrom={c['chrom']}&pos={c['pos']}&ref={c['ref']}&alt={c['alt']}"
    freq = _freq_sentence(c)
    return {
        "id": f"candidate:{gene_id}:{variant}",
        "kind": "candidate",
        "section": "leads",
        "tier": c.get("tier"),
        "title": title,
        "what": what,
        "sure": (T(f"{gk}；但它是否影响剪接只是计算机预测，只有 RNA 检测或临床实验室的检测能确认，所以只算"
                   f"[[confidence_hint|线索]]。{freq}",
                   f"{gk}; but whether it affects splicing is only a computer prediction that only an RNA test or a "
                   f"clinical laboratory test can confirm, so it counts only as [[confidence_hint|a hint]]. {freq}")
                 if splice else
                 T(f"{gk}；但蛋白质少了或多了一段会不会影响它的功能，没有可靠的预测，所以只算[[confidence_hint|线索]]。{freq}",
                   f"{gk}; but whether a protein that is shorter or longer by a stretch still works cannot be reliably "
                   f"predicted, so it counts only as [[confidence_hint|a hint]]. {freq}")
                 if inframe else
                 T(f"{gk}；但核糖体是否真的会从这里开始、正常蛋白质的量会不会因此改变，数据里看不出来，所以只算"
                   f"[[confidence_hint|线索]]。{freq}",
                   f"{gk}; but whether ribosomes really start there, and whether the amount of normal protein changes "
                   f"as a result, cannot be told from the data, so it counts only as [[confidence_hint|a hint]]. {freq}")
                 if uorf else
                 T(f"{gk}；但它是否有害只是计算机预测，所以只算[[confidence_hint|线索]]。{freq}",
                   f"{gk}; but whether it is harmful is only a computer prediction, so it counts only as "
                   f"[[confidence_hint|a hint]]. {freq}")),
        "confidence": "hint",
        "todo": _sentences(T(*LEAD_TODO), T(*SPLICE_CONFIRM) if splice else T(*INFRAME_CONFIRM) if inframe else
                           T(*UORF_CONFIRM) if uorf else ""),
        "caveats": caveats,
        "sensitive": False,
        "facts": {"gene": c.get("gene"), "condition": dis, "variant": variant, "rsid": c.get("rsid"),
                  "consequence": c.get("consequence"), "copies": copies or None, "clinvar_sig": sig,
                  **({"splice_score": c.get("splice_score"), "splice_region": c.get("splice_region")} if splice else {}),
                  **({"inframe_change": c.get("inframe_change"), "inframe_aa": c.get("inframe_aa")} if inframe else {}),
                  **({"uorf_effect": c.get("uorf_effect"), "uorf_kozak": c.get("uorf_kozak"),
                      "uorf_distance": c.get("uorf_distance")} if uorf else {})},
        "links": [_link("/leads", T("罕见变异线索页", "Rare-variant leads page")),
                  *([_link(f"/gene/{c['gene']}", T(f"{c['gene']} 基因页", f"{c['gene']} gene page"))] if c.get("gene") else []),
                  _link(q, T("位点详情", "Site details"))],
    }  # fmt: skip


def _leads_run_part(con, sample: str, key: str) -> dict[str, Any] | None:
    """One part of the sample's leads run (`details.<key>` of `candidates_<id>`), or None when that part was not
    assessed or the run predates it."""
    if not has_table(con, "sources") or "details" not in {r[0] for r in con.execute("DESCRIBE sources").fetchall()}:
        return None
    row = con.execute("SELECT details FROM sources WHERE name = ?", [f"candidates_{sample}"]).fetchone()
    if not row or not row[0]:
        return None
    details = json.loads(row[0]) if isinstance(row[0], str) else row[0]
    part = (details or {}).get(key) or {}
    return part if part.get("assessed") else None


def _splice_state(con, sample: str) -> dict[str, Any] | None:
    """The splice-prediction part of the sample's leads run, or None when it was not assessed (table `splice_pred`
    missing when the leads ran, or a run from before the splice rule)."""
    return _leads_run_part(con, sample, "splice")


def _inframe_state(con, sample: str) -> dict[str, Any] | None:
    """The in-frame part of the sample's leads run, or None for a run from before the in-frame rule (in-frame
    insertions and deletions were then not assessed)."""
    return _leads_run_part(con, sample, "inframe")


def _uorf_state(con, sample: str) -> dict[str, Any] | None:
    """The 5' UTR part of the sample's leads run (kind uorf), or None when it was not assessed (gene models, FASTA or
    samtools missing when the leads ran, or a run from before the rule)."""
    return _leads_run_part(con, sample, "uorf")


def _leads_scope(splice: dict[str, Any] | None, inframe: dict[str, Any] | None,
                 uorf: dict[str, Any] | None = None) -> str:
    """What the leads looked at and what they did not: the splice predictions, the in-frame rule and the 5' UTR rule
    each by whether the run read them."""
    if splice:
        min_score = f"{splice['min_score']:.1f}"
        looked = T("只看了[[callable|可评估区域]]内的小变异：“使基因失效”的变异、AlphaMissense 认为有害的错义变异，"
                   "以及 [[spliceai|SpliceAI]]（在本机运行）预测会影响[[splicing|剪接]]的罕见变异"
                   f"（打分 {min_score} 以上）。剪接预测只看外显子边界附近：内含子里离边界 50 个碱基以内的，"
                   "和外显子中编码蛋白质的部分；内含子深处、外显子中不编码蛋白质的部分和只有一个外显子的基因没有评估。",
                   "Only small variants within the [[callable|callable regions]] were looked at: variants that "
                   "\"disable the gene\", missense variants that AlphaMissense considers harmful, and rare variants that "
                   "[[spliceai|SpliceAI]] (run on this computer) predicts to affect [[splicing|splicing]] (score "
                   f"{min_score} or above). The splicing prediction looks only near exon boundaries: in an intron within "
                   "50 bases of the boundary, and in the protein-coding part of an exon; variants deep inside an intron, "
                   "in the parts of an exon that do not code for protein, and in genes with only one exon were not "
                   "assessed.")
    else:
        looked = T("只看了[[callable|可评估区域]]内的小变异：“使基因失效”的变异和 AlphaMissense 认为有害的错义变异；"
                   "外显子两端各两个碱基以外可能影响[[splicing|剪接]]的变异没有评估（剪接预测没有运行）。",
                   "Only small variants within the [[callable|callable regions]] were looked at: variants that "
                   "\"disable the gene\" and missense variants that AlphaMissense considers harmful; variants beyond "
                   "the two bases at each end of an exon that may affect [[splicing|splicing]] were not assessed (the "
                   "splicing prediction was not run).")
    if inframe:
        length = T("改变蛋白质长度、但不打乱读码的插入缺失（以及使终止密码子失效的变异）也看了，但没有可靠的预测工具，"
                   "最多只列为“值得留意的线索”；落在重复序列里或靠近蛋白质两端的，在 ClinVar 中大多是良性的，会再降级。"
                   "同时替换碱基又改变长度的复杂插入缺失没有评估。",
                   "Insertions and deletions that change the protein's length without shifting the reading frame (and "
                   "variants that remove the stop codon) were looked at too, but with no reliable prediction tool they "
                   "go no higher than \"A lead worth a look\"; those in repeated sequence or near the ends of the "
                   "protein, mostly benign in ClinVar, go lower. Complex insertion-deletions that replace bases and "
                   "change the length at once were not assessed.")
    else:
        length = ""
    start = (T("基因编码序列开始之前的一段（[[utr5|5′ 非翻译区]]）里，新造出上游起始信号、或去掉一段上游小阅读框终止信号的"
               "罕见变异也看了（只看每个基因的主要版本），最多只列为“值得留意的线索”。",
               "Rare variants in the stretch before the start of a gene's coding sequence (the [[utr5|5′ untranslated "
               "region]]) that create an upstream start signal, or remove the stop of a small upstream reading frame, "
               "were looked at too (on each gene's main version only); they go no higher than \"A lead worth a "
               "look\".")
             if uorf else "")
    regulation = (T("其他影响基因调控的变异", "Other variants that affect gene regulation") if uorf else
                  T("影响基因调控的变异", "Variants that affect gene regulation"))
    rest = (T(f"{regulation}和大片段变化都不在其中。", f"{regulation} and large changes are not included.") if inframe else
            T(f"{regulation}、不改变读码的插入缺失和大片段变化都不在其中。",
              f"{regulation}, insertions and deletions that keep the reading frame, and large changes are not "
              "included."))  # fmt: skip
    low = (T("剪接预测打分低只说明“没有预测到影响”，不等于剪接一定正常。",
             "A low splicing score only means \"no effect predicted\", not that splicing is certainly normal.")
           if splice else "")
    return _sentences(looked, length, start, rest, low)


def _leads_part(con, sample: str, module: dict[str, Any]) -> dict[str, Any]:
    if not module["ran"]:
        return {"status": "not_run", "text": T(*NOT_RUN), "command": f"uv run genomemo candidates run {sample}"}
    rows = _rows(con, "SELECT * FROM candidates WHERE sample = ?", [sample]) if module["n_rows"] else []
    rows = _with_allele_numbers(con, rows)
    order = ["lead", "look", "carrier", "check", "weak"]
    kinds = ["lof", "missense", "splice", "inframe", "uorf"]
    rows.sort(key=lambda r: (order.index(r["tier"]) if r.get("tier") in order else 99,
                             kinds.index(r["kind"]) if r.get("kind") in kinds else 9,
                             r.get("af_max") or 0, r.get("gene") or "", r.get("pos") or 0))  # fmt: skip
    counts = {t: sum(r.get("tier") == t for r in rows) for t in order}
    splice = _splice_state(con, sample)
    inframe = _inframe_state(con, sample)
    uorf = _uorf_state(con, sample)
    shown = [r for r in rows if r.get("tier") in ("lead", "look")]
    items = [_lead_item(r) for r in shown[:LEADS_TOP_N]]
    parts = []
    if counts["lead"] + counts["look"] > len(items):
        more = counts["lead"] + counts["look"] - len(items)
        parts.append(T(f"{more} 条同类线索", plural(more, "similar lead", "similar leads")))
    if counts["carrier"]:
        parts.append(T(f"{counts['carrier']} 条只是隐性遗传病的[[carrier|携带者]]状态",
                       f"{plural(counts['carrier'], 'lead', 'leads')} giving only [[carrier|carrier]] status for a "
                       "recessive disease"))
    if counts["check"]:
        parts.append(T(f"{counts['check']} 条检测质量不足、需要复核",
                       f"{plural(counts['check'], 'lead', 'leads')} whose call quality is not sufficient and needs to "
                       "be confirmed"))
    if counts["weak"]:
        parts.append(T(f"{counts['weak']} 条证据薄弱", f"{plural(counts['weak'], 'lead', 'leads')} with weak evidence"))
    listed = _join(parts, "，", "; ")
    rest = (T("此外还有 " + listed + "，见罕见变异线索页。",
              "In addition: " + listed + ". See the Rare-variant leads page.") if parts else "")
    return {
        "status": "ok", "items": items, "counts": counts, "total": len(rows), "rest": rest,
        "intro": T("[[clinvar|ClinVar]] 只收录已经被报道过的变异。这一节按计算机预测，补充列出 ClinVar 没有判定为致病、"
                   "但可能使蛋白质失去功能的罕见变异，而且只看已知与疾病有关的基因。它们是线索，不是诊断："
                   "健康人通常也会带有几个这样的变异。",
                   "[[clinvar|ClinVar]] lists only variants that have already been reported. Based on computer "
                   "predictions, this section adds rare variants that ClinVar has not classified as disease-causing but "
                   "that may stop a protein from working, and it looks only at genes known to be linked to disease. "
                   "They are leads, not a diagnosis: healthy people usually carry a few such variants too."),
        "scope": _leads_scope(splice, inframe, uorf),
        "splice": splice,
        "inframe": inframe,
        "uorf": uorf,
        "empty": T("在能评估的范围内，没有找到值得留意的这类线索。这不等于没有风险。",
                   "Nothing found in what could be assessed: no lead of this kind that is worth a look. This does not "
                   "mean there is no risk."),
        "links": [_link("/leads", T("罕见变异线索页", "Rare-variant leads page"))],
    }  # fmt: skip


# --------------------------------------------------------------------------- structural-variant leads

SV_LEADS_TOP_N = 2
SV_DETECTION = (("短读长测序找大片段变化的能力有限：在公开基因组的验证中，可信的调用只找到了 300 个碱基到 1 万个碱基的"
                "真实缺失的大约三分之二，1 万个碱基以上的约三分之一，插入不到四成。"),
                ("Short-read sequencing is limited at finding large DNA changes: in the validation on public genomes, "
                "the confident calls found only about two thirds of the real deletions of 300 to 10,000 bases, about "
                "one third of those over 10,000 bases, and fewer than four in ten insertions."))  # fmt: skip
SV_CONFIRM = ("如果要确认，临床实验室可以用染色体微阵列（CMA）、MLPA 或长读长测序复核。",
              ("To confirm it, a clinical laboratory can use a chromosomal microarray (CMA), MLPA or long-read "
              "sequencing."))
SV_EFFECT = {
    "whole_gene": ("整个基因都在缺失的范围内", "the whole gene lies within the deletion"),
    "frameshift": ("缺掉的外显子会打乱其后的遗传密码（移码），预计会使这一份基因失去功能",
                   ("the missing exons would scramble the genetic code after them (a frameshift), which is expected to "
                   "make this copy of the gene lose its function")),
    "most_of_coding": ("缺掉了编码蛋白质的大部分序列，预计会使这一份基因失去功能",
                       ("most of the sequence that codes for the protein is missing, which is expected to make this copy "
                       "of the gene lose its function")),
    "cds_start_removed": ("缺掉了蛋白质的起始部分，预计会使这一份基因失去功能",
                          ("the start of the protein is missing, which is expected to make this copy of the gene lose "
                          "its function")),
    "in_frame": ("只缺了一个或几个[[exon|外显子]]，而且不打乱其后的遗传密码，蛋白质可能仍保留部分功能",
                 ("only one or a few [[exon|exons]] are missing, without scrambling the genetic code after them, so the "
                 "protein may keep part of its function")),
    "cds_end_removed": ("缺掉的是基因的末端，蛋白质可能只是短了一截",
                        "what is missing is the end of the gene, so the protein may only be somewhat shorter"),
    "frame_unknown": ("缺失的一端落在[[exon|外显子]]里，是否打乱其后的遗传密码无法判断",
                      ("one end of the deletion lies inside an [[exon|exon]], and whether it scrambles the genetic code "
                      "after it cannot be told")),
    "insertion": ("一段插入的 DNA 落在基因编码蛋白质的序列里，可能打断这个基因",
                  "a stretch of inserted DNA lies in the sequence that codes for the protein and may break the gene"),
    "whole_gene_duplicated": ("整个基因多了一份", "the whole gene has one extra copy"),
    "region": ("这段染色体上的多个基因都受影响", "several genes on this stretch of chromosome are affected"),
}  # fmt: skip
SV_CAVEATS = (  # (reason code prefix, plain wording)
    ("in_frame", ("缺失不打乱读码，蛋白质可能仍有部分功能，影响可能比预测的小。",
                  ("The deletion keeps the reading frame, so the protein may still have part of its function, and the "
                  "effect may be smaller than predicted."))),
    ("cds_end_removed", ("缺的是基因末端，影响可能比预测的小。",
                         "What is missing is the end of the gene; the effect may be smaller than predicted.")),
    ("last_exon_only", ("缺的只是最后一个外显子，细胞可能仍然能做出大部分蛋白质。",
                        "Only the last exon is missing; the cell may still be able to make most of the protein.")),
    ("frame_unknown", ("缺失的边界落在外显子里，是否打乱读码无法判断。",
                       ("An edge of the deletion lies inside an exon; whether it disrupts the reading frame cannot be "
                       "told."))),
    ("insertion_effect_uncertain", ("插入是否真的破坏基因，比缺失更难判断；而且插入的长度和内容只能部分读出。",
                                    ("Whether an insertion really breaks the gene is harder to judge than for a "
                                    "deletion, and the length and content of the insertion can be read only in "
                                    "part."))),
    ("insertion_zygosity_uncertain", ("插入写成“两份拷贝都有”时常常不准：验证中约十分之一到四分之一其实只在一份拷贝上。",
                                      ("When an insertion is written as \"on both copies\", this is often wrong: in the "
                                      "validation, about one in ten to one in four were in fact on only one copy."))),
    ("population_homozygotes", ("人群数据库里有人两份拷贝都带有这个变化，说明它未必致病。",
                                ("Someone in the population databases carries this change on both copies, which "
                                "suggests that it may not cause disease."))),
    ("pseudogene_or_cnv_gene", ("这个基因有几乎相同的“复制品”，短读长测序在这里容易出错。",
                                ("This gene has a near-identical \"copy\" elsewhere, and short-read sequencing easily "
                                "goes wrong here."))),
    ("not_in_population_sets", (("两个人群数据库里都没有找到同样的变化。这不说明它罕见：每个人都有约 3,200 个可信的结构变异"
                                "在两个数据库里都找不到，其中有常见变化被写成了不同的边界，也有检测假象。"),
                                ("Neither population database holds the same change. This does not mean that it is "
                                "rare: everyone has about 3,200 confident structural variants that neither database "
                                "holds, among them common changes written with different edges, and testing "
                                "artefacts."))),
    ("common_site_nearby", ("紧挨着它有一个大小相近、在人群中常见的同类变化，它很可能就是那个常见变化，只是边界写得不同。",
                            ("Right next to it there is a change of the same kind and of similar size that is common in "
                            "the population; it is very likely that common change, written with different edges."))),
    ("low_gq", ("检测软件对这个调用的把握不高：这类调用在验证中大约八个里有一个不是真的。",
                ("The calling software is not very confident about this call: in the validation, about one in eight "
                "such calls was not real."))),
    ("ends_in_segdup", ("它的两端都落在基因组的重复片段里，读段容易放错位置：这类调用在验证中大约七个里有一个不是真的。",
                        ("Both of its ends lie in duplicated segments of the genome, where reads are easily put in the "
                        "wrong place: in the validation, about one in seven such calls was not real."))),
    ("zygosity_unknown", ("文件没有说明是一份还是两份拷贝缺失，这里按一份处理。",
                          "The file does not say whether one copy or two are missing; here it is treated as one.")),
    ("second_hit_inside_deletion", (("那个小变异正好位于缺失的范围内。变异列表把它写成“两份拷贝都有”，但缺失的那一份上没有这段 DNA，"
                                    "所以它只可能在剩下的一份上；前提是两个调用都正确。"),
                                    ("That small variant lies right inside the deletion. The variant list (VCF) writes "
                                    "it as \"on both copies\", but the deleted copy lacks this stretch of DNA, so it can "
                                    "only be on the copy that is left, provided that both calls are right."))),
    ("small_variant_inside_deletion", (("缺失范围内有一个小变异被写成“两份拷贝都有”：缺失的那一份上没有这段 DNA，"
                                       "它实际上只有一份。"),
                                       ("A small variant inside the deletion is written as \"on both copies\": the "
                                       "deleted copy lacks this stretch of DNA, so there is in fact only one copy of "
                                       "it."))),
    ("region_seen_in_population", (("这个区域的同样变化在健康成年人中也能见到：这类区域的[[penetrance|外显率]]较低，"
                                   "多数携带者没有症状。"),
                                   ("The same change in this region is also seen in healthy adults: the "
                                   "[[penetrance|penetrance]] of such regions is low, and most carriers have no "
                                   "symptoms."))),
    ("lof_constrained_gene", ("支持“少一份就可能致病”的主要是人群统计（这个基因的失效变异在人群中明显偏少），而不是病例证据。",
                              ("What supports \"one copy missing can cause disease\" is mainly population statistics "
                              "(variants that disable this gene are clearly rarer in the population than expected), "
                              "not evidence from patients."))),
    ("clingen_hi_little_or_no_evidence", ("ClinGen 评估过这个基因：少一份正常拷贝就致病的证据很少或没有。",
                                          ("ClinGen has assessed this gene: there is little or no evidence that missing "
                                          "one normal copy causes disease."))),
)  # fmt: skip
SV_SUPPORT = {"both_callers": ("两种独立的检测方法（读段断点和测序深度）都看到了它",
                               ("two independent detection methods (breakpoints in the reads and sequencing depth) both "
                               "saw it")),
              "breakpoints_only": ("只有一种检测方法（读段断点）看到了它",
                                   "only one detection method (breakpoints in the reads) saw it"),
              "depth_only": ("只有一种检测方法（测序深度）看到了它", "only one detection method (sequencing depth) saw it")}  # fmt: skip


def _size_text(n: int | None) -> str:
    if not n:
        return T("长度不明", "length unknown")
    if n >= 10_000:  # Chinese counts in 万 (10,000): 25,000 bases = 2.5 万, 2,000,000 = 200 万
        w = n / 10_000
        # the same rounding in both languages, written out in English: the figures differ by the unit (万 = 10,000)
        if w < 100:
            return T(f"约 {w:.1f} 万个碱基".replace(".0 ", " "), f"about {round(round(w, 1) * 10_000):,} bases",
                     numbers=False)
        return T(f"约 {round(w):,} 万个碱基", f"about {round(w) * 10_000:,} bases", numbers=False)
    return T(f"约 {n:,} 个碱基", f"about {n:,} bases")


def _sv_freq_sentence(r: dict[str, Any]) -> str:
    if r.get("freq_basis") == "matched" and r.get("af_max") is not None:
        af = r["af_max"]
        rate = (T(f"约 {_pct(af, 2)}", f"about {_pct(af, 2)}") if af >= 0.001
                else T(f"约 1/{round(1 / af, -2):,.0f}", f"about 1 in {round(1 / af, -2):,.0f}") if af > 0
                else T("极低", "extremely low"))
        return T(f"在人群数据库（gnomAD-SV、1000 Genomes）中，同样的变化频率{rate}（取两库中较高的那个，含东亚人群）。",
                 f"In the population databases (gnomAD-SV, 1000 Genomes), the frequency of the same change is {rate} "
                 "(the higher of the two databases, East Asian populations included).")
    if r.get("freq_basis") == "matched_without_frequency":
        return T("人群数据库里有同样的变化，但没有给出频率。", "The population databases hold the same change but give no frequency.")
    return T("两个人群数据库里都没有找到同样的变化；这不说明它罕见。",
             "Neither population database holds the same change; this does not mean that it is rare.")


def _sv_lead_item(r: dict[str, Any]) -> dict[str, Any]:
    genes = list(r.get("genes") or [])
    gene = r.get("gene") or (genes[0] if genes else None)
    region = r.get("region")
    pattern, reasons, svtype = r.get("pattern"), list(r.get("reasons") or []), r.get("svtype")
    name = region if pattern in ("region_deletion", "region_duplication") else (gene or T("未注明基因", "Gene not given"))
    others = [g for g in genes if g != gene]
    gene_list = T("、".join(genes[:6]) + (f" 等 {len(genes)} 个基因" if len(genes) > 6 else ""),
                  ", ".join(genes[:6]) + f" and others ({len(genes)} genes in all)" if len(genes) > 6 else _and(genes))
    # ((Chinese, English after one copy), English after two copies)
    change_one, change_two = {
        "DEL": (("缺了一段", "lacks a stretch"), "lack a stretch"),
        "DUP": (("多了一段", "has an extra stretch"), "have an extra stretch"),
        "INS": (("插入了一段 DNA", "has a stretch of DNA inserted"), "have a stretch of DNA inserted"),
    }.get(svtype, (("有一处大片段变化", "has a large change"), "have a large change"))  # fmt: skip
    change = T(*change_one)
    change_both = T(change_one[0], change_two)
    size = _size_text(r.get("svlen"))
    where = f"{r['chrom']}:{r['start_pos']:,}-{r['end_pos']:,}"
    diseases = r.get("diseases") or []
    n_dis = r.get("n_diseases") or len(diseases)
    dis_text = (T(diseases[0] + (f" 等 {n_dis} 种疾病" if n_dis > 1 else ""),
                  diseases[0] + (f" and other diseases, {n_dis} in all" if n_dis > 1 else ""))
                if diseases else T("已知的遗传病", "a known inherited disease"))
    moi = [m for m in (r.get("moi") or "").split(",") if m]
    moi_text = _and(_moi(m) for m in moi)
    mean_extra = ""
    if pattern == "region_deletion":
        title = T(f"{name}：这段染色体少了一份", f"{name}: one copy of this stretch of chromosome is missing")
        mean = T("ClinGen 把这个区域列为“少一份就可能致病”的反复出现的缺失区域，这次的缺失覆盖了它的大部分。",
                 "ClinGen lists this region as a recurrent deletion region where \"one copy missing can cause "
                 "disease\", and this deletion covers most of it.")
    elif pattern == "region_duplication":
        title = T(f"{name}：这段染色体多了一份", f"{name}: this stretch of chromosome has one extra copy")
        mean = T("ClinGen 把这个区域列为“多一份就可能致病”的反复出现的重复区域，这次的重复覆盖了它的大部分。",
                 "ClinGen lists this region as a recurrent duplication region where \"one extra copy can cause "
                 "disease\", and this duplication covers most of it.")
    elif pattern == "triplosensitive":
        title = T(f"{name} 基因：整个基因多了一份", f"{name}: the whole gene has one extra copy")
        mean = T("ClinGen 认为这个基因多一份就可能致病，所以值得专业人员看一看。多出的一份插在哪里，这份数据看不出来。",
                 "ClinGen considers that one extra copy of this gene can cause disease, so it is worth a specialist's "
                 "look. Where the extra copy is inserted cannot be seen in these data.")
    elif pattern == "biallelic":
        title = T(f"{name} 基因：两份拷贝都{change}", f"{name}: both copies {change_both}")
        mean = T("这种病是[[recessive|隐性遗传]]的，两份拷贝都受影响符合发病的条件，前提是这个调用正确。",
                 "This disease is [[recessive|recessive]], and both copies being affected fits the conditions for the "
                 "disease, provided that this call is right.")
    elif pattern == "hemizygous":
        sex_chrom = "Y" if r.get("chrom") == "chrY" else "X"
        title = T(f"{name} 基因（{sex_chrom} 染色体）：唯一的一份拷贝{change}",
                  f"{name} ({sex_chrom} chromosome): the only copy {change}")
        mean = T(f"男性只有一条 {sex_chrom} 染色体，这个基因没有第二份可以替补，前提是这个调用正确。",
                 f"A man has only one {sex_chrom} chromosome, so this gene has no second copy to stand in, provided "
                 "that this call is right.")
    elif pattern == "two_hits_phase_unknown" and any(x.startswith("second_hit_inside_deletion") for x in reasons):
        # The small variant lies in the deleted stretch, so it can only sit on the copy that is left: no phase question.
        title = T(f"{name} 基因：一份拷贝{change}，剩下的一份上另有一个罕见小变异",
                  f"{name}: one copy {change}, and the copy that is left has a rare small variant")
        mean = T("这种病是[[recessive|隐性遗传]]的。那个小变异正好在缺失的范围内，只可能在剩下的那一份拷贝上："
                 "如果两个调用都正确，而且那个小变异确实致病，两份拷贝就都受影响，符合发病的条件。",
                 "This disease is [[recessive|recessive]]. That small variant lies right inside the deletion, so it can "
                 "only be on the copy that is left: if both calls are right and the small variant really causes "
                 "disease, both copies are affected, which fits the conditions for the disease.")
    elif pattern == "two_hits_phase_unknown":
        title = T(f"{name} 基因：一份拷贝{change}，另有一个罕见小变异，是否在同一份拷贝上未知",
                  f"{name}: one copy {change}, and there is also a rare small variant; whether they are on the same "
                  "copy is unknown")
        mean = T("这种病是[[recessive|隐性遗传]]的：如果两处变化分别在两份拷贝上，就符合发病条件；如果在同一份拷贝上，"
                 "你只是[[carrier|携带者]]。这份数据分不清是哪一种（[[phase|相位]]未知）。",
                 "This disease is [[recessive|recessive]]: if the two changes are on different copies, that fits the "
                 "conditions for the disease; if they are on the same copy, you are only a [[carrier|carrier]]. These "
                 "data cannot tell which (the [[phase|phase]] is unknown).")
        if "second_hit_is_clinvar_plp" in reasons:
            mean_extra = T("那个小变异是 ClinVar 已收录的致病变异，见临床筛查的结果。",
                           "That small variant is a disease-causing variant that ClinVar lists; see the results of the "
                           "clinical screen.")
        if "second_hit_is_mild_allele" in reasons:
            mean_extra += T(*MILD_SECOND_HIT)
    elif pattern == "carrier":
        title = T(f"{name} 基因：一份拷贝{change}（可能是携带者）", f"{name}: one copy {change} (possibly a carrier)")
        mean = T("这种病是[[recessive|隐性遗传]]的：只有一份拷贝受影响时，你通常只是[[carrier|携带者]]，自己不受影响。",
                 "This disease is [[recessive|recessive]]: with only one copy affected, you are usually only a "
                 "[[carrier|carrier]] and not affected yourself.")
    elif pattern == "dominant_or_carrier":
        title = T(f"{name} 基因：一份拷贝{change}，含义取决于具体疾病",
                  f"{name}: one copy {change}; what it means depends on the disease")
        mean = T("这个基因相关的疾病有[[dominant|显性]]和[[recessive|隐性]]两种遗传方式：如果对应的是隐性的那种，"
                 "你只是[[carrier|携带者]]，通常不受影响。",
                 "The diseases linked to this gene are inherited in two ways, [[dominant|dominant]] and "
                 "[[recessive|recessive]]: if this is the recessive kind, you are only a [[carrier|carrier]] and "
                 "usually not affected.")
    elif pattern == "x_linked_het":
        title = T(f"{name} 基因（X 染色体）：两份拷贝中的一份{change}", f"{name} (X chromosome): one of the two copies {change}")
        mean = T("这是 X 连锁的基因：女性有两条 X 染色体，另一份通常能部分替补，影响因人而异。",
                 "This is an X-linked gene: a woman has two X chromosomes, and the other copy can usually partly stand "
                 "in; the effect differs from person to person.")
    else:
        title = T(f"{name} 基因：一份拷贝{change}", f"{name}: one copy {change}")
        mean = (T("已知这个基因少一份正常拷贝就可能致病，所以这类变化值得专业人员看一看。",
                  "Missing one normal copy of this gene is known to be able to cause disease, so a change of this kind "
                  "is worth a specialist's look.")
                if r.get("mechanism") == "lof_mechanism_established" else
                T("有一些证据表明这个基因少一份正常拷贝可能致病，但还没有定论。",
                  "There is some evidence that missing one normal copy of this gene may cause disease, but it is not "
                  "settled."))
    mean = _sentences(mean, mean_extra)
    effect = T(*SV_EFFECT.get(r.get("effect") or "", ("影响无法判断", "the effect cannot be told")))
    lost = r.get("copies_lost")
    copies = (T("两份拷贝都", "both of your copies") if lost == "both" else T("唯一的一份拷贝", "your only copy")
              if lost == "only" else T("一份拷贝", "one of your copies"))
    change_here = change_both if lost == "both" else change
    involves = T(f"，波及 {gene_list}", f", involving {gene_list}") if genes else ""
    first = (T(f"在 {where}，你的{copies}{change}（{size}）" + involves + f"：{effect}。",
               f"At {where}, {copies} {change_here} ({size})" + involves + f": {effect}.") if svtype != "DUP" else
             T(f"在 {where}，你多了一段 DNA（{size}）" + involves + f"：{effect}。",
               f"At {where}, you have an extra stretch of DNA ({size})" + involves + f": {effect}."))
    if pattern in ("region_deletion", "region_duplication"):
        second = mean
    else:
        moi_zh = f"（{moi_text}）" if moi_text else ""
        moi_en = f" ({moi_text})" if moi_text else ""
        second = T(f"{gene} 与{_sp(dis_text)}有关" + moi_zh + f"。{mean}", f"{gene} is linked to {dis_text}" + moi_en + f". {mean}")
    third = ""
    if others and pattern not in ("region_deletion", "region_duplication"):
        third = T(f"同一处变化还波及 {'、'.join(others[:5])}" + ("等" if len(others) > 5 else "") + "，见罕见变异线索页。",
                  "The same change also involves " + (", ".join(others[:5]) + " and others" if len(others) > 5
                                                      else _and(others)) + "; see the Rare-variant leads page.")
    what = _sentences(first, second, third, T("如果你和家人都没有相关的症状，这条线索的实际意义通常很小。",
                                              "If neither you nor your family have related symptoms, this lead usually "
                                              "means little in practice."))
    caveats: list[str] = []
    for prefix, pair in SV_CAVEATS:
        text = T(*pair)
        if any(x == prefix or x.startswith(prefix + ":") for x in reasons) and text not in caveats:
            caveats.append(text)
    support = T(*SV_SUPPORT.get(r.get("support") or "", ("检测方法不明", "the detection method is not known")))
    freq = _sv_freq_sentence(r)
    sure = T(f"这处变化来自测序服务商的[[cnv|结构变异]]文件，{support}。短读长测序找大片段变化不如找小变异可靠，"
             f"而且它是否致病只是按规则推断，所以只算[[confidence_hint|线索]]。{freq}",
             f"This change comes from the sequencing provider's [[cnv|structural variant]] file; {support}. Short-read "
             "sequencing finds large changes less reliably than small variants, and whether this one causes disease is "
             f"only inferred by rule, so it counts only as [[confidence_hint|a hint]]. {freq}")
    return {
        "id": f"sv_lead:{r.get('sv_id')}",
        "kind": "sv_lead",
        "section": "leads",
        "tier": r.get("tier"),
        "title": title,
        "what": what,
        "sure": sure,
        "confidence": "hint",
        "todo": _sentences(T(*LEAD_TODO), T(*SV_CONFIRM)),
        "caveats": caveats,
        "sensitive": False,
        "facts": {"gene": gene, "genes": genes, "region": region, "svtype": svtype, "size": r.get("svlen"),
                  "where": where, "copies_lost": r.get("copies_lost"), "support": r.get("support"),
                  "condition": diseases[0] if diseases else None},
        "links": [_link("/leads#sv", T("罕见变异线索页", "Rare-variant leads page")),
                  *([_link(f"/gene/{gene}", T(f"{gene} 基因页", f"{gene} gene page"))] if gene else [])],
    }  # fmt: skip


def _sv_state(con, sample: str, module: dict[str, Any], has_files: bool | None) -> str:
    """no_files (no SV or CNV file registered and nothing imported) | not_imported | not_run | ok."""
    from .sv_leads import has_imported

    imported = bool(has_imported(con, sample))
    if module["ran"]:
        return "ok"
    if not imported:
        return "not_imported" if has_files else "no_files"
    return "not_run"


def _sv_leads_part(con, sample: str, module: dict[str, Any], state: str) -> dict[str, Any] | None:
    if state == "no_files":
        return None  # the block is absent; the blind spots say why
    if state != "ok":
        cmds = ([f"uv run genomemo ingest sv {sample}"] if state == "not_imported" else []) + \
            [f"uv run genomemo candidates sv {sample}"]
        return {"status": "not_run", "text": T(*NOT_RUN), "command": " ; ".join(cmds)}
    from .sv_leads import TIER_ORDER

    rows = _rows(con, "SELECT * FROM sv_leads WHERE sample = ?", [sample]) if module["n_rows"] else []
    rows.sort(key=lambda r: (TIER_ORDER.index(r["tier"]) if r.get("tier") in TIER_ORDER else 99,
                             -(r.get("svlen") or 0), r.get("sv_id") or ""))  # fmt: skip
    counts = {t: sum(r.get("tier") == t for r in rows) for t in TIER_ORDER}
    shown = [r for r in rows if r.get("tier") in ("lead", "look")]
    items = [_sv_lead_item(r) for r in shown[:SV_LEADS_TOP_N]]
    parts = []
    if counts["lead"] + counts["look"] > len(items):
        more = counts["lead"] + counts["look"] - len(items)
        parts.append(T(f"{more} 条同类线索", plural(more, "similar lead", "similar leads")))
    if counts["carrier"]:
        parts.append(T(f"{counts['carrier']} 条只是隐性遗传病的[[carrier|携带者]]状态",
                       f"{plural(counts['carrier'], 'lead', 'leads')} giving only [[carrier|carrier]] status for a "
                       "recessive disease"))
    if counts["weak"]:
        parts.append(T(f"{counts['weak']} 条证据薄弱", f"{plural(counts['weak'], 'lead', 'leads')} with weak evidence"))
    listed = _join(parts, "，", "; ")
    rest = (T("此外还有 " + listed + "，见罕见变异线索页。",
              "In addition: " + listed + ". See the Rare-variant leads page.") if parts else "")
    detection = T(*SV_DETECTION)
    return {
        "status": "ok", "items": items, "counts": counts, "total": len(rows), "rest": rest,
        "intro": T("测序服务商另给了一份[[cnv|结构变异]]文件，记录大段 DNA 的缺失、重复和插入。这一节只列出其中落在"
                   "已知致病基因的编码序列上、在人群中不常见、而且检测比较可靠的变化。它们是线索，不是诊断。",
                   "The sequencing provider also supplied a [[cnv|structural variant]] file, which records deletions, "
                   "duplications and insertions of large stretches of DNA. This section lists only the changes in it "
                   "that fall on the coding sequence of known disease genes, are uncommon in the population and were "
                   "detected fairly reliably. They are leads, not a diagnosis."),
        "scope": _sentences(
            T("只看了检测可靠的缺失、整个基因的重复和插入：300 个碱基以上、长度已知，1 万个碱基以上的缺失和重复要两种"
              "检测方法都看到；另外看了 ClinGen 列出的反复出现的缺失和重复区域。倒位、易位、免疫球蛋白和 T 细胞受体区域、"
              "只重复了基因一部分的变化都不解读；CYP2D6、SMN1、GBA1、α-珠蛋白基因和 CYP2A6 等四个基因由专门的读段分析回答。",
              "Only reliably detected deletions, duplications of whole genes and insertions were looked at: 300 bases "
              "or longer, with a known length, and deletions and duplications of 10,000 bases or more had to be seen "
              "by both detection methods; the recurrent deletion and duplication regions that ClinGen lists were "
              "looked at as well. Inversions, translocations, the immunoglobulin and T-cell receptor regions, and "
              "changes that duplicate only part of a gene are not interpreted; CYP2D6, SMN1, GBA1, the α-globin genes "
              "and four genes including CYP2A6 are answered by dedicated analyses of the reads."),
            # with nothing to show, the detection rates stand beside "nothing found" (`empty`), not twice
            detection if items else ""),
        "empty": _sentences(T("在能评估的范围内，没有找到值得留意的大片段变化。",
                              "Nothing found in what could be assessed: no large change that is worth a look."),
                            detection, T("所以这不等于没有。", "So this does not mean there is none.")),
        "links": [_link("/leads#sv", T("罕见变异线索页", "Rare-variant leads page"))],
    }  # fmt: skip


# --------------------------------------------------------------------------- ancestry

ANCESTRY_GROUP_ZH = {"AFR": ("非洲", "African"), "AMR": ("美洲（混合血统）", "American (admixed)"), "EAS": ("东亚", "East Asian"),
                     "EUR": ("欧洲", "European"), "SAS": ("南亚", "South Asian")}  # fmt: skip
ANCESTRY_POP_ZH = {"CHB": ("北京汉族", "Han Chinese in Beijing"), "CHS": ("南方汉族", "Southern Han Chinese"),
                   "CDX": ("云南西双版纳傣族", "Dai in Xishuangbanna, Yunnan"), "JPT": ("东京日本人", "Japanese in Tokyo"),
                   "KHV": ("越南胡志明市京族", "Kinh in Ho Chi Minh City, Vietnam")}  # fmt: skip
ANCESTRY_REGION_ZH = {"north": ("北方", "North"), "central": ("中部", "Central"), "south": ("南方", "South"),
                      "lingnan": ("岭南", "Lingnan")}  # fmt: skip
ANCESTRY_HAN = ("CHB", "CHS")
ANCESTRY_NO_PROVINCE = (("这项分析说不出具体的省份或城市：汉族内部的差别主要是一条从北到南的渐变，"
                        "相邻省份的人群在遗传上大量重叠。"),
                        ("This analysis cannot name a particular province or city: the differences within Han Chinese "
                        "are mainly a gradual change from north to south, and the people of neighbouring provinces "
                        "overlap a great deal genetically."))  # fmt: skip


def _pct(x: float, digits: int = 1) -> str:
    """A share as a percentage. Zeros are trimmed only after a decimal point: 70 stays 70, 12.50 becomes 12.5."""
    text = f"{100 * x:.{digits}f}"
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    return text + "%"


def ancestry_plain(a: dict[str, Any]) -> dict[str, Any]:
    """Plain-Chinese sentences for a result of `ancestry.run.summarise` (rules in the module docstring).

    Used by the report and by the 祖源 page, so both say the same thing.
    """
    def group(k: str) -> str:
        return T(*ANCESTRY_GROUP_ZH[k])

    def pop(k: str) -> str:
        return T(*ANCESTRY_POP_ZH[k])

    def region(k: str) -> str:
        return T(*ANCESTRY_REGION_ZH[k])

    if not a.get("available"):
        if a.get("reason") == "reference_missing":
            return {"status": "not_run", "text": T("祖源分析的参考数据还没有建立，所以没有结果。",
                                                   "The reference data for the ancestry analysis have not been built "
                                                   "yet, so there is no result."),
                    "command": "uv run genomemo fetch 1000g && uv run genomemo fetch wbbc && uv run genomemo ancestry build"}  # fmt: skip
        return {"status": "not_run", "text": T(*NOT_RUN), "command": f"uv run genomemo ancestry run {a['sample']}"}
    used = f"{a['n_assessed']:,} / {a['n_panel']:,}"
    if a["status"] != "ok":
        why = (T("这个样本没有[[callable|可评估区域]]的信息。只看它携带的变异会让每一项估计都出现偏差，所以没有给出结果。",
                 "This sample has no information on [[callable|callable regions]]. Looking only at the variants it "
                 "carries would bias every estimate, so no result is given.")
               if a["status"] == "no_callable" else
               T(f"基因型确定的位点太少（{used}），不足以给出可靠的估计。",
                 f"Too few sites have a known genotype ({used}) to give a reliable estimate."))  # fmt: skip
        return {"status": "unknown", "text": _sentences(why, T("这是“无法判断”，不是一个结果。",
                                                               "This is \"cannot tell\", not a result.")), "lines": []}
    lines: list[dict[str, Any]] = []
    cont = a["continental"]
    shares = cont["shares"]
    top = cont["top_group"]
    top_share = shares[top]
    others = sorted(((k, v) for k, v in shares.items() if k != top and v >= 0.05), key=lambda kv: -kv[1])
    if top_share >= 0.9:
        text = T(f"在五个大洲级别的参考人群里，这份基因组约 {_pct(top_share)} 与{group(top)}人群一致。",
                 f"Among the five continental reference populations, about {_pct(top_share)} of this genome matches "
                 f"the {group(top)} population.")
        ref = cont.get("reference_like_you")
        if ref and top_share < 0.9995:
            text += T(f"剩下的一点不代表有其他血统：{pop(ref['population'])}的参考个体用同样的方法，"
                      f"得到的也是 {_pct(ref['p05'])} 到 {_pct(ref['p95'])}。",
                      f" The small remainder does not mean other ancestry: the reference people of "
                      f"{pop(ref['population'])}, measured the same way, also come out at {_pct(ref['p05'])} to "
                      f"{_pct(ref['p95'])}.")  # fmt: skip
        level = 3
    else:
        rest = _and(f"{group(k)} {_pct(v, 0)}" for k, v in others)
        text = T(f"在五个大洲级别的参考人群里，占比最高的是{group(top)}（约 {_pct(top_share, 0)}）"
                 + (f"，其余为{rest}" if rest else "") + "。这样的组合可能来自混合的祖先，也可能来自参考人群里没有的群体。",
                 f"Among the five continental reference populations, the largest share is {group(top)} (about "
                 f"{_pct(top_share, 0)})" + (f", and the rest is {rest}" if rest else "") + ". Such a combination may "
                 "come from mixed ancestry, or from a group that the reference populations do not include.")  # fmt: skip
        level = 2 if top_share >= 0.6 else 1
    lines.append({"id": "continental", "title": T("大洲级别", "Continental level"), "text": text,
                  "confidence": _group(level)})
    ea = a.get("east_asia")
    if ea is None:
        lines.append({"id": "east_asia", "title": T("东亚内部", "Within East Asia"), "confidence": "unknown",
                      "text": T("东亚内部的比较和汉族南北位置只对以东亚血统为主的基因组有意义，这里没有计算。",
                                "The comparison within East Asia and the north-south position among Han Chinese only "
                                "make sense for a genome of mainly East Asian ancestry, so they were not calculated "
                                "here.")})  # fmt: skip
        return {"status": "ok", "lines": lines, "limits": T(*ANCESTRY_NO_PROVINCE), "used": used}
    near, second = ea["nearest_pop"], ea["second_pop"]
    text = T(f"在五个东亚参考人群里，最接近{pop(near)}，其次是{pop(second)}。",
             f"Among the five East Asian reference populations, this genome is closest to {pop(near)}, and then to "
             f"{pop(second)}.")
    correct = (a.get("validation") or {}).get("nearest_pop_correct") or {}
    if near in ANCESTRY_HAN and correct.get("CHB") is not None and correct.get("CHS") is not None:
        text += T(f"北京汉族和南方汉族这两组参考人群本身有重叠：把参考个体当作新样本来判断时，北京汉族有 "
                  f"{_pct(correct['CHB'], 0)} 判回本组，南方汉族有 {_pct(correct['CHS'], 0)}。",
                  " The two reference groups, Han Chinese in Beijing and Southern Han Chinese, overlap with each "
                  "other: when the reference people are judged as if they were new samples, "
                  f"{_pct(correct['CHB'], 0)} of the Han Chinese in Beijing are placed back in their own group, and "
                  f"{_pct(correct['CHS'], 0)} of the Southern Han Chinese.")  # fmt: skip
        if near == "CHB":
            text += T("“北京汉族”指在北京采样的一组人，他们在南北方向上分布很宽，所以最接近这一组不等于祖籍在北京。",
                      " \"Han Chinese in Beijing\" means a group of people sampled in Beijing, who spread widely along "
                      "the north-south direction, so being closest to this group does not mean that your family comes "
                      "from Beijing.")
    lines.append({"id": "east_asia", "title": T("东亚内部", "Within East Asia"), "text": text, "confidence": _group(2)})
    cline = a["han_cline"]
    if "between" in cline:
        upper, lower = cline["between"]
        text = T(f"在汉族内部的南北方向上，位置落在“{region(upper)}”和“{region(lower)}”"
                 f"两个参考标记之间，更靠近“{region(cline['nearer'])}”。",
                 f"On the north-south direction among Han Chinese, the position falls between the two reference marks "
                 f"\"{region(upper)}\" and \"{region(lower)}\", nearer to \"{region(cline['nearer'])}\".")  # fmt: skip
    elif cline["at_or_beyond"] == "north":
        text = T("在汉族内部的南北方向上，位置在最北的参考标记“北方”附近或更偏北。",
                 "On the north-south direction among Han Chinese, the position is near the northernmost reference "
                 "mark, \"North\", or further north.")
    elif cline["zone"] == "lingnan":
        text = T("在汉族内部的南北方向上，位置在最南的参考标记“岭南”附近。",
                 "On the north-south direction among Han Chinese, the position is near the southernmost reference "
                 "mark, \"Lingnan\".")
    else:
        text = T("在汉族内部的南北方向上，位置比最南的参考标记“岭南”还要明显偏南。",
                 "On the north-south direction among Han Chinese, the position is clearly further south than even the "
                 "southernmost reference mark, \"Lingnan\".")
    if near in ANCESTRY_HAN:
        text += T("父母来自不同地区的人会落在两地之间，所以这是一个大致方向，不是籍贯。",
                  " People whose parents come from different regions fall between the two, so this is a rough "
                  "direction, not a place of family origin.")
        level = 2
    else:
        text += T("这条方向是用汉族数据定义的；这份基因组最接近的并不是汉族参考人群，所以这个位置只能当作线索。",
                  " This direction was defined with Han Chinese data; the reference population this genome is closest "
                  "to is not a Han one, so this position can only be taken as a hint.")
        level = 1
    lines.append({"id": "han_cline", "title": T("汉族南北方向", "North-south direction among Han Chinese"), "text": text,
                  "confidence": _group(level)})
    return {"status": "ok", "lines": lines, "limits": T(*ANCESTRY_NO_PROVINCE), "used": used}


# ------------------------------------------------------- the wider reference groups (ancestry_group_match)

_KG_NAME = "the 1000 Genomes Project"  # the Chinese name writes the number as 千, so it is kept out of the digit check
GROUPS_DATASET = ("人类基因组多样性计划（HGDP）与千人基因组计划的合并数据（gnomAD 用同一套流程重新检出）",
                  ("the joint callset of the Human Genome Diversity Project (HGDP) and "
                  f"{_KG_NAME} (gnomAD, called with one pipeline)"))  # fmt: skip
GROUPS_LIMITS = (("这里说的是“和哪些参考个体最相似”，不是民族、国籍或籍贯，也与健康无关。参考人群里没有的族群认不出来："
                 "这种情况下结果会落到最近的人群上，而结果本身看不出哪里不对。"),
                 ("This says which reference people the genome most resembles. It is not an ethnicity, a "
                 "nationality or a place of family origin, and it has nothing to do with health. A group that is not "
                 "among the reference people cannot be recognised: such a genome lands on the nearest group, and "
                 "nothing in the result shows that anything is wrong."))  # fmt: skip
GROUPS_MIXED = (("这份基因组在大洲层面就不是单一来源，而这种比较是和单一人群比的：混合来源的基因组会落到最近的那一组，"
                "所以这一条只能当作线索。"),
                ("At the continental level this genome is not from one single source, and this comparison is with "
                "single groups: a genome of mixed origin lands on whichever single group is nearest, so this line "
                "can only be taken as a hint."))  # fmt: skip
GROUPS_NO_CONTINENT = (("大洲层面的结果没有算，所以无法判断这份基因组是不是单一来源；混合来源的基因组会落到最近的那一组，"
                       "因此这一条只能当作线索。"),
                       ("The continental-level result was not computed, so whether this genome comes from one single "
                       "source is unknown; a genome of mixed origin lands on whichever single group is nearest, so "
                       "this line can only be taken as a hint."))  # fmt: skip


def groups_plain(a: dict[str, Any], top_share: float | None = None) -> dict[str, Any]:
    """Plain-Chinese reading of `ancestry.groups.summarise` (rules in that module's docstring).

    Used by the report's ancestry part and by the 祖源 page, so both say the same thing. `top_share` is the
    continental answer's largest share: a genome that is a mixture at that level lands on whichever single
    group is nearest, which drops this line to a hint, and so does not knowing (`top_share` None). A named
    cluster of a genome that is one continental group is 比较确定 at most: in the test that shares nothing with
    the reference (`ancestry.groups.known_answer`: people of one project placed among the other project's
    groups) nearly all who were named fell in the cluster of their namesake, and the numbers are in that
    module's docstring. `unclear` and the other statuses are 无法判断, never a negative.
    """
    from .ancestry.group_labels import cluster_name

    command = f"uv run genomemo ancestry groups {a.get('sample')}"
    if not a.get("available"):
        if a.get("reason") == "reference_missing":
            return {"status": "not_run",
                    "text": T("更多参考人群的对照数据还没有建立，所以这里没有结果。",
                              "The comparison data for the wider set of reference groups has not been built yet, so "
                              "there is no result here."),
                    "command": "uv run genomemo fetch hgdp_1kgp && uv run genomemo ancestry build-groups"}  # fmt: skip
        return {"status": "not_run", "text": T(*NOT_RUN), "command": command}
    n_groups = (a.get("validation") or {}).get("n_groups")
    n_clusters = (a.get("validation") or {}).get("n_clusters")
    where = (T(f"在这套公开数据的 {n_groups} 个参考人群里", f"Among the {n_groups} reference groups of this public dataset")
             if n_groups else T("在这套公开数据的参考人群里", "Among the reference groups of this public dataset"))  # fmt: skip
    dataset = T(f"参考人群来自{T(*GROUPS_DATASET)}。", f"The reference people come from {T(*GROUPS_DATASET)}.")
    used = f"{a['n_assessed']:,} / {a['n_sites']:,}"
    out: dict[str, Any] = {"limits": T(*GROUPS_LIMITS), "used": used, "command": command,
                           "n_groups": n_groups, "n_clusters": n_clusters}  # fmt: skip
    if a["status"] in ("too_few_sites", "no_callable"):
        why = (T("这个样本没有[[callable|可评估区域]]的信息，只看携带的变异会让比较出现偏差，所以没有做。",
                 "This sample has no information on [[callable|callable regions]]; looking only at the variants it "
                 "carries would bias the comparison, so it was not made.")
               if a["status"] == "no_callable" else
               T(f"基因型确定的位点太少（{used}），不足以和各组参考人群比较。",
                 f"Too few sites have a known genotype ({used}) to compare with the reference groups."))  # fmt: skip
        return out | {"status": "unknown", "confidence": "unknown",
                      "text": _sentences(why, T("这是“无法判断”，不是一个结果。", "This is \"cannot tell\", not a result."))}  # fmt: skip
    if a["status"] != "ok":  # unclear: two or more clusters are too close to choose between
        near = [cluster_name(x["cluster"]) for x in (a.get("top") or [])[:2]]
        pair = _and(near) if near else ""
        return out | {
            "status": "unclear", "confidence": "unknown",
            "text": _sentences(
                T(f"{where}，没有哪一个明显最接近" + (f"：{pair}差不多一样近。" if pair else "。"),
                  f"{where}, no single one is clearly the closest" + (f": {pair} are about as near." if pair else ".")),
                T("这是“无法判断”，不是一个结果。", "This is \"cannot tell\", not a result.")),
        }  # fmt: skip
    members = list(a.get("groups_in_cluster") or [])
    name = cluster_name(a["cluster"])
    if len(members) > 1:
        text = _sentences(
            T(f"{where}，这份基因组在遗传上最接近这几个人群的参考个体：{name}。",
              f"{where}, this genome is genetically closest to the reference people of these groups: {name}."),
            T(f"这 {len(members)} 个人群在这套方法下彼此分不开，所以只能一起说，不能单挑其中一个。",
              f"This method cannot tell these {len(members)} groups apart, so they can only be named together, and "
              "not one of them on its own."),
            dataset)
    else:
        text = _sentences(T(f"{where}，这份基因组在遗传上最接近{name}的参考个体。",
                            f"{where}, this genome is genetically closest to the reference people of {name}."),
                          dataset)  # fmt: skip
    level = 2
    if top_share is None:  # no continental answer: admixture could not be checked, so no more than a hint
        text = _sentences(text, T(*GROUPS_NO_CONTINENT))
        level = 1
    elif top_share < 0.9:
        text = _sentences(text, T(*GROUPS_MIXED))
        level = 1
    return out | {"status": "ok", "confidence": _group(level), "text": text, "cluster": name,
                  "groups_in_cluster": members}  # fmt: skip


LINEAGE = {
    "maternal": {"title": ("母系", "Maternal line"), "dna": ("[[mito|线粒体 DNA]] ", "[[mito|mitochondrial DNA]]"),
                 "plain_dna": ("线粒体 DNA", "mitochondrial DNA"),
                 "passes": ("线粒体 DNA 只由母亲传给孩子", "mitochondrial DNA passes only from a mother to her children"),
                 "chain": ("母亲的母亲的母亲……", "your mother's mother's mother, and so on")},
    "paternal": {"title": ("父系", "Paternal line"), "dna": (" Y 染色体", "Y chromosome"),
                 "plain_dna": ("Y 染色体", "Y chromosome"),
                 "passes": ("Y 染色体只由父亲传给儿子", "the Y chromosome passes only from a father to his sons"),
                 "chain": ("父亲的父亲的父亲……", "your father's father's father, and so on")},
}  # fmt: skip
LINEAGE_ONE_LINE = ("这只是你成千上万位祖先里的一条线。", "This is only one line among your many thousands of ancestors.")
LINEAGE_LIMITS = (("[[haplogroup|单倍群]]说的是一条祖先线在人类谱系树上的位置，不是地点：它说明不了祖籍、民族或各种血统的比例，"
                  "也与健康无关。结果是软件按谱系树推断的，没有经过实验室方法验证；同一支在不同版本的谱系树里名字可能不同，"
                  "所以要连同谱系树的版本一起看。"),
                  ("A [[haplogroup|haplogroup]] gives the position of one line of ancestors on the human family tree, not "
                  "a place: it says nothing about family origin, ethnicity or shares of ancestry, and it has nothing to "
                  "do with health. The result is inferred by software from the tree and has not been checked by a "
                  "laboratory method; the same branch can have different names in different versions of the tree, so "
                  "read it together with the version of the tree."))  # fmt: skip
# (text found in the module's English reason, the same thing in plain words); order is the order shown.
_LINEAGE_REASONS = (
    ("chrM positions could be read", ("线粒体 DNA 上能读清楚的位置不到一半",
                                      "fewer than half of the positions on mitochondrial DNA could be read clearly")),
    ("fits poorly", ("和谱系树上的任何一支都对不上", "it matches no branch of the tree")),
    ("Haplogrep returned no haplogroup", ("软件没有给出结果", "the software gave no result")),
    ("no callable region on chrM", ("这份数据没有线粒体的[[callable|可评估区域]]信息，没有记录的位置不能当作和参考序列相同",
                                    ("these data have no [[callable|callable regions]] for the mitochondria, so a "
                                    "position with no record cannot be taken as the same as the reference sequence"))),
    ("no chrM call at all", ("变异列表里没有任何线粒体变异，更可能是检出软件跳过了线粒体",
                             ("the variant list (VCF) has no mitochondrial variant at all; more likely the calling "
                             "software skipped the mitochondria"))),
    ("the fit is not close", ("和这一支的吻合不够好：这一支应有的变异有的没读到，或者多出了谱系树里没有的变异",
                              ("the fit with this branch is not close enough: some variants this branch should have were "
                              "not read, or there are extra variants that the tree does not have"))),
    ("that define", ("定义这一支的位置里，有的没能读到", "some of the positions that define this branch could not be read")),
    ("read by their majority base they give", ("有些位置的读段同时显示两种碱基，换一种读法会落到另一支",
                                               ("at some positions the reads show two bases at once, and reading them "
                                               "the other way would land on another branch"))),
    ("gaps in the callable part of chrM", ("线粒体 DNA 上有很多位置读段和变异列表对不上：可能混有两个人的 DNA，或者线粒体没有被完整检出",
                                           ("at many positions on mitochondrial DNA the reads and the variant list (VCF) "
                                           "disagree: the DNA of two people may be mixed, or the mitochondria were not "
                                           "fully called"))),
    ("positions with two bases", ("很多位置同时出现两种碱基：可能混有两个人的 DNA",
                                  "many positions show two bases at once: the DNA of two people may be mixed")),
    ("no difference from the reference sequence", ("和参考序列完全一样：更可能是这份数据没有检出线粒体变异",
                                                   ("it is exactly the same as the reference sequence: more likely these "
                                                   "data did not call mitochondrial variants"))),
    ("on another branch fits almost as well", ("谱系树上的另一支也几乎同样吻合，分不清是哪一支",
                                               ("another branch of the tree fits almost as well, so which branch it is "
                                               "cannot be told"))),
    ("have a known state", ("Y 染色体上能读清楚的标记位点太少，实际的分支可能和这里给出的不同",
                            ("too few marker sites on the Y chromosome could be read clearly, and the real branch may "
                            "differ from the one given here"))),
    ("Yleaf found no branch", ("软件没有找到标记足够一致的分支", "the software found no branch whose markers agree well enough")),
    ("derived marker positions on the whole path", ("支持的位点太少", "too few sites support it")),
    ("no callable region on chrY", ("这份数据没有 Y 染色体的[[callable|可评估区域]]信息，没有记录的位置不能当作祖先型",
                                    ("these data have no [[callable|callable regions]] for the Y chromosome, so a "
                                    "position with no record cannot be taken as ancestral"))),
    ("no chrY call at all", ("变异列表里没有任何 Y 染色体变异，更可能是检出软件跳过了 Y 染色体",
                             ("the variant list (VCF) has no Y-chromosome variant at all; more likely the calling software "
                             "skipped the Y chromosome"))),
    ("almost no reads on chrY", ("Y 染色体上几乎没有读段，和登记的性别（男性）不符：请检查登记的性别和文件",
                                 ("there are almost no reads on the Y chromosome, which does not fit the registered sex "
                                 "(male): please check the registered sex and the file"))),
    ("show two bases", ("很多标记位点同时出现两种碱基：可能混有两位男性的 DNA",
                        "many marker sites show two bases at once: the DNA of two men may be mixed")),
    ("read as ancestral", ("通往这一支的路上，有偏多的位点读出来是祖先型，和这一支对不上",
                           ("on the path to this branch, too many sites read as ancestral, which does not fit this "
                           "branch"))),
)  # fmt: skip
# the needles with the Chinese wording, as the plain pairs readers of this module (tests) have always seen
LINEAGE_REASONS = tuple((needle, pair[0]) for needle, pair in _LINEAGE_REASONS)
LINEAGE_INPUT = {"reads": ("原始测序读段", "raw sequencing reads"), "vcf": ("变异列表（VCF）", "variant list (VCF)")}


def _lineage_line(row: dict[str, Any], sample: str) -> dict[str, Any]:
    """One stored row of `haplogroups` as a plain-Chinese line. `state`: called | low_confidence | unknown |
    not_applicable | not_run."""
    line, status = row["line"], row.get("status")
    w = {k: T(*v) for k, v in LINEAGE[line].items()}
    hg = row.get("marker_form") or row.get("haplogroup")
    clade = row.get("clade")
    reasons = row.get("reasons") or []
    why = [T(*pair) for needle, pair in _LINEAGE_REASONS if any(needle in r for r in reasons)]
    tool = " ".join(x for x in (row.get("tool"), row.get("tool_version")) if x)
    source = LINEAGE_INPUT.get(row.get("input") or "")
    out: dict[str, Any] = {
        "id": line, "title": T(f"{w['title']}（{w['plain_dna']}）", f"{w['title']} ({w['plain_dna']})"),
        "state": "unknown", "confidence": "unknown",
        "haplogroup": hg if status in ("called", "low_confidence") else None, "why": why,
        "facts": {"status": status, "clade": clade, "depth": row.get("depth"),
                  "subclades_below": row.get("subclades_below"), "tool": tool or None, "tree": row.get("tree"),
                  "input": T(*source) if source else None, "path": row.get("path") or [],
                  "reasons": reasons, "notes": row.get("notes") or []},
    }  # fmt: skip
    if status in ("called", "low_confidence") and hg:
        group = T(f"（大类 {clade}）", f" (main branch {clade})") if clade and clade != hg else ""
        named = T(f"你的{w['dna']}属于[[haplogroup|单倍群]] {hg}{group}",
                  f"Your {w['dna']} belongs to [[haplogroup|haplogroup]] {hg}{group}")
        one_line = T(*LINEAGE_ONE_LINE)
        tail = T(f"{w['passes']}，所以它说的是“{w['chain']}”这一条线。{one_line}",
                 f"{_cap(w['passes'])}, so it describes the line of \"{w['chain']}\". {one_line}")
        if status == "called":
            out.update(state="called", confidence=_group(2), text=T(f"{named}。{tail}", f"{named}. {tail}"))
        else:
            doubt = _join(why, "；", "; ") or T("软件对这个结果有疑问，原因见祖源页的技术细节",
                                               "the software has doubts about this result; the reasons are in the "
                                               "technical details on the Ancestry page")
            out.update(state="low_confidence", confidence=_group(1),
                       text=T(f"{named}，但这个结果有疑问：{doubt}。它只能当作线索。{tail}",
                              f"{named}, but this result is in doubt ({doubt}). It can only be taken as a hint. {tail}"))  # fmt: skip
        deeper = row.get("deeper_branch")
        if deeper:
            basis = (T("它依据的位置上读段同时显示两种碱基", "at the positions it rests on, the reads show two bases at once")
                     if line == "maternal" else T("支持它的位点不足两个", "fewer than two sites support it"))
            out["hint"] = T(f"数据还指向它下面更细的一支 {deeper}，但{basis}，只能当作线索。",
                            f"The data also point to a finer branch below it, {deeper}, but {basis}, so it can only be "
                            "taken as a hint.")
        if line == "paternal" and row.get("input") == "vcf":
            out["note"] = T("这一条是从变异列表读的：如果样本里混有两位男性的 DNA，从变异列表看不出来。",
                            "This line was read from the variant list (VCF): if the sample holds the DNA of two men "
                            "mixed together, the variant list cannot show it.")
    elif status == "not_applicable":
        out.update(state="not_applicable", confidence=None,
                   text=T("登记的性别是女性，没有 Y 染色体，所以父系这一条线从本人的数据读不出来。"
                          "它在父亲、兄弟或父亲一方其他男性亲属的 Y 染色体上。",
                          "The registered sex is female, with no Y chromosome, so the paternal line cannot be read from "
                          "your own data. It is on the Y chromosome of your father, your brothers or other male "
                          "relatives on your father's side."))  # fmt: skip
    elif status == "not_run":
        needed = row.get("tool") or T("外部工具", "an outside tool")
        out.update(state="not_run", confidence=None, command=f"uv run genomemo ancestry haplogroups {sample}",
                   text=T(f"没有运行：这一条线需要的工具（{needed}）还没有安装。"
                          "这不是“查不出来”，安装方法见 README。",
                          f"Not run: the tool this line needs ({needed}) is not installed yet. This is not \"could not "
                          "be found\"; see the README for how to install it."))  # fmt: skip
    elif status == "sex_unknown":
        out["text"] = T("样本没有登记性别，所以没有读取 Y 染色体。在 data/samples.toml 里写上 sex 后重新运行。"
                        "这是“无法判断”，不是一个结果。",
                        "The sample has no registered sex, so the Y chromosome was not read. Add sex in "
                        "data/samples.toml and run it again. This is \"cannot tell\", not a result.")  # fmt: skip
    elif status == "no_data":
        out["text"] = T(f"这份数据里没有{w['plain_dna']}（例如只覆盖 1 到 22 号染色体的数据），所以这一条线无法判断。",
                        f"These data hold no {w['plain_dna']} (for example data that cover only chromosomes 1 to 22), "
                        "so for this line the answer is \"cannot tell\".")
    else:  # no_call, or a status this version does not know
        doubt = _join(why, "；", "; ") or T("原因见祖源页的技术细节",
                                           "the reasons are in the technical details on the Ancestry page")
        out["text"] = T(f"这一条线的[[haplogroup|单倍群]]没能判定：{doubt}。这是“无法判断”，不是一个结果。",
                        f"The [[haplogroup|haplogroup]] of this line could not be called: {doubt}. This is \"cannot "
                        "tell\", not a result.")
    return out


def lineages_plain(rows: list[dict[str, Any]] | None, sample: str) -> dict[str, Any]:
    """Plain-Chinese reading of a sample's `haplogroups` rows (rules in the module docstring, `lineages`).

    Used by the report and by the 祖源 page, so both say the same thing. `rows` is None when the sample was
    never run: that reads "not run", never a result.
    """
    command = f"uv run genomemo ancestry haplogroups {sample}"
    if not rows:
        return {"status": "not_run", "command": command,
                "text": T("母系和父系这两条祖先线还没有为这个样本计算，所以这里没有结果。",
                          "The maternal and paternal lines of ancestors have not been worked out for this sample yet, "
                          "so there is no result here.")}  # fmt: skip
    known = [r for r in rows if r.get("line") in LINEAGE]
    return {"status": "ok", "lines": [_lineage_line(r, sample) for r in known], "limits": T(*LINEAGE_LIMITS),
            "command": command}  # fmt: skip


def _lineages_part(con, sample: str) -> dict[str, Any]:
    from .ancestry.haplogroups import read_rows

    return lineages_plain(read_rows(con, sample), sample)


def _ancestry_part(con, sample: str) -> dict[str, Any]:
    top_share = None
    try:
        from .ancestry.run import summarise
    except ModuleNotFoundError:  # numpy missing: the module is optional
        out = {"status": "not_run", "text": T(*NOT_RUN), "command": f"uv run genomemo ancestry run {sample}"}
    else:
        full = summarise(con, sample)
        shares = (full.get("continental") or {}).get("shares") or {}
        top_share = max(shares.values()) if shares else None
        out = ancestry_plain(full)
        out["links"] = [_link("/ancestry", T("祖源页", "Ancestry page"))]
    try:
        from .ancestry.groups import summarise as groups_summarise
    except ModuleNotFoundError:
        pass
    else:
        out["groups"] = groups_plain(groups_summarise(con, sample), top_share)
    out["lineages"] = _lineages_part(con, sample)
    return out


def _prs_part(con, sample: str) -> dict[str, Any]:
    try:
        from .prs.plain import prs_plain
        from .prs.run import summarise
    except ModuleNotFoundError:  # numpy / polars missing: the module is optional
        return {"status": "not_run", "text": T(*NOT_RUN), "command": f"uv run genomemo prs run {sample}"}
    out = prs_plain(summarise(con, sample))
    out["links"] = [_link("/prs", T("多基因评分页", "Polygenic scores page"))]
    return out


# --------------------------------------------------------------------------- pharmacogenomics


def _is_ref_hap(h: str | None) -> bool:
    if not h:
        return False
    s = h.strip()
    return bool(re.fullmatch(r"\*1|Reference", s, re.IGNORECASE)) or (
        "reference" in s.lower() and "variant" not in s.lower())


def _phenos(g: dict[str, Any]) -> list[str]:
    return [p.strip() for p in (g.get("phenotype") or "").split(" / ") if p.strip()]


HLA_PHENO = re.compile(r"\*(\d+:\d+) (positive|negative)$")


def _hla_negative(p: str) -> bool:
    m = HLA_PHENO.match(p)
    return bool(m and m.group(2) == "negative")


def _pheno_short(p: str) -> str:
    m = HLA_PHENO.match(p)
    if m:
        allele = m.group(1)
        return T(f"携带 *{allele}", f"carries *{allele}") if m.group(2) == "positive" else T(f"未见 *{allele}", f"*{allele} not found")
    return T(*PHENO_SHORT[p.lower()]) if p.lower() in PHENO_SHORT else p


def _from_reads(g: dict[str, Any]) -> bool:
    return g.get("call_from") == "reads"


def _from_mito(g: dict[str, Any]) -> bool:
    return g.get("call_from") == "mito"


def _outside(g: dict[str, Any]) -> bool:
    """Called outside PharmCAT: by a read-based tool, or MT-RNR1 by the mitochondrial module."""
    return _from_reads(g) or _from_mito(g)


def _tool_short(g: dict[str, Any]) -> str:
    """"T1K 1.0.10 with IPD-IMGT/HLA 3.66.0 (genomemo reads hla)" -> "T1K 1.0.10"."""
    return " ".join((g.get("call_tool") or "").split()[:2]) or T("专门工具", "a dedicated tool")


def _gene_kind(g: dict[str, Any]) -> str:
    if g.get("status") == "not_called":
        return "uncalled"
    ph = _phenos(g)
    if ph:
        return "typical" if all(p.lower() in _DEFAULT_PHENOS or _hla_negative(p) for p in ph) else "notable"
    h1, h2 = g.get("haplotype1"), g.get("haplotype2")
    if h1 and h2:
        return "typical" if _is_ref_hap(h1) and _is_ref_hap(h2) else "notable"
    return "notable" if g.get("status") == "ambiguous" else "typical"


def _gene_genotype_level(g: dict[str, Any]) -> int:
    if g.get("status") in ("incomplete", "ambiguous") or g.get("n_ref_weak"):
        return 1
    if _outside(g):
        return 1 if g.get("call_doubt") else 2
    if (g.get("n_positions") or 0) == 1:
        return 3
    if g.get("effectively_phased") is False and not g.get("phased"):
        return 1
    return 2


def _pheno_text(g: dict[str, Any], info: dict[str, Any], generic: dict[str, str]) -> tuple[str, str]:
    """(short label, plain sentence) for a gene's result."""
    ph = sorted(_phenos(g), key=_hla_negative)  # what is carried first
    if ph:
        texts = [(info.get("phenotypes") or {}).get(p) or generic.get(p) for p in ph]
        short = " / ".join(_pheno_short(p) for p in ph)
        sentence = " ".join(t for t in texts if t) or T(f"PharmCAT 给出的结果是“{g.get('phenotype')}”。",
                                                        f"PharmCAT's result is \"{g.get('phenotype')}\".")
        return short, sentence
    if not (g.get("haplotype1") or g.get("haplotype2")):
        # No pair of alleles to count (an ambiguous call lists several diplotypes and settles on none): counting zero
        # variant alleles here would word an unknown as "none found".
        return (T("类型定不下来", "type not settled"),
                T("PharmCAT 定不出唯一的基因型。", "PharmCAT could not settle on one genotype."))
    n_var = sum(1 for h in (g.get("haplotype1"), g.get("haplotype2")) if h and not _is_ref_hap(h))
    text = (info.get("genotypes") or {}).get(n_var)
    short_pair = {0: ("未发现变异型", "no variant allele found"), 1: ("带有一份变异型", "one variant allele"),
                  2: ("带有两份变异型", "two variant alleles")}.get(n_var)  # fmt: skip
    short = T(*short_pair) if short_pair else ""
    return short, text or T(f"PharmCAT 判定的基因型是 {g.get('diplotype') or '—'}。",
                            f"The genotype PharmCAT called is {g.get('diplotype') or '—'}.")


def _chrom_name(chrom: str | None) -> str:
    """X 染色体 / the X chromosome; 7 号染色体 / chromosome 7."""
    if (chrom or "") in CHROM_NAME:
        return T(*CHROM_NAME[chrom or ""])
    n = (chrom or "").replace("chr", "")
    return T(f"{n} 号染色体", f"chromosome {n}")


def _not_called_reason(g: dict[str, Any], chroms_with_data: set[str] | None) -> str:
    raw = g.get("not_called_reason") or ""
    gene = g.get("gene") or ""
    chrom = g.get("chrom") or ("chrM" if gene.startswith("MT-") else None)
    if raw.startswith("PharmCAT does not call CYP2D6"):
        return T("CYP2D6 常有整个基因缺失或重复，旁边还有一个非常相似的[[pseudogene|假基因]]，"
                 "需要原始测序数据和专门工具才能判定。",
                 "CYP2D6 is often deleted or duplicated as a whole gene, and it has a very similar "
                 "[[pseudogene|pseudogene]] next to it, so calling it needs the raw sequencing data and a dedicated "
                 "tool.")
    if raw.startswith("HLA types cannot be called"):
        return T("[[hla|HLA 分型]]需要专门的工具从原始测序数据判定，这份数据（小变异列表）做不到。",
                 "[[hla|HLA typing]] needs a dedicated tool working from the raw sequencing data; these data, the "
                 "small-variant list (VCF), cannot do it.")
    if raw.startswith("CYP2D6 from the reads"):
        return T("已经用专门工具从原始测序读段判定过 CYP2D6，但结果不够可靠（有几种可能、把握不足，或得不出结果），"
                 "所以没有采用。这不代表正常，只能算“不知道”。",
                 "CYP2D6 was called from the raw sequencing reads with a dedicated tool, but the result was not "
                 "reliable enough (several possibilities, too little confidence, or no result), so it was not used. "
                 "This does not mean normal: it can only count as \"not known\".")
    if raw.startswith("HLA typing from the reads"):
        return T(f"已经用专门工具从原始测序读段做过 [[hla|HLA 分型]]，但 {gene} 的结果把握不足，没有采用。"
                 "是否携带与用药有关的类型仍然未知，不能当作没有。",
                 f"[[hla|HLA typing]] was done from the raw sequencing reads with a dedicated tool, but the result for "
                 f"{gene} was not confident enough and was not used. Whether you carry a type that matters for drugs "
                 "is still unknown, and it cannot be taken to mean that you do not.")
    no_data = chroms_with_data is not None and chrom and chrom not in chroms_with_data
    where = _chrom_name(chrom)
    if raw.startswith(MITO_REASON_PREFIX):
        return _mt_rnr1_not_called(raw[len(MITO_REASON_PREFIX):])
    if raw.startswith("PharmCAT takes MT-RNR1"):
        extra = T("；何况这份数据里没有线粒体 DNA", "; besides, these data hold no mitochondrial DNA") if no_data else ""
        return T(f"MT-RNR1 在线粒体 DNA 上，用药分析工具不从这类数据判定它{extra}。本项目的线粒体分析可以读它，"
                 "但还没有为这个样本运行。",
                 f"MT-RNR1 is on mitochondrial DNA, and the drug-analysis tool does not call it from data of this "
                 f"kind{extra}. This project's mitochondrial analysis can read it, but it has not been run for this "
                 "sample yet.")
    if no_data:
        return T(f"这份数据里没有{_sp(where)}的数据，{gene} 所在的位置完全不知道。",
                 f"These data hold nothing for {where}, so nothing at all is known at the position of {gene}.")
    if raw.startswith("all ") and "defining positions missing" in raw:
        return T(f"判定 {gene} 所需的位点都不在[[callable|可评估区域]]内。",
                 f"None of the sites needed to call {gene} lie within the [[callable|callable regions]].")
    return T("用药分析工具没能为这个基因得到结果。", "The drug-analysis tool could not get a result for this gene.")


def _mt_rnr1_not_called(why: str) -> str:
    """Why the mitochondrial module gave no MT-RNR1 call, in plain words; never worded as "no risk"."""
    tail = T("这不代表没有风险；将来可能用到氨基糖苷类抗生素（如庆大霉素、阿米卡星）时，请先在临床实验室检测 MT-RNR1。",
             "This does not mean there is no risk; if you may need an aminoglycoside antibiotic in future (such as "
             "gentamicin or amikacin), have MT-RNR1 tested in a clinical laboratory first.")
    m = re.search(r"(m\.\d+[ACGT]>[ACGT]) is seen in ([\d.]+%) of reads, below", why)
    if m:
        return T(f"在约 {m.group(2)} 的读段里看到了会增加耳聋风险的 {m.group(1)}。比例这么低时，本工具分不清它是真的"
                 f"少量线粒体变异，还是测序误差或细胞核里与线粒体相似的片段造成的假象，所以没有给出结果。{tail}",
                 f"About {m.group(2)} of the reads show {m.group(1)}, which raises the risk of deafness. At so low a "
                 "share this tool cannot tell whether it is a real low-level mitochondrial variant or an artefact of "
                 "sequencing errors or of pieces in the cell nucleus that resemble mitochondrial DNA, so no result was "
                 f"given. {tail}")
    for fragment, pair in MT_RNR1_REASONS:
        if fragment in why:
            reason = _cap(T(*pair))
            return T(f"{reason}，所以没有给出 MT-RNR1 的结果。{tail}", f"{reason}, so no MT-RNR1 result was given. {tail}")
    return T(f"线粒体分析没能给出 MT-RNR1 的结果。{tail}", f"The mitochondrial analysis could not give an MT-RNR1 result. {tail}")


def _row_kind(r: dict[str, Any]) -> str | None:
    if not r.get("matched"):
        return None
    if r.get("actionable") is None:
        return "calc"
    if r.get("actionable"):
        return "fyi" if NO_CHANGE.search(r.get("recommendation") or "") else "change"
    return None


def _evidence_level(rows: list[dict[str, Any]]) -> int:
    act = [r for r in rows if r["kind"] in ("change", "calc")]
    if any(r["source"] == "CPIC" and r.get("classification") == "Strong" for r in act):
        return 3
    by_drug: dict[str, set[str]] = {}
    for r in act:
        by_drug.setdefault(r["drug"], set()).add(r.get("source_type") or "")
    if any({"guideline", "label"} <= s for s in by_drug.values()):
        return 3
    if any(r.get("source_type") in ("guideline", "label") and r.get("classification") != "Optional" for r in act):
        return 2
    return 1


def _source_label(key: tuple[Any, Any], default: str) -> str:
    return T(*SOURCE_LABEL[key]) if key in SOURCE_LABEL else default


def _class_label(c: str | None) -> str | None:
    return T(*CLASS_LABEL[c]) if c in CLASS_LABEL else None


def _drug_row(r: dict[str, Any], kind: str) -> dict[str, Any]:
    key = (r.get("source"), r.get("source_type"))
    text = r.get("recommendation")
    if kind == "calc" and not text:
        text = None
    return {
        "source": r.get("source"), "source_type": r.get("source_type"),
        "source_label": _source_label(key, " ".join(x for x in key if x)),
        "classification": r.get("classification"),
        "classification_label": _class_label(r.get("classification") or ""),
        "kind": kind, "text": text, "url": r.get("url"),
        "uncalled_genes": list(r.get("uncalled_genes") or []),
    }  # fmt: skip


def _pgx_part(con, sample: str, module: dict[str, Any], pl: dict[str, Any],
              chroms_with_data: set[str] | None) -> dict[str, Any]:  # fmt: skip
    if not module["ran"] or not module["n_rows"]:
        return {"status": "not_run", "text": T(*NOT_RUN), "command": f"uv run genomemo pgx run {sample}"}
    gene_info: dict[str, Any] = pl.get("pgx_genes") or {}
    generic: dict[str, str] = pl.get("phenotype_generic") or {}
    drug_names: dict[str, str] = {k.lower(): v for k, v in (pl.get("drugs") or {}).items()}
    genes = _rows(con, "SELECT * FROM pgx_genes WHERE sample = ?", [sample])
    genes.sort(key=lambda g: g.get("gene") or "")
    by_gene = {g["gene"]: g for g in genes}
    kind = {g["gene"]: _gene_kind(g) for g in genes}
    notable = {g for g, k in kind.items() if k == "notable"}
    drug_rows = _rows(con, "SELECT * FROM pgx_drugs WHERE sample = ?", [sample]) if has_table(con, "pgx_drugs") else []

    # Attach each relevant recommendation to the non-default gene(s) it depends on.
    attached: list[tuple[list[str], dict[str, Any]]] = []
    for r in drug_rows:
        k = _row_kind(r)
        if not k:
            continue
        rg = list(r.get("genes") or [])
        target = [g for g in rg if g in notable]
        if not target:
            if k != "change":
                continue
            target = [g for g in rg if kind.get(g) != "uncalled"] or rg
        if not target:
            continue
        attached.append((sorted(target), {**r, "kind": k}))

    parent = {g: g for g in by_gene}
    for target, _ in attached:
        for g in target:
            parent.setdefault(g, g)

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for target, _ in attached:
        for g in target[1:]:
            ra, rb = find(target[0]), find(g)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    comps: dict[str, list[dict[str, Any]]] = {}
    comp_genes: dict[str, set[str]] = {}
    for target, r in attached:
        root = find(target[0])
        comps.setdefault(root, []).append(r)
        comp_genes.setdefault(root, set()).update(target)

    items, no_change = [], []
    covered: set[str] = set()
    for root in sorted(comps):
        rows = comps[root]
        members = sorted(g for g in comp_genes[root] if g in by_gene)
        covered |= set(members)
        if not any(r["kind"] in ("change", "calc") for r in rows):
            for g in members:
                no_change.append(_no_change_gene(by_gene[g], gene_info, generic, rows, drug_names))
            continue
        items.append(_drug_item(members, rows, by_gene, gene_info, generic, drug_names))
    for g in sorted(notable - covered):
        no_change.append(_no_change_gene(by_gene[g], gene_info, generic, [], drug_names))
    conf_order = {"solid": 0, "fairly": 1, "hint": 2}
    items.sort(key=lambda i: (i["impact"] != "high", conf_order[i["confidence"]], -i["evidence_level"], i["id"]))

    typical = [g for g in genes if kind[g["gene"]] == "typical"]
    incomplete = [g["gene"] for g in typical if g.get("status") in ("incomplete", "ambiguous")]
    # MT-RNR1 read from the chrM calls is this project's own call, not what PharmCAT prints by default
    defaults = [g["gene"] for g in typical if not _from_mito(g) and any(p.lower() in _DEFAULT_PHENOS and p.lower() not in (
        "normal metabolizer", "normal function", "normal") for p in _phenos(g))]  # fmt: skip
    typical_text = T(f"另外 {len(typical)} 个基因在已评估的位点中没有发现影响用药的类型。"
                     "这只代表检测到的位点，不能排除罕见变异或[[cnv|结构变异]]。",
                     f"For {plural(len(typical), 'other gene', 'other genes')}, no type that affects drugs was found "
                     "at the sites assessed. This covers only the sites that were tested and cannot rule out rare "
                     "variants or [[cnv|structural variants]].") if typical else ""
    if incomplete:
        typical_text += T(f"其中 {'、'.join(incomplete)} 有少数位点没有数据（[[incomplete|部分位点缺失]]），个别类型无法排除。",
                          f" Of these, {_and(incomplete)} {'has' if len(incomplete) == 1 else 'have'} a few sites "
                          "without data ([[incomplete|some positions missing]]), so a few types cannot be ruled out.")
    weak = [g["gene"] for g in typical if g.get("n_ref_weak")]
    if weak:
        typical_text += T(f"{'、'.join(weak)} 有个别位点检测程序自己没有把握，是按测序读段读成“和参考序列一样”的，"
                          "所以结果只算线索。",
                          f" For {_and(weak)}, the variant caller itself was unsure at a few sites, which were read as "
                          "“same as the reference” from the sequencing reads, so the result is a hint only.")
    if defaults:
        typical_text += T(f"{'、'.join(defaults)} 显示的是 PharmCAT 的[[default_phenotype|默认结果]]，不是一项发现。",
                          f" {_and(defaults)} {'shows' if len(defaults) == 1 else 'show'} PharmCAT's "
                          "[[default_phenotype|default result]], which is not a finding.")
    typical_reads = [T(f"{g['gene']}（{_pheno_text(g, gene_info.get(g['gene']) or {}, generic)[0]}）",
                       f"{g['gene']} ({_pheno_text(g, gene_info.get(g['gene']) or {}, generic)[0]})")
                     for g in typical if _from_reads(g)]  # fmt: skip
    if typical_reads:
        typical_text += T(f"{'、'.join(typical_reads)}是用专门工具从原始测序读段判定的：是推断，不是临床检测；"
                          "“未见”某个类型只说明这一项风险没有升高，不代表不会发生药物过敏。",
                          f" {_and(typical_reads)} {'was' if len(typical_reads) == 1 else 'were'} called from the raw "
                          "sequencing reads with a dedicated tool: an inference, not a clinical test; a type that is "
                          "\"not found\" only means that this particular risk is not raised, not that a drug allergy "
                          "cannot happen.")
    if any(_from_mito(g) for g in typical):
        typical_text += T("MT-RNR1 是从[[mito|线粒体 DNA]] 的检出读出来的：没有发现用药指南列出的、会增加氨基糖苷类抗生素致聋风险的变异"
                          "（占比 10% 以上才算）。这是推断，不是临床检测；指南特别说明，没有发现这些变异不代表没有耳聋风险。",
                          " MT-RNR1 was read from the calls on [[mito|mitochondrial DNA]]: none of the variants that "
                          "the prescribing guideline lists as raising the risk of deafness from aminoglycoside "
                          "antibiotics was found (counting only shares of 10% and above). This is an inference, not a "
                          "clinical test; the guideline states explicitly that not finding these variants does not mean "
                          "there is no risk of deafness.")

    uncalled = []
    for g in genes:
        if kind[g["gene"]] != "uncalled":
            continue
        info = gene_info.get(g["gene"]) or {}
        n_drugs = len({r["drug"] for r in drug_rows if g["gene"] in (r.get("genes") or [])
                       and g["gene"] in (r.get("uncalled_genes") or [])} | set(g.get("related_drugs") or []))  # fmt: skip
        uncalled.append({
            "id": f"pgx-uncalled:{g['gene']}", "kind": "uncalled_gene", "gene": g["gene"],
            "title": T(f"{g['gene']} 基因：没能判定", f"{g['gene']}: could not be called"),
            "what": info.get("what"), "drugs_text": info.get("drugs"),
            "reason": _not_called_reason(g, chroms_with_data), "n_drugs": n_drugs,
            "todo": info.get("if_not_called") or T("需要用到相关药物时，可以请医生安排这个基因的临床检测。",
                                                   "If you need one of the drugs concerned, you can ask a doctor to "
                                                   "arrange a clinical test of this gene."),
            "confidence": "unknown", "sensitive": False,
            "links": [_link(f"/pgx#gene-{g['gene']}", T("用药页", "Drugs page"))],
        })  # fmt: skip
    g0 = genes[0] if genes else {}
    return {
        "status": "ok",
        "pharmcat_version": g0.get("pharmcat_version"), "definitions_version": g0.get("definitions_version"),
        "n_genes": len(genes),
        "intro": T("下面这些药，你的基因型会让常规用法需要调整或特别注意。建议原文是英文，"
                   "来自对应的[[guideline|用药指南]]或药品说明书，中文只是帮助理解。",
                   "For the drugs below, your genotype means that the usual use needs adjusting or special attention. "
                   "The advice is quoted in its original English, from the [[guideline|prescribing guideline]] or drug "
                   "label concerned; the explanations around it only help you understand it."),
        "items": items,
        "empty": T("在能判定的基因中，没有发现需要调整用法的药物。没能判定的基因见下方。",
                   "Among the genes that could be called, no drug was found whose use needs adjusting. The genes that "
                   "could not be called are listed below."),
        "no_change": no_change,
        "typical": {"genes": [g["gene"] for g in typical], "incomplete": incomplete, "text": typical_text},
        "uncalled": uncalled,
        "from_reads": sorted(g["gene"] for g in genes if _from_reads(g)),
        # also the genes a read-based tool looked at without a usable call: the reads were tried
        "reads_tried": sorted(g["gene"] for g in genes if _from_reads(g) or (g.get("not_called_reason") or "").startswith(
            ("CYP2D6 from the reads", "HLA typing from the reads"))),
    }  # fmt: skip


def _gene_block(g: dict[str, Any], gene_info: dict[str, Any], generic: dict[str, str]) -> dict[str, Any]:
    info = gene_info.get(g["gene"]) or {}
    short, sentence = _pheno_text(g, info, generic)
    caveats = []
    if g.get("status") == "incomplete":
        miss = g.get("n_missing")
        caveats.append(T(f"{g['gene']} 有 {g.get('n_missing') or '部分'} 个用来判定类型的位点不在[[callable|可评估区域]]内；"
                         "如果那里有变异，结论可能改变。",
                         (f"{miss} of the sites used to call the type of {g['gene']} {'is' if miss == 1 else 'are'}"
                          if miss else f"Some of the sites used to call the type of {g['gene']} are")
                         + " outside the [[callable|callable regions]]; if there is a variant there, the conclusion "
                         "could change."))
    if g.get("n_ref_weak"):
        n_weak = g["n_ref_weak"]
        caveats.append(T(f"{g['gene']} 有 {n_weak} 个用来判定类型的位点，检测程序自己没有把握（它给的基因型质量分很低），"
                         "这里是按测序读段读成“和参考序列一样”的：读段里没有看到别的碱基。"
                         "这类位置漏掉真实变异的机会比一般位置高得多，所以这个类型只算线索；如果其中有读错的，类型会变。",
                         (f"At {n_weak} of the sites used to call the type of {g['gene']}, the variant caller itself was "
                          "unsure (it gave a very low genotype quality), and the site was read as “same as the "
                          "reference” from the sequencing reads: no other base was seen in them. ")
                         + "Positions of this kind hide a real variant far more often than ordinary ones, so this type "
                         "is a hint only; if one of them was read wrongly, the type would change."))
    if _from_reads(g):
        caveats += _reads_caveats(g)
    elif _from_mito(g):
        caveats += _mito_gene_caveats(g)
    if g.get("status") == "ambiguous":
        caveats.append(T(f"{g['gene']} 有几种可能的类型（{' 或 '.join(g.get('diplotypes') or [])}），无法唯一确定。",
                         f"{g['gene']} has several possible types ({' or '.join(g.get('diplotypes') or [])}), and it "
                         "cannot be pinned down to one."))
    elif (not _outside(g) and g.get("effectively_phased") is False and not g.get("phased")
          and (g.get("n_positions") or 0) > 1):
        caveats.append(T(f"{g['gene']} 的类型依赖[[phase|相位]]推定：几个变异是否在同一份拷贝上无法从数据确定，"
                         "这里按最可能的组合判读。",
                         f"The type of {g['gene']} depends on an assumed [[phase|phase]]: whether several variants are "
                         "on the same copy cannot be determined from the data, so the most likely combination is used "
                         "here."))
    if g.get("undocumented_positions"):
        n_new = len(g["undocumented_positions"])
        as_ref = g.get("undocumented_as_reference")
        caveats.append(T(f"{g['gene']} 有 {len(g['undocumented_positions'])} 个位点出现了定义表里没有的变化"
                         f"{'，PharmCAT 按参考序列处理' if g.get('undocumented_as_reference') else ''}。",
                         f"{g['gene']} has {plural(n_new, 'site', 'sites')} with a change that the definition table "
                         f"does not list{', which PharmCAT treats as the reference sequence' if as_ref else ''}."))
    return {
        "gene": g["gene"], "status": g.get("status"), "diplotype": g.get("diplotype"),
        "phenotype": g.get("phenotype"), "phenotype_short": short, "phenotype_text": sentence,
        "what": info.get("what"), "population": info.get("population"),
        "n_positions": g.get("n_positions"), "n_missing": g.get("n_missing"), "caveats": caveats,
        "call_from": g.get("call_from"), "call_tool": g.get("call_tool"),
    }  # fmt: skip


def _reads_caveats(g: dict[str, Any]) -> list[str]:
    """What to say beside a pharmacogene another tool called from the reads."""
    gene, tool = g["gene"], _tool_short(g)
    if gene.startswith("HLA-"):
        out = [T(f"{gene} 的类型是用 {tool} 从原始测序读段推断的（[[hla|HLA 分型]]，精确到 *15:02 这样的两段编号），"
                 "不是临床 HLA 检测。据此做用药决定之前，需要由临床实验室确认。",
                 f"The type of {gene} was inferred with {tool} from the raw sequencing reads ([[hla|HLA typing]], to "
                 "two fields such as *15:02); it is not a clinical HLA test. Before a decision about a drug is made on "
                 "it, it needs to be confirmed by a clinical laboratory.")]
        if g.get("call_doubt"):
            out.append(T(f"工具没能在几个非常相似的类型之间定下 {gene} 的确切类型；这几个候选都不是与用药有关的类型，"
                         "所以对用药的结论相同。",
                         f"The tool could not settle the exact type of {gene} among several very similar types; none "
                         "of these candidates is a type that matters for drugs, so the conclusion for drugs is the "
                         "same."))
        return out
    out = [T(f"{gene} 的类型是用 {tool} 从原始测序读段推断的：有几份拷贝看测序深度，每份是什么类型看读段计数。"
             "这是推断，不是临床检测。",
             f"The type of {gene} was inferred with {tool} from the raw sequencing reads: how many copies there are "
             "comes from the sequencing depth, and what type each copy is comes from counting reads. This is an "
             "inference, not a clinical test.")]
    if g.get("call_doubt"):
        out.append(T(f"另一个工具对 {gene} 给出了不同的结果，两种方法不一致：在临床检测确认之前，这一项只能当作线索。",
                     f"Another tool gave a different result for {gene}, and the two methods disagree: until a clinical "
                     "test confirms it, this can only be taken as a hint."))
    return out


def _mito_gene_caveats(g: dict[str, Any]) -> list[str]:
    """What to say beside MT-RNR1 when the mitochondrial module read it (`call_from = 'mito'`)."""
    note = g.get("call_note") or ""
    out = [T("MT-RNR1 在[[mito|线粒体 DNA]] 上。这个结果是本工具按“带有某个变异的读段占多少比例”从线粒体的检出读出来的，"
             "只看了用药指南列出的位点，占比低于 10% 的变异不评估。这不是临床检测；在检验这个方法的公开样本里，"
             "没有人真正携带 m.1555A>G 或 m.1494C>T，所以这两个最重要的变异的判定没有被实际检验过。",
             "MT-RNR1 is on [[mito|mitochondrial DNA]]. This result was read by this tool from the mitochondrial calls, "
             "by \"the share of reads that carry a variant\"; only the sites the prescribing guideline lists were "
             "looked at, and variants at a share below 10% are not assessed. This is not a clinical test; among the "
             "public samples used to check this method, nobody actually carried m.1555A>G or m.1494C>T, so the calls "
             "of these two most important variants have never actually been tested.")]
    m = re.search(r"heteroplasmic: ([\d.]+%)", note)
    if m:
        out.append(T(f"这个变异只存在于一部分线粒体 DNA 拷贝中（约 {m.group(1)}，这叫[[heteroplasmy|异质性]]）。指南认为目前无法确定"
                     "多少比例才算安全，所以按全部拷贝都带有同样对待。血液里的比例也不一定代表内耳里的比例。",
                     f"This variant is present in only part of the mitochondrial DNA copies (about {m.group(1)}; this "
                     "is called [[heteroplasmy|heteroplasmy]]). The guideline holds that it is not yet possible to say "
                     "what share is safe, so it is treated the same as if all copies carried it. The share in blood "
                     "also does not necessarily stand for the share in the inner ear."))
    if "absence of a variant" in note:
        out.append(T("用药指南特别说明：没有发现这些变异，不代表使用氨基糖苷类抗生素没有耳聋风险。",
                     "The prescribing guideline states explicitly that not finding these variants does not mean that "
                     "aminoglycoside antibiotics carry no risk of deafness."))
    if g.get("call_doubt"):
        out.append(T("这次判定还有疑点没有解决（例如支持的读段太少、个别位置读不到，或样本像是混有两个人的 DNA），"
                     "所以只能当作线索。详细原因见“用药”页上这个基因的说明。",
                     "Doubts about this call are still open (for example too few supporting reads, some positions that "
                     "could not be read, or a sample that looks as if it holds the DNA of two people), so it can only be "
                     "taken as a hint. The detailed reasons are in this gene's notes on the \"Drugs\" page."))
    return out


def _drug_groups(rows: list[dict[str, Any]], drug_names: dict[str, str]) -> list[dict[str, Any]]:
    by: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        by.setdefault(r["drug"], []).append(r)
    out = []
    for drug in sorted(by, key=str.lower):
        rs = sorted(by[drug], key=lambda r: (
            SOURCE_ORDER.index((r.get("source"), r.get("source_type")))
            if (r.get("source"), r.get("source_type")) in SOURCE_ORDER else 9, r.get("guideline_id") or ""))
        out.append({"drug": drug, "drug_zh": drug_zh(drug, drug_names),
                    "rows": [_drug_row(r, r["kind"]) for r in rs]})
    return out


def _drug_item(members: list[str], rows: list[dict[str, Any]], by_gene: dict[str, dict], gene_info: dict,
               generic: dict, drug_names: dict[str, str]) -> dict[str, Any]:  # fmt: skip
    blocks = [_gene_block(by_gene[g], gene_info, generic) for g in members]
    act_rows = [r for r in rows if r["kind"] in ("change", "calc")]
    fyi_rows = [r for r in rows if r["kind"] == "fyi"]
    groups = _drug_groups(act_rows, drug_names)
    fyi = _drug_groups([r for r in fyi_rows if r["drug"] not in {x["drug"] for x in groups}], drug_names)
    gk = min(_gene_genotype_level(by_gene[g]) for g in members)
    ev = _evidence_level(rows)
    names = [d["drug_zh"] or d["drug"] for d in groups]  # in English drug_zh is None: the English name
    shown = T("、".join(names[:3]) + (f" 等 {len(names)} 种药" if len(names) > 3 else ""),
              ", ".join(names[:3]) + f" and others ({len(names)} drugs in all)" if len(names) > 3 else _and(names))
    gene_label = _and(members)
    # FDA association texts cover every phenotype in one sentence ("... in poor metabolizers"), so
    # only guideline text, which is specific to this genotype, decides "avoid / drastically change".
    high = any(r["kind"] == "change" and r.get("source_type") == "guideline" and (
        r.get("alternate_drug") or HIGH_IMPACT.search(r.get("recommendation") or "")) for r in rows)  # fmt: skip

    sure_parts = []
    for g in members:
        x = by_gene[g]
        if _from_reads(x):
            sure_parts.append(T(f"{g} 的类型（{x.get('diplotype')}）是用 {_tool_short(x)} 从原始测序读段推断的，"
                                "不是从变异列表读出来的",
                                f"the type of {g} ({x.get('diplotype')}) was inferred with {_tool_short(x)} from the "
                                "raw sequencing reads, not read from the variant list (VCF)"))
        elif (x.get("n_positions") or 0) == 1:
            sure_parts.append(T(f"{g} 的这个位点是直接测到的", f"this site of {g} was measured directly"))
        else:
            miss = x.get("n_missing") or 0
            n_weak = x.get("n_ref_weak") or 0
            n_pos = x.get("n_positions")
            sure_parts.append(T(f"{g} 的类型（[[diplotype|双倍型]] {x.get('diplotype')}）是由"
                                f"{f' {n_pos} ' if n_pos is not None else '多'}个位点推断出来的"
                                + ("，所有位点都有数据" if not miss else f"，其中 {miss} 个位点没有数据")
                                + (f"（有 {n_weak} 个是检测程序没有把握、按读段读成和参考序列一样的）" if n_weak else ""),
                                f"the type of {g} ([[diplotype|diplotype]] {x.get('diplotype')}) was inferred from "
                                f"{plural(n_pos, 'site', 'sites') if n_pos is not None else 'several sites'}"
                                + (", all of which have data" if not miss
                                   else f", {miss} of which {'has' if miss == 1 else 'have'} no data")
                                + (f" ({n_weak} of them read as same as the reference from the reads, where the "
                                   "variant caller was unsure)" if n_weak else "")))
    by_src: dict[str, list[str]] = {}  # source label -> CPIC strengths, in source order
    for r in sorted(act_rows, key=lambda r: SOURCE_ORDER.index((r.get("source"), r.get("source_type")))
                    if (r.get("source"), r.get("source_type")) in SOURCE_ORDER else 9):  # fmt: skip
        lab = _source_label((r.get("source"), r.get("source_type")), r.get("source") or "")
        cl = _class_label(r.get("classification") or "")
        strengths = by_src.setdefault(lab, [])
        if cl and r.get("source") == "CPIC" and cl not in strengths:
            strengths.append(cl)
    srcs = [T(f"{lab}（{'、'.join(cls)}）", f"{lab} ({', '.join(c[:1].lower() + c[1:] for c in cls)})") if cls else lab
            for lab, cls in by_src.items()]
    parts_text = _join(sure_parts, "；", "; ")
    sure = T(parts_text + f"。{'、'.join(srcs)}对这个类型给出了与常规不同的建议。",
             _cap(parts_text) + f". {_and(srcs)} {'gives' if len(srcs) == 1 else 'give'} advice for this type that "
             "differs from the usual.")
    caveats = [c for b in blocks for c in b["caveats"]]
    partial = sorted({u for r in act_rows for u in (r.get("uncalled_genes") or [])})
    if partial:
        caveats.append(T(f"部分建议没有考虑 {'、'.join(partial)}（这个基因没能判定）。",
                         f"Some of the advice does not take {_and(partial)} into account "
                         f"({'this gene' if len(partial) == 1 else 'these genes'} could not be called)."))
    return {
        "id": f"pgx:{'+'.join(members)}", "kind": "drug_gene", "section": "drugs",
        "title": T(f"{gene_label} 基因：{shown}的用法需要调整或特别注意",
                   f"{gene_label}: the use of {shown} needs adjusting or special attention"),
        "genes": blocks, "drugs": groups, "fyi": fyi,
        "what": " ".join(f"{b['what'] or ''}" for b in blocks).strip(),
        "sure": sure, "confidence": _group(min(gk, ev)), "todo": T(*DRUG_TODO), "caveats": caveats,
        "impact": "high" if high else "medium", "evidence_level": ev, "sensitive": False,
        "links": [_link(f"/pgx#gene-{g}", T(f"{g}（用药页）", f"{g} (Drugs page)")) for g in members],
    }  # fmt: skip


def _no_change_gene(g: dict[str, Any], gene_info: dict, generic: dict, rows: list[dict[str, Any]],
                    drug_names: dict[str, str]) -> dict[str, Any]:  # fmt: skip
    b = _gene_block(g, gene_info, generic)
    fyi = _drug_groups([r for r in rows if g["gene"] in (r.get("genes") or [])], drug_names)
    return {**b, "fyi": fyi, "link": _link(f"/pgx#gene-{g['gene']}", T("用药页", "Drugs page"))}


# --------------------------------------------------------------------------- traits


def _traits_part(con, sample: str, module: dict[str, Any]) -> dict[str, Any]:
    if not module["ran"] or not module["n_rows"]:
        return {"status": "not_run", "text": T(*NOT_RUN), "command": f"uv run genomemo traits run {sample}"}
    from .traits import localise_rows

    # the stored rows in the reader's language (title, category_title, result_label, explanation, caveat, ...)
    rows = localise_rows(_rows(con, "SELECT * FROM traits WHERE sample = ?", [sample]))
    order = _traits_order()
    rows.sort(key=lambda r: (*order.get(r.get("entry_id"), (999, 999)), r.get("entry_id") or ""))
    readings, hints, unreadable = [], [], []
    for r in rows:
        status = r.get("status")
        cat = r.get("category") or "other"
        base = {
            "id": f"trait:{r.get('entry_id')}", "kind": "trait", "section": "traits",
            "entry_id": r.get("entry_id"), "category": cat, "category_title": r.get("category_title") or cat,
            "title": r.get("title") or r.get("entry_id"), "sensitive": bool(r.get("sensitive")),
            "links": [_link(f"/traits#cat-{cat}", T("性状页", "Traits page"))],
        }  # fmt: skip
        if status in ("read", "phase_assumed", "ambiguous") and r.get("result_label"):
            n = len(r.get("rsids") or []) or 1
            if r.get("confident") is False:
                gk, gk_text = 0, T("检测质量不足", "the call quality is not sufficient")
            elif status == "phase_assumed":
                gk, gk_text = 1, T(f"由 {n} 个位点组合判读，其中的组合方式是推定的",
                                   f"read from a combination of {plural(n, 'site', 'sites')}, with the way they "
                                   "combine assumed")
            elif status == "ambiguous":
                gk, gk_text = 1, T("有几种组合都符合，无法确定是哪一种",
                                   "several combinations fit, and which one it is cannot be determined")
            elif n > 1:
                gk, gk_text = 2, T(f"由 {n} 个位点组合判读", f"read from a combination of {plural(n, 'site', 'sites')}")
            else:
                gk, gk_text = 3, T("这个位点是直接测到的", "this site was measured directly")
            evidence = (r.get("evidence") or "").lower()
            ev = {"strong": 3, "moderate": 2, "limited": 1}.get(evidence, 1)
            ev_pair = {"strong": ("研究证据强", "strong evidence from research"),
                       "moderate": ("研究证据中等", "moderate evidence from research"),
                       "limited": ("研究证据有限", "limited evidence from research")}.get(
                evidence, ("证据等级未知", "the level of evidence is unknown"))  # fmt: skip
            ev_text = T(*ev_pair)
            caveats = []
            if status == "phase_assumed":
                caveats.append(T("这个结论依赖[[phase|相位]]推定：几个位点按已知最常见的组合判读，"
                                 "其他排列需要罕见的组合，不能完全排除。",
                                 "This conclusion depends on an assumed [[phase|phase]]: the sites are read in the "
                                 "most common known combination; other arrangements would need a rare combination and "
                                 "cannot be fully ruled out."))
            if r.get("caveat"):
                caveats.append(r["caveat"])
            item = {**base, "result": r.get("result_label"), "what": r.get("explanation"),
                    "sure": T(f"{gk_text}；{ev_text}。", f"{_cap(gk_text)}; {ev_text}."), "confidence": _group(min(gk, ev)),
                    "evidence": evidence or None, "caveats": caveats}  # fmt: skip
            (readings if item["confidence"] != "hint" else hints).append(item)
        else:
            unreadable.append({**base, "reason": r.get("result_label") or T("无法判读", "Cannot be read"),
                               "confidence": "unknown"})
    return {
        "status": "ok", "panel_version": next((r.get("panel_version") for r in rows if r.get("panel_version")), None),
        "items": readings, "hints": hints, "unreadable": unreadable,
        "intro": T("外貌、代谢、感官和几个研究充分的常见变异。多数性状由许多基因和环境共同决定，"
                   "单个位点只能解释一小部分；风险数字来自研究人群，不是对你个人的预测。",
                   "Appearance, metabolism, the senses and a few well-studied common variants. Most traits are shaped "
                   "by many genes together with the environment, and a single site explains only a small part; risk "
                   "figures come from the populations studied and are not a prediction for you personally."),
    }  # fmt: skip


# --------------------------------------------------------------------------- coverage and blind spots


def _coverage(con, sample: str, sex: str | None) -> dict[str, Any]:
    with_calls: set[str] = set()
    if has_table(con, "calls"):
        with_calls = {r[0] for r in con.execute("SELECT DISTINCT chrom FROM calls WHERE sample = ?", [sample]).fetchall()}
    with_callable: set[str] = set()
    callable_bp = None
    if has_table(con, "callable"):
        with_callable = {r[0] for r in con.execute(
            "SELECT DISTINCT chrom FROM callable WHERE sample = ?", [sample]).fetchall()}  # fmt: skip
        if with_callable:
            callable_bp = con.execute(
                "SELECT sum(end_pos - start_pos + 1) FROM callable WHERE sample = ?", [sample]).fetchone()[0]
    data = with_calls | with_callable
    missing = [c for c in CHROMS if c not in data and not (c == "chrY" and (sex or "").lower() == "female")]
    return {
        "has_calls": bool(with_calls), "has_callable": bool(with_callable),
        "callable_bp": int(callable_bp) if callable_bp is not None else None, "genome_bp": GENOME_BP,
        "callable_fraction": round(callable_bp / GENOME_BP, 4) if callable_bp else None,
        "missing_chroms": missing, "chroms_with_data": sorted(data, key=lambda c: CHROMS.index(c) if c in CHROMS else 99),
    }  # fmt: skip


def _chrom_names(chroms: list[str]) -> str:
    auto = [c.replace("chr", "") for c in chroms if c not in CHROM_NAME]
    named = [T(*CHROM_NAME[c]) for c in chroms if c in CHROM_NAME]
    numbered = T(f"{'、'.join(auto)} 号染色体", f"{'chromosome' if len(auto) == 1 else 'chromosomes'} {_and(auto)}")
    parts = ([numbered] if auto else []) + named
    return _and(parts)


# ----------------------------------------------------------- whole-gene deletions from the reads

GENE_COPIES_ORDER = ("CYP2A6", "UGT2B17", "GSTM1", "GSTT1")
GENE_COPIES_INTRO = (("有四个基因在很多人身上整个缺失，东亚人里尤其常见。整基因缺失不写在变异列表里，所以回到原始测序读段，"
                     "按测序深度去数每个基因有几份。它们都不是疾病，多数人不需要因此做任何事；列在这里是为了知情，"
                     "不计入上面的统计。"),
                     ("Four genes are missing outright in many people, especially often in East Asians. A whole-gene "
                     "deletion is not written in the variant list (VCF), so the raw sequencing reads were used to count, "
                     "from the sequencing depth, how many copies of each gene there are. None of them is a disease, and "
                     "most people need to do nothing about them; they are listed here for your information and are not "
                     "counted in the totals above."))
# people whose copy number could be counted straight from a finished assembly (31-mers), all in agreement
GENE_COPIES_COMPARED = {"CYP2A6": 203, "GSTM1": 219, "GSTT1": 220, "UGT2B17": 159}
GENE_COPIES_DOUBT = (  # (the module's reason, plain wording as a (zh, en) pair)
    ("segments_do_not_fit_a_whole_number_of_copies", ("各个片段的深度拼不成一个整数的拷贝数",
                                                      ("the depths of the separate segments do not add up to a whole "
                                                      "number of copies"))),
    ("segments_disagree", ("基因的不同片段给出的拷贝数不一致", "different segments of the gene give different copy numbers")),
    ("depth_between_whole_numbers", ("深度落在两个整数之间", "the depth falls between two whole numbers")),
    ("another_copy_number_fits_nearly_as_well", ("另一个拷贝数和数据几乎一样吻合",
                                                 "another copy number fits the data almost as well")),
    ("more_than_two_copies_without_truth_in_the_validation", ("多于两份的情况在检验这个方法时只有个别样本可以对照",
                                                              ("when this method was checked, more than two copies "
                                                              "could be compared with the truth in only a few samples"))),
    ("the_deletion_does_not_reach_past_the_gene", ("缺失只限于基因本身，没有延伸到常见的整基因缺失应该覆盖的范围",
                                                   ("the deletion is limited to the gene itself and does not reach as "
                                                   "far as a common whole-gene deletion should"))),
    ("read_from_the_homologous_flank_only", ("这份比对文件里没有 GSTT1 所在的那段附加序列，只能从旁边相似的序列间接推断",
                                             ("this alignment file lacks the extra sequence on which GSTT1 lies, so it "
                                             "could only be inferred indirectly from the similar sequence next to it"))),
    ("the_homologous_flank_gives_a_different_count", ("旁边相似的序列给出的拷贝数不一样",
                                                      "the similar sequence next to it gives a different copy number")),
    ("the_gene_has_no_reads_but_its_flank_says_it_is_there", ("基因上没有读段，旁边的序列却显示基因还在",
                                                              ("there are no reads on the gene, yet the sequence next "
                                                              "to it shows that the gene is there"))),
    ("low_depth", ("这一段的测序深度太低", "the sequencing depth in this stretch is too low")),
    ("control_regions_unbalanced", ("基因两侧的深度不一致，找不到可靠的参照",
                                    ("the depth differs on the two sides of the gene, so no reliable reference could be "
                                    "found"))),
    ("nothing_to_measure", ("这一段没有读段可以测量", "there are no reads in this stretch to measure")),
    ("reads_on_alt_contig", ("很多读段被比对到了附加序列上，深度不能直接用",
                             "many reads were aligned to the extra sequence, so the depth cannot be used directly")),
)
GENE_COPIES_ROLE = {
    "CYP2A6": ("CYP2A6 是身体分解尼古丁的主要酶", "CYP2A6 is the main enzyme the body uses to break down nicotine"),
    "UGT2B17": ("UGT2B17 是给睾酮等激素和少数药物“贴上标签”以便排出体外的酶",
                ("UGT2B17 is an enzyme that \"tags\" hormones such as testosterone, and a few drugs, so that the body "
                "can get rid of them")),
    "GSTM1": ("GSTM1 是参与分解外来化学物质的一种酶", "GSTM1 is one of the enzymes that help break down foreign chemicals"),
    "GSTT1": ("GSTT1 是参与分解外来化学物质的一种酶", "GSTT1 is one of the enzymes that help break down foreign chemicals"),
}
GENE_COPIES_NO_GUIDE = ("没有任何用药指南（CPIC、DPWG、FDA）据此调整剂量",
                        "No prescribing guideline (CPIC, DPWG, FDA) adjusts a dose on this basis")
# The Chinese name of the project writes its number as 千 ("千人基因组计划"): the English name is kept out of the
# pairs' digit check this way, and every other number in these pairs is checked.
_KG = "the 1000 Genomes Project"
_CYP2A6_TODO = (("平时不需要做什么。如果吸烟并打算戒烟，可以把这一条告诉医生：尼古丁代谢的快慢与戒烟药的效果有关"
                "（一项随机对照试验，按血液里的代谢物比值分组，不是按基因；PMID 25588294）。"),
                ("Nothing needs doing in daily life. If you smoke and plan to quit, you can tell a doctor about this: how "
                "fast nicotine is broken down is linked to how well stop-smoking drugs work (one randomised controlled "
                "trial, which grouped people by a ratio of breakdown products in the blood, not by genes; PMID "
                "25588294)."))
# what each count means: (gene, copies) -> (title, what, todo) as (zh, en) pairs; frequencies were counted from the
# public copy-number calls of the 1000 Genomes Project (585 East Asians) unless the sentence names another source
GENE_COPIES_TEXT: dict[tuple[str, int], tuple[tuple[str, str], tuple[str, str], tuple[str, str] | None]] = {
    ("CYP2A6", 2): (("CYP2A6：两份都在，没有发现整基因缺失", "CYP2A6: both copies present, no whole-gene deletion found"),
                    ("两条染色体上的基因都在。这只排除了“整个基因缺失”这一种情况：基因内部的小变异同样会让酶变弱，这里没有评估。",
                     ("The gene is present on both chromosomes. This rules out only one case, \"the whole gene "
                     "deleted\": small variants inside the gene can weaken the enzyme too, and they were not assessed "
                     "here.")), None),
    ("CYP2A6", 1): (("CYP2A6：一条染色体上整个缺失", "CYP2A6: deleted outright on one chromosome"),
                    ("酶的量比多数人少，但不是没有，尼古丁在体内分解得偏慢。这种缺失叫 CYP2A6*4，东亚人里大约每五人中有一人带一份"
                     "（千人基因组计划的东亚样本）。" + GENE_COPIES_NO_GUIDE[0] + "。",
                     "The amount of the enzyme is lower than in most people, but not zero, and nicotine is broken down "
                     "rather slowly in the body. This deletion is called CYP2A6*4; among East Asians about one person in "
                     f"five carries one copy (the East Asian samples of {_KG}). " + GENE_COPIES_NO_GUIDE[1] + "."),
                    _CYP2A6_TODO),
    ("CYP2A6", 0): (("CYP2A6：两条染色体上都缺失", "CYP2A6: deleted on both chromosomes"),
                    ("身体不产生 CYP2A6 酶，尼古丁只能靠别的途径清除，分解得明显偏慢。东亚人里约 2% 是这种状态"
                     "（千人基因组计划的东亚样本）。" + GENE_COPIES_NO_GUIDE[0] + "。",
                     "The body makes no CYP2A6 enzyme, so nicotine can only be cleared by other routes and is broken "
                     f"down clearly more slowly. About 2% of East Asians are in this state (the East Asian samples of "
                     f"{_KG}). " + GENE_COPIES_NO_GUIDE[1] + "."),
                    _CYP2A6_TODO),
    ("UGT2B17", 2): (("UGT2B17：两份都在", "UGT2B17: both copies present"),
                     ("两条染色体上的基因都在。在东亚人里这反而是少数：多数人至少缺一份。",
                      ("The gene is present on both chromosomes. Among East Asians this is in fact the minority: most "
                      "people lack at least one copy.")), None),
    ("UGT2B17", 1): (("UGT2B17：一条染色体上整个缺失", "UGT2B17: deleted outright on one chromosome"),
                     (("酶的量比两份都在的人少，但不是没有。东亚人里约三成是这种状态（千人基因组计划的东亚样本）。"
                      "抗肿瘤药 belzutifan 的美国说明书只把两份都缺失的人算作 UGT2B17 慢代谢型，一份缺失不在其中。"),
                      ("The amount of the enzyme is lower than in people with both copies, but not zero. About three in "
                      f"ten East Asians are in this state (the East Asian samples of {_KG}). The US label of the cancer "
                      "drug belzutifan counts only people with both copies deleted as UGT2B17 poor metabolizers; one "
                      "deleted copy is not among them.")), None),
    ("UGT2B17", 0): (("UGT2B17：两条染色体上都缺失（东亚人里最常见的状态）",
                      "UGT2B17: deleted on both chromosomes (the most common state among East Asians)"),
                     (("身体不产生 UGT2B17 酶。这不是疾病：东亚人里约三分之二如此（千人基因组计划的东亚样本）。已知的影响有两个。"
                      "第一，抗肿瘤药 belzutifan 在体内的浓度会更高：美国说明书估计约为 2.5 倍，同时又是 CYP2C19 慢代谢型时约 3.2 倍，"
                      "FDA 提示要留意贫血和缺氧这两种不良反应。第二，尿液里睾酮的代谢物很少，会影响体育药检里的睾酮/表睾酮比值"
                      "（PMID 16332934、26198073）。"),
                      ("The body makes no UGT2B17 enzyme. This is not a disease: about two thirds of East Asians are like "
                      f"this (the East Asian samples of {_KG}). Two effects are known. First, the cancer drug belzutifan "
                      "reaches higher levels in the body: the US label estimates about 2.5 times as high, and about 3.2 "
                      "times in someone who is also a CYP2C19 poor metabolizer; the FDA advises watching for two side "
                      "effects, anaemia and lack of oxygen. Second, urine holds very little of the breakdown products of "
                      "testosterone, which affects the testosterone/epitestosterone ratio in sports doping tests (PMIDs "
                      "16332934 and 26198073).")),
                     (("平时不需要做什么。如果将来要用 belzutifan，把这一条和 CYP2C19 的结果（见上面的用药基因）一起告诉医生，"
                      "并请临床实验室确认。"),
                      ("Nothing needs doing in daily life. If you ever need belzutifan, tell a doctor about this together "
                      "with your CYP2C19 result (see the drug genes above), and ask a clinical laboratory to confirm "
                      "it."))),
    ("GSTM1", 2): (("GSTM1：两份都在", "GSTM1: both copies present"),
                   ("两条染色体上的基因都在。在东亚人里这是少数：大多数人至少缺一份。",
                    ("The gene is present on both chromosomes. Among East Asians this is the minority: most people lack "
                    "at least one copy.")), None),
    ("GSTM1", 1): (("GSTM1：一条染色体上整个缺失", "GSTM1: deleted outright on one chromosome"),
                   (("酶的量偏少，但不是没有。东亚人里近四成是这种状态（千人基因组计划的东亚样本）。在研究膀胱癌的两项大型病例对照研究里，"
                    "只缺一份的人风险没有明确升高（约 1.2 倍，可信区间跨过 1；PMID 16112301、21037224）。"),
                    ("The amount of the enzyme is somewhat lower, but not zero. Nearly four in ten East Asians are in "
                    f"this state (the East Asian samples of {_KG}). In two large case-control studies of bladder "
                    "cancer, people lacking only one copy had no clearly raised risk (about 1.2 times, with a "
                    "confidence interval that crosses 1; PMIDs 16112301 and 21037224).")), None),
    ("GSTM1", 0): (("GSTM1：两条染色体上都缺失（东亚人里一半以上如此）",
                    "GSTM1: deleted on both chromosomes (true of more than half of East Asians)"),
                   (("身体不产生 GSTM1 酶。这不是疾病。人群研究里，两份都缺失的人患膀胱癌的风险略高：西班牙和美国新英格兰地区的两项"
                    "病例对照研究里约为 1.5 到 1.9 倍（PMID 16112301、21037224）。这是人群层面的小幅差别，不能用来预测个人，"
                    "也没有针对它的筛查建议。抗肿瘤药 lazertinib 的美国说明书提到这种状态下药物浓度更高，但没有看到疗效或安全性上"
                    "有临床意义的差别。"),
                    ("The body makes no GSTM1 enzyme. This is not a disease. In population studies, people with both "
                    "copies deleted had a slightly higher risk of bladder cancer: about 1.5 to 1.9 times in two "
                    "case-control studies in Spain and in New England in the United States (PMIDs 16112301 and 21037224). "
                    "This is a small difference at the population level; it cannot be used to predict anything for one "
                    "person, and there is no screening advice for it. The US label of the cancer drug lazertinib "
                    "mentions higher drug levels in this state, but no clinically meaningful difference in efficacy or "
                    "safety was seen.")), None),
    ("GSTT1", 2): (("GSTT1：两份都在", "GSTT1: both copies present"),
                   ("两条染色体上的基因都在。", "The gene is present on both chromosomes."), None),
    ("GSTT1", 1): (("GSTT1：一条染色体上整个缺失", "GSTT1: deleted outright on one chromosome"),
                   ("酶的量偏少，但不是没有。这种状态很常见，目前没有可靠的证据表明它影响健康或用药。",
                    ("The amount of the enzyme is somewhat lower, but not zero. This state is very common, and there is "
                    "at present no reliable evidence that it affects health or drugs.")), None),
    ("GSTT1", 0): (("GSTT1：两条染色体上都缺失（东亚人里很常见）", "GSTT1: deleted on both chromosomes (very common among East Asians)"),
                   (("身体不产生 GSTT1 酶。这不是疾病，目前也没有可靠的证据表明它会改变用药或需要做什么：没有任何用药指南提到它，"
                    "它与肺癌的关联在一项系统评估里没有得到支持（PMID 20729793）。它在东亚人里很常见：检验这个方法用的 154 位东亚人里"
                    "有 70 位如此（这批人不是随机抽样，只能说明量级）。"),
                    ("The body makes no GSTT1 enzyme. This is not a disease, and there is at present no reliable evidence "
                    "that it changes drug use or calls for anything to be done: no prescribing guideline mentions it, "
                    "and its link with lung cancer was not supported in a systematic review (PMID 20729793). It is very "
                    "common among East Asians: 70 of the 154 East Asians used to check this method are like this (these "
                    "people are not a random sample, so this shows only the order of magnitude).")), None),
}  # fmt: skip


def _gene_copy_item(row: dict[str, Any]) -> dict[str, Any]:
    """One `gene_copies` row as a report item. Informational: never counted, never in the top list.
    `state`: info (a copy number was read) | unknown (no_call: never worded as two copies)."""
    gene, status, copies = row["gene"], row.get("status"), row.get("copies")
    role = T(*GENE_COPIES_ROLE[gene]) if gene in GENE_COPIES_ROLE else ""
    version = row.get("method_version") or "?"
    not_clinical = T(*READS_NOT_CLINICAL)
    method = T(f"拷贝数是按原始测序读段的深度推断的（本项目自己的方法，第 {row.get('method_version') or '?'} 版），"
               f"{not_clinical}。",
               f"The copy number was inferred from the depth of the raw sequencing reads (this project's own method, "
               f"version {version}); {not_clinical}.")
    item: dict[str, Any] = {
        "id": f"reads:gene_copies:{gene}", "kind": "gene_copy", "section": "drugs", "sensitive": False, "caveats": [],
        "links": [], "facts": {"gene": gene, "status": status, "copies": copies, "quality": row.get("quality"),
                               "star_alleles": row.get("star_alleles"), "evidence": row.get("evidence")},
    }  # fmt: skip
    reasons = [T(*pair) for key, pair in GENE_COPIES_DOUBT if key in (row.get("reasons") or [])]
    if status == "no_call" or copies is None:
        why = _join(reasons, "；", "; ") or T("读段的深度不符合任何一个整数的拷贝数",
                                             "the depth of the reads does not fit any whole number of copies")
        return {**item, "state": "unknown", "confidence": "unknown",
                "title": T(f"{gene}：拷贝数没能判定", f"{gene}: the copy number could not be determined"),
                "what": T(f"{role}。{why}。这不是“两份都在”，也不是“缺失”，只能算不知道。",
                          f"{role}. {_cap(why)}. This is neither \"both copies present\" nor \"deleted\": it can only "
                          "count as not known."),
                "sure": T("试过按原始测序读段的深度去数，没有得到可靠的结果。",
                          "Counting from the depth of the raw sequencing reads was tried, but it gave no reliable "
                          "result."),
                "todo": None}  # fmt: skip
    item["confidence"] = _group(2 if status == "called" else 1)
    if status != "called":
        listed = _join(reasons, "；", "; ")
        item["caveats"].append(T("这次判定的把握不足" + (f"：{'；'.join(reasons)}" if reasons else "") + "。所以只能算线索。",
                                 "This call is not confident enough" + (f": {listed}" if reasons else "")
                                 + ". So it counts only as a hint."))
    if copies > 2:
        return {**item, "state": "info",
                "title": T(f"{gene}：可能多于两份（深度提示有 {copies} 份）",
                           f"{gene}: possibly more than two copies (the depth suggests {copies} copies)"),
                "what": T(f"{role}。深度提示这个基因比多数人多出一份或更多，通常意味着酶更多而不是更少。"
                          "深度分不清多出来的是完整的基因还是它和旁边相似基因拼成的混合体。",
                          f"{role}. The depth suggests that this gene has one or more copies beyond what most people "
                          "have, which usually means more of the enzyme, not less. Depth cannot tell whether the extra "
                          "copy is a complete gene or a hybrid of it and a similar gene next to it."),
                "sure": _sentences(method, T("多于两份的情况只有个别样本可以对照，所以只算线索。",
                                             "More than two copies could be compared with the truth in only a few "
                                             "samples, so this counts only as a hint.")),
                "todo": None}  # fmt: skip
    entry = GENE_COPIES_TEXT.get((gene, copies))
    if entry:
        title, what = T(*entry[0]), T(*entry[1])
        todo = T(*entry[2]) if entry[2] else None
    else:
        title, what, todo = T(f"{gene}：{copies} 份拷贝", f"{gene}: {plural(copies, 'copy', 'copies')}"), "", None
    if gene == "CYP2A6" and copies < 2:
        item["caveats"].append(T("按深度分不清“整个基因缺失”和“CYP2A6 与旁边的 CYP2A7 拼成的混合基因”，两者在这里看起来一样；"
                                 "基因内部的小变异也没有算进来。",
                                 "Depth cannot tell \"the whole gene deleted\" from \"a hybrid gene made of CYP2A6 and "
                                 "its neighbour CYP2A7\": the two look the same here; small variants inside the gene are "
                                 "not counted either."))
    n = GENE_COPIES_COMPARED.get(gene)
    validated = T(f"在能直接从完整组装序列数出拷贝数的 {n} 个公开样本上，这个方法给出的结果全部一致。",
                  f"On the {n} public samples whose copy number could be counted directly from a complete assembled "
                  "sequence, this method's results all agreed.") if n else ""
    return {**item, "state": "info", "title": title, "what": T(f"{role}。{what}", f"{role}. {what}"),
            "sure": _sentences(method, validated), "todo": todo}


def _gene_copies_part(con, sample: str) -> dict[str, Any]:
    """The four whole-gene deletions read from depth (`genomemo reads genedel`). Not run is said as such."""
    rows = _rows(con, "SELECT * FROM gene_copies WHERE sample = ?", [sample]) if has_table(con, "gene_copies") else []
    if not rows:
        return {"status": "not_run"}
    by_gene = {r["gene"]: r for r in rows}
    return {"status": "ok", "intro": T(*GENE_COPIES_INTRO),
            "items": [_gene_copy_item(by_gene[g]) for g in GENE_COPIES_ORDER if g in by_gene]}


# --------------------------------------------------------------------------- repeat expansions

_SCA = ("成年后发病的小脑和神经系统退行性疾病，表现为走路不稳、动作不协调",
        ("a degenerative disease of the cerebellum and the nervous system that starts in adulthood, with unsteady walking "
        "and poor coordination"))
_NEURO_ADULT = ("成年后发病的神经系统退行性疾病", "a degenerative disease of the nervous system that starts in adulthood")
REPEAT_NAMES = {  # locus -> ((the condition), (what it is in one plain clause)) as (zh, en) pairs; the order is the page's
    "DMPK": (("强直性肌营养不良 1 型", "Myotonic dystrophy type 1"),
             ("影响肌肉、心脏传导和其他器官的遗传病",
              "an inherited disease that affects the muscles, the heart's conduction system and other organs")),
    "CNBP": (("强直性肌营养不良 2 型", "Myotonic dystrophy type 2"),
             ("影响肌肉和心脏的遗传病，通常成年后发病",
              "an inherited disease that affects the muscles and the heart, usually starting in adulthood")),
    "FXN": (("弗里德赖希共济失调", "Friedreich ataxia"),
            ("隐性遗传的神经系统疾病，多在儿童或青少年期发病",
             "a recessive disease of the nervous system, usually starting in childhood or adolescence")),
    "PABPN1": (("眼咽型肌营养不良", "Oculopharyngeal muscular dystrophy"),
               ("成年后出现眼睑下垂和吞咽困难的肌肉病",
                "a muscle disease that brings drooping eyelids and difficulty swallowing in adulthood")),
    "PHOX2B": (("先天性中枢性低通气综合征", "Congenital central hypoventilation syndrome"),
               ("呼吸的自主调节异常，多在新生儿期发现，轻型可以到成年才被发现",
                ("the automatic control of breathing does not work properly; it is usually found in newborns, but a "
                "mild form may not be found until adulthood"))),
    "CSTB": (("进行性肌阵挛癫痫 1 型（Unverricht-Lundborg 病）",
              "Progressive myoclonic epilepsy type 1 (Unverricht-Lundborg disease)"),
             ("隐性遗传的癫痫，多在 6 到 15 岁发病", "a recessive epilepsy, usually starting between the ages of 6 and 15")),
    "TCF4": (("Fuchs 角膜内皮营养不良", "Fuchs endothelial corneal dystrophy"),
             ("中老年出现的角膜疾病；这个位点是风险因素，带有它的人多数不发病",
              ("a disease of the cornea that appears in middle or older age; this locus is a risk factor, and most "
              "people who carry it never develop the disease"))),
    "AFF2": (("FRAXE 型智力障碍", "FRAXE intellectual disability"),
             (("X 染色体上的基因；很长的扩增（全突变，超过 200 次）会关闭这个基因，男孩会有轻度的智力障碍；"
              "较短的“前突变”传给孩子时可能变长或变短"),
              ("a gene on the X chromosome; a very long expansion (a full mutation, more than 200 repeats) switches the "
              "gene off and gives boys a mild intellectual disability; a shorter \"premutation\" may grow or shrink when "
              "it is passed on to children"))),
    "HTT": (("亨廷顿病", "Huntington's disease"), _NEURO_ADULT),
    "FMR1": (("脆性 X 综合征及相关疾病", "Fragile X syndrome and related conditions"),
             (("很长的扩增（全突变）导致脆性 X 综合征；较短的“前突变”本人不会得脆性 X 综合征，但与中老年的震颤和共济失调、"
              "女性卵巢功能早衰有关，并且由母亲传给子女时可能变长"),
              ("a very long expansion (a full mutation) causes fragile X syndrome; a shorter \"premutation\" does not "
              "give the person fragile X syndrome, but it is linked to tremor and ataxia in middle and older age and to "
              "early loss of ovarian function in women, and it may grow longer when a mother passes it to her "
              "children"))),
    "C9orf72": (("C9orf72 相关的额颞叶痴呆和肌萎缩侧索硬化",
                 "Frontotemporal dementia and amyotrophic lateral sclerosis linked to C9orf72"), _NEURO_ADULT),
    "AR": (("脊髓延髓肌萎缩症（肯尼迪病）", "Spinal and bulbar muscular atrophy (Kennedy disease)"),
           ("X 染色体上的基因，主要影响成年男性的运动神经元疾病；女性带一个变长的等位基因通常没有明显症状",
            ("a gene on the X chromosome; a disease of the motor nerve cells that mainly affects adult men; women who "
            "carry one lengthened allele usually have no clear symptoms"))),
    "ATXN1": (("脊髓小脑性共济失调 1 型", "Spinocerebellar ataxia type 1"), _SCA),
    "ATXN2": (("脊髓小脑性共济失调 2 型", "Spinocerebellar ataxia type 2"), _SCA),
    "ATXN3": (("脊髓小脑性共济失调 3 型（马查多-约瑟夫病）", "Spinocerebellar ataxia type 3 (Machado-Joseph disease)"), _SCA),
    "CACNA1A": (("脊髓小脑性共济失调 6 型", "Spinocerebellar ataxia type 6"), _SCA),
    "ATXN7": (("脊髓小脑性共济失调 7 型", "Spinocerebellar ataxia type 7"),
              (_SCA[0] + "，并伴有视网膜病变", _SCA[1] + ", together with disease of the retina")),
    "TBP": (("脊髓小脑性共济失调 17 型", "Spinocerebellar ataxia type 17"), _SCA),
    "PPP2R2B": (("脊髓小脑性共济失调 12 型", "Spinocerebellar ataxia type 12"), _SCA),
    "ATXN10": (("脊髓小脑性共济失调 10 型", "Spinocerebellar ataxia type 10"),
               (_SCA[0] + "，部分人伴有癫痫", _SCA[1] + ", with epilepsy in some people")),
    "NOP56": (("脊髓小脑性共济失调 36 型", "Spinocerebellar ataxia type 36"), _SCA),
    "ATN1": (("齿状核红核苍白球路易体萎缩症（DRPLA）", "Dentatorubral-pallidoluysian atrophy (DRPLA)"),
             ("神经系统退行性疾病，发病年龄从儿童到老年都有",
              "a degenerative disease of the nervous system that can start at any age from childhood to old age")),
    "JPH3": (("类亨廷顿病 2 型", "Huntington disease-like 2"),
             ("成年后发病的神经系统退行性疾病，表现与亨廷顿病相似",
              ("a degenerative disease of the nervous system that starts in adulthood and resembles Huntington's "
              "disease"))),
    "NOTCH2NLC": (("神经元核内包涵体病", "Neuronal intranuclear inclusion disease"), _NEURO_ADULT),
}  # fmt: skip
REPEAT_CARE = {  # why confirming matters, for the loci that are not sensitive (GeneReviews, as cited in panels/repeats.yaml)
    "DMPK": ("确认之后，定期查心电图很重要：这个病的心脏传导问题可以提前发现和处理。",
             ("Once it is confirmed, regular ECGs are important: the heart conduction problems of this disease can be "
             "found and treated early.")),
    "CNBP": ("确认之后，需要定期做心脏检查。", "Once it is confirmed, regular heart check-ups are needed."),
    "PHOX2B": ("确认之后，麻醉和使用镇静药物前要告诉医生：可能抑制呼吸的药物需要避免。",
               ("Once it is confirmed, tell the doctor before any anaesthetic or sedative: drugs that may suppress "
               "breathing need to be avoided.")),
    "PABPN1": ("有眼睑下垂或吞咽困难时，带着这条结果去神经内科。",
               "If you have drooping eyelids or difficulty swallowing, take this result to a neurology clinic."),
    "TCF4": ("眼科检查可以看角膜是否已有改变。", "An eye examination can show whether the cornea has already changed."),
    "AFF2": ("确认之后，这关系到生育：变长的重复传给孩子时可能变长也可能变短，父亲和母亲传下去都一样；值得和遗传咨询门诊谈。",
             ("Once it is confirmed, it matters for having children: a lengthened repeat may grow or shrink when it is "
             "passed on, from a father as from a mother; it is worth discussing with a genetic counselling clinic.")),
}
REPEAT_CLASS_ZH = {"normal": ("正常范围", "normal range"), "intermediate": ("中间范围", "intermediate range"),
                   "reduced_penetrance": ("外显不全范围", "reduced-penetrance range"),
                   "full": ("致病范围", "disease-causing range")}  # fmt: skip
REPEAT_TERMS_FMR1 = {"45-54": ("灰区", "grey zone"), "55-200": ("前突变", "premutation"), ">=201": ("全突变", "full mutation")}
REPEAT_TERMS = {"FMR1": REPEAT_TERMS_FMR1,  # loci with two ranges of one class name: the range's own word
                "AFF2": {"31-60": ("灰区", "grey zone"), "61-200": ("前突变", "premutation"), ">=201": ("全突变", "full mutation")}}
REPEAT_MEANS = {
    "intermediate": ("中间范围的长度本人一般不会因此发病；在部分位点，这样的长度传给下一代时可能变得更长。",
                     ("A length in the intermediate range does not usually cause the disease in the person who has it; at "
                     "some loci, a length like this may grow longer when it is passed on to the next generation.")),
    "reduced_penetrance": ("在“外显不全”的范围里，只有一部分人会发病，发病往往较晚或较轻，也有人终身不发病。",
                           ("In the \"reduced-penetrance\" range only some people develop the disease, often later or "
                           "more mildly, and some never develop it.")),
    "full": ("这个长度在来源的划分里属于致病范围。", "In the source's ranges, this length falls in the disease-causing range."),
}
REPEAT_DOUBT = [  # (the module's reason, plain wording as a (zh, en) pair)
    ("few_spanning_reads", ("完整跨过这个等位基因的读段太少，只能给出一个范围",
                            "too few reads cross this allele completely, so only a range can be given")),
    ("allele_longer_than_reads", ("有一个等位基因比一条读段还长，只知道“至少多少次”",
                                  "one allele is longer than a read, so only \"at least so many repeats\" is known")),
    ("allele_not_spanned", ("没有读段完整跨过其中一个等位基因，它可能比估计的长得多",
                            "no read crosses one of the alleles completely, and it may be much longer than estimated")),
    ("reads_ambiguously_mapped", ("这个位置的读段大多能比对到基因组上不止一处",
                                  "most reads at this position could be aligned to more than one place in the genome")),
    ("locus_ceiling", ("这个基因旁边有几乎相同的序列，读段可能来自那里，所以这个位点的结果一律只算线索",
                       ("there is a nearly identical sequence next to this gene and reads may come from there, so this "
                       "locus's result always counts only as a hint"))),
    ("count_convention_uncertain", ("不同来源数重复次数的方式相差一两次，而这个长度正好贴着分界线",
                                    ("different sources count the repeats in ways that differ by one or two, and this "
                                    "length lies right at a boundary"))),
]
REPEAT_UNKNOWN = {
    "tool_gave_no_genotype": ("工具没有给出结果", "the tool gave no result"),
    "low_coverage": ("这个位置的读段太少", "there are too few reads at this position"),
    "sex_unknown": ("这个位点在 X 染色体上，而样本没有登记性别，分不清应该有一份还是两份",
                    ("this locus is on the X chromosome and the sample has no registered sex, so it cannot be told whether "
                    "there should be one copy or two")),
}
# `.format(n=..., loci=...)`: the Chinese uses {n}, the English {loci} (the count with its noun)
REPEAT_INTRO = (
    ("有些遗传病不是因为某个碱基变了，而是基因里一小段序列重复的次数太多（[[repeat|重复扩增]]）。普通的变异列表看不到重复次数，"
    "所以用专门工具（ExpansionHunter）回到原始测序读段，量了 {n} 个已知位点。结果是推断，不是临床检测："
    "短读长只能量准比一条读段短的重复，更长的只知道“至少多少次”。"),
    ("Some inherited diseases are caused not by a changed base but by a short stretch of sequence in a gene being "
    "repeated too many times ([[repeat|repeat expansion]]). An ordinary variant list cannot show the number of repeats, "
    "so a dedicated tool (ExpansionHunter) went back to the raw sequencing reads and measured {loci}. The results are "
    "inferences, not a clinical test: short reads can measure exactly only a repeat shorter than one read, and for a "
    "longer one only \"at least so many repeats\" is known.")
)
REPEAT_SENSITIVE_NOTE = (
    ("其中 {n} 个位点对应成年后发病、目前没有办法阻止病程的神经系统疾病（例如亨廷顿病）。这些位点无论结果如何都默认不显示，"
    "是否查看由你决定。脆性 X（FMR1）也在其中，它还关系到生育：正在备孕的话，值得选择显示，或者直接做临床的携带者筛查。"),
    ("Of these, {loci} belong to diseases of the nervous system that start in adulthood and whose course cannot at present "
    "be stopped (for example Huntington's disease). These loci are hidden by default whatever their result; whether to "
    "look is up to you. Fragile X (FMR1) is among them, and it also matters for having children: if you are planning a "
    "pregnancy, it is worth choosing to show it, or going straight to a clinical carrier screen.")
)
REPEAT_CLEAR_NOTE = (
    ("“没有看到变长”是指：读段完整跨过了这个位点的每个等位基因，长度都在正常范围。它最多算[[confidence_fairly|比较确定]]，"
    "不能排除扩增：很长的扩增比读段长，支持它的读段可能很少（FMR1、C9orf72 这类位点尤其如此）；两个等位基因看起来一样长时，"
    "也分不清是真的一样，还是另一个很长的没有被看到。有相关症状或家族史时，以临床检测为准。"),
    ("\"No expansion seen\" means that reads crossed every allele at this locus completely and every length was in the "
    "normal range. It is [[confidence_fairly|fairly certain]] at most and cannot rule out an expansion: a very long "
    "expansion is longer than the reads, and few reads may support it (above all at loci such as FMR1 and C9orf72); when "
    "the two alleles look the same length, it cannot be told whether they really are, or whether a very long second "
    "allele was not seen. If you have related symptoms or a family history, a clinical test is what counts.")
)
REPEAT_COMMON = (
    ("这类结果并不少见：检验这个方法用的 465 位公开样本里（24 个位点合计，这批人不是随机抽样，只能说明量级），"
    "有 96 处结果超出或可能超出正常范围，没有一处被确切地量在致病范围。"),
    ("Results like this are not rare: among the 465 public samples used to check this method (24 loci in all; these "
    "people are not a random sample, so this shows only the order of magnitude), 96 results were or might have been "
    "outside the normal range, and not one was measured with certainty in the disease-causing range.")
)
REPEAT_VALIDATED = (
    ("读段完整跨过的等位基因，在 223 位有长读长组装序列可以对照的公开样本上，9,652 个里有 9,571 个次数完全一致，"
    "其余相差一到几次，落在哪个范围没有判错。"),
    ("For alleles that reads crossed completely, on 223 public samples with long-read assemblies to compare against, "
    "9,571 of 9,652 counts agreed exactly; the rest differed by one to a few repeats, and none was put in the wrong range.")
)
REPEAT_NO_TRUTH = ("没有任何一例经实验室确认的扩增可以用来检验这个方法，所以超出正常范围的结果都只算线索。",
                   ("Not a single laboratory-confirmed expansion was available to test this method, so every result "
                   "outside the normal range counts only as a hint."))
REPEAT_NOT_ASSESSED = (
    ("目录之外的位点没有查，包括致病序列与参考序列不同、短读长量不了的那些（例如 RFC1、FGF14）。"
    "重复序列中间的“打断”、甲基化、不同组织之间的差别也都看不到。"),
    ("Loci outside the catalogue were not checked, including those where the disease-causing sequence differs from the "
    "reference sequence and short reads cannot measure it (for example RFC1, FGF14). Interruptions inside the repeat, "
    "methylation and differences between tissues cannot be seen either.")
)
_REPEAT_RANGE = re.compile(r"(?:^|; )(normal|intermediate|reduced_penetrance|full) (>=\d+|<=\d+|\d+-\d+) \(")


def _or(items: list[str]) -> str:
    """"a or b", "a, b or c" in English; joined with 、 in Chinese."""
    items = list(items)
    if get_lang() != "en" or len(items) < 2:
        return "、".join(items)
    return ", ".join(items[:-1]) + " or " + items[-1]


def _repeat_name(locus: str, row: dict[str, Any]) -> tuple[str, str]:
    """(the condition, what it is in one plain clause) for a locus, in the reader's language."""
    if locus in REPEAT_NAMES:
        name, about = REPEAT_NAMES[locus]
        return T(*name), T(*about)
    return row.get("disease") or locus, ""


def _repeat_ranges(row: dict[str, Any]) -> str:
    """The locus's size ranges in Chinese, from the row's own `ranges` text (so they are the ones the row was
    classified with): 正常范围 ≤26；中间范围 27 到 35；..."""
    parts = []
    for name, span in _REPEAT_RANGE.findall(row.get("ranges") or ""):
        term = REPEAT_TERMS.get(row.get("locus") or "", {}).get(span)
        label = T(*(term or REPEAT_CLASS_ZH[name]))
        if span.startswith(">="):
            shown = "≥" + span[2:]
        elif span.startswith("<="):
            shown = "≤" + span[2:]
        else:
            low, high = span.split("-", 1)
            shown = T(f"{low} 到 {high}", f"{low} to {high}")
        parts.append(f"{label} {shown}")
    return _join(parts, "；", "; ")


def _repeat_alleles(row: dict[str, Any]) -> list[str]:
    """Each allele's size in plain words; never a number for an allele that was not read across."""
    out = []
    for i, how in enumerate(row.get("sizing") or []):
        if how == "exact":
            n = row["repeats"][i]
            out.append(T(f"{n} 次", plural(n, "repeat", "repeats")))
        elif how == "weak":
            low, high = row["repeat_min"][i], row["repeat_max"][i]
            out.append(T(f"{low} 到 {high} 次之间（跨过它的读段太少，只能给范围）",
                         f"between {low} and {high} repeats (too few reads cross it, so only a range can be given)"))
        else:
            low = row["repeat_min"][i]
            out.append(T(f"至少 {low} 次（确切长度量不出来，可能长得多）",
                         f"at least {low} repeats (the exact length cannot be measured, and it may be much longer)"))
    return out


def _repeat_item(row: dict[str, Any]) -> dict[str, Any] | None:
    """One `repeats` row as a report item, or None when every allele was read as normal (those are listed, not
    carded). `state`: finding (an allele sized in the reduced-penetrance or full range) | unclear (an allele that
    may lie there but could not be sized) | info (intermediate, or unsized between normal and intermediate) |
    unknown (no_call: never worded as normal). Every one is 仅是线索 at most: no laboratory-confirmed expansion
    was available to validate the method."""
    locus, gene = row["locus"], row.get("gene") or row["locus"]
    name, about = _repeat_name(locus, row)
    reasons = row.get("reasons") or []
    item: dict[str, Any] = {
        "id": f"reads:repeats:{locus}", "kind": "repeat", "section": "health", "sensitive": bool(row.get("sensitive")),
        "caveats": [], "links": [],
        "facts": {"locus": locus, "gene": gene, "status": row.get("status"), "finding": row.get("finding"),
                  "inheritance": row.get("inheritance"), "evidence": row.get("evidence")},
    }  # fmt: skip
    tool = f"{row.get('tool') or 'ExpansionHunter'} {row.get('tool_version') or ''}".rstrip()
    not_clinical = T(*READS_NOT_CLINICAL)
    method = T(f"重复次数是用 {tool} 从原始测序读段估计的，{not_clinical}。",
               f"The number of repeats was estimated with {tool} from the raw sequencing reads; {not_clinical}.")
    if row.get("status") == "no_call" or not row.get("sizing"):
        why = _join([T(*REPEAT_UNKNOWN[r]) for r in reasons if r in REPEAT_UNKNOWN], "；", "; ") or T(
            "读段没有给出可用的结果", "the reads gave no usable result")
        return {**item, "state": "unknown", "confidence": "unknown",
                "title": T(f"{gene}（{name}）：重复次数没能判定", f"{gene} ({name}): the number of repeats could not be determined"),
                "what": T(f"{about}。{why}。这不是“正常”，只能算不知道。",
                          f"{_cap(about)}. {_cap(why)}. This is not \"normal\": it can only count as not known."),
                "sure": T("试过从原始测序读段去量，没有得到结果。",
                          "Measuring from the raw sequencing reads was tried, but it gave no result."),
                "todo": None}  # fmt: skip
    finding = row.get("finding") or "none"
    if finding == "none":
        return None
    beyond: set[str] = set()
    for possible in row.get("possible_classes") or []:
        beyond |= set(possible) - {"normal"}
    if finding in ("full", "reduced_penetrance"):
        state = "finding"
    elif finding == "intermediate":
        state = "info"
    else:
        state = "unclear" if beyond & {"full", "reduced_penetrance"} else "info"
    n_out = row.get("expanded_alleles") or 1
    both = n_out >= 2 and row.get("copies") != 1
    one_of_recessive = row.get("inheritance") == "AR" and n_out < 2
    item["facts"]["carrier_only"] = one_of_recessive
    if state == "finding":
        zone = T("致病范围", "disease-causing range") if finding == "full" else T("“外显不全”范围",
                                                                              "\"reduced-penetrance\" range")
        which = T("两个等位基因", "both alleles") if both else T("一个等位基因", "one allele")
        counts = "the repeat counts of both alleles fall" if both else "the repeat count of one allele falls"  # English only
        title = (T(f"{gene}（{name}）：可能是携带者（一个等位基因的重复次数落在{zone}），需要确认",
                   f"{gene} ({name}): possibly a carrier (the repeat count of one allele falls in the {zone}); this "
                   "needs confirming") if one_of_recessive
                 else T(f"{gene}（{name}）：{which}的重复次数落在{zone}，需要确认",
                        f"{gene} ({name}): {counts} in the {zone}; this needs confirming"))
    elif state == "unclear":
        title = T(f"{gene}（{name}）：有等位基因太长，量不出确切长度",
                  f"{gene} ({name}): an allele is too long for its exact length to be measured")
    elif finding == "intermediate":
        title = T(f"{gene}（{name}）：重复次数在中间范围，本人一般不因此发病",
                  f"{gene} ({name}): a repeat count in the intermediate range, which does not usually cause the disease "
                  "in the person who has it")
    else:
        title = T(f"{gene}（{name}）：有等位基因的长度没量准，在正常范围和中间范围之间",
                  f"{gene} ({name}): an allele whose length could not be measured exactly, between the normal and the "
                  "intermediate range")
    alleles = _join(_repeat_alleles(row), "、", "; ")
    one_x = row.get("copies") == 1
    sizes = T(alleles + ("（这个位点在 X 染色体上，只有一份）" if row.get("copies") == 1 else ""),
              alleles + (" (this locus is on the X chromosome, which is present in one copy)" if one_x else ""))
    ranges = _repeat_ranges(row)
    what = [T(f"{about}。", f"{_cap(about)}."), T(f"量到的重复次数：{sizes}。", f"Repeat counts measured: {sizes}.")]
    if ranges:  # a row whose ranges cannot be read says nothing about them, instead of an empty sentence
        what.append(T(f"来源的划分：{ranges}。", f"The source's ranges: {ranges}."))
    if state == "unclear":
        unsized = [set(p) for cl, p in zip(row.get("allele_class") or [], row.get("possible_classes") or [], strict=False)
                   if cl == "uncertain_size"]
        maybe = [c for c in REPEAT_CLASS_ZH if any(c in p for p in unsized)]
        classes = [T(*REPEAT_CLASS_ZH[c]) for c in maybe]
        what.append(T(f"没量准的那个等位基因可能属于：{'、'.join(classes)}。只凭这份数据分不清。",
                      f"The allele that could not be measured exactly may lie in {_or([f'the {c}' for c in classes])}. These data alone "
                      "cannot tell which."))
    else:
        what += [T(*REPEAT_MEANS[c]) for c in ("intermediate", "reduced_penetrance", "full") if c in beyond]
    if row.get("inheritance") == "AR":
        what.append(T("这是隐性遗传病：两个等位基因都变长才会发病，只有一个变长是携带者，本人通常不发病。",
                      "This is a recessive disease: it develops only when both alleles are lengthened; with only one "
                      "lengthened allele a person is a carrier and usually does not develop it."))
    exact = all(how == "exact" for how in row.get("sizing") or [])
    sure = _sentences(method, T(*REPEAT_VALIDATED) if exact else "", T(*REPEAT_NO_TRUTH))
    doubts = [T(*pair) for key, pair in REPEAT_DOUBT if key in reasons]
    if doubts:
        listed = _join(doubts, "；", "; ")
        item["caveats"].append(T("这次读数的不确定之处：" + "；".join(doubts) + "。",
                                 f"What is uncertain about this reading: {listed}."))
    item["caveats"].append(T(*REPEAT_COMMON))
    todo = None
    if state in ("finding", "unclear"):
        todo = T("先不要据此下结论：需要临床实验室用专门方法（PCR、重复引物 PCR 或 Southern blot）确认。",
                 "Do not draw conclusions from this yet: it needs to be confirmed by a clinical laboratory with a "
                 "dedicated method (PCR, repeat-primed PCR or Southern blot).")
        if item["sensitive"]:
            todo = _sentences(todo, T("是否去做确认检测，值得先和遗传咨询师谈：这类疾病目前没有能阻止病程的治疗，知道结果本身就有分量。",
                                      "Whether to have the confirming test is worth discussing with a genetic "
                                      "counsellor first: there is at present no treatment that can stop the course of "
                                      "diseases like this, and knowing the result carries weight in itself."))
        else:
            care = REPEAT_CARE.get(locus, ("有相关症状或家族史时，带着这条结果去看神经内科或遗传咨询门诊。",
                                           ("If you have related symptoms or a family history, take this result to a "
                                           "neurology clinic or a genetic counselling clinic.")))
            todo = _sentences(todo, T(*care))
    return {**item, "state": state, "confidence": "hint", "title": title, "what": _sentences(*what), "sure": sure,
            "todo": todo}


def _repeats_part(con, sample: str) -> dict[str, Any]:
    """The repeat-expansion loci sized from the reads (`genomemo reads repeats`). Not run is said as such.
    `items` are the loci with something to say; `clear` lists those where every allele was read as normal.
    The page hides every sensitive locus, clear or not, until the reader chooses to see it, so the block's
    own sentences never say how many loci were clear."""
    rows = _rows(con, "SELECT * FROM repeats WHERE sample = ?", [sample]) if has_table(con, "repeats") else []
    if not rows:
        return {"status": "not_run"}
    order = {locus: i for i, locus in enumerate(REPEAT_NAMES)}
    rows.sort(key=lambda r: (order.get(r["locus"], len(order)), r["locus"]))
    items, clear = [], []
    for row in rows:
        item = _repeat_item(row)
        if item is not None:
            items.append(item)
            continue
        doubts = [T(*pair) for key, pair in REPEAT_DOUBT if key in (row.get("reasons") or [])]
        clear.append({"locus": row["locus"], "gene": row.get("gene") or row["locus"],
                      "name": _repeat_name(row["locus"], row)[0],
                      "sensitive": bool(row.get("sensitive")), "confidence": _group(2 if row.get("status") == "called" else 1),
                      "doubt": _join(doubts, "；", "; ") or None})  # fmt: skip
    n_sensitive = sum(bool(r.get("sensitive")) for r in rows)
    return {"status": "ok", "intro": T(*REPEAT_INTRO).format(n=len(rows), loci=plural(len(rows), "known locus", "known loci")),
            "n_loci": len(rows), "items": items, "clear": clear,
            "clear_note": T(*REPEAT_CLEAR_NOTE), "n_sensitive": n_sensitive,
            "sensitive_note": T(*REPEAT_SENSITIVE_NOTE).format(n=n_sensitive, loci=plural(n_sensitive, "locus", "loci"))
            if n_sensitive else None,
            "not_assessed": T(*REPEAT_NOT_ASSESSED)}  # fmt: skip


PHASE_WHY = (("同一个基因里有两个变异时，要知道它们是在同一份拷贝上，还是两份拷贝上各一个，"
             "才能分清“只是携带者”和“符合发病条件”。"),
             ("When a gene has two variants, you need to know whether they are on the same copy or one on each of the two "
             "copies to tell \"only a carrier\" from \"fits the conditions for the disease\"."))
PHASE_BEYOND = ("相距更远，或者其中有插入或缺失的，仍然分不清：需要检测父母，或者用长读长测序。",
                ("Variants further apart, or pairs that include an insertion or deletion, still cannot be told apart: that "
                "needs testing the parents, or long-read sequencing."))


def _phase_state(con, sample: str) -> str:
    """ok | partial | failed | not_run: whether `genomemo reads phase` gave read-backed phase for the sample."""
    if not has_table(con, "phase_summary"):
        return "not_run"
    rows = _rows(con, "SELECT status FROM phase_summary WHERE sample = ?", [sample])
    return rows[0]["status"] if rows else "not_run"


def _phase_spot(phase: str, sample: str) -> dict[str, str]:
    """What the data can and cannot say about two variants sharing a copy. The reach quoted is the one
    `phasing.py` relies on (two SNVs less than STRONG_REACH bases apart)."""
    reach = T(f"相距不到约 {phasing.STRONG_REACH} 个碱基的两个单碱基变异",
              f"two single-base variants less than about {phasing.STRONG_REACH} bases apart")
    why, beyond = T(*PHASE_WHY), T(*PHASE_BEYOND)
    if phase in ("ok", "partial"):
        text = _sentences(why, T(f"这个样本已经用原始测序读段补查过，但短读长测序只能可靠地判断{reach}。",
                                 f"This sample has been checked further with the raw sequencing reads, but short-read "
                                 f"sequencing can tell this reliably only for {reach}."), beyond,
                          T("这次补查没有覆盖所有染色体，没覆盖到的那些只用了变异列表自带的相位信息。",
                            "This check did not cover every chromosome; for those it did not cover, only the phase "
                            "information that comes with the variant list (VCF) was used.") if phase == "partial" else "")
    else:
        text = _sentences(why, T("变异列表自带的相位信息通常只覆盖挨得很近的变异，其余的这里都按“未知”处理，不会当成任何一种。",
                                 "The phase information that comes with the variant list (VCF) usually covers only "
                                 "variants very close together; all the others are treated here as \"unknown\", never "
                                 "as either case."),
                          T(f"有原始测序数据（CRAM）时，运行 `genomemo reads phase {sample}` 可以多判断一部分（{reach}）。",
                            f"With the raw sequencing data (CRAM), running `genomemo reads phase {sample}` can settle "
                            f"some more ({reach})."), beyond)
    return {"kind": "method", "title": T("两个变异是否在同一份拷贝上（[[phase|相位]]）",
                                         "Whether two variants are on the same copy ([[phase|phase]])"), "text": text}


def _blind_spots(cov: dict[str, Any], leads_ran: bool = False, from_reads: frozenset[str] = frozenset(),
                 mito: str = "not_run", sample: str = "<sample>", phase: str = "not_run",
                 repeats: int = 0, sv: str = "no_files", splice: bool = False,
                 inframe: bool = False, exons: str = "no_cram", uorf: bool = False,
                 cftr_tract: str = "no_cram") -> list[dict[str, str]]:
    """`from_reads`: what a read-based tool settled for this sample (CYP2D6, HLA-A, HLA-B, SMN1, HBA, GBA1,
    GENE_COPIES for the four whole-gene deletions). `mito`: the
    mitochondrial module's state for it (not_run | ok | no_data | no_callable | no_chrm_calls). `phase`: the
    read-backed phasing's state (`_phase_state`). `repeats`: how many repeat loci were sized from the reads
    (0: the step never ran). `sv`: the structural-variant leads' state (`_sv_state`: no_files | not_imported |
    not_run | ok). `splice`: whether the leads read SpliceAI predictions (table `splice_pred`) for this sample.
    `inframe`: whether the leads ran with the in-frame rule (kind inframe) for this sample. `exons`: exon-level copy
    number of the carrier genes (`exon_copies`): ok | not_run (the sample has reads) | no_cram. `uorf`: whether the
    leads read the 5' UTR class (kind uorf) for this sample. `cftr_tract`: CFTR's 5T tract counted in the reads
    (`cftr_tract`): ok | not_run (the sample has reads) | no_cram."""
    if mito == "ok":
        mito_spot = {"kind": "method", "title": T("[[mito|线粒体 DNA]] 的低比例变异和大片段缺失",
                                                  "Low-level variants and large deletions in [[mito|mitochondrial DNA]]"),
                     "text": T("线粒体 DNA 已经分析过（见“与健康相关的发现”一节），但只存在于不到 10% 拷贝中的变异不评估，"
                               "线粒体 DNA 的大片段缺失和拷贝数也看不到；取样组织（通常是血液）里的比例不能代表肌肉、大脑等其他组织。",
                               "Mitochondrial DNA has been analysed (see the \"Findings about your health\" section), but "
                               "variants present in fewer than 10% of copies are not assessed, and large deletions and the "
                               "copy number of mitochondrial DNA cannot be seen; the share in the tissue sampled (usually "
                               "blood) does not stand for other tissues such as muscle or the brain.")}  # fmt: skip
    elif mito == "not_run":
        mito_spot = {"kind": "sample", "title": T("[[mito|线粒体 DNA]] 还没有分析", "[[mito|Mitochondrial DNA]] not analysed yet"),
                     "text": T(f"线粒体上的致病变异和药物性耳聋位点（MT-RNR1）还没有查，这不是“没有发现”。运行 `genomemo mito run {sample}`，"
                               f"再运行 `genomemo pgx run {sample}`。",
                               f"The disease variants on mitochondrial DNA and the site for drug-induced deafness "
                               f"(MT-RNR1) have not been checked yet; this is not \"nothing found\". Run `genomemo mito run "
                               f"{sample}`, then `genomemo pgx run {sample}`.")}  # fmt: skip
    else:
        reason = T(*MITO_UNKNOWN.get(mito, MITO_UNREAD))
        mito_spot = {"kind": "sample", "title": T("[[mito|线粒体 DNA]] 读不出来", "[[mito|Mitochondrial DNA]] could not be read"),
                     "text": T(f"{reason}，所以线粒体上的致病变异和药物性耳聋位点都只能算“不知道”。",
                               f"{_cap(reason)}, so the disease variants on mitochondrial DNA and the site for "
                               "drug-induced deafness can only count as \"not known\".")}  # fmt: skip
    hla = any(g.startswith("HLA-") for g in from_reads)
    unseen = [T(*text) for name, text in (
        ("SMN1", ("脊髓性肌萎缩症（SMN1）携带者筛查", "carrier screening for spinal muscular atrophy (SMN1)")),
        ("HBA", ("α-地中海贫血常见的大片段缺失", "the common large deletions of α-thalassaemia")),
        ("CYP2D6", ("CYP2D6 的缺失或重复", "deletions or duplications of CYP2D6")),
        ("GENE_COPIES", ("CYP2A6、GSTM1、GSTT1、UGT2B17 的整基因缺失",
                         "whole-gene deletions of CYP2A6, GSTM1, GSTT1 and UGT2B17")))
              if name not in from_reads]  # fmt: skip
    seen = [T(*text) for name, text in (
        ("SMN1", ("SMN1 的拷贝数（见“携带者状态”一节）", "the copy number of SMN1 (see the \"Carrier status\" section)")),
        ("HBA", ("α-地中海贫血的缺失（见“携带者状态”一节）", "the α-thalassaemia deletions (see the \"Carrier status\" section)")),
        ("CYP2D6", ("CYP2D6（见“用药”一节）", "CYP2D6 (see the \"Drugs\" section)")),
        ("GENE_COPIES", ("CYP2A6、GSTM1、GSTT1、UGT2B17 的整基因缺失（见“用药”一节）",
                         "the whole-gene deletions of CYP2A6, GSTM1, GSTT1 and UGT2B17 (see the \"Drugs\" section)")))
            if name in from_reads]  # fmt: skip
    unseen_list, seen_list = _join(unseen, "、", "; "), _join(seen, "、", "; ")
    cnv_parts = [T("例如整个基因少一份或多一份" + (f"：{'、'.join(unseen)}，这份数据都看不到。" if unseen else "，普通的变异列表看不到。"),
                   "This means changes such as a whole gene with one copy fewer or one more than usual" + (
                       f". What these data cannot see includes: {unseen_list}." if unseen
                       else ", which an ordinary variant list cannot see."))]  # fmt: skip
    if seen:
        cnv_parts.append(T(f"{'、'.join(seen)}是例外：已经用专门工具从原始测序读段单独判定。",
                           f"Checked separately from the raw sequencing reads with a dedicated tool, and so not part "
                           f"of this blind spot: {seen_list}."))
    if sv == "ok":
        cnv_parts += [T("测序服务商另给的结构变异文件已经按规则筛查过（见“罕见变异线索”一节的大片段变化），但只解读了落在致病基因"
                        "编码序列上、检测可靠的变化。",
                        "The structural-variant files that the sequencing provider supplied separately have been "
                        "screened by fixed rules (see \"Large DNA changes\" in the \"Rare-variant leads\" section), but "
                        "only reliably detected changes over the coding sequence of disease genes were interpreted."),
                      T(*SV_DETECTION),
                      T("所以没有看到不代表没有；倒位、易位和只重复了基因一部分的变化不解读。",
                        "So not seeing a change does not mean there is none; inversions, translocations and changes that "
                        "duplicate only part of a gene are not interpreted.")]
    elif sv in ("not_imported", "not_run"):
        cnv_parts.append(T("测序服务商另给的结构变异文件已经登记，但还没有解读，这不是“没有发现”：运行 "
                           + (f"`genomemo ingest sv {sample}`，再运行 " if sv == "not_imported" else "")
                           + f"`genomemo candidates sv {sample}`。",
                           "The structural-variant files that the sequencing provider supplied separately are "
                           "registered but have not been interpreted yet; this is not \"nothing found\". Run "
                           + (f"`genomemo ingest sv {sample}`, then " if sv == "not_imported" else "")
                           + f"`genomemo candidates sv {sample}`."))
    elif seen:
        cnv_parts.append(T("其他基因的大片段缺失和重复仍然看不到：这个样本没有登记测序服务商的结构变异文件"
                           "（data/samples.toml 里的 sv_vcf / cnv_vcf）。",
                           "Large deletions and duplications in other genes still cannot be seen: no structural-variant "
                           "files from the sequencing provider are registered for this sample (sv_vcf / cnv_vcf in "
                           "data/samples.toml)."))
    else:
        cnv_parts.append(T("这个样本没有登记测序服务商的结构变异文件（data/samples.toml 里的 sv_vcf / cnv_vcf）。",
                           "No structural-variant files from the sequencing provider are registered for this sample "
                           "(sv_vcf / cnv_vcf in data/samples.toml)."))
    if exons == "ok":
        cnv_parts.append(T("携带者筛查清单上基因的整段外显子缺失和重复已经从测序深度读过（见“携带者状态”一节）："
                           "两个以上外显子的变化大多能看到，单个外显子的很少能看到。",
                           "Deletions and duplications of whole exons in the genes of the carrier screening list were "
                           "read from the read depth (see the \"Carrier status\" section): most changes of two or more "
                           "exons are seen, a single exon seldom."))  # fmt: skip
    elif exons == "not_run":
        cnv_parts.append(T(f"携带者筛查基因的整段外显子缺失和重复可以从原始测序读段读，还没有运行：`genomemo reads exons {sample}`。",
                           f"Deletions and duplications of whole exons in the carrier screening genes can be read from "
                           f"the raw sequencing reads and have not been yet: `genomemo reads exons {sample}`."))  # fmt: skip
    cnv = _sentences(*cnv_parts)
    out = []
    if cov["missing_chroms"]:
        names = _chrom_names(cov["missing_chroms"])
        out.append({"kind": "sample", "title": T("有些染色体完全没有数据", "Some chromosomes have no data at all"),
                    "text": T(f"{_sp(names)}在这份数据里没有任何记录。"
                              "那里的一切都只能算“不知道”，例如 X 染色体上的 G6PD（蚕豆病）和线粒体 DNA 上的药物性耳聋位点。",
                              f"These data hold no record at all for {names}. Everything there can only count as \"not "
                              "known\", for example G6PD on the X chromosome (favism) and the site for drug-induced "
                              "deafness on mitochondrial DNA.")})  # fmt: skip
    if not cov["has_callable"]:
        out.append({"kind": "sample", "title": T("这个样本没有可评估区域信息", "This sample has no callable regions"),
                    "text": T("因此任何“没有发现变异”的位置都只能算“不知道”，不能读作与参考序列相同。",
                              "So any position where \"no variant was found\" can only count as \"not known\"; it cannot "
                              "be read as the same as the reference sequence.")})  # fmt: skip
    elif cov["callable_fraction"] is not None and cov["callable_fraction"] < 0.995:
        pct = round((1 - cov["callable_fraction"]) * 100)
        out.append({"kind": "sample", "title": T(f"约 {pct}% 的基因组不在可评估区域内",
                                                 f"About {pct}% of the genome is outside the callable regions"),
                    "text": T("多是重复序列和难以比对的区域。在那里没有发现变异，不代表与参考序列相同，只能算“不知道”。",
                              "These are mostly repetitive sequence and regions that are hard to align. Finding no "
                              "variant there does not mean the same as the reference sequence: it can only count as "
                              "\"not known\".")})  # fmt: skip
    pseudo = [g for g in ("GBA1", "PMS2", "CYP21A2", "CYP2D6") if g not in from_reads]
    pseudo_zh, pseudo_en = "、".join(pseudo), _and(pseudo)
    hla_why = T("与严重药物过敏（如卡马西平、别嘌醇）和器官移植配型有关",
                "HLA types matter for severe drug allergies (such as to carbamazepine or allopurinol) and for matching "
                "in organ transplantation")
    n_known = len(REPEAT_NAMES)
    out += [
        {"kind": "method", "title": T("大片段的缺失和重复（[[cnv|拷贝数与结构变异]]）",
                                      "Large deletions and duplications ([[cnv|copy number and structural variants]])"),
         "text": cnv},
        {"kind": "method", "title": T("[[hla|HLA 分型]]", "[[hla|HLA typing]]"),
         "text": T(f"{hla_why}。这个样本已经用专门工具从原始测序读段做了分型，"
                   "与用药有关的结果见“用药”一节；那是推断，不是临床 HLA 检测，更不能用于移植配型。",
                   f"{hla_why}. This sample has been typed from the raw sequencing reads with a dedicated tool, and the "
                   "results that matter for drugs are in the \"Drugs\" section; that is an inference, not a clinical "
                   "HLA test, and still less can it be used for transplant matching.") if hla else
                 T(f"{hla_why}，需要专门工具从原始测序数据判定。",
                   f"{hla_why}; typing needs a dedicated tool working from the raw sequencing data.")},
        {"kind": "method", "title": T("[[repeat|重复扩增]]", "[[repeat|Repeat expansions]]"),
         "text": _sentences(T(f"亨廷顿病、脆性 X 综合征等由一小段 DNA 重复次数过多导致的疾病。这个样本已经用专门工具从原始测序读段量了 {repeats} 个"
                              "已知位点（见“与健康相关的发现”一节），但短读长只能量准比一条读段短的重复，更长的只知道“至少多少次”，"
                              "很长的扩增还可能完全看不到。",
                              "Diseases such as Huntington's disease and fragile X syndrome are caused by a short stretch "
                              "of DNA being repeated too many times. For this sample a dedicated tool measured "
                              f"{plural(repeats, 'known locus', 'known loci')} from the raw sequencing reads (see the "
                              "\"Findings about your health\" section), but short reads can measure exactly only a repeat "
                              "shorter than one read; for a longer one only \"at least so many repeats\" is known, and a "
                              "very long expansion may be missed entirely."), T(*REPEAT_NOT_ASSESSED)) if repeats else
                 T("亨廷顿病、脆性 X 综合征等由一小段 DNA 重复次数过多导致的疾病，变异列表无法反映重复次数。"
                   f"有原始测序数据（CRAM）时，运行 `genomemo reads repeats {sample}` 可以量 {len(REPEAT_NAMES)} 个已知位点。",
                   "Diseases such as Huntington's disease and fragile X syndrome are caused by a short stretch of DNA "
                   "being repeated too many times, and a variant list cannot show the number of repeats. With the raw "
                   f"sequencing data (CRAM), running `genomemo reads repeats {sample}` can measure "
                   f"{plural(n_known, 'known locus', 'known loci')}.")},
        {"kind": "method", "title": T("有相似[[pseudogene|假基因]]的基因", "Genes with a similar [[pseudogene|pseudogene]]"),
         "text": T(f"例如 {pseudo_zh}："
                   "短读长测序难以区分真假基因，这些基因上的结果不可靠或缺失。"
                   "PMS2（与林奇综合征有关）的第 9 和第 11 到 15 外显子、CYP21A2（与先天性肾上腺皮质增生症有关）的整个基因，"
                   "和各自的假基因几乎相同：那里的变异没有评估，没有看到变异也只算“无法判断”。"
                   + ("GBA1 已经用专门工具从原始测序读段单独分析（见“携带者状态”一节），但只覆盖已知的致病变异。"
                      if "GBA1" in from_reads else "")
                   + ("其中 CYP21A2 另外从原始测序读段单独分析过（见“携带者状态”一节）：拷贝数比较可靠，是否携带只能给线索。"
                      if "CYP21A2" in from_reads else ""),
                   f"For example {pseudo_en}: short-read sequencing has difficulty telling the real gene from the "
                   "pseudogene, so results in these genes are unreliable or missing. Exons 9 and 11 to 15 of PMS2 (linked "
                   "to Lynch syndrome) and the whole of CYP21A2 (linked to congenital adrenal hyperplasia) are almost "
                   "identical to their pseudogenes: variants there were not assessed, and not seeing a variant there "
                   "counts only as \"cannot tell\"."
                   + (" GBA1 has been analysed separately from the raw sequencing reads with a dedicated tool (see the "
                      "\"Carrier status\" section), but this covers only the known disease-causing variants."
                      if "GBA1" in from_reads else "")
                   + (" CYP21A2 was, in addition, analysed separately from the raw sequencing reads (see the \"Carrier status\" "
                      "section): the copy number is fairly reliable, and carrier status can only be given as a hint."
                      if "CYP21A2" in from_reads else ""))},
        _phase_spot(phase, sample),
        *([{"kind": "sample", "title": T("CFTR 的 5T 重复只按变异列表读过", "CFTR's 5T repeat was read from the variant list only"),
            "text": T("CFTR 内含子 9 的 TG/T 重复，检测程序可以写成不同的记录；清单只认得一种检测程序（DRAGEN 4.2.7）的写法，"
                      "别的写法什么也匹配不上，那不等于“没有 5T”。从原始测序读段直接数这段重复，不受写法影响："
                      f"`genomemo reads cftr-tract {sample}`，再运行 `genomemo screen -s {sample}`。",
                      "A caller can write the TG/T repeat in CFTR intron 9 as different records; the list knows the "
                      "spelling of one caller only (DRAGEN 4.2.7), and another spelling matches nothing, which does not "
                      "mean \"no 5T\". Counting the repeat directly in the raw sequencing reads does not depend on the "
                      f"spelling: `genomemo reads cftr-tract {sample}`, then `genomemo screen -s {sample}`.")}]
          if cftr_tract == "not_run" else []),
        mito_spot,
        {"kind": "method", "title": T("还没有被报道过的变异", "Variants never reported before"),
         "text": T("临床筛查只解读 [[clinvar|ClinVar]] 已经收录的变异。从未被报道过的新变异，即使可能有害，这里也不会列出。",
                   "The clinical screen interprets only variants that [[clinvar|ClinVar]] already lists. A new variant "
                   "that has never been reported is not listed here, even if it may be harmful.")
                 if not leads_ran else
                 T("临床筛查只解读 [[clinvar|ClinVar]] 已经收录的变异。“罕见变异线索”一节按计算机预测补充了其中一部分"
                   + ("（可能使基因失效的变异、AlphaMissense 认为有害的错义变异，和 SpliceAI 预测会影响[[splicing|剪接]]的变异），"
                      "但预测不能代替证据；剪接预测有漏报也有误报，而且只看外显子边界附近，内含子深处影响剪接的变异没有评估；"
                      if splice else
                      "（可能使基因失效的变异，和 AlphaMissense 认为有害的错义变异），但预测不能代替证据；"
                      "外显子两端各两个碱基以外影响[[splicing|剪接]]的变异没有评估（剪接预测没有运行）；")
                   + ("改变蛋白质长度、但不打乱读码的插入缺失也列了出来，但没有可靠的预测，最多只算“值得留意的线索”；"
                      if inframe else "不改变读码的插入缺失没有评估；")
                   + ("基因编码序列开始之前的一段里新造出上游起始信号（或去掉上游小阅读框终止信号）的变异也列了出来，"
                      "最多只算“值得留意的线索”；除此之外，影响基因调控等其他类型的新变异，这里仍然看不到。"
                      if uorf else "影响基因调控等其他类型的新变异，这里仍然看不到。"),
                   "The clinical screen interprets only variants that [[clinvar|ClinVar]] already lists. The "
                   "\"Rare-variant leads\" section adds some of the others from computer predictions"
                   + (" (variants that may disable a gene, missense variants that AlphaMissense considers harmful, and "
                      "variants that SpliceAI predicts will affect [[splicing|splicing]]), but predictions cannot replace "
                      "evidence; splicing predictions both miss some and wrongly flag some, and they look only near "
                      "exon boundaries, so variants that affect splicing from deep inside an intron were not assessed; "
                      if splice else
                      " (variants that may disable a gene, and missense variants that AlphaMissense considers harmful), "
                      "but predictions cannot replace evidence; variants that affect [[splicing|splicing]] beyond the two "
                      "bases at each end of an exon were not assessed (splicing prediction was not run); ")
                   + ("insertions and deletions that change the protein's length without shifting the reading frame are "
                      "listed too, but with no reliable prediction they go no higher than \"A lead worth a look\"; "
                      if inframe else "insertions and deletions that keep the reading frame were not assessed; ")
                   + ("variants in the stretch before the start of a gene's coding sequence that create an upstream "
                      "start signal (or remove the stop of a small upstream reading frame) are listed too, going no "
                      "higher than \"A lead worth a look\"; apart from those, new variants of other kinds, such as "
                      "others affecting gene regulation, still cannot be seen here."
                      if uorf else
                      "new variants of other kinds, such as those affecting gene regulation, still cannot be seen "
                      "here."))},
    ]  # fmt: skip
    return out


# --------------------------------------------------------------------------- assembly


def _sources(con) -> dict[str, dict[str, Any]]:
    if not has_table(con, "sources"):
        return {}
    return {r["name"]: r for r in _rows(con, "SELECT name, kind, version FROM sources")}


SOURCE_NAMES = {  # name -> (zh, en)
    "clinvar": ("ClinVar", "ClinVar"), "freq": ("人群频率（gnomAD + WBBC）", "Population frequencies (gnomAD + WBBC)"),
    "gencc": ("GenCC 基因-疾病关系", "GenCC gene-disease relationships"),
    "acmg_sf": ("ACMG SF 基因列表", "ACMG SF gene list"), "ensembl_genes": ("Ensembl 基因注释", "Ensembl gene annotation"),
}  # fmt: skip


def _next_steps(health: dict, carrier: dict, drugs: dict, modules: dict, sample: str,
                checked: frozenset[str] = frozenset(), sv: str = "no_files") -> list[dict[str, str]]:
    steps = []
    h_items = health.get("items") or []
    if any(i["tier"] == "act" for i in h_items):
        steps.append({"kind": "act", "text": T(*ACT_TODO)})
    if drugs.get("items"):
        steps.append({"kind": "drugs", "text": T("以后看病开药时，把“用药”这一部分给医生看（可以打印本页或存为 PDF）。"
                                                 "不要自行开始、停止或调整任何药物。",
                                                 "When a doctor prescribes for you in future, show them the \"Drugs\" "
                                                 "part (you can print this page or save it as a PDF). Do not start, stop "
                                                 "or change any drug on your own.")})
    if carrier.get("items"):
        steps.append({"kind": "carrier", "text": T("有生育计划时，把“携带者状态”告诉医生或遗传咨询师；伴侣可以做相应基因的携带者筛查。",
                                                   "If you plan to have children, tell a doctor or genetic counsellor "
                                                   "about the \"Carrier status\" part; your partner can have carrier "
                                                   "screening for the genes concerned.")})
    if drugs.get("uncalled"):
        uncalled = [u["gene"] for u in drugs["uncalled"]]
        genes = "、".join(uncalled)
        steps.append({"kind": "unknown", "text": T(f"{genes} 没能判定。需要用到相关药物时，请医生安排对应的检测，这份数据给不出答案。",
                                                   f"{_and(uncalled)} could not be called. If you need one of the drugs "
                                                   "concerned, ask a doctor to arrange the matching test; these data "
                                                   "cannot give the answer.")})
    # (module, (zh, en) name, command); the module key, not the shown name, says whether it ran
    analyses = (("findings", ("临床筛查", "Clinical screen"), f"uv run genomemo screen -s {sample}"),
                ("pgx", ("药物基因组", "Pharmacogenomics"), f"uv run genomemo pgx run {sample}"),
                ("traits", ("性状", "Traits"), f"uv run genomemo traits run {sample}"),
                ("candidates", ("罕见变异线索", "Rare-variant leads"), f"uv run genomemo candidates run {sample}"))
    pending = [(T(*name), cmd) for key, name, cmd in analyses if not modules.get(key, {}).get("ran")]
    sv_name = T("大片段变化线索", "Leads from large DNA changes")
    if sv == "not_imported":
        pending.append((sv_name, T(f"uv run genomemo ingest sv {sample}，再 uv run genomemo candidates sv {sample}",
                                   f"uv run genomemo ingest sv {sample}, then uv run genomemo candidates sv {sample}")))
    elif sv == "not_run":
        pending.append((sv_name, f"uv run genomemo candidates sv {sample}"))
    if pending:
        listed = _join([T(f"{n}（{c}）", f"{n} ({c})") for n, c in pending], "；", "; ")
        steps.append({"kind": "pending", "text": T(f"还有分析没有运行：{listed}。", f"Some analyses have not been run: {listed}.")})
    done = set(drugs.get("reads_tried") or [])
    missing = [T(*name) for there, name in (  # the test first: it is no part of the text
        ("CYP2D6" in done, ("CYP2D6", "CYP2D6")), (any(g.startswith("HLA-") for g in done), ("HLA 分型", "HLA typing")),
        ("SMN1" in checked, ("SMN1 拷贝数", "SMN1 copy number")),
        ("HBA" in checked, ("α-地中海贫血的缺失", "α-thalassaemia deletions")),
        ("GBA1" in checked, ("GBA1（戈谢病）", "GBA1 (Gaucher disease)")),
        ("CYP21A2" in checked, ("CYP21A2（先天性肾上腺皮质增生症）", "CYP21A2 (congenital adrenal hyperplasia)")),
        ("CFTR_TRACT" in checked, ("CFTR 的 5T 重复（genomemo reads cftr-tract）", "CFTR's 5T repeat (genomemo reads cftr-tract)")),
        ("GENE_COPIES" in checked, ("CYP2A6 等四个基因的整基因缺失", "whole-gene deletions of CYP2A6 and the three other genes")),
        ("PHASE" in checked, ("相距很近的两个变异是否在同一份拷贝上", "whether two variants close together are on the same copy")),
        ("REPEATS" in checked, ("亨廷顿病、脆性 X 综合征等重复序列扩增",
                                "repeat expansions such as those behind Huntington's disease and fragile X syndrome")),
        ("EXONS" in checked, ("携带者筛查基因的整段外显子缺失和重复（genomemo reads exons）",
                              ("deletions and duplications of whole exons in the carrier screening genes (genomemo "
                               "reads exons)"))))
               if not there]  # fmt: skip
    missing_zh, missing_en = "、".join(missing), "; ".join(missing)
    steps += [
        {"kind": "always", "text": T(*NOTICE)},
        {"kind": "always", "text": T("“没有发现”不等于“没有风险”。这份数据看不到的部分见上一节" + (
            f"；有原始测序数据（CRAM）时，可以用专门工具补查其中的 {missing_zh}。" if missing else "。"),
            "\"Nothing found\" does not mean \"no risk\". What these data cannot see is in the previous section" + (
                f"; with the raw sequencing data (CRAM), dedicated tools can still check these: {missing_en}." if missing
                else "."))},
    ]  # fmt: skip
    return steps


def _rank(item: dict[str, Any]) -> tuple[int, int]:
    conf = {"solid": 0, "fairly": 1, "hint": 2, "unknown": 3}.get(item.get("confidence", ""), 3)
    k = item.get("kind")
    if k in ("finding", "reads_carrier", "mito_finding"):
        r = {"act": 0, "look": 2, "carrier": 3}.get(item.get("tier"), 9)
    elif k == "drug_gene":
        r = 1 if item.get("impact") == "high" else 4
    elif k == "uncalled_gene":
        r = 5
    elif k in ("candidate", "sv_lead"):
        r = 6 if item.get("tier") == "lead" else 9  # predictions: after everything ClinVar or a guideline backs
    elif k == "repeat":  # only an allele in the full range of a locus where one is enough; still a lead to confirm
        f = item.get("facts") or {}
        r = 6 if item.get("state") == "finding" and f.get("finding") == "full" and not f.get("carrier_only") else 9
    else:
        r = 9
    return r, conf


def build_report(con, sample: str, sample_info: dict[str, Any] | None = None) -> dict[str, Any]:
    """Compose the plain-language report for one sample (see the module docstring for the rules)."""
    info = sample_info or {}
    pl = load_plain_language()
    sources = _sources(con)
    modules = {
        "findings": _module(con, "findings", f"findings_{sample}", sample, sources),
        "pgx": _module(con, "pgx_genes", f"pgx_{sample}", sample, sources),
        "traits": _module(con, "traits", f"traits_{sample}", sample, sources),
        "candidates": _module(con, "candidates", f"candidates_{sample}", sample, sources),
        "sv_leads": _module(con, "sv_leads", f"sv_leads_{sample}", sample, sources),
    }
    cov = _coverage(con, sample, info.get("sex"))
    data_chroms = set(cov["chroms_with_data"]) if (cov["has_calls"] or cov["has_callable"]) else None
    fparts = _findings_part(con, sample, modules["findings"])
    fparts["carrier"]["screen"] = _carrier_screen_line(con, sample, fparts["carrier"].get("items"))
    checks = _reads_checks(con, sample)
    _add_reads_checks(fparts, checks)
    tract_ran = _reads_row(con, "cftr_tract", sample) is not None
    mito_state, mito_entries = _mito_part(con, sample)
    _add_mito_checks(fparts, mito_entries)
    drugs = _pgx_part(con, sample, modules["pgx"], pl, data_chroms)
    gene_copies = _gene_copies_part(con, sample)
    repeats = _repeats_part(con, sample)
    phase_state = _phase_state(con, sample)
    copies_read = ["GENE_COPIES"] if any(i["state"] != "unknown" for i in gene_copies.get("items") or []) else []
    traits = _traits_part(con, sample, modules["traits"])
    leads = _leads_part(con, sample, modules["candidates"])
    sv_state = _sv_state(con, sample, modules["sv_leads"], info.get("has_sv_files"))
    sv_leads = _sv_leads_part(con, sample, modules["sv_leads"], sv_state)
    exons = _exons_part(con, sample, info.get("sex"), (sv_leads or {}).get("items") or [])
    if exons is not None:
        fparts["carrier"]["exons"] = exons

    all_items = [*(fparts["health"].get("items") or []), *(fparts["carrier"].get("items") or []),
                 *(drugs.get("items") or []), *(traits.get("items") or []), *(traits.get("hints") or []),
                 *(leads.get("items") or []), *((sv_leads or {}).get("items") or []), *((exons or {}).get("items") or [])]
    counts = {g: 0 for g in (*GROUPS, "unknown")}
    counts_sensitive = {g: 0 for g in (*GROUPS, "unknown")}
    for i in all_items:
        (counts_sensitive if i.get("sensitive") else counts)[i["confidence"]] += 1
    for u in [*(drugs.get("uncalled") or []), *(traits.get("unreadable") or [])]:
        (counts_sensitive if u.get("sensitive") else counts)["unknown"] += 1
    for c in [*(fparts["carrier"].get("checks") or []), *(fparts["health"].get("checks") or [])]:
        # checked and clear is not a finding, like a typical pharmacogene; `info` (mixed mitochondrial
        # positions without a disease record) is not a health item at all
        if c["state"] not in ("clear", "info"):
            (counts_sensitive if c.get("sensitive") else counts)[c["confidence"]] += 1
    for i in repeats.get("items") or []:
        # a sensitive locus is outside the counts whether shown or not: a count would give its result away
        if not i["sensitive"] and i["state"] in ("finding", "unclear", "unknown"):
            counts[i["confidence"]] += 1
    candidates = [i for i in [*all_items, *(repeats.get("items") or [])]
                  if not i.get("sensitive") and i.get("kind") != "trait"]
    top = [i["id"] for i in sorted(candidates, key=_rank) if _rank(i)[0] < 9][:TOP_N]
    uncalled_genes = [u["gene"] for u in drugs.get("uncalled") or []]
    top_unknown = T(f"没能判定的用药基因：{'、'.join(uncalled_genes)}。这不是“正常”，而是“不知道”，"
                    "依赖它们的用药建议因此缺失（见“用药”一节）。",
                    f"Drug genes that could not be called: {_join(uncalled_genes)}. This is not \"normal\" but \"not "
                    "known\", and the drug advice that depends on them is therefore missing (see the \"Drugs\" "
                    "section).") if uncalled_genes else None

    report = {
        "sample": {"id": sample, "label": info.get("label") or sample, "sex": info.get("sex"), "role": info.get("role")},
        "notice": T(*NOTICE),
        "modules": modules,
        "coverage": cov,
        "summary": {
            "counts": counts, "counts_sensitive": counts_sensitive,
            "group_labels": {g: T(*label) for g, label in GROUP_LABEL.items()}, "top": top, "top_unknown": top_unknown,
            "top_empty": T("在能评估的范围内，没有需要特别提醒的发现。没能判定和看不到的部分见下文，它们不是“正常”。",
                           "Within what could be assessed, there is no finding that needs special mention. What could "
                           "not be called or cannot be seen is described below; it is not \"normal\"."),
        },
        "health": fparts["health"],
        "carrier": fparts["carrier"],
        "lower": fparts["lower"],
        "drugs": drugs,
        "gene_copies": gene_copies,
        "repeats": repeats,
        "traits": traits,
        "leads": leads,
        "sv_leads": sv_leads,
        "ancestry": _ancestry_part(con, sample),
        "prs": _prs_part(con, sample),
        "blind_spots": _blind_spots(cov, modules["candidates"]["ran"], frozenset(
            [*(drugs.get("from_reads") or []), *(c["check"] for c in checks if c["state"] != "unknown"), *copies_read]),
            mito=mito_state, sample=sample, phase=phase_state, repeats=repeats.get("n_loci") or 0, sv=sv_state,
            splice=bool(leads.get("splice")), inframe=bool(leads.get("inframe")),
            exons="ok" if exons is not None else ("not_run" if info.get("has_cram") else "no_cram"),
            uorf=bool(leads.get("uorf")),
            cftr_tract="ok" if tract_ran else ("not_run" if info.get("has_cram") else "no_cram")),
        "next_steps": _next_steps(fparts["health"], fparts["carrier"], drugs, modules, sample,
                                  frozenset([*(c["check"] for c in checks),
                                             *(["CFTR_TRACT"] if tract_ran else []),
                                             *(["GENE_COPIES"] if gene_copies["status"] == "ok" else []),
                                             *(["PHASE"] if phase_state in ("ok", "partial") else []),
                                             *(["REPEATS"] if repeats["status"] == "ok" else []),
                                             *(["EXONS"] if exons is not None else [])]), sv=sv_state),
        "sources": [{"name": n, "label": T(*SOURCE_NAMES[n]) if n in SOURCE_NAMES else n,
                     "version": sources[n].get("version")}
                    for n in ("clinvar", "freq", "gencc", "acmg_sf", "ensembl_genes") if n in sources],
    }  # fmt: skip
    if not cov["has_calls"]:
        report["warning"] = T("这个样本还没有导入变异数据，下面的内容都只能算“不知道”。",
                              "No variant data have been imported for this sample yet, so everything below can only "
                              "count as \"not known\".")
    terms: list[str] = []
    _terms_in(report, terms)
    for g in ("confidence_solid", "confidence_fairly", "confidence_hint", "confidence_unknown"):
        if g not in terms:
            terms.append(g)
    report["terms"] = terms
    return report
