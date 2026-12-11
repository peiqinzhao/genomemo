"""Tools over the lake, defined once for any model front end.

Each tool has a name, a description written for a language model (when to use it, what it
returns, what it must not be used to conclude), a JSON Schema for its input and a Python
function returning a JSON-able dict of bounded size.

  anthropic_tools()            the definitions in the shape the Anthropic Messages API takes
  call_tool(name, arguments)   validate the input and run one tool; raises ToolError
  run_tool(name, arguments)    the same, never raises: (payload, is_error)
  instructions()               the rules any client's model must follow (MCP server instructions,
                               or the system prompt of a chat page)

`mcp_server.py` exposes the same registry over MCP.

What the layer guarantees
  * Genotypes come only from `genotype.genotype_sites`. Its `status` is passed through as is,
    with `known_by` saying how it is known: direct_call | callable_reference | unknown.
  * Results are bounded: row caps, long text cut with a marker, a cap on the size of the whole
    result. A result that was cut says so (`truncated`) and how to get the rest (`notes`).
  * Read-only. Tools read the lake and the notebook. Writes: DuckDB spill files under
    data/tmp, and the rsID cache under data/cache (public data only).
  * The only outbound request is the rsID lookup in `rsid.resolve`, which sends the rsID alone
    to Ensembl. `offline=true` on the call or GENOMEMO_OFFLINE=1 in the environment turns it off.
  * `run_sql` runs on its own DuckDB connection locked to the lake directory (see
    `sql_connection`): exactly one SELECT, no files outside data/lake, no extensions, settings
    locked, a row cap and a time limit.

Environment
  GENOMEMO_DEFAULT_SAMPLE   sample used when a tool call names none
  GENOMEMO_OFFLINE=1        never call Ensembl; rsIDs resolve through the local ClinVar table only
"""

from __future__ import annotations

import datetime as dt
import importlib
import inspect
import json
import logging
import math
import os
import re
import threading
import time
from collections.abc import Callable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import Decimal
from typing import Any

import duckdb
import yaml

from . import config, db, queries
from . import rsid as rsid_mod
from .genotype import Site, genotype_sites
from .i18n import keep

log = logging.getLogger(__name__)

MAX_RESULT_CHARS = 30_000  # whole result as JSON; Claude Code warns past ~10k tokens, files past 50k chars
MAX_TEXT = 1_000  # any single string, unless a tool cuts it shorter
SQL_DEFAULT_ROWS = 100
SQL_MAX_ROWS = 1_000
SQL_TIMEOUT_S = 30.0
SQL_CELL_CHARS = 500
SQL_MAX_TEMP = "8GiB"  # spill-to-disk cap for one run_sql query
MIN_AN_EAS = 2000  # East Asian allele number below which af_eas is noise (same as screen.py)

TIERS = ["act", "look", "carrier", "info", "review", "check", "weak"]
TIER_MEANING = {
    "act": "worth taking to a clinician: ACMG rule met, dominant-gene P/LP with >= 2 stars, or a "
           "biallelic genotype in a recessive gene (trusted call, not common; two variants count only when "
           "phase shows them on different copies: pattern two_variants_in_trans)",
    "look": "plausible but weaker: single-submitter dominant, low penetrance, two hets with unknown "
            "phase, gene without curated inheritance",
    "carrier": "one P/LP copy in a recessive gene: carrier status, relevant for family planning",
    "info": "risk-factor, protective or drug-response entry with at least one star",
    "review": "conflicting classifications, 0-star P/LP, or a 'pathogenic' allele that is common",
    "check": ("the call itself is low quality, or lies where short reads cannot be relied on (reasons[] say which); "
              "confirm before reading anything into it"),
    "weak": "risk/protective/drug-response entry with 0 stars (old single-study association)",
}  # fmt: skip

# Genes a short-read VCF cannot assess well (pseudogenes, copy number). CLAUDE.md lists the rest.
BLIND_SPOT_GENES = {
    "GBA1": "close pseudogene (GBAP1): the VCF misses p.Leu483Pro (L444P) and the recombinant alleles; table gba1 "
            "holds what was called from the reads when they were analysed (run_sql), an inferred result",
    "GBA": "old name of GBA1; see GBA1 and table gba1",
    "PMS2": "close pseudogene (PMS2CL): exons 12-15 are identical or nearly identical to it, exons 9 and 11 share "
            "sequence in part. A missing record there reads unknown; Lynch-syndrome variants in those exons are "
            "not assessed. Exons 1-8 and 10 are read normally",
    "CYP21A2": "in the RCCX repeat with its pseudogene CYP21A1P: copy changes, fusions and gene conversions are not "
               "in the VCF, and a missing record in the gene reads unknown. Table cyp21a2 (when `genomemo reads "
               "cyp21a2` ran) gives the copy number and leads to carrier status of congenital adrenal hyperplasia, "
               "a hint only",
    "CYP2D6": "pseudogenes and copy-number changes (deletions, duplications, hybrids)",
    "CYP2A6": "whole-gene deletion (*4), duplications and CYP2A6/CYP2A7 hybrids are not in the VCF; table gene_copies "
              "holds the copy number when the reads were analysed (run_sql), an inferred result",
    "GSTM1": "often deleted outright, which a VCF does not show; see table gene_copies",
    "GSTT1": "often deleted outright and absent from the primary GRCh38 chromosome 22, so the VCF holds nothing on "
             "it; see table gene_copies",
    "UGT2B17": "often deleted outright, which a VCF does not show; see table gene_copies",
    **{gene: "a repeat expansion in this gene causes disease and is not in the VCF; table repeats holds the size "
             "read from the reads when they were analysed (run_sql; read that table's note first, most of its "
             "loci are sensitive), an inferred result. Other variants of the gene are read normally"
       for gene in ("HTT", "FMR1", "DMPK", "CNBP", "C9orf72", "FXN", "AR", "ATXN1", "ATXN2", "ATXN3", "CACNA1A",
                    "ATXN7", "TBP", "PPP2R2B", "ATXN10", "ATN1", "JPH3", "NOP56", "NOTCH2NLC", "PABPN1", "PHOX2B",
                    "CSTB", "TCF4", "AFF2")},
    "SMN1": "copy number (SMN1/SMN2 are near-identical); table smn holds the copy numbers when the reads were "
            "analysed (run_sql), an inferred result",
    "SMN2": "copy number (SMN1/SMN2); see table smn",
    "HBA1": "copy number (alpha-thalassaemia deletions); table hba holds the deletions found when the reads were "
            "analysed (run_sql), an inferred result",
    "HBA2": "copy number (alpha-thalassaemia deletions); see table hba. Its point variants (Hb Constant Spring, Quong "
            "Sze) are in the VCF. Opposite a called deletion the VCF writes a carried variant as homozygous: the "
            "genotype tools then return status hemi with copies 1 (one copy of the variant, the other chromosome lacks "
            "the stretch) and findings.pattern is over_alpha0_deletion or over_alpha_plus_deletion",
}  # fmt: skip

TABLE_NOTES = {
    "calls": "Per sample, only the alleles the sample carries (a VCF lists differences from the "
             "reference). No row does NOT mean reference: use genotype_rsid / genotype_site. "
             "zygosity het|hom|het_alt|hemi; het_alt = this ALT plus a different ALT. in_callable: "
             "inside the sample's callable regions.",
    "callable": "Per sample, closed intervals [start_pos, end_pos] where the genotype can be trusted. "
                "Macro is_callable(sample, chrom, pos) (NULL = sample has no callable data).",
    "clinvar": "ClinVar, GRCh38 normalised alleles. sig P|LP|P/LP|VUS|LB|B|B/LB|conflicting|"
               "drug_response|risk|protective|other|none; stars 0-4 (>= 2 without conflict = strong).",
    "genes": "Ensembl 116 genes, one canonical transcript each (MANE Select where it exists).",
    "transcripts": "Ensembl 116 canonical transcripts.",
    "cds": "Coding exons of the canonical transcripts, [start_pos, end_pos].",
    "csq": "bcftools csq consequence of every allele some sample carries, canonical transcripts only. "
           "An allele nobody carries has no row: never annotated, not 'outside every gene'.",
    "csq_all": "Like csq but on every Ensembl 116 transcript, coding/splice rows only (MODIFIER dropped). "
               "is_canonical, is_mane_select, is_basic, tsl, exon_rank/n_exons, nmd_escape, protein_pos/"
               "protein_length per row. Several rows per allele and gene.",
    "gene_dosage": "ClinGen dosage sensitivity per gene. hi_score 3 sufficient, 2 some, 1 little, 0 none, "
                   "30 recessive (one copy not enough), 40 unlikely; NULL = not curated.",
    "gene_constraint": "gnomAD v4.1 constraint per Ensembl gene (MANE transcript): loeuf (< 0.45 constrained), "
                       "pli, mis_z. Selection evidence, not proof of a disease mechanism.",
    "candidates": "Per sample, rare predicted-damaging variants in disease genes that ClinVar does not list "
                  "as P/LP: leads, not diagnoses. tier lead|look|carrier|check|weak; kind "
                  "lof|missense|splice|inframe|uorf; pattern, reasons[] say why; splice_* columns only on kind splice, "
                  "inframe_change, inframe_aa, in_tandem_repeat only on kind inframe, uorf_effect, uorf_kozak, "
                  "uorf_distance only on kind uorf (a 5' UTR allele whose new upstream start runs into the coding "
                  "sequence; word it as 'ribosomes may start there; in some genes that lowers the amount of normal "
                  "protein', never harmful, always a hint).",
    "splice_pred": "SpliceAI (run locally) on rare alleles some sample carries in disease genes, one row per allele and "
                   "canonical transcript. status scored|not_scored (not_scored_reason). ds_ag/ds_al/ds_dg/ds_dl raw "
                   "delta scores 0-1 (acceptor/donor gain/loss) at pos_*; ds_max, ds_max_kind; ds_max_masked; region "
                   "donor_region|acceptor_region|intron_near|exon (coding; only these regions are scored), "
                   "junction_distance/_side, in_cds. Deep intronic alleles (more than 50 bases from an exon), exonic "
                   "ones outside the coding sequence, single-exon genes and the canonical +-1,2 (read as loss of "
                   "function by candidates) are not scored. No row = not assessed; a low score = no predicted "
                   "effect, not 'normal splicing'.",
    "ancestry": "Per sample, `genomemo ancestry run`: share_* of five continental groups, nearest_pop among five East "
                "Asian reference populations, cline_score / cline_zone on the Han north-south direction. Use the "
                "ancestry tool to read it with its limits.",
    "haplogroups": "Per sample and line (maternal = mitochondrial DNA, paternal = Y chromosome), `genomemo ancestry "
                   "haplogroups`: status, haplogroup, path from the root of the tree, tool and tree version. Prefer "
                   "the haplogroups tool. A haplogroup is one line of ancestors, not ethnicity, a share or a place; "
                   "no_call, no_data, sex_unknown and not_run mean cannot tell.",
    "ancestry_sites": "The ancestry panel: common autosomal SNVs with reference-group frequencies (1000 Genomes, "
                      "WBBC). Sample-independent.",
    "ancestry_ref": "1000 Genomes East Asian founders and the ancestry module's reference people among them: "
                    "population, leave-one-out principal components and cline score. in_reference false = taken "
                    "out as a close relative of another founder (exclusion, relatives, kinship_max); filter on "
                    "in_reference to count the reference. No genotypes.",
    "ancestry_model": "Constants of the ancestry model (regional marks, PCA eigenvalues).",
    "ancestry_groups": "The wider reference groups (`genomemo ancestry build-groups`, gnomAD's HGDP + 1000 Genomes "
                       "callset): one row per group with its cluster, region, project, n_people and how often its own "
                       "held-out people were placed back in it. Groups of one cluster cannot be told apart and are "
                       "only ever reported together. Sample-independent.",
    "ancestry_group_ref": "The people behind `ancestry_groups`: population, region, in_reference, exclusion "
                          "(child_in_pedigree | close_relative | contamination | group_too_small | other_project), "
                          "and where each reference person was placed when held out. No genotypes.",
    "ancestry_group_match": "Per sample, `genomemo ancestry groups`: which cluster of the wider reference groups the "
                            "genome is most similar to. status ok|unclear|too_few_sites|no_callable; cluster, "
                            "groups_in_cluster, margin. Use the ancestry tool to read it with its limits: unclear and "
                            "the other statuses mean cannot tell, and a group that is not in the reference cannot be "
                            "recognised.",
    "prs": "Per sample, `genomemo prs run`: one row per polygenic score; status ok|too_few_sites|reference_mismatch|"
           "not_applicable|sex_unknown|no_callable, percentile and z among the reference people. Use the "
           "polygenic_scores tool to read it with the effect sizes and limits.",
    "prs_scores": "The polygenic-score panel as built: PGS id, trait, licence, matching and calibration (JSON).",
    "prs_sites": "Sites of the polygenic scores matched to 1000 Genomes (GRCh38, plus strand). Sample-independent.",
    "prs_weights": "Per score and site: w_alt (weight per ALT copy), const, the published effect allele and weight.",
    "freq":"gnomAD v4.1 af/an/nhomalt, East Asian af_eas/an_eas, WBBC Han af_wbbc (+ north/central/"
            "south/lingnan). Only alleles in calls or clinvar. NULL = not observed in that source; "
            "an_eas < 2000 is noisy.",
    "alphamissense": "AlphaMissense score/class of carried or ClinVar missense SNVs. Supporting evidence only.",
    "acmg_sf": "ACMG secondary-findings genes v3.3 with the reporting rule.",
    "gene_disease": ("GenCC gene-disease assertions. Rows classified Supportive are all Orphanet's and carry a disease's "
                     "usual mode into every gene listed under it: the screen does not read one that contradicts a "
                     "Definitive, Strong or Moderate row, so do not read a mode from a Supportive row alone."),
    "gene_moi": "Inheritance modes per gene from Definitive/Strong/Moderate GenCC assertions.",
    "panel_moi": "ClinGen expert panels' P/LP variant classifications (Evidence Repository): variation_id (ClinVar), "
                 "gene, disease, mondo_id, moi AR|AD|XL|SD|MT|other with moi_text in ERepo's words, assertion, "
                 "panel, dates. moi is the mode of the disease the panel classified the variant for, not a "
                 "statement that one copy is harmless or that the variant causes nothing else.",
    "findings": "Per sample, output of the ClinVar screen. tier act|look|carrier|info|review|check|"
                "weak; pattern, moi, reasons[] say why. pattern over_alpha0_deletion / over_alpha_plus_deletion: one "
                "copy of an alpha-globin variant opposite a deletion the reads show (table hba), not two copies. "
                "phase in_trans|in_cis|unknown with phase_partner and phase_source (reads|vcf|same_repeat) for two P/LP hets "
                "in one recessive gene; unknown is never compound heterozygous. phase_hint trans|cis: what the "
                "reads suggest for a pair they often get wrong (an indel, or 500+ bases apart): a hint, still unknown. "
                "moi_guard haploinsufficient|dominant_lof_records|dominant_other_records: the record names a "
                "recessive condition only, but one copy may not be harmless in this gene, so it is not read as "
                "carrier status only (pattern dominant_or_recessive). moi_source expert_panel: the mode a ClinGen "
                "expert panel states for this variant (panel, panel_disease; table panel_moi), read before the "
                "record's conditions. pattern x_linked_het (one of a woman's two copies) | hemizygous (a man's one "
                "copy) | x_linked_hom (every copy): an X-linked condition, never worded as dominant. For "
                "x_linked_het the data cannot say whether a woman with one copy is affected or a carrier only: say "
                "that it differs between conditions, and that each child has a 1 in 2 chance of receiving that X. "
                "splice_score / splice_change / splice_region: SpliceAI run on this machine for the allele (NULL = "
                "not assessed, never 'no effect'). A reason 'protein unchanged, ...' marks a P/LP record whose "
                "consequence leaves the protein as it is: a score from 0.2 up is one possible explanation, a "
                "prediction only, and never the basis of ClinVar's classification; a low score is not normal "
                "splicing.",
    "pgx_genes": "Per sample, PharmCAT gene calls. status called|incomplete|ambiguous|not_called. call_from "
                 "vcf|reads|mito says where the call came from (reads: CYP2D6, HLA-A/B from another tool; mito: "
                 "MT-RNR1 read from the chrM calls; both inferred).",
    "mito": "Per sample, mitochondrial DNA (genomemo mito run): data status ok|no_data|no_callable|no_chrm_calls, "
            "MT-RNR1 call (mt_rnr1_status called|low_confidence|no_call|no_data|not_run), counts of mixed positions, "
            "mixture_suspected. Every chrM result is a share of reads.",
    "mito_variants": "Per sample, chrM alleles worth showing: kinds[] disease|heteroplasmy|mt_rnr1, share (of reads), "
                     "state homoplasmic|heteroplasmic|low_level, status heteroplasmy|uncertain|likely_artefact, flags[], "
                     "ClinVar columns and tier act|look|info|review|check.",
    "cyp2d6": "Per sample, CYP2D6 called from the reads (Cyrius; PyPGx as a second opinion): status called|"
              "low_confidence|ambiguous|no_call, diplotype, copy_number, structural_alleles, agreement, flags. "
              "Only 'called' reaches PharmCAT. Not a clinical test.",
    "smn": "Per sample, SMN1 and SMN2 copy number from the reads (SMNCopyNumberCaller), for spinal muscular atrophy "
           "carrier status: status called|low_confidence|no_call, smn1_copies (1 = carrier, 0 = no SMN1), smn2_copies, "
           "reasons, flags. no_call or no row is unknown, never 'two copies'. Two copies do not rule a carrier out "
           "(both on one chromosome, or a small variant). SMN2 does not change carrier status. An inferred copy "
           "number, not a clinical test: a carrier or zero-copy result needs MLPA or qPCR in a clinical lab.",
    "hba": "Per sample, alpha-thalassaemia deletions in HBA1/HBA2 from the reads (depth and breakpoint reads): status "
           "called|low_confidence|no_call, genotype (e.g. --SEA/αα, -α3.7/αα, αα/αα), alpha_genes, clinical_class, "
           "alpha0_chromosomes (a chromosome with both genes deleted: what matters for children), reasons, "
           "not_assessed. no_call or no row is unknown, never 'four genes'. αα/αα means none of the assessed "
           "deletions was found; point mutations and rare deletions are not covered. Not a clinical test: confirm "
           "with a blood count, haemoglobin analysis and gap-PCR or MLPA.",
    "cyp21a2": "Per sample, CYP21A2 (congenital adrenal hyperplasia) from the reads by this project's own method: "
               "status called|low_confidence|no_call, copies (CYP21A2 + pseudogene CYP21A1P units, 4 is usual), "
               "gene_like_copies, finding none_seen|carrier_pattern|no_intact_copy_pattern|cannot_tell, variants "
               "(ClinVar names on NM_000500.9; legacy_names; variant_classes classic|non_classic belong to the "
               "variant, never to the person), reasons, flags, not_assessed. Copy number is fairly certain at most; "
               "carrier_pattern and no_intact_copy_pattern are a hint only (frozen rules found 8 of 10 carriers and "
               "called 1 of 145 non-carriers; no laboratory-confirmed carrier was tested): say 'if real' and name "
               "the clinical test (sequencing plus MLPA, with the parents). cannot_tell and no_call are no verdict; "
               "none_seen is 'no sign seen in what was assessed', never 'not a carrier'.",
    "gba1": "Per sample, GBA1 from the reads (Gauchian), for the Gaucher-disease variants that the pseudogene GBAP1 "
            "hides from a VCF: status called|low_confidence|no_call, gaucher none_found|carrier|biallelic|"
            "phase_unknown, variants (tool names; legacy_names give the old numbering, L483P = L444P), "
            "variant_classes gaucher_pathogenic|pd_risk_only, total_cn (GBA1+GBAP1, 4 is usual; a gain is not "
            "pathogenic by itself), reasons, flags, not_assessed. no_call or no row is unknown, never 'no variant'. "
            "none_found covers only the tool's list of known variants. phase_unknown is never compound "
            "heterozygous. gbap1_variants: variants the tool reported whose reads lie on the pseudogene, so they "
            "are not GBA1 variants and not counted (placement has the read counts). A called variant is also a risk factor for Parkinson's disease (odds ratios from "
            "case-control studies, no personal probability): sensitive, mention it only when the user asks about "
            "GBA1, Gaucher or Parkinson's disease. Not a clinical test: confirm in a clinical lab.",
    "sv": "Per sample, structural variants and copy-number changes as the sequencing provider's own files report "
          "them (source sv = breakpoint caller, cnv = depth caller). IMPORT ONLY: nothing here is interpreted (the "
          "reading is table sv_leads), no row is a finding, and a healthy person carries about 13,000 confident events, about 50 of them in "
          "coding sequence. Count rows with is_representative only (one event seen by both callers is two rows). "
          "confident = passed the callers' filters and, from 10 kb up, reported by both callers (not_confident "
          "lists why not): a rare large event that only one caller reports was wrong about nine times in ten "
          "(depth caller) or two in three (breakpoint caller). Deletions of 50-299 bases are the noisiest (about "
          "83% real; about one in five heterozygous ones is written homozygous). gnomad_match / kg_match "
          "matched|no_match|not_assessed: no_match is NOT rare (a person has over 3,000 confident events matched "
          "in neither set); a frequency is given only for a matched site. Absence is not a result: short reads "
          "miss a quarter to over half of real structural variants, so no row never means no deletion; for "
          "CYP2A6, GSTM1, GSTT1, UGT2B17, CYP2D6, SMN1, GBA1 and the alpha-globin genes use their own tables. "
          "Cell-line DNA carries somatic events (flag ig_tr_locus). Never a clinical result.",
    "cnv_ref_segments": "Per sample, stretches where the provider's depth caller measured the copy number and "
                        "reported no change of 10 kb or more. Never 'no deletion': shorter changes, balanced "
                        "rearrangements and changes between near-identical copies are not covered, and about one "
                        "true deletion of 10-100 kb in five lay inside such a segment in the validation.",
    "sv_genes": "Per sample, event x gene for the rows of `sv`: hit whole_gene|coding|utr|exonic|intronic on the "
                "canonical transcript, exons and coding bases hit, frame (only where it can be told), the gene's "
                "ClinGen dosage scores, LOEUF, inheritance modes. Join to `sv` on (sample, sv_id) and filter on "
                "sv.is_representative AND sv.confident first: one artefact of several megabases gives hundreds "
                "of rows. A gene hit is a fact about coordinates, not a finding.",
    "sv_regions": "Per sample, event x ClinGen recurrent deletion/duplication region, with the share of the region "
                  "and of the event that overlap. Join to `sv` and filter on confident first.",
    "clingen_regions": "ClinGen's dosage-sensitivity curation of recurrent deletion and duplication regions "
                       "(GRCh38), as published: hi_score, ts_score (3 = sufficient evidence).",
    "sv_popfreq": "Structural-variant sites of gnomAD-SV v4.1 and of the 1000 Genomes high-coverage callset "
                  "(partition `source`), compacted. Reference data for matching; no sample's genotypes.",
    "sv_leads": "Per sample, `genomemo candidates sv`: the confident deletions, duplications and insertions of `sv` "
                "(300 bases or more, known size) that touch coding sequence of a disease gene or cover most of a "
                "ClinGen recurrent region and are not common; one row per event (genes[] lists every disease gene "
                "it touches). tier lead|look|carrier|weak; pattern, mechanism, effect, reasons[], not_assessed[]. "
                "Every row is a lead, never a diagnosis; prefer the structural_variant_leads tool. No row is never "
                "'no structural variant'.",
    "gene_copies": "Per sample and gene, copy number of four genes that are often deleted outright, read from the "
                   "depth of the reads: CYP2A6 (deletion = *4), GSTM1, GSTT1, UGT2B17. status called|low_confidence|"
                   "no_call, copies (0 = no enzyme, 1 = less, not none, 2 = no whole-gene deletion; NULL when "
                   "no_call), deletion_state, quality, reasons, flags, star_alleles, star_meaning, guideline (what "
                   "CPIC, FDA and ClinPGx say, with the date checked), evidence, not_assessed. A deletion here is "
                   "common in East Asians and is not a disease; word it as information. no_call or no row is "
                   "unknown, never 'two copies'. Two copies does not cover small variants inside the gene, and "
                   "depth cannot tell a CYP2A6 deletion from a CYP2A6/CYP2A7 hybrid. More than two copies is a "
                   "hint at most. Only UGT2B17 at 0 copies has a regulator's note (belzutifan, FDA). An inferred "
                   "copy number, not a clinical test.",
    "phase": "Per sample, heterozygous alleles phased from the reads (WhatsHap): hap 0|1 is the copy that carries "
             "the ALT, ps the phase set. Two alleles compare only within one chrom and ps: same hap = same copy "
             "(cis), different = one on each (trans). Rely on it for two SNVs less than 500 bases apart; with an "
             "insertion or deletion, or further apart, it is wrong in a few percent of pairs: a hint only. No "
             "common set, or no row, is unknown, never cis or trans. calls.gt with '|' and calls.ps hold the "
             "VCF's own phase, which wins where it exists.",
    "repeats": "Per sample and locus, disease-causing repeat expansions sized from the reads with ExpansionHunter "
               "(the loci of panels/repeats.yaml: HTT, FMR1, DMPK, C9orf72, FXN, the ataxia genes and others): status "
               "called|low_confidence|no_call; repeats (a count only when reads span the allele, else NULL), "
               "repeat_min, repeat_max (the tool's interval; repeat_max is not an upper bound), sizing exact|weak|"
               "at_least, allele_class normal|intermediate|reduced_penetrance|full|uncertain_size with "
               "possible_classes and class_terms (the locus's own words), finding, ranges, copies (1 on chrX in a "
               "man), reasons, flags, sensitive, not_assessed. no_call or no row is unknown, never 'normal'. A "
               "called normal row means no expansion was seen, not that there is none: a long expansion can be "
               "missed, and two alleles of one size cannot be told from one allele plus an unseen long one. Any "
               "allele outside the normal range is a lead only (no laboratory-confirmed expansion was available "
               "to validate the method) and such results are common in healthy people, intermediate ones most of "
               "all; it needs a clinical laboratory (PCR, repeat-primed PCR, Southern blot). Rows with sensitive "
               "= true are adult-onset neurodegenerative diseases without a treatment that changes their course "
               "(Huntington disease and others): never mention their result unprompted; give it only when the "
               "user asks about that gene or disease, say it is a lead, and suggest genetic counselling before a "
               "confirming test.",
    "phase_summary": "Per sample, the read-backed phasing run: status ok|partial|failed, chromosomes[] that were "
                     "phased, n_het, n_phased, share_phased, block_n50, tool, tool_version. No row means the "
                     "step never ran: then only the VCF's own phase is available.",
    "hla_types": "Per sample and gene, HLA class I and II typed from the reads (T1K, IPD-IMGT/HLA): status typed|"
                 "low_confidence|not_typed, allele1/allele2 at two fields, reasons. A gene without a row or not "
                 "typed is unknown, never negative. Not a clinical HLA test, not for transplant matching.",
    "pgx_drugs": "Per sample, one row per drug x source (CPIC/DPWG/FDA). matched=false rows say why "
                 "there is no recommendation.",
    "pgx_positions": "Per sample, every PGx position traced back to genotypes.",
    "traits": "Per sample, trait panel readings. status read|phase_assumed|ambiguous|other_haplotype|"
              "unknown|other_allele|low_confidence; the last four carry no reading. sensitive rows "
              "(APOE, RNF213) are not shown unprompted. The text columns are Chinese; each has a sibling "
              "`<name>_en` with the same text in English (the traits tool returns one language).",
    "carrier_screen": "Per sample, `genomemo carrier run`: one row per gene of the ACMG Tier 3 carrier-screening list "
                      "(panels/carrier_screening.yaml, 97 autosomal recessive + 16 X-linked). status carrier|"
                      "see_findings|unclear|none_found|not_assessable (meanings: tool carrier_screening), pattern, "
                      "basis, confidence, coverage columns, not_seen[], evidence[]. Use the tool carrier_screening, "
                      "which withholds the sensitive FMR1 row unless asked; none_found is never 'not a carrier'.",
    "sources": "Provenance of every dataset and per-sample run: cite versions from here.",
}  # fmt: skip

# How each genotype_sites status is known, and what it may be used to say.
KNOWN_BY = {"het": "direct_call", "hom": "direct_call", "hemi": "direct_call", "het_alt": "direct_call",
            "other_allele": "direct_call", "hom_ref": "callable_reference", "unknown": "unknown"}  # fmt: skip
STATUS_MEANING = {
    "het": "one copy of this ALT allele, read from a VCF record",
    "hom": "two copies of this ALT allele, read from a VCF record",
    "hemi": "one (haploid) copy of this ALT allele, read from a VCF record",
    "het_alt": "one copy of this ALT; the other allele is a different ALT, not the reference",
    "hom_ref": "no VCF record and the site is callable: reference allele on both copies",
    "other_allele": "a different variant is recorded at this site; this ALT is not in the call (see notes)",
    "unknown": "no record, and the site is not known to be callable or lies in sequence nearly identical to a "
               "pseudogene (GBA1 exons 9-11, PMS2 exons 9 and 11-15, CYP21A2; see notes): the genotype cannot be "
               "read. Never report this as absent, reference or normal",
}  # fmt: skip


class ToolError(Exception):
    """A failure the model can read and act on: bad input, unknown sample, blocked query."""

    def __init__(self, message: str, **details: Any) -> None:
        super().__init__(message)
        self.details = details


@dataclass(frozen=True)
class ToolSpec:
    name: str
    description: str
    input_schema: dict[str, Any]
    func: Callable[..., dict[str, Any]]
    open_world: bool = False  # may make an outbound request (rsID lookup)


TOOLS: dict[str, ToolSpec] = {}


def _tool(name: str, description: str, properties: dict[str, Any] | None = None,
          required: tuple[str, ...] = (), *, open_world: bool = False) -> Callable:  # fmt: skip
    schema = {"type": "object", "properties": properties or {}, "required": list(required),
              "additionalProperties": False}  # fmt: skip

    def register(func: Callable[..., dict[str, Any]]) -> Callable[..., dict[str, Any]]:
        TOOLS[name] = ToolSpec(name, inspect.cleandoc(description), schema, func, open_world)
        return func

    return register


def default_sample() -> str | None:
    return os.environ.get("GENOMEMO_DEFAULT_SAMPLE") or None


def offline_forced() -> bool:
    return os.environ.get("GENOMEMO_OFFLINE", "").strip().lower() in ("1", "true", "yes", "on")


# ---------------------------------------------------------------------------------------------
# Input validation (the subset of JSON Schema the tools use)

_TYPES: dict[str, Callable[[Any], bool]] = {
    "string": lambda v: isinstance(v, str),
    "integer": lambda v: isinstance(v, int) and not isinstance(v, bool),
    "number": lambda v: isinstance(v, (int, float)) and not isinstance(v, bool),
    "boolean": lambda v: isinstance(v, bool),
    "array": lambda v: isinstance(v, list),
    "object": lambda v: isinstance(v, dict),
}


def _check(where: str, value: Any, schema: Mapping[str, Any]) -> Any:
    kind = schema.get("type")
    if kind == "integer" and isinstance(value, float) and value.is_integer():
        value = int(value)
    if kind and not _TYPES[kind](value):
        raise ToolError(f"{where}: expected {kind}, got {type(value).__name__} {value!r:.60}")
    if "enum" in schema and value not in schema["enum"]:
        raise ToolError(f"{where}: {value!r:.60} is not one of {schema['enum']}")
    if "minimum" in schema and value < schema["minimum"]:
        raise ToolError(f"{where}: must be >= {schema['minimum']}")
    if "maximum" in schema and value > schema["maximum"]:
        raise ToolError(f"{where}: must be <= {schema['maximum']}")
    if isinstance(value, str):
        if len(value) < schema.get("minLength", 0):
            raise ToolError(f"{where}: must not be empty")
        if "maxLength" in schema and len(value) > schema["maxLength"]:
            raise ToolError(f"{where}: longer than {schema['maxLength']} characters")
        if "pattern" in schema and not re.search(schema["pattern"], value):
            raise ToolError(f"{where}: {value!r:.60} does not match {schema['pattern']}")
    if isinstance(value, list):
        if "maxItems" in schema and len(value) > schema["maxItems"]:
            raise ToolError(f"{where}: at most {schema['maxItems']} items")
        if "items" in schema:
            value = [_check(f"{where}[{i}]", v, schema["items"]) for i, v in enumerate(value)]
    return value


def validate(schema: Mapping[str, Any], arguments: Mapping[str, Any] | None) -> dict[str, Any]:
    """Check `arguments` against a tool's input schema; returns the cleaned arguments.

    A null value for an optional argument counts as leaving it out (models send those).
    """
    if arguments is None:
        arguments = {}
    if not isinstance(arguments, Mapping):
        raise ToolError("Tool input must be a JSON object.")
    props = schema["properties"]
    unknown = sorted(set(arguments) - set(props))
    if unknown:
        raise ToolError(f"Unknown argument(s): {', '.join(unknown)}. Allowed: {', '.join(props) or '(none)'}.")
    required = schema.get("required", [])
    args = {k: v for k, v in arguments.items() if not (v is None and k not in required)}
    missing = [k for k in required if k not in args]
    if missing:
        raise ToolError(f"Missing required argument(s): {', '.join(missing)}.")
    return {k: _check(k, v, props[k]) for k, v in args.items()}


# ---------------------------------------------------------------------------------------------
# Result shaping: JSON-able values, cut text, a hard cap on size


def jsonable(value: Any) -> Any:
    """Plain JSON types. NaN/inf -> null. Floats below 1e5 keep 7 significant digits (FLOAT columns
    such as vaf carry float32 noise: 0.4500000178813934); larger ones (sums, positions) stay exact."""
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            return None
        return value if abs(value) >= 1e5 else float(f"{value:.7g}")
    if isinstance(value, Decimal):
        return jsonable(float(value))
    if isinstance(value, (dt.date, dt.datetime, dt.time)):
        return value.isoformat()
    if isinstance(value, (bytes, bytearray, memoryview)):
        return f"<{len(bytes(value))} bytes>"
    if isinstance(value, Mapping):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        return [jsonable(v) for v in value]
    return str(value)


def to_json(payload: Any) -> str:
    return json.dumps(jsonable(payload), ensure_ascii=False, separators=(",", ":"))


def clip(text: Any, limit: int = MAX_TEXT) -> Any:
    if isinstance(text, str) and len(text) > limit:
        return text[:limit] + f" …[cut: {len(text)} chars in full]"
    return text


def _clip_list(values: Any, limit: int) -> Any:
    if isinstance(values, list) and len(values) > limit:
        return values[:limit] + [f"…[{len(values) - limit} more]"]
    return values


def _clip_all(value: Any, limit: int) -> Any:
    if isinstance(value, str):
        return clip(value, limit)
    if isinstance(value, dict):
        return {k: _clip_all(v, limit) for k, v in value.items()}
    if isinstance(value, list):
        return [_clip_all(v, limit) for v in value]
    return value


def _longest_list(value: Any, depth: int = 0) -> list | None:
    """The list with the longest serialisation that can still be shortened (more than one item).

    A list contains its items, so the first shortenable list on a path always beats the lists
    nested inside it; only lists of a single item are looked into.
    """
    if isinstance(value, list) and len(value) > 1:
        return value
    if depth >= 4 or not isinstance(value, (dict, list)):
        return None
    best, best_size = None, -1
    for child in value.values() if isinstance(value, dict) else value:
        cand = _longest_list(child, depth + 1)
        if cand is not None and (size := len(to_json(cand))) > best_size:
            best, best_size = cand, size
    return best


def fit(payload: dict[str, Any], limit: int = MAX_RESULT_CHARS) -> dict[str, Any]:
    """Last line of defence: make the serialised result at most `limit` characters."""
    payload = jsonable(payload)
    if len(to_json(payload)) <= limit:
        return payload
    payload = _clip_all(payload, 300)
    while len(to_json(payload)) > limit:
        lst = _longest_list(payload)
        if lst is None:
            break
        del lst[max(1, len(lst) // 2):]
    note = ("Result cut to fit the size limit: long text shortened and the longest lists halved. "
            "Narrow the request (filters, a smaller limit) to see everything.")  # fmt: skip
    payload["truncated"] = True
    payload.setdefault("notes", []).append(note)
    if len(to_json(payload)) > limit:
        return {"truncated": True, "notes": [note], "preview": to_json(payload)[: limit - 500]}
    return payload


# ---------------------------------------------------------------------------------------------
# Running tools


def _local_paths() -> list[tuple[str, str]]:
    """Absolute paths of this machine that can surface in a result, with what to show instead."""
    shown: dict[str, str] = {}
    home = os.path.expanduser("~")
    for path, name in ((config.LAKE, "<lake>"), (config.DATA, "<data>"), (config.ROOT, "<project>"), (home, "~")):
        for form in (str(path), os.path.realpath(path)):
            shown.setdefault(form, name)
    return sorted(shown.items(), key=lambda kv: -len(kv[0]))  # the most specific prefix first


def redact(value: Any, paths: list[tuple[str, str]] | None = None) -> Any:
    """Replace local absolute paths in every string of a result.

    A tool result goes to a model provider. DuckDB can print where the data lives (settings, view
    definitions, error messages), and a home-directory path carries the account name, so it is
    replaced whatever function produced it.
    """
    paths = _local_paths() if paths is None else paths
    if isinstance(value, str):
        for prefix, name in paths:
            if prefix in value:
                value = value.replace(prefix, name)
        return value
    if isinstance(value, dict):
        return {redact(k, paths) if isinstance(k, str) else k: redact(v, paths) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [redact(v, paths) for v in value]
    return value


def call_tool(name: str, arguments: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Validate `arguments` and run the tool. Raises ToolError for anything the model can fix."""
    spec = TOOLS.get(name)
    if spec is None:
        raise ToolError(f"Unknown tool {name!r}.", tools=list(TOOLS))
    try:
        return redact(fit(spec.func(**validate(spec.input_schema, arguments))))
    except ToolError as e:
        raise ToolError(redact(str(e)), **redact(e.details)) from None


def run_tool(name: str, arguments: Mapping[str, Any] | None = None) -> tuple[dict[str, Any], bool]:
    """Like call_tool, but never raises: returns (payload, is_error)."""
    try:
        return call_tool(name, arguments), False
    except ToolError as e:
        return fit({"error": str(e), **e.details}), True
    except Exception as e:  # an environment problem or a bug: report it without a traceback
        log.exception("tool %s failed", name)
        return redact({"error": f"{type(e).__name__}: {clip(str(e), 500)}", "tool": name}), True


def anthropic_tools() -> list[dict[str, Any]]:
    """Definitions for the Anthropic Messages API `tools` parameter."""
    return [{"name": s.name, "description": s.description, "input_schema": json.loads(json.dumps(s.input_schema))}
            for s in TOOLS.values()]  # fmt: skip


# ---------------------------------------------------------------------------------------------
# Shared helpers


@contextmanager
def _lake() -> Iterator[duckdb.DuckDBPyConnection]:
    con = db.connect()
    try:
        yield con
    finally:
        con.close()


def _sample(sample: str | None) -> str:
    samples = list(config.load_samples())
    if not sample:
        sample = default_sample()
        if not sample:
            raise ToolError("No sample given and no default sample is configured (GENOMEMO_DEFAULT_SAMPLE). "
                            "Pass `sample`; registered ids are listed.", samples=samples)  # fmt: skip
        if sample not in samples:
            raise ToolError(f"GENOMEMO_DEFAULT_SAMPLE={sample!r} is not a registered sample.", samples=samples)
    if sample not in samples:
        raise ToolError(f"Unknown sample {sample!r}.", samples=samples)
    return sample


_rows = queries._rows  # (con, sql, params) -> list of row dicts


def _pick(row: Mapping[str, Any], keys: list[str], cut: Mapping[str, int] | None = None) -> dict[str, Any]:
    """The listed keys that exist in `row`, text cut to `cut[key]` characters (or MAX_TEXT)."""
    cut = cut or {}
    out = {}
    for k in keys:
        if k in row:
            v = row[k]
            out[k] = _clip_list(v, 20) if isinstance(v, list) else clip(v, cut.get(k, MAX_TEXT))
    return out


def _run_record(con: duckdb.DuckDBPyConnection, name: str) -> dict[str, Any] | None:
    if not queries.has_table(con, "sources"):
        return None
    rows = _rows(con, "SELECT version, ingested_at, n_rows FROM sources WHERE name = ?", [name])
    return rows[0] if rows else None


def _sql_quote(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


def _ident(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def _chrom(chrom: str) -> str:
    c = chrom.strip().upper().removeprefix("CHR")
    name = "chrM" if c in ("M", "MT") else f"chr{c}"
    if name not in config.CHROMS:
        raise ToolError(f"Unknown chromosome {chrom!r}; use chr1..chr22, chrX, chrY, chrM.")
    return name


SAMPLE_PROP = {"type": "string", "minLength": 1, "maxLength": 64,
               "description": "Sample id from list_samples. May be left out when a default sample is "
                              "configured (GENOMEMO_DEFAULT_SAMPLE); otherwise required."}  # fmt: skip


def _limit_prop(default: int, maximum: int) -> dict[str, Any]:
    return {"type": "integer", "minimum": 1, "maximum": maximum, "default": default,
            "description": f"Maximum rows to return (default {default}, at most {maximum})."}  # fmt: skip


OFFSET_PROP = {"type": "integer", "minimum": 0, "maximum": 100_000, "default": 0,
               "description": "Rows to skip, for paging through a truncated result."}  # fmt: skip


def _page_note(total: int, offset: int, shown: int, how: str) -> str | None:
    if offset + shown < total:
        return f"Showing rows {offset + 1}-{offset + shown} of {total}. {how}"
    return None


# ---------------------------------------------------------------------------------------------
# Samples and tables


@_tool(
    "list_samples",
    """
    List the registered samples (genomes) and what has been computed for each. Call this first:
    it gives the sample ids other tools take, the default sample (if configured), which
    chromosomes each sample has callable data for (a chromosome without callable data cannot be
    assessed at all; e.g. test samples cover chr1-22 only), and whether the clinical screen,
    pharmacogenomics and trait panel have been run for the sample.
    """,
)
def list_samples() -> dict[str, Any]:
    samples = config.load_samples()
    out: list[dict[str, Any]] = []
    with _lake() as con:
        n_calls: dict[str, int] = {}
        if queries.has_table(con, "calls"):
            n_calls = dict(con.execute("SELECT sample, count(*) FROM calls GROUP BY 1").fetchall())
        chroms: dict[str, list[str]] = {}
        if queries.has_table(con, "callable"):
            order = {c: i for i, c in enumerate(config.CHROMS)}
            for s, cs in con.execute("SELECT sample, list(DISTINCT chrom) FROM callable GROUP BY 1").fetchall():
                chroms[s] = sorted(cs, key=lambda c: order.get(c, 99))
        for s in samples.values():
            runs = {}
            for kind, record in (("clinical_screen", f"findings_{s.id}"), ("pharmacogenomics", f"pgx_{s.id}"),
                                 ("traits", f"traits_{s.id}")):  # fmt: skip
                r = _run_record(con, record)
                runs[kind] = {"run": r is not None, **({"version": r["version"], "at": r["ingested_at"]} if r else {})}
            out.append({"id": s.id, "label": s.label, "sex": s.sex, "role": s.role, "notes": clip(s.notes, 300),
                        "n_calls": n_calls.get(s.id), "callable_chromosomes": chroms.get(s.id, []),
                        "analyses": runs})  # fmt: skip
    notes = []
    if not samples:
        notes.append(f"No samples registered in {config.SAMPLES_TOML}.")
    if not default_sample():
        notes.append("No default sample configured: pass `sample` to every per-sample tool.")
    return {"default_sample": default_sample(), "rsid_lookup_offline": offline_forced(), "samples": out,
            "notes": notes}  # fmt: skip


@_tool(
    "list_tables",
    """
    List the tables (DuckDB views over the Parquet lake) with row counts, column names and what
    each holds, plus the provenance (name, version, date) of every ingested dataset, which is what
    answers should cite. Use before writing run_sql. describe_table gives column types.
    """,
)
def list_tables() -> dict[str, Any]:
    with _lake() as con:
        names = [r[0] for r in con.execute(
            "SELECT table_name FROM information_schema.tables WHERE table_schema = 'main' ORDER BY 1").fetchall()]
        tables = []
        for name in names:
            cols = [r[0] for r in con.execute(f"DESCRIBE {_ident(name)}").fetchall()]
            n = con.execute(f"SELECT count(*) FROM {_ident(name)}").fetchone()[0]
            tables.append({"table": name, "rows": n, "columns": cols, **({"note": TABLE_NOTES[name]}
                                                                          if name in TABLE_NOTES else {})})
        sources = (_rows(con, "SELECT name, kind, version, ingested_at FROM sources ORDER BY kind, name")
                   if "sources" in names else [])  # fmt: skip
    return {"tables": tables, "sources": sources,
            "conventions": "GRCh38; chrom 'chr1'..'chr22','chrX','chrY','chrM'; 1-based positions; closed "
                           "intervals [start_pos, end_pos]; variants join on (chrom, pos, ref, alt); per-sample "
                           "tables have a `sample` column. Macros: is_callable(sample, chrom, pos), chrom_rank(chrom)."}  # fmt: skip


@_tool(
    "describe_table",
    """
    Columns and types of one lake table, its row count (per sample for per-sample tables) and a
    note on what it holds and how to read it. Use before writing run_sql against an unfamiliar table.
    """,
    {"table": {"type": "string", "pattern": r"^[A-Za-z_][A-Za-z0-9_]*$", "maxLength": 64,
               "description": "Table name from list_tables, e.g. calls, clinvar, findings."}},
    ("table",),
)
def describe_table(table: str) -> dict[str, Any]:
    with _lake() as con:
        names = [r[0] for r in con.execute(
            "SELECT table_name FROM information_schema.tables WHERE table_schema = 'main'").fetchall()]
        if table not in names:
            raise ToolError(f"No table {table!r}.", tables=sorted(names))
        cols = [{"column": r[0], "type": r[1]} for r in con.execute(f"DESCRIBE {_ident(table)}").fetchall()]
        out: dict[str, Any] = {"table": table, "columns": cols,
                               "rows": con.execute(f"SELECT count(*) FROM {_ident(table)}").fetchone()[0]}  # fmt: skip
        if any(c["column"] == "sample" for c in cols):
            out["rows_by_sample"] = dict(con.execute(
                f"SELECT sample, count(*) FROM {_ident(table)} GROUP BY 1 ORDER BY 1").fetchall())
        if table in TABLE_NOTES:
            out["note"] = TABLE_NOTES[table]
    return out


# ---------------------------------------------------------------------------------------------
# Genotypes


def _variant_context(con: duckdb.DuckDBPyConnection, g: dict[str, Any]) -> dict[str, Any]:
    """ClinVar, consequence, frequency and AlphaMissense for one allele (as the API's variant endpoint)."""
    key = [g["chrom"], g["pos"], g["ref"], g["alt"]]
    where = "chrom = ? AND pos = ? AND ref = ? AND alt = ?"
    out: dict[str, Any] = {}
    out["clinvar"] = [_pick(r, list(r), {"conditions": 400, "clnsigconf": 300}) for r in _rows(con, f"""
        SELECT variation_id, rsid, gene, sig, stars, clnsig, clnsigconf, review_status, conditions, consequence
        FROM clinvar WHERE {where}""", key)] if queries.has_table(con, "clinvar") else []  # fmt: skip
    has_csq = queries.has_table(con, "csq")
    out["consequences"] = _rows(con, f"""
        SELECT gene, transcript_id, consequence, impact, aa_change, dna_change FROM csq WHERE {where}""",
        key) if has_csq else []  # fmt: skip
    # csq covers only alleles some sample carries: no rows otherwise means "never annotated".
    out["consequences_computed"] = has_csq and con.execute(
        f"SELECT 1 FROM calls WHERE {where} LIMIT 1", key).fetchone() is not None
    freq = _rows(con, f"SELECT * EXCLUDE (chrom, pos, ref, alt) FROM freq WHERE {where}",
                 key) if queries.has_table(con, "freq") else []  # fmt: skip
    out["frequency"] = freq[0] if freq else None
    if queries.has_table(con, "alphamissense"):
        out["alphamissense"] = _rows(con, f"""
            SELECT transcript_id, protein_variant, am_pathogenicity, am_class FROM alphamissense WHERE {where}""", key)
    return out


def _genotypes(con: duckdb.DuckDBPyConnection, sample: str, sites: list[Site]) -> list[dict[str, Any]]:
    out = []
    for g in genotype_sites(con, sample, sites):
        g = {"known_by": KNOWN_BY[g["status"]], **g, "meaning": STATUS_MEANING[g["status"]]}
        out.append({**g, **_variant_context(con, g)})
    return out


GENOTYPE_NOTES = [
    ("known_by: direct_call = read from a VCF record; callable_reference = no record at a callable site; "
    "unknown = cannot be read. Only direct_call / callable_reference with confident=true can be stated as fact."),
    ("reference_hint (on an unknown result): the site is outside the callable regions only because the variant "
    "caller's own genotype quality is low there, and the reads show no other allele. Word it as 'probably "
    "reference, a hint only'; never as 'not carried'. Such positions miss real variants far more often than "
    "callable ones."),
    "ref/alt are GRCh38 plus strand; papers and SNPedia often quote the minus strand.",
    ("frequency: gnomAD v4.1 (af, af_eas with an_eas) and WBBC Han (af_wbbc); null = not observed in that "
    f"source or not in the table; af_eas from an_eas < {MIN_AN_EAS} is noisy."),
    "consequences_computed=false: no sample carries this allele, so its consequence was never annotated.",
]


def _normalise(site: Site) -> Site:
    try:
        return rsid_mod.normalise([site])[0]
    except FileNotFoundError as e:
        raise ToolError("bcftools was not found on PATH, so the alleles cannot be normalised. Add its "
                        "directory to PATH in the server's environment.") from e  # fmt: skip
    except ValueError as e:
        raise ToolError(f"{e}. Check chrom/pos/ref against GRCh38; ref must be the reference base(s).") from e


@_tool(
    "genotype_rsid",
    """
    Genotype of one sample at every GRCh38 ALT allele of a dbSNP rsID. Use for any question about
    a named variant (rs671, rs1801133, ...). Alleles come from the local ClinVar table and, unless
    offline, from the public Ensembl REST API (only the rsID is sent). Returns one entry per ALT
    allele with: status (het | hom | hemi | het_alt | hom_ref | other_allele | unknown), known_by
    (direct_call | callable_reference | unknown), genotype, confident, notes, GQ/DP/VAF/FILTER, the
    ClinVar records, the consequence on the canonical transcript, population frequencies (gnomAD
    v4.1 incl. East Asian, WBBC Han) and AlphaMissense where present.
    Do not conclude: 'not carried' or 'normal' from status unknown (the site is not callable); a
    fact from confident=false (low GQ/DP, FILTER, outside callable regions: report as low
    confidence). ref/alt are plus strand: match papers through the rsID, never by letters.
    """,
    {"rsid": {"type": "string", "pattern": r"^[rR][sS][0-9]{1,12}$", "description": "dbSNP rsID, e.g. rs671."},
     "sample": SAMPLE_PROP,
     "offline": {"type": "boolean", "default": False,
                 "description": "Use only the local ClinVar table (no Ensembl request). ClinVar knows only "
                                "submitted alleles, so offline can miss alleles or the whole rsID."}},
    ("rsid",),
    open_world=True,
)
def genotype_rsid(rsid: str, sample: str | None = None, offline: bool = False) -> dict[str, Any]:
    s = _sample(sample)
    offline = offline or offline_forced()
    with _lake() as con:
        try:
            sites, source = rsid_mod.resolve(con, rsid, offline=offline)
        except FileNotFoundError as e:
            raise ToolError("bcftools was not found on PATH (needed to normalise Ensembl alleles). Fix PATH "
                            "in the server's environment, or call again with offline=true.") from e  # fmt: skip
        except ValueError as e:
            raise ToolError(str(e)) from e
        if not sites:
            hint = " Try offline=false: ClinVar lists only submitted alleles." if offline else ""
            raise ToolError(f"{rsid}: no GRCh38 mapping found (looked in: {source}).{hint}")
        alleles = _genotypes(con, s, sites)
    notes = list(GENOTYPE_NOTES)
    if "failed" in source:
        notes.insert(0, "The Ensembl lookup failed, so only ClinVar's alleles are listed; others may exist.")
    elif source == "clinvar":
        notes.insert(0, "Alleles from the local ClinVar table only; dbSNP may know more ALT alleles.")
    return {"sample": s, "rsid": rsid.lower(), "resolved_via": source, "alleles": alleles, "notes": notes}


@_tool(
    "genotype_site",
    """
    Genotype of one sample at one variant given as chrom/pos/ref/alt on GRCh38 (plus strand). The
    alleles are normalised (left-aligned, trimmed) against the reference first, so ref must match
    GRCh38. Use when there is no rsID or the question names coordinates or an HGVS-derived allele.
    Returns the same fields as genotype_rsid: status, known_by, genotype, confident, notes,
    quality fields, ClinVar, consequence, frequencies.
    Do not conclude 'not carried' or 'normal' from status unknown; confident=false is low confidence.
    """,
    {"chrom": {"type": "string", "pattern": r"^(chr)?([0-9]{1,2}|X|Y|M|MT)$", "description": "e.g. chr12 or 12."},
     "pos": {"type": "integer", "minimum": 1, "maximum": 250_000_000, "description": "1-based position."},
     "ref": {"type": "string", "pattern": r"^[ACGTNacgtn]+$", "maxLength": 1000, "description": "Reference allele."},
     "alt": {"type": "string", "pattern": r"^[ACGTNacgtn]+$", "maxLength": 1000, "description": "Alternate allele."},
     "sample": SAMPLE_PROP},
    ("chrom", "pos", "ref", "alt"),
)
def genotype_site(chrom: str, pos: int, ref: str, alt: str, sample: str | None = None) -> dict[str, Any]:
    s = _sample(sample)
    site = _normalise(Site(_chrom(chrom), pos, ref.upper(), alt.upper()))
    with _lake() as con:
        alleles = _genotypes(con, s, [site])
    return {"sample": s, "query": {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt},
            "normalised": {"chrom": site.chrom, "pos": site.pos, "ref": site.ref, "alt": site.alt},
            "alleles": alleles, "notes": list(GENOTYPE_NOTES)}  # fmt: skip


# ---------------------------------------------------------------------------------------------
# Genes and variants

GENE_VARIANT_KEYS = ["chrom", "pos", "ref", "alt", "vtype", "zygosity", "opposite_deletion", "gt", "dp", "gq", "vaf", "filter",
                     "in_callable", "consequence", "impact", "aa_change", "dna_change", "rsid", "clinvar_sig",
                     "clinvar_stars", "clinvar_conditions", "variation_id", "af_gnomad", "af_gnomad_eas",
                     "an_gnomad_eas", "af_wbbc"]  # fmt: skip


@_tool(
    "gene_report",
    """
    What one sample's data says about a gene: the gene model (Ensembl 116 canonical transcript),
    how much of its coding sequence is callable (cds_callable_pct), how many ClinVar P/LP alleles
    are known in it and how many sit at callable positions (plp_known / plp_assessable; sequence nearly
    identical to a pseudogene counts as not callable: paralog, paralog_cds_bp, plp_in_paralog; so does a
    stretch short reads misread, the middle of RPGR's exon ORF15: misread, misread_cds_bp, plp_in_misread), the
    variants the sample carries that change the protein or splicing or that ClinVar notes, the
    inheritance modes (GenCC) and the curated diseases.
    The variant list holds only carried alleles. A known P/LP allele that is not listed is
    reference only where the site is callable; check a specific allele with genotype_site or
    genotype_rsid. Low coverage, copy number and pseudogene genes cannot be called negative.
    """,
    {"gene": {"type": "string", "minLength": 1, "maxLength": 40, "description": "HGNC symbol (e.g. BRCA2) or Ensembl gene id."},
     "sample": SAMPLE_PROP,
     "limit": _limit_prop(100, 300)},
    ("gene",),
)
def gene_report(gene: str, sample: str | None = None, limit: int = 100) -> dict[str, Any]:
    s = _sample(sample)
    with _lake() as con:
        report = queries.gene_report(con, gene.strip(), [s])
        if report is None:
            similar = [r[0] for r in con.execute(
                "SELECT symbol FROM genes WHERE upper(symbol) LIKE upper(?) || '%' ORDER BY length(symbol), symbol LIMIT 10",
                [gene.strip()[:3]]).fetchall()] if queries.has_table(con, "genes") else []  # fmt: skip
            raise ToolError(f"Gene {gene!r} not found in the Ensembl gene models.", similar_symbols=similar)
        g = report["gene"]
        cov = report["samples"][0]
        variants = cov.pop("variants")
        out: dict[str, Any] = {"sample": s, "gene": _pick(g, list(g), {"description": 300}), **cov}
        out["variants"] = [_pick(v, GENE_VARIANT_KEYS, {"clinvar_conditions": 300}) for v in variants[:limit]]
        if queries.has_table(con, "gene_moi"):
            moi = _rows(con, "SELECT * EXCLUDE (gene) FROM gene_moi WHERE gene = ?", [g["symbol"]])
            out["inheritance"] = moi[0] if moi else None
        if queries.has_table(con, "gene_disease"):
            out["diseases"] = _rows(con, """
                SELECT DISTINCT disease, classification, moi, submitter FROM gene_disease
                WHERE gene = ? AND classification IN ('Definitive', 'Strong', 'Moderate')
                ORDER BY disease LIMIT 40""", [g["symbol"]])  # fmt: skip
    notes = [("variants: only alleles the sample carries that are HIGH/MODERATE/LOW impact or ClinVar-noted; "
             "n_variants_in_gene counts every carried allele in the gene span (intronic included).")]
    if len(variants) > limit:
        out["truncated"] = True
        notes.append(f"Showing {limit} of {len(variants)} variants; raise limit (max 300) or use run_sql.")
    if cov.get("cds_callable_pct") is None:
        notes.append("This sample has no callable-region data: no absence in this gene can be read.")
    elif cov["cds_callable_pct"] < 95:
        notes.append(f"Only {cov['cds_callable_pct']}% of the coding sequence is callable: the rest cannot be assessed.")
    symbol = g["symbol"]
    if symbol in BLIND_SPOT_GENES or symbol.startswith("HLA-") or g["chrom"] == "chrM":
        why = BLIND_SPOT_GENES.get(symbol, "HLA typing" if symbol.startswith("HLA-") else "mitochondrial heteroplasmy")
        notes.append(f"{symbol} is a blind spot of short-read VCFs ({why}): a clean result here is not a negative."
                     + (" A read-based call, when one was made, is in pharmacogenomics_genes (call_from = 'reads')."
                        if symbol == "CYP2D6" or symbol in ("HLA-A", "HLA-B") else "")
                     + (" Mitochondrial variants are read by share of reads: use the mitochondrial_dna tool, not the "
                        "zygosity shown here." if g["chrom"] == "chrM" else ""))  # fmt: skip
    out["notes"] = notes
    return out


@_tool(
    "find_variants",
    """
    List variants one sample carries that change a protein or splicing (canonical transcripts),
    filtered by impact, gene, ClinVar significance, zygosity and maximum population frequency.
    Use for 'rare loss-of-function variants', 'my HIGH-impact variants', 'variants ClinVar calls
    pathogenic' (clinical_findings gives the screened interpretation of those).
    Only carried alleles appear: an empty result means nothing carried matched in the annotated
    data, not that a gene or region is free of variants (check coverage with gene_report).
    max_af keeps alleles whose highest frequency (gnomAD all, gnomAD East Asian with enough
    alleles, WBBC Han) is at or below it; never observed counts as 0.
    """,
    {"sample": SAMPLE_PROP,
     "impact": {"type": "array", "items": {"type": "string", "enum": ["HIGH", "MODERATE", "LOW"]}, "maxItems": 3,
                "description": "Impacts to keep (default all three; MODIFIER is never listed)."},
     "gene": {"type": "string", "minLength": 1, "maxLength": 40, "description": "Only this gene symbol."},
     "clinvar_sig": {"type": "array", "maxItems": 13,
                     "items": {"type": "string", "enum": ["P", "LP", "P/LP", "VUS", "LB", "B", "B/LB", "conflicting",
                                                          "drug_response", "risk", "protective", "other", "none"]},
                     "description": "Keep only alleles with these ClinVar significance values."},
     "zygosity": {"type": "string", "enum": ["het", "hom", "het_alt", "hemi"]},
     "max_af": {"type": "number", "minimum": 0, "maximum": 1, "description": "e.g. 0.01 for rare."},
     "limit": _limit_prop(50, 200),
     "offset": OFFSET_PROP},
)
def find_variants(sample: str | None = None, impact: list[str] | None = None, gene: str | None = None,
                  clinvar_sig: list[str] | None = None, zygosity: str | None = None, max_af: float | None = None,
                  limit: int = 50, offset: int = 0) -> dict[str, Any]:  # fmt: skip
    s = _sample(sample)
    with _lake() as con:
        if not queries.has_table(con, "csq"):
            return {"available": False, "reason": "No consequence table yet: run `genomemo ingest csq`."}
        cond, params = ["c.sample = $sample"], {"sample": s}
        cond.append("list_contains($impact, q.impact)")
        params["impact"] = impact or ["HIGH", "MODERATE", "LOW"]
        if gene:
            cond.append("upper(q.gene) = upper($gene)")
            params["gene"] = gene
        if clinvar_sig:
            cond.append("list_contains($sig, v.sig)")
            params["sig"] = clinvar_sig
        if zygosity:
            cond.append("c.zygosity = $zyg")
            params["zyg"] = zygosity
        has_freq = queries.has_table(con, "freq")
        freq_cols, freq_join = queries.FREQ_NULL_COLS, ""
        if has_freq:
            freq_cols, freq_join = queries.FREQ_COLS, "LEFT JOIN freq f USING (chrom, pos, ref, alt)"
        if max_af is not None and has_freq:
            cond.append(f"""greatest(coalesce(f.af, 0), coalesce(CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END, 0),
                                     coalesce(f.af_wbbc, 0)) <= $max_af""")
            params["max_af"] = max_af
        base = f"""FROM calls c JOIN csq q USING (chrom, pos, ref, alt)
                   LEFT JOIN clinvar v USING (chrom, pos, ref, alt) {freq_join}
                   WHERE {' AND '.join(cond)}"""
        total = con.execute(f"SELECT count(*) {base}", params).fetchone()[0]
        rows = _rows(con, f"""
            SELECT c.chrom, c.pos, c.ref, c.alt, c.vtype, c.zygosity, c.gt, c.dp, c.gq, c.vaf, c.filter, c.in_callable,
                   q.gene, q.consequence, q.impact, q.aa_change, q.transcript_id,
                   v.variation_id, v.rsid, v.sig AS clinvar_sig, v.stars AS clinvar_stars, v.conditions AS clinvar_conditions,
                   {freq_cols}
            {base}
            ORDER BY list_position(['HIGH','MODERATE','LOW'], q.impact), chrom_rank(c.chrom), c.pos
            LIMIT {int(limit)} OFFSET {int(offset)}""", params)  # fmt: skip
    rows = [_pick(r, list(r), {"clinvar_conditions": 300}) for r in rows]
    notes = ["Only carried alleles on canonical transcripts; variants that matter only in another transcript are missed."]
    if max_af is not None and not has_freq:
        notes.append("No frequency table in the lake: max_af was not applied.")
    page = _page_note(total, offset, len(rows), "Use offset to page, or narrow the filters.")
    out = {"sample": s, "total": total, "rows": rows, "notes": notes}
    if page:
        out["truncated"] = True
        notes.append(page)
    return out


# ---------------------------------------------------------------------------------------------
# Analyses: clinical screen, pharmacogenomics, traits, report

FINDING_KEYS = ["tier", "pattern", "gene", "chrom", "pos", "ref", "alt", "rsid", "variation_id", "zygosity", "gt",
                "dp", "gq", "filter", "in_callable", "trusted_call", "sig", "stars", "review_status", "conditions",
                "consequence", "impact", "aa_change", "moi", "moi_source", "moi_guard", "panel", "panel_disease",
                "reasons", "af_max", "af_gnomad",
                "af_gnomad_eas", "af_wbbc", "common", "low_penetrance", "in_acmg_sf", "acmg_rule_met",
                "n_plp_in_gene", "phase", "phase_hint", "phase_partner", "phase_source", "mild_allele", "mild_case",
                "mild_partner"]  # fmt: skip


_MARKED = re.compile(r"\[\[[^|\]]+\|([^\]]*)\]\]")


def _plain(text: str) -> str:
    """Page text without its glossary marks ([[key|shown]] becomes shown)."""
    return _MARKED.sub(r"\1", text)


def _finding_row(r: dict[str, Any], rows: list[dict[str, Any]]) -> dict[str, Any]:
    """A findings row for a model; a listed mild allele (or the variant beside one) carries the list's text, and a
    listed 5T allele where it was read (`found_by`). A 5T allele counted in the reads alone has no VCF record: no GT,
    GQ, FILTER or depth of one is shown, `found_by_text` says how many fragments carry it."""
    out = _pick(r, FINDING_KEYS, {"conditions": 300})
    if r.get("mild_allele") or r.get("mild_partner"):
        from . import mild

        w = mild.row_wording(r, rows)
        if w is not None:
            out["mild"] = {"name": w["name"], "what": _plain(w["what"]), "this_genotype": _plain(w["meaning"]),
                           "frequency": _plain(w["frequency"]), "next_step": _plain(w["todo"]),
                           "evidence": w["evidence"], "in_repeat": w["in_repeat"],
                           "sources": [f"PMID {s['pmid']} ({s['read']})" for s in w["sources"]]}  # fmt: skip
            found = w.get("found_by")
            if found is not None:
                out["mild"].update(found_by=found["route"], found_by_text=_plain(found["text"]))
                if found["route"] == "reads":
                    for k in ("gt", "dp", "gq", "filter", "in_callable"):
                        out.pop(k, None)
    return out


@_tool(
    "clinical_findings",
    """
    Results of the ClinVar clinical screen for one sample: every ClinVar-noted variant the sample
    carries, sorted into tiers with the reasons. Tiers: act (worth taking to a clinician), look
    (plausible, weaker), carrier (one P/LP copy in a recessive gene), info (risk/protective/drug
    response, >= 1 star), review (conflicting, 0-star P/LP, common 'pathogenic'), check (call is
    low quality, or lies where short reads cannot be relied on: next to a near-identical copy in GBA1, PMS2,
    CYP21A2, or in the middle of RPGR's exon ORF15), weak (0-star associations; left out unless tier='weak' is asked for).
    A row with `mild_allele` is a listed mild pathogenic allele (GJB2 p.Val37Ile, p.Met34Thr; CFTR 5T with 11-13 TG):
    common, mild, not everyone with the genotype is affected. Word it from the row's `mild` text (what it is, what
    this genotype means, next step, PMIDs), never as an ordinary carrier or as the classic disease genotype; a row
    with `mild_partner` is the gene's other variant beside one.
    Returns counts per tier, the meaning of each tier, and the rows (quality, ClinVar stars and
    conditions, inheritance, frequencies, reasons[]).
    This screens only ClinVar-noted small variants at callable positions. An empty tier is not a
    clean bill of health: copy number, structural variants, repeats, uncallable regions and
    unreported variants are not covered. Not a clinical test: anything actionable needs
    confirmation in a clinical lab.
    """,
    {"sample": SAMPLE_PROP,
     "tier": {"type": "string", "enum": TIERS, "description": "Only this tier (default: every tier except weak)."},
     "gene": {"type": "string", "minLength": 1, "maxLength": 40, "description": "Only this gene symbol."},
     "limit": _limit_prop(50, 200),
     "offset": OFFSET_PROP},
)
def clinical_findings(sample: str | None = None, tier: str | None = None, gene: str | None = None,
                      limit: int = 50, offset: int = 0) -> dict[str, Any]:  # fmt: skip
    s = _sample(sample)
    with _lake() as con:
        run = _run_record(con, f"findings_{s}")
        if not queries.has_table(con, "findings"):
            return {"sample": s, "available": False, "reason": f"The screen has not been run: `genomemo screen -s {s}`."}
        counts = dict(con.execute("SELECT tier, count(*) FROM findings WHERE sample = ? GROUP BY 1", [s]).fetchall())
        cond, params = ["sample = $sample"], {"sample": s}
        if tier:
            cond.append("tier = $tier")
            params["tier"] = tier
        else:
            cond.append("tier <> 'weak'")
        if gene:
            cond.append("upper(gene) = upper($gene)")
            params["gene"] = gene
        where = " AND ".join(cond)
        total = con.execute(f"SELECT count(*) FROM findings WHERE {where}", params).fetchone()[0]
        rows = _rows(con, f"""
            SELECT * FROM findings WHERE {where}
            ORDER BY list_position({TIERS}, tier), stars DESC NULLS LAST, gene, pos
            LIMIT {int(limit)} OFFSET {int(offset)}""", params)  # fmt: skip
    out: dict[str, Any] = {
        "sample": s, "screen_run": run, "counts_by_tier": {t: counts.get(t, 0) for t in TIERS},
        "tier_meaning": TIER_MEANING, "total": total,
        "rows": [_finding_row(r, rows) for r in rows],
        "notes": ["Not a clinical test: confirm anything actionable in a clinical lab before acting.",
                  ("A heterozygous P/LP in a recessive gene is carrier status, not a diagnosis; two hets in one "
                  "gene are compound heterozygous only if shown to be in trans.")],
    }  # fmt: skip
    if run is None and not counts:
        out["notes"].insert(0, f"No screen results for {s}: run `genomemo screen -s {s}`.")
    page = _page_note(total, offset, len(rows), "Use offset to page, or filter by tier or gene.")
    if page:
        out["truncated"] = True
        out["notes"].append(page)
    return out


CANDIDATE_TIERS = ["lead", "look", "carrier", "check", "weak"]  # = candidates.TIER_ORDER
CANDIDATE_KEYS = ["chrom", "pos", "ref", "alt", "rsid", "gene", "tier", "pattern", "kind", "consequence",
                  "aa_change", "transcript_id", "on_canonical_transcript", "exon_rank", "n_exons", "nmd_escape",
                  "am_score", "zygosity", "gt", "phase", "n_hits_in_gene", "trusted_call", "gq", "dp", "vaf",
                  "filter", "af_max", "af_gnomad", "af_gnomad_eas", "af_wbbc", "nhomalt_gnomad", "moi",
                  "diseases", "hi_score", "loeuf", "clinvar_sig", "clinvar_stars", "clinvar_variation_id",
                  "reasons"]  # fmt: skip
SPLICE_KEYS = ["splice_score", "splice_change", "splice_change_pos", "splice_score_masked", "splice_region",
               "splice_junction_distance", "splice_junction_side", "splice_tool"]  # only on kind = splice rows
INFRAME_KEYS = ["inframe_change", "inframe_aa", "in_tandem_repeat"]  # only on kind = inframe rows
UORF_KEYS = ["uorf_effect", "uorf_kozak", "uorf_distance"]  # only on kind = uorf rows


def _candidate_row(r: Mapping[str, Any]) -> dict[str, Any]:
    extra = {"splice": SPLICE_KEYS, "inframe": INFRAME_KEYS, "uorf": UORF_KEYS}.get(r.get("kind") or "", [])
    return _pick(r, CANDIDATE_KEYS + extra, {"diseases": 200})


@_tool(
    "rare_candidates",
    """
    Leads beyond ClinVar for one sample: rare variants predicted to damage a protein (kind lof:
    stop-gain, frameshift, canonical splice site, start loss on any coding transcript; kind missense:
    AlphaMissense likely pathogenic; kind splice: SpliceAI, run locally, predicts a splicing change,
    splice_score = largest raw delta 0-1 with splice_change and splice_change_pos; kind inframe: an
    in-frame insertion or deletion or a stop loss, inframe_change deletion|insertion|stop_lost with
    inframe_aa amino acids, in_tandem_repeat) in genes with an
    established disease (GenCC), that the ClinVar screen does not already list as pathogenic. A
    splice row is capped at tier look; only RNA testing or a clinical lab can confirm a splicing effect.
    An inframe row is capped at tier look (no predictor; a length change is moderate evidence at best)
    and loses a level in a repeat, near the protein's ends, for an insertion. kind uorf: a 5' UTR allele
    (canonical transcript) that creates an upstream ATG, or removes an upstream ORF's stop, so that a
    start with a strong or moderate Kozak runs into the coding sequence (uorf_effect
    uaug_oorf|uaug_extension|ustop_oorf|ustop_extension, uorf_kozak, uorf_distance); capped at look, one
    copy in a recessive gene is weak. Word it as: ribosomes may start there, in some genes that lowers
    the amount of normal protein; never "harmful". These are predictions, not ACMG
    classifications: even tier lead is a lead to bring to a clinical geneticist, never a diagnosis;
    word all of them as possibilities. Tiers: lead, look, carrier (one copy in a recessive gene),
    check (low-quality call), weak (left out unless tier='weak' is asked for). Each row has the
    genotype quality, frequencies, inheritance, ClinVar status if any (VUS, conflicting) and
    reasons[] (caveats such as nmd_escape, lof_non_canonical_only, start_lost; mechanism evidence
    such as lof_mechanism_established from ClinGen dosage or lof_constrained_gene from gnomAD).
    An empty list is not a clean result: only small variants at callable positions are seen, and
    in-frame delins, other regulatory, copy-number and repeat variants are not assessed (`run.uorf.assessed`
    false: no 5' UTR allele either). `run.splice.assessed`
    false means splicing beyond the two canonical bases was not assessed at all. When true, only
    the donor and acceptor regions, introns up to 50 bases from an exon and coding exon bases were
    assessed (`run.splice.not_assessed_by_region` counts the rest): deep intronic and UTR splicing
    is never assessed. A low SpliceAI score is "no predicted effect", never "splicing is normal".
    `run.gene_set_coverage` gives the callable share of the disease genes. Not a clinical test.
    """,
    {"sample": SAMPLE_PROP,
     "tier": {"type": "string", "enum": CANDIDATE_TIERS,
              "description": "Only this tier (default: every tier except weak)."},
     "gene": {"type": "string", "minLength": 1, "maxLength": 40, "description": "Only this gene symbol."},
     "limit": _limit_prop(30, 100),
     "offset": OFFSET_PROP},
)
def rare_candidates(sample: str | None = None, tier: str | None = None, gene: str | None = None,
                    limit: int = 30, offset: int = 0) -> dict[str, Any]:  # fmt: skip
    from .candidates import TIER_MEANING as CANDIDATE_TIER_MEANING

    s = _sample(sample)
    with _lake() as con:
        meta = (_rows(con, "SELECT version, ingested_at, details FROM sources WHERE name = ?", [f"candidates_{s}"])
                if queries.has_table(con, "sources") else [])  # fmt: skip
        if not queries.has_table(con, "candidates") or not meta:
            return {"sample": s, "available": False,
                    "reason": f"Not run for {s}: `genomemo ingest csq-all`, then `genomemo candidates run {s}`."}  # fmt: skip
        counts = dict(con.execute("SELECT tier, count(*) FROM candidates WHERE sample = ? GROUP BY 1", [s]).fetchall())
        cond, params = ["sample = $sample"], {"sample": s}
        if tier:
            cond.append("tier = $tier")
            params["tier"] = tier
        else:
            cond.append("tier <> 'weak'")
        if gene:
            cond.append("upper(gene) = upper($gene)")
            params["gene"] = gene
        where = " AND ".join(cond)
        total = con.execute(f"SELECT count(*) FROM candidates WHERE {where}", params).fetchone()[0]
        rows = _rows(con, f"""
            SELECT * FROM candidates WHERE {where}
            ORDER BY list_position({CANDIDATE_TIERS}, tier), list_position(['lof', 'missense', 'splice', 'inframe', 'uorf'], kind), af_max,
                     gene, pos
            LIMIT {int(limit)} OFFSET {int(offset)}""", params)  # fmt: skip
    details = meta[0]["details"]
    details = json.loads(details) if isinstance(details, str) else (details or {})
    out: dict[str, Any] = {
        "sample": s,
        "run": {"version": meta[0]["version"], "ingested_at": meta[0]["ingested_at"],
                **{k: details.get(k) for k in ("excluded", "n_alleles_predicted_damaging",
                                               "n_lof_alleles_canonical", "gene_set_coverage", "rules")},
                "splice": details.get("splice") or {"assessed": False, "reason": "leads run before splice rows existed"},
                "inframe": details.get("inframe") or {"assessed": False,
                                                      "reason": "leads run before inframe rows existed"},
                "uorf": details.get("uorf") or {"assessed": False, "reason": "leads run before uorf rows existed"}},
        "counts_by_tier": {t: counts.get(t, 0) for t in CANDIDATE_TIERS},
        "tier_meaning": CANDIDATE_TIER_MEANING, "total": total,
        "rows": [_candidate_row(r) for r in rows],
        "notes": [
            ("Leads, not diagnoses: predicted effect only, no ACMG classification. Not a clinical test; anything "
             "that could change care needs a clinical geneticist and confirmation in a clinical lab."),
            ("Two hits in one recessive gene are compound heterozygous only if shown in trans (pattern "
             "two_hits_phase_unknown means phase is not known). One copy in a recessive gene is carrier status."),
            ("af_max is the highest of gnomAD, gnomAD East Asian and WBBC; never observed counts as 0, which is "
             "weak evidence on its own."),
        ],
    }  # fmt: skip
    page = _page_note(total, offset, len(rows), "Use offset to page, or filter by tier or gene.")
    if page:
        out["truncated"] = True
        out["notes"].append(page)
    return out


SV_LEAD_TIERS = ["lead", "look", "carrier", "weak"]  # = sv_leads.TIER_ORDER
SV_LEAD_KEYS = ["sv_id", "chrom", "start_pos", "end_pos", "svtype", "svlen", "zygosity", "copies_lost", "copy_number",
                "support", "gq", "tier", "pattern", "mechanism", "gene", "genes", "n_genes", "region", "effect", "frame",
                "exons_hit", "n_exons", "moi", "hi_score", "ts_score", "loeuf", "diseases", "reasons", "inside_deletion",
                "af_max", "freq_basis", "gnomad_match", "gnomad_af_max", "gnomad_af_eas", "kg_match", "kg_af_max",
                "kg_af_eas", "segdup_share", "ends_in_segdup", "not_assessed"]  # fmt: skip


@_tool(
    "structural_variant_leads",
    """
    Leads from the sequencing provider's structural-variant files for one sample: confident deletions,
    duplications and insertions of 300 bases or more that touch the coding sequence of a gene with an
    established disease (GenCC), or cover most of a ClinGen recurrent deletion/duplication region, and
    are not common in gnomAD-SV or the 1000 Genomes SV callset. One row per event; genes[] lists every
    disease gene it touches. Tiers: lead (both copies of a recessive gene lost, one copy of a gene where
    that is an established cause, a whole extra copy of a triplosensitive gene, most of a ClinGen
    region), look (weaker mechanism, a small variant in the same recessive gene with phase unknown, one
    caveat), carrier (one copy of a recessive gene), weak (left out unless tier='weak' is asked for).
    Every row is a lead from short reads, never a diagnosis: word it as a possibility and name the
    clinical confirmation (chromosomal microarray, MLPA, long reads). reasons[] carry caveats:
    not_in_population_sets (NOT evidence of rarity), common_site_nearby, low_gq, ends_in_segdup,
    in_frame, insertion_effect_uncertain, second_hit_inside_deletion. An empty list or available=false
    is not a negative: short reads find about half of the real deletions and fewer insertions;
    inversions, translocations and partial duplications are not read; CYP2A6, GSTM1, GSTT1, UGT2B17,
    CYP2D6, SMN1/SMN2, GBA1, HBA1/HBA2 are answered by their own read-based tables. Not a clinical test.
    """,
    {"sample": SAMPLE_PROP,
     "tier": {"type": "string", "enum": SV_LEAD_TIERS, "description": "Only this tier (default: every tier except weak)."},
     "gene": {"type": "string", "minLength": 1, "maxLength": 40, "description": "Only events touching this gene."},
     "limit": _limit_prop(20, 100),
     "offset": OFFSET_PROP},
)
def structural_variant_leads(sample: str | None = None, tier: str | None = None, gene: str | None = None,
                             limit: int = 20, offset: int = 0) -> dict[str, Any]:  # fmt: skip
    from .sv_leads import NOT_ASSESSED, TIER_MEANING

    s = _sample(sample)
    with _lake() as con:
        meta = (_rows(con, "SELECT version, ingested_at, details FROM sources WHERE name = ?", [f"sv_leads_{s}"])
                if queries.has_table(con, "sources") else [])  # fmt: skip
        if not queries.has_table(con, "sv_leads") or not meta:
            imported = queries.has_table(con, "sv") and con.execute(
                "SELECT count(*) > 0 FROM sv WHERE sample = ?", [s]).fetchone()[0]
            how = (f"`genomemo candidates sv {s}`" if imported else
                   f"register sv_vcf / cnv_vcf in data/samples.toml, `genomemo ingest sv {s}`, then "
                   f"`genomemo candidates sv {s}`")  # fmt: skip
            return {"sample": s, "available": False,
                    "reason": f"Not run for {s} ({how}). Not run is not 'no structural variant'."}  # fmt: skip
        counts = dict(con.execute("SELECT tier, count(*) FROM sv_leads WHERE sample = ? GROUP BY 1", [s]).fetchall())
        cond, params = ["sample = $sample"], {"sample": s}
        if tier:
            cond.append("tier = $tier")
            params["tier"] = tier
        else:
            cond.append("tier <> 'weak'")
        if gene:
            cond.append("list_contains(list_transform(genes, lambda x: upper(x)), upper($gene))")
            params["gene"] = gene
        where = " AND ".join(cond)
        total = con.execute(f"SELECT count(*) FROM sv_leads WHERE {where}", params).fetchone()[0]
        rows = _rows(con, f"""
            SELECT * FROM sv_leads WHERE {where}
            ORDER BY list_position({SV_LEAD_TIERS}, tier), svlen DESC NULLS LAST, sv_id
            LIMIT {int(limit)} OFFSET {int(offset)}""", params)  # fmt: skip
    details = meta[0]["details"]
    details = json.loads(details) if isinstance(details, str) else (details or {})
    out: dict[str, Any] = {
        "sample": s,
        "run": {"version": meta[0]["version"], "ingested_at": meta[0]["ingested_at"],
                **{k: details.get(k) for k in ("n_events", "excluded", "by_tier", "read_module_pointers", "rules")}},
        "counts_by_tier": {t: counts.get(t, 0) for t in SV_LEAD_TIERS},
        "tier_meaning": TIER_MEANING, "total": total,
        "rows": [_pick(r, SV_LEAD_KEYS, {"diseases": 200}) for r in rows],
        "not_assessed_meaning": NOT_ASSESSED,
        "notes": [
            ("Leads, not diagnoses: short-read calls read by rule, no ACMG classification. Not a clinical test; "
             "anything that could change care needs a clinical geneticist and confirmation in a clinical lab."),
            ("run.excluded counts every event of the sample at the first rule that set it aside, so 'none found' "
             "can be told from 'not run'. An empty result covers only what the rules read."),
            ("One deleted copy plus a small variant in the same recessive gene is phase unknown, never compound "
             "heterozygous. A small variant inside a deleted stretch that the VCF writes as homozygous is one copy "
             "(inside_deletion)."),
            ("af_max is the highest matched frequency of gnomAD-SV and 1000 Genomes (East Asian where an_eas >= "
             "2000). freq_basis unmatched means neither set has the event, which is not evidence of rarity."),
        ],
    }  # fmt: skip
    page = _page_note(total, offset, len(rows), "Use offset to page, or filter by tier or gene.")
    if page:
        out["truncated"] = True
        out["notes"].append(page)
    return out


ANCESTRY_NOTES = [
    ("Three separate answers with different certainty: (1) continental group, solid when the top share is above "
     "0.9; (2) nearest of five East Asian reference groups, fairly solid, but Han in Beijing and Southern Han "
     "overlap (see validation.nearest_pop_correct); (3) position on the Han north-south direction, measured "
     "reliably but only a tendency as a statement about family origin."),
    ("Never name a province or city: the data cannot support it. Say 'closest to the reference group X' or "
     "'towards the southern end', not 'you are from X'."),
    ("Only sites whose genotype is known were used (n_assessed of n_panel). status too_few_sites or no_callable "
     "means no estimate was made: report it as cannot tell, not as a result."),
    "Y-chromosome and mitochondrial haplogroups are a separate analysis: the haplogroups tool.",
]
GROUP_NOTES = [
    ("`groups` is a fourth, separate answer (`genomemo ancestry groups`): which of a wider set of reference groups "
     "the genome is most similar to, from gnomAD's HGDP + 1000 Genomes callset (78 groups, the same panel sites). "
     "It adds some of China's minority groups and neighbouring populations that the five groups above do not hold."),
    ("Report a cluster, never a single group: groups.cluster (with groups_in_cluster) is a set of reference groups "
     "that this method cannot tell apart, and only the cluster is supported. Single-group accuracy is 74% held out "
     "and is not reportable; the cluster is right for 96% of held-out reference people, 99% of those above the "
     "margin the module needs. Those shares are optimistic (the same people defined the clusters); "
     "groups.validation.known_answer is the test that shares nothing with the reference, so quote it first."),
    ("Wording: 'genetically most similar to the reference people of <cluster> in this dataset', fairly sure at most. "
     "Never 'you are <group>', never an ethnicity, a nationality, a share of ancestry or a place of origin. The "
     "group names are the dataset's sampling labels."),
    ("status unclear (two clusters too close), too_few_sites and no_callable all mean cannot tell. A group that is "
     "not among the reference groups cannot be recognised: such a genome lands on the nearest group with nothing to "
     "show it (people of 1000 Genomes KHV, a population the HGDP side lacks, split between three clusters and half "
     "came out unclear). A genome that is a mixture at continental level lands on whichever single group is "
     "nearest: a hint only."),
]


@_tool(
    "ancestry",
    """
    Genetic ancestry of one sample from about 260,000 common autosomal sites (`genomemo ancestry run`):
    shares of five continental groups (1000 Genomes), the nearest of five East Asian reference
    populations (CHB, CHS, CDX, JPT, KHV), and the position on the north-south direction along
    which Han Chinese differ, with marks for four regional Han groups (WBBC: north, central, south,
    lingnan). `populations`, `regions` and `limits` say who the reference groups are and what the
    result cannot show; `validation` gives how often the method is right on reference people. Use
    for questions such as "where in China are my ancestors from". Returns available=false when the
    reference has not been built or the sample not run. It cannot name a province. `groups` holds a
    separate, wider comparison (HGDP + 1000 Genomes, 78 reference groups) which can name a cluster of
    groups, not a single group; the notes say how to word it. The paternal and maternal lines are in
    the haplogroups tool.
    """,
    {"sample": SAMPLE_PROP},
)
def ancestry(sample: str | None = None) -> dict[str, Any]:
    from .ancestry.groups import summarise as groups_summarise
    from .ancestry.run import summarise

    s = _sample(sample)
    with _lake() as con:
        out = summarise(con, s)
        groups = groups_summarise(con, s)
        names = _group_names(con) if groups.get("available") else {}
    if not groups.get("available"):
        why = {"reference_missing": "The wider reference groups have not been built: `genomemo fetch hgdp_1kgp`, "
                                    "`genomemo ancestry build-groups`. This is not a result.",
               "not_run": f"Not run for {s}: `genomemo ancestry groups {s}`. This is not a result."}  # fmt: skip
        groups = {"available": False, "reason": why.get(groups.get("reason"), groups.get("reason"))}
    else:
        groups.pop("clusters", None)  # the full list of reference groups is long; `reference_groups` holds the names
        groups["reference_groups"] = names
    if not out["available"]:
        why = {"reference_missing": "The ancestry reference has not been built: `genomemo fetch 1000g`, `genomemo fetch wbbc`, "
                                    "`genomemo ancestry build`.",
               "not_run": f"Not run for {s}: `genomemo ancestry run {s}`."}  # fmt: skip
        return {"sample": s, "available": False, "reason": why.get(out.get("reason"), out.get("reason")),
                "groups": groups, "notes": GROUP_NOTES}  # fmt: skip
    out["groups"] = groups
    out["notes"] = [*out.get("notes", []), *ANCESTRY_NOTES, *GROUP_NOTES]
    return out


def _group_names(con) -> dict[str, list[str]]:
    """The wider reference groups by region, as cluster names: which groups the comparison can recognise."""
    from .ancestry.groups import GROUPS_TABLE

    out: dict[str, list[str]] = {}
    for region, cluster in con.execute(
        f'SELECT region, cluster FROM "{GROUPS_TABLE}" GROUP BY region, cluster ORDER BY region, cluster'
    ).fetchall():
        out.setdefault(region, []).append(cluster)
    return out


MITO_NOTES = [
    ("Every mitochondrial result is a share of reads (a cell holds many copies of its mtDNA): homoplasmic = 95% or "
     "more, heteroplasmic = 10% to 95%, low_level = below 10% (counted, never a finding: it cannot be told from an "
     "artefact here). Never word a chrM call as heterozygous, homozygous, carrier, dominant or recessive; mtDNA "
     "comes from the mother only."),
    ("A disease variant (kinds has 'disease'): tier act / look only for a homoplasmic or clean heteroplasmic call. "
     "A heteroplasmic share is the share in the tissue sequenced (blood or saliva); disease depends on the share in "
     "muscle, brain, eye or ear, which can differ widely, so it neither confirms nor excludes disease. tier check = "
     "low share or artefact flags: say it cannot be judged. Anything that could change care needs a clinical "
     "laboratory, often on another tissue."),
    ("Mixed positions without a disease record (status heteroplasmy) are information, not a health finding. "
     "status likely_artefact / uncertain carry the reason in flags. mixture_suspected = the sample looks like two "
     "people's DNA: every mitochondrial result is then a hint."),
    ("MT-RNR1 (aminoglycoside hearing loss): mt_rnr1_status called | low_confidence (mt_rnr1_doubt) | no_call "
     "(mt_rnr1_reason; unknown, never normal) | no_data | not_run. The drug advice is in pharmacogenomics_drugs. No "
     "real carrier of m.1555A>G or m.1494C>T was available to validate the call: fairly sure at most."),
    ("status no_data (no chrM in the data), no_callable, no_chrm_calls = cannot tell, never 'nothing found'. Not "
     "covered: large mtDNA deletions, copy number, shares below 10%, other tissues."),
]
MITO_SUMMARY_FIELDS = (
    "status", "reasons", "input", "callable_bp", "callable_gaps", "median_depth", "n_calls", "n_homoplasmic",
    "n_heteroplasmy", "n_uncertain", "n_likely_artefact", "n_low_level", "mixture_suspected", "mt_rnr1_status",
    "mt_rnr1_allele", "mt_rnr1_risk", "mt_rnr1_share", "mt_rnr1_doubt", "mt_rnr1_note", "mt_rnr1_reason",
    "mt_rnr1_carried", "mt_rnr1_unread", "n_disease_act", "n_disease_look", "n_disease_other", "floor",
    "pharmcat_version", "gnomad_version", "not_covered",
)  # fmt: skip
MITO_VARIANT_FIELDS = (
    "pos", "ref", "alt", "kinds", "share", "state", "status", "flags", "filter", "dp", "alt_reads", "in_callable",
    "read_checked", "mt_rnr1_allele", "gene", "rsid", "sig", "stars", "conditions", "tier", "reasons",
    "gnomad_af_hom", "gnomad_af_het", "gnomad_af_hom_eas",
)  # fmt: skip
MITO_MAX_VARIANTS = 50


@_tool(
    "mitochondrial_dna",
    """
    Mitochondrial DNA of one sample beyond the haplogroup: the MT-RNR1 call that PharmCAT uses for
    aminoglycoside antibiotics, ClinVar disease variants on chrM with the share of reads that
    carry them, and positions where two mitochondrial sequences are mixed (heteroplasmy), each
    with artefact flags. Use for 'do I carry a mitochondrial disease variant', 'm.1555A>G', 'm.3243A>G',
    heteroplasmy. Results are shares of reads, not genotypes; a share in blood is not a
    diagnosis. For the maternal haplogroup use haplogroups; for drug advice pharmacogenomics_drugs.
    """,
    {"sample": SAMPLE_PROP},
)
def mitochondrial_dna(sample: str | None = None) -> dict[str, Any]:
    from .mito import stored_row, stored_variants

    s = _sample(sample)
    with _lake() as con:
        row = stored_row(con, s)
        variants = stored_variants(con, s) if row is not None else []
    if row is None:
        return {"sample": s, "available": False,
                "reason": f"Not run for {s}: `genomemo mito run {s}`. This is not a result."}  # fmt: skip
    # disease rows first (act, look, then the rest), then MT-RNR1 alleles, then mixed positions by share
    order = {"act": 0, "look": 1, "info": 2, "review": 3, "check": 4}
    variants.sort(key=lambda v: (order.get(v.get("tier") or "", 5 if v.get("mt_rnr1_allele") else 6), -(v.get("share") or 0)))
    shown = [{k: _clip_list(v.get(k), 8) for k in MITO_VARIANT_FIELDS} for v in variants[:MITO_MAX_VARIANTS]]
    return {"sample": s, "available": True, "summary": {k: _clip_list(row.get(k), 12) for k in MITO_SUMMARY_FIELDS},
            "variants": shown, "n_variants": len(variants), "truncated": len(variants) > MITO_MAX_VARIANTS,
            "notes": MITO_NOTES}  # fmt: skip


CARRIER_STATUSES = ["carrier", "see_findings", "unclear", "none_found", "not_assessable"]  # = carrier.STATUSES
CARRIER_NOTES = [
    ("Carrier status (one P/LP copy in a recessive gene, or an X-linked one in a woman) usually does not affect the "
     "person; it matters for children when the partner carries a variant in the same gene (X-linked: each son of a "
     "carrier mother has a one-in-two chance). The partner can be tested. This is not a clinical carrier screen: a "
     "laboratory adds copy number, repeat sizing and validated coverage; anything that matters for a pregnancy needs "
     "that test."),
    ("none_found = nothing found in what could be assessed (see coverage and not_seen): it lowers the chance of being "
     "a carrier and does not remove it. Give no residual-risk number: the detection rates were not sourced. "
     "not_assessable is never a negative. see_findings is not a carrier result: word it from clinical_findings (or "
     "the read-based result), not from here. Leads (evidence role lead) are hints only."),
    ("paper_frequency is the paper's own column (Tables 1-4: the highest gnomAD population; Table 5: the population "
     "it names), not this person's chance and not an East Asian figure."),
    ("Exon-level copy number (exon_status, exons_read/exons_total, exon_events; `genomemo reads exons`, read depth, "
     "108 genes: not SMN1, HBA1, HBA2, GBA1, CYP21A2). pattern exon_deletion_seen: a deletion of whole exons from "
     "depth (level confident) or from an sv_leads deletion that removes a whole coding exon (source sv_leads): status "
     "unclear, a hint only; if real and one copy, that is how a carrier looks; reason may_affect_person = no copy "
     "left. exon_deletion_and_variant: a carrier result plus such a deletion, phase unknown. Weak events and every "
     "duplication are notes (a duplication cannot be placed). A deletion needs MLPA or qPCR in a clinical laboratory. "
     "exon_status called with no event = no copy change seen in the exons read (most changes of 2+ exons are found, "
     "a single exon seldom), never 'no deletion'; no_call and not_run are not a negative."),
    ("F8: the intron 22 and intron 1 inversions, the most common cause of severe haemophilia A, cannot be seen in "
     "short reads, so none_found for F8 is a hint only (reason main_cause_not_seen) and says nothing about them. "
     "RPGR: the repetitive middle of exon ORF15 (1,279 coding bases; the exon holds about two thirds of the gene's "
     "pathogenic variants) is never read as reference and counts as not callable; a P/LP call inside it is unclear "
     "(pattern misread_stretch_call). not_seen carries the sourced numbers; each needs its own clinical test."),
]
CARRIER_ROW_KEYS = ["gene", "paper_symbol", "inheritance", "conditions", "status", "pattern", "basis", "confidence",
                    "reasons", "module", "module_status", "coverage_level", "cds_callable_share", "cds_hard_to_map_share",
                    "plp2_sites", "plp2_sites_assessable", "plp_sites", "plp_sites_assessable", "not_seen", "evidence",
                    "n_leads", "exon_status", "exons_read", "exons_total", "exon_reasons", "exon_events"]  # fmt: skip


@_tool(
    "carrier_screening",
    """
    Carrier screening gene by gene for the ACMG Tier 3 list (Gregg et al. 2021, PMID 34285390: 97
    autosomal recessive and 16 X-linked genes). Use for 'am I a carrier', carrier screening, family
    planning, or one gene of that list. status per gene: carrier | see_findings (not a carrier result:
    both copies, two variants with unknown phase, a man's only X copy, or a dominant reading; word it
    from clinical_findings) | unclear | none_found (nothing found in what could be assessed; coverage
    and not_seen say what supports it and what was not seen) | not_assessable (never a negative).
    X-linked genes follow the registered sex. SMN1, HBA1/HBA2, GBA1, CYP21A2, FMR1, FXN and AFF2 take their
    status from the reads (tables smn, hba, gba1, cyp21a2, repeats). CYP21A2: only its copy number is fairly
    certain; a carrier pattern is unclear and a hint only (confirm by sequencing plus MLPA), "cannot tell"
    (about 1 person in 8) is not_assessable, none_found is never "not a carrier". Deletions and duplications of whole exons (the other
    108 genes, from read depth: exon_status, exon_events) are read as the notes say: a deletion makes
    the gene unclear, a duplication is a note. FMR1 is sensitive: its status is withheld unless
    gene='FMR1' is asked. Unless one gene is asked, none_found genes come as a compact list.
    """,
    {"sample": SAMPLE_PROP,
     "gene": {"type": "string", "minLength": 1, "maxLength": 40, "description": "Only this gene symbol (HGNC)."},
     "status": {"type": "string", "enum": CARRIER_STATUSES, "description": "Only genes with this status."}},
)
def carrier_screening(sample: str | None = None, gene: str | None = None, status: str | None = None) -> dict[str, Any]:
    from .carrier import STATUS_MEANING as CARRIER_STATUS_MEANING
    from .carrier import stored

    s = _sample(sample)
    with _lake() as con:
        got = stored(con, s)
    if got is None:
        return {"sample": s, "available": False,
                "reason": f"Not run for {s}: `genomemo carrier run {s}` (after the screen and the read steps). "
                          "This is not a result."}  # fmt: skip
    rows, run = got
    asked = gene.strip().upper() if gene else None

    def withheld(r: Mapping[str, Any]) -> bool:
        return bool(r.get("sensitive")) and asked != r["gene"].upper()

    counts = {st: sum(r["status"] == st and not r.get("sensitive") for r in rows) for st in CARRIER_STATUSES}
    out: dict[str, Any] = {
        "sample": s, "available": True,
        "run": {k: run.get(k) for k in ("version", "ingested_at", "sex", "inputs_present", "panel", "rules")},
        "counts_by_status": counts, "status_meaning": CARRIER_STATUS_MEANING, "notes": list(CARRIER_NOTES),
    }  # fmt: skip
    # A status filter never lists a withheld row: showing it only where its status matches would give the result away.
    picked = [r for r in rows if (not asked or r["gene"].upper() == asked)
              and (not status or (r["status"] == status and not withheld(r)))]  # fmt: skip
    if asked and not picked:
        out["rows"] = []
        out["notes"].append(f"{gene} is not on the list (or has another status); the list is ACMG Tier 3 only.")
        return out
    full, compact = [], {}
    for r in picked:
        if withheld(r):
            full.append({"gene": r["gene"], "status": "withheld_sensitive",
                         "note": "assessed from the reads; the result is sensitive and withheld unless the user asks "
                                 "about this gene (FMR1, fragile X) by name"})  # fmt: skip
        elif not asked and r["status"] == "none_found":
            share = r.get("cds_callable_share")
            compact[r["gene"]] = (f"{r.get('coverage_level')}; CDS callable {share:.0%}" if share is not None else
                                  str(r.get("coverage_level"))) + (
                f"; P/LP >=2 stars assessable {r.get('plp2_sites_assessable')}/{r.get('plp2_sites')}" if r.get("plp2_sites") else "") + (
                f"; exons read {r.get('exons_read')}/{r.get('exons_total')}, no copy change seen"
                if r.get("exon_status") in ("called", "low_confidence") and not r.get("exon_events") else
                f"; exon copy number {r.get('exon_status')}" if r.get("exon_status") not in (None, "not_read") else "")  # fmt: skip
        else:
            row = _pick(r, CARRIER_ROW_KEYS)
            row["evidence"] = [_pick(e, ["source", "ref", "gene", "role", "tier", "pattern", "zygosity"])
                               for e in (r.get("evidence") or [])][:12]
            full.append(row)
    out["rows"] = full
    if compact:
        out["none_found_compact"] = compact
    if any(r.get("sensitive") for r in rows) and not asked:
        out["notes"].append("FMR1 was assessed from the reads; its result is sensitive, left out of the counts and "
                            "withheld here: give it only if the user asks about FMR1 or fragile X by name.")
    return out


HAPLOGROUP_NOTES = [
    ("A haplogroup names one line of ancestors (maternal: mother's mother's mother...; paternal: father's father's "
     "father...) out of the thousands a person has. Never word it as ethnicity, a share of ancestry, a place of "
     "origin or a health fact, and do not say how common it is in a population: this data holds no such number."),
    ("status called = a tool's inference with no laboratory check: fairly sure at most. low_confidence = a hint; "
     "give the reasons. deeper_branch is a hint beside the call, never the call. no_call, no_data, sex_unknown and "
     "not_run = cannot tell, never 'no haplogroup'. not_applicable = the paternal line of a woman (it is on the Y "
     "chromosome of her father or brothers)."),
    ("Names depend on the tree and its version (`tree`): quote them together. Paternal names are YFull's marker "
     "form; long ISOGG-style names are not given."),
    ("Not covered: Y deletions, Y-STR matching. Heteroplasmy and mitochondrial disease variants are a separate "
     "result: tool mitochondrial_dna."),
]
HAPLOGROUP_FIELDS = (
    "line", "status", "reasons", "haplogroup", "marker_form", "clade", "path", "depth", "subclades_below",
    "defining_markers", "excluded_subclades", "quality", "second_haplogroup", "second_quality", "markers_total",
    "markers_known", "path_support", "path_conflicts", "unread_defining", "mixed_positions", "deeper_branch", "notes",
    "input", "tool", "tool_version", "tree",
)  # fmt: skip


@_tool(
    "haplogroups",
    keep("""
    The maternal line (mitochondrial DNA haplogroup; Haplogrep 3 on PhyloTree) and the paternal line
    (Y-chromosome haplogroup; Yleaf on the YFull tree) of one sample (`genomemo ancestry haplogroups`).
    One row per line: status, haplogroup, the path from the root of the tree, how many positions
    support it and what leaves it open. Use for questions about 母系, 父系, 单倍群, mtDNA or Y-DNA.
    Returns available=false when the sample was never run. A haplogroup is one line of ancestors:
    for shares of ancestry and reference populations use the ancestry tool.
    """),  # written for the model, the same in both languages: the Chinese words are what a user may type
    {"sample": SAMPLE_PROP},
)
def haplogroups(sample: str | None = None) -> dict[str, Any]:
    from .ancestry.haplogroups import read_rows

    s = _sample(sample)
    with _lake() as con:
        rows = read_rows(con, s)
    if rows is None:
        return {"sample": s, "available": False,
                "reason": f"Not run for {s}: `genomemo ancestry haplogroups {s}`. This is not a result."}  # fmt: skip
    lines = [{k: _clip_list(r.get(k), 12) if k != "path" else r.get(k) for k in HAPLOGROUP_FIELDS} for r in rows]
    return {"sample": s, "available": True, "lines": lines, "notes": HAPLOGROUP_NOTES}


PRS_NOTES = [
    ("A polygenic score here is a percentile among the reference people (see reference), adjusted for position on "
     "two principal components. It is a population tendency, not a prediction for one person: never say 'you will "
     "get X' or 'high risk' without the effect size and the population it was measured in."),
    ("Word every placed score as a hint. Quote result.percentile, then effect (HR or OR per standard deviation in "
     "the named cohort, with its PPM id; for a level such as LDL cholesterol an R2, the share of differences "
     "explained, with what effect.caveat_zh says it includes). Absolute risk only from `context` (lifetime risk by "
     "score fifth in the validation study); without it, say that no absolute risk is given."),
    ("status too_few_sites, reference_mismatch, sex_unknown or no_callable = cannot tell: never 'average' or "
     "'normal'. not_applicable = a score for the other sex."),
    ("Common variants only: rare high-impact variants (BRCA1/2, LDLR, Lynch genes) are in clinical_findings, and a "
     "low score does not rule them out. Height is a pipeline check, not a health item. Not a clinical test."),
    ("A score with `measurement` (blood pressure, body weight, blood lipids, bone density) is about something a check "
     "measures directly: the measured value is the answer, the score only an inherited tendency, and a low score is "
     "no reason to skip the measurement. Say so whenever such a score is quoted."),
]


@_tool(
    "polygenic_scores",
    """
    Published polygenic scores (PGS Catalog, `genomemo prs run`) for one sample, in groups:
    cardiometabolic (coronary artery disease, type 2 diabetes, stroke, atrial fibrillation, hypertension,
    obesity, LDL cholesterol), cancer (breast and cervical (women), prostate (men), colorectal, stomach,
    oesophageal, ovarian (women)), other (osteoporosis, asthma, gallstones), and height as a
    plausibility check. Per score: status, the percentile and adjusted
    z among the reference people (1000 Genomes East Asians without close relatives among them, adjusted
    for two principal components), coverage (share of the score's weight assessed), the published effect per standard
    deviation in the closest evaluated population with its PGS Catalog metric id, evidence grade,
    and validation of the method on the reference people. Use for "what is my genetic risk of
    diabetes / heart disease" style questions. Returns available=false when the reference has not
    been built or the sample not run. Scores are tendencies in a population, not predictions.
    """,
    {"sample": SAMPLE_PROP},
)
def polygenic_scores(sample: str | None = None) -> dict[str, Any]:
    from .prs.run import summarise

    s = _sample(sample)
    with _lake() as con:
        out = summarise(con, s)
    if not out["available"]:
        why = {"reference_missing": "The polygenic-score reference has not been built: `genomemo prs fetch`, `genomemo prs build`.",
               "not_run": f"Not run for {s}: `genomemo prs run {s}`."}  # fmt: skip
        return {"sample": s, "available": False, "reason": why.get(out.get("reason"), out.get("reason"))}
    for item in out["scores"]:
        item["licence"] = item["licence"]["verdict"]
        item["matching"] = {k: v for k, v in (item.get("matching") or {}).items() if v.get("n")}
        v = item.get("validation") or {}
        item["validation"] = {k: v.get(k) for k in ("exact_max_diff_sd", "loo_chi2_9df", "pop_mean_range_raw",
                                                    "pop_mean_range_adjusted", "pop_mean_range_chance", "pc_r2_full")}  # fmt: skip
        for k in ("development", "why", "citation", "harmonised"):
            item.pop(k, None)
    out["notes"] = PRS_NOTES
    return out


PGX_GENE_KEYS = ["gene", "status", "not_called_reason", "diplotype", "diplotypes", "phenotype", "activity_score",
                 "haplotype1", "haplotype1_function", "haplotype2", "haplotype2_function", "n_positions",
                 "n_missing", "missing_positions", "n_ref_callable", "n_carried", "n_not_callable",
                 "n_ref_weak", "weak_positions", "uncallable_haplotypes", "undocumented_positions", "phased", "effectively_phased",
                 "call_source", "call_from", "call_tool", "call_note", "call_doubt", "messages"]  # fmt: skip
PGX_NOTES = [
    ("status: called | incomplete (some defining positions missing; the call could change) | ambiguous | "
    "not_called. CYP2D6 and HLA-A/B cannot be called from a small-variant VCF. When call_from = 'reads' another "
    "tool (call_tool) called them from the CRAM: an inferred result, never plain fact, not a clinical test; "
    "call_doubt = true means a doubt is still open, so word it as a hint. Without it they stay not_called."),
    ("MT-RNR1 is never matched by PharmCAT from a VCF. call_from = 'mito' means genomemo read it from the chrM "
    "calls as shares of reads (tool mitochondrial_dna has the detail): fairly sure at most, a hint with call_doubt, "
    "not a clinical test. 'normal risk' means none of CPIC's increased-risk variants was seen at 10% of reads or "
    "more; CPIC says the absence of a variant does not mean no risk. not_called = unknown, never normal."),
    ("HLA phenotypes read '*15:02 positive / *57:01 negative': 'negative' exists only for a gene typed from the "
    "reads; a not_called HLA gene is unknown, never negative. Full HLA types: table hla_types; CYP2D6 detail "
    "(copy number, second tool): table cyp2d6."),
    ("Positions missing from the VCF are never assumed reference; reference is filled in only at callable sites. "
    "One case between: n_ref_weak counts defining positions given as reference on a hint (the caller's genotype "
    "quality is low there, the reads show no other allele; weak_positions names them). A call with n_ref_weak > 0 "
    "is a hint only, whatever its status: say so, and that it would change if one of them was read wrongly."),
    ("PharmCAT default phenotypes printed when no variant is seen (CFTR 'ivacaftor non-responsive', RYR1/CACNA1S "
    "'Uncertain Susceptibility') are not findings. Star-allele names follow current PharmVar definitions."),
]


def _pgx_unavailable(con: duckdb.DuckDBPyConnection, table: str, s: str) -> dict[str, Any] | None:
    if not queries.has_table(con, table) or not con.execute(
            f"SELECT count(*) FROM {table} WHERE sample = ?", [s]).fetchone()[0]:
        return {"sample": s, "available": False, "reason": f"Pharmacogenomics not run for {s}: `genomemo pgx run {s}`."}
    return None


@_tool(
    "pharmacogenomics_genes",
    """
    PharmCAT 3.4.0 gene calls for one sample: per pharmacogene the call status, diplotype,
    haplotype functions, phenotype (e.g. CYP2C19 Intermediate Metabolizer), activity score, and
    which defining positions were missing or not callable. Use for 'what is my CYP2C19 status'.
    status incomplete/ambiguous/not_called must be reported as such; not_called genes (CYP2D6 and
    HLA-A/B unless a read-based tool called them, call_from = 'reads'; MT-RNR1 unless the
    mitochondrial module read it, call_from = 'mito') say nothing about the person. Default phenotypes printed when no
    variant is seen (CFTR, RYR1, CACNA1S) are not findings. For drug advice use
    pharmacogenomics_drugs.
    """,
    {"sample": SAMPLE_PROP,
     "gene": {"type": "string", "minLength": 1, "maxLength": 20, "description": "Only this gene, e.g. CYP2C19."}},
)
def pharmacogenomics_genes(sample: str | None = None, gene: str | None = None) -> dict[str, Any]:
    s = _sample(sample)
    with _lake() as con:
        if (na := _pgx_unavailable(con, "pgx_genes", s)) is not None:
            return na
        cond, params = "sample = ?", [s]
        if gene:
            cond, params = cond + " AND upper(gene) = upper(?)", [s, gene]
        rows = _rows(con, f"SELECT * FROM pgx_genes WHERE {cond} ORDER BY gene", params)
    versions = {k: rows[0].get(k) for k in ("pharmcat_version", "definitions_version")} if rows else {}
    out = {"sample": s, **versions, "genes": [_pick(r, PGX_GENE_KEYS, {"messages": 400}) for r in rows],
           "notes": list(PGX_NOTES)}  # fmt: skip
    if gene and not rows:
        out["notes"].insert(0, f"{gene} is not among the genes PharmCAT reports.")
    return out


PGX_DRUG_COMPACT = ["drug", "source", "matched", "actionable", "genes", "uncalled_genes", "phenotype",
                    "classification", "notes"]  # fmt: skip
PGX_DRUG_FULL = PGX_DRUG_COMPACT + ["genotype", "activity_score", "population", "implication", "recommendation",
                                    "dosing_information", "alternate_drug", "other_guidance", "guideline", "url"]  # fmt: skip


@_tool(
    "pharmacogenomics_drugs",
    """
    Drug guidance from PharmCAT for one sample: one row per drug x source (CPIC, DPWG, FDA). Rows
    with matched=false are kept: they say why there is no recommendation (e.g. 'CYP2D6 not
    called'), which must not be read as 'no interaction'. With a drug or gene filter the rows
    carry the implication and recommendation text; without one they are compact (use a filter or
    actionable_only to read the advice). actionable is a reading aid (non-default phenotype plus a
    recommendation), not a clinical judgement. Prescribing decisions belong to a clinician, with
    the result confirmed by a clinical test.
    """,
    {"sample": SAMPLE_PROP,
     "drug": {"type": "string", "minLength": 2, "maxLength": 60, "description": "Drug name or part of it, e.g. clopidogrel."},
     "gene": {"type": "string", "minLength": 1, "maxLength": 20, "description": "Only drugs whose guidance involves this gene."},
     "source": {"type": "string", "enum": ["CPIC", "DPWG", "FDA"]},
     "actionable_only": {"type": "boolean", "default": False, "description": "Only rows flagged actionable."},
     "limit": _limit_prop(50, 200),
     "offset": OFFSET_PROP},
)
def pharmacogenomics_drugs(sample: str | None = None, drug: str | None = None, gene: str | None = None,
                           source: str | None = None, actionable_only: bool = False, limit: int = 50,
                           offset: int = 0) -> dict[str, Any]:  # fmt: skip
    s = _sample(sample)
    with _lake() as con:
        if (na := _pgx_unavailable(con, "pgx_drugs", s)) is not None:
            return na
        cond, params = ["sample = $sample"], {"sample": s}
        if drug:
            cond.append("contains(lower(drug), lower($drug))")
            params["drug"] = drug
        if gene:
            cond.append("list_contains(genes, $gene)")  # PharmCAT writes gene symbols in upper case
            params["gene"] = gene.upper()
        if source:
            cond.append("upper(source) = $source")
            params["source"] = source
        if actionable_only:
            cond.append("actionable")
        where = " AND ".join(cond)
        total = con.execute(f"SELECT count(*) FROM pgx_drugs WHERE {where}", params).fetchone()[0]
        rows = _rows(con, f"""SELECT * FROM pgx_drugs WHERE {where}
                              ORDER BY actionable DESC NULLS LAST, matched DESC NULLS LAST, drug, source
                              LIMIT {int(limit)} OFFSET {int(offset)}""", params)  # fmt: skip
    full = bool(drug or gene or actionable_only)
    keys = PGX_DRUG_FULL if full else PGX_DRUG_COMPACT
    out = {"sample": s, "detail": "full" if full else "compact", "total": total,
           "rows": [_pick(r, keys, {"implication": 600, "recommendation": 800, "notes": 300}) for r in rows],
           "notes": [("matched=false: no recommendation could be matched; `notes` / uncalled_genes say why. This is "
                     "not evidence of 'no interaction'."), "Not a clinical test: prescribing decisions need a clinician."]}  # fmt: skip
    page = _page_note(total, offset, len(rows), "Use offset to page, or filter by drug, gene or source.")
    if page:
        out["truncated"] = True
        out["notes"].append(page)
    return out


TRAIT_COMPACT = ["entry_id", "category", "title", "gene", "status", "result_label", "evidence", "confident", "sensitive"]
TRAIT_FULL = TRAIT_COMPACT + ["rsids", "genotype", "diplotype", "explanation", "effect_note", "population_note",
                              "caveat", "notes", "pmids", "sites"]  # fmt: skip


@_tool(
    "traits",
    """
    Readings of the curated trait panel (single sites and haplotype rules such as APOE, ALDH2,
    TAS2R38) for one sample. Without category or entry_id: a compact list of every entry and the
    categories. With either: full rows (genotype, explanation, effect size, population, caveat,
    evidence grade strong|moderate|limited, PMIDs).
    status read | phase_assumed (one diplotype fits; assumption in notes) | ambiguous |
    other_haplotype | unknown | other_allele | low_confidence; the last four carry no reading and
    must not be worded as a result. Rows with sensitive=true (e.g. APOE, RNF213) are included but
    flagged: do not bring them up unless the user asks about that topic. Behaviour and personality
    traits predict very little for one person.
    """,
    {"sample": SAMPLE_PROP,
     "category": {"type": "string", "minLength": 1, "maxLength": 60, "description": "Category id, e.g. alcohol_diet."},
     "entry_id": {"type": "string", "minLength": 1, "maxLength": 80, "description": "One panel entry id."}},
)
def traits(sample: str | None = None, category: str | None = None, entry_id: str | None = None) -> dict[str, Any]:
    s = _sample(sample)
    with _lake() as con:
        if not queries.has_table(con, "traits") or not con.execute(
                "SELECT count(*) FROM traits WHERE sample = ?", [s]).fetchone()[0]:
            return {"sample": s, "available": False, "reason": f"Trait panel not run for {s}: `genomemo traits run {s}`."}
        every = _rows(con, "SELECT * FROM traits WHERE sample = ? ORDER BY category, entry_id", [s])
    from .traits import localise_rows

    every = localise_rows(every)  # the text of the reader's language in the usual columns, no `_en` ones
    by_category: dict[str, dict[str, Any]] = {}
    for r in every:
        c = by_category.setdefault(r["category"], {"category": r["category"], "title": r.get("category_title"),
                                                   "entries": 0, "sensitive_entries": 0})  # fmt: skip
        c["entries"] += 1
        c["sensitive_entries"] += bool(r.get("sensitive"))
    categories = list(by_category.values())
    rows = [r for r in every
            if (not category or r["category"] == category) and (not entry_id or r["entry_id"] == entry_id)]  # fmt: skip
    full = bool(category or entry_id)
    out: dict[str, Any] = {
        "sample": s, "detail": "full" if full else "compact",
        "panel_version": rows[0].get("panel_version") if rows else None,
        "categories": categories,
        "rows": [_pick(r, TRAIT_FULL if full else TRAIT_COMPACT, {"sites": 1500}) for r in rows],
        "notes": ["sensitive=true rows are flagged: mention them only if the user asks about that topic.",
                  "Only status read / phase_assumed carry a reading; phase_assumed must be worded as an inference."],
    }  # fmt: skip
    if full and not rows:
        out["notes"].insert(0, "No entry matches; see `categories` for valid category ids.")
    return out


@_tool(
    "plain_language_report",
    """
    The project's plain-language summary report for one sample, built from the lake (an overview
    of findings, pharmacogenomics and traits written for a non-specialist). Use when the user asks
    for an overall summary. Returns available=false when the report module is not installed. Keep
    its wording rules when quoting it: unknown is never a negative, and nothing in it is a
    clinical test.
    """,
    {"sample": SAMPLE_PROP},
)
def plain_language_report(sample: str | None = None) -> dict[str, Any]:
    s = _sample(sample)
    module_name = f"{__package__}.report"
    try:
        module = importlib.import_module(module_name)
    except ModuleNotFoundError as e:
        if e.name != module_name:
            raise
        return {"sample": s, "available": False, "reason": "The report module (genomemo.report) is not available."}
    build = getattr(module, "build_report", None)
    if build is None:
        return {"sample": s, "available": False, "reason": "genomemo.report has no build_report()."}
    with _lake() as con:
        report = build(con, s)
    return {"sample": s, "available": True, "report": report}


# ---------------------------------------------------------------------------------------------
# Notebook (read-only)

SLUG = r"^[A-Za-z0-9][A-Za-z0-9._-]{0,150}$"


def _notebook_entry(path: Any) -> dict[str, Any]:
    text = path.read_text(encoding="utf-8")
    front: dict[str, Any] = {}
    body = text
    if text.startswith("---"):
        parts = text.split("---", 2)
        if len(parts) == 3:
            try:
                loaded = yaml.safe_load(parts[1])
            except yaml.YAMLError:
                loaded = None
            front = loaded if isinstance(loaded, dict) else {}
            body = parts[2].lstrip("\n")
    return {"slug": path.stem, **jsonable(front), "body": body}


@_tool(
    "notebook_list",
    """
    List the saved notebook entries: questions already answered for this genome, newest first,
    with their front matter (title, date, question, samples, genes, variants, confidence). Check
    here before answering a question that may already have been worked through; read one with
    notebook_read.
    """,
)
def notebook_list() -> dict[str, Any]:
    nb = config.NOTEBOOK
    paths = sorted(nb.glob("*.md"), reverse=True) if nb.exists() else []
    entries = []
    for p in paths[:200]:
        e = _notebook_entry(p)
        e.pop("body")
        entries.append(_clip_all(e, 300))
    out = {"entries": entries, "total": len(paths)}
    if len(paths) > 200:
        out.update(truncated=True, notes=[f"Showing the newest 200 of {len(paths)} entries."])
    return out


@_tool(
    "notebook_read",
    """
    Read one notebook entry (Markdown with front matter) by slug from notebook_list. Long entries
    come in pages: pass the returned next_offset as offset to continue. Read-only.
    """,
    {"slug": {"type": "string", "pattern": SLUG, "description": "Entry slug (file name without .md)."},
     "offset": {"type": "integer", "minimum": 0, "maximum": 10_000_000, "default": 0,
                "description": "Character offset into the body."},
     "max_chars": {"type": "integer", "minimum": 500, "maximum": 20_000, "default": 12_000,
                   "description": "Characters of body to return."}},
    ("slug",),
)
def notebook_read(slug: str, offset: int = 0, max_chars: int = 12_000) -> dict[str, Any]:
    nb = config.NOTEBOOK.resolve()
    path = (nb / f"{slug}.md").resolve()
    if path.parent != nb or not path.is_file():
        known = sorted(p.stem for p in nb.glob("*.md"))[-50:] if nb.exists() else []
        raise ToolError(f"No notebook entry {slug!r}.", recent_slugs=known)
    entry = _notebook_entry(path)
    body = entry.pop("body")
    part = body[offset: offset + max_chars]
    out = {**_clip_all(entry, 500), "body": part, "offset": offset, "body_chars": len(body)}
    if offset + max_chars < len(body):
        out.update(truncated=True, next_offset=offset + max_chars,
                   notes=[f"Body continues: call again with offset={offset + max_chars}."])
    return out


# ---------------------------------------------------------------------------------------------
# Read-only SQL


def sql_connection() -> duckdb.DuckDBPyConnection:
    """A DuckDB connection for model-written SELECTs, confined to the lake.

    Lake views and macros are registered as usual. Then, on DuckDB's own settings:
    external access is switched off except for the lake directory (DuckDB checks every file,
    glob and URL against `allowed_directories`, after resolving symlinks and '..'), extensions
    can be neither installed nor (auto)loaded, Python replacement scans are off, and the
    configuration is locked so a query cannot undo any of it. Spilling to data/tmp still works.

    DuckDB would still allow COPY TO / EXPORT into the lake directory itself: the one-SELECT
    rule in `run_sql` is what keeps the lake read-only.
    """
    con = duckdb.connect(config={
        "autoload_known_extensions": False,
        "autoinstall_known_extensions": False,
        "allow_community_extensions": False,
        "allow_unsigned_extensions": False,
        "python_enable_replacements": False,
    })  # fmt: skip
    try:
        db._configure(con)  # memory limit, threads, spill directory, no progress bar on stdout
        con.execute(f"SET max_temp_directory_size = {_sql_quote(SQL_MAX_TEMP)}")
        db.register(con)
        # allowed_directories must be set before external access is turned off.
        con.execute(f"SET allowed_directories = [{_sql_quote(str(db.LAKE))}]")
        con.execute("SET enable_external_access = false")
        con.execute("SET lock_configuration = true")
    except Exception:
        con.close()
        raise
    return con


def _first_line(e: Exception) -> str:
    return clip(str(e).strip().splitlines()[0] if str(e).strip() else type(e).__name__, 400)


def _cell(value: Any) -> tuple[Any, bool]:
    v = jsonable(value)
    if isinstance(v, str) and len(v) > SQL_CELL_CHARS:
        return clip(v, SQL_CELL_CHARS), True
    if isinstance(v, (list, dict)):
        text = to_json(v)
        if len(text) > SQL_CELL_CHARS:
            return clip(text, SQL_CELL_CHARS), True
    return v, False


ABSENCE_NOTE = ("Zero rows from a query on `calls` is NOT evidence that the sample lacks a variant: `calls` "
                "holds only alleles the sample carries, and a site may be uncallable. Use genotype_rsid or "
                "genotype_site, which tell hom_ref (callable) from unknown. A zero-row join can also mean an "
                "allele normalisation or naming mismatch.")  # fmt: skip
CALLS_NOTE = ("`calls` lists only carried alleles: counts and missing rows say nothing about uncallable sites. "
              "For the genotype at a specific variant use genotype_rsid / genotype_site.")  # fmt: skip


@_tool(
    "run_sql",
    """
    Run one read-only DuckDB SELECT over the lake views (see list_tables, describe_table). Use it
    for what the other tools do not cover: counts, joins, custom filters, provenance (`sources`).
    Rules: exactly one SELECT statement (WITH, FROM-first, DESCRIBE, SUMMARIZE are fine; PIVOT,
    SET, PRAGMA, COPY, ATTACH, INSTALL/LOAD, CREATE and every write are rejected); only files under
    the lake directory can be read; at most max_rows rows (default 100, max 1000) and about 30k
    characters come back; 30 s time limit.
    Absence is not a result: `calls` holds only alleles a sample carries. An empty result (or a
    zero count) from `calls` NEVER means 'not carried' or 'reference': the site may be uncallable.
    For the genotype at a specific variant use genotype_rsid or genotype_site.
    Conventions: GRCh38; chrom 'chr1'..'chr22','chrX','chrY','chrM'; 1-based positions; closed
    intervals [start_pos, end_pos]; join variants on (chrom, pos, ref, alt); per-sample tables have
    a `sample` column. Macros: is_callable(sample, chrom, pos), chrom_rank(chrom). DuckDB 2
    lambdas are written `lambda x: upper(x)` (the `x -> ...` form is rejected).
    """,
    {"query": {"type": "string", "minLength": 1, "maxLength": 20_000, "description": "One DuckDB SELECT statement."},
     "max_rows": _limit_prop(SQL_DEFAULT_ROWS, SQL_MAX_ROWS)},
    ("query",),
)
def run_sql(query: str, max_rows: int = SQL_DEFAULT_ROWS) -> dict[str, Any]:
    con = sql_connection()
    try:
        try:
            statements = con.extract_statements(query)
        except duckdb.Error as e:
            raise ToolError(f"The query does not parse: {_first_line(e)}") from e
        if len(statements) != 1:
            raise ToolError(f"Send exactly one statement per call (found {len(statements)}).")
        statement = statements[0]
        if statement.type != duckdb.StatementType.SELECT:
            kind = statement.type.name
            hint = " PIVOT expands to several statements: write it with conditional aggregation." if kind == "MULTI" else ""
            raise ToolError(f"Only SELECT queries are allowed; this is {kind}.{hint}")
        budget = MAX_RESULT_CHARS - 4_000
        timer = threading.Timer(SQL_TIMEOUT_S, con.interrupt)
        timer.daemon = True
        started = time.monotonic()
        timer.start()
        try:
            cur = con.execute(statement)  # the parsed statement itself: what was checked is what runs
            columns = [d[0] for d in cur.description]
            types = [str(d[1]) for d in cur.description]
            rows: list[list[Any]] = []
            size, cells_cut, cut_reason = 0, False, None
            while cut_reason is None:
                chunk = cur.fetchmany(min(256, max_rows + 1 - len(rows)))
                if not chunk:
                    break
                for raw in chunk:
                    if len(rows) == max_rows:
                        cut_reason = "rows"
                        break
                    row = []
                    for v in raw:
                        cell, was_cut = _cell(v)
                        cells_cut |= was_cut
                        row.append(cell)
                    size += len(to_json(row))
                    if size > budget:
                        cut_reason = "size"
                        break
                    rows.append(row)
        except duckdb.InterruptException as e:
            raise ToolError(f"Query stopped at the {SQL_TIMEOUT_S:.0f} s time limit. Filter by sample, chrom "
                            "and position, aggregate, or add LIMIT.") from e  # fmt: skip
        except duckdb.PermissionException as e:
            raise ToolError(f"Blocked: run_sql may read only the lake (views, or files under data/lake). "
                            f"{_first_line(e)}") from e  # fmt: skip
        except duckdb.Error as e:
            raise ToolError(f"{type(e).__name__}: {_first_line(e)}") from e
        finally:
            timer.cancel()
        elapsed = time.monotonic() - started
    finally:
        con.close()
    out: dict[str, Any] = {"columns": columns, "types": types, "rows": rows, "row_count": len(rows),
                           "elapsed_s": round(elapsed, 3)}  # fmt: skip
    notes: list[str] = []
    if cut_reason:
        out["truncated"] = True
        notes.append(f"Only the first {len(rows)} rows are shown "
                     + ("(max_rows reached). " if cut_reason == "rows" else "(size limit reached). ")
                     + f"Aggregate, select fewer columns, page with LIMIT/OFFSET, or raise max_rows (at most {SQL_MAX_ROWS}).")
    if cells_cut:
        notes.append(f"Long cell values were cut to {SQL_CELL_CHARS} characters; select substr(...) to read more.")
    if re.search(r"\bcalls\b", query, re.IGNORECASE):
        notes.append(ABSENCE_NOTE if not rows else CALLS_NOTE)
        if not rows:
            out["absence_warning"] = True
    if notes:
        out["notes"] = notes
    return out


# ---------------------------------------------------------------------------------------------
# Instructions for any client's model

INSTRUCTIONS = """\
genomemo: read-only access to one person's whole-genome data (GRCh38 small variants from a VCF, \
plus annotations), on this computer.

Privacy. The tools read only the local lake (data/lake) and notebook (data/notebook). The one \
outbound request is the rsID lookup in genotype_rsid, which sends the rsID alone to the public \
Ensembl REST API (offline=true or GENOMEMO_OFFLINE=1 turns it off). Everything a tool returns, genotypes \
included, goes to this chat application and its model provider. Fetch what the question needs, not \
whole tables.

This is not a clinical test. Anything that could change medical care: give the evidence level and \
advise confirmation in a clinical lab before acting.

Absence is not a result. A VCF lists only differences from the reference. Read a genotype only with \
genotype_rsid or genotype_site. status het/hom/hemi/het_alt = direct call; hom_ref = no record at a \
callable site (reference on both copies); other_allele = a different variant at the site; unknown = \
cannot tell. Never word unknown as "not carried", "normal" or "negative", and never conclude "not \
carried" from an empty run_sql result on `calls`. confident=false (FILTER not PASS, GQ < 20, DP < 10, \
outside callable regions) means low confidence: say so.

Writing the answer:
- Meaning first, in one or two plain sentences, then how sure. Numbers, methods, caveats after.
- State as plain fact ("you carry ...", "you do not carry ...") only a direct-call or \
callable-reference genotype with strong evidence (ClinVar >= 2 stars without conflict, or panel \
grade strong). Word everything else as a tendency or a possibility.
- Several findings: group them as solid, fairly solid, hints only.
- Risk is about populations: give the effect size, the population it was measured in and the \
baseline ("about 1 in N"), not "high risk". Prefer East Asian frequencies (gnomAD af_eas with \
an_eas >= 2000, WBBC af_wbbc) when present.
- A negative covers only what was checked: say what was checked and what could not be.
- Behaviour, cognition, personality: genotypes predict very little for one person; give what the \
evidence supports, not a personal prediction.
- A heterozygous P/LP variant in a recessive gene is carrier status. Two hets in one gene are \
compound heterozygous only if shown to be in trans.

Blind spots of a short-read VCF: copy number and structural variants (CYP2D6, SMN1; partly read by \
structural_variant_leads), HLA types, \
repeat expansions, mitochondrial heteroplasmy, genes with close pseudogenes (GBA1, PMS2, CYP21A2, \
CYP2D6). Say they cannot be assessed; never report a negative. Exception: CYP2D6 and \
HLA-A/B may have been called from the reads by another tool (pharmacogenomics_genes, call_from = \
'reads'), and SMN1 copy number, alpha-thalassaemia deletions, GBA1 and the whole-gene deletions of \
CYP2A6, GSTM1, GSTT1, UGT2B17 may be in tables smn, hba, gba1 and gene_copies, repeat sizes in repeats \
(sensitive rows only if asked). Word such a result as \
inferred, name the method, say it is not a clinical test; an HLA allele is "not found" only when the \
gene was typed, two SMN1 copies do not rule out a carrier, αα/αα covers only the assessed deletions, \
gba1 none_found only the listed variants, and a deleted gene in gene_copies is common, not a disease.

Mitochondrial DNA (tool mitochondrial_dna): a chrM result is a share of reads, never one or two copies. A \
variant in part of the copies is not a diagnosis: the share in blood neither confirms nor excludes \
disease. Below 10% is not assessed; no_data and not_run mean cannot tell.

Haplogroups (tool haplogroups): each is one line of ancestors out of thousands. Never word one as \
ethnicity, a share of ancestry, a place of origin or a health fact; deeper_branch is a hint; no_call, \
no_data and not_run mean cannot tell.

Strand: ref/alt are GRCh38 plus strand; papers and SNPedia often quote the minus strand. Match \
through the rsID, never by letters.

Results are capped; a result marked truncated says in its notes how to get the rest. Start with \
list_samples."""


def instructions() -> str:
    text = INSTRUCTIONS
    if default_sample():
        text += f"\n\nDefault sample: {default_sample()} (used when a tool call names none)."
    return text
