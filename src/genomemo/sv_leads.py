"""Structural-variant leads: which of the provider's deletions, duplications and insertions are worth a look.

Output: lake table `sv_leads` (per sample), one row per event. Run after `genomemo ingest sv` (it reads `sv`, `sv_genes`,
`sv_regions`) and after `genomemo candidates run` and `genomemo screen` (a small variant in the same recessive gene
is read from `candidates` and `findings`). Command: `genomemo candidates sv <id>`.

Stage 2 of the structural-variant work (stage 1, the import, is `ingest/sv.py`; quote its numbers from there). Every
row is a lead, never a finding and never an ACMG classification: the report and the pages word all of them 仅是线索,
and none is shown without the advice to confirm in a clinical laboratory (chromosomal microarray, MLPA, long reads).

Rules (`Rules`; the defaults are the module's, the validation changes them to measure). Each representative event
(`sv.is_representative`) lands in exactly one exclusion of `EXCLUSIONS` or becomes one row, and the run summary counts
every step (`sources` row `sv_leads_<sample>`, `details.excluded`), so "nothing found" can be told from "not run".

  step / reading            rule                                                          level / tier
  breakend_or_inversion     BND, INV and translocations                                   never read
  not_confident             stage 1's `confident` (filters passed; DEL/DUP >= 10 kb       never read
                            need both callers)
  ig_tr_locus               immunoglobulin and T-cell receptor loci (somatic in           never read
                            cell lines)
  unknown_length            an insertion whose inserted length is not given               never read
  under_300                 MIN_SIZE 300 bases (stage 1: precision of 50-299 bp           never read
                            deletions 82.7%, 21% of heterozygous ones called homozygous)
  no_coding_hit             no `sv_genes` row with hit whole_gene or coding, and no       never read
                            ClinGen region read below
  common                    highest matched frequency above 5% (RARE_RECESSIVE_SV)        never read
  read_module_gene          only genes a read module answers (READ_MODULES: CYP2A6,       pointer to the module
                            GSTM1, GSTT1, UGT2B17, CYP2D6, SMN1, SMN2, GBA1, HBA1, HBA2)
  no_disease_gene           no gene with an inheritance mode in `gene_moi`                never read
  biallelic                 both copies deleted, recessive gene                           3 lead
  hemizygous                the only copy (a man's chrX outside the PARs, chrY),          3 lead
                            X-linked or recessive gene
  dominant                  one copy deleted, dominant gene: `candidates.lof_mechanism`   3 / 2 / 1
                            (ClinGen HI 3 -> 3; HI 2 or LOEUF < 0.45 -> 2; else 1),
                            the rule the small-variant leads use
  dominant_or_carrier       a gene with both modes: the dominant reading capped at 2;     2 look, or carrier
                            with no supported mechanism, or above 1e-4, read as carrier
  two_hits_phase_unknown    one copy deleted of a recessive gene that also holds a        2 look
                            `candidates` allele (frequency <= 1%) or a P/LP `findings`
                            allele: phase unknown, never compound heterozygous
  carrier                   one copy deleted of a recessive gene                          carrier (weak with any
                                                                                          demotion)
  x_linked_het              one copy of an X-linked gene in a woman                       2 look
  semidominant              one copy, semidominant gene only                              2 look
  triplosensitive           the whole gene duplicated, ClinGen TS 3 (TS 2: level 2);      3 / 2
                            part of a gene duplicated is never read (partial_duplication:
                            short reads cannot say where the extra copy sits)
  region_deletion /         a DEL (DUP) over >= 70% of a ClinGen region with HI (TS) 2    3 / 2
  region_duplication        or 3; at a matched frequency between 1e-4 and 1% at most 2
                            (region_seen_in_population: the susceptibility regions of
                            reduced penetrance); above 1% not read

  Frequency (`frequency`): the highest of each matched set's overall frequency (gnomAD-SV v4.1 and the 1000 Genomes
  callset; the highest over all matching sites) and its East Asian frequency where an_eas >= 2,000 (screen.MIN_AN_EAS).
  Lines: 1e-4 for every one-copy dominant, X-linked, semidominant and duplication reading (candidates.RARE_DOMINANT),
  5% for the recessive readings, the screen's line for recessive patterns. Above a reading's line that reading is
  dropped (`too_common_for_dominant_reading` moves a two-mode gene to the carrier reading).
  An event matched in neither set is not taken as rare (a person has about 3,200 confident events matched in neither):
  reason `not_in_population_sets`, and a breakpoint-only one loses a level (Validation 7).
  Effect on a gene (`effect`): whole_gene, frameshift, most_of_coding (half or more of the coding bases) and
  cds_start_removed count in full; in_frame, cds_end_removed (the stop removed, the start kept), frame_unknown (a
  breakpoint inside an exon) and a frameshift confined to the last exon lose a level. An insertion in coding sequence
  always loses a level (`insertion_effect_uncertain`: a mobile-element or repeat insertion in an exon can break a gene,
  but the evidence is weaker than for a deletion), an in-frame one two, and a homozygous one a further level
  (`insertion_zygosity_uncertain`, Validation 7).
  Event demotions (`event_demotions`, one level each): `not_in_population_sets` (breakpoint-only), `common_site_nearby`
  (an unmatched event with a population site of its kind at 1% or more, lengths within a factor of two, within 250
  bases: likely that polymorphism written with other ends), `low_gq` (breakpoint-only, GQ < 50), `ends_in_segdup`
  (breakpoint-only, both ends in segmental duplications). Gene level: `population_homozygotes` (a biallelic reading
  of a site with homozygotes in a population set), `pseudogene_or_cnv_gene` (PMS2, CYP21A2 and the other genes of
  candidates.BLIND_SPOT_GENES that no module reads). Tier: level 3 lead, 2 look, 1 weak, after demotions; the
  carrier reading is carrier, or weak with any demotion.
  One row per event: the gene with the strongest reading leads (`gene`, `pattern`, `tier`), every disease gene is in
  `genes` and `gene_calls` with its own reading, other coding genes in `other_genes`, the genes a module answers as
  `read_module_gene:<gene>-><module>` reasons. A small variant of `candidates` or `findings` written homozygous inside
  a one-copy deletion is really one copy (the other is deleted): reason `small_variant_inside_deletion`, column
  `inside_deletion`. `genotype_sites` still reads it as homozygous; that change is not part of this module.
  `not_assessed[]`: position_of_extra_copy, reading_frame, splicing, small_variants_on_other_copy, mosaicism.

Validation (scripts and per-event tables in data/results/sv_leads_validation/; DRAGEN 4.2.7 files of public 1000
Genomes cell-line DNA, people not selected for disease). "Truth" marks a number that rests on stage 1's truth tables
(HGSVC3 assemblies of 63 people, the trio, the read modules); "rules" marks one that only says what these rules do.
  1. Yield (rules; tables/cohort_people.tsv, cohort_summary.tsv, classes.tsv). The 91 people of stage 1, each one's
     own allele removed from the 1000 Genomes frequency (they are in that callset; a new person is not;
     scripts/svl.py). Representative events per person median 15,934 (14,847-19,976); reaching the gene step 6
     (1-19); rows 0 (0-2), 51 rows in 41 people. lead: nobody. look: 1 row (a deletion over DLG2, LOEUF 0.44, both
     callers, unmatched). carrier: 15 rows in 14 people, one each in ADAMTS10, ALDH18A1, ALG1, CHRND, DNAAF1, DSG4,
     KHK, KPNA7, KY, MASP2, PRKN, PTPN13, RNF213, TCN1, USH2A. weak: 35 rows in 30 people (PLIN4 21 rows in 19 people,
     RP1L1 4, MFF 2, ANO5, COL25A1, DHTKD1, DYNC2H1, MATR3, MLIP, TBXAS1, TRIOBP 1 each). Exclusions summed over the
     91: breakend_or_inversion 103,451; not_confident 234,406; ig_tr_locus 282; under_300 677,941; unknown_length
     177,284; no_coding_hit 303,872; common 1,212; read_module_gene 1; no_disease_gene 443; partial_duplication 43;
     duplication_not_triplosensitive 7; too_common_for_reading 5. The 63 people of the alpha-globin control set (5 of
     them among the 91): no lead, no look, carrier 11 rows in 10 people, weak 18 in 14. Every alternative tried
     leaves nobody with a lead (unmatched read as rare, demoted always, capped at look; no common-site, GQ or segdup
     demotion; no demotion at all; a 1% recessive line; read modules not excluded; frequencies as stored; gnomAD
     also with the person removed): the base filters set the yield, and the demotions move at most one row here.
     No event of these people reached the duplication, insertion or region readings: those have synthetic tests only.
     The same holds for the second hit (two_hits_phase_unknown, small_variant_inside_deletion): the validation
     people have no small-variant tables, so no deletion could meet a small variant. The one public genome that has
     both tables has no carrier row.
  2. Truth of the rows (truth; tables/truth_by_tier.tsv, per event in cohort_events.tsv). Rows in the 63 HGSVC3
     people that the assemblies assess: carrier 11 of 11 real, look 1 of 1, weak 9 of 21 (PLIN4 1 of 13), all 21
     of 33 (63.6%). Trio: the child has 2 rows, both weak; 1 is in a parent, 1 in neither.
  3. Positive control (truth from `reads hba` and stage 1; tables/alpha_events.tsv, controls_summary.tsv). The 23
     carriers of a two-gene alpha-globin deletion (--SEA or --; both callers see 23 of 23): with the read-module
     exclusion switched off (validation only), 23 of 23 are one row each at tier carrier, HBA1 and HBA2 on the same
     row; with the default rules all 23 are read_module_gene and point to `hba`; with a 1% recessive line all 23
     would be dropped as common (East Asian frequency 1.4-1.9%), which is why the line is 5%. 40 people whose reads
     show four genes: no HBA row. No other public positive control was found in these data: none of these people
     is known to carry a pathogenic dominant SV, a whole-gene duplication of a triplosensitive gene or a ClinGen
     recurrent-region event (item 7: no confident event covers a scored region outside the lambda locus). The
     dominant, duplication and region paths are therefore unvalidated on a true positive: a lead from them is what
     the rules say, never checked against a real carrier.
  4. Negative controls (rules; controls_summary.tsv, controls_events.tsv). GHR exon-3 deletion (common, benign, in a
     disease gene): none of the 55 events is a row, 21 set aside as common and 34 as not confident (alpha set: 8 and
     20). KANSL1 (17q21.31 H2 duplication): 8 common, 40 not confident, none raised. PLIN4 coding VNTR: 21 rows in 19 people, all weak (no
     established mechanism, unmatched, a common site nearby at 2.16%). CBX3 (no disease mode): never a row.
  5. End to end on the public stand-in genome with SV files: the command, the API endpoint, the report block and the
     leads page (web/scripts/screenshots.mjs, light, dark and 720 px, no console error, no outbound request).
  6. Cost: one person 0.2 s for the rules, 0.4 s and 190 MB for the whole command. Validation: cohort (12 rule
     variants x 91 people) 30 s and 1.3 GB; alpha set 12 s and 0.33 GB; truth and controls 25 s and 0.73 GB.
  7. The demotions (truth; tables/rule_measurements.tsv, near_common_precision.tsv, region_cover.tsv). Precision of
     confident events against the assemblies, assessed, not near a tandem repeat:
     - unmatched: breakpoint-only DEL 300 bp-10 kb 71.6% (1,124 of 1,570) against 99.1% matched; both callers
       98.9% (173 of 175) under 10 kb and 90% (18 of 20) above, so a both-caller event keeps its level; breakpoint-
       only INS 91.4% against 97.8%.
     - common_site_nearby, unmatched DEL from 300 bp, breakpoint-only: 43.0% near such a site (409) against 67.0%
       (4,421). Insertions are not separated (92.9% against 89.5%): there the rule says "probably that common
       insertion", a frequency argument the assemblies cannot test.
     - low_gq, breakpoint-only DEL 300 bp-10 kb: GQ 20-49 87.6-88.3%, GQ 50 or more 95.5-96.9%; both callers 98-99%
       whatever the GQ.
     - ends_in_segdup, breakpoint-only DEL from 300 bp: both ends in segmental duplications 85.6% (6,311 of 7,371),
       neither 96.2%; both callers 95.7% (730 of 763), no demotion.
     - zygosity: of heterozygous truth insertions from 300 bp, 8.9-24.3% are called homozygous by size, against
       0.4-3.1% of deletions.
     - region cover 70%: segmental duplications are at most 31% of a scored ClinGen region (median 1%; at a region's
       end at most about a quarter), so a deletion called between the flanking copies still covers 70%. Confident
       events covering 30% or more of a scored region, in the 149 people of both sets: 6 in 6 people, all over
       22q11.2 distal type I inside the immunoglobulin lambda locus, all common, none above 56%; events covering 90%
       or more are all not confident (104 DEL, 222 DUP in the 91, all unmatched).
  Not covered: events under 300 bases and inversions (never read), small variants on the remaining copy beyond the
  screen and the leads, splicing and regulatory effects, mosaicism, the position of an extra copy, and every SV the
  files do not hold (short reads find about two thirds of real deletions of 300 bp-10 kb, a third from 10 kb, under
  40% of insertions; stage 1 Validation 2).
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass, replace
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from . import config, db, staging
from .candidates import (
    BLIND_SPOT_GENES,
    LEVEL_TIER,
    RARE_DOMINANT,
    RARE_RECESSIVE,
    _screen_plp_hits,
    lof_mechanism,
    moi_class,
)
from .queries import _rows, has_table
from .screen import MIN_AN_EAS

METHOD_VERSION = "sv_leads v1"
TABLE = "sv_leads"

MIN_SIZE = 300  # bases; below it 21% of heterozygous deletions are called homozygous, precision 82.7% (stage 1)
RARE_RECESSIVE_SV = 0.05  # the screen's line for recessive patterns; the --SEA deletion is at 1.4-1.9% in East Asians
REGION_MIN_COVER = 0.7  # share of a ClinGen region an event must cover (segmental duplication is <= 31% of any region)
REGION_COMMON = 0.01  # a region event seen more often than this is not read; between RARE_DOMINANT and this: look at most
LOW_GQ = 50  # breakpoint-only deletions below this GQ are right 88% of the time, against 96-97% above
COMMON_SITE = 0.01  # a population site at this frequency or more next to an unmatched event
COMMON_SITE_WINDOW = 250

# Genes a read-based module answers: an event over them is that module's, not this one's.
READ_MODULES = {
    "CYP2A6": "gene_copies", "GSTM1": "gene_copies", "GSTT1": "gene_copies", "UGT2B17": "gene_copies",
    "CYP2D6": "cyp2d6", "SMN1": "smn", "SMN2": "smn", "GBA1": "gba1", "GBA": "gba1", "HBA1": "hba", "HBA2": "hba",
}  # fmt: skip
READ_MODULE_COMMAND = {"gene_copies": "genomemo reads genedel", "cyp2d6": "genomemo reads cyp2d6",
                       "smn": "genomemo reads smn", "gba1": "genomemo reads gba1", "hba": "genomemo reads hba"}  # fmt: skip
# Genes with a near-identical copy that no module reads: a call there is less reliable.
PSEUDOGENE_GENES = BLIND_SPOT_GENES - set(READ_MODULES)

TIER_ORDER = ["lead", "look", "carrier", "weak"]
TIER_MEANING = {
    "lead": "worth bringing to a clinical geneticist (not a diagnosis): both copies of a recessive gene lost, one "
            "copy lost of a gene where that is an established cause, a whole extra copy of a gene where that is an "
            "established cause, or most of a ClinGen recurrent region; no caveat",
    "look": "plausible but weaker: the mechanism only supported, a small variant in the same recessive gene (phase "
            "unknown), an X-linked gene in a woman, or one caveat",
    "carrier": "one copy lost of a recessive gene: no expected effect on the person's own health",
    "weak": "kept for completeness: the evidence argues against or is thin; hidden by default",
}  # fmt: skip
# Why an event is not a row, in the order the rules are applied (`summary.excluded`).
EXCLUSIONS = [
    "breakend_or_inversion", "not_confident", "ig_tr_locus", "under_300", "unknown_length", "no_coding_hit",
    "common", "read_module_gene", "no_disease_gene", "partial_duplication", "duplication_not_triplosensitive",
    "too_common_for_reading",
]  # fmt: skip
# What a row never covers; `not_assessed` lists those that apply to the event.
NOT_ASSESSED = {
    "position_of_extra_copy": "where the extra copy of a duplication sits (in tandem or elsewhere)",
    "reading_frame": "whether the deletion keeps the reading frame (a breakpoint inside an exon)",
    "splicing": "splicing, regulatory sequence and transcripts other than the canonical one",
    "small_variants_on_other_copy": "small variants on the remaining copy, beyond the screen and the leads",
    "mosaicism": "a share of cells only (mosaicism)",
}  # fmt: skip


@dataclass(frozen=True)
class Rules:
    """The settings the rules run with. The defaults are the module's; the validation changes them to measure."""

    exclude_read_module_genes: bool = True
    unmatched: str = "demote_breakpoints_only"  # rare | demote_breakpoints_only | demote_all | cap_look
    low_gq_demotes: bool = True
    segdup_demotes: bool = True
    common_site_demotes: bool = True
    recessive_limit: float = RARE_RECESSIVE_SV
    dominant_limit: float = RARE_DOMINANT
    region_min_cover: float = REGION_MIN_COVER
    min_size: int = MIN_SIZE


DEFAULT = Rules()


# --------------------------------------------------------------------------- gathering

EVENT_COLS = (
    "sv_id", "source", "chrom", "start_pos", "end_pos", "svtype", "svlen", "ins_len", "ins_kind", "dup_len",
    "zygosity", "copies", "copy_number", "gq", "qual", "filter", "support", "confident", "not_confident", "flags",
    "segdup_share", "ends_in_segdup", "merged_with",
    "gnomad_match", "gnomad_site_id", "gnomad_af", "gnomad_af_max", "gnomad_af_eas", "gnomad_an_eas", "gnomad_nhomalt",
    "kg_match", "kg_site_id", "kg_af", "kg_af_max", "kg_af_eas", "kg_an_eas", "kg_nhomalt",
)  # fmt: skip
GENE_COLS = (
    "sv_id", "symbol", "gene_id", "biotype", "hit", "n_exons", "n_coding_exons", "n_exons_hit", "exons_hit",
    "coding_exons_hit", "cds_bp", "cds_bp_hit", "cds_share", "breakpoints_in_transcript", "cds_ends_hit", "frame",
    "hi_score", "ts_score", "loeuf", "pli", "moi_set", "in_acmg_sf", "n_diseases",
)  # fmt: skip
REGION_COLS = ("sv_id", "isca_id", "region_name", "region_start", "region_end", "region_cover", "event_cover",
               "hi_score", "ts_score")  # fmt: skip


def _cols(con, table: str, wanted: tuple[str, ...]) -> str:
    have = {r[0] for r in con.execute(f'DESCRIBE "{table}"').fetchall()}
    return ", ".join(c if c in have else f"NULL AS {c}" for c in wanted)


def gather(con, sample: str, rules: Rules = DEFAULT) -> dict[str, Any]:
    """Everything the rules read for one sample: representative events, their gene and region hits, disease names,
    and the small-variant hits of `candidates` and `findings`."""
    events = _rows(con, f"SELECT {_cols(con, 'sv', EVENT_COLS)} FROM sv WHERE sample = $s AND is_representative "
                        "ORDER BY chrom_rank(chrom), start_pos, end_pos, sv_id", {"s": sample})  # fmt: skip
    genes: dict[str, list[dict[str, Any]]] = {}
    if has_table(con, "sv_genes"):
        for g in _rows(con, f"SELECT {_cols(con, 'sv_genes', GENE_COLS)} FROM sv_genes WHERE sample = $s "
                            "AND hit IN ('whole_gene', 'coding') ORDER BY sv_id, symbol", {"s": sample}):  # fmt: skip
            genes.setdefault(g["sv_id"], []).append(g)
    regions: dict[str, list[dict[str, Any]]] = {}
    if has_table(con, "sv_regions"):
        for r in _rows(con, f"SELECT {_cols(con, 'sv_regions', REGION_COLS)} FROM sv_regions WHERE sample = $s "
                            "AND via = 'span' AND region_cover >= $c ORDER BY sv_id, isca_id",
                       {"s": sample, "c": rules.region_min_cover}):  # fmt: skip
            regions.setdefault(r["sv_id"], []).append(r)
    hits: list[dict[str, Any]] = []
    if has_table(con, "candidates"):
        cols = {r[0] for r in con.execute("DESCRIBE candidates").fetchall()}
        if {"gene", "af_max", "zygosity"} <= cols:
            hits += [{**h, "source": "candidate"} for h in _rows(
                con, "SELECT chrom, pos, ref, alt, gene, zygosity, af_max, tier FROM candidates "
                     "WHERE sample = $s AND af_max <= $r", {"s": sample, "r": RARE_RECESSIVE})]  # fmt: skip
    hits += [{**h, "source": "clinvar_plp"} for h in _screen_plp_hits(con, sample)]
    return {"events": events, "genes": genes, "regions": regions, "hits": hits,
            "inputs": {t: has_table(con, t) for t in ("sv_genes", "sv_regions", "candidates", "findings", "sv_popfreq",
                                                       "hard_to_map")}}  # fmt: skip


def diseases_of(con, genes: set[str]) -> dict[str, list[str]]:
    if not genes or not has_table(con, "gene_disease"):
        return {}
    return {r["gene"]: r["d"] for r in _rows(
        con, "SELECT gene, list(DISTINCT disease ORDER BY disease) AS d FROM gene_disease "
             "WHERE classification IN ('Definitive', 'Strong', 'Moderate') AND list_contains($g, gene) GROUP BY gene",
        {"g": sorted(genes)})}  # fmt: skip


def common_sites_near(con, events: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """For each event, the commonest population site of its type (DEL/DUP: or a multiallelic CNV site) of about its
    size (lengths within a factor of two) that overlaps it or lies within COMMON_SITE_WINDOW, when that site is at
    COMMON_SITE or more (overall, or East Asian with an_eas >= MIN_AN_EAS). It is the frequency match without its
    reciprocal-overlap and start-position conditions: the same repeat polymorphism written with other ends. Only
    the few events the rules reach are asked about."""
    if not events or not has_table(con, "sv_popfreq"):
        return {}
    con.execute("CREATE OR REPLACE TEMP TABLE _svl_ev (sv_id VARCHAR, chrom VARCHAR, a INTEGER, b INTEGER, t VARCHAR, "
                "len INTEGER)")
    con.executemany("INSERT INTO _svl_ev VALUES (?, ?, ?, ?, ?, ?)",
                    [[e["sv_id"], e["chrom"], e["start_pos"], e["end_pos"], e["svtype"], size_of(e)] for e in events])
    rows = _rows(con, f"""
        SELECT e.sv_id, arg_max(p.site_id, f) AS site_id, arg_max(p.source, f) AS source, max(f) AS af
        FROM _svl_ev e JOIN (
          SELECT *, greatest(coalesce(af, 0), CASE WHEN an_eas >= {MIN_AN_EAS} THEN coalesce(af_eas, 0) ELSE 0 END) AS f,
                 CASE WHEN svtype = 'INS' THEN svlen ELSE end_pos - start_pos + 1 END AS plen
          FROM sv_popfreq WHERE filter IN ('PASS', 'MULTIALLELIC')) p
          ON p.chrom = e.chrom AND p.start_pos <= e.b + {COMMON_SITE_WINDOW} AND p.end_pos >= e.a - {COMMON_SITE_WINDOW}
         AND (p.svtype = e.t OR (p.svtype = 'CNV' AND e.t IN ('DEL', 'DUP')) OR (e.t = 'INS' AND p.svtype = 'DUP'))
        WHERE p.f >= {COMMON_SITE}
          AND (p.plen IS NULL OR e.len IS NULL OR least(p.plen, e.len)::DOUBLE / greatest(p.plen, e.len) >= 0.5)
        GROUP BY e.sv_id""")  # fmt: skip
    con.execute("DROP TABLE _svl_ev")
    return {r["sv_id"]: r for r in rows}


# --------------------------------------------------------------------------- rules


def size_of(ev: dict[str, Any]) -> int | None:
    """The event's length: span for DEL/DUP, inserted (or duplicated) bases for an insertion; None if unknown."""
    if ev["svtype"] == "INS":
        return ev.get("ins_len") if ev.get("ins_len") is not None else ev.get("dup_len")
    return ev.get("svlen")


def frequency(ev: dict[str, Any]) -> tuple[float | None, str]:
    """(highest matched frequency, basis). The highest of each matched set's overall frequency (the largest over all
    matching sites) and its East Asian one where an_eas >= MIN_AN_EAS. basis: matched | matched_without_frequency |
    unmatched (no site in either set: not evidence of rarity)."""
    vals, matched = [], False
    for p in ("gnomad", "kg"):
        if ev.get(f"{p}_match") != "matched":
            continue
        matched = True
        overall = ev.get(f"{p}_af_max") if ev.get(f"{p}_af_max") is not None else ev.get(f"{p}_af")
        if overall is not None:
            vals.append(overall)
        if (ev.get(f"{p}_an_eas") or 0) >= MIN_AN_EAS and ev.get(f"{p}_af_eas") is not None:
            vals.append(ev[f"{p}_af_eas"])
    if vals:
        return max(vals), "matched"
    return None, "matched_without_frequency" if matched else "unmatched"


def copies_lost(ev: dict[str, Any]) -> tuple[str, list[str]]:
    """one | both | only (the single copy of a man's chrX outside the PARs, or chrY), from the zygosity."""
    zyg = ev.get("zygosity")
    if zyg == "hemi":
        return "only", []
    if zyg == "hom":
        return "both", []
    if zyg == "het":
        return "one", []
    return "one", ["zygosity_unknown"]


def effect(ev: dict[str, Any], g: dict[str, Any]) -> tuple[str, list[str], int]:
    """What a deletion or insertion does to one gene: (effect, reasons, levels taken off)."""
    ends = list(g.get("cds_ends_hit") or [])
    frame = g.get("frame")
    if ev["svtype"] == "INS":
        reasons, demote = ["insertion_effect_uncertain"], 1
        if frame == "in_frame":
            reasons.append("in_frame")
            demote += 1
        return "insertion", reasons, demote
    if g.get("hit") == "whole_gene":
        return "whole_gene", [], 0
    exons = [x for x in (g.get("exons_hit") or []) if x is not None]
    if frame == "frameshift":
        if exons and g.get("n_exons") and all(x == g["n_exons"] for x in exons):
            return "frameshift", ["last_exon_only"], 1
        return "frameshift", [], 0
    if (g.get("cds_share") or 0) >= 0.5:
        return "most_of_coding", [], 0
    if "start" in ends:
        return "cds_start_removed", [], 0
    if frame == "in_frame":
        return "in_frame", ["in_frame" + (":one_exon" if (g.get("coding_exons_hit") or 0) <= 1 else "")], 1
    if "stop" in ends:
        return "cds_end_removed", ["cds_end_removed"], 1
    return "frame_unknown", ["frame_unknown"], 1


def _label(h: dict[str, Any]) -> str:
    return f"{h['chrom']}:{h['pos']} {h['ref']}>{h['alt']}"


def _inside(ev: dict[str, Any], h: dict[str, Any]) -> bool:
    return h["chrom"] == ev["chrom"] and ev["start_pos"] <= h["pos"] <= ev["end_pos"]


def classify_gene(ev: dict[str, Any], g: dict[str, Any], af: float | None, others: list[dict[str, Any]],
                  rules: Rules = DEFAULT) -> dict[str, Any]:
    """One event x one disease gene. Returns a result with `tier`, or {'skip': <exclusion>} when the gene gives the
    event no reading (a duplication without triplosensitivity, too common for every reading)."""
    moi = set(g.get("moi_set") or [])
    mc = moi_class(moi)
    reasons: list[str] = []
    demote = 0
    carrier = False
    a = af or 0.0
    if ev["svtype"] == "DUP":
        ts = g.get("ts_score")
        if g.get("hit") != "whole_gene":
            return {"skip": "partial_duplication"}
        if ts not in (2, 3):
            return {"skip": "duplication_not_triplosensitive"}
        if a > rules.dominant_limit:
            return {"skip": "too_common_for_reading"}
        pattern, level = "triplosensitive", 3 if ts == 3 else 2
        mechanism = "triplosensitivity_established" if ts == 3 else "triplosensitivity_some_evidence"
        reasons.append(mechanism)
        eff = "whole_gene_duplicated"
    else:
        eff, why, demote = effect(ev, g)
        reasons += why
        lost, why = copies_lost(ev)
        reasons += why
        hemi, two = lost == "only", lost in ("both", "only")
        on_x = ev["chrom"] == "chrX"
        if mc in ("recessive", "both") and not two and others:
            pattern, limit = "two_hits_phase_unknown", rules.recessive_limit
            reasons += [f"second_hit:{_label(o)}" for o in others[:3]]
            if any(o.get("source") == "clinvar_plp" for o in others):
                reasons.append("second_hit_is_clinvar_plp")
            if any(o.get("mild_allele") for o in others):
                reasons.append("second_hit_is_mild_allele")
            inside = [o for o in others if _inside(ev, o) and o.get("zygosity") in ("hom", "hemi")]
            if inside:
                reasons.append(f"second_hit_inside_deletion:{_label(inside[0])}")
        elif mc == "recessive" or (mc == "both" and two):
            pattern = "hemizygous" if hemi else "biallelic" if two else "carrier"
            limit = rules.recessive_limit
        elif mc == "both":
            pattern, limit = "dominant_or_carrier", rules.dominant_limit
            if a > rules.dominant_limit:
                pattern, limit = "carrier", rules.recessive_limit
                reasons.append("too_common_for_dominant_reading")
        elif mc == "x_linked" and on_x:
            pattern = "hemizygous" if hemi else "biallelic" if lost == "both" else "x_linked_het"
            limit = rules.dominant_limit
        elif mc == "semidominant":
            pattern = "biallelic" if two else "semidominant"
            limit = rules.recessive_limit if two else rules.dominant_limit
        else:
            pattern, limit = "dominant", rules.dominant_limit
        if a > limit:
            return {"skip": "too_common_for_reading"}
        if pattern in ("biallelic", "hemizygous"):
            level, mechanism = 3, "x_linked" if pattern == "hemizygous" else "recessive"
            nhom = max(ev.get("gnomad_nhomalt") or 0, ev.get("kg_nhomalt") or 0)
            if nhom > 0:
                demote += 1
                reasons.append(f"population_homozygotes:{nhom}")
            if ev["svtype"] == "INS" and lost == "both":
                demote += 1
                reasons.append("insertion_zygosity_uncertain")
        elif pattern == "two_hits_phase_unknown":
            level, mechanism = 2, "recessive"
        elif pattern == "carrier":
            level, mechanism, carrier = 1, "recessive", True
        elif pattern in ("dominant", "dominant_or_carrier"):
            level, why = lof_mechanism(g.get("hi_score"), g.get("loeuf"))
            mechanism = why[0].split(":")[0]
            reasons += why
            if pattern == "dominant_or_carrier":
                level = min(level, 2)
                if level == 1:
                    carrier = True
                    reasons.append("dominant_reading_not_supported")
            if lost == "both":
                reasons.append("both_copies")
        else:  # x_linked_het, semidominant
            level, mechanism = 2, "x_linked" if pattern == "x_linked_het" else "semidominant"
    if g.get("symbol") in PSEUDOGENE_GENES:
        demote += 1
        reasons.append("pseudogene_or_cnv_gene")
    return {"gene": g.get("symbol"), "gene_id": g.get("gene_id"), "hit": g.get("hit"), "effect": eff,
            "frame": g.get("frame"), "exons_hit": list(g.get("exons_hit") or [])[:40], "n_exons": g.get("n_exons"),
            "coding_exons_hit": g.get("coding_exons_hit"), "n_coding_exons": g.get("n_coding_exons"),
            "cds_share": g.get("cds_share"), "moi": ",".join(sorted(moi)) or None, "moi_class": mc,
            "hi_score": g.get("hi_score"), "ts_score": g.get("ts_score"), "loeuf": g.get("loeuf"),
            "in_acmg_sf": bool(g.get("in_acmg_sf")), "pattern": pattern, "mechanism": mechanism, "level": level,
            "carrier": carrier, "demote": demote, "reasons": reasons}  # fmt: skip


def classify_region(ev: dict[str, Any], r: dict[str, Any], af: float | None, rules: Rules = DEFAULT) -> dict[str, Any] | None:
    """One event over most of a ClinGen recurrent region (region_cover >= REGION_MIN_COVER)."""
    if ev["svtype"] == "DEL" and r.get("hi_score") in (2, 3):
        score, pattern, kind = r["hi_score"], "region_deletion", "hi"
    elif ev["svtype"] == "DUP" and r.get("ts_score") in (2, 3):
        score, pattern, kind = r["ts_score"], "region_duplication", "ts"
    else:
        return None
    a = af or 0.0
    if a > REGION_COMMON:
        return {"skip": "too_common_for_reading"}
    level = 3 if score == 3 else 2
    reasons = [f"clingen_region:{r.get('isca_id')}:{kind}={score}",
               f"region_cover:{round(100 * (r.get('region_cover') or 0))}%"]
    if a > rules.dominant_limit:
        # Seen in healthy adults: a susceptibility region with reduced penetrance (15q11.2 BP1-BP2, 16p13.11, ...).
        level = min(level, 2)
        reasons.append(f"region_seen_in_population:{a:.2%}")
    return {"gene": None, "region": r.get("region_name"), "isca_id": r.get("isca_id"), "region_cover": r.get("region_cover"),
            "effect": "region", "pattern": pattern,
            "mechanism": "haploinsufficient_region" if kind == "hi" else "triplosensitive_region",
            "level": level, "carrier": False, "demote": 0, "reasons": reasons}  # fmt: skip


def event_demotions(ev: dict[str, Any], basis: str, common: dict[str, Any] | None, rules: Rules = DEFAULT
                    ) -> tuple[int, list[str], bool]:
    """Levels taken off every reading of the event, the reasons, and whether a lead is ruled out (cap_look)."""
    demote, reasons, cap = 0, [], False
    if basis != "matched":
        reasons.append("not_in_population_sets" if basis == "unmatched" else "population_site_without_frequency")
        if rules.unmatched == "demote_all" or (rules.unmatched == "demote_breakpoints_only"
                                               and ev.get("support") == "breakpoints_only"):
            demote += 1
        cap = rules.unmatched == "cap_look"
        if common and rules.common_site_demotes:
            demote += 1
            reasons.append(f"common_site_nearby:{common['af']:.2%}")
    if rules.low_gq_demotes and ev.get("support") == "breakpoints_only" and ev.get("gq") is not None and ev["gq"] < LOW_GQ:
        demote += 1
        reasons.append(f"low_gq:{ev['gq']}")
    if rules.segdup_demotes and ev.get("support") == "breakpoints_only" and (ev.get("ends_in_segdup") or 0) >= 2:
        demote += 1
        reasons.append("ends_in_segdup")
    return demote, reasons, cap


def _tier(res: dict[str, Any], extra: int, cap: bool) -> str:
    total = res["demote"] + extra
    if res["carrier"]:
        return "weak" if total else "carrier"
    level = max(1, res["level"] - total)
    if cap:
        level = min(level, 2)
    return LEVEL_TIER[level]


def screen_event(ev: dict[str, Any], genes: list[dict[str, Any]], regions: list[dict[str, Any]],
                 rules: Rules = DEFAULT) -> str | None:
    """The first exclusion that applies before any gene is read, or None when the event goes on."""
    if ev["svtype"] not in ("DEL", "DUP", "INS"):
        return "breakend_or_inversion"
    if not ev.get("confident"):
        return "not_confident"
    if "ig_tr_locus" in (ev.get("flags") or []):
        return "ig_tr_locus"
    size = size_of(ev)
    if size is None:
        return "unknown_length"
    if size < rules.min_size:
        return "under_300"
    if not genes and not any(classify_region(ev, r, None, rules) for r in regions):
        return "no_coding_hit"
    af, _ = frequency(ev)
    if af is not None and af > rules.recessive_limit:
        return "common"
    return None


def evaluate(data: dict[str, Any], rules: Rules = DEFAULT, common_sites: dict[str, dict[str, Any]] | None = None,
             diseases: dict[str, list[str]] | None = None, trace: dict[str, str] | None = None
             ) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Apply the rules to gathered data. Returns (rows, summary). Every representative event lands in exactly one
    exclusion or becomes one row; `trace`, when given, receives sv_id -> exclusion for every excluded event."""
    excluded = {k: 0 for k in EXCLUSIONS}
    by_type: dict[str, int] = {}
    pointers: dict[str, set[str]] = {}
    hits_by_gene: dict[str, list[dict[str, Any]]] = {}
    for h in data["hits"]:
        hits_by_gene.setdefault(h.get("gene"), []).append(h)
    rows = []
    for ev in data["events"]:
        by_type[ev["svtype"]] = by_type.get(ev["svtype"], 0) + 1
        genes = data["genes"].get(ev["sv_id"], [])
        regions = data["regions"].get(ev["sv_id"], [])
        why = screen_event(ev, genes, regions, rules)
        if why:
            excluded[why] += 1
            if trace is not None:
                trace[ev["sv_id"]] = why
            continue
        af, basis = frequency(ev)
        disease, other, held = [], [], []
        for g in genes:
            if rules.exclude_read_module_genes and g["symbol"] in READ_MODULES:
                held.append(g["symbol"])
            elif moi_class(set(g.get("moi_set") or [])):
                disease.append(g)
            else:
                other.append(g)
        results, skips = [], []
        for g in disease:
            others = [h for h in hits_by_gene.get(g["symbol"], [])]
            res = classify_gene(ev, g, af, others, rules)
            (skips if "skip" in res else results).append(res)
        for r in regions:
            res = classify_region(ev, r, af, rules)
            if res:
                (skips if "skip" in res else results).append(res)
        if not results:
            if skips:
                order = ["too_common_for_reading", "partial_duplication", "duplication_not_triplosensitive"]
                why = min((s["skip"] for s in skips), key=order.index)
            elif held:
                why = "read_module_gene"
                for gname in held:
                    pointers.setdefault(READ_MODULES[gname], set()).add(ev["sv_id"])
            else:
                why = "no_disease_gene"
            excluded[why] += 1
            if trace is not None:
                trace[ev["sv_id"]] = why
            continue
        extra, ev_reasons, cap = event_demotions(ev, basis, (common_sites or {}).get(ev["sv_id"]), rules)
        for res in results:
            res["tier"] = _tier(res, extra, cap)
        results.sort(key=lambda r: (TIER_ORDER.index(r["tier"]), -r["level"], r.get("gene") or r.get("region") or ""))
        top = results[0]
        inside = []
        if ev["svtype"] == "DEL" and copies_lost(ev)[0] == "one":
            inside = sorted({_label(h) for h in data["hits"] if _inside(ev, h) and h.get("zygosity") == "hom"})
            if inside:
                ev_reasons.append(f"small_variant_inside_deletion:{inside[0]}")
        rows.append(_row(ev, top, results, other, held, ev_reasons, af, basis, (diseases or {}), inside))
    rows.sort(key=lambda r: (TIER_ORDER.index(r["tier"]), r["svlen"] is None, -(r["svlen"] or 0)))
    summary = {
        "n_events": len(data["events"]), "events_by_type": by_type, "excluded": excluded, "n_rows": len(rows),
        "by_tier": {t: sum(r["tier"] == t for r in rows) for t in TIER_ORDER},
        "read_module_pointers": {k: len(v) for k, v in pointers.items()},
    }  # fmt: skip
    return rows, summary


def _row(ev: dict[str, Any], top: dict[str, Any], results: list[dict[str, Any]], other: list[dict[str, Any]],
         held: list[str], ev_reasons: list[str], af: float | None, basis: str, diseases: dict[str, list[str]],
         inside: list[str]) -> dict[str, Any]:
    gene_calls = [r for r in results if r.get("gene")]
    genes = [r["gene"] for r in gene_calls]
    region_calls = [r for r in results if r.get("region")]
    reasons = list(top["reasons"]) + [x for x in ev_reasons if x not in top["reasons"]]
    reasons += [f"read_module_gene:{g}->{READ_MODULES[g]}" for g in held]
    lost = copies_lost(ev)[0] if ev["svtype"] in ("DEL", "INS") else None
    not_assessed = ["splicing", "mosaicism"]
    if ev["svtype"] == "DUP":
        not_assessed.insert(0, "position_of_extra_copy")
    if any(r.get("frame") == "unknown" for r in gene_calls):
        not_assessed.insert(0, "reading_frame")
    if top["pattern"] in ("carrier", "dominant_or_carrier"):
        not_assessed.append("small_variants_on_other_copy")
    dis = diseases.get(top.get("gene") or "", [])
    return {
        "sv_id": ev["sv_id"], "chrom": ev["chrom"], "start_pos": ev["start_pos"], "end_pos": ev["end_pos"],
        "svtype": ev["svtype"], "svlen": size_of(ev), "ins_kind": ev.get("ins_kind"), "source": ev.get("source"),
        "zygosity": ev.get("zygosity"), "copies": ev.get("copies"), "copy_number": ev.get("copy_number"),
        "copies_lost": lost, "support": ev.get("support"), "gq": ev.get("gq"), "qual": ev.get("qual"),
        "segdup_share": ev.get("segdup_share"), "ends_in_segdup": ev.get("ends_in_segdup"), "flags": list(ev.get("flags") or []),
        "gene": top.get("gene"), "genes": genes, "n_genes": len(genes), "other_genes": [g["symbol"] for g in other][:30],
        "n_other_genes": len(other), "region": top.get("region") or (region_calls[0]["region"] if region_calls else None),
        "regions": [r["region"] for r in region_calls],
        "hit": top.get("hit"), "effect": top["effect"], "frame": top.get("frame"), "exons_hit": top.get("exons_hit"),
        "n_exons": top.get("n_exons"), "moi": top.get("moi"), "moi_class": top.get("moi_class"),
        "hi_score": top.get("hi_score"), "ts_score": top.get("ts_score"), "loeuf": top.get("loeuf"),
        "in_acmg_sf": bool(top.get("in_acmg_sf")), "diseases": dis[:8], "n_diseases": len(dis),
        "pattern": top["pattern"], "mechanism": top["mechanism"], "tier": top["tier"], "reasons": reasons,
        "gene_calls": [{k: r.get(k) for k in ("gene", "hit", "effect", "frame", "moi", "hi_score", "ts_score", "loeuf",
                                              "pattern", "mechanism", "tier", "reasons")} for r in gene_calls][:30],
        "inside_deletion": inside[:20], "af_max": af, "freq_basis": basis,
        **{f"{p}_{c}": ev.get(f"{p}_{c}") for p in ("gnomad", "kg")
           for c in ("match", "site_id", "af", "af_max", "af_eas", "an_eas", "nhomalt")},
        "not_assessed": not_assessed,
    }  # fmt: skip


# --------------------------------------------------------------------------- writing

GENE_CALL = pa.struct([("gene", pa.string()), ("hit", pa.string()), ("effect", pa.string()), ("frame", pa.string()),
                       ("moi", pa.string()), ("hi_score", pa.int32()), ("ts_score", pa.int32()), ("loeuf", pa.float64()),
                       ("pattern", pa.string()), ("mechanism", pa.string()), ("tier", pa.string()),
                       ("reasons", pa.list_(pa.string()))])  # fmt: skip
SCHEMA = pa.schema([
    ("sv_id", pa.string()), ("chrom", pa.string()), ("start_pos", pa.int32()), ("end_pos", pa.int32()),
    ("svtype", pa.string()), ("svlen", pa.int32()), ("ins_kind", pa.string()), ("source", pa.string()),
    ("zygosity", pa.string()), ("copies", pa.int32()), ("copy_number", pa.int32()), ("copies_lost", pa.string()),
    ("support", pa.string()), ("gq", pa.int32()), ("qual", pa.float64()), ("segdup_share", pa.float64()),
    ("ends_in_segdup", pa.int32()), ("flags", pa.list_(pa.string())), ("gene", pa.string()),
    ("genes", pa.list_(pa.string())), ("n_genes", pa.int32()), ("other_genes", pa.list_(pa.string())),
    ("n_other_genes", pa.int32()), ("region", pa.string()), ("regions", pa.list_(pa.string())), ("hit", pa.string()),
    ("effect", pa.string()), ("frame", pa.string()), ("exons_hit", pa.list_(pa.int32())), ("n_exons", pa.int32()),
    ("moi", pa.string()), ("moi_class", pa.string()), ("hi_score", pa.int32()), ("ts_score", pa.int32()),
    ("loeuf", pa.float64()), ("in_acmg_sf", pa.bool_()), ("diseases", pa.list_(pa.string())), ("n_diseases", pa.int32()),
    ("pattern", pa.string()), ("mechanism", pa.string()), ("tier", pa.string()), ("reasons", pa.list_(pa.string())),
    ("gene_calls", pa.list_(GENE_CALL)), ("inside_deletion", pa.list_(pa.string())), ("af_max", pa.float64()), ("freq_basis", pa.string()),
    *[(f"{p}_{c}", t) for p in ("gnomad", "kg") for c, t in (
        ("match", pa.string()), ("site_id", pa.string()), ("af", pa.float64()), ("af_max", pa.float64()),
        ("af_eas", pa.float64()), ("an_eas", pa.int32()), ("nhomalt", pa.int32()))],
    ("not_assessed", pa.list_(pa.string())),
])  # fmt: skip


def write(sample: str, rows: list[dict[str, Any]], lake=None) -> None:
    table = pa.Table.from_pylist(rows, schema=SCHEMA) if rows else SCHEMA.empty_table()
    with staging.replacing((lake or config.LAKE) / TABLE / f"sample={sample}") as out:
        pq.write_table(table, out / f"{TABLE}.parquet", compression="zstd")


def has_imported(con, sample: str) -> bool:
    return has_table(con, "sv") and con.execute("SELECT count(*) > 0 FROM sv WHERE sample = ?", [sample]).fetchone()[0]


def run_sv_leads(sample: str, rules: Rules = DEFAULT) -> dict[str, Any]:
    """Read one sample's imported SV tables, apply the rules, write `sv_leads` and record the run in `sources`."""
    t0 = time.time()
    con = db.connect()
    if not has_imported(con, sample):
        raise RuntimeError(f"No imported structural variants for {sample}: register `sv_vcf` / `cnv_vcf` in "
                           f"data/samples.toml and run `genomemo ingest sv {sample}` first.")  # fmt: skip
    data = gather(con, sample, rules)
    # Two passes: the population-site check and the disease names are asked for the few events that reach the rules.
    rows, _ = evaluate(data, replace(rules, common_site_demotes=False))
    unmatched = [e for e in data["events"] if e["sv_id"] in {r["sv_id"] for r in rows if r["freq_basis"] != "matched"}]
    common = common_sites_near(con, unmatched) if rules.common_site_demotes else {}
    genes = {g for r in rows for g in r["genes"]}
    rows, summary = evaluate(data, rules, common, diseases_of(con, genes))
    versions = dict(con.execute(
        "SELECT name, version FROM sources WHERE name IN ('clingen_regions', 'sv_popfreq_gnomad_sv_v4.1', "
        "'sv_popfreq_1kg_sv_freeze_v3', 'gencc', 'clingen_dosage', 'gnomad_constraint', 'giab_strat') "
        "OR name = $n", {"n": f"sv_{sample}"}).fetchall()) if has_table(con, "sources") else {}  # fmt: skip
    con.close()
    write(sample, rows)
    details = {**summary, "inputs_present": data["inputs"], "input_versions": versions,
               "rules": {"min_size": rules.min_size, "dominant_limit": rules.dominant_limit,
                         "recessive_limit": rules.recessive_limit, "region_min_cover": rules.region_min_cover,
                         "unmatched": rules.unmatched, "low_gq": LOW_GQ, "common_site": COMMON_SITE,
                         "exclude_read_module_genes": rules.exclude_read_module_genes},
               "not_assessed": NOT_ASSESSED, "seconds": round(time.time() - t0, 2)}  # fmt: skip
    db.record_source(f"{TABLE}_{sample}", "analysis", version=METHOD_VERSION, source=None, n_rows=len(rows),
                     details=details)  # fmt: skip
    return {"sample": sample, **details}


def summary_json(stats: dict[str, Any]) -> str:
    return json.dumps(stats, indent=1, default=str)
