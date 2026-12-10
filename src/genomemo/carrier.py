"""Carrier screening, gene by gene, for a published gene list: is this person a carrier of a recessive or
X-linked condition that matters for having children?

Output: lake table `carrier_screen` (per sample), one row per gene of `panels/carrier_screening.yaml` (the ACMG
Tier 3 list: Gregg et al. 2021, PMID 34285390; 97 autosomal recessive and 16 X-linked genes). Command:
`genomemo carrier run <id>`, in the pipeline after `screen`, the read-based steps, `candidates run` and
`candidates sv`. It decides nothing the other modules have not: it reads `findings` (the ClinVar screen), the
read-based checks (`smn`, `hba`, `gba1`, `cyp21a2`, `repeats`), the leads (`candidates`, `sv_leads`), and the coverage of
each gene (`callable`, `cds`, `clinvar` through `genotype_sites_from`, `hard_to_map`), and says per gene which of
five answers applies and what supports it. The wording is composed when the result is read (`view`), from the
same helpers the report uses, so the two never disagree.

status (one per gene)
  carrier          one copy of a P/LP allele that the screen accepts (a trusted call of tier carrier, or a
                   heterozygous X-linked allele in a woman), or a read module's carrier result (SMN1 one copy,
                   an alpha-globin deletion, a GBA1 variant, one expanded FXN allele, or in a woman an FMR1 or AFF2
                   premutation). No expected effect on
                   the person's own health (a woman with an X-linked allele may have symptoms); it matters for
                   children when the partner carries a variant in the same gene (X-linked: for sons).
  see_findings     not a carrier result: a pattern that may affect the person, worded on the clinical pages and
                   not re-worded here. Both copies (biallelic, two variants in trans), two variants whose phase is
                   unknown, a man's only copy of an X-linked gene, a variant the screen reads as dominant (its
                   own condition is dominant, or the gene has both modes), a read module's affected pattern (no
                   SMN1, the HbH genotype, two GBA1 alleles, two expanded repeat alleles, an expanded FMR1 or AFF2
                   allele on a man's one X), or a repeat expansion next to a small variant in FXN or AFF2 (phase
                   unknown).
  unclear          something was seen that can be read neither as carrier nor as nothing: a P/LP call of low
                   quality (screen tier check), a P/LP call in sequence nearly identical to another copy that no
                   module reads (SMN1 small variants, GBA1 exons 9-11 without `gba1`; any VCF call in CYP21A2), a
                   P/LP call in a stretch that short reads misread (`genotype.MISREAD_REGIONS`: the middle of RPGR's
                   exon ORF15; pattern misread_stretch_call), an
                   X-linked P/LP call with the sex not registered, a repeat allele that could not be sized, a deletion
                   of whole exons (pattern exon_deletion_seen; below, "exon copies"), or a CYP21A2 reading of the read
                   module (below, "CYP21A2"). If real, a deletion of one copy is how a carrier
                   looks; both copies, or a man's only X copy, may affect the person (reason may_affect_person).
  none_found       nothing found in what could be assessed: no P/LP allele the screen accepts, and the coverage
                   that supports it (below). Never "not a carrier": a negative lowers the chance and does not
                   remove it; by how much depends on detection rates this project has not sourced, so no number
                   is given.
  not_assessable   the gene cannot be read from this data: no callable regions, no data on its chromosome, less
                   than MIN_ASSESSABLE of its coding bases callable, a gene whose answer belongs to a read module
                   that did not run or gave no call (SMN1 `smn`; HBA1, HBA2 `hba`; GBA1 `gba1`; CYP21A2 `cyp21a2`,
                   whose "cannot tell" also lands here, pattern module_cannot_tell; FMR1, FXN, AFF2
                   `repeats`; a `repeats` run made before AFF2 was in the catalogue has no AFF2 row and counts as not
                   run, reason locus_not_in_run). Never worded as a negative.

Rules
  evidence      a `findings` row counts when its sig is P/LP or conflicting with a P/LP submitter (risk,
                protective and drug-response entries never do). Tiers act, look and carrier are trusted calls;
                tier check makes the gene unclear; tier review (submitters disagree, 0 stars, too common) is a
                note on the gene and changes nothing, and a review row above COMMON_RECESSIVE is not even a note
                (a benign polymorphism with one dissenting submitter).
  mild alleles  a row that stands for a listed mild allele (`findings.mild_allele`; panels/mild_alleles.yaml: GJB2
                p.Val37Ile and p.Met34Thr, the 5T alleles of CFTR), or that has one as the gene's other variant
                (`mild_partner`), is read by the level the screen gave it like any other row: one copy is carrier,
                both copies or a pair see_findings. The gene's row carries the reason `mild_allele`, and the page
                words it from the list: one copy of a mild variant is not the usual carrier result (the ACMG
                standard does not report 5T on its own in carrier screening), and two are not the genotype of
                the classic disease. No local sample carries one: synthetic rows only.
  5T tract      CFTR's 5T tract counted in the reads (`cftr_tract`, `genomemo reads cftr-tract`) adds no status: the
                gene's row works from `findings` as before, and its evidence gains a note (source cftr_tract, pattern
                tract_listed | tract_none_listed | tract_no_call | tract_not_run) that the page words
                (`carrier_plain.tract_note`). A 5T row whose VCF reading and count in the reads differ
                (`findings.mild_evidence` differ, tier check) makes the gene unclear, pattern tract_routes_differ,
                not low_quality_call: the call is sound, the two readings disagree.
  inheritance   the list's own (AR for Tables 1-5, XL for Table 6). An AR gene: the screen's pattern decides
                (carrier, two_variants_in_cis, over_alpha_plus_deletion -> carrier; biallelic,
                two_variants_phase_unknown, two_variants_in_trans, over_alpha0_deletion, dominant,
                dominant_or_recessive, semidominant -> see_findings; unknown_inheritance reads as AR, one copy
                carrier). An XL gene follows the registered sex (`config.expected_copies`): in a man a P/LP call
                on his one copy is see_findings (hemizygous); in a woman one heterozygous P/LP allele is carrier
                (x_linked_carrier), two alleles or a homozygous one see_findings; sex not registered: unclear.
  read modules  where a module answers the gene its answer is required for none_found, and is read with the
                report's own helpers (`report._smn_check`, `_hba_check`, `_gba1_checks` (the Gaucher item only;
                the Parkinson's statement never appears here), `_repeat_item`). HBA1 and HBA2 are one cluster:
                both rows take the `hba` result and every alpha-globin row of `findings` (which already reads a
                variant opposite a deletion as one copy); a deletion and a point variant together stay carrier,
                to be read together. A VCF call where the module reads the same sequence (GBA1 exons 9-11, SMN1)
                is a note when the module ran and unclear when it did not. FXN: one expanded allele is carrier,
                two see_findings, one expanded allele plus a P/LP small variant see_findings (phase unknown). GBA1:
                a module carrier result and a VCF carrier call may be the same variant: carrier, with that said.
                FMR1: sized only by `repeats`; its row is `sensitive` (the locus is, in panels/repeats.yaml) and
                stays out of every count. AFF2 (added 2026-12-09): the FRAXE repeat from `repeats` and small
                variants from the VCF, read like FXN with the X-linked rules of FMR1: the repeat's premutation class
                (61-200) in a woman is carrier, a full mutation or any expanded allele on a man's one X see_findings,
                an expanded repeat plus a P/LP small variant see_findings (phase unknown). Like FXN, the gene is
                not_assessable without `repeats` unless the VCF alone gives a result: its main cause is the repeat.
                Not sensitive.
  CYP21A2       (added 2026-12-09) read only by `cyp21a2` (reads/cyp21a2.py): its copy number is the solid part, and
                every carrier reading is a lead, so the module never makes the gene `carrier`:
                  none_seen              -> none_found (pattern cyp21a2_none_seen; 比较确定 when the row is called,
                                            仅是线索 when low_confidence), with NOT_SEEN cyp21a2_limits
                  carrier_pattern        -> unclear, pattern cyp21a2_carrier_pattern, 仅是线索: "if real, this is how
                                            a carrier looks"
                  no_intact_copy_pattern -> unclear, pattern cyp21a2_no_intact_copy, reason may_affect_person, 仅是线索
                  cannot_tell            -> not_assessable, pattern module_cannot_tell (the copy number was read; the
                                            variant reads cannot be placed, or a variant sits beside two or more other
                                            gene-like copies): about one person in eight, and no more a sign of
                                            carrier status than not having run the step
                  no_call, not run       -> not_assessable (module_no_call, module_not_run)
                Basis: the module's validation (its docstring): frozen rules found 8 of 10 test-half carriers and
                called 1 of 145 non-carriers; no laboratory-confirmed carrier was available. A VCF P/LP call in the
                gene stays unclear (near_identical_copy_call) whether or not the module ran: the module reads a list
                of sites, and a VCF call there may rest on pseudogene reads. A row written before the module existed
                has pattern no_caller: re-run `genomemo reads cyp21a2` and `genomemo carrier run`.
  coverage      per gene, on the canonical transcript: coding bases inside the callable regions
                (`cds_callable_share`; coding bases of `genotype.MISREAD_REGIONS` never count as callable, as a
                missing record there is unknown) and inside a `hard_to_map` stretch; ClinVar P/LP sites in the gene (all,
                and >= 2 stars) and how many have a known genotype through `genotype_sites_from` (status other
                than unknown: a call, or reference at a callable site). none_found needs callable data on the
                gene's chromosome and cds_callable_share >= MIN_ASSESSABLE; coverage_level good when the coding
                share and the share of >= 2-star sites are both >= GOOD_COVERAGE, else partial.
  leads         rows of `candidates` (tiers lead, look, carrier) and per-gene readings of `sv_leads` (the same
                tiers) in a list gene are notes, always 仅是线索; they never make a gene carrier. One exception (below):
                an `sv_leads` deletion that removes at least one whole coding exon of the gene.
  exon copies   (added 2026-12-09) whole-exon deletions and duplications, from two routes, both 仅是线索 here:
                - read depth (`exon_copies`, `genomemo reads exons`; 108 genes, all but SMN1, HBA1, HBA2, GBA1 and
                  CYP21A2, which their own modules read): a confident deletion (module docstring of reads/exoncnv.py) makes the gene unclear;
                - the SV route: a per-gene `sv_leads` reading of tier lead, look or carrier for a deletion that removes
                  at least one whole coding exon of the canonical transcript (`cds`) makes the gene unclear too (until
                  2026-12-09 it was a note). Tier weak is not read, as before; other SV leads stay notes. Basis, from
                  the exon-copy feasibility study (data/results/exoncnv_validation/NOTES.md; 1000 Genomes DRAGEN
                  4.2.7 files): of 47 rare list-gene deletions with a readable exon, the route gave a confident row and
                  a lead for 44, and for 6 of 6 assembly-confirmed ones; it found 14 of 16 single-exon deletions under
                  10 kb that depth cannot score.
                Pattern exon_deletion_seen, basis exon_copies or sv_leads. Reasons: exon_deletion_depth,
                exon_deletion_sv, both_routes_agree (the two routes overlap in exons), depth_saw_two_copies (depth
                read some of the exons an SV deletion removes and saw no deletion there; the SV row stays),
                may_affect_person (no copy left: both copies, or a man's only X copy). A carrier result in the same
                gene (a P/LP small variant, a module's carrier result) and a deletion: unclear, pattern
                exon_deletion_and_variant, reason phase_unknown (if both are real and on different copies, the person
                may be affected). A see_findings gene stays see_findings, with reason exon_deletion_too.
                Weak depth events and every duplication (from depth) are notes and change no status; a duplication
                cannot be placed (the extra copy may sit elsewhere). Per gene the row carries exon_status (called |
                low_confidence | no_call from the step, not_run, or not_read for the five genes outside its scope),
                exons_read / exons_total, exon_reasons and exon_events. FMR1 is `sensitive` also when only this step
                ran (its locus is sensitive in panels/repeats.yaml), so an exon result cannot leak its row.
  not_seen      what the method cannot see for the gene (NOT_SEEN): copy-number changes (read for whole exons from
                depth when `exon_copies` read the gene, with what that misses; otherwise partly, as leads, when the
                provider's SV files were imported and read; DMD carries a sentence of its own), repeat
                expansions (FMR1, FXN, AFF2 from `repeats` only), a near-identical
                copy (`genotype.PARALOG_REGIONS`, `candidates.BLIND_SPOT_GENES`), hard-to-map coding sequence,
                deep intronic and regulatory variants, variants ClinVar does not classify, rearrangements.
                Two genes carry a sentence of their own with sourced numbers (GENE_NOT_SEEN), measured on
                2026-12-10 before deciding against a caller for either:
                  F8    the intron 22 and intron 1 inversions, about 45% and 2 to 5% of severe haemophilia A (Lakich
                        1993, PMID 8275087; 167 and 10 of 374 severe Chinese cases, Feng 2021, PMID 33245802; 10 of
                        209, Bagnall 2002, PMID 11756167). They arise between copies of a repeat of 9.5 kb and of
                        1 kb: in 41 public 30x genomes no read pair spanned either, 80 to 100% of the reads on the
                        longer repeat's copies had mapping quality 0, and the inversion changes no copy number. No
                        published method reads them from ordinary short-read genomes, and none of 434 assembled X
                        chromosomes of 290 public people carries one, so nothing could be validated. With the most
                        common cause of the severe form out of sight, none_found is 仅是线索 for F8 whatever the
                        coverage (MAIN_CAUSE_NOT_SEEN, reason main_cause_not_seen).
                  RPGR  the exon ORF15, which holds most of the gene's disease-causing variants (71% in a UK cohort,
                        Lin 2024, PMID 38219857; 29 of 41 Chinese families, Liu 2022, PMID 36276946; 66% of 80
                        mutations, Sharon 2003, PMID 14564670). Its repetitive middle is `genotype.MISREAD_REGIONS`
                        (numbers in the docstring of genotype.py): never reference, never callable here, and a P/LP
                        call there is unclear. No caller: what matters are frameshifts, and no public genome with
                        reads carries one in ORF15, so a method's sensitivity could not be measured. With the
                        stretch taken off, at most 63% of the coding bases count as callable, so none_found is
                        coverage_level partial and 仅是线索.
  confidence    carrier and see_findings take the report's level for the same evidence (a direct call with
                ClinVar >= 2 stars is 确定; a read-module result 比较确定 at most). unclear is 仅是线索; none_found
                is 比较确定 at most (good coverage or a module's called result), else 仅是线索; not_assessable
                is 无法判断.
  residual risk none. The paper itself says a precise residual risk is impractical for multi-gene screening; the
                carrier frequencies of its tables are shown only as the paper's numbers.

Validation: data/results/carrier_validation/ (scripts and per-gene tables; not in git). The numbers quoted in
the hand-back of 2026-12-08 come from there.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
import typer
import yaml

from . import config, db, i18n, staging
from .config import ROOT, expected_copies, get_sample, sample_sex
from .genotype import (
    MISREAD_REGIONS,
    PARALOG_REGIONS,
    genotype_sites_from,
    misread_region,
    paralog_region,
)
from .queries import _rows, has_table

PANEL_PATH = ROOT / "panels" / "carrier_screening.yaml"
REPEATS_PANEL = ROOT / "panels" / "repeats.yaml"
TABLE = "carrier_screen"
METHOD_VERSION = "carrier v1"
ACMG_COUNTS = {"autosomal_recessive": 97, "x_linked": 16, "total": 113}  # Gregg et al. 2021, Tier 3

MIN_ASSESSABLE = 0.5  # share of coding bases that must be callable before "nothing found" can be said
GOOD_COVERAGE = 0.9  # the share candidates.gene_set_coverage reports genes under
COMMON_RECESSIVE = 0.05  # screen.COMMON_AF_RECESSIVE: a review row above it is not a note

STATUSES = ["carrier", "see_findings", "unclear", "none_found", "not_assessable"]
STATUS_MEANING = {
    "carrier": "one copy of a pathogenic or likely pathogenic allele (X-linked: in a woman), or a read module's "
               "carrier result: no expected effect on the person's own health; matters for children when the "
               "partner carries a variant in the same gene (X-linked: for sons)",
    "see_findings": "not a carrier result: a pattern that may affect the person (both copies, two variants with "
                    "unknown phase, a man's only X copy, a dominant reading); read it on the clinical findings",
    "unclear": "something was seen that cannot be read as carrier or as nothing (low-quality call, a call in "
               "sequence nearly identical to another copy, sex not registered, an unsized repeat allele, a deletion "
               "of whole exons, a CYP21A2 carrier pattern read from the reads: a hint only)",
    "none_found": "no known pathogenic variant found in what could be assessed (see coverage and not_seen); lowers "
                  "the chance of being a carrier, never removes it",
    "not_assessable": "the gene cannot be read from this data; never a negative",
}  # fmt: skip

# Genes whose answer belongs to a read-based module, and the command that writes it.
MODULE_OF = {"SMN1": "smn", "HBA1": "hba", "HBA2": "hba", "GBA1": "gba1", "CYP21A2": "cyp21a2", "FMR1": "repeats",
             "FXN": "repeats", "AFF2": "repeats"}
MODULE_COMMAND = {"smn": "genomemo reads smn", "hba": "genomemo reads hba", "gba1": "genomemo reads gba1",
                  "cyp21a2": "genomemo reads cyp21a2", "repeats": "genomemo reads repeats"}  # fmt: skip
MODULE_TABLES = ("smn", "hba", "gba1", "cyp21a2")  # one row per sample each; `repeats` has one per locus
# The read module reads the copy number or the repeat; the VCF still sees small variants in these genes.
VCF_ALSO_COUNTS = {"HBA1", "HBA2", "GBA1", "FXN", "AFF2"}
# Small-variant calls that rest on reads which may belong to a near-identical copy, beyond PARALOG_REGIONS.
VCF_UNRELIABLE_GENES = {"SMN1": "SMN2"}
# A near-identical copy over the whole gene and no read-based caller in this project: none since `cyp21a2`
# (2026-12-09). The pattern no_caller stays readable for rows written before that.
NO_CALLER: dict[str, str] = {}
# The module reads a list of sites only, and a VCF call in the gene may rest on the pseudogene's reads: such a call
# stays unclear whether or not the module ran (elsewhere the module's answer makes it a note).
VCF_CALL_STAYS_UNCLEAR = {"CYP21A2"}
GROUP = {"HBA1": "alpha_globin", "HBA2": "alpha_globin"}
# A blind spot of one gene that is worded with its own numbers (NOT_SEEN; rules: module docstring).
GENE_NOT_SEEN = {"F8": "f8_inversions", "RPGR": "rpgr_orf15"}
# The most common cause of the gene's severe disease is out of sight: "nothing found" is a hint whatever the coverage.
MAIN_CAUSE_NOT_SEEN = {"F8"}

# Exon-level copy number (`genomemo reads exons`): the genes outside its scope (reads/exoncnv.NOT_READ).
# CFTR's 5T tract counted in the reads (`genomemo reads cftr-tract`): a note on CFTR's row, never a status of its own
TRACT_TABLE = "cftr_tract"
TRACT_GENE = "CFTR"
TRACT_REF = "chr7:117548607-117548635"
TRACT_COMMAND = "genomemo reads cftr-tract"
EXON_TABLE = "exon_copies"
EXON_COMMAND = "genomemo reads exons"
EXON_NOT_READ = {"SMN1", "HBA1", "HBA2", "GBA1", "CYP21A2"}
EXON_PATTERNS = {"exon_deletion_seen", "exon_deletion_and_variant"}

CARRIER_PATTERNS = {"carrier", "two_variants_in_cis", "over_alpha_plus_deletion"}
AFFECTED_PATTERNS = {"biallelic", "two_variants_phase_unknown", "two_variants_in_trans", "over_alpha0_deletion",
                     "dominant", "dominant_or_recessive", "semidominant",
                     "x_linked_het", "x_linked_hom", "hemizygous"}  # fmt: skip
NOT_PLP_SIGS = {"risk", "protective", "drug_response"}
LEAD_TIERS = ("lead", "look", "carrier")

NOT_SEEN = {
    "copy_number": "deletions or duplications of exons or of the whole gene: not in a small-variant VCF",
    "copy_number_partly": "deletions or duplications: only partly, as leads from the provider's SV files (300 bases "
                          "or more; short reads find about half of real deletions); a missing record is not 'no deletion'",
    "copy_number_exons": "deletions and duplications of whole exons were read from read depth: most changes of two "
                         "or more exons are found, a single exon seldom; changes inside an exon, unread exons and "
                         "where an extra copy sits are not seen",
    "exon_cnv_dmd": "DMD: much of what causes Duchenne and Becker muscular dystrophy is deletion or duplication of "
                    "whole exons, the kind of change this data sees least",
    "exon_cnv_dmd_read": "DMD: much of what causes Duchenne and Becker muscular dystrophy is deletion or duplication "
                         "of whole exons; read depth finds most changes of two or more exons and seldom a single one",
    "copy_number_read": "copy number read from the reads by the module; small variants inside the gene are not "
                        "covered by it",
    "rare_deletions": "deletions other than the types the module assesses, and a deletion on one chromosome with a "
                      "triplication on the other",
    "repeat_expansion": "the repeat expansion that causes most of this condition: only the read module (genomemo "
                        "reads repeats) sizes it",
    "repeat_sizing": "a long expansion cannot be sized from short reads (an allele longer than a read is 'at "
                     "least N'), and one can be missed outright",
    "repeat_not_assessed": "the repeat expansion behind this condition is not assessed: no size ranges were read "
                           "from a source (panels/repeats.yaml)",
    "near_identical_copy": "part of the gene is nearly identical to another copy (pseudogene): short reads cannot "
                           "always tell them apart",
    "f8_inversions": "F8: the intron 22 and intron 1 inversions, the two most common causes of severe haemophilia A, "
                     "arise between copies of a repeat longer than a read pair and change no copy number: not seen",
    "rpgr_orf15": "RPGR: most disease-causing variants lie in exon ORF15, whose repetitive middle short reads often "
                  "misread: that stretch is never read as reference and counts as not assessed",
    "cyp21a2_limits": "CYP21A2 was read from the reads (copy number, and a list of known variants as leads): two intact "
                      "copies on one chromosome with none on the other, variants outside the list, and variants in the "
                      "last third of the gene, where no base tells it from the pseudogene, are not seen",
    "hard_to_map": "part of the coding sequence lies where short reads cannot be placed with certainty",
    "deep_intronic": "deep intronic and regulatory variants",
    "unclassified": "variants ClinVar does not classify as pathogenic (only as leads, never a carrier result)",
    "rearrangements": "inversions and other rearrangements",
    "sex_unknown": "sex not registered: what a variant on chrX would mean cannot be said",
}  # fmt: skip


class PanelError(ValueError):
    """The carrier-screening panel file is malformed or does not match the list it claims to be."""


@dataclass(frozen=True)
class Gene:
    symbol: str
    paper_symbol: str
    table: int
    inheritance: str  # AR | XL
    omim_gene: int | None
    omim_phenotypes: tuple[int, ...]
    conditions: tuple[str, ...]
    condition_zh: str
    paper_frequency: dict[str, Any] | None = None


@dataclass(frozen=True)
class Panel:
    version: str
    source: dict[str, Any]
    counts: dict[str, int]
    genes: tuple[Gene, ...] = field(default_factory=tuple)

    def by_symbol(self) -> dict[str, Gene]:
        return {g.symbol: g for g in self.genes}


# --------------------------------------------------------------------------- the panel


def load_panel(path: Path | None = None, lang: str | None = None) -> Panel:
    """Read and check the panel (default PANEL_PATH): the counts it states match its genes (AR in Tables 1-5, XL in
    Table 6), every gene once, every field present. `check_acmg` and `check_against_genes` are the checks against
    the paper's numbers and the lake.

    `lang` (default: the language of the current request): in English panels/en/carrier_screening.yaml is laid over
    the checked Chinese file, matched by `symbol` (`i18n.localise`), so `condition_zh` holds the English
    name where the English file has one and the Chinese one elsewhere; an English file that adds a gene or a key, or
    changes anything but text, is a PanelError. The run (`run_carrier`) always reads the Chinese file: the table
    stores the Chinese name, and the page puts the English one in at read time (`carrier_plain.compose`)."""
    path = Path(path or PANEL_PATH)
    raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    panel = _parse_panel(raw, path)  # the Chinese file, checked as it always was
    english = i18n.localise(path, raw, lang, PanelError)
    return panel if english is raw else _parse_panel(english, path)


def _parse_panel(raw: dict[str, Any], path: Path) -> Panel:
    if raw.get("schema") != 1:
        raise PanelError(f"{path}: schema must be 1")
    genes: list[Gene] = []
    for i, g in enumerate(raw.get("genes") or []):
        missing = [k for k in ("symbol", "table", "inheritance", "conditions", "condition_zh") if not g.get(k)]
        if missing:
            raise PanelError(f"{path}: gene #{i + 1} lacks {', '.join(missing)}")
        table, inh = int(g["table"]), str(g["inheritance"])
        if inh not in ("AR", "XL") or (inh == "XL") != (table == 6) or not 1 <= table <= 6:
            raise PanelError(f"{path}: {g['symbol']}: table {table} with inheritance {inh} (Tables 1-5 are AR, 6 XL)")
        genes.append(Gene(
            symbol=str(g["symbol"]), paper_symbol=str(g.get("paper_symbol") or g["symbol"]), table=table,
            inheritance=inh, omim_gene=g.get("omim_gene"), omim_phenotypes=tuple(g.get("omim_phenotypes") or ()),
            conditions=tuple(g["conditions"]), condition_zh=str(g["condition_zh"]), paper_frequency=g.get("paper_frequency"),
        ))  # fmt: skip
    symbols = [g.symbol for g in genes]
    dupes = sorted({s for s in symbols if symbols.count(s) > 1})
    if dupes:
        raise PanelError(f"{path}: listed more than once: {', '.join(dupes)}")
    counts = dict(raw.get("counts") or {})
    have = {"autosomal_recessive": sum(g.inheritance == "AR" for g in genes),
            "x_linked": sum(g.inheritance == "XL" for g in genes), "total": len(genes)}  # fmt: skip
    if counts != have:
        raise PanelError(f"{path}: the file states {counts} but lists {have}")
    return Panel(version=str(raw.get("version") or ""), source=dict(raw.get("source") or {}), counts=have,
                 genes=tuple(genes))  # fmt: skip


def check_acmg(panel: Panel) -> None:
    """The ACMG Tier 3 list is 97 autosomal recessive and 16 X-linked genes (the paper's own text)."""
    if panel.counts != ACMG_COUNTS:
        raise PanelError(f"the ACMG Tier 3 list is {ACMG_COUNTS}; the panel lists {panel.counts}")


def check_against_genes(con, panel: Panel) -> list[str]:
    """Problems with the panel against the `genes` table: a symbol it does not hold, an X-linked gene off chrX or
    an autosomal recessive one on it, a gene without a canonical transcript with coding exons."""
    if not has_table(con, "genes"):
        return ["the genes table is missing: genomemo ingest genes"]
    rows = {r["symbol"]: r for r in _rows(con, """
        SELECT g.symbol, g.chrom, g.canonical_transcript, count(c.start_pos) AS n_cds
        FROM genes g LEFT JOIN cds c ON c.transcript_id = g.canonical_transcript
        WHERE g.symbol IN (SELECT unnest($s)) GROUP BY ALL""", {"s": [g.symbol for g in panel.genes]})}  # fmt: skip
    problems = []
    for g in panel.genes:
        r = rows.get(g.symbol)
        if r is None:
            problems.append(f"{g.symbol}: not in the genes table" + (f" (paper prints {g.paper_symbol})" if g.paper_symbol != g.symbol else ""))
        elif (r["chrom"] == "chrX") != (g.inheritance == "XL"):
            problems.append(f"{g.symbol}: {g.inheritance} but on {r['chrom']}")
        elif not r["canonical_transcript"] or not r["n_cds"]:
            problems.append(f"{g.symbol}: no canonical transcript with coding exons")
    return problems


def _repeat_genes(path: Path = REPEATS_PANEL) -> tuple[dict[str, str], set[str]]:
    """(gene -> locus id of the loci `genomemo reads repeats` sizes, genes of the loci it does not assess)."""
    raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    sized = {}
    for locus in raw.get("loci") or []:
        for gene in str(locus.get("gene") or "").split(","):
            sized.setdefault(gene.strip(), locus["id"])
    skipped = {gene.strip() for e in raw.get("not_assessed") or [] for gene in str(e.get("gene") or "").split(",")}
    return sized, skipped - set(sized)


def sensitive_repeat_genes(path: Path = REPEATS_PANEL) -> set[str]:
    """Genes of the loci panels/repeats.yaml marks sensitive (FMR1 among the list genes)."""
    raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    return {gene.strip() for locus in raw.get("loci") or [] if locus.get("sensitive")
            for gene in str(locus.get("gene") or "").split(",")}  # fmt: skip


# --------------------------------------------------------------------------- coverage


def _merge(iv: list[tuple[int, int]]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def _overlap_bp(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> int:
    """Bases of merged intervals `a` inside merged intervals `b` (both closed)."""
    total, j = 0, 0
    for s, e in a:
        while j < len(b) and b[j][1] < s:
            j += 1
        k = j
        while k < len(b) and b[k][0] <= e:
            total += max(0, min(e, b[k][1]) - max(s, b[k][0]) + 1)
            k += 1
    return total


def coverage(con, sample: str, symbols: list[str]) -> dict[str, dict[str, Any]]:
    """Per gene: coding bases of the canonical transcript, how many are callable and how many lie in a hard-to-map
    stretch; ClinVar P/LP sites (all, >= 2 stars) and how many have a known genotype for the sample."""
    cds = _rows(con, """
        SELECT g.symbol, c.chrom, c.start_pos, c.end_pos FROM genes g
        JOIN cds c ON c.transcript_id = g.canonical_transcript
        WHERE g.symbol IN (SELECT unnest($s))""", {"s": symbols})  # fmt: skip
    per: dict[str, dict[str, Any]] = {s: {"chrom": None, "cds": []} for s in symbols}
    for r in cds:
        per[r["symbol"]]["chrom"] = r["chrom"]
        per[r["symbol"]]["cds"].append((r["start_pos"], r["end_pos"]))
    con.execute("CREATE OR REPLACE TEMP TABLE _carrier_spans (symbol VARCHAR, chrom VARCHAR, lo INTEGER, hi INTEGER)")
    con.executemany("INSERT INTO _carrier_spans VALUES (?, ?, ?, ?)",
                    [(s, p["chrom"], min(a for a, _ in p["cds"]), max(b for _, b in p["cds"]))
                     for s, p in per.items() if p["cds"]])  # fmt: skip

    def intervals(table: str, where: str, params: dict[str, Any], kind: bool = False) -> dict[str, list]:
        out: dict[str, list] = {}
        if not has_table(con, table):
            return out
        rows = con.execute(f"""
            SELECT s.symbol, t.start_pos, t.end_pos{', t.kind' if kind else ''} FROM {table} t
            JOIN _carrier_spans s ON t.chrom = s.chrom AND t.start_pos <= s.hi AND t.end_pos >= s.lo
            {where}""", params).fetchall()  # fmt: skip
        for row in rows:
            out.setdefault(row[0], []).append(row[1:])
        return out

    has_callable = has_table(con, "callable") and bool(
        con.execute("SELECT count(*) FROM callable WHERE sample = ?", [sample]).fetchone()[0])
    chroms = ({r[0] for r in con.execute("SELECT DISTINCT chrom FROM callable WHERE sample = ?", [sample]).fetchall()}
              if has_callable else set())  # fmt: skip
    callable_iv = intervals("callable", "WHERE t.sample = $sample", {"sample": sample}) if has_callable else {}
    hard_iv = intervals("hard_to_map", "", {}, kind=True)
    sites = _plp_site_status(con, sample, symbols)
    out = {}
    for s, p in per.items():
        cds_m = _merge(p["cds"])
        cds_bp = sum(e - b + 1 for b, e in cds_m)
        cal_m = _merge([tuple(x) for x in callable_iv.get(s, [])])
        cal = _overlap_bp(cds_m, cal_m) if has_callable else 0
        for c, a, b, gene, _ in MISREAD_REGIONS:  # a missing record there is unknown: not callable for this purpose
            if has_callable and gene == s and c == p["chrom"]:
                cal -= _overlap_bp(_merge([(max(x, a), min(y, b)) for x, y in cds_m if x <= b and y >= a]), cal_m)
        hard_rows = hard_iv.get(s, [])
        hard = _overlap_bp(cds_m, _merge([(a, b) for a, b, _ in hard_rows]))
        kinds = sorted({k for a, b, k in hard_rows if _overlap_bp(cds_m, [(a, b)])})
        n = sites.get(s, {})
        out[s] = {
            "chrom": p["chrom"], "cds_start": cds_m[0][0] if cds_m else None, "cds_bp": cds_bp, "cds_callable_bp": cal,
            "cds_callable_share": round(cal / cds_bp, 4) if cds_bp and has_callable else None,
            "cds_hard_to_map_share": round(hard / cds_bp, 4) if cds_bp and has_table(con, "hard_to_map") else None,
            "hard_to_map_kinds": kinds,
            "plp_sites": n.get("all", 0), "plp_sites_assessable": n.get("all_known", 0),
            "plp2_sites": n.get("two", 0), "plp2_sites_assessable": n.get("two_known", 0),
            "has_callable": has_callable, "chrom_has_callable": p["chrom"] in chroms,
        }  # fmt: skip
    con.execute("DROP TABLE IF EXISTS _carrier_spans")
    return out


def _plp_site_status(con, sample: str, symbols: list[str]) -> dict[str, dict[str, int]]:
    """ClinVar P/LP sites of each gene and how many have a known genotype (`genotype_sites_from`)."""
    if not has_table(con, "clinvar") or not has_table(con, "calls"):
        return {}
    quoted = ", ".join("'" + s.replace("'", "''") + "'" for s in symbols)
    res = genotype_sites_from(con, sample, f"""
        SELECT (row_number() OVER (ORDER BY chrom, pos, ref, alt))::INTEGER AS idx,
               gene || '|' || CAST(coalesce(stars, 0) AS VARCHAR) AS site_id, chrom, pos, ref, alt
        FROM (SELECT DISTINCT gene, stars, chrom, pos, ref, alt FROM clinvar
              WHERE is_plp AND gene IN ({quoted}) AND chrom <> 'chrM')""")  # fmt: skip
    out: dict[str, dict[str, int]] = {}
    for r in res:
        gene, stars = r["site_id"].rsplit("|", 1)
        n = out.setdefault(gene, {"all": 0, "all_known": 0, "two": 0, "two_known": 0})
        known = r["status"] != "unknown"
        n["all"] += 1
        n["all_known"] += known
        if int(stars) >= 2:
            n["two"] += 1
            n["two_known"] += known
    return out


def coverage_level(cov: dict[str, Any]) -> str:
    """good | partial | poor (below MIN_ASSESSABLE) | none (no callable data for the gene)."""
    share = cov.get("cds_callable_share")
    if not cov.get("has_callable") or not cov.get("chrom_has_callable") or share is None:
        return "none"
    if share < MIN_ASSESSABLE:
        return "poor"
    two = cov.get("plp2_sites") or 0
    two_ok = not two or (cov.get("plp2_sites_assessable") or 0) / two >= GOOD_COVERAGE
    return "good" if share >= GOOD_COVERAGE and two_ok else "partial"


# --------------------------------------------------------------------------- reading the evidence


def _key(r: dict[str, Any]) -> str:
    return f"{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}"


def vcf_role(row: dict[str, Any], gene: Gene, sex: str | None, module_ran: bool) -> tuple[str, str, list[str]] | None:
    """What one `findings` row says about the gene: (role, pattern, reasons) with role carrier | affected | unclear |
    note, or None when it says nothing (risk entries, a common review row)."""
    if row.get("sig") in NOT_PLP_SIGS:
        return None
    tier, pattern, zyg = row.get("tier"), row.get("pattern"), row.get("zygosity")
    # a listed mild allele (panels/mild_alleles.yaml), or the gene's other variant beside one: the level is the
    # screen's, and the reason lets the page say that this is not the usual carrier or two-variant result
    reasons: list[str] = ["mild_allele"] if row.get("mild_allele") or row.get("mild_partner") else []
    if tier == "review":
        af = row.get("af_max")
        if af is not None and af > COMMON_RECESSIVE:
            return None
        return "note", "review", ["review_row"]
    if row.get("mild_evidence") == "differ":  # the VCF and the count in the reads disagree on CFTR's 5T tract
        return "unclear", "tract_routes_differ", [*reasons, "tract_routes_differ"]
    # The screen sets a call aside (tier check) for its quality, or for where it lies (screen.py, "placement"). In a
    # stretch with a near-identical copy or one that short reads misread, the rules at the end word it, whatever
    # the call's quality: there the read module answers, or the call is unclear for that reason.
    placed = paralog_region(row["chrom"], row["pos"], len(row["ref"])) or misread_region(
        row["chrom"], row["pos"], len(row["ref"]))  # fmt: skip
    if tier == "check" and not placed:
        return "unclear", "low_quality_call", ["low_quality_call"]
    if tier not in ("act", "look", "carrier", "check"):
        return None
    if gene.inheritance == "XL":
        if sex not in ("male", "female"):
            role, pattern_out = "unclear", "sex_unknown"
            reasons.append("sex_unknown")
        elif sex == "male":
            role, pattern_out = "affected", "hemizygous"
        else:
            role, pattern_out = ("affected", "biallelic") if zyg in ("hom", "hemi") else ("carrier", "x_linked_carrier")
    elif pattern in CARRIER_PATTERNS:
        role, pattern_out = "carrier", pattern
    elif pattern in AFFECTED_PATTERNS:
        role, pattern_out = "affected", pattern
    else:  # unknown_inheritance: the list says recessive
        role, pattern_out = ("affected", "biallelic") if zyg in ("hom", "hemi") else ("carrier", "carrier")
        reasons.append("inheritance_from_list")
    near = paralog_region(row["chrom"], row["pos"], len(row["ref"])) or (
        (gene.symbol, VCF_UNRELIABLE_GENES[gene.symbol]) if gene.symbol in VCF_UNRELIABLE_GENES else None)
    if near and role in ("carrier", "affected"):
        if module_ran and gene.symbol in MODULE_OF and gene.symbol not in VCF_CALL_STAYS_UNCLEAR:
            return "note", pattern_out, ["read_module_decides"]
        return "unclear", "near_identical_copy_call", [f"near_identical_copy:{near[1]}"]
    if role in ("carrier", "affected") and misread_region(row["chrom"], row["pos"], len(row["ref"])):
        return "unclear", "misread_stretch_call", ["misread_stretch"]
    return role, pattern_out, reasons


def module_reading(module: str, row: dict[str, Any] | None, gene: Gene, sex: str | None) -> dict[str, Any] | None:
    """The read module's answer for the gene, read with the report's helpers: {role: carrier | affected | unclear |
    clear | unknown, confidence, pattern, reasons, item}. None when the module has no row for the sample."""
    if row is None:
        return None
    from . import report

    reasons: list[str] = []
    if module == "smn":
        item = report._smn_check(row)
    elif module == "hba":
        item = report._hba_check(row)
    elif module == "gba1":
        item = report._gba1_checks(row)[0]  # the Gaucher item; the Parkinson's statement is never used here
    elif module == "cyp21a2":  # every carrier reading is a lead: never role carrier or affected (docstring, "CYP21A2")
        item = report._cyp21a2_check(row)
        role, pattern, conf, why = {
            "none_seen": ("clear", "cyp21a2_none_seen", item["confidence"], []),
            "carrier_pattern": ("unclear", "cyp21a2_carrier_pattern", "hint", []),
            "no_intact_copy_pattern": ("unclear", "cyp21a2_no_intact_copy", "hint", ["may_affect_person"]),
            "cannot_tell": ("unknown", "cyp21a2_cannot_tell", "unknown", []),
        }.get(row.get("finding") if row.get("status") != "no_call" else None, ("unknown", "no_call", "unknown", []))
        return {"role": role, "confidence": conf, "pattern": pattern, "reasons": why, "item": item}
    else:
        item = report._repeat_item(row)
        if item is None:
            conf = "fairly" if row.get("status") == "called" else "hint"
            return {"role": "clear", "confidence": conf, "pattern": "no_expansion_seen", "reasons": [], "item": None}
        state = item["state"]
        expanded = row.get("expanded_alleles") or 0
        one_copy = row.get("copies") == 1 or (gene.inheritance == "XL" and sex == "male")
        terms = [str(t) for t in row.get("class_terms") or []]
        # FMR1's and AFF2's premutation is an "intermediate" class (panels/repeats.yaml): a sized one is what carrier
        # screening for the gene looks for; an unsized allele that may be one cannot be read either way.
        if state == "info" and "premutation" in terms:
            state, kind = ("finding", "premutation")
        elif state == "info" and any("premutation" in t for t in terms):
            state, kind = ("unclear", None)
        else:
            kind = "full" if state == "finding" else None
        if state == "finding" and gene.inheritance == "XL":
            if one_copy:
                role, pattern = "affected", "hemizygous"
            elif kind == "full":
                role, pattern = "affected", "full_mutation"
            else:
                role, pattern = "carrier", "premutation"
        elif state == "finding":
            role, pattern = ("affected", "expanded_alleles") if expanded >= 2 else ("carrier", "one_expanded_allele")
        elif state == "info":
            role, pattern = "clear", "intermediate_allele"
            reasons.append("intermediate_allele")
        elif state == "unclear":
            role, pattern = "unclear", "unsized_allele"
            reasons.append("unsized_allele")
        else:
            role, pattern = "unknown", "no_call"
        return {"role": role, "confidence": item["confidence"] if role != "clear" else "hint", "pattern": pattern,
                "reasons": reasons, "item": item}  # fmt: skip
    state = item["state"]
    role = {"carrier": "carrier", "finding": "affected", "clear": "clear", "unknown": "unknown"}.get(state, "unknown")
    pattern = {"smn": {"carrier": "smn1_one_copy", "affected": "smn1_zero_copies", "clear": "smn1_two_or_more"},
               "hba": {"carrier": "alpha_globin_deletion", "affected": "hbh_genotype", "clear": "no_deletion_found"},
               "gba1": {"carrier": "gba1_carrier", "affected": "gba1_two_alleles", "clear": "gba1_none_found"}}[module]
    return {"role": role, "confidence": item.get("confidence") or "unknown", "pattern": pattern.get(role, "no_call"),
            "reasons": reasons, "item": item}  # fmt: skip


def classify_gene(gene: Gene, *, sex: str | None, findings: list[dict[str, Any]], module: str | None,
                  module_row: dict[str, Any] | None, cov: dict[str, Any], leads: list[dict[str, Any]],
                  sv_state: str = "no_files", repeat_sized: bool = False, repeat_skipped: bool = False,
                  findings_ran: bool = True, locus_not_in_run: bool = False, exon_row: dict[str, Any] | None = None,
                  exon_ran: bool = False, sensitive_locus: bool = False, tract: str | None = None) -> dict[str, Any]:
    """One gene's row (rules: module docstring). `findings`: the `findings` rows of the gene (for HBA1 / HBA2, of
    the cluster), each with the report's confidence in `_confidence`; `module_row`: the module's row or None;
    `cov`: `coverage()` of the gene; `leads`: note rows from `candidates` and `sv_leads` (an `sv_leads` deletion
    carries `exon_ranks`, the coding exons it removes whole); `locus_not_in_run`: the module ran for the sample but
    has no row for the gene's locus (a `repeats` run made before the locus was added); `exon_row`: the gene's
    `exon_copies` row, `exon_ran`: whether that step ran for the sample; `sensitive_locus`: the gene's repeat locus is
    sensitive (panels/repeats.yaml); `tract` (CFTR only): what counting the 5T tract in the reads gave
    (`tract_state`), a note that changes no status."""
    reasons: list[str] = []
    evidence: list[dict[str, Any]] = []
    roles: list[tuple[str, str, str, str]] = []  # (role, pattern, source, confidence)
    module_ran = module_row is not None
    for f in findings:
        got = vcf_role(f, gene, sex, module_ran)
        if got is None:
            continue
        role, pattern, why = got
        reasons += [w for w in why if w not in reasons]
        evidence.append({"source": "findings", "ref": _key(f), "gene": f.get("gene"), "role": role, "tier": f.get("tier"),
                         "pattern": pattern, "zygosity": f.get("zygosity"), "detail": f.get("rsid")})  # fmt: skip
        if role != "note":
            roles.append((role, pattern, "findings", f.get("_confidence") or "hint"))
    if tract is not None:
        evidence.append({"source": TRACT_TABLE, "ref": TRACT_REF, "gene": gene.symbol, "role": "note", "tier": None,
                         "pattern": f"tract_{tract}", "zygosity": None, "detail": tract})  # fmt: skip
    reading = module_reading(module, module_row, gene, sex) if module else None
    if reading is not None:
        reasons += [w for w in reading["reasons"] if w not in reasons]
        evidence.append({"source": module, "ref": (module_row or {}).get("locus") or module, "gene": gene.symbol,
                         "role": reading["role"], "tier": None, "pattern": reading["pattern"],
                         "zygosity": None, "detail": (module_row or {}).get("status")})  # fmt: skip
        if reading["role"] in ("carrier", "affected", "unclear"):
            roles.append((reading["role"], reading["pattern"], module, reading["confidence"]))
    exon_status, exon_events, depth_read = _exon_state(gene.symbol, exon_row, exon_ran)
    depth_del = [e for e in exon_events if e["kind"] == "deletion" and e["level"] == "confident"]
    no_copy_left = False
    for e in exon_events:
        lost = e["kind"] == "deletion" and e["copies"] == 0
        role = "unclear" if e in depth_del else "note"
        evidence.append({"source": EXON_TABLE, "ref": _exon_span(e), "gene": gene.symbol, "role": role,
                         "tier": e["level"], "pattern": f"exon_{e['kind']}", "zygosity": None,
                         "detail": f"{e['copies']}/{e['expected']}"})  # fmt: skip
        if role == "unclear":
            roles.append(("unclear", "exon_deletion_seen", EXON_TABLE, "hint"))
            no_copy_left |= lost
            if "exon_deletion_depth" not in reasons:
                reasons.append("exon_deletion_depth")
        elif e["kind"] == "duplication" and "exon_duplication_note" not in reasons:
            reasons.append("exon_duplication_note")
        elif e["kind"] == "deletion" and "exon_weak_note" not in reasons:
            reasons.append("exon_weak_note")
    for lead in leads:
        sv_del = lead["source"] == "sv_leads" and lead.get("kind") == "DEL" and bool(lead.get("exon_ranks"))
        evidence.append({"source": lead["source"], "ref": lead["ref"], "gene": gene.symbol,
                         "role": "unclear" if sv_del else "lead", "tier": lead.get("tier"),
                         "pattern": "exon_deletion_seen" if sv_del else lead.get("pattern"),
                         "zygosity": lead.get("zygosity"), "detail": lead.get("kind")})  # fmt: skip
        if not sv_del:
            continue
        ranks_sv = sorted(lead["exon_ranks"])
        lost_all = lead.get("copies_lost") in ("both", "only")
        expected = 1 if lead.get("copies_lost") == "only" else 2
        exon_events.append({"kind": "deletion", "level": lead.get("tier"), "first_rank": ranks_sv[0],
                            "last_rank": ranks_sv[-1], "n_exons": len(ranks_sv), "ranks": ranks_sv,
                            "copies": 0 if lost_all else expected - 1, "expected": expected,
                            "whole_gene": bool(lead.get("whole_gene")), "source": "sv_leads", "ref": lead["ref"]})  # fmt: skip
        roles.append(("unclear", "exon_deletion_seen", "sv_leads", "hint"))
        no_copy_left |= lead.get("copies_lost") in ("both", "only")
        if "exon_deletion_sv" not in reasons:
            reasons.append("exon_deletion_sv")
        ranks = set(lead["exon_ranks"])
        if any(ranks & set(e["ranks"]) for e in depth_del):
            if "both_routes_agree" not in reasons:
                reasons.append("both_routes_agree")
        elif ranks & depth_read and "depth_saw_two_copies" not in reasons:
            reasons.append("depth_saw_two_copies")
    if no_copy_left and "may_affect_person" not in reasons:
        reasons.append("may_affect_person")

    level = coverage_level(cov)
    confidence = "unknown"
    affected = [r for r in roles if r[0] == "affected"]
    carriers = [r for r in roles if r[0] == "carrier"]
    unclear = [r for r in roles if r[0] == "unclear"]
    exon_del = [r for r in unclear if r[1] == "exon_deletion_seen"]
    if affected:
        status, pattern, basis, confidence = "see_findings", affected[0][1], affected[0][2], affected[0][3]
        if exon_del:
            reasons.append("exon_deletion_too")
    elif carriers and exon_del:
        # a carrier result and a deletion of exons in one gene: if both are real and on different copies, the person
        # may be affected; phase is unknown
        status, pattern, basis, confidence = "unclear", "exon_deletion_and_variant", exon_del[0][2], "hint"
        reasons.append("phase_unknown")
    elif carriers:
        sources = {r[2] for r in carriers}
        status, pattern, basis, confidence = "carrier", carriers[0][1], carriers[0][2], carriers[0][3]
        if module in sources and "findings" in sources:
            if module == "repeats":  # FXN, AFF2: a repeat and a small variant, phase unknown
                status, pattern = "see_findings", "repeat_and_small_variant"
                reasons.append("phase_unknown")
            elif gene.symbol == "GBA1":
                reasons.append("may_be_same_variant")
            elif module == "hba":
                reasons.append("read_together")
        if len({r[1] for r in carriers}) > 1 and module == "hba" and "read_together" not in reasons:
            reasons.append("read_together")
    elif unclear:
        # CYP21A2: the module's own reading names the gene's state, also beside a VCF call that stays unclear
        own = [r for r in unclear if r[2] == "cyp21a2"]
        first = exon_del[0] if exon_del else own[0] if own else unclear[0]
        status, pattern, basis, confidence = "unclear", first[1], first[2], "hint"
    elif module is not None:
        basis = module
        if reading is None:
            status, pattern = "not_assessable", "module_not_run"
            reasons.append(f"module_not_run:{module}")
            if locus_not_in_run:
                reasons.append("locus_not_in_run")
        elif reading["role"] == "unknown" and reading["pattern"] == "cyp21a2_cannot_tell":
            status, pattern = "not_assessable", "module_cannot_tell"
            reasons.append(f"module_cannot_tell:{module}")
        elif reading["role"] == "unknown":
            status, pattern = "not_assessable", "module_no_call"
            reasons.append(f"module_no_call:{module}")
        else:
            status, pattern, confidence = "none_found", reading["pattern"], reading["confidence"]
            if gene.symbol in VCF_ALSO_COUNTS and level not in ("good", "partial"):
                reasons.append("small_variants_not_assessed")
                confidence = "hint"
            elif gene.symbol in VCF_ALSO_COUNTS and level == "partial":
                confidence = "hint" if confidence == "fairly" else confidence
    elif gene.symbol in NO_CALLER:
        status, pattern, basis = "not_assessable", "no_caller", "coverage"
        reasons.append(f"no_caller:{NO_CALLER[gene.symbol]}")
    else:
        basis = "coverage"
        if not findings_ran:
            status, pattern = "not_assessable", "screen_not_run"
            reasons.append("screen_not_run")
        elif level == "none":
            status, pattern = "not_assessable", ("no_callable" if not cov.get("has_callable") else "no_data_on_chromosome")
            reasons.append(pattern)
        elif level == "poor":
            status, pattern = "not_assessable", "low_coverage"
            reasons.append("low_coverage")
        else:
            status, pattern, confidence = "none_found", "nothing_found", "fairly" if level == "good" else "hint"
    if gene.inheritance == "XL" and sex not in ("male", "female") and "sex_unknown" not in reasons:
        reasons.append("sex_unknown")
        if status == "none_found":
            confidence = "hint"
    if gene.inheritance == "XL" and sex == "male" and status == "none_found":
        reasons.append("one_x_copy")
    if status == "none_found" and gene.symbol in MAIN_CAUSE_NOT_SEEN:
        reasons.append("main_cause_not_seen")
        confidence = "hint"

    not_seen = []
    cn_module = gene.symbol in ("SMN1", "HBA1", "HBA2") and module_ran
    if cn_module:
        not_seen.append("copy_number_read" if gene.symbol == "SMN1" else "rare_deletions")
    elif module == "cyp21a2" and module_ran:
        not_seen.append("cyp21a2_limits")
    elif exon_status in ("called", "low_confidence"):
        not_seen.append("copy_number_exons")
    else:
        not_seen.append("copy_number_partly" if sv_state == "ok" else "copy_number")
    if gene.symbol == "DMD":
        not_seen.append("exon_cnv_dmd_read" if exon_status in ("called", "low_confidence") else "exon_cnv_dmd")
    if repeat_sized:
        not_seen.append("repeat_sizing" if module_ran else "repeat_expansion")
    if repeat_skipped:
        not_seen.append("repeat_not_assessed")
    near = gene.symbol in {g for *_, g, _ in PARALOG_REGIONS} or gene.symbol in _blind_spot_genes()
    if near:
        not_seen.append("near_identical_copy")
    if gene.symbol in GENE_NOT_SEEN:
        not_seen.append(GENE_NOT_SEEN[gene.symbol])
    if (cov.get("cds_hard_to_map_share") or 0) > 0:
        not_seen.append("hard_to_map")
    not_seen += ["deep_intronic", "unclassified", "rearrangements"]
    if gene.inheritance == "XL" and sex not in ("male", "female"):
        not_seen.append("sex_unknown")
    # copies of the gene this person has (a man: one, outside the pseudo-autosomal regions; sex unknown: None)
    copies = (expected_copies(sex, cov.get("chrom") or "chrX", cov.get("cds_start") or 50_000_000)
              if gene.inheritance == "XL" else 2)
    sensitive = bool(module == "repeats" and module_row is not None and module_row.get("sensitive")) or bool(
        sensitive_locus and exon_ran)
    return {
        "gene": gene.symbol, "paper_symbol": gene.paper_symbol, "table_no": gene.table, "inheritance": gene.inheritance,
        "conditions": list(gene.conditions), "condition_zh": gene.condition_zh, "omim_gene": gene.omim_gene,
        "group": GROUP.get(gene.symbol, gene.symbol),
        "status": status, "pattern": pattern, "basis": basis, "confidence": confidence, "reasons": reasons,
        "sensitive": sensitive, "sex": sex, "copies": copies,
        "module": module, "module_status": (module_row or {}).get("status") if module else None,
        "evidence": evidence, "n_leads": len(leads),
        **{k: cov.get(k) for k in ("cds_bp", "cds_callable_bp", "cds_callable_share", "cds_hard_to_map_share",
                                    "plp_sites", "plp_sites_assessable", "plp2_sites", "plp2_sites_assessable")},
        "hard_to_map_kinds": list(cov.get("hard_to_map_kinds") or []),
        "coverage_level": level, "not_seen": not_seen,
        "exon_status": exon_status, "exons_read": (exon_row or {}).get("n_read") if exon_row else None,
        "exons_total": (exon_row or {}).get("n_exons") if exon_row else None,
        "exon_reasons": list((exon_row or {}).get("reasons") or []), "exon_events": exon_events,
    }  # fmt: skip


def _exon_state(symbol: str, row: dict[str, Any] | None, ran: bool) -> tuple[str, list[dict[str, Any]], set[int]]:
    """(exon_status, reported events, ranks of the exons depth read) of one gene's `exon_copies` row."""
    if symbol in EXON_NOT_READ:
        return "not_read", [], set()
    if not ran or row is None:
        return "not_run", [], set()
    status = str(row.get("status") or "no_call")
    if status == "no_call":
        return status, [], set()
    events = [{k: s.get(k) for k in EXON_EVENT_KEYS} for s in row.get("segments") or []]
    for e in events:
        e["ranks"] = [int(x) for x in e.get("ranks") or []]
        e["source"], e["ref"] = EXON_TABLE, None
    ranks, ratios = row.get("exon_ranks") or [], row.get("exon_ratios") or []
    return status, events, {int(r) for r, x in zip(ranks, ratios) if x is not None}


def _exon_span(e: dict[str, Any]) -> str:
    a, b = e["first_rank"], e["last_rank"]
    return f"exon {a}" if a == b else f"exons {a}-{b}"


def _blind_spot_genes() -> set[str]:
    from .candidates import BLIND_SPOT_GENES

    return set(BLIND_SPOT_GENES)


# --------------------------------------------------------------------------- gathering and running


def _findings_rows(con, sample: str, symbols: list[str]) -> list[dict[str, Any]]:
    if not has_table(con, "findings"):
        return []
    cols = {r[0] for r in con.execute("DESCRIBE findings").fetchall()}
    if "gene" not in cols:  # a sample whose screen found nothing writes an empty table
        return []
    return _rows(con, "SELECT * FROM findings WHERE sample = $s AND gene IN (SELECT unnest($g))",
                 {"s": sample, "g": symbols})  # fmt: skip


def _with_confidence(con, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """The report's confidence for each trusted row, so a gene's status is as sure as the report says."""
    from . import report

    per_gene: dict[str, int] = {}
    for r in rows:
        if r.get("tier") in ("act", "look", "carrier"):
            per_gene[r["gene"]] = per_gene.get(r["gene"], 0) + 1
    for r in rows:
        if r.get("tier") in ("act", "look", "carrier") and r.get("sig") not in NOT_PLP_SIGS:
            r["_confidence"] = report._finding_item(dict(r), r.get("n_plp_in_gene") or per_gene.get(r["gene"], 1))["confidence"]
    return rows


def _module_rows(con, sample: str) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for table in MODULE_TABLES:
        if has_table(con, table):
            rows = _rows(con, f'SELECT * FROM "{table}" WHERE sample = ?', [sample])
            out[table] = rows[0] if rows else None
    if has_table(con, "repeats"):
        out["repeats"] = {r["locus"]: r for r in _rows(con, "SELECT * FROM repeats WHERE sample = ?", [sample])} or None
    return out


def _lead_rows(con, sample: str, symbols: list[str]) -> dict[str, list[dict[str, Any]]]:
    out: dict[str, list[dict[str, Any]]] = {}
    if has_table(con, "candidates"):
        cols = {r[0] for r in con.execute("DESCRIBE candidates").fetchall()}
        if "gene" in cols:
            for r in _rows(con, """SELECT gene, chrom, pos, ref, alt, tier, pattern, kind, zygosity FROM candidates
                                   WHERE sample = $s AND gene IN (SELECT unnest($g)) AND tier IN ('lead', 'look', 'carrier')""",
                           {"s": sample, "g": symbols}):  # fmt: skip
                out.setdefault(r["gene"], []).append({"source": "candidates", "ref": _key(r), "tier": r["tier"],
                                                      "pattern": r["pattern"], "kind": r["kind"], "zygosity": r["zygosity"]})
    if has_table(con, "sv_leads"):
        cols = {r[0] for r in con.execute("DESCRIBE sv_leads").fetchall()}
        if "gene_calls" in cols:
            rows = _rows(con, """SELECT sv_id, svtype, zygosity, copies_lost, chrom, start_pos, end_pos, c.gene, c.tier,
                                        c.pattern
                                 FROM (SELECT *, unnest(gene_calls) AS c FROM sv_leads WHERE sample = $s)
                                 WHERE c.gene IN (SELECT unnest($g)) AND c.tier IN ('lead', 'look', 'carrier')""",
                         {"s": sample, "g": symbols})  # fmt: skip
            exons = coding_exons(con, sorted({r["gene"] for r in rows if r["svtype"] == "DEL"})) if rows else {}
            for r in rows:
                whole = sorted(k for k, a, b in exons.get(r["gene"], [])
                               if r["svtype"] == "DEL" and r["chrom"] is not None and r["start_pos"] <= a and b <= r["end_pos"])  # fmt: skip
                out.setdefault(r["gene"], []).append({"source": "sv_leads", "ref": r["sv_id"], "tier": r["tier"],
                                                      "pattern": r["pattern"], "kind": r["svtype"], "zygosity": r["zygosity"],
                                                      "copies_lost": r["copies_lost"], "exon_ranks": whole,
                                                      "whole_gene": bool(whole) and len(whole) == len(exons.get(r["gene"], []))})  # fmt: skip
    return out


def coding_exons(con, symbols: list[str]) -> dict[str, list[tuple[int, int, int]]]:
    """Per gene, the coding exons of its canonical transcript as (rank on the gene's strand, start, end), the
    numbering `exon_copies` uses."""
    if not symbols or not has_table(con, "cds") or not has_table(con, "genes"):
        return {}
    strand_sql = ("(SELECT t.strand FROM transcripts t WHERE t.transcript_id = g.canonical_transcript LIMIT 1)"
                  if has_table(con, "transcripts") else "'+'")  # fmt: skip
    rows = con.execute(f"""
        SELECT g.symbol, c.start_pos, c.end_pos, {strand_sql} AS strand FROM genes g
        JOIN cds c ON c.transcript_id = g.canonical_transcript
        WHERE g.symbol IN (SELECT unnest($s)) ORDER BY g.symbol, c.start_pos""", {"s": symbols}).fetchall()  # fmt: skip
    per: dict[str, list[tuple[int, int]]] = {}
    strand: dict[str, str] = {}
    for sym, a, b, st in rows:
        per.setdefault(sym, []).append((int(a), int(b)))
        strand[sym] = str(st)
    out = {}
    for sym, iv in per.items():
        order = list(reversed(iv)) if strand[sym] in ("-", "-1") else iv
        out[sym] = [(k, a, b) for k, (a, b) in enumerate(order, 1)]
    return out


def tract_state(con, sample: str) -> str:
    """What counting CFTR's 5T tract in the reads gave (`cftr_tract`): listed (a listed 5T allele) | none_listed |
    no_call | not_run."""
    if not has_table(con, TRACT_TABLE):
        return "not_run"
    rows = _rows(con, f"SELECT status, listed FROM {TRACT_TABLE} WHERE sample = ?", [sample])
    if not rows:
        return "not_run"
    if rows[0]["status"] != "called":
        return "no_call"
    return "listed" if rows[0]["listed"] else "none_listed"


def _exon_rows(con, sample: str) -> tuple[bool, dict[str, dict[str, Any]]]:
    """(whether `genomemo reads exons` ran for the sample, its `exon_copies` rows by gene)."""
    if not _source_ran(con, f"{EXON_TABLE}_{sample}") or not has_table(con, EXON_TABLE):
        return False, {}
    return True, {r["gene"]: r for r in _rows(con, f"SELECT * FROM {EXON_TABLE} WHERE sample = ?", [sample])}


def _source_ran(con, name: str) -> bool:
    return has_table(con, "sources") and bool(con.execute("SELECT count(*) FROM sources WHERE name = ?", [name]).fetchone()[0])


def sv_state(con, sample: str) -> str:
    """ok when the provider's SV files were imported and read for leads; otherwise what is missing."""
    from .sv_leads import has_imported

    if not has_imported(con, sample):
        return "no_files"
    return "ok" if _source_ran(con, f"sv_leads_{sample}") else "not_read"


def evaluate(con, sample: str, panel: Panel, sex: str | None) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Every gene's row, and what the run read (inputs present, counts)."""
    symbols = [g.symbol for g in panel.genes]
    findings = _with_confidence(con, _findings_rows(con, sample, symbols))
    modules = _module_rows(con, sample)
    leads = _lead_rows(con, sample, symbols)
    cov = coverage(con, sample, symbols)
    sv = sv_state(con, sample)
    sized, skipped = _repeat_genes()
    sensitive_genes = sensitive_repeat_genes()
    findings_ran = _source_ran(con, f"findings_{sample}")
    exon_ran, exon_rows = _exon_rows(con, sample)
    tract = tract_state(con, sample)
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for f in findings:
        by_gene.setdefault(GROUP.get(f["gene"], f["gene"]), []).append(f)
    rows = []
    for g in panel.genes:
        module = MODULE_OF.get(g.symbol)
        stale = False
        if module == "repeats":
            locus = sized.get(g.symbol)
            mrow = (modules.get("repeats") or {}).get(locus) if locus else None
            stale = mrow is None and modules.get("repeats") is not None
        else:
            mrow = modules.get(module) if module else None
        rows.append(classify_gene(
            g, sex=sex, findings=by_gene.get(GROUP.get(g.symbol, g.symbol), []), module=module, module_row=mrow,
            cov=cov.get(g.symbol, {}), leads=leads.get(g.symbol, []), sv_state=sv,
            repeat_sized=g.symbol in sized, repeat_skipped=g.symbol in skipped, findings_ran=findings_ran,
            locus_not_in_run=stale, exon_row=exon_rows.get(g.symbol), exon_ran=exon_ran,
            sensitive_locus=g.symbol in sensitive_genes, tract=tract if g.symbol == TRACT_GENE else None))  # fmt: skip
    inputs = {"findings": findings_ran, "candidates": _source_ran(con, f"candidates_{sample}"), "sv": sv,
              "exon_copies": exon_ran, TRACT_TABLE: tract != "not_run",
              **{m: modules.get(m) is not None for m in (*MODULE_TABLES, "repeats")},
              "callable": any(c.get("has_callable") for c in cov.values()), "hard_to_map": has_table(con, "hard_to_map")}  # fmt: skip
    return rows, inputs


EXON_EVENT_KEYS = ("kind", "level", "first_rank", "last_rank", "n_exons", "ranks", "copies", "expected", "whole_gene")
EXON_EVENT = pa.struct([("kind", pa.string()), ("level", pa.string()), ("first_rank", pa.int32()),
                        ("last_rank", pa.int32()), ("n_exons", pa.int32()), ("ranks", pa.list_(pa.int32())),
                        ("copies", pa.int32()), ("expected", pa.int32()), ("whole_gene", pa.bool_()),
                        ("source", pa.string()), ("ref", pa.string())])  # fmt: skip
EVIDENCE = pa.struct([("source", pa.string()), ("ref", pa.string()), ("gene", pa.string()), ("role", pa.string()),
                      ("tier", pa.string()), ("pattern", pa.string()), ("zygosity", pa.string()), ("detail", pa.string())])  # fmt: skip
SCHEMA = pa.schema([
    ("gene", pa.string()), ("paper_symbol", pa.string()), ("table_no", pa.int32()), ("inheritance", pa.string()),
    ("conditions", pa.list_(pa.string())), ("condition_zh", pa.string()), ("omim_gene", pa.int32()), ("group", pa.string()),
    ("status", pa.string()), ("pattern", pa.string()), ("basis", pa.string()), ("confidence", pa.string()),
    ("reasons", pa.list_(pa.string())), ("sensitive", pa.bool_()), ("sex", pa.string()), ("copies", pa.int32()),
    ("module", pa.string()), ("module_status", pa.string()), ("evidence", pa.list_(EVIDENCE)), ("n_leads", pa.int32()),
    ("cds_bp", pa.int64()), ("cds_callable_bp", pa.int64()), ("cds_callable_share", pa.float64()),
    ("cds_hard_to_map_share", pa.float64()), ("plp_sites", pa.int32()), ("plp_sites_assessable", pa.int32()),
    ("plp2_sites", pa.int32()), ("plp2_sites_assessable", pa.int32()), ("hard_to_map_kinds", pa.list_(pa.string())),
    ("coverage_level", pa.string()), ("not_seen", pa.list_(pa.string())),
    ("exon_status", pa.string()), ("exons_read", pa.int32()), ("exons_total", pa.int32()),
    ("exon_reasons", pa.list_(pa.string())), ("exon_events", pa.list_(EXON_EVENT)),
])  # fmt: skip


def write(sample: str, rows: list[dict[str, Any]], lake: Path | None = None) -> None:
    table = pa.Table.from_pylist(rows, schema=SCHEMA) if rows else SCHEMA.empty_table()
    with staging.replacing((lake or config.LAKE) / TABLE / f"sample={sample}") as out:
        pq.write_table(table, out / f"{TABLE}.parquet", compression="zstd")


def counts(rows: list[dict[str, Any]]) -> dict[str, int]:
    """Genes per status, without the sensitive rows (a count would give their result away)."""
    return {s: sum(r["status"] == s and not r["sensitive"] for r in rows) for s in STATUSES}


def run_carrier(sample: str, panel: Panel | None = None) -> dict[str, Any]:
    """Read one sample's tables, write `carrier_screen` and record the run in `sources` (`carrier_screen_<id>`)."""
    t0 = time.time()
    if panel is None:
        panel = load_panel(lang="zh")  # the table stores the Chinese name, whatever GENOMEMO_LANG says
        check_acmg(panel)
    con = db.connect()
    problems = check_against_genes(con, panel)
    if problems:
        raise RuntimeError("The gene list does not match the genes table: " + "; ".join(problems[:5]))
    if not has_table(con, "calls") or not con.execute("SELECT count(*) FROM calls WHERE sample = ?", [sample]).fetchone()[0]:
        raise RuntimeError(f"No variant calls for {sample}: run `genomemo ingest sample {sample}` and "
                           f"`genomemo screen -s {sample}` first.")  # fmt: skip
    sex = sample_sex(sample)
    rows, inputs = evaluate(con, sample, panel, sex)
    versions = dict(con.execute(
        "SELECT name, version FROM sources WHERE name IN ('clinvar', 'ensembl_genes', 'giab_strat') OR name = $f",
        {"f": f"findings_{sample}"}).fetchall()) if has_table(con, "sources") else {}  # fmt: skip
    con.close()
    write(sample, rows)
    by_status = counts(rows)
    details = {
        "by_status": by_status, "n_genes": len(rows), "n_sensitive": sum(r["sensitive"] for r in rows),
        "by_coverage": {lvl: sum(r["coverage_level"] == lvl for r in rows) for lvl in ("good", "partial", "poor", "none")},
        "sex": sex, "inputs_present": inputs, "input_versions": versions,
        "panel": {"version": panel.version, "pmid": panel.source.get("pmid"), "counts": panel.counts},
        "rules": {"min_assessable": MIN_ASSESSABLE, "good_coverage": GOOD_COVERAGE, "common_recessive": COMMON_RECESSIVE},
        "seconds": round(time.time() - t0, 2),
    }  # fmt: skip
    db.record_source(f"{TABLE}_{sample}", "analysis", version=METHOD_VERSION, source=None, n_rows=len(rows),
                     details=details)  # fmt: skip
    return {"sample": sample, **details}


# --------------------------------------------------------------------------- reading it back


def stored(con, sample: str) -> tuple[list[dict[str, Any]], dict[str, Any]] | None:
    """(rows, run details) of `genomemo carrier run`, or None when it never ran for the sample."""
    if not _source_ran(con, f"{TABLE}_{sample}"):
        return None
    meta = con.execute("SELECT version, ingested_at, details FROM sources WHERE name = ?", [f"{TABLE}_{sample}"]).fetchone()
    details = json.loads(meta[2]) if isinstance(meta[2], str) else (meta[2] or {})
    order = {g: i for i, g in enumerate(_panel_order())}
    rows = _rows(con, f"SELECT * FROM {TABLE} WHERE sample = ?", [sample]) if has_table(con, TABLE) else []
    rows.sort(key=lambda r: order.get(r["gene"], len(order)))
    return rows, {"version": meta[0], "ingested_at": str(meta[1]), **details}


def _panel_order() -> list[str]:
    try:
        return [g.symbol for g in load_panel().genes]
    except (OSError, PanelError):
        return []


def view(con, sample: str) -> dict[str, Any]:
    """The carrier screen as the page, the report and the tools read it: summary, cards and every gene, with the
    wording composed from the same helpers as the report. `available` false when the step never ran."""
    from .carrier_plain import compose

    got = stored(con, sample)
    command = f"uv run genomemo carrier run {sample}"
    if got is None:
        return {"sample": sample, "available": False, "command": command}
    rows, run = got
    return {"sample": sample, "available": True, "command": command, "run": run, **compose(con, sample, rows, run)}


# --------------------------------------------------------------------------- command line

app = typer.Typer(add_completion=False, no_args_is_help=True,
                  help="Carrier screening gene by gene, for the ACMG Tier 3 list (panels/carrier_screening.yaml).")  # fmt: skip


@app.command("run")
def run_cmd(sample_id: str) -> None:
    """Read every gene of the list for one sample -> `carrier_screen`. Prints counts only."""
    get_sample(sample_id)
    try:
        stats = run_carrier(sample_id)
    except (RuntimeError, PanelError) as e:
        raise typer.BadParameter(str(e)) from e
    keep = ("sample", "n_genes", "by_status", "n_sensitive", "by_coverage", "inputs_present", "seconds")
    print(json.dumps({k: stats.get(k) for k in keep}, indent=2, default=str))


@app.command("validate")
def validate_cmd() -> None:
    """Check panels/carrier_screening.yaml: 97 + 16 genes, each once, each in the genes table on the right
    chromosome with coding exons."""
    panel = load_panel(lang="zh")
    check_acmg(panel)
    problems = check_against_genes(db.connect(), panel)
    try:  # the English file may change the words only
        load_panel(lang="en")
    except PanelError as e:
        problems.append(str(e))
    renamed = [f"{g.paper_symbol} -> {g.symbol}" for g in panel.genes if g.paper_symbol != g.symbol]
    print(json.dumps({"genes": panel.counts, "renamed": renamed, "problems": problems}, indent=2, ensure_ascii=False))
    if problems:
        raise typer.Exit(1)
