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
               scored where Ensembl still has it. Inframe indels, deep intronic and regulatory
               variants are not assessed. `kind` is 'lof' unless the LoF is only on a minor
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
  lead      worth bringing to a clinical geneticist: biallelic LoF in a recessive gene, or a
            single LoF in a gene where loss of one copy is an established cause, no caveat
  look      plausible but weaker: missense, phase unknown, mechanism only supported, one caveat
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
"""

from __future__ import annotations

import shutil
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
import typer

from . import db, phasing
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


def _screen_plp_hits(con, sample: str) -> list[dict[str, Any]]:
    """ClinVar P/LP alleles the screen found for this sample (not common), as possible second hits."""
    if not has_table(con, "findings"):
        return []
    cols = {r[0] for r in con.execute("DESCRIBE findings").fetchall()}
    common = "AND NOT coalesce(f.common, false)" if "common" in cols else ""
    return _rows(
        con,
        f"""
        SELECT f.chrom, f.pos, f.ref, f.alt, f.gene, f.sig, f.tier, c.zygosity, c.gt, c.phased, c.ps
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
    elif pattern in ("dominant", "dominant_or_carrier") and kind == "lof":
        level, why = lof_mechanism(hi, loeuf)
        reasons += why
        if pattern == "dominant_or_carrier":
            level = min(level, 2)
        if pattern == "dominant_or_carrier" and level == 1:
            carrier = True
            reasons.append("dominant_reading_not_supported")
    else:  # dominant / dominant_or_carrier missense, semidominant, x_linked_het
        level = 2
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
    else:
        shown = chosen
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
    }  # fmt: skip


def evaluate(rows: list[dict[str, Any]], screen_hits: list[dict[str, Any]]) -> tuple[list[dict], dict[str, int]]:
    """Apply the rules to gathered rows. Returns (candidates, excluded counts by reason)."""
    excluded: dict[str, int] = {}
    kept = []
    for r in rows:
        why = exclusion(r)
        if why:
            excluded[why] = excluded.get(why, 0) + 1
        else:
            kept.append(r)
    # Hits that can pair up in a recessive gene: candidates rare enough for a recessive reading,
    # and the screen's P/LP alleles in the same gene.
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for r in kept:
        if af_max(r) <= RARE_RECESSIVE:
            by_gene.setdefault(r["gene"], []).append({**r, "source": "candidate"})
    for h in screen_hits:
        by_gene.setdefault(h["gene"], []).append({**h, "source": "clinvar_plp"})
    out = []
    for r in kept:
        key = (r["chrom"], r["pos"], r["ref"], r["alt"])
        seen, others = {key}, []
        for o in by_gene.get(r["gene"], []):
            k = (o["chrom"], o["pos"], o["ref"], o["alt"])
            if k not in seen:
                seen.add(k)
                others.append(o)
        c = classify(r, others)
        if c is None:
            excluded["too_common"] = excluded.get("too_common", 0) + 1
            continue
        out.append(c)
    out.sort(key=lambda c: (TIER_ORDER.index(c["tier"]), c["kind"] != "lof", c["af_max"], c["gene"] or "", c["pos"]))
    return out, excluded


# --------------------------------------------------------------------------- coverage of gene sets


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
}  # fmt: skip


def _write(sample: str, rows: list[dict[str, Any]]) -> None:
    out_dir = LAKE / "candidates" / f"sample={sample}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    table = pa.Table.from_pylist(rows) if rows else pa.table({"tier": pa.array([], pa.string())})
    for name, typ in SCHEMA_HINT.items():
        if name in table.column_names and table.schema.field(name).type == pa.null():
            table = table.set_column(table.column_names.index(name), name, pa.array([None] * len(table), typ))
    pq.write_table(table, out_dir / "candidates.parquet", compression="zstd")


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
    screen_hits = _screen_plp_hits(con, sample)
    phasing.attach(con, sample, rows)
    phasing.attach(con, sample, screen_hits)
    cands, excluded = evaluate(rows, screen_hits)
    _write(sample, cands)
    by_tier = {t: sum(c["tier"] == t for c in cands) for t in TIER_ORDER}
    n_lof_alleles = len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows if r["any_lof"]})
    n_lof_canonical = len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows if r["lof_on_canonical"]})
    coverage = gene_set_coverage(con, sample)
    inputs = {t: has_table(con, t) for t in ("alphamissense", "gene_dosage", "gene_constraint", "findings", "hard_to_map")}
    versions = dict(con.execute(
        "SELECT name, version FROM sources WHERE name IN ('csq_all', 'freq', 'clinvar', 'gencc', 'alphamissense', "
        "'clingen_dosage', 'gnomad_constraint', 'giab_strat')").fetchall()) if has_table(con, "sources") else {}  # fmt: skip
    con.close()
    details = {
        "by_tier": by_tier, "excluded": excluded, "n_alleles_predicted_damaging": len({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows}),
        "n_lof_alleles_any_transcript": n_lof_alleles, "n_lof_alleles_canonical": n_lof_canonical,
        "gene_set_coverage": coverage, "inputs_present": inputs, "input_versions": versions,
        "rules": {"rare_dominant": RARE_DOMINANT, "rare_recessive": RARE_RECESSIVE, "min_gq": MIN_GQ, "min_dp": MIN_DP,
                  "loeuf_constrained": LOEUF_CONSTRAINED, "am_likely_pathogenic": AM_LIKELY_PATHOGENIC},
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
