"""Clinical screen: every ClinVar-noted variant a sample carries, sorted into what it means.

Output: lake table `findings` (per sample), one row per variant.

Rules (kept deliberately conservative and visible; each row records why it landed where it did)
  candidates   ClinVar P / LP / P+LP, "conflicting" entries where at least one submitter says
               P or LP, and risk-factor / protective / drug-response entries.
  quality      trusted when FILTER is PASS, GQ >= 30, DP >= 10 and the site is not outside the
               callable regions. Untrusted calls stay listed but drop to tier 'check'.
  copies       where the sample has one copy (a man's chrX outside the pseudo-autosomal regions,
               and chrY) the depth floor is 5 reads, and a heterozygous call there is untrusted:
               two alleles cannot both be real on one copy. A call on chrY in a woman is untrusted.
  inheritance  taken from GenCC for the variant's own condition when ClinVar's MONDO id matches
               a curated gene-disease pair, otherwise from everything curated for the gene.
  zygosity     het in a recessive-only gene = carrier. hom / hemi, or two different P/LP hets in
               the same gene, = possible biallelic. Phase is unknown without reads or parents,
               so two hets are reported as "two variants, phase not determined".
  evidence     ClinVar stars: >= 2 strong, 1 single submitter, 0 no criteria.
  frequency    the highest of gnomAD (all), gnomAD East Asian and WBBC Han. "Common" means
               above 1%, or above 5% for a recessive pattern (founder alleles are real at a few
               percent); a dominant-gene P/LP above 1e-4 is demoted, not dismissed.
  ACMG SF      the gene's v3.3 reporting rule must be met by the genotype.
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
  check     the call itself is low quality; confirm before reading anything into it
"""

from __future__ import annotations

import shutil
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from . import db
from .config import LAKE, expected_copies, sample_sex
from .genotype import copy_conflict, depth_floor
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
MIN_AN_EAS = 2000
RECESSIVE = {"AR"}
DOMINANT_LIKE = {"AD", "SD", "XL", "MT"}


def _candidates(con, sample: str) -> list[dict[str, Any]]:
    af_join, af_cols = "", "NULL::DOUBLE AS af_gnomad, NULL::DOUBLE AS af_gnomad_eas, NULL::DOUBLE AS af_wbbc"
    if has_table(con, "freq"):
        af_join = "LEFT JOIN freq g USING (chrom, pos, ref, alt)"
        # An East Asian frequency from very few chromosomes is noise, not evidence.
        af_cols = (f"g.af AS af_gnomad, CASE WHEN g.an_eas >= {MIN_AN_EAS} THEN g.af_eas END AS af_gnomad_eas, "
                   "g.af_wbbc AS af_wbbc")
    return _rows(
        con,
        f"""
        SELECT c.chrom, c.pos, c.ref, c.alt, c.vtype, c.zygosity, c.gt, c.phased, c.dp, c.gq, c.vaf, c.filter,
               c.in_callable,
               v.gene, v.genes, v.rsid, v.variation_id, v.sig, v.is_plp, v.conflicting_with_plp, v.low_penetrance,
               v.stars, v.clnsig, v.clnsigconf, v.review_status, v.conditions, v.consequence AS clinvar_consequence,
               v.af_max_legacy, {af_cols},
               q.consequence, q.impact, q.aa_change, q.dna_change, q.transcript_id,
               m.moi_set, coalesce(m.in_acmg_sf, false) AS in_acmg_sf, m.acmg_rules, m.acmg_conditions,
               (SELECT list_sort(list(DISTINCT d.moi)) FROM gene_disease d
                WHERE d.gene = v.gene AND d.moi IS NOT NULL
                  AND d.classification IN ('Definitive', 'Strong', 'Moderate', 'Supportive')
                  AND list_contains(regexp_extract_all(coalesce(v.disease_ids, ''), 'MONDO:(MONDO:[0-9]+)', 1),
                                    d.disease_id)) AS moi_condition
        FROM calls c
        JOIN clinvar v USING (chrom, pos, ref, alt)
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
        WHERE c.sample = $sample AND c.chrom <> 'chrM'
          AND (v.is_plp OR v.conflicting_with_plp OR v.sig IN ('risk', 'protective', 'drug_response'))
        ORDER BY chrom_rank(c.chrom), c.pos
        """,
        {"sample": sample},
    )


def _classify(row: dict[str, Any], n_plp_in_gene: int) -> dict[str, Any]:
    reasons: list[str] = []
    moi_source = "condition" if row["moi_condition"] else "gene"
    moi = set(row["moi_condition"] or row["moi_set"] or [])
    af = max(
        [x for x in (row["af_gnomad"], row["af_gnomad_eas"], row["af_wbbc"], row["af_max_legacy"]) if x is not None],
        default=None,
    )
    # `copies`: how many copies of this position the sample has (1 on a man's chrX and chrY).
    copies = row.get("copies", 2)
    conflict = copy_conflict(copies, row["zygosity"])
    trusted = (
        row["filter"] == "PASS"
        and (row["gq"] is None or row["gq"] >= MIN_GQ)
        and (row["dp"] is None or row["dp"] >= min(MIN_DP, depth_floor(copies, row["zygosity"])))
        and row["in_callable"] is not False
        and conflict is None
    )
    two_copies = row["zygosity"] in ("hom", "hemi")
    multi_het = not two_copies and n_plp_in_gene >= 2

    if row["is_plp"]:
        if not moi:
            pattern = "unknown_inheritance"
        elif moi <= RECESSIVE:
            pattern = "biallelic" if two_copies else ("two_variants_phase_unknown" if multi_het else "carrier")
        elif moi & RECESSIVE:
            pattern = "biallelic" if two_copies else "dominant_or_recessive"
        elif moi == {"SD"}:
            pattern = "biallelic" if two_copies else "semidominant"
        else:
            pattern = "dominant"
    elif row["conflicting_with_plp"]:
        pattern = "conflicting"
    else:
        pattern = row["sig"]

    recessive_pattern = pattern in ("carrier", "biallelic", "two_variants_phase_unknown")
    common_cutoff = COMMON_AF_RECESSIVE if recessive_pattern else COMMON_AF
    common = af is not None and af > common_cutoff

    acmg_met = False
    if row["is_plp"] and row["in_acmg_sf"]:
        rules = set(row["acmg_rules"] or [])
        biallelic = two_copies or multi_het
        if "any" in rules:
            acmg_met = True
        if "biallelic" in rules or "biallelic_or_hemi" in rules:
            acmg_met = acmg_met or biallelic
        if "truncating_only" in rules:
            acmg_met = acmg_met or row["impact"] == "HIGH"
        if rules == {"hfe_c282y_hom"}:
            acmg_met = two_copies and (row["aa_change"] or "").startswith("282C>282Y")
        if multi_het and not two_copies and rules <= {"biallelic", "biallelic_or_hemi"}:
            reasons.append("ACMG rule needs both copies affected; two variants found but phase is not determined")

    if pattern in ("risk", "protective", "drug_response") and row["stars"] == 0:
        tier = "weak"
    elif not trusted:
        tier = "check"
        if conflict == "one_copy_het":
            reasons.append("heterozygous call where this sample has one copy (possible artefact)")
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
    elif pattern == "carrier":
        tier = "carrier"
    elif pattern == "biallelic":
        tier = "act"
        reasons.append("both copies carry the variant in a recessive gene")
    elif pattern == "two_variants_phase_unknown":
        tier = "look"
        reasons.append("two P/LP variants in a recessive gene; whether they sit on different copies is not determined")
    elif pattern == "dominant":
        too_frequent = af is not None and af > DOMINANT_MAX_AF
        tier = "act" if row["stars"] >= 2 and not row["low_penetrance"] and not too_frequent else "look"
        if row["low_penetrance"]:
            reasons.append("ClinVar marks this allele as low penetrance")
        if row["stars"] < 2:
            reasons.append("single-submitter classification")
        if too_frequent:
            reasons.append(f"population frequency {af:.3g} is high for a fully penetrant dominant condition")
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

    return {
        **{k: row[k] for k in (
            "chrom", "pos", "ref", "alt", "vtype", "zygosity", "gt", "phased", "dp", "gq", "vaf", "filter",
            "in_callable", "gene", "rsid", "variation_id", "sig", "stars", "clnsig", "clnsigconf", "review_status",
            "conditions", "low_penetrance", "impact", "aa_change", "dna_change", "transcript_id", "in_acmg_sf",
        )},
        "consequence": row["consequence"] or row["clinvar_consequence"],
        "moi": ",".join(sorted(moi)) or None,
        "moi_source": moi_source if moi else None,
        "acmg_conditions": row["acmg_conditions"],
        "acmg_rule_met": acmg_met,
        "af_max": af,
        "af_gnomad": row["af_gnomad"],
        "af_gnomad_eas": row["af_gnomad_eas"],
        "af_wbbc": row["af_wbbc"],
        "common": common,
        "trusted_call": trusted,
        "n_plp_in_gene": n_plp_in_gene,
        "pattern": pattern,
        "tier": tier,
        "reasons": reasons,
    }  # fmt: skip


TIER_ORDER = ["act", "look", "carrier", "info", "review", "check", "weak"]


def run_screen(sample: str) -> dict[str, Any]:
    con = db.connect()
    rows = _candidates(con, sample)
    sex = sample_sex(sample)
    for r in rows:
        r["copies"] = expected_copies(sex, r["chrom"], r["pos"])
    per_gene: dict[str, int] = {}
    for r in rows:
        if r["is_plp"]:
            per_gene[r["gene"]] = per_gene.get(r["gene"], 0) + 1
    findings = [_classify(r, per_gene.get(r["gene"], 0)) for r in rows]
    findings.sort(key=lambda f: (TIER_ORDER.index(f["tier"]), -(f["stars"] or 0), f["gene"] or ""))
    out_dir = LAKE / "findings" / f"sample={sample}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    schema_hint = {"af_gnomad": pa.float64(), "af_gnomad_eas": pa.float64(), "af_wbbc": pa.float64(),
                   "af_max": pa.float64()}
    table = pa.Table.from_pylist(findings) if findings else pa.table({"tier": pa.array([], pa.string())})
    for name, typ in schema_hint.items():
        if name in table.column_names and table.schema.field(name).type == pa.null():
            table = table.set_column(table.column_names.index(name), name, pa.array([None] * len(table), typ))
    pq.write_table(table, out_dir / "findings.parquet", compression="zstd")
    by_tier = {t: sum(f["tier"] == t for f in findings) for t in TIER_ORDER}
    clinvar_version = con.execute("SELECT version FROM sources WHERE name = 'clinvar'").fetchone()[0]
    con.close()
    db.record_source(
        f"findings_{sample}", "analysis", version=f"screen v1 on ClinVar {clinvar_version}", source=None,
        n_rows=len(findings), details={"by_tier": by_tier, "min_gq": MIN_GQ, "min_dp": MIN_DP, "common_af": COMMON_AF},
    )  # fmt: skip
    return {"sample": sample, "n_findings": len(findings), "by_tier": by_tier}
