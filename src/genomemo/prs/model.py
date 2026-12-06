"""Polygenic-score arithmetic: allele matching, scoring, ancestry adjustment, calibration.

numpy only and no I/O, so the tests run it on simulated people with a known answer.

Allele matching (a scoring-file row against the one 1000 Genomes record at its position)
  same          {effect, other} == {REF, ALT}
  flip          the complements match: the file is on the minus strand at this SNV
  palindromic   A/T or C/G: a strand flip cannot be seen from the letters. Kept only when the
                file gives the effect allele's frequency in an Asian population and it agrees
                with the 1000 Genomes East Asian founders on which allele is the minor one, with
                both minor-allele frequencies at most 0.4; otherwise dropped
  mismatch      anything else (a third allele, an indel in 1000 Genomes): dropped
Score = sum over sites of weight x copies of the effect allele, written per site as
`w_alt * ALT dosage + const` (effect allele = ALT: w, 0; effect allele = REF: -w, 2w).

Placement (the PCA-based adjustment the PGS Catalog Calculator documents as Z_norm1): regress
the reference people's scores on [1, PC1, PC2], take the residuals, and place the sample's
residual among them. z = residual / residual SD; the percentile is the sample's mid-rank among
the reference residuals.
"""

from __future__ import annotations

from typing import Any

import numpy as np

COMPLEMENT = str.maketrans("ACGT", "TGCA")
PALINDROMIC_MAX_MAF = 0.4
KINDS = ("same", "flip", "palindromic", "mismatch")


def complement(a: np.ndarray) -> np.ndarray:
    return np.array([x.translate(COMPLEMENT) for x in a.tolist()], dtype=a.dtype) if len(a) else a


def match_alleles(ea: np.ndarray, oa: np.ndarray, ref: np.ndarray, alt: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(kind, sign) per row. sign +1: the effect allele is ALT on the plus strand; -1: it is REF; 0: dropped.

    All inputs are arrays of single upper-case bases (rows that are not SNVs are removed before).
    For palindromic rows the sign assumes the file is on the plus strand; `palindromic_keep` decides.
    """
    ea, oa, ref, alt = (np.asarray(x, dtype="<U1") for x in (ea, oa, ref, alt))
    cea, coa = complement(ea), complement(oa)
    pal = cea == oa
    same_alt = (ea == alt) & (oa == ref)
    same_ref = (ea == ref) & (oa == alt)
    flip_alt = ~pal & (cea == alt) & (coa == ref)
    flip_ref = ~pal & (cea == ref) & (coa == alt)
    kind = np.full(len(ea), "mismatch", dtype="<U11")
    sign = np.zeros(len(ea), dtype=np.int8)
    kind[flip_alt | flip_ref] = "flip"
    sign[flip_alt] = 1
    sign[flip_ref] = -1
    same = same_alt | same_ref
    kind[same & ~pal] = "same"
    kind[same & pal] = "palindromic"
    sign[same_alt] = 1
    sign[same_ref] = -1
    return kind, sign


def palindromic_keep(f_file: np.ndarray, f_ref_alt: np.ndarray, sign: np.ndarray,
                     max_maf: float = PALINDROMIC_MAX_MAF) -> np.ndarray:  # fmt: skip
    """Keep a palindromic SNV only when the file's effect-allele frequency and the reference agree.

    `f_file` effect-allele frequency in the file (NaN when absent), `f_ref_alt` ALT frequency in the
    reference people, `sign` from `match_alleles` (plus-strand assumption).
    """
    f_file = np.asarray(f_file, dtype=np.float64)
    f_ref_ea = np.where(sign == 1, f_ref_alt, 1 - np.asarray(f_ref_alt, dtype=np.float64))
    known = np.isfinite(f_file)
    low_file = np.minimum(f_file, 1 - f_file) <= max_maf
    low_ref = np.minimum(f_ref_ea, 1 - f_ref_ea) <= max_maf
    same_side = (f_file < 0.5) == (f_ref_ea < 0.5)
    return known & low_file & low_ref & same_side


def site_terms(weight: np.ndarray, sign: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(w_alt, const) so that the per-site score is `w_alt * ALT dosage + const`."""
    weight = np.asarray(weight, dtype=np.float64)
    w_alt = np.where(sign == 1, weight, -weight)
    const = np.where(sign == 1, 0.0, 2 * weight)
    return w_alt, const


def score_vector(g: np.ndarray, w_alt: np.ndarray, const: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Score one genotype vector on every score at once.

    `g` ALT dosage per site (-1 = not known), `w_alt` / `const` (sites x scores). Returns (score per
    score over the known sites, mask of the known sites). Unknown sites are left out, never read as 0.
    """
    ok = g >= 0
    gk = np.where(ok, g, 0).astype(np.float64)
    return gk @ w_alt + ok.astype(np.float64) @ const, ok


def reference_scores(blocks, w_alt: np.ndarray, const: np.ndarray, ok: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(scores on the sites in `ok`, scores on every site) of the reference people.

    `blocks` yields (start, stop, G) with G the reference ALT dosage (people x sites[start:stop]), no
    missing values. One pass, so the whole matrix never has to be in memory.
    """
    part = full = None
    okf = ok.astype(np.float64)
    for start, stop, g in blocks:
        gf = g.astype(np.float64)
        w = w_alt[start:stop]
        p = gf @ (w * okf[start:stop, None])
        f = gf @ w
        part = p if part is None else part + p
        full = f if full is None else full + f
    if part is None:
        raise ValueError("no reference genotypes")
    return part + okf @ const, full + const.sum(axis=0)


def design(pcs: np.ndarray) -> np.ndarray:
    """[1, PC1, PC2, ...] rows; one sample's PCs may be given as a flat vector."""
    pcs = np.atleast_2d(np.asarray(pcs, dtype=np.float64))
    return np.column_stack([np.ones(len(pcs)), pcs])


def adjust(ref_scores: np.ndarray, ref_pcs: np.ndarray) -> dict[str, Any]:
    """Fit score ~ 1 + PCs in the reference. Returns beta, residuals, residual SD and adjusted z."""
    x = design(ref_pcs)
    beta, *_ = np.linalg.lstsq(x, ref_scores, rcond=None)
    resid = ref_scores - x @ beta
    sd = float(np.sqrt(resid @ resid / (len(resid) - x.shape[1])))
    return {"beta": beta, "resid": resid, "sd": sd, "z": resid / sd if sd > 0 else np.zeros_like(resid)}


def mid_rank(value: float, others: np.ndarray) -> float:
    """Percentage of `others` below `value`, ties counted half."""
    return float(100 * ((others < value).sum() + 0.5 * (others == value).sum()) / len(others))


def place(sample_score: float, sample_pcs: np.ndarray, ref_scores: np.ndarray, ref_pcs: np.ndarray) -> dict[str, Any]:
    """Adjusted z and percentile of a sample, plus the unadjusted ones for comparison."""
    fit = adjust(ref_scores, ref_pcs)
    r = float(sample_score - (design(sample_pcs) @ fit["beta"])[0])
    sd_raw = float(ref_scores.std(ddof=1))
    return {
        "z": r / fit["sd"] if fit["sd"] > 0 else None,
        "percentile": mid_rank(r, fit["resid"]),
        "z_raw": float((sample_score - ref_scores.mean()) / sd_raw) if sd_raw > 0 else None,
        "percentile_raw": mid_rank(sample_score, ref_scores),
        "ref_z": fit["z"],
        "pc_r2": float(1 - fit["resid"].var() / ref_scores.var()) if ref_scores.var() > 0 else 0.0,
    }


def leave_one_out(ref_scores: np.ndarray, ref_pcs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(z, percentile) of each reference person placed against the others, the way a sample is."""
    n = len(ref_scores)
    z = np.empty(n)
    pct = np.empty(n)
    keep = np.ones(n, dtype=bool)
    for i in range(n):
        keep[i] = False
        out = place(float(ref_scores[i]), ref_pcs[i], ref_scores[keep], ref_pcs[keep])
        z[i], pct[i] = out["z"], out["percentile"]
        keep[i] = True
    return z, pct


# 95th percentile of chi-square with 9 degrees of freedom: ten equal bins of a uniform distribution.
CHI2_9DF_95 = 16.92


def calibration(ref_scores: np.ndarray, ref_pcs: np.ndarray, pops: np.ndarray, groups: list[str]) -> dict[str, Any]:
    """How well placement behaves on the reference people themselves.

    - leave-one-out percentiles of everyone: counts per decile, chi-square against equal counts
      (9 df; above 16.92 is unlikely for a uniform distribution) and the largest gap from the uniform
      distribution function (Kolmogorov-Smirnov D). Placing each person among the others is close to
      ranking them, so this is nearly uniform by construction: it catches a broken adjustment, little
      more. The informative check is within each population:
    - per reference population, the mean leave-one-out percentile with and without the adjustment
      (50 when the population is placed like everyone else), the mean z before (raw score) and after
      the adjustment, and the spread of adjusted z.
    """
    n = len(ref_scores)
    z_loo, pct = leave_one_out(ref_scores, ref_pcs)
    pct_raw = np.array([mid_rank(float(ref_scores[i]), np.delete(ref_scores, i)) for i in range(n)])
    counts = np.histogram(pct, bins=np.linspace(0, 100, 11))[0]
    expected = n / 10
    chi2 = float(((counts - expected) ** 2 / expected).sum())
    u = np.sort(pct / 100)
    ks = float(np.max(np.maximum(np.arange(1, n + 1) / n - u, u - np.arange(n) / n)))
    raw_z = (ref_scores - ref_scores.mean()) / ref_scores.std(ddof=1)
    adj = adjust(ref_scores, ref_pcs)
    by_pop = {}
    for k in groups:
        m = pops == k
        if m.any():
            by_pop[k] = {"n": int(m.sum()), "mean_raw_z": round(float(raw_z[m].mean()), 3),
                         "mean_adjusted_z": round(float(adj["z"][m].mean()), 3),
                         "sd_adjusted_z": round(float(adj["z"][m].std(ddof=1)), 3),
                         "mean_loo_percentile_raw": round(float(pct_raw[m].mean()), 1),
                         "mean_loo_percentile": round(float(pct[m].mean()), 1),
                         "se_mean": round(float(1 / np.sqrt(m.sum())), 3)}  # fmt: skip
    means_raw = [v["mean_raw_z"] for v in by_pop.values()]
    means_adj = [v["mean_adjusted_z"] for v in by_pop.values()]
    return {
        "n": n,
        "loo_decile_counts": counts.tolist(),
        "loo_chi2_9df": round(chi2, 2),
        "loo_ks_d": round(ks, 4),
        "loo_ks_d_95": round(1.358 / np.sqrt(n), 4),
        "loo_z_sd": round(float(z_loo.std(ddof=1)), 3),
        "by_population": by_pop,
        "pop_mean_range_raw": round(max(means_raw) - min(means_raw), 3) if means_raw else None,
        "pop_mean_range_adjusted": round(max(means_adj) - min(means_adj), 3) if means_adj else None,
        "pc_r2": round(float(1 - adj["resid"].var() / ref_scores.var()), 4),
    }
