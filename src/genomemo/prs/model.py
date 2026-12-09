"""Polygenic-score arithmetic: allele matching, scoring, ancestry adjustment, calibration.

numpy only and no I/O, so the tests run it on simulated people with a known answer.

Allele matching (a scoring-file row against the one 1000 Genomes record at its position)
  same          {effect, other} == {REF, ALT}
  flip          the complements match: the file is on the minus strand at this SNV
  palindromic   A/T or C/G: a strand flip cannot be seen from the letters. Kept only when the
                file gives the effect allele's frequency in an Asian population and it agrees
                with the 1000 Genomes East Asian reference people on which allele is the minor one, with
                both minor-allele frequencies at most 0.4; otherwise dropped
  mismatch      anything else (a third allele, an indel in 1000 Genomes): dropped
A row whose other allele the file leaves open between several bases is first given the record's other base
(build.classify: plus strand only, and only when that base is one of the candidates). Measured on the five
genome-wide scores of the Korean HEXA paper, whose files carry no other allele: 18-23% of each score's weight
is matched this way (99.4-99.5% matched in all, 76-82% without the rule), and at the sites shared with an
independent BMI score that gives both alleles (PGS002360) the obesity score's weights agree with it as well
on these rows as on the others (r +0.58 against +0.57 on 203,847 and 656,055 sites; the same sign at all of the
1% largest weights in both groups).
The LDL cholesterol score (PGS000890) names both alleles and needs none of this (98.9% of its weight matched). Its
orientation was checked on the reference people, not site by site: two genome-wide scores from different GWAS
agree at the few heavy loci and hardly at all in the sign of the small weights (rank correlation of the weights
0.01). Over the 500 reference people it correlates +0.41 with a score built from another GWAS (PGS019849,
Taiwanese; that file names the effect allele only and was aligned to the stored alleles for this check) and +0.67
with one built from the same consortium's GWAS by another method (PGS003975).
Score = sum over sites of weight x copies of the effect allele, written per site as
`w_alt * ALT dosage + const` (effect allele = ALT: w, 0; effect allele = REF: -w, 2w).

Placement (the PCA-based adjustment the PGS Catalog Calculator documents as Z_norm1): regress
the reference people's scores on [1, PC1, PC2], take the residuals, and place the sample's
residual among them. z = residual / residual SD; the percentile is the sample's mid-rank among
the reference residuals.

Why two components (measured 2026-12-08 on the 500 reference people without close relatives, held out, by
two tests of different design; scripts and tables in data/results/relatives_validation/, the same tests on
the 512 founders before the relatives were taken out in data/results/prs_validation/).
  Test A: 8-fold cross-validation stratified by population, 5 splits: the axes and the regression come
  from the training people only, held-out people are projected the way a sample is (also with only the
  panel and score sites a lake sample knows), k = 0..20 components.
  Test B (independent code): every reference person in turn is the new sample (axes from the others,
  bases aligned by a rotation), and the regression leaves that person out.
  Changes below are of the held-out squared error relative to the score's variance, summed over the eight
  scores, against k = 2, with their standard error.
  - What is left after two components is chance. With about 100 people per group, shuffling the
    population labels gives a range of the five group means of median 0.22-0.23 SD, 95th percentile
    0.38-0.40. The adjusted ranges are 0.09-0.36 (unadjusted 0.19-0.92); all eight scores lie below that
    95th percentile, the highest being prostate cancer (0.36, permutation p 0.09), whose spread the PCs
    do not explain (pc_r2 0.002). Test B agrees score by score, and summed over the eight scores the
    variance of the five group means left at k = 2 is 0.065, where chance alone gives 0.064: there is
    nothing left for a further component to remove.
  - Without the relatives no component follows a family: components 3 and 4 are long-range linkage blocks
    (chr11 48-57 Mb, chr6 57-63 Mb; 9% and 5% of the squared loadings in one 1-Mb window), 5 is the one
    further ancestry axis, Dai against Kinh (35-52% of its variance between populations), and from 6 on
    the eigenvalues form a continuum (1.39, 1.38, 1.35, ...). Adding them did not make held-out prediction
    better: test A -0.005 at k = 3 (SE 0.017), +0.020 at 4 (SE 0.019), +0.040 at 5 (SE 0.022); test B
    -0.007 (SE 0.019), +0.019, +0.025, then worse up to k = 8. Both k = 3 changes are a fraction of their
    standard error, and that component is a linkage block, not ancestry. The within-population correlation of the
    adjusted with the raw score stays at 0.98 or more up to k = 8 (it fell to 0.90 at k = 5 while the
    relatives were in: a component that follows a family removes real score variance).
  - A cleaned PCA (41 windows of 1 Mb whose loadings dominated a component left out) puts Dai against Kinh
    third (eigenvalue 1.40 against a continuum of 1.33-1.35; the same person's held-out coordinate from
    different splits correlates 0.93). Adding it did not help: the held-out between-group variance, summed
    over the eight scores, rose by 0.008 (SE 0.006) and the squared error by 0.010 (SE 0.014). Only the
    coronary score moved the right way (nested F p 0.008 for that component, the one of eight scores below
    0.05). Components 4 and up of the cleaned PCA do not reproduce between splits (r 0.32 and less).
  - Before the relatives were taken out the same tests said the same, for a different reason: components
    3-5 sat on 21 related people (82-89% of their variance), and adding them made test A worse (+0.04,
    +0.16, +0.34 at k = 3, 4, 5) because a held-out person could have a relative among the training people.
  - Projection footing, which any added component would need: a projected coordinate is smaller
    than an in-sample one (slope 0.82 and 0.57 on the stored PCs 1-2, 0.23 on the cleaned PC3), which
    is why the reference people carry leave-one-out coordinates: held-out projections then have the
    spread of the training people's coordinates (SD ratio 1.00-1.01 on PCs 1-2, 1.00 on the cleaned
    PC3), and projecting with only a lake sample's known sites changes them by a slope of 0.99 or
    more on PCs 1-2 (0.96 on the cleaned PC3).
  - Tests A and B were run on the panel's first eight scores. The ten scores added later (nine in panel
    version 2026.12.08, LDL cholesterol in 2026.12.08-2) went through only the comparison with chance that
    every build stores (next line), not through tests A and B.
`calibration` stores that chance level beside the observed range, so the page can say which is which.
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
CHANCE_DRAWS = 2000
CHANCE_SEED = 20261208


def chance_ranges(z: np.ndarray, pops: np.ndarray, groups: list[str], draws: int = CHANCE_DRAWS,
                  seed: int = CHANCE_SEED) -> np.ndarray:  # fmt: skip
    """Range of the group means of `z` with the population labels shuffled among the same people.

    What sampling alone gives with these group sizes: the yardstick for "is the difference left between
    the groups more than chance?". Seeded, so a build gives the same numbers every time.
    """
    keep = np.isin(pops, groups)
    zz = np.asarray(z, dtype=np.float64)[keep]
    _, codes = np.unique(pops[keep], return_inverse=True)
    n_g = np.bincount(codes)
    rng = np.random.default_rng(seed)
    out = np.empty(draws)
    for b in range(draws):
        means = np.bincount(rng.permutation(codes), weights=zz, minlength=len(n_g)) / n_g
        out[b] = means.max() - means.min()
    return out


def _range_of_means(z: np.ndarray, pops: np.ndarray, groups: list[str]) -> float:
    means = [float(z[pops == k].mean()) for k in groups if (pops == k).any()]
    return max(means) - min(means)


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
    - the range of the population means before and after, with the range chance alone gives at these
      group sizes (`chance_ranges`: median and 95th percentile) and the share of shuffles at least as
      wide as the observed range (a permutation p-value).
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
    chance: dict[str, Any] = {}
    if len(by_pop) > 1:
        null_raw, null_adj = chance_ranges(raw_z, pops, groups), chance_ranges(adj["z"], pops, groups)
        chance = {
            "pop_mean_range_chance": {"median": round(float(np.median(null_adj)), 3),
                                      "p95": round(float(np.quantile(null_adj, 0.95)), 3), "draws": len(null_adj)},
            "pop_mean_range_p_raw": round(float((null_raw >= _range_of_means(raw_z, pops, groups)).mean()), 4),
            "pop_mean_range_p_adjusted": round(float((null_adj >= _range_of_means(adj["z"], pops, groups)).mean()), 4),
        }  # fmt: skip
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
        **chance,
        "pc_r2": round(float(1 - adj["resid"].var() / ref_scores.var()), 4),
    }
