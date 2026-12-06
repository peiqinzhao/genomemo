"""Ancestry arithmetic. numpy only: every function takes plain arrays, so each can be tested
on simulated populations with a known answer.

Shapes: M sites. A genotype vector `g` holds ALT dosage 0, 1, 2 and -1 where the genotype is
unknown; unknown sites are left out of every sum, never read as 0. Frequencies are ALT
frequencies.
"""

from __future__ import annotations

import numpy as np

EPS = 1e-3  # keep frequencies away from 0 and 1 so that logarithms stay finite


def smooth_freq(alt_count: np.ndarray, n_chrom: np.ndarray | int) -> np.ndarray:
    """Frequency with half a pseudo-count per allele: a small sample never yields exactly 0 or 1."""
    return (alt_count + 0.5) / (np.asarray(n_chrom) + 1.0)


# --- one direction: where a genome sits between two frequency profiles -----------------


def cline_weights(p_a: np.ndarray, p_b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per-site weight and centre for the direction "A rather than B".

    For small differences, log P(g | A) - log P(g | B) is close to (g - 2c) * (pA - pB) / (c (1 - c))
    with c the midpoint frequency: the weight is that linear term.
    """
    c = np.clip((p_a + p_b) / 2, EPS, 1 - EPS)
    return (p_a - p_b) / (c * (1 - c)), c


def cline_score(g: np.ndarray, w: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Mean weighted deviation per assessed site. `g` is (M,) or (people, M)."""
    ok = g >= 0
    n = ok.sum(axis=-1)
    total = np.where(ok, (g - 2 * c) * w, 0.0).sum(axis=-1, dtype=np.float64)
    return total / np.maximum(n, 1)


def cline_expected(p: np.ndarray, w: np.ndarray, c: np.ndarray, ok: np.ndarray | None = None) -> float:
    """Where the average member of a population with frequencies `p` would score."""
    term = 2 * (p - c) * w
    return float(term[ok].mean() if ok is not None else term.mean())


def cline_marks(
    freqs: dict[str, np.ndarray], w: np.ndarray, c: np.ndarray, an_a: float, an_b: float,
    a: str = "north", b: str = "south", ok: np.ndarray | None = None,
) -> dict[str, float]:
    """Where the average member of each frequency profile scores on the A-B direction.

    The weights are built from the A and B frequencies themselves, so sampling noise in those
    two is counted twice in their own marks and pushes them apart. With weights d / (c (1 - c))
    and Var(p) = c (1 - c) / AN the excess is 2 / AN per site: it is taken off A and added back
    to B. Profiles that did not enter the weights need no correction.
    """
    marks = {k: cline_expected(f, w, c, ok) for k, f in freqs.items()}
    marks[a] -= 2.0 / an_a
    marks[b] += 2.0 / an_b
    return marks


def cline_zone(score: float, marks: dict[str, float], order: list[str]) -> tuple[str, float]:
    """Nearest mark along the direction, and the position with order[-2] at 0 and order[0] at 1.

    `order` lists the marks from the A end to the far end; the last one is past B. A score more
    than half a gap beyond the last mark is reported as "beyond_<last>".
    """
    position = (score - marks[order[-2]]) / (marks[order[0]] - marks[order[-2]])
    zone = min(order, key=lambda k: abs(score - marks[k]))
    last, before = marks[order[-1]], marks[order[-2]]
    if (score - last) * (before - last) < 0 and abs(score - last) > abs(before - last) / 2:
        zone = f"beyond_{order[-1]}"
    return zone, float(position)


# --- mixture of reference populations ---------------------------------------------------


def mixture(g: np.ndarray, freqs: np.ndarray, iters: int = 400, tol: float = 1e-7) -> tuple[np.ndarray, float]:
    """Maximum-likelihood mixing proportions of K reference populations for one genome.

    Each allele of the genome is modelled as drawn from population k with probability q[k]
    (the ADMIXTURE model with the population frequencies held fixed). `freqs` is (K, M).
    Returns (q, mean log-likelihood per assessed site).
    """
    ok = g >= 0
    alt = g[ok].astype(np.float64)
    ref = 2.0 - alt
    p = np.clip(freqs[:, ok], EPS, 1 - EPS).astype(np.float64)
    k = p.shape[0]
    q = np.full(k, 1.0 / k)
    for _ in range(iters):
        f = q @ p
        new = q * ((p * (alt / f)).sum(axis=1) + ((1 - p) * (ref / (1 - f))).sum(axis=1)) / (2 * alt.size)
        new /= new.sum()
        done = np.abs(new - q).max() < tol
        q = new
        if done:
            break
    f = q @ p
    ll = float((alt * np.log(f) + ref * np.log(1 - f)).sum() / alt.size)
    return q, ll


def log_likelihoods(g: np.ndarray, freqs: np.ndarray) -> np.ndarray:
    """Mean log-likelihood per assessed site of the genome under each population's frequencies."""
    ok = g >= 0
    alt = g[ok].astype(np.float64)
    p = np.clip(freqs[:, ok], EPS, 1 - EPS).astype(np.float64)
    return (np.log(p) @ alt + np.log(1 - p) @ (2.0 - alt)) / alt.size


# --- principal components ----------------------------------------------------------------


def standardise(g: np.ndarray, p: np.ndarray) -> np.ndarray:
    """(g - 2p) / sqrt(2p(1-p)) as float32; unknown genotypes become 0 (the population mean)."""
    p = np.clip(p, EPS, 1 - EPS)
    z = (g.astype(np.float32) - 2 * p.astype(np.float32)) / np.sqrt(2 * p * (1 - p)).astype(np.float32)
    z[g < 0] = 0.0
    return z


def gram(z: np.ndarray) -> np.ndarray:
    """People-by-people similarity: Z Z' / M."""
    return (z @ z.T).astype(np.float64) / z.shape[1]


def pca_from_gram(k: np.ndarray, n_pc: int) -> tuple[np.ndarray, np.ndarray]:
    """Top eigenvectors (n, n_pc) and eigenvalues of a double-centred Gram matrix."""
    n = k.shape[0]
    h = np.eye(n) - 1.0 / n
    vals, vecs = np.linalg.eigh(h @ k @ h)
    order = np.argsort(vals)[::-1][:n_pc]
    return vecs[:, order], vals[order]


def project(k_new: np.ndarray, col_mean: np.ndarray, grand_mean: float, vecs: np.ndarray, vals: np.ndarray) -> np.ndarray:
    """Coordinates of a new genome on the reference axes, in the units of the reference scores.

    `k_new` is the new genome's similarity to each reference person, scaled like the reference
    Gram matrix; `col_mean` and `grand_mean` are that matrix's column means and overall mean,
    so the new row is centred the way the reference rows were.
    """
    centred = k_new - k_new.mean() - col_mean + grand_mean
    return centred @ vecs / np.sqrt(vals)


def leave_one_out_scores(k: np.ndarray, n_pc: int) -> np.ndarray:
    """Each reference person projected on axes computed without them, shape (n, n_pc).

    A person who helped define the axes sits further out on them than a new person with the
    same ancestry would (the axes fit their noise too). Projecting every reference person as
    if new puts reference points and a new genome on the same footing.
    """
    n = k.shape[0]
    full, _ = pca_from_gram(k, n_pc)
    out = np.zeros((n, n_pc))
    for i in range(n):
        o = np.delete(np.arange(n), i)
        sub = k[np.ix_(o, o)]
        vecs, vals = pca_from_gram(sub, n_pc)
        vecs = vecs * np.sign((vecs * full[o]).sum(axis=0))  # same orientation as the full analysis
        out[i] = project(k[i, o], sub.mean(axis=0), float(sub.mean()), vecs, vals)
    return out
