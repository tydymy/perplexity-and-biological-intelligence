"""Functional information of deleteriousness, and what a predictability score recovers of it.

Setting. A screening pool holds N candidate variants of which M are deleterious. Picking one
at random succeeds with probability q = M/N, so the functional information of the
deleterious set is

    I_F = -log2(M / N)     bits.

A score ranks the pool. Taking its top k = round(qN) gives `overlap` deleterious variants, a
hit rate h = overlap / k, and recovers

    G = log2(h / q)        bits   (0 = random, I_F = perfect).

Rarity sweep. Real screening pools are far more skewed than a curated ClinVar set, so the
deleterious class is subsampled down to a target prevalence 2^-I for I = 1, 2, ... bits, with
repeated draws; benign variants are kept. G is averaged over draws at each level.

Search cost. Ranking by the score, K_model is the number of variants that must be examined
before the first deleterious one. Under random order the expectation is exact,

    E[K_random] = (N + 1) / (M + 1),

so the speed-up log2(E[K_random] / K_model) is a ratio of experiment counts, reported as a
geometric mean. Uncertainty throughout is a block bootstrap over 1-Mb genomic blocks, because
variants of the same gene are neither independent nor exchangeable.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import stats

ZERO_HIT_FLOOR = 0.5


def k_for(q: float, n: int) -> int:
    return int(math.floor(q * n + 0.5))


def topk_weights(x: np.ndarray, k: int) -> np.ndarray:
    """Tie-averaged membership weights of the top-k of x (higher = better); sums to k."""
    n = x.shape[0]
    if k <= 0:
        return np.zeros(n)
    if k >= n:
        return np.ones(n)
    t = np.partition(x, n - k)[n - k]
    above, tie = x > t, x == t
    w = above.astype(float)
    w[tie] = (k - int(above.sum())) / tie.sum()
    return w


def zero_floor(expected_overlap):
    return np.minimum(ZERO_HIT_FLOOR, 0.5 * np.asarray(expected_overlap, float))


def g_bits(overlap: float, k: int, n: int, m: int) -> float:
    """Recovered bits G = log2(hit rate / prevalence), with a capped zero-hit floor."""
    q = m / n
    ov = max(overlap, float(zero_floor(k * q)))
    return float(np.log2((ov / k) / q))


def enrichment_pvalue(overlap: float, k: int, n: int, m: int) -> float:
    """One-sided P(overlap >= observed) when the ranking is random (hypergeometric)."""
    return float(stats.hypergeom.sf(math.ceil(overlap) - 1, n, m, k))


def recovery(y: np.ndarray, score: np.ndarray, q_pick: float | None = None) -> dict:
    """G at a pick size equal to the number of deleterious variants (k = M) unless q_pick given."""
    y = np.asarray(y).astype(bool)
    n, m = y.size, int(y.sum())
    k = m if q_pick is None else k_for(q_pick, n)
    w = topk_weights(np.asarray(score, float), k)
    overlap = float(w[y].sum())
    return dict(n=n, m=m, k=k, I_F=-math.log2(m / n), overlap=overlap,
                hit_rate=overlap / k, G=g_bits(overlap, k, n, m),
                eta=g_bits(overlap, k, n, m) / -math.log2(m / n),
                p=enrichment_pvalue(overlap, k, n, m))


def first_hit(y: np.ndarray, score: np.ndarray) -> dict:
    """Rank of the first deleterious variant under the score, and the exact random expectation."""
    y = np.asarray(y).astype(bool)
    n, m = y.size, int(y.sum())
    order = np.argsort(-np.asarray(score, float), kind="stable")
    k_model = int(np.flatnonzero(y[order])[0]) + 1
    e_random = (n + 1) / (m + 1)
    return dict(K_model=k_model, E_K_random=e_random,
                speedup_log2=math.log2(e_random / k_model))


def rarity_sweep(y: np.ndarray, score: np.ndarray, levels=(1, 2, 3, 4, 5, 6, 7, 8),
                 n_draws: int = 50, rng: np.random.Generator | None = None) -> list[dict]:
    """G and search cost as the deleterious class is thinned to prevalence 2^-I."""
    rng = rng or np.random.default_rng(20261111)
    y = np.asarray(y).astype(bool)
    score = np.asarray(score, float)
    pos, neg = np.flatnonzero(y), np.flatnonzero(~y)
    out = []
    for I in levels:
        q = 2.0 ** -I
        m_target = int(round(q * len(neg) / (1 - q)))
        if m_target < 5 or m_target > len(pos):
            continue
        gs, sp, hits = [], [], []
        for _ in range(n_draws):
            idx = np.concatenate([neg, rng.choice(pos, m_target, replace=False)])
            yy = np.zeros(idx.size, bool)
            yy[len(neg):] = True
            ss = score[idx]
            ok = np.isfinite(ss)
            r = recovery(yy[ok], ss[ok])
            gs.append(r["G"])
            hits.append(r["hit_rate"])
            sp.append(first_hit(yy[ok], ss[ok])["speedup_log2"])
        out.append(dict(I_target=I, m=m_target, n=len(neg) + m_target,
                        I_F=-math.log2(m_target / (len(neg) + m_target)),
                        G=float(np.mean(gs)), G_sd=float(np.std(gs)),
                        hit_rate=float(np.mean(hits)),
                        speedup_log2=float(np.mean(sp)),
                        fold_speedup=float(2 ** np.mean(sp))))
    return out


def block_bootstrap(stat, blocks: np.ndarray, n_boot: int = 2000, seed: int = 20261111):
    """Resample 1-Mb genomic blocks with replacement; `stat(idx)` returns a float or array."""
    rng = np.random.default_rng(seed)
    uniq, inv = np.unique(blocks, return_inverse=True)
    members = [np.flatnonzero(inv == i) for i in range(len(uniq))]
    draws = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(uniq), len(uniq))
        idx = np.concatenate([members[p] for p in pick])
        draws.append(stat(idx))
    d = np.asarray(draws, float)
    return d


def ci(draws: np.ndarray, lo=2.5, hi=97.5):
    return float(np.percentile(draws, lo)), float(np.percentile(draws, hi))


def auroc(y: np.ndarray, x: np.ndarray) -> float:
    y = np.asarray(y).astype(bool)
    x = np.asarray(x, float)
    ok = np.isfinite(x)
    y, x = y[ok], x[ok]
    n1, n0 = int(y.sum()), int((~y).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = stats.rankdata(x)
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
