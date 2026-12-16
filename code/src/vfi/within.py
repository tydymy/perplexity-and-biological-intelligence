"""Same-position analysis: separate what a score says about a POSITION from what it says
about the particular ALLELE put there.

Input is a table with several alternate alleles measured at the same genomic position.
`effect` is a measured functional effect, oriented so higher = more disruptive. `allele` is an
allele-aware score (higher = predicted more harmful) and `position` a score that is the same
for every allele at a position.

Three questions, three groups of statistics:

  how much of the MEASURED effect is positional?
      icc_effect        intraclass correlation of effect within position (0 = alleles at a
                        position are no more alike than alleles anywhere; 1 = identical)
  does the position score find the sensitive positions?
      rho_site          Spearman(position score, mean effect at the position), across positions
  with the position held fixed, does the allele-aware score rank the alleles?
      rho_within        Spearman of within-position-centred allele score against
                        within-position-centred effect
      conc_within       share of same-position allele pairs ordered correctly (0.5 = chance;
                        any position-only score is exactly 0.5 by construction)

and, for reference, the pooled correlations (`rho_allele`, `rho_position`) across all variants,
plus `icc_score`, the same intraclass correlation computed on the allele-aware score itself.

Uncertainty: blocks (elements, exons, genes) are resampled with replacement.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata


def _spearman(a, b):
    if len(a) < 3:
        return np.nan
    ra, rb = rankdata(a), rankdata(b)
    sa, sb = ra.std(), rb.std()
    if sa == 0 or sb == 0:
        return np.nan
    return float(((ra - ra.mean()) * (rb - rb.mean())).mean() / (sa * sb))


def _icc(mean, ssw, k):
    """One-way random-effects ICC(1) from per-site means, within-site SS and sizes."""
    n, g = k.sum(), len(k)
    if g < 2 or n <= g:
        return np.nan
    grand = (mean * k).sum() / n
    msb = (k * (mean - grand) ** 2).sum() / (g - 1)
    msw = ssw.sum() / (n - g)
    k0 = (n - (k ** 2).sum() / n) / (g - 1)
    den = msb + (k0 - 1) * msw
    return float((msb - msw) / den) if den > 0 else np.nan


def same_position(d: pd.DataFrame, site: str, effect: str, allele: str, position: str,
                  block: str, n_boot: int = 1000, seed: int = 20261116) -> dict:
    d = d[[site, effect, allele, position, block]].dropna().reset_index(drop=True)
    d = d[d.groupby(site)[effect].transform("size") >= 2].reset_index(drop=True)
    if len(d) < 6:
        return {}
    sid = pd.factorize(d[site])[0]
    e, a, p = (d[c].to_numpy(float) for c in (effect, allele, position))
    blk = pd.factorize(d[block])[0]
    G = sid.max() + 1
    k = np.bincount(sid, minlength=G).astype(float)

    def site_stats(x):
        m = np.bincount(sid, x, minlength=G) / k
        return m, np.bincount(sid, (x - m[sid]) ** 2, minlength=G)

    em, essw = site_stats(e)
    am, assw = site_stats(a)
    pm = np.bincount(sid, p, minlength=G) / k
    ec, ac = e - em[sid], a - am[sid]
    site_blk = np.zeros(G, int)
    site_blk[sid] = blk
    # same-position pairs
    order = np.argsort(sid, kind="stable")
    starts = np.r_[0, np.cumsum(k.astype(int))]
    pi, pj = [], []
    for g in range(G):
        idx = order[starts[g]:starts[g + 1]]
        for x in range(len(idx)):
            for y in range(x + 1, len(idx)):
                pi.append(idx[x])
                pj.append(idx[y])
    pi, pj = np.array(pi), np.array(pj)
    de, da = e[pi] - e[pj], a[pi] - a[pj]
    keep = de != 0
    pi, de, da = pi[keep], de[keep], da[keep]
    conc = np.where(da == 0, 0.5, (np.sign(da) == np.sign(de)).astype(float))
    pair_blk = blk[pi]

    def stats(rows, sites, pairs):
        return dict(
            icc_effect=_icc(em[sites], essw[sites], k[sites]),
            icc_score=_icc(am[sites], assw[sites], k[sites]),
            rho_site=_spearman(pm[sites], em[sites]),
            rho_allele=_spearman(a[rows], e[rows]),
            rho_position=_spearman(p[rows], e[rows]),
            rho_within=_spearman(ac[rows], ec[rows]),
            conc_within=float(conc[pairs].mean()) if len(pairs) else np.nan)

    point = stats(np.arange(len(d)), np.arange(G), np.arange(len(conc)))
    nb = blk.max() + 1
    by = lambda lab: [np.flatnonzero(lab == b) for b in range(nb)]
    rb, sb, pb = by(blk), by(site_blk), by(pair_blk)
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_boot):
        pick = rng.integers(0, nb, nb)
        draws.append(stats(np.concatenate([rb[b] for b in pick]),
                           np.concatenate([sb[b] for b in pick]),
                           np.concatenate([pb[b] for b in pick])))
    dr = pd.DataFrame(draws)
    out = dict(n_variants=len(d), n_positions=int(G), n_pairs=int(len(conc)), n_blocks=int(nb))
    for c, v in point.items():
        out[c] = v
        out[c + "_lo"], out[c + "_hi"] = np.nanpercentile(dr[c], [2.5, 97.5])
    return out
