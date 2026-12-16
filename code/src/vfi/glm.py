"""Logistic regression by IRLS with cluster-robust (sandwich) standard errors.

Written out rather than taken from statsmodels so the analysis environment stays the one the
scoring runs in. Verified against statsmodels' Logit with cov_type='cluster' in tests/.
"""
from __future__ import annotations

import numpy as np


def logit_fit(X: np.ndarray, y: np.ndarray, max_iter: int = 100, tol: float = 1e-10):
    """IRLS for logistic regression. X must already contain an intercept column."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    b = np.zeros(X.shape[1])
    for _ in range(max_iter):
        eta = X @ b
        p = 1 / (1 + np.exp(-eta))
        w = np.clip(p * (1 - p), 1e-9, None)
        z = eta + (y - p) / w
        XtW = X.T * w
        try:
            b_new = np.linalg.solve(XtW @ X, XtW @ z)
        except np.linalg.LinAlgError:
            b_new = np.linalg.lstsq(XtW @ X, XtW @ z, rcond=None)[0]
        if np.max(np.abs(b_new - b)) < tol:
            b = b_new
            break
        b = b_new
    return b


def cluster_robust_cov(X: np.ndarray, y: np.ndarray, b: np.ndarray, groups: np.ndarray):
    """CR1 sandwich covariance: bread * sum_g (s_g s_g') * bread, with the usual G/(G-1) scale."""
    X = np.asarray(X, float)
    p = 1 / (1 + np.exp(-(X @ b)))
    w = np.clip(p * (1 - p), 1e-9, None)
    bread = np.linalg.pinv((X.T * w) @ X)
    resid = (y - p)[:, None] * X                      # score contributions
    g_idx, g_inv = np.unique(groups, return_inverse=True)
    meat = np.zeros((X.shape[1], X.shape[1]))
    sums = np.zeros((len(g_idx), X.shape[1]))
    np.add.at(sums, g_inv, resid)
    meat = sums.T @ sums
    G, k = len(g_idx), X.shape[1]
    scale = G / max(G - 1, 1) * (len(y) - 1) / max(len(y) - k, 1)
    return bread @ meat @ bread * scale


def logit(X: np.ndarray, y: np.ndarray, groups: np.ndarray | None = None):
    """Returns (beta, se, z, two-sided p, fitted probabilities)."""
    from scipy import stats

    X = np.asarray(X, float)
    b = logit_fit(X, y)
    if groups is None:
        p = 1 / (1 + np.exp(-(X @ b)))
        w = np.clip(p * (1 - p), 1e-9, None)
        cov = np.linalg.pinv((X.T * w) @ X)
    else:
        cov = cluster_robust_cov(X, y, b, groups)
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    zz = np.divide(b, se, out=np.full_like(b, np.nan), where=se > 0)
    pv = 2 * stats.norm.sf(np.abs(zz))
    return b, se, zz, pv, 1 / (1 + np.exp(-(X @ b)))
