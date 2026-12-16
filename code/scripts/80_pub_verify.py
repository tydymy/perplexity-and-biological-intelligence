#!/usr/bin/env python3
"""10-Point Pre-Publication Verification & Data-Table Pipeline (STRICTLY CPU-ONLY).

Reads existing scored parquets/npz files in scoped/results/ (strictly read-only) and
produces all 13 publication & supplementary data tables plus the structured 10-point
verification checklist JSON.

Usage:
  CUDA_VISIBLE_DEVICES="" python code/scripts/80_pub_verify.py --data-dir /path/to/cached_scoped --main-dir /path/to/variant-fi
      -> Full mode: 24,000 pre-specified sites (2,000/class) + 3,000 autosomal random
         sites (chr1-22) + all held-out capability variants (2,841 ClinVar + 1,240 Mendelian).
         Outputs to results/tables/ and results/verification_checklist.json.

  CUDA_VISIBLE_DEVICES="" python code/scripts/80_pub_verify.py --reduced --data-dir ... --main-dir ...
      -> Reduced mode: 2,400 pre-specified reduced sites (200/class) + first 1,000
         autosomal random sites + all held-out capability variants (2,841 + 1,240).
         Outputs to results/tables_reduced/ and results/verification_checklist_reduced.json.
"""
from __future__ import annotations

import os

# Strictly CPU-only — never touch GPU/CUDA
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import argparse
import itertools
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib import BASES, HERE, MAIN, PROJECT_ROOT, auroc, bare

# --------------------------------------------------------------------------- constants & metadata
BI = {b: i for i, b in enumerate(BASES)}
P_COLS = [f"p_{b}" for b in BASES]
PFWD_COLS = [f"pfwd_{b}" for b in BASES]
PRC_COLS = [f"prc_{b}" for b in BASES]
PARITH_COLS = [f"p_arith_{b}" for b in BASES]

AA = "ACDEFGHIKLMNPQRSTVWY"
AI = {a: i for i, a in enumerate(AA)}

SITE_CLASS_ORDER = [
    "control_repeat",
    "control_neutral",
    "enhancer_dELS",
    "utr3",
    "utr5",
    "promoter",
    "cds3",
    "conserved_noncoding",
    "cds1",
    "cds2",
    "splice_acceptor",
    "splice_donor",
]
ALL_CLASS_ORDER = ["genome_wide_random"] + SITE_CLASS_ORDER
COD_CLASSES = ["cds1", "cds2"]
REG_CLASSES = ["promoter", "utr5", "enhancer_dELS"]

DNA_MODELS: list[dict] = [
    dict(model="nucleotide-transformer-v2-50m-multi-species", family="NT-v2", corpus="Multi-species (850 genomes)", n_params=55904972, near_duplicate=False, expected_ctx=5994, expected_frames=1, strand_mode="masked_6mer_forward", cap_score_type="token_llr_6mer_f0"),
    dict(model="nucleotide-transformer-v2-100m-multi-species", family="NT-v2", corpus="Multi-species (850 genomes)", n_params=97889132, near_duplicate=False, expected_ctx=5994, expected_frames=1, strand_mode="masked_6mer_forward", cap_score_type="token_llr_6mer_f0"),
    dict(model="nucleotide-transformer-v2-250m-multi-species", family="NT-v2", corpus="Multi-species (850 genomes)", n_params=235120780, near_duplicate=False, expected_ctx=5994, expected_frames=1, strand_mode="masked_6mer_forward", cap_score_type="token_llr_6mer_f0"),
    dict(model="nucleotide-transformer-v2-500m-multi-species", family="NT-v2", corpus="Multi-species (850 genomes)", n_params=498345436, near_duplicate=False, expected_ctx=5994, expected_frames=1, strand_mode="masked_6mer_forward", cap_score_type="token_llr_6mer_f0"),
    dict(model="nucleotide-transformer-500m-human-ref", family="NT-v1", corpus="Human reference (hg38)", n_params=485699306, near_duplicate=False, expected_ctx=5994, expected_frames=1, strand_mode="masked_6mer_forward", cap_score_type="token_llr_6mer_f0"),
    dict(model="nucleotide-transformer-500m-1000g", family="NT-v1", corpus="1000 Genomes (human)", n_params=485699306, near_duplicate=False, expected_ctx=5994, expected_frames=1, strand_mode="masked_6mer_forward", cap_score_type="token_llr_6mer_f0"),
    dict(model="nucleotide-transformer-2.5b-multi-species", family="NT-v1", corpus="Multi-species (850 genomes)", n_params=2547801226, near_duplicate=False, expected_ctx=5994, expected_frames=1, strand_mode="masked_6mer_forward", cap_score_type="token_llr_6mer_f0"),
    dict(model="hyenadna-tiny-1k-seqlen-hf", family="HyenaDNA", corpus="Human reference (hg38)", n_params=438144, near_duplicate=False, expected_ctx=1024, expected_frames=2, strand_mode="geom_logspace_fwd_rc", cap_score_type="site_llr_geom"),
    dict(model="hyenadna-small-32k-seqlen-hf", family="HyenaDNA", corpus="Human reference (hg38)", n_params=3281664, near_duplicate=False, expected_ctx=8192, expected_frames=2, strand_mode="geom_logspace_fwd_rc", cap_score_type="site_llr_geom"),
    dict(model="hyenadna-medium-160k-seqlen-hf", family="HyenaDNA", corpus="Human reference (hg38)", n_params=6554624, near_duplicate=False, expected_ctx=8192, expected_frames=2, strand_mode="geom_logspace_fwd_rc", cap_score_type="site_llr_geom"),
    dict(model="hyenadna-medium-450k-seqlen-hf", family="HyenaDNA", corpus="Human reference (hg38)", n_params=6554624, near_duplicate=False, expected_ctx=8192, expected_frames=2, strand_mode="geom_logspace_fwd_rc", cap_score_type="site_llr_geom"),
    dict(model="hyenadna-large-1m-seqlen-hf", family="HyenaDNA", corpus="Human reference (hg38)", n_params=6554624, near_duplicate=False, expected_ctx=8192, expected_frames=2, strand_mode="geom_logspace_fwd_rc", cap_score_type="site_llr_geom"),
    dict(model="evo2-7b-base", family="Evo2", corpus="OpenGenome2 (all domains, 8k ctx)", n_params=6481059584, near_duplicate=False, expected_ctx=1024, expected_frames=2, strand_mode="geom_logspace_fwd_rc", cap_score_type="site_llr_geom_lower_bound"),
    dict(model="evo2-7b", family="Evo2", corpus="OpenGenome2 (all domains, 1M ctx)", n_params=6581722880, near_duplicate=True, expected_ctx=1024, expected_frames=2, strand_mode="geom_logspace_fwd_rc", cap_score_type="site_llr_geom_lower_bound"),
    dict(model="gpn-msa-sapiens", family="GPN-MSA", corpus="100-vertebrate MSA (human)", n_params=85749510, near_duplicate=False, expected_ctx=128, expected_frames=1, strand_mode="masked_msa_bidirectional", cap_score_type="site_llr_msa"),
]
DNA_META = {d["model"]: d for d in DNA_MODELS}
NT_MODELS = [d["model"] for d in DNA_MODELS if d["family"].startswith("NT")]
HYENA_LONG_MODELS = [
    "hyenadna-small-32k-seqlen-hf",
    "hyenadna-medium-160k-seqlen-hf",
    "hyenadna-medium-450k-seqlen-hf",
    "hyenadna-large-1m-seqlen-hf",
]
INDEP_DNA_MODELS = [d["model"] for d in DNA_MODELS if not d["near_duplicate"]]
FAMILY_ORDER = ["NT-v2", "NT-v1", "HyenaDNA", "Evo2", "GPN-MSA"]

ESM2_MODELS = [
    ("esm2_t6_8M_UR50D", "ESM2_8M", 7512474),
    ("esm2_t12_35M_UR50D", "ESM2_35M", 33501394),
    ("esm2_t30_150M_UR50D", "ESM2_150M", 148140154),
    ("esm2_t33_650M_UR50D", "ESM2_650M", 651043254),
    ("esm2_t36_3B_UR50D", "ESM2_3B", 2839005634),
]

F6_MODELS = [
    "evo2-7b-base",
    "gpn-msa-sapiens",
    "nucleotide-transformer-v2-500m-multi-species",
    "nucleotide-transformer-2.5b-multi-species",
    "hyenadna-large-1m-seqlen-hf",
]
F6_CLASSES = [
    "cds1",
    "cds2",
    "cds3",
    "splice_donor",
    "splice_acceptor",
    "promoter",
    "utr5",
    "utr3",
    "enhancer_dELS",
    "conserved_noncoding",
]

NB = 2000
NB_F6 = 1000
N_PERM_MC = 20000


# --------------------------------------------------------------------------- fast numerical helpers
def norm_dist(df: pd.DataFrame, cols: list[str] = P_COLS) -> np.ndarray:
    p = np.clip(df[cols].to_numpy(dtype=np.float64), 1e-12, None)
    return p / p.sum(axis=1, keepdims=True)


def ci95(arr: np.ndarray) -> tuple[float, float]:
    a = np.asarray(arr, dtype=np.float64)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return np.nan, np.nan
    return float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))


def boot_mean(x: np.ndarray, nb: int, rng: np.random.Generator) -> np.ndarray:
    a = np.asarray(x, dtype=np.float64)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return np.full(nb, np.nan, dtype=np.float64)
    idx = rng.integers(0, len(a), size=(nb, len(a)))
    return a[idx].mean(axis=1)


def boot_mean_paired(x: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Paired-site bootstrap mean using shared site index matrix idx [nb, n_sites]."""
    nb = idx.shape[0]
    if idx.shape[1] == 0:
        return np.full(nb, np.nan, dtype=np.float64)
    a = np.asarray(x, dtype=np.float64)
    if len(a) != idx.shape[1]:
        raise ValueError(f"Paired bootstrap length mismatch: len(x)={len(a)} vs idx.shape[1]={idx.shape[1]}")
    if np.isfinite(a).all():
        return a[idx].mean(axis=1)
    if not np.isfinite(a).any():
        return np.full(nb, np.nan, dtype=np.float64)
    sampled = a[idx]
    valid = np.isfinite(sampled)
    counts = valid.sum(axis=1)
    sums = np.where(valid, sampled, 0.0).sum(axis=1)
    return np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)


def boot_auroc_vec(y: np.ndarray, x: np.ndarray, idx: np.ndarray, chunk: int = 400) -> np.ndarray:
    """Fast vectorized AUROC over bootstrap index matrix idx [nb, n]."""
    yb = np.asarray(y, dtype=bool)
    xf = np.asarray(x, dtype=np.float64)
    nb = idx.shape[0]
    out = np.empty(nb, dtype=np.float64)
    for s0 in range(0, nb, chunk):
        sl = idx[s0 : s0 + chunk]
        ym = yb[sl]
        xm = xf[sl]
        ranks = stats.rankdata(xm, axis=1)
        n1 = ym.sum(axis=1).astype(np.float64)
        n0 = (ym.shape[1] - n1).astype(np.float64)
        r1 = np.where(ym, ranks, 0.0).sum(axis=1)
        denom = n1 * n0
        out[s0 : s0 + chunk] = np.where(denom > 0, (r1 - n1 * (n1 + 1.0) / 2.0) / denom, np.nan)
    return out


def boot_spearman_vec(a: np.ndarray, b: np.ndarray, nb: int, rng: np.random.Generator, chunk: int = 250) -> np.ndarray:
    """Fast vectorized Spearman correlation bootstrap."""
    af = np.asarray(a, dtype=np.float64)
    bf = np.asarray(b, dtype=np.float64)
    ok = np.isfinite(af) & np.isfinite(bf)
    af, bf = af[ok], bf[ok]
    n = len(af)
    if n < 3:
        return np.full(nb, np.nan, dtype=np.float64)
    out = np.empty(nb, dtype=np.float64)
    for s0 in range(0, nb, chunk):
        m = min(chunk, nb - s0)
        idx = rng.integers(0, n, size=(m, n))
        ra = stats.rankdata(af[idx], axis=1)
        rb = stats.rankdata(bf[idx], axis=1)
        da = ra - ra.mean(axis=1, keepdims=True)
        db = rb - rb.mean(axis=1, keepdims=True)
        den = np.sqrt((da * da).sum(axis=1) * (db * db).sum(axis=1))
        out[s0 : s0 + m] = np.where(den > 0, (da * db).sum(axis=1) / den, np.nan)
    return out


def pearson_1d(x: np.ndarray, y: np.ndarray) -> float:
    xf = np.asarray(x, dtype=np.float64)
    yf = np.asarray(y, dtype=np.float64)
    dx = xf - xf.mean()
    dy = yf - yf.mean()
    den = np.sqrt((dx * dx).sum() * (dy * dy).sum())
    return float((dx * dy).sum() / den) if den > 0 else np.nan


def pearson_2d(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Row-wise Pearson r between [nb, n] matrices X and Y."""
    dX = X - X.mean(axis=1, keepdims=True)
    dY = Y - Y.mean(axis=1, keepdims=True)
    den = np.sqrt((dX * dX).sum(axis=1) * (dY * dY).sum(axis=1))
    return np.where(den > 0, (dX * dY).sum(axis=1) / den, np.nan)


def spearman_2d(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Row-wise Spearman rho between [nb, n] matrices X and Y."""
    rX = stats.rankdata(X, axis=1)
    rY = stats.rankdata(Y, axis=1)
    return pearson_2d(rX, rY)


def exact_or_mc_perm_p(x: np.ndarray, y: np.ndarray, kind: str = "spearman", seed: int = 1) -> tuple[float, float]:
    """Exact permutation p-value (all n! for n <= 8) or finite-sample MC p-value (b+1)/(M+1) for n > 8."""
    xf = np.asarray(x, dtype=np.float64)
    yf = np.asarray(y, dtype=np.float64)
    n = len(xf)
    if n < 3:
        return np.nan, np.nan
    if kind == "spearman":
        x0 = stats.rankdata(xf)
        y0 = stats.rankdata(yf)
    else:
        x0 = xf
        y0 = yf
    r0 = pearson_1d(x0, y0)
    if not np.isfinite(r0):
        return np.nan, np.nan
    dx = x0 - x0.mean()
    dx_norm = np.sqrt((dx * dx).sum())
    dy0 = y0 - y0.mean()
    dy_norm = np.sqrt((dy0 * dy0).sum())
    denom = dx_norm * dy_norm
    if denom <= 0:
        return np.nan, np.nan

    if n <= 8:
        perms = np.array(list(itertools.permutations(range(n))), dtype=np.intp)
        yp = dy0[perms]
        rs = (yp @ dx) / denom
        p = float(np.mean(np.abs(rs) >= abs(r0) - 1e-12))
    else:
        rng = np.random.default_rng(seed)
        # Vectorized random permutations via argsort of uniform draws
        keys = rng.random((N_PERM_MC, n))
        perms = np.argsort(keys, axis=1)
        yp = dy0[perms]
        rs = (yp @ dx) / denom
        # Phipson & Smyth (2010) finite-sample Monte Carlo p-value: (b + 1) / (M + 1)
        p = float((np.sum(np.abs(rs) >= abs(r0) - 1e-12) + 1) / (len(rs) + 1))
    return float(r0), p


# --------------------------------------------------------------------------- file discovery
def find_prespec_v2_file(model: str, reduced: bool, results_dir: Path) -> tuple[Path | None, str]:
    """Return (path, source_dir_tag) for a model's v2 pre-specified site scores."""
    if reduced:
        # Both prespec_scores_v2 and prespec_scores_reduced_v2 are v2 matched-context.
        # Prefer prespec_scores_v2 if present (already has full 24k which includes all 2,400 reduced sites),
        # else prespec_scores_reduced_v2.
        for dname in ("prespec_scores_v2", "prespec_scores_reduced_v2"):
            p = results_dir / dname / f"{model}.parquet"
            if p.exists():
                return p, dname
        return None, "missing"
    else:
        p = results_dir / "prespec_scores_v2" / f"{model}.parquet"
        if p.exists():
            return p, "prespec_scores_v2"
        # For near-duplicate evo2-7b only, allow reduced_v2 fallback in full mode (explicitly logged)
        if model == "evo2-7b":
            pr = results_dir / "prespec_scores_reduced_v2" / f"{model}.parquet"
            if pr.exists():
                return pr, "prespec_scores_reduced_v2"
        return None, "missing"


def find_partA_v2_file(model: str, results_dir: Path) -> Path | None:
    p = results_dir / "partA_scores_v2" / f"{model}.parquet"
    return p if p.exists() else None


def find_nt_cap_v2_file(model: str, axis: str, results_dir: Path) -> Path | None:
    if axis == "clinvar":
        p = results_dir / f"nt_diag_{model}_ctx5994_f0_ho.parquet"
    else:
        p = results_dir / f"nt_tok_mendel_{model}_ctx5994_f0_ho.parquet"
    return p if p.exists() else None


def load_released_predictions(main_dir: Path) -> dict[str, pd.DataFrame]:
    """Load benchmark released prediction columns (oriented higher = more pathogenic)."""
    rel = {}
    for axis, dname, cols in [
        ("clinvar", "clinvar_vs_benign", ["Evo2_7B", "Evo2_40B", "NT_2.5B_MS", "GPN-MSA"]),
        ("mendel", "omim_traitgym", ["Evo2_7B", "Evo2_40B", "NT_2.5B_MS", "GPN-MSA"]),
    ]:
        t = pd.read_parquet(main_dir / "data" / dname / "test.parquet")[["chrom", "pos", "ref", "alt"]].copy()
        t["chrom"] = bare(t["chrom"]).to_numpy()
        for col in cols:
            t[col] = -pd.read_parquet(main_dir / "data" / dname / "predictions" / f"{col}.parquet").iloc[:, 0].to_numpy(np.float64)
        if axis == "mendel":
            p1b = main_dir / "data/traitgym/mendelian_traits_matched_9/features/evo2_1b_base_LLR.parquet"
            if p1b.exists():
                t["Evo2_1B"] = -pd.read_parquet(p1b).iloc[:, 0].to_numpy(np.float64)
        rel[axis] = t.drop_duplicates(["chrom", "pos", "ref", "alt"]).reset_index(drop=True)
    return rel


# --------------------------------------------------------------------------- core pipeline
def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="10-point Pre-Publication Verification & Data-Table Pipeline (CPU-only)")
    ap.add_argument("--reduced", action="store_true", help="Run on 2,400 reduced prespec sites + 1,000 random sites + all held-out capability variants")
    ap.add_argument(
        "--data-dir",
        type=Path,
        default=HERE,
        help="Directory containing cached score parquets under results/ (or set BEYOND_PERPLEXITY_DATA_DIR)",
    )
    ap.add_argument(
        "--main-dir",
        type=Path,
        default=MAIN,
        help="Directory containing released benchmark tables under data/ and results/ (or set BEYOND_PERPLEXITY_MAIN_DIR)",
    )
    ap.add_argument(
        "--prespec-dir",
        type=Path,
        default=None,
        help="Directory containing prespec/sites.tsv and prespec/capability_variants.tsv (default: <repo>/prespec if present else <data-dir>/prespec)",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=PROJECT_ROOT / "results",
        help="Output directory for generated tables/ and verification_checklist.json (default: <repo>/results)",
    )
    args = ap.parse_args()
    reduced = bool(args.reduced)

    data_dir = args.data_dir.resolve()
    main_dir = args.main_dir.resolve()
    results_dir = data_dir / "results" if (data_dir / "results").exists() else data_dir
    if args.prespec_dir is not None:
        prespec_dir = args.prespec_dir.resolve()
    elif (PROJECT_ROOT / "prespec" / "sites.tsv").exists():
        prespec_dir = PROJECT_ROOT / "prespec"
    else:
        prespec_dir = data_dir / "prespec"

    out_dir = args.out_dir.resolve()
    tables_dir = out_dir / ("tables_reduced" if reduced else "tables")
    tables_dir.mkdir(parents=True, exist_ok=True)
    checklist_path = out_dir / ("verification_checklist_reduced.json" if reduced else "verification_checklist.json")

    mode_str = "REDUCED (2,400 prespec + 1,000 random + full held-out cap)" if reduced else "FULL (24,000 prespec + 3,000 random + full held-out cap)"
    print(f"=== 80_pub_verify.py | mode={mode_str} | paired-site bootstrap | CPU-ONLY ===")

    # Load master site & variant tables
    S_full = pd.read_csv(prespec_dir / "sites.tsv", sep="\t", dtype={"chrom": str})
    S_full["chrom"] = bare(S_full["chrom"]).to_numpy()
    S_full["softmasked"] = S_full["softmasked"].astype(bool)
    S_eval = S_full[S_full["reduced"]].reset_index(drop=True) if reduced else S_full.reset_index(drop=True)

    C_ho = pd.read_csv(prespec_dir / "capability_variants.tsv", sep="\t", dtype={"chrom": str})
    C_ho["chrom"] = bare(C_ho["chrom"]).to_numpy()

    V_partA = pd.read_parquet(results_dir / "partA_variants.parquet")
    V_partA["chrom"] = bare(V_partA["chrom"]).to_numpy()
    R_rand_all = V_partA[V_partA["set"] == "random"][["chrom", "pos", "ref"]].reset_index(drop=True)
    R_rand = R_rand_all.iloc[:1000].reset_index(drop=True) if reduced else R_rand_all

    # -----------------------------------------------------------------------
    # AUDIT A: Random-Site Autosomes (chr1-22) & Zero Benchmark/Prespec Overlap
    # -----------------------------------------------------------------------
    autosomes = {str(i) for i in range(1, 23)}
    rand_chroms = set(R_rand_all["chrom"].astype(str).unique())
    assert rand_chroms <= autosomes, f"Random sites contain non-autosomal chromosomes: {sorted(rand_chroms - autosomes)}"
    rand_coords = set(zip(R_rand_all["chrom"].astype(str), R_rand_all["pos"].astype(int)))
    overlap_targets: list[tuple[str, pd.DataFrame]] = [
        ("prespec_sites_24k", S_full[["chrom", "pos"]]),
        ("prespec_capability_variants_ho", C_ho[["chrom", "pos"]]),
        ("partA_mendel", V_partA[V_partA["set"] == "mendel"][["chrom", "pos"]]),
        ("partA_clinvar", V_partA[V_partA["set"] == "clinvar"][["chrom", "pos"]]),
        ("partA_brca1", V_partA[V_partA["set"] == "brca1"][["chrom", "pos"]]),
    ]
    for label, fname in [
        ("full_clinvar_variants", "variants.parquet"),
        ("full_traitgym_mendelian", "variants_tg_mendelian.parquet"),
        ("full_sge_variants", "variants_sge.parquet"),
    ]:
        fp = main_dir / "results" / fname
        if fp.exists():
            t_ov = pd.read_parquet(fp, columns=["chrom", "pos"])
            t_ov["chrom"] = bare(t_ov["chrom"]).to_numpy()
            overlap_targets.append((label, t_ov))
    overlap_rows = []
    for tname, tdf in overlap_targets:
        tcoords = set(zip(tdf["chrom"].astype(str), tdf["pos"].astype(int)))
        n_ov = len(rand_coords & tcoords)
        overlap_rows.append(
            dict(
                target_table=tname,
                n_random_sites=len(rand_coords),
                n_target_unique_positions=len(tcoords),
                n_coordinate_overlaps=int(n_ov),
                passed=bool(n_ov == 0),
            )
        )
    df_overlap_audit = pd.DataFrame(overlap_rows)
    df_overlap_audit.to_csv(tables_dir / "table_audit_random_site_overlap.csv", index=False)
    total_rand_overlaps = int(df_overlap_audit["n_coordinate_overlaps"].sum())
    assert total_rand_overlaps == 0, f"Detected {total_rand_overlaps} random-site overlaps with benchmark/prespec coordinates!"
    print(f"  [audit] Random sites: {len(rand_coords):,} unique positions strictly on autosomes chr1-22; 0 overlaps across {len(overlap_rows)} benchmark/prespec tables.")

    REL = load_released_predictions(main_dir)

    # Deterministic RNGs
    rng_site = np.random.default_rng(20261127)
    rng_unm = np.random.default_rng(20261128)
    rng_msk = np.random.default_rng(20261129)
    rng_cap = np.random.default_rng(20261130)
    rng_esm = np.random.default_rng(20261201)
    rng_f6 = np.random.default_rng(20261202)
    rng_s2 = np.random.default_rng(20261203)

    # Shared PAIRED variant bootstrap indices across all models
    vidx_ho = {
        st: rng_cap.integers(0, int((C_ho["set"] == st).sum()), size=(NB, int((C_ho["set"] == st).sum())))
        for st in ("clinvar", "mendel")
    }

    # Shared PAIRED genomic-site bootstrap indices across all 14+1 DNA checkpoints & 5 model families
    sidx_rand = rng_site.integers(0, len(R_rand), size=(NB, len(R_rand)))
    sidx_cls: dict[str, np.ndarray] = {}
    sidx_unm: dict[str, np.ndarray] = {}
    sidx_msk: dict[str, np.ndarray] = {}
    for cls in SITE_CLASS_ORDER:
        sub_s = S_eval[S_eval["cls"] == cls]
        n_c = len(sub_s)
        n_u = int((~sub_s["softmasked"]).sum())
        n_m = int(sub_s["softmasked"].sum())
        sidx_cls[cls] = rng_site.integers(0, n_c, size=(NB, n_c))
        if n_u == n_c:
            sidx_unm[cls] = sidx_cls[cls]
        elif n_u > 0:
            sidx_unm[cls] = rng_unm.integers(0, n_u, size=(NB, n_u))
        else:
            sidx_unm[cls] = np.empty((NB, 0), dtype=np.intp)
        sidx_msk[cls] = rng_msk.integers(0, n_m, size=(NB, n_m)) if n_m > 0 else np.empty((NB, 0), dtype=np.intp)

    s3_defs = [
        ("coding", COD_CLASSES),
        ("regulatory", REG_CLASSES),
        ("enhancer_dELS", ["enhancer_dELS"]),
        ("promoter", ["promoter"]),
        ("utr5", ["utr5"]),
        ("utr3", ["utr3"]),
    ]
    sidx_s3_msk: dict[str, np.ndarray] = {}
    for sname, ks in s3_defs:
        n_m_pool = int(S_eval[S_eval["cls"].isin(ks) & S_eval["softmasked"]].shape[0])
        sidx_s3_msk[sname] = rng_msk.integers(0, n_m_pool, size=(NB, n_m_pool)) if n_m_pool > 0 else np.empty((NB, 0), dtype=np.intp)

    # -----------------------------------------------------------------------
    # CHECKLIST #2: Strand Math Verification (all autoregressive v2 parquets)
    # -----------------------------------------------------------------------
    strand_rows = []
    for dname in ("prespec_scores_v2", "prespec_scores_reduced_v2", "partA_scores_v2"):
        ddir = results_dir / dname
        if not ddir.exists():
            continue
        for fpath in sorted(ddir.glob("*.parquet")):
            df = pd.read_parquet(fpath)
            if not all(c in df.columns for c in PFWD_COLS):
                continue
            p = df[P_COLS].to_numpy(np.float64)
            pf = df[PFWD_COLS].to_numpy(np.float64)
            has_prc = all(c in df.columns for c in PRC_COLS)
            pr = df[PRC_COLS].to_numpy(np.float64) if has_prc else np.full_like(p, np.nan)

            ok_p = np.isfinite(p).all(axis=1)
            ok_both = ok_p & np.isfinite(pf).all(axis=1) & np.isfinite(pr).all(axis=1)
            sum_err_all = float(np.abs(p[ok_p].sum(axis=1) - 1.0).max()) if ok_p.any() else np.nan
            sum_err_both = float(np.abs(p[ok_both].sum(axis=1) - 1.0).max()) if ok_both.any() else np.nan
            p_min = float(p[ok_p].min()) if ok_p.any() else np.nan

            if ok_both.any():
                pfc = np.clip(pf[ok_both], 1e-12, None)
                prc = np.clip(pr[ok_both], 1e-12, None)
                pg = p[ok_both]
                llr_g = np.log2(pg[:, :, None]) - np.log2(pg[:, None, :])
                llr_f = np.log2(pfc[:, :, None]) - np.log2(pfc[:, None, :])
                llr_r = np.log2(prc[:, :, None]) - np.log2(prc[:, None, :])
                max_llr_err = float(np.abs(llr_g - 0.5 * (llr_f + llr_r)).max())
            else:
                max_llr_err = np.nan

            ri = df.loc[ok_p, "ref"].map(BI).to_numpy()
            s_ref = -np.log2(p[ok_p][np.arange(ok_p.sum()), ri])
            s_ref_min = float(s_ref.min()) if len(s_ref) else np.nan
            s_ref_max = float(s_ref.max()) if len(s_ref) else np.nan
            s_ref_mean = float(s_ref.mean()) if len(s_ref) else np.nan

            row_pass = (
                has_prc
                and ok_p.sum() > 0
                and np.isfinite(sum_err_all)
                and sum_err_all < 1e-6
                and np.isfinite(sum_err_both)
                and sum_err_both < 1e-12
                and np.isfinite(p_min)
                and p_min > 0.0
                and np.isfinite(max_llr_err)
                and max_llr_err < 1e-11
                and np.isfinite(s_ref_min)
                and s_ref_min >= 0.0
            )
            strand_rows.append(
                dict(
                    directory=dname,
                    file=fpath.name,
                    model=fpath.stem,
                    n_rows=int(len(df)),
                    n_finite_p=int(ok_p.sum()),
                    n_both_strands=int(ok_both.sum()),
                    n_single_strand_fallback=int(ok_p.sum() - ok_both.sum()),
                    max_sum_err_all=sum_err_all,
                    max_sum_err_both=sum_err_both,
                    min_p_geom=p_min,
                    max_llr_identity_err=max_llr_err,
                    min_s_ref_bits=s_ref_min,
                    mean_s_ref_bits=s_ref_mean,
                    max_s_ref_bits=s_ref_max,
                    passed=bool(row_pass),
                )
            )
    df_check2 = pd.DataFrame(strand_rows)
    df_check2.to_csv(tables_dir / "table_check2_strand_math.csv", index=False)

    # -----------------------------------------------------------------------
    # LOAD ALL 15 DNA MODELS: Site-level L (prespec + random) & Held-out Capability
    # -----------------------------------------------------------------------
    rows_F2: list[dict] = []
    rows_S3: list[dict] = []
    rows_missing_audit: list[dict] = []
    BOOT_CLS: dict[tuple[str, str], np.ndarray] = {}
    BOOT_UNM: dict[tuple[str, str], np.ndarray] = {}
    BOOT_MSK: dict[tuple[str, str], np.ndarray] = {}
    PRESPEC_DF: dict[str, pd.DataFrame] = {}
    PRESPEC_META: dict[str, dict] = {}
    CAP_RES: dict[tuple[str, str], dict] = {}
    CAP_BOOT: dict[tuple[str, str], np.ndarray] = {}

    # Precompute released capability on held-out sets (with exact same bootstrap indices)
    REL_CAP: dict[tuple[str, str], dict] = {}
    REL_BOOT: dict[tuple[str, str], np.ndarray] = {}
    for axis in ("clinvar", "mendel"):
        v = C_ho[C_ho["set"] == axis].reset_index(drop=True)
        v = v.merge(REL[axis], on=["chrom", "pos", "ref", "alt"], how="left")
        y = v["y"].to_numpy(dtype=int)
        for col in [c for c in ["Evo2_1B", "Evo2_7B", "Evo2_40B", "NT_2.5B_MS", "GPN-MSA"] if c in v.columns]:
            x = v[col].to_numpy(np.float64)
            ok = np.isfinite(x)
            xf = np.where(ok, x, np.nanmedian(x[ok]))
            au = float(auroc(y, xf))
            bt = boot_auroc_vec(y, xf, vidx_ho[axis])
            lo, hi = ci95(bt)
            REL_CAP[(col, axis)] = dict(auroc=au, lo=lo, hi=hi, n=int(len(v)), n_missing=int((~ok).sum()), scores=xf)
            REL_BOOT[(col, axis)] = bt

    for meta in DNA_MODELS:
        m = meta["model"]
        fam = meta["family"]
        ndup = meta["near_duplicate"]
        pf, psrc = find_prespec_v2_file(m, reduced, results_dir)
        pa = find_partA_v2_file(m, results_dir)

        # Infer actual metadata from parquets
        l_ctx = np.nan
        l_frames = np.nan
        n_params_obs = meta["n_params"]
        n_prespec_obs = 0
        n_random_obs = 0
        cap_ctx = np.nan

        if pf is not None:
            s_df = pd.read_parquet(pf)
            s_df["chrom"] = bare(s_df["chrom"]).to_numpy()
            if "ctx" in s_df.columns and s_df["ctx"].notna().any():
                l_ctx = int(s_df["ctx"].dropna().iloc[0])
            else:
                l_ctx = meta["expected_ctx"]
            if "n_frames" in s_df.columns and s_df["n_frames"].notna().any():
                l_frames = int(s_df["n_frames"].dropna().iloc[0])
            else:
                l_frames = meta["expected_frames"]
            if "n_params" in s_df.columns and s_df["n_params"].notna().any():
                n_params_obs = int(s_df["n_params"].dropna().iloc[0])

            # Merge with S_eval (note: for evo2-7b in full mode if only reduced_v2 exists, merge still works on 2,400 sites)
            d = S_eval.merge(
                s_df.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]),
                on=["chrom", "pos"],
                how="left",
            )
            ok_site = d["p_A"].notna().to_numpy()
            n_prespec_obs = int(ok_site.sum())

            P = norm_dist(d)
            idx_n = np.arange(len(d))
            ri = d["ref"].map(BI).to_numpy()
            d["s_ref"] = -np.log2(P[idx_n, ri])
            d["H"] = -(P * np.log2(P)).sum(axis=1)
            d["top1"] = (P.argmax(axis=1) == ri).astype(np.float64)
            d.loc[~ok_site, ["s_ref", "H", "top1"]] = np.nan
            if "p_true_token" in d.columns and d["p_true_token"].notna().any():
                tok_ok = ok_site & d["p_true_token"].notna().to_numpy()
                d["tok_per_nt"] = np.where(
                    tok_ok,
                    -np.log2(np.clip(d["p_true_token"].to_numpy(np.float64), 1e-300, None)) / 6.0,
                    np.nan,
                )
            else:
                d["tok_per_nt"] = np.nan

            PRESPEC_DF[m] = d

            # Genome-wide random sites
            if pa is not None:
                g = pd.read_parquet(pa)
                g["chrom"] = bare(g["chrom"]).to_numpy()
                r = R_rand.merge(
                    g.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]),
                    on=["chrom", "pos"],
                    how="left",
                )
                ok_r = r["p_A"].notna().to_numpy()
                n_random_obs = int(ok_r.sum())
                if n_random_obs > 0:
                    Pg = norm_dist(r)
                    ri_r = r["ref"].map(BI).to_numpy()
                    sg = -np.log2(Pg[np.arange(len(r)), ri_r])
                    Hg = -(Pg * np.log2(Pg)).sum(axis=1)
                    top1g = (Pg.argmax(axis=1) == ri_r).astype(np.float64)
                    sg[~ok_r] = np.nan
                    Hg[~ok_r] = np.nan
                    top1g[~ok_r] = np.nan
                    if "p_true_token" in r.columns and r["p_true_token"].notna().any():
                        tok_r = np.where(
                            ok_r & r["p_true_token"].notna().to_numpy(),
                            -np.log2(np.clip(r["p_true_token"].to_numpy(np.float64), 1e-300, None)) / 6.0,
                            np.nan,
                        )
                        tok_r_mean = float(np.nanmean(tok_r))
                    else:
                        tok_r_mean = np.nan
                    bt_g = boot_mean_paired(sg, sidx_rand)
                    BOOT_CLS[(m, "genome_wide_random")] = bt_g
                    lo_g, hi_g = ci95(bt_g)
                    rows_F2.append(
                        dict(
                            model=m,
                            family=fam,
                            near_duplicate=ndup,
                            cls="genome_wide_random",
                            L=float(np.nanmean(sg)),
                            L_lo=lo_g,
                            L_hi=hi_g,
                            L_unmasked=np.nan,
                            L_unmasked_lo=np.nan,
                            L_unmasked_hi=np.nan,
                            H=float(np.nanmean(Hg)),
                            top1=float(np.nanmean(top1g)),
                            L_token_per_nt=tok_r_mean,
                            dL_neutral=np.nan,
                            dL_neutral_lo=np.nan,
                            dL_neutral_hi=np.nan,
                            dL_neutral_unmasked=np.nan,
                            dL_neutral_unmasked_lo=np.nan,
                            dL_neutral_unmasked_hi=np.nan,
                            n=n_random_obs,
                            n_unmasked=np.nan,
                            frac_softmasked=np.nan,
                        )
                    )

            # 12 pre-specified site classes (paired genomic-site bootstrap across all checkpoints)
            class_rows_m = []
            for cls in SITE_CLASS_ORDER:
                sub = d[d["cls"] == cls]
                sub_u = sub[~sub["softmasked"]]
                sub_m = sub[sub["softmasked"]]
                bt_all = boot_mean_paired(sub["s_ref"].to_numpy(np.float64), sidx_cls[cls])
                if len(sub_u) == len(sub):
                    bt_unm = bt_all
                else:
                    bt_unm = boot_mean_paired(sub_u["s_ref"].to_numpy(np.float64), sidx_unm[cls])
                bt_msk = boot_mean_paired(sub_m["s_ref"].to_numpy(np.float64), sidx_msk[cls])
                BOOT_CLS[(m, cls)] = bt_all
                BOOT_UNM[(m, cls)] = bt_unm
                BOOT_MSK[(m, cls)] = bt_msk

                lo_a, hi_a = ci95(bt_all)
                lo_u, hi_u = ci95(bt_unm)
                n_a = int(sub["s_ref"].notna().sum())
                n_u = int(sub_u["s_ref"].notna().sum())
                class_rows_m.append(
                    dict(
                        model=m,
                        family=fam,
                        near_duplicate=ndup,
                        cls=cls,
                        L=float(sub["s_ref"].mean()) if n_a > 0 else np.nan,
                        L_lo=lo_a,
                        L_hi=hi_a,
                        L_unmasked=float(sub_u["s_ref"].mean()) if n_u > 0 else np.nan,
                        L_unmasked_lo=lo_u,
                        L_unmasked_hi=hi_u,
                        H=float(sub["H"].mean()) if n_a > 0 else np.nan,
                        top1=float(sub["top1"].mean()) if n_a > 0 else np.nan,
                        L_token_per_nt=float(sub["tok_per_nt"].mean()) if sub["tok_per_nt"].notna().any() else np.nan,
                        dL_neutral=np.nan,
                        dL_neutral_lo=np.nan,
                        dL_neutral_hi=np.nan,
                        dL_neutral_unmasked=np.nan,
                        dL_neutral_unmasked_lo=np.nan,
                        dL_neutral_unmasked_hi=np.nan,
                        n=n_a,
                        n_unmasked=n_u,
                        frac_softmasked=float(sub.loc[sub["s_ref"].notna(), "softmasked"].mean()) if n_a > 0 else np.nan,
                    )
                )

            # Compute dL_neutral & dL_neutral_unmasked for each class
            l_neut = next((r["L"] for r in class_rows_m if r["cls"] == "control_neutral"), np.nan)
            bt_neut = BOOT_CLS[(m, "control_neutral")]
            for r in class_rows_m:
                cls = r["cls"]
                r["dL_neutral"] = float(l_neut - r["L"]) if np.isfinite(r["L"]) else np.nan
                r["dL_neutral_lo"], r["dL_neutral_hi"] = ci95(bt_neut - BOOT_CLS[(m, cls)])
                r["dL_neutral_unmasked"] = float(l_neut - r["L_unmasked"]) if np.isfinite(r["L_unmasked"]) else np.nan
                r["dL_neutral_unmasked_lo"], r["dL_neutral_unmasked_hi"] = ci95(bt_neut - BOOT_UNM[(m, cls)])
            rows_F2.extend(class_rows_m)

            # Table S3: Repeat-matched vs unmatched comparison for 6 functional summaries
            by_cls_map = {r["cls"]: r for r in class_rows_m}
            for sname, ks in s3_defs:
                sub_all_full = d[d["cls"].isin(ks)]
                sub_all = sub_all_full[sub_all_full["s_ref"].notna()]
                sub_unm = sub_all[~sub_all["softmasked"]]
                sub_msk_full = sub_all_full[sub_all_full["softmasked"]]
                sub_msk = sub_all[sub_all["softmasked"]]
                frac_sm = float(sub_all["softmasked"].mean()) if len(sub_all) else np.nan

                # Equal-weight class mean for L_all & L_unmasked (matches table_F3_summary exactly)
                L_all_val = float(np.mean([by_cls_map[k]["L"] for k in ks]))
                L_unm_val = float(np.mean([by_cls_map[k]["L_unmasked"] for k in ks]))
                bt_a = np.mean([BOOT_CLS[(m, k)] for k in ks], axis=0)
                bt_u = np.mean([BOOT_UNM[(m, k)] for k in ks], axis=0)
                lo_a, hi_a = ci95(bt_a)
                lo_u, hi_u = ci95(bt_u)

                # Masked-only sites (paired site bootstrap across models)
                if len(sub_msk) > 0:
                    L_msk_val = float(sub_msk["s_ref"].mean())
                    bt_m_pool = boot_mean_paired(sub_msk_full["s_ref"].to_numpy(np.float64), sidx_s3_msk[sname])
                    lo_m, hi_m = ci95(bt_m_pool)
                else:
                    L_msk_val, lo_m, hi_m = np.nan, np.nan, np.nan

                dL_all = float(l_neut - L_all_val)
                dL_all_lo, dL_all_hi = ci95(bt_neut - bt_a)
                dL_unm = float(l_neut - L_unm_val)
                dL_unm_lo, dL_unm_hi = ci95(bt_neut - bt_u)
                rows_S3.append(
                    dict(
                        model=m,
                        family=fam,
                        near_duplicate=ndup,
                        summary=sname,
                        frac_softmasked=frac_sm,
                        n_all=int(len(sub_all)),
                        n_unmasked=int(len(sub_unm)),
                        n_masked=int(len(sub_msk)),
                        L_all=L_all_val,
                        L_all_lo=lo_a,
                        L_all_hi=hi_a,
                        L_unmasked=L_unm_val,
                        L_unmasked_lo=lo_u,
                        L_unmasked_hi=hi_u,
                        L_masked_only=L_msk_val,
                        L_masked_only_lo=lo_m,
                        L_masked_only_hi=hi_m,
                        dL_neutral_all=dL_all,
                        dL_neutral_all_lo=dL_all_lo,
                        dL_neutral_all_hi=dL_all_hi,
                        dL_neutral_unmasked=dL_unm,
                        dL_neutral_unmasked_lo=dL_unm_lo,
                        dL_neutral_unmasked_hi=dL_unm_hi,
                        repeat_inflation_bits=float(dL_all - dL_unm),
                    )
                )

        # Held-out Capability (ClinVar 2,841 & Mendelian 1,240)
        n_cv_obs, n_mn_obs = 0, 0
        for axis in ("clinvar", "mendel"):
            v = C_ho[C_ho["set"] == axis].reset_index(drop=True)
            y = v["y"].to_numpy(dtype=int)
            if fam.startswith("NT"):
                cf = find_nt_cap_v2_file(m, axis, results_dir)
                if cf is None:
                    continue
                cap_ctx = 5994
                t = pd.read_parquet(cf)
                t["chrom"] = bare(t["chrom"]).to_numpy()
                vm = v.merge(
                    t[["chrom", "pos", "ref", "alt", "llr_token", "llr_marg"]].drop_duplicates(["chrom", "pos", "ref", "alt"]),
                    on=["chrom", "pos", "ref", "alt"],
                    how="left",
                )
                x = -vm["llr_token"].to_numpy(np.float64)
            else:
                if pa is None:
                    continue
                t = pd.read_parquet(pa)
                t["chrom"] = bare(t["chrom"]).to_numpy()
                if "ctx" in t.columns and t["ctx"].notna().any():
                    cap_ctx = int(t["ctx"].dropna().iloc[0])
                else:
                    cap_ctx = meta["expected_ctx"]
                vm = v.merge(
                    t.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]),
                    on=["chrom", "pos"],
                    how="left",
                )
                P = norm_dist(vm)
                n_idx = np.arange(len(vm))
                x = np.log2(P[n_idx, vm["ref"].map(BI).to_numpy()]) - np.log2(P[n_idx, vm["alt"].map(BI).to_numpy()])
                x[vm["p_A"].isna().to_numpy()] = np.nan

            ok = np.isfinite(x)
            n_ok = int(ok.sum())
            n_miss = int((~ok).sum())
            if axis == "clinvar":
                n_cv_obs = n_ok
            else:
                n_mn_obs = n_ok

            # Strict >= 99% coverage guard (tightened from 90%) + complete-case sensitivity audit
            if ok.mean() >= 0.99:
                xf = np.where(ok, x, np.nanmedian(x[ok]))
                au = float(auroc(y, xf))
                au_cc = float(auroc(y[ok], x[ok]))
                bt = boot_auroc_vec(y, xf, vidx_ho[axis])
                lo, hi = ci95(bt)
                CAP_RES[(m, axis)] = dict(
                    auroc=au,
                    auroc_complete_case=au_cc,
                    lo=lo,
                    hi=hi,
                    E=1.0 - au,
                    n=len(v),
                    n_ok=n_ok,
                    n_missing=n_miss,
                )
                CAP_BOOT[(m, axis)] = bt
                rows_missing_audit.append(
                    dict(
                        model=m,
                        family=fam,
                        near_duplicate=ndup,
                        axis=axis,
                        n_total=int(len(v)),
                        n_observed=n_ok,
                        n_missing=n_miss,
                        missing_frac=float(n_miss / len(v)),
                        coverage_frac=float(n_ok / len(v)),
                        auroc_median_imputed=au,
                        auroc_complete_case_drop=au_cc,
                        delta_auroc_impute_minus_drop=float(au - au_cc),
                        abs_delta_auroc=float(abs(au - au_cc)),
                    )
                )
            else:
                raise RuntimeError(
                    f"Coverage below 99% threshold for {m} on {axis}: {n_ok}/{len(v)} ({ok.mean()*100:.2f}%)"
                )

        PRESPEC_META[m] = dict(
            prespec_src=psrc,
            n_params=n_params_obs,
            L_context_bp=l_ctx,
            L_frames=l_frames,
            cap_context_bp=cap_ctx,
            n_prespec_sites=n_prespec_obs,
            n_random_sites=n_random_obs,
            n_clinvar=n_cv_obs,
            n_mendel=n_mn_obs,
        )

    df_F2 = pd.DataFrame(rows_F2)
    df_F2.to_csv(tables_dir / "table_F2_site_classes.csv", index=False)

    df_S3 = pd.DataFrame(rows_S3)
    df_S3.to_csv(tables_dir / "table_S3_repeat_matched.csv", index=False)

    # Complete-case sensitivity audit & explicit missing-count assertions
    df_missing_audit = pd.DataFrame(rows_missing_audit)
    df_missing_audit.to_csv(tables_dir / "table_audit_missing_complete_case.csv", index=False)
    ma_mn = df_missing_audit[df_missing_audit["axis"] == "mendel"]
    ma_cv_nt = df_missing_audit[(df_missing_audit["axis"] == "clinvar") & (df_missing_audit["family"].str.startswith("NT"))]
    ma_cv_other = df_missing_audit[(df_missing_audit["axis"] == "clinvar") & (~df_missing_audit["family"].str.startswith("NT"))]
    assert int(ma_mn["n_missing"].max()) == 0, f"Expected 0 missing on Mendelian, found {ma_mn['n_missing'].max()}"
    assert int(ma_cv_other["n_missing"].max()) == 0, f"Expected 0 missing on ClinVar for non-NT, found {ma_cv_other['n_missing'].max()}"
    assert set(ma_cv_nt["n_missing"].unique()) == {2}, f"Expected 2/2,841 missing on ClinVar for NT, found {ma_cv_nt['n_missing'].unique()}"
    max_abs_delta_auroc = float(df_missing_audit["abs_delta_auroc"].max())
    assert max_abs_delta_auroc <= 0.0002, f"Complete-case sensitivity exceeded 0.0002: {max_abs_delta_auroc:.6f}"
    print(
        f"  [audit] Missing scores: 0/1,240 Mendelian (all 15); 0/2,841 ClinVar (non-NT); "
        f"2/2,841 (0.070%) ClinVar (7 NT); complete-case max |ΔAUROC| = {max_abs_delta_auroc:.6f} <= 0.0002."
    )

    # -----------------------------------------------------------------------
    # TABLE F3: Main model summary table (15 DNA models)
    # -----------------------------------------------------------------------
    REL_MAP = {
        "evo2-7b-base": "Evo2_7B",
        "evo2-7b": "Evo2_7B",
        "nucleotide-transformer-2.5b-multi-species": "NT_2.5B_MS",
        "gpn-msa-sapiens": "GPN-MSA",
    }
    SB: dict[tuple[str, str], np.ndarray] = {}
    rows_F3 = []
    for meta in DNA_MODELS:
        m = meta["model"]
        fam = meta["family"]
        Lm = df_F2[df_F2["model"] == m].set_index("cls")
        if len(Lm) == 0:
            continue

        row = dict(
            model=m,
            family=fam,
            corpus=meta["corpus"],
            near_duplicate=meta["near_duplicate"],
            n_params=PRESPEC_META[m]["n_params"],
        )

        # Genome-wide random
        if (m, "genome_wide_random") in BOOT_CLS:
            SB[(m, "genome")] = BOOT_CLS[(m, "genome_wide_random")]
            row["L_genome"] = float(Lm.loc["genome_wide_random", "L"])
            row["L_genome_lo"], row["L_genome_hi"] = ci95(SB[(m, "genome")])
        else:
            row["L_genome"] = row["L_genome_lo"] = row["L_genome_hi"] = np.nan

        # Composite & single-class L summaries
        for nm, ks, boot_dict, col in [
            ("coding", COD_CLASSES, BOOT_CLS, "L"),
            ("coding_unmasked", COD_CLASSES, BOOT_UNM, "L_unmasked"),
            ("regulatory", REG_CLASSES, BOOT_CLS, "L"),
            ("regulatory_unmasked", REG_CLASSES, BOOT_UNM, "L_unmasked"),
            ("neutral", ["control_neutral"], BOOT_CLS, "L"),
            ("repeat", ["control_repeat"], BOOT_CLS, "L"),
            ("splice_donor", ["splice_donor"], BOOT_CLS, "L"),
            ("splice_donor_unmasked", ["splice_donor"], BOOT_UNM, "L_unmasked"),
            ("splice_acceptor", ["splice_acceptor"], BOOT_CLS, "L"),
        ]:
            bt = np.mean([boot_dict[(m, k)] for k in ks], axis=0)
            SB[(m, nm)] = bt
            if nm != "splice_donor_unmasked":
                row[f"L_{nm}"] = float(Lm.loc[ks, col].mean())
                row[f"L_{nm}_lo"], row[f"L_{nm}_hi"] = ci95(bt)
            else:
                row[f"L_{nm}"] = float(Lm.loc[ks, col].mean())

        # Differences vs own neutral control
        for short_nm, target_nm in [
            ("dL_coding", "coding"),
            ("dL_coding_unm", "coding_unmasked"),
            ("dL_reg", "regulatory"),
            ("dL_reg_unm", "regulatory_unmasked"),
        ]:
            row[short_nm] = float(row["L_neutral"] - row[f"L_{target_nm}"])
            row[f"{short_nm}_lo"], row[f"{short_nm}_hi"] = ci95(SB[(m, "neutral")] - SB[(m, target_nm)])

        # Capability (own held-out)
        for axis in ("clinvar", "mendel"):
            if (m, axis) in CAP_RES:
                cr = CAP_RES[(m, axis)]
                row[f"auroc_{axis}"] = cr["auroc"]
                row[f"auroc_{axis}_lo"] = cr["lo"]
                row[f"auroc_{axis}_hi"] = cr["hi"]
                row[f"E_{axis}"] = cr["E"]
            else:
                row[f"auroc_{axis}"] = row[f"auroc_{axis}_lo"] = row[f"auroc_{axis}_hi"] = row[f"E_{axis}"] = np.nan

        # Released capability on exact same held-out variants
        rel_col = REL_MAP.get(m)
        for axis in ("clinvar", "mendel"):
            if rel_col and (rel_col, axis) in REL_CAP:
                row[f"auroc_{axis}_released"] = REL_CAP[(rel_col, axis)]["auroc"]
            else:
                row[f"auroc_{axis}_released"] = np.nan

        rows_F3.append(row)

    df_F3 = pd.DataFrame(rows_F3)
    df_F3.to_csv(tables_dir / "table_F3_summary.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE F1: Independently recomputed ESM-2 protein ladder (Checklist #8)
    # -----------------------------------------------------------------------
    pa_df = pd.read_csv(results_dir / "protein_per_assay.csv")
    U_pg = pa_df.groupby("UniProt_ID").mean(numeric_only=True)
    n_uniprot = len(U_pg)
    draws_pg = rng_esm.integers(0, n_uniprot, size=(NB, n_uniprot))

    # Load ClinVar protein variants (5,682)
    cv_esm_base = None
    cv_esm_scores = {}
    for m_esm, _, _ in ESM2_MODELS:
        d_cv = pd.read_parquet(results_dir / "protein_scores" / f"clinvar_{m_esm}.parquet")
        d_cv["chrom"] = bare(d_cv["chrom"]).to_numpy()
        if cv_esm_base is None:
            cv_esm_base = d_cv[["chrom", "pos", "ref", "alt", "y"]].reset_index(drop=True)
        k = cv_esm_base.merge(d_cv[["chrom", "pos", "ref", "alt", "llr", "s_ref"]], on=["chrom", "pos", "ref", "alt"], how="left")
        cv_esm_scores[m_esm] = (-k["llr"].to_numpy(np.float64), k["s_ref"].to_numpy(np.float64))

    y_cv_esm = cv_esm_base["y"].to_numpy(dtype=int)
    draws_cv_esm = rng_esm.integers(0, len(y_cv_esm), size=(NB, len(y_cv_esm)))

    ESM_BOOT_L: dict[str, np.ndarray] = {}
    ESM_BOOT_CV: dict[str, np.ndarray] = {}
    ESM_BOOT_PG: dict[str, np.ndarray] = {}
    draws_seq_shared: np.ndarray | None = None
    esm_ref_seqs: list[str] | None = None

    rows_F1 = []
    esm_pg_abs_diffs = []
    for idx_m, (m_esm, pg_col, n_par_exp) in enumerate(ESM2_MODELS):
        z = np.load(results_dir / "protein_scores" / f"sub40_{m_esm}.npz", allow_pickle=True)
        n_par = int(z["n_params"])
        seqs = list(z["seqs"])
        probs_arr = z["probs"]
        if esm_ref_seqs is None:
            esm_ref_seqs = sorted(seqs)
            draws_seq_shared = rng_esm.integers(0, len(esm_ref_seqs), size=(NB, len(esm_ref_seqs)))
        else:
            assert set(seqs) == set(esm_ref_seqs) and len(seqs) == len(esm_ref_seqs), f"ESM-2 sequence set mismatch for {m_esm}"

        # Exact residue-level and per-sequence L (aligned to canonical sequence order for paired bootstrap)
        all_sr = []
        seq_to_L: dict[str, float] = {}
        for seq, pm in zip(seqs, probs_arr):
            wt_idx = np.array([AI.get(ch, 0) for ch in seq], dtype=np.intp)
            p_wt = pm[np.arange(len(seq)), wt_idx]
            ok_w = np.isfinite(p_wt)
            sr_s = -np.log2(np.clip(p_wt[ok_w], 1e-12, None).astype(np.float64))
            all_sr.append(sr_s)
            seq_to_L[seq] = float(sr_s.mean())
        per_seq_L = np.array([seq_to_L[s] for s in esm_ref_seqs], dtype=np.float64)
        sr_cat = np.concatenate(all_sr)
        L_res = float(sr_cat.mean())
        L_seq_se = float(per_seq_L.std(ddof=0) / np.sqrt(len(per_seq_L)))

        # Paired bootstrap L over sequences (shared across all 5 ESM-2 models)
        ESM_BOOT_L[m_esm] = per_seq_L[draws_seq_shared].mean(axis=1)

        # ClinVar AUROC + bootstrap
        x_cv, sr_cv = cv_esm_scores[m_esm]
        cv_au = float(auroc(y_cv_esm, x_cv))
        bt_cv = boot_auroc_vec(y_cv_esm, x_cv, draws_cv_esm)
        cv_lo, cv_hi = ci95(bt_cv)
        ESM_BOOT_CV[m_esm] = bt_cv

        # ProteinGym Spearman (UniProt mean) + bootstrap
        v_pg = U_pg[f"{m_esm}|llr"].to_numpy(np.float64)
        pg_sp = float(np.nanmean(v_pg))
        bt_pg = np.nanmean(v_pg[draws_pg], axis=1)
        pg_lo, pg_hi = ci95(bt_pg)
        ESM_BOOT_PG[m_esm] = bt_pg

        pg_rel = float(np.nanmean(U_pg[f"{m_esm}|PG_column"].to_numpy(np.float64)))
        esm_pg_abs_diffs.append(abs(pg_sp - pg_rel))

        # Step per-bit returns vs previous checkpoint
        if idx_m == 0:
            step_dL = step_dCV = step_dPG = np.nan
        else:
            prev = rows_F1[-1]
            step_dL = L_res - prev["L_bits_per_res"]
            step_dCV = (cv_au - prev["clinvar_auroc"]) / (-step_dL)
            step_dPG = (pg_sp - prev["proteingym_spearman"]) / (-step_dL)

        rows_F1.append(
            dict(
                model=m_esm,
                n_params=n_par,
                n_wt_residues=int(len(sr_cat)),
                n_wt_seqs=int(len(seqs)),
                L_bits_per_res=L_res,
                L_seq_se=L_seq_se,
                clinvar_auroc=cv_au,
                clinvar_auroc_lo=cv_lo,
                clinvar_auroc_hi=cv_hi,
                E_clinvar=1.0 - cv_au,
                proteingym_spearman=pg_sp,
                proteingym_spearman_lo=pg_lo,
                proteingym_spearman_hi=pg_hi,
                E_proteingym=1.0 - pg_sp,
                pg_released_spearman=pg_rel,
                pg_own_minus_released=pg_sp - pg_rel,
                step_dL=step_dL,
                step_dClinVar_per_bit=step_dCV,
                step_dPG_per_bit=step_dPG,
            )
        )

    # Add released ESM-2 15B row
    pg_15b = float(np.nanmean(U_pg["PG|ESM2_15B"].to_numpy(np.float64))) if "PG|ESM2_15B" in U_pg.columns else np.nan
    rows_F1.append(
        dict(
            model="esm2_t48_15B_UR50D (released)",
            n_params=15000000000,
            n_wt_residues=np.nan,
            n_wt_seqs=np.nan,
            L_bits_per_res=np.nan,
            L_seq_se=np.nan,
            clinvar_auroc=np.nan,
            clinvar_auroc_lo=np.nan,
            clinvar_auroc_hi=np.nan,
            E_clinvar=np.nan,
            proteingym_spearman=np.nan,
            proteingym_spearman_lo=np.nan,
            proteingym_spearman_hi=np.nan,
            E_proteingym=np.nan,
            pg_released_spearman=pg_15b,
            pg_own_minus_released=np.nan,
            step_dL=np.nan,
            step_dClinVar_per_bit=np.nan,
            step_dPG_per_bit=np.nan,
        )
    )
    df_F1 = pd.DataFrame(rows_F1)
    df_F1.to_csv(tables_dir / "table_F1_esm2.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE CHECK 1: Protocol & matched context (15 DNA + 5 ESM-2)
    # -----------------------------------------------------------------------
    rows_check1 = []
    for meta in DNA_MODELS:
        m = meta["model"]
        pm = PRESPEC_META[m]
        ctx_match = (
            np.isfinite(pm["L_context_bp"])
            and np.isfinite(pm["cap_context_bp"])
            and int(pm["L_context_bp"]) == int(pm["cap_context_bp"]) == int(meta["expected_ctx"])
        )
        rows_check1.append(
            dict(
                model=m,
                family=meta["family"],
                near_duplicate=meta["near_duplicate"],
                n_params=pm["n_params"],
                L_context_bp=pm["L_context_bp"],
                L_frames=pm["L_frames"],
                L_strand_mode=meta["strand_mode"],
                cap_context_bp=pm["cap_context_bp"],
                cap_score_type=meta["cap_score_type"],
                context_matched=bool(ctx_match),
                n_prespec_sites=pm["n_prespec_sites"],
                n_random_sites=pm["n_random_sites"],
                n_clinvar=pm["n_clinvar"],
                n_mendel=pm["n_mendel"],
            )
        )
    for r_esm in rows_F1[:5]:
        rows_check1.append(
            dict(
                model=r_esm["model"],
                family="ESM-2",
                near_duplicate=False,
                n_params=int(r_esm["n_params"]),
                L_context_bp="1022_aa",
                L_frames=1,
                L_strand_mode="masked_marginal_aa",
                cap_context_bp="1022_aa",
                cap_score_type="masked_marginal_llr",
                context_matched=True,
                n_prespec_sites=int(r_esm["n_wt_residues"]),
                n_random_sites=0,
                n_clinvar=int(len(y_cv_esm)),
                n_mendel=0,
            )
        )
    df_check1 = pd.DataFrame(rows_check1)
    df_check1.to_csv(tables_dir / "table_check1_protocol.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE S2: Strand aggregation & published score validation (Checklist #5)
    # -----------------------------------------------------------------------
    rows_S2 = []

    # Part A1: Evo2-7B & Evo2-7B-base capability (arith vs geom vs fwd vs rc vs released_7B)
    for evo_m in ("evo2-7b-base", "evo2-7b"):
        pa_e = pd.read_parquet(results_dir / "partA_scores_v2" / f"{evo_m}.parquet")
        pa_e["chrom"] = bare(pa_e["chrom"]).to_numpy()
        pa_e = pa_e.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"])
        for axis in ("clinvar", "mendel"):
            for subset_tag, v_df in [
                ("heldout", C_ho[C_ho["set"] == axis].reset_index(drop=True)),
                ("full", V_partA[V_partA["set"] == axis].reset_index(drop=True)),
            ]:
                vm = v_df.merge(pa_e, on=["chrom", "pos"], how="left")
                vm = vm.merge(REL[axis][["chrom", "pos", "ref", "alt", "Evo2_7B", "Evo2_40B"]], on=["chrom", "pos", "ref", "alt"], how="left")
                y = vm["y"].to_numpy(dtype=int)
                n_idx = np.arange(len(vm))
                ri = vm["ref"].map(BI).to_numpy()
                ai = vm["alt"].map(BI).to_numpy()
                idx_b = rng_s2.integers(0, len(vm), size=(NB, len(vm)))

                scores_map = {}
                for method, cols in [
                    ("geom", P_COLS),
                    ("arith", PARITH_COLS),
                    ("fwd", PFWD_COLS),
                    ("rc", PRC_COLS),
                ]:
                    P_m = norm_dist(vm, cols)
                    x = np.log2(P_m[n_idx, ri]) - np.log2(P_m[n_idx, ai])
                    ok = vm[cols[0]].notna().to_numpy() & np.isfinite(x)
                    scores_map[method] = np.where(ok, x, np.nanmedian(x[ok]))
                scores_map["released_7B"] = vm["Evo2_7B"].to_numpy(np.float64)
                scores_map["released_40B"] = vm["Evo2_40B"].to_numpy(np.float64)

                x_rel7 = scores_map["released_7B"]
                au_geom = float(auroc(y, scores_map["geom"]))
                au_rel7 = float(auroc(y, x_rel7))

                for method in ("arith", "geom", "fwd", "rc", "released_7B", "released_40B"):
                    xm = scores_map[method]
                    au = float(auroc(y, xm))
                    lo, hi = ci95(boot_auroc_vec(y, xm, idx_b))
                    ok_sp = np.isfinite(xm) & np.isfinite(x_rel7)
                    sp_rel = float(stats.spearmanr(xm[ok_sp], x_rel7[ok_sp]).statistic) if ok_sp.sum() > 2 else np.nan
                    rows_S2.append(
                        dict(
                            section="PartA_Evo2_strands_capability",
                            model=evo_m,
                            benchmark=f"{axis}_{subset_tag}",
                            method=method,
                            n=int(len(vm)),
                            metric_name="AUROC",
                            value=au,
                            lo=lo,
                            hi=hi,
                            spearman_vs_released=sp_rel,
                            delta_vs_geom=au - au_geom,
                            delta_vs_released=au - au_rel7,
                        )
                    )

    # Part A2: Evo2-7B & Evo2-7B-base functional-site L (arith vs geom)
    for evo_m in ("evo2-7b-base", "evo2-7b"):
        pf_e, _ = find_prespec_v2_file(evo_m, reduced, results_dir)
        if pf_e is None:
            continue
        se = pd.read_parquet(pf_e)
        se["chrom"] = bare(se["chrom"]).to_numpy()
        de = S_eval.merge(se.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]), on=["chrom", "pos"], how="inner")
        de = de[de["p_A"].notna()].reset_index(drop=True)
        ri = de["ref"].map(BI).to_numpy()
        n_idx = np.arange(len(de))
        P_g = norm_dist(de, P_COLS)
        P_a = norm_dist(de, PARITH_COLS)
        de["s_geom"] = -np.log2(P_g[n_idx, ri])
        de["s_arith"] = -np.log2(P_a[n_idx, ri])

        for label, ks in [
            ("splice_donor", ["splice_donor"]),
            ("splice_acceptor", ["splice_acceptor"]),
            ("coding", COD_CLASSES),
            ("neutral", ["control_neutral"]),
        ]:
            sub = de[de["cls"].isin(ks)]
            # Equal-weight class mean
            v_g = float(np.mean([sub[sub["cls"] == k]["s_geom"].mean() for k in ks]))
            v_a = float(np.mean([sub[sub["cls"] == k]["s_arith"].mean() for k in ks]))
            bt_g = np.mean([boot_mean(sub[sub["cls"] == k]["s_geom"].to_numpy(), NB, rng_s2) for k in ks], axis=0)
            bt_a = np.mean([boot_mean(sub[sub["cls"] == k]["s_arith"].to_numpy(), NB, rng_s2) for k in ks], axis=0)
            for meth, val, bt in [("arith", v_a, bt_a), ("geom", v_g, bt_g)]:
                lo, hi = ci95(bt)
                rows_S2.append(
                    dict(
                        section="PartA_Evo2_strands_L",
                        model=evo_m,
                        benchmark=label,
                        method=meth,
                        n=int(len(sub)),
                        metric_name="L_bits_per_nt",
                        value=val,
                        lo=lo,
                        hi=hi,
                        spearman_vs_released=np.nan,
                        delta_vs_geom=val - v_g,
                        delta_vs_released=np.nan,
                    )
                )

    # Part B: NT-2.5B own 6-kb token LLR vs released NT_2.5B_MS
    nt25 = "nucleotide-transformer-2.5b-multi-species"
    for axis in ("clinvar", "mendel"):
        for subset_tag, v_df, nt_file in [
            (
                "heldout",
                C_ho[C_ho["set"] == axis].reset_index(drop=True),
                results_dir / (f"nt_diag_{nt25}_ctx5994_f0_ho.parquet" if axis == "clinvar" else f"nt_tok_mendel_{nt25}_ctx5994_f0_ho.parquet"),
            ),
            (
                "full",
                V_partA[V_partA["set"] == axis].reset_index(drop=True),
                results_dir / (f"nt_diag_{nt25}_ctx5994_f1.parquet" if axis == "clinvar" else f"nt_tok_mendel_{nt25}_ctx5994_f1.parquet"),
            ),
        ]:
            t = pd.read_parquet(nt_file)
            t["chrom"] = bare(t["chrom"]).to_numpy()
            vm = v_df.merge(
                t[["chrom", "pos", "ref", "alt", "llr_token", "llr_marg"]].drop_duplicates(["chrom", "pos", "ref", "alt"]),
                on=["chrom", "pos", "ref", "alt"],
                how="left",
            )
            vm = vm.merge(REL[axis][["chrom", "pos", "ref", "alt", "NT_2.5B_MS"]], on=["chrom", "pos", "ref", "alt"], how="left")
            y = vm["y"].to_numpy(dtype=int)
            idx_b = rng_s2.integers(0, len(vm), size=(NB, len(vm)))
            x_rel = vm["NT_2.5B_MS"].to_numpy(np.float64)
            au_rel = float(auroc(y, x_rel))
            for meth, raw_x in [
                ("own_6kb_token_llr", -vm["llr_token"].to_numpy(np.float64)),
                ("own_6kb_marg_llr", -vm["llr_marg"].to_numpy(np.float64)),
                ("released_NT_2.5B_MS", x_rel),
            ]:
                ok = np.isfinite(raw_x)
                xf = np.where(ok, raw_x, np.nanmedian(raw_x[ok]))
                au = float(auroc(y, xf))
                lo, hi = ci95(boot_auroc_vec(y, xf, idx_b))
                ok_sp = ok & np.isfinite(x_rel)
                sp_rel = float(stats.spearmanr(raw_x[ok_sp], x_rel[ok_sp]).statistic) if ok_sp.sum() > 2 else np.nan
                rows_S2.append(
                    dict(
                        section="PartB_NT25B_validation",
                        model=nt25,
                        benchmark=f"{axis}_{subset_tag}",
                        method=meth,
                        n=int(len(vm)),
                        metric_name="AUROC",
                        value=au,
                        lo=lo,
                        hi=hi,
                        spearman_vs_released=sp_rel,
                        delta_vs_geom=np.nan,
                        delta_vs_released=au - au_rel,
                    )
                )

    # Part C: ESM-2 8M-3B own masked-marginal Spearman vs ProteinGym released columns
    for r_esm in rows_F1[:5]:
        rows_S2.append(
            dict(
                section="PartC_ESM2_ProteinGym_validation",
                model=r_esm["model"],
                benchmark="ProteinGym_176_UniProt",
                method="own_masked_marginal_vs_PG_released",
                n=int(n_uniprot),
                metric_name="Spearman",
                value=r_esm["proteingym_spearman"],
                lo=r_esm["proteingym_spearman_lo"],
                hi=r_esm["proteingym_spearman_hi"],
                spearman_vs_released=r_esm["pg_released_spearman"],
                delta_vs_geom=np.nan,
                delta_vs_released=r_esm["pg_own_minus_released"],
            )
        )

    df_S2 = pd.DataFrame(rows_S2)
    df_S2.to_csv(tables_dir / "table_S2_validation_and_strands.csv", index=False)

    # -----------------------------------------------------------------------
    # CORRELATION ENGINE (shared by Table S5 & Table S4)
    # -----------------------------------------------------------------------
    F3_idx = df_F3.set_index("model")

    def compute_dna_corr_row(
        group_name: str,
        ms: list[str],
        L_nm: str,
        axis: str,
        cap_override: dict[str, tuple[float, np.ndarray]] | None = None,
    ) -> dict | None:
        cap_override = cap_override or {}
        valid = []
        for m in ms:
            has_cap = (m in cap_override) or ((m, axis) in CAP_BOOT)
            if (m, "genome") in SB and (m, L_nm) in SB and has_cap and m in F3_idx.index and np.isfinite(F3_idx.loc[m, f"L_{L_nm}"]):
                valid.append(m)
        if len(valid) < 3:
            return None

        x_fn = np.array([F3_idx.loc[m, f"L_{L_nm}"] for m in valid], dtype=np.float64)
        x_gw = np.array([F3_idx.loc[m, "L_genome"] for m in valid], dtype=np.float64)
        E = np.array(
            [1.0 - cap_override[m][0] if m in cap_override else F3_idx.loc[m, f"E_{axis}"] for m in valid],
            dtype=np.float64,
        )

        # Exact / MC permutation tests
        r_fn, p_r_fn = exact_or_mc_perm_p(x_fn, E, kind="pearson", seed=101)
        rho_fn, p_rho_fn = exact_or_mc_perm_p(x_fn, E, kind="spearman", seed=102)
        r_gw, p_r_gw = exact_or_mc_perm_p(x_gw, E, kind="pearson", seed=103)
        rho_gw, p_rho_gw = exact_or_mc_perm_p(x_gw, E, kind="spearman", seed=104)
        R2_fn = r_fn ** 2
        R2_gw = r_gw ** 2

        # 2,000 bootstrap resamples (sites & variants simultaneously)
        X_fn_b = np.column_stack([SB[(m, L_nm)] for m in valid])  # [NB, k]
        X_gw_b = np.column_stack([SB[(m, "genome")] for m in valid])
        E_b = np.column_stack([1.0 - (cap_override[m][1] if m in cap_override else CAP_BOOT[(m, axis)]) for m in valid])

        br_fn = pearson_2d(X_fn_b, E_b)
        br_gw = pearson_2d(X_gw_b, E_b)
        brho_fn = spearman_2d(X_fn_b, E_b)
        brho_gw = spearman_2d(X_gw_b, E_b)
        bR2_fn = br_fn ** 2
        bR2_gw = br_gw ** 2

        return dict(
            group=group_name,
            L_summary=L_nm,
            axis=axis,
            n_points=len(valid),
            models="; ".join(valid),
            E_min=float(E.min()),
            E_max=float(E.max()),
            r_fn=r_fn,
            r_fn_lo=ci95(br_fn)[0],
            r_fn_hi=ci95(br_fn)[1],
            p_exact_r_fn=p_r_fn,
            R2_fn=R2_fn,
            R2_fn_lo=ci95(bR2_fn)[0],
            R2_fn_hi=ci95(bR2_fn)[1],
            rho_fn=rho_fn,
            rho_fn_lo=ci95(brho_fn)[0],
            rho_fn_hi=ci95(brho_fn)[1],
            p_exact_rho_fn=p_rho_fn,
            r_gw=r_gw,
            r_gw_lo=ci95(br_gw)[0],
            r_gw_hi=ci95(br_gw)[1],
            p_exact_r_gw=p_r_gw,
            R2_gw=R2_gw,
            R2_gw_lo=ci95(bR2_gw)[0],
            R2_gw_hi=ci95(bR2_gw)[1],
            rho_gw=rho_gw,
            rho_gw_lo=ci95(brho_gw)[0],
            rho_gw_hi=ci95(brho_gw)[1],
            p_exact_rho_gw=p_rho_gw,
            R2_diff=R2_fn - R2_gw,
            R2_diff_lo=ci95(bR2_fn - bR2_gw)[0],
            R2_diff_hi=ci95(bR2_fn - bR2_gw)[1],
            rho_diff=rho_fn - rho_gw,
            rho_diff_lo=ci95(brho_fn - brho_gw)[0],
            rho_diff_hi=ci95(brho_fn - brho_gw)[1],
        )

    # Family units: lowest coding-L independent checkpoint per family
    def get_family_units(pool: list[str]) -> list[str]:
        sub = df_F3[df_F3["model"].isin(pool) & df_F3["L_coding"].notna()]
        units = []
        for f in FAMILY_ORDER:
            sf = sub[sub["family"] == f].sort_values("L_coding")
            if len(sf):
                units.append(sf["model"].iloc[0])
        return units

    fam_units_5 = get_family_units(INDEP_DNA_MODELS)

    # -----------------------------------------------------------------------
    # TABLE S5: Complete correlation & bootstrap table (Checklist #6)
    # -----------------------------------------------------------------------
    rows_S5 = []
    dna_groups = [
        ("all_14_checkpoints", INDEP_DNA_MODELS),
        ("5_family_units", fam_units_5),
        ("within_NT_v2", [m for m in INDEP_DNA_MODELS if DNA_META[m]["family"] == "NT-v2"]),
        ("within_NT_multispecies", [m for m in INDEP_DNA_MODELS if "multi-species" in m]),
        ("within_HyenaDNA", [m for m in INDEP_DNA_MODELS if DNA_META[m]["family"] == "HyenaDNA"]),
    ]
    for L_nm, axis in [
        ("coding", "clinvar"),
        ("coding_unmasked", "clinvar"),
        ("regulatory", "mendel"),
        ("regulatory_unmasked", "mendel"),
    ]:
        for gname, ms in dna_groups:
            rec = compute_dna_corr_row(gname, ms, L_nm, axis)
            if rec is not None:
                rows_S5.append(rec)

    # Add ESM-2 protein correlations (ClinVar & ProteinGym)
    esm_names = [x[0] for x in ESM2_MODELS]
    F1_idx = df_F1.set_index("model")
    for gname, axis, boot_cap_dict, e_col in [
        ("ESM2_protein_ClinVar", "clinvar", ESM_BOOT_CV, "E_clinvar"),
        ("ESM2_protein_ProteinGym", "proteingym", ESM_BOOT_PG, "E_proteingym"),
    ]:
        x_L = np.array([F1_idx.loc[m, "L_bits_per_res"] for m in esm_names], dtype=np.float64)
        E_p = np.array([F1_idx.loc[m, e_col] for m in esm_names], dtype=np.float64)
        r_fn, p_r_fn = exact_or_mc_perm_p(x_L, E_p, kind="pearson", seed=201)
        rho_fn, p_rho_fn = exact_or_mc_perm_p(x_L, E_p, kind="spearman", seed=202)
        R2_fn = r_fn ** 2

        X_b = np.column_stack([ESM_BOOT_L[m] for m in esm_names])
        E_b = np.column_stack([1.0 - boot_cap_dict[m] for m in esm_names])
        br = pearson_2d(X_b, E_b)
        brho = spearman_2d(X_b, E_b)
        bR2 = br ** 2

        rows_S5.append(
            dict(
                group=gname,
                L_summary="L_bits_per_res",
                axis=axis,
                n_points=len(esm_names),
                models="; ".join(esm_names),
                E_min=float(E_p.min()),
                E_max=float(E_p.max()),
                r_fn=r_fn,
                r_fn_lo=ci95(br)[0],
                r_fn_hi=ci95(br)[1],
                p_exact_r_fn=p_r_fn,
                R2_fn=R2_fn,
                R2_fn_lo=ci95(bR2)[0],
                R2_fn_hi=ci95(bR2)[1],
                rho_fn=rho_fn,
                rho_fn_lo=ci95(brho)[0],
                rho_fn_hi=ci95(brho)[1],
                p_exact_rho_fn=p_rho_fn,
                r_gw=np.nan,
                r_gw_lo=np.nan,
                r_gw_hi=np.nan,
                p_exact_r_gw=np.nan,
                R2_gw=np.nan,
                R2_gw_lo=np.nan,
                R2_gw_hi=np.nan,
                rho_gw=np.nan,
                rho_gw_lo=np.nan,
                rho_gw_hi=np.nan,
                p_exact_rho_gw=np.nan,
                R2_diff=np.nan,
                R2_diff_lo=np.nan,
                R2_diff_hi=np.nan,
                rho_diff=np.nan,
                rho_diff_lo=np.nan,
                rho_diff_hi=np.nan,
            )
        )

    df_S5 = pd.DataFrame(rows_S5)
    df_S5.to_csv(tables_dir / "table_S5_correlations.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE S4: Influential-checkpoint & family LOO sensitivity (Checklist #7)
    # -----------------------------------------------------------------------
    evo2_rel_override = {
        axis: {"evo2-7b-base": (REL_CAP[("Evo2_7B", axis)]["auroc"], REL_BOOT[("Evo2_7B", axis)])}
        for axis in ("clinvar", "mendel")
    }
    loo_regimes = [
        ("all_14", INDEP_DNA_MODELS, False),
        ("excl_GPN_MSA", [m for m in INDEP_DNA_MODELS if m != "gpn-msa-sapiens"], False),
        ("excl_Evo2", [m for m in INDEP_DNA_MODELS if DNA_META[m]["family"] != "Evo2"], False),
        ("excl_GPN_MSA_and_Evo2", [m for m in INDEP_DNA_MODELS if DNA_META[m]["family"] not in ("GPN-MSA", "Evo2")], False),
        ("excl_HyenaDNA", [m for m in INDEP_DNA_MODELS if DNA_META[m]["family"] != "HyenaDNA"], False),
        ("excl_NT_v1_human", [m for m in INDEP_DNA_MODELS if m not in ("nucleotide-transformer-500m-human-ref", "nucleotide-transformer-500m-1000g")], False),
        ("5_family_units", fam_units_5, False),
        ("4_family_units_excl_GPN_MSA", [m for m in fam_units_5 if m != "gpn-msa-sapiens"], False),
        ("4_family_units_excl_Evo2", [m for m in fam_units_5 if DNA_META[m]["family"] != "Evo2"], False),
        ("Evo2_with_released_capability", INDEP_DNA_MODELS, True),
        ("5_family_units_Evo2_released", fam_units_5, True),
    ]
    rows_S4 = []
    for L_nm, axis in [("coding_unmasked", "clinvar"), ("regulatory_unmasked", "mendel")]:
        for rname, ms, use_evo2_rel in loo_regimes:
            rec = compute_dna_corr_row(
                rname,
                ms,
                L_nm,
                axis,
                cap_override=evo2_rel_override[axis] if use_evo2_rel else None,
            )
            if rec is not None:
                rows_S4.append(rec)
    df_S4 = pd.DataFrame(rows_S4)
    df_S4.to_csv(tables_dir / "table_S4_sensitivity_loo.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE F6: Biological interpretation — phyloP100way (Checklist #9, EXPLORATORY)
    # -----------------------------------------------------------------------
    rows_F6_phylop = []
    for m in F6_MODELS:
        if m not in PRESPEC_DF:
            continue
        dm = PRESPEC_DF[m]
        for cls in F6_CLASSES:
            sub = dm[(dm["cls"] == cls) & (~dm["softmasked"]) & dm["s_ref"].notna() & dm["phyloP100way"].notna()]
            n_u = len(sub)
            ph = sub["phyloP100way"].to_numpy(np.float64)
            neg_sr = -sub["s_ref"].to_numpy(np.float64)
            neg_H = -sub["H"].to_numpy(np.float64)

            if n_u >= 5:
                st_sr = stats.spearmanr(neg_sr, ph)
                rho_sr, p_sr = float(st_sr.statistic), float(st_sr.pvalue)
                bt_sr = boot_spearman_vec(neg_sr, ph, NB_F6, rng_f6)
                sr_lo, sr_hi = ci95(bt_sr)

                st_H = stats.spearmanr(neg_H, ph)
                rho_H, p_H = float(st_H.statistic), float(st_H.pvalue)
                bt_H = boot_spearman_vec(neg_H, ph, NB_F6, rng_f6)
                H_lo, H_hi = ci95(bt_H)
            else:
                rho_sr = p_sr = sr_lo = sr_hi = rho_H = p_H = H_lo = H_hi = np.nan

            rows_F6_phylop.append(
                dict(
                    model=m,
                    family=DNA_META[m]["family"],
                    cls=cls,
                    analysis_status="EXPLORATORY_POST_HOC",
                    n_unmasked=int(n_u),
                    rho_neg_sref_phylop=rho_sr,
                    rho_neg_sref_lo=sr_lo,
                    rho_neg_sref_hi=sr_hi,
                    p_neg_sref=p_sr,
                    rho_neg_H_phylop=rho_H,
                    rho_neg_H_lo=H_lo,
                    rho_neg_H_hi=H_hi,
                    p_neg_H=p_H,
                    mean_sref=float(sub["s_ref"].mean()) if n_u else np.nan,
                    mean_H=float(sub["H"].mean()) if n_u else np.nan,
                    mean_phylop=float(ph.mean()) if n_u else np.nan,
                )
            )
    df_F6_phylop = pd.DataFrame(rows_F6_phylop)
    df_F6_phylop.to_csv(tables_dir / "table_F6_evo2_phylop.csv", index=False)

    # Decile-binned phyloP100way vs -s_ref / s_ref for evo2-7b-base
    rows_F6_bin = []
    if "evo2-7b-base" in PRESPEC_DF:
        de2 = PRESPEC_DF["evo2-7b-base"]
        region_defs = [
            ("cds1+cds2", ["cds1", "cds2"]),
            ("cds3", ["cds3"]),
            ("promoter+utr5", ["promoter", "utr5"]),
            ("enhancer_dELS", ["enhancer_dELS"]),
            ("conserved_noncoding", ["conserved_noncoding"]),
        ]
        for reg_name, ks in region_defs:
            sub = de2[de2["cls"].isin(ks) & (~de2["softmasked"]) & de2["s_ref"].notna() & de2["phyloP100way"].notna()].copy()
            if len(sub) < 20:
                continue
            sub["decile"] = pd.qcut(sub["phyloP100way"], q=10, labels=False, duplicates="drop") + 1
            for dec, g in sub.groupby("decile", sort=True):
                n_g = len(g)
                sr = g["s_ref"].to_numpy(np.float64)
                neg_sr = -sr
                H_g = g["H"].to_numpy(np.float64)
                ph = g["phyloP100way"].to_numpy(np.float64)
                rows_F6_bin.append(
                    dict(
                        model="evo2-7b-base",
                        region=reg_name,
                        analysis_status="EXPLORATORY_POST_HOC",
                        decile=int(dec),
                        n=int(n_g),
                        phylop_min=float(ph.min()),
                        phylop_max=float(ph.max()),
                        phylop_mean=float(ph.mean()),
                        phylop_median=float(np.median(ph)),
                        mean_neg_sref=float(neg_sr.mean()),
                        se_neg_sref=float(neg_sr.std(ddof=1) / np.sqrt(n_g)) if n_g > 1 else np.nan,
                        mean_sref=float(sr.mean()),
                        se_sref=float(sr.std(ddof=1) / np.sqrt(n_g)) if n_g > 1 else np.nan,
                        mean_H=float(H_g.mean()),
                        se_H=float(H_g.std(ddof=1) / np.sqrt(n_g)) if n_g > 1 else np.nan,
                    )
                )
    df_F6_bin = pd.DataFrame(rows_F6_bin)
    df_F6_bin.to_csv(tables_dir / "table_F6_evo2_binned.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE S1: Context-length sensitivity (NT 1kb vs 6kb; HyenaDNA long 1kb vs 8kb)
    # -----------------------------------------------------------------------
    def site_class_means(parquet_path: Path, sites_df: pd.DataFrame) -> dict[str, float]:
        s = pd.read_parquet(parquet_path)
        s["chrom"] = bare(s["chrom"]).to_numpy()
        d = sites_df.merge(s.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]), on=["chrom", "pos"], how="left")
        P = norm_dist(d)
        ri = d["ref"].map(BI).to_numpy()
        d["s_ref"] = -np.log2(P[np.arange(len(d)), ri])
        d.loc[d["p_A"].isna(), "s_ref"] = np.nan
        by_c = d.groupby("cls")["s_ref"].mean()
        l_cod = float(by_c[COD_CLASSES].mean())
        l_neu = float(by_c["control_neutral"])
        l_rep = float(by_c["control_repeat"])
        return dict(L_coding=l_cod, L_neutral=l_neu, L_repeat=l_rep, dL_coding=l_neu - l_cod)

    cv_ho = C_ho[C_ho["set"] == "clinvar"].reset_index(drop=True)
    mn_ho = C_ho[C_ho["set"] == "mendel"].reset_index(drop=True)
    rows_S1 = []

    # 7 NT models: 1-kb (v1, 6-frame) vs 6-kb (v2, f=0)
    for m in NT_MODELS:
        p_short = results_dir / "prespec_scores" / f"{m}.parquet"
        p_long, _ = find_prespec_v2_file(m, reduced, results_dir)
        ms_s = site_class_means(p_short, S_eval)
        ms_l = site_class_means(p_long, S_eval)

        # ClinVar AUROC on exact 2,841 held-out variants
        d1k = pd.read_parquet(results_dir / f"nt_diag_{m}_ctx1002_f6.parquet")
        d1k["chrom"] = bare(d1k["chrom"]).to_numpy()
        v1k = cv_ho.merge(d1k[["chrom", "pos", "ref", "alt", "llr_token", "llr_marg"]].drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
        y_cv = v1k["y"].to_numpy(dtype=int)
        x1_tok = -v1k["llr_token"].to_numpy(np.float64)
        x1_mrg = -v1k["llr_marg"].to_numpy(np.float64)
        au1_tok = float(auroc(y_cv, np.where(np.isfinite(x1_tok), x1_tok, np.nanmedian(x1_tok))))
        au1_mrg = float(auroc(y_cv, np.where(np.isfinite(x1_mrg), x1_mrg, np.nanmedian(x1_mrg))))

        d6k = pd.read_parquet(results_dir / f"nt_diag_{m}_ctx5994_f0_ho.parquet")
        d6k["chrom"] = bare(d6k["chrom"]).to_numpy()
        v6k = cv_ho.merge(d6k[["chrom", "pos", "ref", "alt", "llr_token", "llr_marg"]].drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
        x6_tok = -v6k["llr_token"].to_numpy(np.float64)
        x6_mrg = -v6k["llr_marg"].to_numpy(np.float64)
        au6_tok = float(auroc(y_cv, np.where(np.isfinite(x6_tok), x6_tok, np.nanmedian(x6_tok))))
        au6_mrg = float(auroc(y_cv, np.where(np.isfinite(x6_mrg), x6_mrg, np.nanmedian(x6_mrg))))

        rows_S1.append(
            dict(
                model=m,
                family=DNA_META[m]["family"],
                ctx_short_bp=1002,
                ctx_long_bp=5994,
                L_coding_short=ms_s["L_coding"],
                L_coding_long=ms_l["L_coding"],
                delta_L_coding=ms_l["L_coding"] - ms_s["L_coding"],
                L_neutral_short=ms_s["L_neutral"],
                L_neutral_long=ms_l["L_neutral"],
                L_repeat_short=ms_s["L_repeat"],
                L_repeat_long=ms_l["L_repeat"],
                dL_coding_short=ms_s["dL_coding"],
                dL_coding_long=ms_l["dL_coding"],
                clinvar_auroc_short=au1_tok,
                clinvar_auroc_long=au6_tok,
                delta_clinvar_auroc=au6_tok - au1_tok,
                clinvar_auroc_short_marg=au1_mrg,
                clinvar_auroc_long_marg=au6_mrg,
                mendel_auroc_short=np.nan,
                mendel_auroc_long=CAP_RES[(m, "mendel")]["auroc"],
            )
        )

    # 4 long-context HyenaDNA models: 1-kb (v2_hyena1k, log-space) vs 8-kb (v2, log-space)
    for m in HYENA_LONG_MODELS:
        p_short = results_dir / "prespec_scores_v2_hyena1k" / f"{m}.parquet"
        p_long, _ = find_prespec_v2_file(m, reduced, results_dir)
        ms_s = site_class_means(p_short, S_eval)
        ms_l = site_class_means(p_long, S_eval)

        pa_s = pd.read_parquet(results_dir / "partA_scores_v2_hyena1k" / f"{m}.parquet")
        pa_s["chrom"] = bare(pa_s["chrom"]).to_numpy()
        pa_s = pa_s.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"])

        aus_s = {}
        for axis, v_df in [("clinvar", cv_ho), ("mendel", mn_ho)]:
            vm = v_df.merge(pa_s, on=["chrom", "pos"], how="left")
            P = norm_dist(vm)
            n_idx = np.arange(len(vm))
            x = np.log2(P[n_idx, vm["ref"].map(BI).to_numpy()]) - np.log2(P[n_idx, vm["alt"].map(BI).to_numpy()])
            ok = vm["p_A"].notna().to_numpy() & np.isfinite(x)
            aus_s[axis] = float(auroc(vm["y"].to_numpy(dtype=int), np.where(ok, x, np.nanmedian(x[ok]))))

        rows_S1.append(
            dict(
                model=m,
                family="HyenaDNA",
                ctx_short_bp=1024,
                ctx_long_bp=8192,
                L_coding_short=ms_s["L_coding"],
                L_coding_long=ms_l["L_coding"],
                delta_L_coding=ms_l["L_coding"] - ms_s["L_coding"],
                L_neutral_short=ms_s["L_neutral"],
                L_neutral_long=ms_l["L_neutral"],
                L_repeat_short=ms_s["L_repeat"],
                L_repeat_long=ms_l["L_repeat"],
                dL_coding_short=ms_s["dL_coding"],
                dL_coding_long=ms_l["dL_coding"],
                clinvar_auroc_short=aus_s["clinvar"],
                clinvar_auroc_long=CAP_RES[(m, "clinvar")]["auroc"],
                delta_clinvar_auroc=CAP_RES[(m, "clinvar")]["auroc"] - aus_s["clinvar"],
                clinvar_auroc_short_marg=np.nan,
                clinvar_auroc_long_marg=np.nan,
                mendel_auroc_short=aus_s["mendel"],
                mendel_auroc_long=CAP_RES[(m, "mendel")]["auroc"],
            )
        )

    df_S1 = pd.DataFrame(rows_S1)
    df_S1.to_csv(tables_dir / "table_S1_context_sensitivity.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE S6: Token-level vs nucleotide-marginalized L and LLR (all 7 NT models, 6-kb)
    # -----------------------------------------------------------------------
    rows_S6 = []
    for m in NT_MODELS:
        Lm = df_F2[df_F2["model"] == m].set_index("cls")
        L_cod_mrg = float(Lm.loc[COD_CLASSES, "L"].mean())
        L_cod_tok = float(Lm.loc[COD_CLASSES, "L_token_per_nt"].mean())
        L_neu_mrg = float(Lm.loc["control_neutral", "L"])
        L_neu_tok = float(Lm.loc["control_neutral", "L_token_per_nt"])

        rec = dict(
            model=m,
            family=DNA_META[m]["family"],
            n_params=PRESPEC_META[m]["n_params"],
            L_coding_marg=L_cod_mrg,
            L_coding_token_per_nt=L_cod_tok,
            L_neutral_marg=L_neu_mrg,
            L_neutral_token_per_nt=L_neu_tok,
            dL_coding_marg=L_neu_mrg - L_cod_mrg,
            dL_coding_token=L_neu_tok - L_cod_tok,
        )
        for axis, v_df in [("clinvar", cv_ho), ("mendel", mn_ho)]:
            cf = find_nt_cap_v2_file(m, axis, results_dir)
            t = pd.read_parquet(cf)
            t["chrom"] = bare(t["chrom"]).to_numpy()
            vm = v_df.merge(
                t[["chrom", "pos", "ref", "alt", "llr_marg", "llr_token"]].drop_duplicates(["chrom", "pos", "ref", "alt"]),
                on=["chrom", "pos", "ref", "alt"],
                how="left",
            )
            y = vm["y"].to_numpy(dtype=int)
            for tag, col in [("marg", "llr_marg"), ("token", "llr_token")]:
                x = -vm[col].to_numpy(np.float64)
                ok = np.isfinite(x)
                xf = np.where(ok, x, np.nanmedian(x[ok]))
                au = float(auroc(y, xf))
                lo, hi = ci95(boot_auroc_vec(y, xf, vidx_ho[axis]))
                rec[f"{axis}_auroc_{tag}"] = au
                rec[f"{axis}_auroc_{tag}_lo"] = lo
                rec[f"{axis}_auroc_{tag}_hi"] = hi
        rows_S6.append(rec)

    df_S6 = pd.DataFrame(rows_S6)
    df_S6.to_csv(tables_dir / "table_S6_token_vs_marginal.csv", index=False)

    # -----------------------------------------------------------------------
    # TABLE F5: Scaling beyond parameter count (NT-v2 + NT-v1 + Evo2 1B/7B/40B)
    # -----------------------------------------------------------------------
    rows_F5 = []
    # 7 NT models
    for m in NT_MODELS:
        r3 = F3_idx.loc[m]
        rel_col = REL_MAP.get(m)
        cv_rel = REL_CAP[(rel_col, "clinvar")] if (rel_col and (rel_col, "clinvar") in REL_CAP) else None
        mn_rel = REL_CAP[(rel_col, "mendel")] if (rel_col and (rel_col, "mendel") in REL_CAP) else None
        rows_F5.append(
            dict(
                model=m,
                family=r3["family"],
                corpus=r3["corpus"],
                near_duplicate=False,
                released_only=False,
                n_params=int(r3["n_params"]),
                L_coding=r3["L_coding"],
                L_coding_lo=r3["L_coding_lo"],
                L_coding_hi=r3["L_coding_hi"],
                L_genome=r3["L_genome"],
                L_genome_lo=r3["L_genome_lo"],
                L_genome_hi=r3["L_genome_hi"],
                L_repeat=r3["L_repeat"],
                L_repeat_lo=r3["L_repeat_lo"],
                L_repeat_hi=r3["L_repeat_hi"],
                L_neutral=r3["L_neutral"],
                auroc_clinvar_own=r3["auroc_clinvar"],
                auroc_clinvar_own_lo=r3["auroc_clinvar_lo"],
                auroc_clinvar_own_hi=r3["auroc_clinvar_hi"],
                auroc_clinvar_rel=cv_rel["auroc"] if cv_rel else np.nan,
                auroc_clinvar_rel_lo=cv_rel["lo"] if cv_rel else np.nan,
                auroc_clinvar_rel_hi=cv_rel["hi"] if cv_rel else np.nan,
                auroc_mendel_own=r3["auroc_mendel"],
                auroc_mendel_own_lo=r3["auroc_mendel_lo"],
                auroc_mendel_own_hi=r3["auroc_mendel_hi"],
                auroc_mendel_rel=mn_rel["auroc"] if mn_rel else np.nan,
                auroc_mendel_rel_lo=mn_rel["lo"] if mn_rel else np.nan,
                auroc_mendel_rel_hi=mn_rel["hi"] if mn_rel else np.nan,
            )
        )
    # Evo2-1B-base (released Mendelian on held-out)
    mn_1b = REL_CAP.get(("Evo2_1B", "mendel"))
    rows_F5.append(
        dict(
            model="evo2-1b-base (released)",
            family="Evo2",
            corpus="OpenGenome2 (all domains, 8k ctx)",
            near_duplicate=False,
            released_only=True,
            n_params=1100000000,
            L_coding=np.nan,
            L_coding_lo=np.nan,
            L_coding_hi=np.nan,
            L_genome=np.nan,
            L_genome_lo=np.nan,
            L_genome_hi=np.nan,
            L_repeat=np.nan,
            L_repeat_lo=np.nan,
            L_repeat_hi=np.nan,
            L_neutral=np.nan,
            auroc_clinvar_own=np.nan,
            auroc_clinvar_own_lo=np.nan,
            auroc_clinvar_own_hi=np.nan,
            auroc_clinvar_rel=np.nan,
            auroc_clinvar_rel_lo=np.nan,
            auroc_clinvar_rel_hi=np.nan,
            auroc_mendel_own=np.nan,
            auroc_mendel_own_lo=np.nan,
            auroc_mendel_own_hi=np.nan,
            auroc_mendel_rel=mn_1b["auroc"] if mn_1b else np.nan,
            auroc_mendel_rel_lo=mn_1b["lo"] if mn_1b else np.nan,
            auroc_mendel_rel_hi=mn_1b["hi"] if mn_1b else np.nan,
        )
    )
    # Evo2-7B-base & Evo2-7B (own geom + released Evo2_7B)
    for evo_m in ("evo2-7b-base", "evo2-7b"):
        if evo_m not in F3_idx.index:
            continue
        r3 = F3_idx.loc[evo_m]
        cv_rel = REL_CAP[("Evo2_7B", "clinvar")]
        mn_rel = REL_CAP[("Evo2_7B", "mendel")]
        rows_F5.append(
            dict(
                model=evo_m,
                family="Evo2",
                corpus=r3["corpus"],
                near_duplicate=bool(r3["near_duplicate"]),
                released_only=False,
                n_params=int(r3["n_params"]),
                L_coding=r3["L_coding"],
                L_coding_lo=r3["L_coding_lo"],
                L_coding_hi=r3["L_coding_hi"],
                L_genome=r3["L_genome"],
                L_genome_lo=r3["L_genome_lo"],
                L_genome_hi=r3["L_genome_hi"],
                L_repeat=r3["L_repeat"],
                L_repeat_lo=r3["L_repeat_lo"],
                L_repeat_hi=r3["L_repeat_hi"],
                L_neutral=r3["L_neutral"],
                auroc_clinvar_own=r3["auroc_clinvar"],
                auroc_clinvar_own_lo=r3["auroc_clinvar_lo"],
                auroc_clinvar_own_hi=r3["auroc_clinvar_hi"],
                auroc_clinvar_rel=cv_rel["auroc"],
                auroc_clinvar_rel_lo=cv_rel["lo"],
                auroc_clinvar_rel_hi=cv_rel["hi"],
                auroc_mendel_own=r3["auroc_mendel"],
                auroc_mendel_own_lo=r3["auroc_mendel_lo"],
                auroc_mendel_own_hi=r3["auroc_mendel_hi"],
                auroc_mendel_rel=mn_rel["auroc"],
                auroc_mendel_rel_lo=mn_rel["lo"],
                auroc_mendel_rel_hi=mn_rel["hi"],
            )
        )
    # Evo2-40B (released on held-out)
    cv_40 = REL_CAP[("Evo2_40B", "clinvar")]
    mn_40 = REL_CAP[("Evo2_40B", "mendel")]
    rows_F5.append(
        dict(
            model="evo2-40b (released)",
            family="Evo2",
            corpus="OpenGenome2 (all domains, 1M ctx)",
            near_duplicate=False,
            released_only=True,
            n_params=40000000000,
            L_coding=np.nan,
            L_coding_lo=np.nan,
            L_coding_hi=np.nan,
            L_genome=np.nan,
            L_genome_lo=np.nan,
            L_genome_hi=np.nan,
            L_repeat=np.nan,
            L_repeat_lo=np.nan,
            L_repeat_hi=np.nan,
            L_neutral=np.nan,
            auroc_clinvar_own=np.nan,
            auroc_clinvar_own_lo=np.nan,
            auroc_clinvar_own_hi=np.nan,
            auroc_clinvar_rel=cv_40["auroc"],
            auroc_clinvar_rel_lo=cv_40["lo"],
            auroc_clinvar_rel_hi=cv_40["hi"],
            auroc_mendel_own=np.nan,
            auroc_mendel_own_lo=np.nan,
            auroc_mendel_own_hi=np.nan,
            auroc_mendel_rel=mn_40["auroc"],
            auroc_mendel_rel_lo=mn_40["lo"],
            auroc_mendel_rel_hi=mn_40["hi"],
        )
    )
    df_F5 = pd.DataFrame(rows_F5)
    df_F5.to_csv(tables_dir / "table_F5_scaling.csv", index=False)

    # -----------------------------------------------------------------------
    # ASSEMBLE 10-POINT VERIFICATION CHECKLIST JSON
    # -----------------------------------------------------------------------
    expected_prespec_n = 2400 if reduced else 24000
    expected_random_n = 1000 if reduced else 3000

    # Check 1
    c1_pass = bool(df_check1["context_matched"].all() and len(df_check1) == 20)

    # Check 2
    c2_pass = bool(len(df_check2) > 0 and df_check2["passed"].all())

    # Check 3
    indep_c1 = df_check1[df_check1["model"].isin(INDEP_DNA_MODELS)]
    min_ps_frac = float((indep_c1["n_prespec_sites"] / expected_prespec_n).min())
    min_rn_frac = float((indep_c1["n_random_sites"] / expected_random_n).min())
    min_cv_frac = float((indep_c1["n_clinvar"] / 2841).min())
    min_mn_frac = float((indep_c1["n_mendel"] / 1240).min())
    c3_pass = bool(
        len(indep_c1) == 14
        and min_ps_frac >= 0.99
        and min_rn_frac >= 0.99
        and min_cv_frac >= 0.99
        and min_mn_frac >= 0.99
    )

    # Check 4
    enh_s3 = df_S3[df_S3["summary"] == "enhancer_dELS"]
    reg_s3 = df_S3[df_S3["summary"] == "regulatory"]
    neut_sm = float(df_F2[df_F2["cls"] == "control_neutral"]["frac_softmasked"].max())
    rep_sm = float(df_F2[df_F2["cls"] == "control_repeat"]["frac_softmasked"].min())
    c4_pass = bool(
        len(df_S3) == 15 * 6
        and neut_sm == 0.0
        and rep_sm == 1.0
        and df_S3["repeat_inflation_bits"].notna().all()
    )

    # Check 5
    s2_evo_cv = df_S2[(df_S2["section"] == "PartA_Evo2_strands_capability") & (df_S2["model"] == "evo2-7b-base") & (df_S2["benchmark"] == "clinvar_heldout")]
    evo_cv_geom = float(s2_evo_cv[s2_evo_cv["method"] == "geom"]["value"].iloc[0])
    evo_cv_arith = float(s2_evo_cv[s2_evo_cv["method"] == "arith"]["value"].iloc[0])
    evo_cv_sp = float(s2_evo_cv[s2_evo_cv["method"] == "geom"]["spearman_vs_released"].iloc[0])
    s2_nt_cv = df_S2[(df_S2["section"] == "PartB_NT25B_validation") & (df_S2["benchmark"] == "clinvar_heldout") & (df_S2["method"] == "own_6kb_token_llr")]
    nt_cv_delta = float(s2_nt_cv["delta_vs_released"].iloc[0])
    nt_cv_sp = float(s2_nt_cv["spearman_vs_released"].iloc[0])
    esm_max_pg_diff = float(max(esm_pg_abs_diffs))
    c5_pass = bool(
        evo_cv_geom >= evo_cv_arith
        and evo_cv_sp > 0.50
        and abs(nt_cv_delta) < 0.03
        and nt_cv_sp > 0.50
        and esm_max_pg_diff < 0.005
    )

    # Check 6
    s5_main_cv = df_S5[(df_S5["group"] == "all_14_checkpoints") & (df_S5["L_summary"] == "coding_unmasked") & (df_S5["axis"] == "clinvar")].iloc[0]
    s5_main_mn = df_S5[(df_S5["group"] == "all_14_checkpoints") & (df_S5["L_summary"] == "regulatory_unmasked") & (df_S5["axis"] == "mendel")].iloc[0]
    s5_fam_cv = df_S5[(df_S5["group"] == "5_family_units") & (df_S5["L_summary"] == "coding_unmasked") & (df_S5["axis"] == "clinvar")].iloc[0]
    s5_fam_mn = df_S5[(df_S5["group"] == "5_family_units") & (df_S5["L_summary"] == "regulatory_unmasked") & (df_S5["axis"] == "mendel")].iloc[0]
    c6_pass = bool(
        len(df_S5) == 5 * 4 + 2
        and df_S5["r_fn"].notna().all()
        and df_S5["rho_fn"].notna().all()
        and s5_main_cv["R2_fn"] > s5_main_cv["R2_gw"]
        and s5_main_mn["R2_fn"] > s5_main_mn["R2_gw"]
    )

    # Check 7
    s4_expected_rows = len(loo_regimes) * 2
    s4_cv = df_S4[df_S4["axis"] == "clinvar"].set_index("group")
    s4_mn = df_S4[df_S4["axis"] == "mendel"].set_index("group")
    c7_pass = bool(
        len(df_S4) == s4_expected_rows
        and df_S4["R2_fn"].notna().all()
        and df_S4["R2_gw"].notna().all()
        and df_S4["R2_diff"].notna().all()
    )

    # Check 8: cross-check recomputed ESM-2 against existing protein_ladder.csv & protein_clinvar_ladder.csv
    pl_ref = pd.read_csv(results_dir / "protein_ladder.csv").set_index("model")
    pcl_ref = pd.read_csv(results_dir / "protein_clinvar_ladder.csv").set_index("model")
    esm_L_diffs = [abs(F1_idx.loc[m, "L_bits_per_res"] - pl_ref.loc[m, "L_bits_per_residue"]) for m in esm_names]
    esm_pg_diffs = [abs(F1_idx.loc[m, "proteingym_spearman"] - pl_ref.loc[m, "spearman_own_llr"]) for m in esm_names]
    esm_cv_diffs = [abs(F1_idx.loc[m, "clinvar_auroc"] - pcl_ref.loc[m, "auroc_clinvar"]) for m in esm_names]
    L_monotone = bool(np.all(np.diff([F1_idx.loc[m, "L_bits_per_res"] for m in esm_names]) < 0))
    c8_pass = bool(
        max(esm_L_diffs) < 1e-6
        and max(esm_pg_diffs) < 1e-6
        and max(esm_cv_diffs) < 1e-6
        and L_monotone
        and esm_max_pg_diff < 0.005
    )

    # Check 9
    f6_e2 = df_F6_phylop[df_F6_phylop["model"] == "evo2-7b-base"].set_index("cls")
    f6_gpn = df_F6_phylop[df_F6_phylop["model"] == "gpn-msa-sapiens"].set_index("cls")
    c9_pass = bool(
        len(df_F6_phylop) == len(F6_MODELS) * len(F6_CLASSES)
        and (df_F6_phylop["analysis_status"] == "EXPLORATORY_POST_HOC").all()
        and len(df_F6_bin) >= 40
        and (df_F6_bin["analysis_status"] == "EXPLORATORY_POST_HOC").all()
        and f6_e2.loc["cds1", "rho_neg_sref_phylop"] > 0
        and f6_e2.loc["cds2", "rho_neg_sref_phylop"] > 0
        and f6_gpn.loc["cds1", "rho_neg_sref_phylop"] > 0
    )

    # Check 10: all 13 output tables exist & non-empty
    required_tables = [
        "table_check1_protocol.csv",
        "table_check2_strand_math.csv",
        "table_F2_site_classes.csv",
        "table_F3_summary.csv",
        "table_S3_repeat_matched.csv",
        "table_S2_validation_and_strands.csv",
        "table_S5_correlations.csv",
        "table_S4_sensitivity_loo.csv",
        "table_F1_esm2.csv",
        "table_F6_evo2_phylop.csv",
        "table_F6_evo2_binned.csv",
        "table_S1_context_sensitivity.csv",
        "table_S6_token_vs_marginal.csv",
        "table_F5_scaling.csv",
    ]
    table_counts = {}
    for tname in required_tables:
        tp = tables_dir / tname
        table_counts[tname] = int(len(pd.read_csv(tp))) if tp.exists() else 0
    c10_pass = bool(
        len(df_S1) == 11
        and len(df_S6) == 7
        and len(df_F5) == 11
        and all(cnt > 0 for cnt in table_counts.values())
    )

    # Check 6: also compute paired-site CI for unmasked splice_donor vs ClinVar
    s5_splice_donor_cv = compute_dna_corr_row("all_14_checkpoints", INDEP_DNA_MODELS, "splice_donor_unmasked", "clinvar")

    try:
        rel_tables_dir = str(tables_dir.relative_to(PROJECT_ROOT))
    except ValueError:
        rel_tables_dir = tables_dir.name

    checklist = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "mode": "reduced" if reduced else "full",
        "output_tables_dir": rel_tables_dir,
        "bootstrap_mode": "paired_site_and_paired_variant",
        "mc_permutation_formula": "(b + 1) / (M + 1) for n > 8 (M = 20000); exact n! for n <= 8",
        "coverage_guard_min": 0.99,
        "n_bootstrap": NB,
        "n_bootstrap_f6": NB_F6,
        "n_perm_mc": N_PERM_MC,
        "elapsed_seconds": round(time.time() - t0, 2),
        "overall_status": "PASS" if all([c1_pass, c2_pass, c3_pass, c4_pass, c5_pass, c6_pass, c7_pass, c8_pass, c9_pass, c10_pass]) else "FAIL",
        "audits": {
            "random_site_overlap": {
                "autosomes_only": sorted(rand_chroms, key=lambda c: int(c)),
                "n_random_sites": len(rand_coords),
                "n_tables_checked": len(overlap_rows),
                "total_coordinate_overlaps": total_rand_overlaps,
                "table": "table_audit_random_site_overlap.csv",
            },
            "missing_score_complete_case": {
                "coverage_guard_threshold": 0.99,
                "mendel_n_missing_all15": int(ma_mn["n_missing"].max()),
                "clinvar_n_missing_non_nt": int(ma_cv_other["n_missing"].max()),
                "clinvar_n_missing_nt": int(ma_cv_nt["n_missing"].max()),
                "clinvar_missing_frac_nt": round(float(ma_cv_nt["missing_frac"].max()), 6),
                "max_abs_delta_auroc_impute_vs_drop": round(max_abs_delta_auroc, 6),
                "table": "table_audit_missing_complete_case.csv",
            },
            "splice_donor_unmasked_clinvar_paired": {
                "R2_fn": round(float(s5_splice_donor_cv["R2_fn"]), 4),
                "R2_fn_CI": [round(float(s5_splice_donor_cv["R2_fn_lo"]), 4), round(float(s5_splice_donor_cv["R2_fn_hi"]), 4)],
                "R2_diff": round(float(s5_splice_donor_cv["R2_diff"]), 4),
                "R2_diff_CI": [round(float(s5_splice_donor_cv["R2_diff_lo"]), 4), round(float(s5_splice_donor_cv["R2_diff_hi"]), 4)],
                "p_mc_r_fn": float(s5_splice_donor_cv["p_exact_r_fn"]),
            },
        },
        "checks": [
            {
                "id": 1,
                "name": "Matched context & scoring conventions",
                "status": "PASS" if c1_pass else "FAIL",
                "table": "table_check1_protocol.csv",
                "evidence": {
                    "n_models_checked": int(len(df_check1)),
                    "n_context_matched": int(df_check1["context_matched"].sum()),
                    "nt_contexts_bp": sorted(df_check1[df_check1["family"].str.startswith("NT")]["L_context_bp"].unique().tolist()),
                    "hyena_long_contexts_bp": sorted(df_check1[df_check1["model"].isin(HYENA_LONG_MODELS)]["L_context_bp"].unique().tolist()),
                },
            },
            {
                "id": 2,
                "name": "Mathematical verification of geometric strand averaging & bits/nt",
                "status": "PASS" if c2_pass else "FAIL",
                "table": "table_check2_strand_math.csv",
                "evidence": {
                    "n_autoregressive_parquets": int(len(df_check2)),
                    "n_passed": int(df_check2["passed"].sum()),
                    "max_sum_err_all": float(df_check2["max_sum_err_all"].max()),
                    "max_sum_err_both": float(df_check2["max_sum_err_both"].max()),
                    "min_p_geom": float(df_check2["min_p_geom"].min()),
                    "max_llr_identity_err": float(df_check2["max_llr_identity_err"].max()),
                    "min_s_ref_bits": float(df_check2["min_s_ref_bits"].min()),
                },
            },
            {
                "id": 3,
                "name": "Site & capability sample completeness",
                "status": "PASS" if c3_pass else "FAIL",
                "table": "table_F2_site_classes.csv, table_F3_summary.csv",
                "evidence": {
                    "expected_prespec_sites": expected_prespec_n,
                    "expected_random_sites": expected_random_n,
                    "expected_clinvar_heldout": 2841,
                    "expected_mendel_heldout": 1240,
                    "min_prespec_coverage_indep14": round(min_ps_frac, 6),
                    "min_random_coverage_indep14": round(min_rn_frac, 6),
                    "min_clinvar_coverage_indep14": round(min_cv_frac, 6),
                    "min_mendel_coverage_indep14": round(min_mn_frac, 6),
                    "evo2_7b_neardup_prespec_sites": int(PRESPEC_META["evo2-7b"]["n_prespec_sites"]),
                },
            },
            {
                "id": 4,
                "name": "Repeat-matched (unmasked) vs unmatched audit",
                "status": "PASS" if c4_pass else "FAIL",
                "table": "table_S3_repeat_matched.csv",
                "evidence": {
                    "control_neutral_max_softmasked_frac": neut_sm,
                    "control_repeat_min_softmasked_frac": rep_sm,
                    "enhancer_dELS_softmasked_frac": float(enh_s3["frac_softmasked"].iloc[0]),
                    "max_repeat_inflation_enhancer_bits": round(float(enh_s3["repeat_inflation_bits"].max()), 4),
                    "max_repeat_inflation_enhancer_model": str(enh_s3.loc[enh_s3["repeat_inflation_bits"].idxmax(), "model"]),
                    "max_repeat_inflation_regulatory_bits": round(float(reg_s3["repeat_inflation_bits"].max()), 4),
                    "max_repeat_inflation_regulatory_model": str(reg_s3.loc[reg_s3["repeat_inflation_bits"].idxmax(), "model"]),
                },
            },
            {
                "id": 5,
                "name": "Strand aggregation & published score validation",
                "status": "PASS" if c5_pass else "FAIL",
                "table": "table_S2_validation_and_strands.csv",
                "evidence": {
                    "evo2_7b_base_clinvar_ho_arith": round(evo_cv_arith, 4),
                    "evo2_7b_base_clinvar_ho_geom": round(evo_cv_geom, 4),
                    "evo2_7b_base_clinvar_ho_spearman_vs_rel7B": round(evo_cv_sp, 4),
                    "nt25b_clinvar_ho_token_minus_released": round(nt_cv_delta, 4),
                    "nt25b_clinvar_ho_token_spearman_vs_released": round(nt_cv_sp, 4),
                    "esm2_proteingym_max_abs_diff_vs_released": round(esm_max_pg_diff, 6),
                },
            },
            {
                "id": 6,
                "name": "Correlations, exact permutations & 2,000-draw bootstrap CIs",
                "status": "PASS" if c6_pass else "FAIL",
                "table": "table_S5_correlations.csv",
                "evidence": {
                    "all14_clinvar_R2_fn": round(float(s5_main_cv["R2_fn"]), 4),
                    "all14_clinvar_R2_fn_CI": [round(float(s5_main_cv["R2_fn_lo"]), 4), round(float(s5_main_cv["R2_fn_hi"]), 4)],
                    "all14_clinvar_R2_gw": round(float(s5_main_cv["R2_gw"]), 4),
                    "all14_clinvar_R2_gw_CI": [round(float(s5_main_cv["R2_gw_lo"]), 4), round(float(s5_main_cv["R2_gw_hi"]), 4)],
                    "all14_clinvar_R2_diff": round(float(s5_main_cv["R2_diff"]), 4),
                    "all14_clinvar_R2_diff_CI": [round(float(s5_main_cv["R2_diff_lo"]), 4), round(float(s5_main_cv["R2_diff_hi"]), 4)],
                    "all14_mendel_R2_fn": round(float(s5_main_mn["R2_fn"]), 4),
                    "all14_mendel_R2_gw": round(float(s5_main_mn["R2_gw"]), 4),
                    "all14_mendel_R2_diff": round(float(s5_main_mn["R2_diff"]), 4),
                    "all14_mendel_R2_diff_CI": [round(float(s5_main_mn["R2_diff_lo"]), 4), round(float(s5_main_mn["R2_diff_hi"]), 4)],
                    "fam5_clinvar_R2_fn_vs_gw": [round(float(s5_fam_cv["R2_fn"]), 4), round(float(s5_fam_cv["R2_gw"]), 4)],
                    "fam5_clinvar_R2_diff_CI": [round(float(s5_fam_cv["R2_diff_lo"]), 4), round(float(s5_fam_cv["R2_diff_hi"]), 4)],
                    "fam5_clinvar_rho_gw_CI": [round(float(s5_fam_cv["rho_gw_lo"]), 4), round(float(s5_fam_cv["rho_gw_hi"]), 4)],
                    "fam5_mendel_R2_fn_vs_gw": [round(float(s5_fam_mn["R2_fn"]), 4), round(float(s5_fam_mn["R2_gw"]), 4)],
                    "splice_donor_unm_clinvar_R2_fn": round(float(s5_splice_donor_cv["R2_fn"]), 4),
                    "splice_donor_unm_clinvar_R2_fn_CI": [round(float(s5_splice_donor_cv["R2_fn_lo"]), 4), round(float(s5_splice_donor_cv["R2_fn_hi"]), 4)],
                },
            },
            {
                "id": 7,
                "name": "Influential-checkpoint & family leave-one-out sensitivity",
                "status": "PASS" if c7_pass else "FAIL",
                "table": "table_S4_sensitivity_loo.csv",
                "evidence": {
                    "n_regimes_per_axis": len(loo_regimes),
                    "clinvar_R2_fn_vs_gw_by_regime": {
                        k: {
                            "R2_fn": round(float(s4_cv.loc[k, "R2_fn"]), 4),
                            "R2_gw": round(float(s4_cv.loc[k, "R2_gw"]), 4),
                            "rho_fn": round(float(s4_cv.loc[k, "rho_fn"]), 4),
                            "rho_gw": round(float(s4_cv.loc[k, "rho_gw"]), 4),
                        }
                        for k in s4_cv.index
                    },
                    "mendel_R2_fn_vs_gw_by_regime": {
                        k: {
                            "R2_fn": round(float(s4_mn.loc[k, "R2_fn"]), 4),
                            "R2_gw": round(float(s4_mn.loc[k, "R2_gw"]), 4),
                            "rho_fn": round(float(s4_mn.loc[k, "rho_fn"]), 4),
                            "rho_gw": round(float(s4_mn.loc[k, "rho_gw"]), 4),
                        }
                        for k in s4_mn.index
                    },
                },
            },
            {
                "id": 8,
                "name": "Independent ESM-2 protein ladder recomputation",
                "status": "PASS" if c8_pass else "FAIL",
                "table": "table_F1_esm2.csv",
                "evidence": {
                    "max_abs_diff_L_vs_protein_ladder": float(max(esm_L_diffs)),
                    "max_abs_diff_pg_vs_protein_ladder": float(max(esm_pg_diffs)),
                    "max_abs_diff_cv_vs_clinvar_ladder": float(max(esm_cv_diffs)),
                    "L_strictly_decreasing_8M_to_3B": L_monotone,
                    "max_abs_diff_pg_vs_released_columns": round(esm_max_pg_diff, 6),
                    "esm2_15B_released_pg_spearman": round(pg_15b, 4),
                },
            },
            {
                "id": 9,
                "name": "Exploratory biological interpretation (phyloP100way within class)",
                "status": "PASS" if c9_pass else "FAIL",
                "table": "table_F6_evo2_phylop.csv, table_F6_evo2_binned.csv",
                "evidence": {
                    "flagged_exploratory": True,
                    "evo2_7b_base_rho_neg_sref_by_class": {
                        cls: round(float(f6_e2.loc[cls, "rho_neg_sref_phylop"]), 4) for cls in F6_CLASSES
                    },
                    "gpn_msa_rho_neg_sref_by_class": {
                        cls: round(float(f6_gpn.loc[cls, "rho_neg_sref_phylop"]), 4) for cls in F6_CLASSES
                    },
                    "n_decile_bins_total": int(len(df_F6_bin)),
                },
            },
            {
                "id": 10,
                "name": "Supplementary context/token/scaling tables & deliverable completeness",
                "status": "PASS" if c10_pass else "FAIL",
                "table": "table_S1_context_sensitivity.csv, table_S6_token_vs_marginal.csv, table_F5_scaling.csv",
                "evidence": {
                    "n_tables_written": len(table_counts),
                    "table_row_counts": table_counts,
                },
            },
        ],
    }

    with open(checklist_path, "w") as fh:
        json.dump(checklist, fh, indent=2)

    # -----------------------------------------------------------------------
    # CONCISE TERMINAL SUMMARY
    # -----------------------------------------------------------------------
    pd.set_option("display.width", 240)
    pd.set_option("display.max_columns", 30)

    print(f"\n=== VERIFICATION CHECKLIST SUMMARY ({checklist['overall_status']}) [{checklist['elapsed_seconds']}s] ===")
    for ch in checklist["checks"]:
        print(f"  [{ch['status']:4s}] #{ch['id']:2d} {ch['name']} -> {ch['table']}")

    print("\n=== TABLE S4: LOO & SENSITIVITY SUMMARY ===")
    s4_cols = ["axis", "group", "n_points", "r_fn", "R2_fn", "rho_fn", "p_exact_rho_fn", "r_gw", "R2_gw", "rho_gw", "R2_diff", "R2_diff_lo", "R2_diff_hi"]
    print(df_S4[s4_cols].round(3).to_string(index=False))

    print("\n=== TABLE F6: EXPLORATORY phyloP100way SPEARMAN (-s_ref vs phyloP, unmasked) ===")
    piv_f6 = df_F6_phylop.pivot(index="cls", columns="model", values="rho_neg_sref_phylop").reindex(F6_CLASSES)
    print(piv_f6.round(3).to_string())

    print("\n=== TABLE F6 BINNED (evo2-7b-base deciles: decile 1 vs decile 10 mean s_ref) ===")
    for reg, g in df_F6_bin.groupby("region", sort=False):
        d1, d10 = g.iloc[0], g.iloc[-1]
        print(f"  {reg:20s} D1(phyloP={d1.phylop_mean:+5.2f}): s_ref={d1.mean_sref:.3f}±{d1.se_sref:.3f}  |  D10(phyloP={d10.phylop_mean:+5.2f}): s_ref={d10.mean_sref:.3f}±{d10.se_sref:.3f}  (drop={d1.mean_sref - d10.mean_sref:+.3f} bits)")

    print(f"\nWrote {len(table_counts)} tables to {tables_dir} and checklist to {checklist_path}")


if __name__ == "__main__":
    main()
