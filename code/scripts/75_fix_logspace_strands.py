"""Fix Bug 2 (probability-space vs log-space strand averaging) on already-scored
autoregressive (Evo2 and HyenaDNA) parquet files in scoped/results/ (CPU-only).

Creates clean v2 score directories without modifying any original v1 files:
  - scoped/results/partA_scores_v2/
  - scoped/results/prespec_scores_v2/
  - scoped/results/prespec_scores_reduced_v2/

For autoregressive models (files with pfwd_A..pfwd_T columns):
  - Reconstructs reverse-complement strand probability pr = 2 * P_old - pf.
  - Verifies non-negativity (pr.min() > -1e-4) and unit normalization (|sum - 1| < 1e-3).
  - Computes exact log-space geometric mean Pg = softmax(0.5 * (log(pf) + log(pr))).
  - Saves p_{b} = Pg, pfwd_{b}, prc_{b}, and p_arith_{b} = P_old into *_v2/.
For gpn-msa-sapiens.parquet: copies unchanged into *_v2/.
For nucleotide-transformer-*.parquet: skipped (re-scored separately into *_v2/).
"""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from lib import BASES, HERE, OUT, auroc, bare, sha256

DIR_PAIRS = [
    ("partA_scores", "partA_scores_v2"),
    ("prespec_scores", "prespec_scores_v2"),
    ("prespec_scores_reduced", "prespec_scores_reduced_v2"),
]

PFWD_COLS = [f"pfwd_{b}" for b in BASES]
P_COLS = [f"p_{b}" for b in BASES]
PRC_COLS = [f"prc_{b}" for b in BASES]
PARITH_COLS = [f"p_arith_{b}" for b in BASES]
BASE_IDX = {b: i for i, b in enumerate(BASES)}


def convert_autoregressive(src_path: Path, dst_path: Path) -> dict:
    df = pd.read_parquet(src_path)
    pf = df[PFWD_COLS].to_numpy(dtype=np.float64)
    p_old = df[P_COLS].to_numpy(dtype=np.float64)

    pf_ok = np.isfinite(pf).all(axis=1)
    po_ok = np.isfinite(p_old).all(axis=1)
    both_ok = pf_ok & po_ok
    only_po = (~pf_ok) & po_ok
    only_pf = pf_ok & (~po_ok)
    neither = (~pf_ok) & (~po_ok)

    pr = np.full_like(p_old, np.nan)
    pg = np.full_like(p_old, np.nan)

    pr_min = np.nan
    pr_sum_err = np.nan
    pf_sum_err = np.nan
    llr_identity_err = np.nan

    if both_ok.any():
        pf_b = pf[both_ok]
        po_b = p_old[both_ok]
        pr_b = 2.0 * po_b - pf_b

        pr_min = float(pr_b.min())
        pr_sum_err = float(np.abs(pr_b.sum(axis=1) - 1.0).max())
        pf_sum_err = float(np.abs(pf_b.sum(axis=1) - 1.0).max())
        assert pr_min > -1e-4, f"{src_path}: pr.min()={pr_min:.6e} <= -1e-4"
        assert pr_sum_err < 1e-3, f"{src_path}: max |pr.sum(1)-1|={pr_sum_err:.6e} >= 1e-3"
        assert pf_sum_err < 1e-3, f"{src_path}: max |pf.sum(1)-1|={pf_sum_err:.6e} >= 1e-3"

        pf_c = np.clip(pf_b, 1e-12, 1.0)
        pr_c = np.clip(pr_b, 1e-12, 1.0)
        pr_c = pr_c / pr_c.sum(axis=1, keepdims=True)

        lp = 0.5 * (np.log(pf_c) + np.log(pr_c))
        pg_b = np.exp(lp - lp.max(axis=1, keepdims=True))
        pg_b = pg_b / pg_b.sum(axis=1, keepdims=True)

        # Sanity check: log-space geometric mean LLR equals mean of forward and RC LLRs
        llr_g = np.log2(pg_b[:, 1:]) - np.log2(pg_b[:, :1])
        llr_avg = 0.5 * (
            (np.log2(pf_c[:, 1:]) - np.log2(pf_c[:, :1]))
            + (np.log2(pr_c[:, 1:]) - np.log2(pr_c[:, :1]))
        )
        llr_identity_err = float(np.abs(llr_g - llr_avg).max())
        assert llr_identity_err < 1e-10, f"{src_path}: LLR identity error {llr_identity_err}"

        pr[both_ok] = pr_c
        pg[both_ok] = pg_b

    if only_pf.any():
        pf_s = np.clip(pf[only_pf], 1e-12, 1.0)
        pf_s = pf_s / pf_s.sum(axis=1, keepdims=True)
        pg[only_pf] = pf_s

    if only_po.any():
        po_s = np.clip(p_old[only_po], 1e-12, 1.0)
        po_s = po_s / po_s.sum(axis=1, keepdims=True)
        pr[only_po] = po_s
        pg[only_po] = po_s

    pg_ok = np.isfinite(pg).all(axis=1)
    if pg_ok.any():
        pg_sum_err = float(np.abs(pg[pg_ok].sum(axis=1) - 1.0).max())
        assert pg_sum_err < 1e-12, f"{src_path}: Pg sum error {pg_sum_err}"
        assert pg[pg_ok].min() > 0.0, f"{src_path}: non-positive Pg"

    out = df.copy()
    for i, b in enumerate(BASES):
        out[f"p_{b}"] = pg[:, i]
        out[f"pfwd_{b}"] = pf[:, i]
        out[f"prc_{b}"] = pr[:, i]
        out[f"p_arith_{b}"] = p_old[:, i]

    out.to_parquet(dst_path, index=False)

    max_abs_diff = float(np.nanmax(np.abs(pg - p_old))) if pg_ok.any() else np.nan
    return dict(
        dir=src_path.parent.name,
        file=src_path.name,
        action="converted_logspace",
        n=len(df),
        both=int(both_ok.sum()),
        only_po=int(only_po.sum()),
        only_pf=int(only_pf.sum()),
        neither=int(neither.sum()),
        pr_min=pr_min,
        pr_sum_err=pr_sum_err,
        llr_id_err=llr_identity_err,
        max_dp=max_abs_diff,
    )


def dist(df: pd.DataFrame) -> np.ndarray:
    p = np.clip(df[P_COLS].to_numpy(dtype=np.float64), 1e-12, None)
    return p / p.sum(axis=1, keepdims=True)


def compute_prespec_metrics(
    score_path: Path, sites_df: pd.DataFrame
) -> dict[str, float]:
    s = pd.read_parquet(score_path)
    s["chrom"] = bare(s.chrom).to_numpy()
    d = sites_df.merge(s.drop(columns=["ref"]), on=["chrom", "pos"], how="left")
    p = dist(d)
    ri = d.ref.map(BASE_IDX).to_numpy()
    s_ref = -np.log2(p[np.arange(len(d)), ri])
    s_ref[d.p_A.isna().to_numpy()] = np.nan
    d["s_ref"] = s_ref

    by_cls = d.groupby("cls")["s_ref"].mean()
    return {
        "coding_L": float(by_cls[["cds1", "cds2"]].mean()),
        "splice_donor_L": float(by_cls["splice_donor"]),
        "splice_acceptor_L": float(by_cls["splice_acceptor"]),
        "neutral_L": float(by_cls["control_neutral"]),
    }


def compute_partA_metrics(
    score_path: Path, variants_df: pd.DataFrame, heldout_df: pd.DataFrame
) -> dict[str, float]:
    s = pd.read_parquet(score_path)
    s["chrom"] = bare(s.chrom).to_numpy()
    s_nodup = s.drop(columns=["ref"])

    # Part A variants (random, clinvar all 6,000, mendel all 3,380)
    d = variants_df.merge(s_nodup, on=["chrom", "pos"], how="left")
    p = dist(d)
    ri = d.ref.map(BASE_IDX).to_numpy()
    ai = d.alt.map(BASE_IDX).fillna(0).astype(int).to_numpy()
    idx = np.arange(len(d))
    d["s_ref"] = -np.log2(p[idx, ri])
    d["neg_llr"] = np.log2(p[idx, ri]) - np.log2(p[idx, ai])
    d.loc[d.p_A.isna(), ["s_ref", "neg_llr"]] = np.nan

    rand = d[d.set == "random"]
    res = {"random_L": float(rand.s_ref.mean())}

    for st, key in [("clinvar", "clinvar_all"), ("mendel", "mendel_all")]:
        g = d[(d.set == st) & d.y.notna() & d.neg_llr.notna()]
        res[key] = float(auroc(g.y.to_numpy() > 0.5, g.neg_llr.to_numpy()))
        res[f"{key}_n"] = int(len(g))

    # Held-out capability variants (ClinVar 2,841, Mendelian 1,240)
    for st, key in [("clinvar", "clinvar_ho"), ("mendel", "mendel_ho")]:
        v = heldout_df[heldout_df.set == st].reset_index(drop=True)
        v = v.merge(s_nodup, on=["chrom", "pos"], how="left")
        pv = dist(v)
        n = np.arange(len(v))
        x = np.log2(pv[n, v.ref.map(BASE_IDX).to_numpy()]) - np.log2(
            pv[n, v.alt.map(BASE_IDX).to_numpy()]
        )
        ok = v.p_A.notna().to_numpy() & np.isfinite(x)
        x = np.where(ok, x, np.nanmedian(x[ok]))
        res[key] = float(auroc(v.y.to_numpy() > 0.5, x))
        res[f"{key}_n"] = int(len(v))

    return res


def main() -> None:
    pd.set_option("display.width", 260)
    pd.set_option("display.max_columns", 40)

    # 1-2. Create clean v2 directories and process every parquet file
    verif_rows = []
    for src_name, dst_name in DIR_PAIRS:
        src_dir = OUT / src_name
        dst_dir = OUT / dst_name
        dst_dir.mkdir(parents=True, exist_ok=True)

        for src_path in sorted(src_dir.glob("*.parquet")):
            name = src_path.name
            dst_path = dst_dir / name
            if name == "gpn-msa-sapiens.parquet":
                shutil.copy2(src_path, dst_path)
                assert sha256(src_path) == sha256(dst_path), f"Copy mismatch: {src_path}"
                verif_rows.append(
                    dict(
                        dir=src_name,
                        file=name,
                        action="copied_unchanged",
                        n=len(pd.read_parquet(dst_path)),
                        both=0,
                        only_po=0,
                        only_pf=0,
                        neither=0,
                        pr_min=np.nan,
                        pr_sum_err=np.nan,
                        llr_id_err=np.nan,
                        max_dp=0.0,
                    )
                )
            elif name.startswith("nucleotide-transformer-"):
                verif_rows.append(
                    dict(
                        dir=src_name,
                        file=name,
                        action="skipped_nt",
                        n=0,
                        both=0,
                        only_po=0,
                        only_pf=0,
                        neither=0,
                        pr_min=np.nan,
                        pr_sum_err=np.nan,
                        llr_id_err=np.nan,
                        max_dp=np.nan,
                    )
                )
            else:
                schema_cols = pd.read_parquet(src_path).columns
                if all(c in schema_cols for c in PFWD_COLS):
                    verif_rows.append(convert_autoregressive(src_path, dst_path))
                else:
                    raise ValueError(
                        f"Unexpected parquet without pfwd_A..T columns: {src_path}"
                    )

    verif_df = pd.DataFrame(verif_rows)
    print("=== VERIFICATION LOG ===")
    print(verif_df.to_string(index=False))

    # 3. Summary tables comparing v1 (arithmetic) vs v2 (log-space)
    model_order = [
        "evo2-7b",
        "evo2-7b-base",
        "hyenadna-tiny-1k-seqlen-hf",
        "hyenadna-small-32k-seqlen-hf",
        "hyenadna-medium-160k-seqlen-hf",
        "hyenadna-medium-450k-seqlen-hf",
        "hyenadna-large-1m-seqlen-hf",
    ]

    # Prespec table
    sites_full = pd.read_csv(HERE / "prespec" / "sites.tsv", sep="\t", dtype={"chrom": str})
    sites_full["chrom"] = bare(sites_full.chrom).to_numpy()
    sites_red = sites_full[sites_full.reduced].reset_index(drop=True)

    prespec_rows = []
    for m in model_order:
        if (OUT / "prespec_scores" / f"{m}.parquet").exists():
            src_d, dst_d, sites_df, scope = (
                OUT / "prespec_scores",
                OUT / "prespec_scores_v2",
                sites_full,
                "full (2000/cls)",
            )
        elif (OUT / "prespec_scores_reduced" / f"{m}.parquet").exists():
            src_d, dst_d, sites_df, scope = (
                OUT / "prespec_scores_reduced",
                OUT / "prespec_scores_reduced_v2",
                sites_red,
                "reduced (200/cls)",
            )
        else:
            continue

        m1 = compute_prespec_metrics(src_d / f"{m}.parquet", sites_df)
        m2 = compute_prespec_metrics(dst_d / f"{m}.parquet", sites_df)
        row = {"model": m, "scope": scope}
        for k in ["coding_L", "splice_donor_L", "splice_acceptor_L", "neutral_L"]:
            row[f"{k}_v1"] = m1[k]
            row[f"{k}_v2"] = m2[k]
            row[f"{k}_d"] = m2[k] - m1[k]
        prespec_rows.append(row)

    prespec_df = pd.DataFrame(prespec_rows)
    print("\n=== PRESPEC FUNCTIONAL-SITE L (bits/nt): v1 (arithmetic) vs v2 (log-space) ===")
    print(prespec_df.round(4).to_string(index=False))

    # Part A + held-out capability table
    variants = pd.read_parquet(OUT / "partA_variants.parquet")
    variants["chrom"] = bare(variants.chrom).to_numpy()
    heldout = pd.read_csv(
        HERE / "prespec" / "capability_variants.tsv", sep="\t", dtype={"chrom": str}
    )
    heldout["chrom"] = bare(heldout.chrom).to_numpy()

    parta_rows = []
    for m in model_order:
        p1 = OUT / "partA_scores" / f"{m}.parquet"
        p2 = OUT / "partA_scores_v2" / f"{m}.parquet"
        if not p1.exists():
            continue
        m1 = compute_partA_metrics(p1, variants, heldout)
        m2 = compute_partA_metrics(p2, variants, heldout)
        assert m1["clinvar_all_n"] == 6000 and m2["clinvar_all_n"] == 6000
        assert m1["clinvar_ho_n"] == 2841 and m2["clinvar_ho_n"] == 2841
        assert m1["mendel_all_n"] == 3380 and m2["mendel_all_n"] == 3380
        assert m1["mendel_ho_n"] == 1240 and m2["mendel_ho_n"] == 1240

        row = {"model": m}
        for k in ["random_L", "clinvar_all", "clinvar_ho", "mendel_all", "mendel_ho"]:
            row[f"{k}_v1"] = m1[k]
            row[f"{k}_v2"] = m2[k]
            row[f"{k}_d"] = m2[k] - m1[k]
        parta_rows.append(row)

    parta_df = pd.DataFrame(parta_rows)
    print("\n=== PART A RANDOM L & AUROC (v1 arithmetic vs v2 log-space) ===")
    print(parta_df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
