#!/usr/bin/env python3
"""Publication-Grade Figures Generator (STRICTLY CPU-ONLY).

Generates all 6 main figures (F1–F6) and 6 supplementary figures (S1–S6) in both
300-DPI PNG and vector PDF formats, reading every statistic dynamically from the
verified CSV tables produced by 80_pub_verify.py (zero hardcoded data values).

Usage:
  CUDA_VISIBLE_DEVICES="" python code/scripts/81_pub_figures.py \
      --tables-dir results/tables \
      --out-dir paper/figures \
      --checklist results/verification_checklist.json
"""
from __future__ import annotations

import os

# Strictly CPU-only — never touch GPU/CUDA
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from scipy import stats

# --------------------------------------------------------------------------- global publication style
# Okabe-Ito colorblind-safe family palette (consistent across every figure)
FAM_COLOR = {
    "NT-v2": "#0072B2",      # Blue
    "NT-v1": "#E69F00",      # Orange
    "HyenaDNA": "#009E73",   # Bluish green
    "Evo2": "#CC79A7",       # Reddish purple
    "GPN-MSA": "#D55E00",    # Vermillion
    "ESM-2": "#0072B2",      # Blue (protein-only figure)
}
# High-contrast text palette (darkens NT-v1 orange for legible axis/annotation labels on white)
FAM_TEXT_COLOR = {
    "NT-v2": "#0072B2",
    "NT-v1": "#B37400",
    "HyenaDNA": "#007D5B",
    "Evo2": "#9E4C7D",
    "GPN-MSA": "#C24E00",
    "ESM-2": "#0072B2",
}
FAM_MARKER = {
    "NT-v2": "o",
    "NT-v1": "s",
    "HyenaDNA": "D",
    "Evo2": "^",
    "GPN-MSA": "P",
    "ESM-2": "o",
}
FAM_ORDER = ["HyenaDNA", "NT-v1", "NT-v2", "Evo2", "GPN-MSA"]

REGIME_COLOR = {
    "Human-only (single genome)": "#009E73",
    "Human-only (hg38 / 1000G)": "#E69F00",
    "Multi-species (850 genomes)": "#0072B2",
    "All domains (OpenGenome2)": "#CC79A7",
    "100-vertebrate MSA": "#D55E00",
}

SITE_CLASS_ORDER = [
    "genome_wide_random",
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

SITE_CLASS_LABEL = {
    "genome_wide_random": "Genome-wide\nrandom",
    "control_repeat": "Repeat\n(control)",
    "control_neutral": "Neutral\n(control)",
    "enhancer_dELS": "Enhancer\ndELS",
    "utr3": "3' UTR",
    "utr5": "5' UTR",
    "promoter": "Promoter",
    "cds3": "CDS\ncodon 3",
    "conserved_noncoding": "Conserved\nnoncoding*",
    "cds1": "CDS\ncodon 1",
    "cds2": "CDS\ncodon 2",
    "splice_acceptor": "Splice\nacceptor",
    "splice_donor": "Splice\ndonor",
}

SITE_CLASS_FLAT = {
    "genome_wide_random": "Genome-wide random",
    "control_repeat": "Repeat (control)",
    "control_neutral": "Neutral (control)",
    "enhancer_dELS": "Enhancer (dELS)",
    "utr3": "3' UTR",
    "utr5": "5' UTR",
    "promoter": "Promoter",
    "cds3": "CDS codon 3",
    "conserved_noncoding": "Conserved noncoding*",
    "cds1": "CDS codon 1",
    "cds2": "CDS codon 2",
    "splice_acceptor": "Splice acceptor",
    "splice_donor": "Splice donor",
}


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.8,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "legend.fontsize": 7.8,
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def short_model(m: str) -> str:
    mapping = {
        "nucleotide-transformer-v2-50m-multi-species": "NT-v2 50M",
        "nucleotide-transformer-v2-100m-multi-species": "NT-v2 100M",
        "nucleotide-transformer-v2-250m-multi-species": "NT-v2 250M",
        "nucleotide-transformer-v2-500m-multi-species": "NT-v2 500M",
        "nucleotide-transformer-500m-human-ref": "NT-v1 500M (hg38)",
        "nucleotide-transformer-500m-1000g": "NT-v1 500M (1000G)",
        "nucleotide-transformer-2.5b-multi-species": "NT-v1 2.5B (MS)",
        "hyenadna-tiny-1k-seqlen-hf": "HyenaDNA tiny-1k",
        "hyenadna-small-32k-seqlen-hf": "HyenaDNA small-32k",
        "hyenadna-medium-160k-seqlen-hf": "HyenaDNA med-160k",
        "hyenadna-medium-450k-seqlen-hf": "HyenaDNA med-450k",
        "hyenadna-large-1m-seqlen-hf": "HyenaDNA large-1m",
        "evo2-7b-base": "Evo2-7B-base",
        "evo2-7b": "Evo2-7B (1M)",
        "evo2-1b-base (released)": "Evo2-1B (rel.)",
        "evo2-40b (released)": "Evo2-40B (rel.)",
        "gpn-msa-sapiens": "GPN-MSA",
        "esm2_t6_8M_UR50D": "8M",
        "esm2_t12_35M_UR50D": "35M",
        "esm2_t30_150M_UR50D": "150M",
        "esm2_t33_650M_UR50D": "650M",
        "esm2_t36_3B_UR50D": "3B",
        "esm2_t48_15B_UR50D (released)": "15B (rel.)",
    }
    return mapping.get(m, m)


def panel_label(ax: plt.Axes, letter: str, x: float = -0.11, y: float = 1.07) -> None:
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=11.5,
        fontweight="bold",
        va="bottom",
        ha="left",
        color="#111111",
    )


def style_grid(ax: plt.Axes, axis: str = "both") -> None:
    ax.set_axisbelow(True)
    ax.grid(True, axis=axis, color="#D8D8D8", linestyle="--", linewidth=0.55, alpha=0.7)


def save_fig(fig: plt.Figure, out_dir: Path, name: str) -> None:
    png_path = out_dir / f"{name}.png"
    pdf_path = out_dir / f"{name}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.10)
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)
    print(f"  [saved] {name}.png (300 DPI) & {name}.pdf")


def ols_band(x: np.ndarray, y: np.ndarray, xgrid: np.ndarray, alpha: float = 0.05):
    """OLS fit and 95% confidence band for the mean regression line."""
    ok = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[ok], y[ok]
    n = len(xv)
    slope, intercept = np.polyfit(xv, yv, 1)
    yhat = intercept + slope * xgrid
    resid = yv - (intercept + slope * xv)
    s_err = np.sqrt(np.sum(resid**2) / max(n - 2, 1))
    t_val = stats.t.ppf(1.0 - alpha / 2.0, df=max(n - 2, 1))
    xmean = np.mean(xv)
    sxx = np.sum((xv - xmean) ** 2)
    se = s_err * np.sqrt(1.0 / n + (xgrid - xmean) ** 2 / max(sxx, 1e-12))
    return yhat, yhat - t_val * se, yhat + t_val * se, slope, intercept


def fmt_p_eq(p: float) -> str:
    """Return formatted '= 0.017' or '< 1e-4' for clean 'p ...' display."""
    if not np.isfinite(p):
        return "= n/a"
    if p < 1e-4:
        return "< 1e-4"
    if p < 0.001:
        return f"= {p:.4f}"
    return f"= {p:.3f}"


def family_legend_handles(include_evo2_note: bool = False) -> list:
    handles = []
    for f in FAM_ORDER:
        lbl = f"{f} (site-level lower bound)" if (include_evo2_note and f == "Evo2") else f
        handles.append(
            mlines.Line2D(
                [],
                [],
                color=FAM_COLOR[f],
                marker=FAM_MARKER[f],
                linestyle="None",
                markersize=6.0,
                markeredgecolor="white",
                markeredgewidth=0.5,
                label=lbl,
            )
        )
    return handles


def load_tables(tables_dir: Path, checklist_path: Path) -> tuple[dict[str, pd.DataFrame], dict]:
    names = [
        "table_F1_esm2",
        "table_F2_site_classes",
        "table_F3_summary",
        "table_F5_scaling",
        "table_F6_evo2_phylop",
        "table_F6_evo2_binned",
        "table_S1_context_sensitivity",
        "table_S2_validation_and_strands",
        "table_S3_repeat_matched",
        "table_S4_sensitivity_loo",
        "table_S5_correlations",
        "table_S6_token_vs_marginal",
        "table_check1_protocol",
        "table_check2_strand_math",
    ]
    tbls = {}
    for nm in names:
        p = tables_dir / f"{nm}.csv"
        if not p.exists():
            raise FileNotFoundError(f"Missing required table: {p}")
        tbls[nm] = pd.read_csv(p)
    with open(checklist_path, "r", encoding="utf-8") as fh:
        chk = json.load(fh)
    return tbls, chk


# --------------------------------------------------------------------------- F1: Protein scaling
def plot_F1_protein_scaling(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    df = tbls["table_F1_esm2"]
    s5 = tbls["table_S5_correlations"]
    m = df[df["L_bits_per_res"].notna()].sort_values("L_bits_per_res", ascending=False).reset_index(drop=True)
    rel15 = df[df["L_bits_per_res"].isna()]
    r15 = float(rel15["pg_released_spearman"].iloc[0]) if len(rel15) else np.nan

    s5_cv = s5[s5["group"] == "ESM2_protein_ClinVar"].iloc[0]
    s5_pg = s5[s5["group"] == "ESM2_protein_ProteinGym"].iloc[0]

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.1))
    fig.subplots_adjust(wspace=0.33, top=0.80, bottom=0.16)

    col_main = "#0072B2"
    col_sec = "#56B4E9"

    # Panel A: Loss vs ClinVar AUROC
    ax = axes[0]
    style_grid(ax)
    ax.errorbar(
        m["L_bits_per_res"],
        m["clinvar_auroc"],
        yerr=[m["clinvar_auroc"] - m["clinvar_auroc_lo"], m["clinvar_auroc_hi"] - m["clinvar_auroc"]],
        xerr=1.96 * m["L_seq_se"],
        fmt="o-",
        color=col_main,
        ecolor="#4A89B8",
        capsize=2.5,
        lw=1.8,
        ms=6.5,
        markeredgecolor="white",
        markeredgewidth=0.6,
        zorder=4,
    )
    offsets_a = {
        "8M": (8, -10),
        "35M": (8, -10),
        "150M": (8, -10),
        "650M": (6, -15),
        "3B": (0, -15),
    }
    for r in m.itertuples():
        lbl = short_model(r.model)
        dx, dy = offsets_a.get(lbl, (6, 6))
        ax.annotate(
            lbl,
            (r.L_bits_per_res, r.clinvar_auroc),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.0,
            fontweight="bold",
            color="#1A1A1A",
            ha="center" if dx == 0 else ("left" if dx > 0 else "right"),
        )
    # Annotate first and last step slopes
    first_step = m.iloc[1]
    last_step = m.iloc[-1]
    ax.annotate(
        f"+{first_step['step_dClinVar_per_bit']:.2f}/bit",
        xy=(0.5 * (m.loc[0, "L_bits_per_res"] + m.loc[1, "L_bits_per_res"]), 0.5 * (m.loc[0, "clinvar_auroc"] + m.loc[1, "clinvar_auroc"])),
        xytext=(-14, 14),
        textcoords="offset points",
        fontsize=7.3,
        color="#005282",
        ha="center",
    )
    ax.annotate(
        f"+{last_step['step_dClinVar_per_bit']:.2f}/bit\n(diminishing)",
        xy=(0.5 * (m.loc[3, "L_bits_per_res"] + m.loc[4, "L_bits_per_res"]), 0.5 * (m.loc[3, "clinvar_auroc"] + m.loc[4, "clinvar_auroc"])),
        xytext=(0, 16),
        textcoords="offset points",
        fontsize=7.2,
        color="#555555",
        ha="center",
    )
    ax.set_xlim(m["L_bits_per_res"].max() + 0.22, m["L_bits_per_res"].min() - 0.30)
    ax.set_ylim(0.58, 0.95)
    ax.set_xlabel("Predictive loss L, bits/aa (lower = better →)")
    ax.set_ylabel("ClinVar missense AUROC")
    ax.set_title("ClinVar missense capability")
    stat_txt_a = (
        f"$R^2 = {s5_cv['R2_fn']:.3f}$\n"
        f"$r = {-s5_cv['r_fn']:.3f}$\n"
        f"$\\rho = {-s5_cv['rho_fn']:.2f}$ ($p {fmt_p_eq(s5_cv['p_exact_rho_fn'])}$)"
    )
    ax.text(
        0.04,
        0.95,
        stat_txt_a,
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
    )
    panel_label(ax, "A")

    # Panel B: Loss vs ProteinGym Spearman
    ax = axes[1]
    style_grid(ax)
    ax.errorbar(
        m["L_bits_per_res"],
        m["proteingym_spearman"],
        yerr=[m["proteingym_spearman"] - m["proteingym_spearman_lo"], m["proteingym_spearman_hi"] - m["proteingym_spearman"]],
        xerr=1.96 * m["L_seq_se"],
        fmt="o-",
        color=col_main,
        ecolor="#4A89B8",
        capsize=2.5,
        lw=1.8,
        ms=6.5,
        markeredgecolor="white",
        markeredgewidth=0.6,
        label="ESM-2 8M–3B (own LLR)",
        zorder=4,
    )
    if np.isfinite(r15):
        ax.axhline(r15, color="#D55E00", ls="--", lw=1.25, zorder=3, label=f"ESM-2 15B released ($\\rho={r15:.3f}$)")
        ax.annotate(
            f"ESM-2 15B released: $\\rho = {r15:.3f}$\n(L unmeasured; apparent plateau 3B→15B)",
            xy=(m["L_bits_per_res"].max() - 0.14, r15),
            xytext=(m["L_bits_per_res"].max() + 0.18, 0.502),
            fontsize=6.7,
            color="#B04600",
            ha="left",
            va="top",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#E6B89C", alpha=0.92),
            arrowprops=dict(arrowstyle="->", color="#D55E00", lw=0.85, connectionstyle="arc3,rad=0.14"),
            zorder=6,
        )
    offsets_b = {
        "8M": (8, -10, "left"),
        "35M": (8, -10, "left"),
        "150M": (8, -11, "left"),
        "650M": (0, -28, "center"),
        "3B": (4, -14, "left"),
    }
    for r in m.itertuples():
        lbl = short_model(r.model)
        dx, dy, ha = offsets_b.get(lbl, (6, 6, "left"))
        ax.annotate(
            lbl,
            (r.L_bits_per_res, r.proteingym_spearman),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.0,
            fontweight="bold",
            color="#1A1A1A",
            ha=ha,
        )
    ax.set_xlim(m["L_bits_per_res"].max() + 0.22, m["L_bits_per_res"].min() - 0.30)
    ax.set_ylim(0.15, 0.515)
    ax.set_xlabel("Predictive loss L, bits/aa (lower = better →)")
    ax.set_ylabel("ProteinGym DMS Spearman $\\rho$")
    ax.set_title("ProteinGym DMS capability")
    stat_txt_b = (
        f"$R^2 = {s5_pg['R2_fn']:.3f}$\n"
        f"$r = {-s5_pg['r_fn']:.3f}$\n"
        f"$\\rho = {-s5_pg['rho_fn']:.2f}$ ($p {fmt_p_eq(s5_pg['p_exact_rho_fn'])}$)"
    )
    ax.text(
        0.96,
        0.06,
        stat_txt_b,
        transform=ax.transAxes,
        va="bottom",
        ha="right",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
    )
    panel_label(ax, "B")

    # Panel C: Marginal capability gain per bit of loss reduction
    ax = axes[2]
    style_grid(ax, axis="y")
    steps_df = m.iloc[1:].reset_index(drop=True)
    step_labels = [f"{short_model(a)}→{short_model(b)}" for a, b in zip(m["model"].iloc[:-1], m["model"].iloc[1:])]
    x = np.arange(len(step_labels))
    w = 0.36
    b1 = ax.bar(
        x - w / 2,
        steps_df["step_dClinVar_per_bit"],
        width=w,
        color=col_main,
        edgecolor="white",
        linewidth=0.6,
        label="ClinVar $\\Delta$AUROC / bit",
    )
    b2 = ax.bar(
        x + w / 2,
        steps_df["step_dPG_per_bit"],
        width=w,
        color=col_sec,
        edgecolor="#0072B2",
        linewidth=0.6,
        label="ProteinGym $\\Delta\\rho$ / bit",
    )
    ax.axhline(0.0, color="#333333", lw=0.8)
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            va = "bottom" if h >= 0 else "top"
            off = 0.006 if h >= 0 else -0.008
            lbl_val = f"−{abs(h):.3f}" if (-0.005 < h < 0.0) else f"{h:+.2f}"
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + off,
                lbl_val,
                ha="center",
                va=va,
                fontsize=7.0,
                color="#222222",
            )
    ax.set_xticks(x)
    ax.set_xticklabels(step_labels, fontsize=7.6)
    ax.set_ylim(-0.04, 0.31)
    ax.set_xlabel("ESM-2 scale transition")
    ax.set_ylabel("Capability gain per bit of loss removed")
    ax.set_title("Marginal returns across scale")
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.4)
    panel_label(ax, "C")

    n_res = int(m["n_wt_residues"].iloc[0])
    n_seq = int(m["n_wt_seqs"].iloc[0])
    fig.suptitle(
        f"Lower predictive loss tracks biological capability in protein language models (ESM-2, 8M–3B; {n_res:,} WT residues across {n_seq} proteins)",
        fontsize=10.2,
        fontweight="bold",
        y=0.97,
    )
    save_fig(fig, out_dir, "F1_protein_scaling")


# --------------------------------------------------------------------------- F2: Functional genomic predictability
def plot_F2_functional_predictability(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    f2 = tbls["table_F2_site_classes"]
    f3 = tbls["table_F3_summary"]
    f3_ind = f3[~f3["near_duplicate"]].copy()

    # Order models by family then descending L_coding_unmasked
    fam_rank = {f: i for i, f in enumerate(FAM_ORDER)}
    f3_ind["fam_rank"] = f3_ind["family"].map(fam_rank)
    f3_ind = f3_ind.sort_values(["fam_rank", "L_coding_unmasked"], ascending=[True, False]).reset_index(drop=True)
    mods = f3_ind["model"].tolist()

    # Build heatmap matrix: use L_unmasked when finite, else L (for genome_wide_random and control_repeat)
    f2_ind = f2[~f2["near_duplicate"]].copy()
    f2_ind["L_plot"] = np.where(f2_ind["L_unmasked"].notna(), f2_ind["L_unmasked"], f2_ind["L"])
    mat = f2_ind.pivot(index="model", columns="cls", values="L_plot").reindex(index=mods, columns=SITE_CLASS_ORDER)

    fig, (ax_hm, ax_dl) = plt.subplots(
        1,
        2,
        figsize=(14.8, 6.4),
        gridspec_kw={"width_ratios": [2.05, 1.0], "wspace": 0.16},
    )
    fig.subplots_adjust(top=0.84, bottom=0.18, left=0.13, right=0.97)

    # Custom colorblind-safe diverging colormap anchored to pure white at 2.00 bits
    # (<2.00: deep blue -> sky blue -> white; >2.00: white -> warm amber -> vermillion)
    norm = mcolors.TwoSlopeNorm(vmin=0.0, vcenter=2.0, vmax=2.55)
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "blue_white_vermillion",
        [
            (0.00, "#08306B"),
            (0.20, "#2171B5"),
            (0.38, "#6BAED6"),
            (0.47, "#DEEBF7"),
            (0.50, "#FFFFFF"),
            (0.75, "#FDB863"),
            (1.00, "#D55E00"),
        ],
    )

    im = ax_hm.imshow(mat.to_numpy(), cmap=cmap, norm=norm, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat.iat[i, j]
            if np.isfinite(v):
                txt_col = "white" if (v < 0.85 or v > 2.38) else "#111111"
                ax_hm.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.0, color=txt_col, fontweight="normal")

    # Family separator lines
    fams_ordered = f3_ind["family"].tolist()
    for idx in range(1, len(fams_ordered)):
        if fams_ordered[idx] != fams_ordered[idx - 1]:
            ax_hm.axhline(idx - 0.5, color="#333333", lw=1.0, zorder=5)
            ax_dl.axhline(idx - 0.5, color="#CCCCCC", lw=0.8, zorder=1)
    # Separator between reference/controls and functional site classes
    ax_hm.axvline(2.5, color="#222222", lw=1.2, ls="-")
    ax_hm.axvline(0.5, color="#555555", lw=0.8, ls=":")

    ax_hm.set_xticks(range(len(SITE_CLASS_ORDER)))
    ax_hm.set_xticklabels([SITE_CLASS_LABEL[c] for c in SITE_CLASS_ORDER], fontsize=7.1, rotation=30, ha="right")
    ax_hm.set_yticks(range(len(mods)))
    ax_hm.set_yticklabels([short_model(m) for m in mods], fontsize=8.0, fontweight="normal")
    for tl, fam in zip(ax_hm.get_yticklabels(), fams_ordered):
        tl.set_color(FAM_TEXT_COLOR[fam])
    ax_hm.spines["top"].set_visible(True)
    ax_hm.spines["right"].set_visible(True)
    ax_hm.spines["top"].set_color("#999999")
    ax_hm.spines["right"].set_color("#999999")
    ax_hm.set_title("Unmasked predictive loss L (bits/nt; 2.00 = uniform guess, blue = stronger prediction)", pad=8)

    cbar = fig.colorbar(im, ax=ax_hm, fraction=0.025, pad=0.02, aspect=28)
    cbar.set_label("L (bits/nt)", fontsize=8.0)
    cbar.set_ticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    cbar.ax.tick_params(labelsize=7.5)
    panel_label(ax_hm, "A", x=-0.16, y=1.03)

    # Panel B: Functional-vs-Neutral Gain (dL_coding_unm and dL_reg_unm)
    style_grid(ax_dl, axis="x")
    y_pos = np.arange(len(mods))
    ax_dl.axvspan(-0.10, 0.10, color="#EEEEEE", zorder=0, label="±0.10 bit equivalence")
    ax_dl.axvline(0.0, color="#444444", lw=0.9, ls="--", zorder=2)

    off = 0.17
    for idx, r in enumerate(f3_ind.itertuples()):
        fc = FAM_COLOR[r.family]
        # Coding unmasked gain
        ax_dl.errorbar(
            r.dL_coding_unm,
            idx - off,
            xerr=[[max(0.0, r.dL_coding_unm - r.dL_coding_unm_lo)], [max(0.0, r.dL_coding_unm_hi - r.dL_coding_unm)]],
            fmt="o",
            color=fc,
            ms=5.5,
            capsize=2.0,
            lw=1.1,
            markeredgecolor="white",
            markeredgewidth=0.5,
            zorder=4,
        )
        # Regulatory unmasked gain
        ax_dl.errorbar(
            r.dL_reg_unm,
            idx + off,
            xerr=[[max(0.0, r.dL_reg_unm - r.dL_reg_unm_lo)], [max(0.0, r.dL_reg_unm_hi - r.dL_reg_unm)]],
            fmt="s",
            color=fc,
            mfc="white",
            ms=4.8,
            capsize=1.8,
            lw=1.0,
            zorder=4,
        )

    ax_dl.set_yticks(y_pos)
    ax_dl.set_yticklabels([])
    ax_dl.set_ylim(len(mods) - 0.5, -0.5)
    ax_dl.set_xlabel("$\\Delta L_{\\mathrm{neutral}} = L_{\\mathrm{neutral}} - L_{\\mathrm{func}}$ (bits/nt)")
    ax_dl.set_title("Functional gain over own neutral control", pad=8)

    h_cod = mlines.Line2D([], [], color="#333333", marker="o", linestyle="None", ms=5.5, label="Coding (CDS 1–2, unmasked)")
    h_reg = mlines.Line2D([], [], color="#333333", marker="s", mfc="white", linestyle="None", ms=5.0, label="Regulatory (unmasked)")
    h_eq = mpatches.Patch(facecolor="#EEEEEE", edgecolor="#CCCCCC", label="±0.10 bit equivalence margin")
    ax_dl.legend(handles=[h_cod, h_reg, h_eq], loc="upper right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.2)
    panel_label(ax_dl, "B", x=-0.06, y=1.03)

    n_sites = int(chk["checks"][2]["evidence"]["expected_prespec_sites"])
    n_per_cls = n_sites // 12
    fig.suptitle(
        f"Genomic models differ sharply in encoding biologically functional sequence ({n_per_cls:,} sites/class, odd autosomes; 14 models across 5 families)",
        fontsize=10.4,
        fontweight="bold",
        y=0.96,
    )
    fig.text(
        0.13,
        0.02,
        "Note: Genome-wide random and Repeat (control) columns show all sites; all other columns show repeat-unmasked sites. *Conserved noncoding defined by phyloP100way ≥ 3 (circular for GPN-MSA).",
        fontsize=7.3,
        color="#555555",
    )
    save_fig(fig, out_dir, "F2_functional_predictability")


# --------------------------------------------------------------------------- F3: The repeat trap & functional selectivity (formerly F4)
def plot_F3_repeat_trap(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    f3 = tbls["table_F3_summary"]
    d = f3[~f3["near_duplicate"]].copy().reset_index(drop=True)

    r_dl, _ = stats.pearsonr(d["dL_coding_unm"], d["auroc_clinvar"])
    rho_dl, p_rho = stats.spearmanr(d["dL_coding_unm"], d["auroc_clinvar"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2))
    fig.subplots_adjust(wspace=0.25, top=0.81, bottom=0.20)

    # Panel A: L_repeat vs L_coding_unmasked (preserved repeat-trap view)
    style_grid(ax1)
    lim_lo, lim_hi = 0.0, 2.15
    grid_diag = np.linspace(lim_lo, lim_hi, 100)
    ax1.fill_between(grid_diag, grid_diag, lim_hi, color="#FCEAEA", alpha=0.55, zorder=0)
    ax1.fill_between(grid_diag, lim_lo, grid_diag, color="#E8F4FA", alpha=0.55, zorder=0)
    ax1.plot([lim_lo, lim_hi], [lim_lo, lim_hi], color="#666666", ls="--", lw=1.0, zorder=1)
    ax1.text(
        0.54,
        1.25,
        "REPEAT TRAP\n($L_{\\mathrm{repeat}} < L_{\\mathrm{coding}}$:\nrepeat-driven predictability)",
        fontsize=7.6,
        fontweight="bold",
        color="#993333",
        ha="left",
        va="center",
    )
    ax1.text(
        1.68,
        0.72,
        "FUNCTIONAL BIOLOGY\n($L_{\\mathrm{coding}} < L_{\\mathrm{repeat}}$)",
        fontsize=7.6,
        fontweight="bold",
        color="#005282",
        ha="right",
        va="center",
    )

    # Connect NT-v2 trajectory 50M -> 100M -> 250M -> 500M with subtle directional arrows
    nt2 = d[d["family"] == "NT-v2"].sort_values("n_params").reset_index(drop=True)
    ax1.plot(nt2["L_repeat"], nt2["L_coding_unmasked"], color=FAM_COLOR["NT-v2"], lw=1.25, alpha=0.72, zorder=3)
    for k0, k1 in [(0, 1), (2, 3)]:
        ax1.annotate(
            "",
            xy=(nt2.loc[k1, "L_repeat"], nt2.loc[k1, "L_coding_unmasked"]),
            xytext=(nt2.loc[k0, "L_repeat"], nt2.loc[k0, "L_coding_unmasked"]),
            arrowprops=dict(arrowstyle="-|>", color=FAM_COLOR["NT-v2"], lw=1.3, mutation_scale=9.5, shrinkA=4, shrinkB=7),
            zorder=4,
        )

    off_a = {
        "gpn-msa-sapiens": (-12, 10, "right"),
        "evo2-7b-base": (12, 6, "left"),
        "nucleotide-transformer-v2-500m-multi-species": (-8, -16, "right"),
        "nucleotide-transformer-2.5b-multi-species": (12, -16, "left"),
        "nucleotide-transformer-v2-50m-multi-species": (8, 13, "left"),
        "nucleotide-transformer-500m-human-ref": (-16, 13, "right"),
        "hyenadna-large-1m-seqlen-hf": (6, -18, "left"),
        "hyenadna-tiny-1k-seqlen-hf": (-6, 13, "center"),
    }
    for r in d.itertuples():
        fc = FAM_COLOR[r.family]
        tc = FAM_TEXT_COLOR[r.family]
        mk = FAM_MARKER[r.family]
        ax1.errorbar(
            r.L_repeat,
            r.L_coding_unmasked,
            xerr=[[max(0.0, r.L_repeat - r.L_repeat_lo)], [max(0.0, r.L_repeat_hi - r.L_repeat)]],
            yerr=[[max(0.0, r.L_coding_unmasked - r.L_coding_unmasked_lo)], [max(0.0, r.L_coding_unmasked_hi - r.L_coding_unmasked)]],
            fmt=mk,
            color=fc,
            ms=6.5,
            capsize=1.8,
            lw=0.9,
            markeredgecolor="white",
            markeredgewidth=0.6,
            zorder=5,
        )
        if r.model in off_a:
            dx, dy, ha = off_a[r.model]
            lbl = {
                "gpn-msa-sapiens": "GPN-MSA",
                "evo2-7b-base": "Evo2-7B",
                "nucleotide-transformer-v2-500m-multi-species": "NT-v2 500M",
                "nucleotide-transformer-2.5b-multi-species": "NT-v1 2.5B",
                "nucleotide-transformer-v2-50m-multi-species": "NT-v2 50M",
                "nucleotide-transformer-500m-human-ref": "NT-v1 human",
                "hyenadna-large-1m-seqlen-hf": "HyenaDNA (32k–1m)",
                "hyenadna-tiny-1k-seqlen-hf": "Hyena tiny-1k",
            }.get(r.model, short_model(r.model))
            ax1.annotate(
                lbl,
                (r.L_repeat, r.L_coding_unmasked),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.4,
                fontweight="bold",
                color=tc,
                ha=ha,
                va="center",
                arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.6) if abs(dx) > 11 or abs(dy) > 13 else None,
            )

    ax1.set_xlim(0.50, 1.72)
    ax1.set_ylim(0.0, 2.15)
    ax1.set_xlabel("Repeat-control loss $L_{\\mathrm{repeat}}$ (bits/nt; lower = stronger repeat predictability)")
    ax1.set_ylabel("Coding (unmasked) loss $L_{\\mathrm{cod,unm}}$ (bits/nt; lower = better)")
    ax1.set_title("Repeat-driven vs. coding sequence predictability", pad=8)
    panel_label(ax1, "A")

    # Panel B: Neutral-baseline functional gain dL_cod = L_neutral - L_cod,unm vs ClinVar AUROC (Post-hoc)
    style_grid(ax2)
    ax2.axvspan(-0.10, 0.10, color="#EFEFEF", alpha=0.85, zorder=0)
    ax2.axvspan(0.10, 1.60, color="#EEF6FC", alpha=0.45, zorder=0)
    ax2.axvline(0.0, color="#555555", ls="--", lw=0.9, zorder=1)
    ax2.axhline(0.5, color="#555555", ls=":", lw=0.8, zorder=1)

    ax2.text(
        0.0,
        0.948,
        "±0.10 bit\nequiv.",
        fontsize=6.8,
        color="#666666",
        ha="center",
        va="top",
    )

    # Connect NT-v2 scaling trajectory 50M -> 500M
    ax2.plot(nt2["dL_coding_unm"], nt2["auroc_clinvar"], color=FAM_COLOR["NT-v2"], lw=1.25, alpha=0.72, zorder=3)
    ax2.annotate(
        "",
        xy=(nt2.loc[3, "dL_coding_unm"], nt2.loc[3, "auroc_clinvar"]),
        xytext=(nt2.loc[2, "dL_coding_unm"], nt2.loc[2, "auroc_clinvar"]),
        arrowprops=dict(arrowstyle="-|>", color=FAM_COLOR["NT-v2"], lw=1.3, mutation_scale=9, shrinkA=4, shrinkB=7),
        zorder=4,
    )

    off_b = {
        "gpn-msa-sapiens": (-12, 6, "right"),
        "evo2-7b-base": (-12, 0, "right"),
        "nucleotide-transformer-v2-500m-multi-species": (12, 8, "left"),
        "nucleotide-transformer-2.5b-multi-species": (20, 4, "left"),
        "nucleotide-transformer-v2-50m-multi-species": (24, -10, "left"),
        "nucleotide-transformer-500m-1000g": (-16, 34, "center"),
        "hyenadna-large-1m-seqlen-hf": (16, -20, "left"),
    }
    for r in d.itertuples():
        fc = FAM_COLOR[r.family]
        tc = FAM_TEXT_COLOR[r.family]
        mk = FAM_MARKER[r.family]
        ax2.errorbar(
            r.dL_coding_unm,
            r.auroc_clinvar,
            xerr=[[max(0.0, r.dL_coding_unm - r.dL_coding_unm_lo)], [max(0.0, r.dL_coding_unm_hi - r.dL_coding_unm)]],
            yerr=[[max(0.0, r.auroc_clinvar - r.auroc_clinvar_lo)], [max(0.0, r.auroc_clinvar_hi - r.auroc_clinvar)]],
            fmt=mk,
            color=fc,
            ms=6.5,
            capsize=1.8,
            lw=0.9,
            markeredgecolor="white",
            markeredgewidth=0.6,
            zorder=5,
        )
        if r.model in off_b:
            dx, dy, ha = off_b[r.model]
            lbl = {
                "gpn-msa-sapiens": "GPN-MSA (+0.77)",
                "evo2-7b-base": "Evo2-7B (+1.42)",
                "nucleotide-transformer-v2-500m-multi-species": "NT-v2 500M (+0.16)",
                "nucleotide-transformer-2.5b-multi-species": "NT-v1 2.5B (+0.07)",
                "nucleotide-transformer-v2-50m-multi-species": "NT-v2 50M–250M",
                "nucleotide-transformer-500m-1000g": "NT-v1 human",
                "hyenadna-large-1m-seqlen-hf": "HyenaDNA (5)",
            }.get(r.model, short_model(r.model))
            ax2.annotate(
                lbl,
                (r.dL_coding_unm, r.auroc_clinvar),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.3,
                fontweight="bold",
                color=tc,
                ha=ha,
                va="center",
                arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.6, shrinkA=1, shrinkB=4) if abs(dx) > 13 or abs(dy) > 12 else None,
                zorder=6,
            )

    # Note why GPN-MSA has higher AUROC despite smaller dL_cod than Evo2-7B
    gpn_r = d[d["model"] == "gpn-msa-sapiens"].iloc[0]
    ax2.annotate(
        "Lower $L_{\\mathrm{neutral}}$ (0.99)\nfrom vertebrate MSA homology",
        xy=(gpn_r["dL_coding_unm"] + 0.02, gpn_r["auroc_clinvar"] - 0.018),
        xytext=(0.98, 0.74),
        fontsize=6.9,
        fontstyle="italic",
        color="#664433",
        ha="center",
        va="top",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF9F4", edgecolor="#E6C8B3", alpha=0.92),
        arrowprops=dict(arrowstyle="->", color="#C27D52", lw=0.8),
        zorder=6,
    )

    ax2.set_xlim(-0.36, 1.56)
    ax2.set_ylim(0.44, 0.96)
    ax2.set_xlabel("Neutral-baseline coding gain $\\Delta L_{\\mathrm{cod}} = L_{\\mathrm{neutral}} - L_{\\mathrm{cod,unm}}$ (bits/nt)")
    ax2.set_ylabel("Held-out ClinVar missense AUROC")
    ax2.set_title("Continuum of functional selectivity [Post-hoc]", pad=8)
    ax2.text(
        0.96,
        0.05,
        f"Post-hoc selectivity (n = 14)\nSpearman $\\rho = {rho_dl:.3f}$ ($p {fmt_p_eq(p_rho)}$)\nPearson $r = {r_dl:.3f}$ ($R^2 = {r_dl**2:.3f}$)",
        transform=ax2.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#BBBBBB", alpha=0.94),
        zorder=7,
    )
    panel_label(ax2, "B")

    fig.legend(
        handles=family_legend_handles(),
        loc="lower center",
        ncol=5,
        bbox_to_anchor=(0.5, 0.045),
        frameon=False,
        fontsize=8.2,
    )
    fig.text(
        0.5,
        0.008,
        "Note: Panel B plots post-hoc functional selectivity (ΔL_cod vs. ClinVar AUROC) to illustrate the continuum of specialization; prespecified primary analyses are in Fig. F4.",
        ha="center",
        va="bottom",
        fontsize=7.2,
        color="#555555",
    )
    fig.suptitle(
        "The repeat trap and functional selectivity: repeat-driven predictability fails to yield variant-effect capability",
        fontsize=10.4,
        fontweight="bold",
        y=0.96,
    )
    save_fig(fig, out_dir, "F3_repeat_trap")


# --------------------------------------------------------------------------- F4: Beyond genome-wide perplexity (FLAGSHIP, formerly F3)
def plot_F4_beyond_genome_perplexity(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    f3 = tbls["table_F3_summary"]
    s4 = tbls["table_S4_sensitivity_loo"]
    d = f3[~f3["near_duplicate"]].copy().reset_index(drop=True)

    r_cv = s4[(s4["group"] == "all_14") & (s4["axis"] == "clinvar")].iloc[0]
    r_mn = s4[(s4["group"] == "all_14") & (s4["axis"] == "mendel")].iloc[0]

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    fig.subplots_adjust(wspace=0.25, hspace=0.34, top=0.90, bottom=0.11)

    def _scatter_panel(
        ax: plt.Axes,
        xcol: str,
        xlo: str,
        xhi: str,
        ycol: str,
        ylo: str,
        yhi: str,
        xlabel: str,
        ylabel: str,
        title: str,
        stat_lines: list[str],
        label_offsets: dict[str, tuple[float, float, str, str]],
        ylim: tuple[float, float],
        xlim: tuple[float, float] = (2.15, 0.0),
        stat_pos: tuple[float, float, str, str] = (0.04, 0.96, "left", "top"),
        chance_band: bool = False,
    ) -> None:
        style_grid(ax)
        if chance_band:
            ax.axhspan(0.45, 0.55, color="#F3F3F3", zorder=0)
        ax.axhline(0.5, color="#555555", lw=0.8, ls=":", zorder=1)
        ax.axvline(2.0, color="#555555", lw=0.8, ls=":", zorder=1)

        xv = d[xcol].to_numpy(float)
        yv = d[ycol].to_numpy(float)
        xg = np.linspace(max(0.05, np.nanmin(xv) - 0.08), min(2.10, np.nanmax(xv) + 0.08), 120)
        yh, ylo_b, yhi_b, _, _ = ols_band(xv, yv, xg)
        ax.fill_between(xg, ylo_b, yhi_b, color="#336699", alpha=0.12, zorder=2)
        ax.plot(xg, yh, color="#224466", lw=1.4, ls="--", zorder=3)

        for r in d.itertuples():
            fc = FAM_COLOR[r.family]
            tc = FAM_TEXT_COLOR[r.family]
            mk = FAM_MARKER[r.family]
            x_pt = getattr(r, xcol)
            y_pt = getattr(r, ycol)
            ax.errorbar(
                x_pt,
                y_pt,
                xerr=[[max(0.0, x_pt - getattr(r, xlo))], [max(0.0, getattr(r, xhi) - x_pt)]],
                yerr=[[max(0.0, y_pt - getattr(r, ylo))], [max(0.0, getattr(r, yhi) - y_pt)]],
                fmt=mk,
                color=fc,
                ecolor=fc,
                elinewidth=0.9,
                capsize=1.8,
                ms=6.5,
                markeredgecolor="white",
                markeredgewidth=0.6,
                zorder=5,
            )
            if r.model in label_offsets:
                dx, dy, ha, lbl = label_offsets[r.model]
                ax.annotate(
                    lbl,
                    (x_pt, y_pt),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    fontsize=7.6,
                    fontweight="bold",
                    color=tc,
                    ha=ha,
                    va="center",
                    arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.6, shrinkA=1, shrinkB=4) if abs(dx) > 14 or abs(dy) > 14 else None,
                    zorder=6,
                )

        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title, pad=8)
        sx, sy, sha, sva = stat_pos
        ax.text(
            sx,
            sy,
            "\n".join(stat_lines),
            transform=ax.transAxes,
            ha=sha,
            va=sva,
            fontsize=7.9,
            bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#BBBBBB", alpha=0.94),
            zorder=7,
        )

    # Panel A: Genome-wide loss vs ClinVar AUROC
    _scatter_panel(
        axes[0, 0],
        "L_genome",
        "L_genome_lo",
        "L_genome_hi",
        "auroc_clinvar",
        "auroc_clinvar_lo",
        "auroc_clinvar_hi",
        "Genome-wide random loss $L_{\\mathrm{gw}}$ (bits/nt; lower = better →)",
        "Held-out ClinVar missense AUROC",
        "Genome-wide loss vs. ClinVar capability",
        [
            f"$R^2_{{\\mathrm{{gw}}}} = {r_cv['R2_gw']:.3f}$ [{r_cv['R2_gw_lo']:.2f}, {r_cv['R2_gw_hi']:.2f}]",
            f"$r = {-r_cv['r_gw']:.3f}$, $\\rho = {-r_cv['rho_gw']:.3f}$",
            "All 14 models (5 families)",
        ],
        {
            "gpn-msa-sapiens": (-10, 0, "right", "GPN-MSA"),
            "evo2-7b-base": (10, -2, "left", "Evo2-7B"),
            "nucleotide-transformer-v2-500m-multi-species": (-10, 4, "right", "NT-v2 500M"),
            "nucleotide-transformer-2.5b-multi-species": (16, 10, "left", "NT-v1 2.5B"),
            "hyenadna-large-1m-seqlen-hf": (14, -14, "left", "HyenaDNA (4)"),
            "hyenadna-tiny-1k-seqlen-hf": (0, 14, "center", "HyenaDNA tiny"),
        },
        ylim=(0.44, 0.96),
        xlim=(1.82, 0.95),
    )
    panel_label(axes[0, 0], "A")

    # Panel B: Coding unmasked loss vs ClinVar AUROC
    _scatter_panel(
        axes[0, 1],
        "L_coding_unmasked",
        "L_coding_unmasked_lo",
        "L_coding_unmasked_hi",
        "auroc_clinvar",
        "auroc_clinvar_lo",
        "auroc_clinvar_hi",
        "Coding (CDS 1–2, unmasked) loss $L_{\\mathrm{cod}}$ (bits/nt; lower →)",
        "Held-out ClinVar missense AUROC",
        "Functional coding loss vs. ClinVar capability",
        [
            f"$R^2_{{\\mathrm{{cod}}}} = {r_cv['R2_fn']:.3f}$ [{r_cv['R2_fn_lo']:.2f}, {r_cv['R2_fn_hi']:.2f}]",
            f"$r = {-r_cv['r_fn']:.3f}$, $\\rho = {-r_cv['rho_fn']:.3f}$",
            f"$\\Delta R^2 = +{r_cv['R2_diff']:.3f}$ [{r_cv['R2_diff_lo']:.2f}, {r_cv['R2_diff_hi']:.2f}]",
        ],
        {
            "gpn-msa-sapiens": (-10, -10, "right", "GPN-MSA"),
            "evo2-7b-base": (-10, 6, "right", "Evo2-7B"),
            "nucleotide-transformer-v2-500m-multi-species": (10, 6, "left", "NT-v2 500M"),
            "nucleotide-transformer-2.5b-multi-species": (18, 12, "left", "NT-v1 2.5B"),
            "hyenadna-large-1m-seqlen-hf": (12, -16, "left", "HyenaDNA (5)"),
        },
        ylim=(0.44, 0.96),
        xlim=(2.15, 0.0),
    )
    panel_label(axes[0, 1], "B")

    # Panel C: Regulatory unmasked loss vs Mendelian AUROC (de-cluttered chance bracket)
    _scatter_panel(
        axes[1, 0],
        "L_regulatory_unmasked",
        "L_regulatory_unmasked_lo",
        "L_regulatory_unmasked_hi",
        "auroc_mendel",
        "auroc_mendel_lo",
        "auroc_mendel_hi",
        "Regulatory (unmasked) loss $L_{\\mathrm{reg}}$ (bits/nt; lower →)",
        "Held-out TraitGym Mendelian AUROC",
        "Functional regulatory loss vs. Mendelian capability",
        [
            f"$R^2_{{\\mathrm{{reg}}}} = {r_mn['R2_fn']:.3f}$ [{r_mn['R2_fn_lo']:.2f}, {r_mn['R2_fn_hi']:.2f}]",
            f"$R^2_{{\\mathrm{{gw}}}} = {r_mn['R2_gw']:.3f}$, $\\Delta R^2 = +{r_mn['R2_diff']:.3f}$",
            "Note: 12 NT/HyenaDNA models sit near chance",
        ],
        {
            "gpn-msa-sapiens": (-10, -2, "right", "GPN-MSA"),
            "evo2-7b-base": (10, 8, "left", "Evo2-7B"),
        },
        ylim=(0.40, 0.95),
        xlim=(2.15, 0.55),
        chance_band=True,
    )
    # Clean single bracket callout for the 12 NT & HyenaDNA models clustered near chance
    nt_hye = d[d["family"].isin(["NT-v2", "NT-v1", "HyenaDNA"])]
    mn_lo_12 = float(nt_hye["auroc_mendel"].min())
    mn_hi_12 = float(nt_hye["auroc_mendel"].max())
    x_cl_hi = float(nt_hye["L_regulatory_unmasked"].max()) + 0.03
    x_cl_lo = float(nt_hye["L_regulatory_unmasked"].min()) - 0.03
    y_br = 0.578
    axes[1, 0].plot([x_cl_hi, x_cl_hi, x_cl_lo, x_cl_lo], [y_br - 0.015, y_br, y_br, y_br - 0.015], color="#555555", lw=0.9, zorder=6)
    axes[1, 0].annotate(
        f"12 NT & HyenaDNA models\n({mn_lo_12:.2f}–{mn_hi_12:.2f})",
        xy=(0.5 * (x_cl_hi + x_cl_lo), y_br),
        xytext=(1.78, 0.655),
        fontsize=7.3,
        fontweight="bold",
        color="#444444",
        ha="center",
        va="bottom",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
        arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8),
        zorder=7,
    )
    axes[1, 0].text(0.58, 0.456, "chance zone (0.45–0.55)", fontsize=7.2, color="#666666", ha="right", va="bottom")
    panel_label(axes[1, 0], "C")

    # Panel D: Comparative R² bar chart with 95% bootstrap CIs (now including ClinVar 5 families)
    ax = axes[1, 1]
    style_grid(ax, axis="y")
    specs = [
        ("clinvar", "all_14", "ClinVar\nAll 14"),
        ("clinvar", "excl_GPN_MSA", "ClinVar\nexcl. GPN\n(n=13)"),
        ("clinvar", "excl_GPN_MSA_and_Evo2", "ClinVar\nexcl. GPN & Evo2\n(n=12)"),
        ("clinvar", "5_family_units", "ClinVar\n5 families"),
        ("mendel", "all_14", "Mendelian*\nAll 14"),
    ]
    rows_d = [s4[(s4["axis"] == ax_nm) & (s4["group"] == grp)].iloc[0] for ax_nm, grp, _ in specs]
    x = np.arange(len(specs))
    w = 0.35
    gw_vals = [r["R2_gw"] for r in rows_d]
    gw_err = [[max(0.0, r["R2_gw"] - r["R2_gw_lo"]) for r in rows_d], [max(0.0, r["R2_gw_hi"] - r["R2_gw"]) for r in rows_d]]
    fn_vals = [r["R2_fn"] for r in rows_d]
    fn_err = [[max(0.0, r["R2_fn"] - r["R2_fn_lo"]) for r in rows_d], [max(0.0, r["R2_fn_hi"] - r["R2_fn"]) for r in rows_d]]

    ax.bar(
        x - w / 2,
        gw_vals,
        width=w,
        yerr=gw_err,
        capsize=2.8,
        color="#A6A6A6",
        edgecolor="#555555",
        lw=0.8,
        error_kw=dict(ecolor="#444444", lw=1.0),
        label="Genome-wide loss $L_{\\mathrm{gw}}$",
    )
    ax.bar(
        x + w / 2,
        fn_vals,
        width=w,
        yerr=fn_err,
        capsize=2.8,
        color="#0072B2",
        edgecolor="#004C77",
        lw=0.8,
        error_kw=dict(ecolor="#003655", lw=1.0),
        label="Functional-site loss $L_{\\mathrm{func}}$",
    )
    for i, r in enumerate(rows_d):
        top_y = max(r["R2_fn_hi"], r["R2_gw_hi"]) + 0.03
        ax.text(
            i,
            min(1.06, top_y),
            f"$\\Delta R^2={r['R2_diff']:+.2f}$",
            ha="center",
            va="bottom",
            fontsize=7.2,
            fontweight="bold",
            color="#004C77",
        )
    ax.set_xticks(x)
    ax.set_xticklabels([s[2] for s in specs], fontsize=7.4)
    ax.set_ylim(0.0, 1.24)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_ylabel("Variance explained ($R^2$, 95% bootstrap CI)")
    ax.set_title("Functional vs. genome-wide $R^2$ across sensitivity checks", pad=8)
    ax.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.5)
    panel_label(ax, "D")

    fig.legend(
        handles=family_legend_handles(include_evo2_note=True),
        loc="lower center",
        ncol=5,
        bbox_to_anchor=(0.5, 0.030),
        frameon=False,
        fontsize=8.1,
    )
    fig.text(
        0.5,
        0.004,
        "Bootstrap 95% CIs reflect site/variant resampling conditional on evaluated checkpoints. *Mendelian R² depends on GPN-MSA & Evo2 (12 NT/HyenaDNA models near chance; Fig. S4).",
        ha="center",
        va="bottom",
        fontsize=7.2,
        color="#555555",
    )
    fig.suptitle(
        "Functional-site predictive loss outperforms genome-wide perplexity in predicting held-out variant capability",
        fontsize=11.0,
        fontweight="bold",
        y=0.96,
    )
    save_fig(fig, out_dir, "F4_beyond_genome_perplexity")


# --------------------------------------------------------------------------- F5: Scaling beyond parameter count
def plot_F5_scaling_beyond_params(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    f5 = tbls["table_F5_scaling"]
    f3 = tbls["table_F3_summary"]
    s5 = tbls["table_S5_correlations"]

    d_ind = f3[~f3["near_duplicate"]].copy()
    nt2 = d_ind[d_ind["family"] == "NT-v2"].sort_values("n_params").reset_index(drop=True)
    s5_nt2 = s5[(s5["group"] == "within_NT_v2") & (s5["L_summary"] == "coding_unmasked") & (s5["axis"] == "clinvar")].iloc[0]

    fig = plt.figure(figsize=(14.4, 4.9))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.12, 1.25], height_ratios=[1.0, 1.0], wspace=0.33, hspace=0.22, top=0.82, bottom=0.16, left=0.06, right=0.98)

    # Panel A (2 stacked sub-axes): Within-family NT-v2 scaling (50M -> 500M)
    ax_a1 = fig.add_subplot(gs[0, 0])
    ax_a2 = fig.add_subplot(gs[1, 0], sharex=ax_a1)
    style_grid(ax_a1)
    style_grid(ax_a2)

    p_m = nt2["n_params"].to_numpy(float) / 1e6
    ax_a1.errorbar(
        p_m,
        nt2["L_coding_unmasked"],
        yerr=[nt2["L_coding_unmasked"] - nt2["L_coding_unmasked_lo"], nt2["L_coding_unmasked_hi"] - nt2["L_coding_unmasked"]],
        fmt="o-",
        color=FAM_COLOR["NT-v2"],
        capsize=2.5,
        lw=1.7,
        ms=6.0,
        markeredgecolor="white",
        markeredgewidth=0.5,
    )
    ax_a1.set_xscale("log")
    ax_a1.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_a1.set_ylabel("$L_{\\mathrm{coding}}$\n(bits/nt)")
    ax_a1.set_ylim(1.52, 2.13)
    ax_a1.set_title("Within-family NT-v2 scaling", pad=8)
    plt.setp(ax_a1.get_xticklabels(), visible=False)
    for r in nt2.itertuples():
        lbl = short_model(r.model).replace("NT-v2 ", "")
        dx_a1 = 6 if lbl == "50M" else (-4 if lbl == "500M" else 0)
        ax_a1.annotate(lbl, (r.n_params / 1e6, r.L_coding_unmasked), xytext=(dx_a1, 9), textcoords="offset points", ha="center", fontsize=7.2, color=FAM_COLOR["NT-v2"], fontweight="bold")
    panel_label(ax_a1, "A", x=-0.22, y=1.12)

    ax_a2.errorbar(
        p_m,
        nt2["auroc_clinvar"],
        yerr=[nt2["auroc_clinvar"] - nt2["auroc_clinvar_lo"], nt2["auroc_clinvar_hi"] - nt2["auroc_clinvar"]],
        fmt="o-",
        color=FAM_COLOR["NT-v2"],
        capsize=2.5,
        lw=1.7,
        ms=6.0,
        markeredgecolor="white",
        markeredgewidth=0.5,
    )
    ax_a2.axhline(0.5, color="#555555", ls=":", lw=0.8)
    ax_a2.set_xscale("log")
    ax_a2.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_a2.set_xticks([50, 100, 250, 500])
    ax_a2.set_xticklabels(["50M", "100M", "250M", "500M"])
    ax_a2.set_xlim(38, 700)
    ax_a2.set_ylim(0.47, 0.74)
    ax_a2.set_xlabel("Parameters (NT-v2 multi-species)")
    ax_a2.set_ylabel("ClinVar\nAUROC")
    ax_a2.text(
        0.04,
        0.94,
        f"$L_{{\\mathrm{{cod}}}}$ vs. AUROC:\n$R^2 = {s5_nt2['R2_fn']:.3f}$, $\\rho = {-s5_nt2['rho_fn']:.2f}$",
        transform=ax_a2.transAxes,
        ha="left",
        va="top",
        fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
    )

    # Panel B: Parameter vs Data & Architecture direct comparison (horizontal bar/dot paired)
    ax_b = fig.add_subplot(gs[:, 1])
    style_grid(ax_b, axis="x")
    comp_models = [
        ("nucleotide-transformer-500m-human-ref", "NT-v1 500M\n(human hg38)"),
        ("nucleotide-transformer-500m-1000g", "NT-v1 500M\n(1000G human)"),
        ("nucleotide-transformer-2.5b-multi-species", "NT-v1 2.5B\n(850 genomes)"),
        ("nucleotide-transformer-v2-500m-multi-species", "NT-v2 500M\n(850 genomes)"),
        ("evo2-7b-base", "Evo2-7B-base\n(OpenGenome2)"),
        ("gpn-msa-sapiens", "GPN-MSA 86M\n(100-vert MSA)"),
    ]
    sub_b = d_ind.set_index("model").loc[[c[0] for c in comp_models]].reset_index()
    y_b = np.arange(len(comp_models))
    ax_b.axvline(0.5, color="#555555", ls=":", lw=0.8)
    for idx, r in enumerate(sub_b.itertuples()):
        fc = FAM_COLOR[r.family]
        ax_b.barh(
            idx,
            r.auroc_clinvar - 0.5,
            left=0.5,
            height=0.54,
            color=fc,
            alpha=0.82,
            edgecolor="white",
            lw=0.6,
            zorder=3,
        )
        ax_b.errorbar(
            r.auroc_clinvar,
            idx,
            xerr=[[max(0.0, r.auroc_clinvar - r.auroc_clinvar_lo)], [max(0.0, r.auroc_clinvar_hi - r.auroc_clinvar)]],
            fmt="none",
            ecolor="#222222",
            capsize=2.2,
            lw=1.0,
            zorder=4,
        )
        ax_b.text(
            r.auroc_clinvar_hi + 0.012,
            idx,
            f"{r.auroc_clinvar:.3f} ($L$={r.L_coding_unmasked:.2f})",
            va="center",
            ha="left",
            fontsize=7.0,
            color="#222222",
        )
    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([c[1] for c in comp_models], fontsize=7.6)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0.48, 1.12)
    ax_b.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9])
    ax_b.set_xlabel("Held-out ClinVar AUROC (with $L_{\\mathrm{coding}}$ annotated)")
    ax_b.set_title("Data diversity & architecture vs. size", pad=8)
    ax_b.text(
        0.98,
        0.96,
        "NT-v2 500M beats NT-v1 2.5B\nwith 5× fewer parameters",
        transform=ax_b.transAxes,
        ha="right",
        va="top",
        fontsize=7.2,
        fontweight="bold",
        color="#004C77",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#EEF6FC", edgecolor="#99C2E0", alpha=0.95),
    )
    panel_label(ax_b, "B", x=-0.22, y=1.06)

    # Panel C: Parameter count vs ClinVar AUROC colored by training regime
    ax_c = fig.add_subplot(gs[:, 2])
    style_grid(ax_c)
    ax_c.axhline(0.5, color="#555555", ls=":", lw=0.8)

    def _regime(row) -> str:
        if row.family == "GPN-MSA":
            return "100-vertebrate MSA"
        if row.family == "Evo2":
            return "All domains (OpenGenome2)"
        if row.family == "HyenaDNA":
            return "Human-only (single genome)"
        if "Multi-species" in str(row.corpus):
            return "Multi-species (850 genomes)"
        return "Human-only (hg38 / 1000G)"

    for r in d_ind.itertuples():
        reg = _regime(r)
        rc = REGIME_COLOR[reg]
        mk = FAM_MARKER[r.family]
        ax_c.errorbar(
            r.n_params,
            r.auroc_clinvar,
            yerr=[[max(0.0, r.auroc_clinvar - r.auroc_clinvar_lo)], [max(0.0, r.auroc_clinvar_hi - r.auroc_clinvar)]],
            fmt=mk,
            color=rc,
            ms=6.8,
            capsize=1.8,
            lw=0.9,
            markeredgecolor="white",
            markeredgewidth=0.6,
            zorder=5,
        )

    # Also plot released Evo2-7B and Evo2-40B from table_F5_scaling as hollow triangles
    evo_rel = f5[f5["auroc_clinvar_rel"].notna() & (f5["family"] == "Evo2") & (~f5["near_duplicate"])]
    for r in evo_rel.itertuples():
        ax_c.errorbar(
            r.n_params,
            r.auroc_clinvar_rel,
            yerr=[[max(0.0, r.auroc_clinvar_rel - r.auroc_clinvar_rel_lo)], [max(0.0, r.auroc_clinvar_rel_hi - r.auroc_clinvar_rel)]],
            fmt="^",
            color=REGIME_COLOR["All domains (OpenGenome2)"],
            mfc="white",
            ms=6.8,
            capsize=1.8,
            lw=0.9,
            zorder=4,
        )
    # Connect Evo2-7B own -> released and 40B released
    e7 = d_ind[d_ind["model"] == "evo2-7b-base"].iloc[0]
    e40 = evo_rel[evo_rel["model"].str.contains("40b")]
    if len(e40):
        e40r = e40.iloc[0]
        ax_c.plot([e7["n_params"], e40r["n_params"]], [e7["auroc_clinvar_released"], e40r["auroc_clinvar_rel"]], ls=":", lw=1.0, color=REGIME_COLOR["All domains (OpenGenome2)"])
        ax_c.annotate("Evo2-40B\n(released)", (e40r["n_params"], e40r["auroc_clinvar_rel"]), xytext=(-2, 13), textcoords="offset points", ha="center", fontsize=7.1, color=REGIME_COLOR["All domains (OpenGenome2)"])

    ann_c = {
        "gpn-msa-sapiens": (8, -2, "left", "GPN-MSA (86M)"),
        "evo2-7b-base": (-16, -12, "right", "Evo2-7B (own)"),
        "nucleotide-transformer-v2-500m-multi-species": (-8, 8, "right", "NT-v2 500M"),
        "nucleotide-transformer-2.5b-multi-species": (0, 14, "center", "NT-v1 2.5B"),
        "hyenadna-large-1m-seqlen-hf": (0, 13, "center", "HyenaDNA"),
    }
    for r in d_ind.itertuples():
        if r.model in ann_c:
            dx, dy, ha, lbl = ann_c[r.model]
            ax_c.annotate(
                lbl,
                (r.n_params, r.auroc_clinvar),
                xytext=(dx, dy),
                textcoords="offset points",
                ha=ha,
                va="center",
                fontsize=7.2,
                fontweight="bold",
                color=FAM_TEXT_COLOR[r.family],
                arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.6, shrinkA=1, shrinkB=4) if r.model == "evo2-7b-base" else None,
            )

    ax_c.set_xscale("log")
    ax_c.set_xlim(2.5e5, 9e10)
    ax_c.set_ylim(0.45, 0.98)
    ax_c.set_xlabel("Parameter count (log scale)")
    ax_c.set_ylabel("Held-out ClinVar AUROC")
    ax_c.set_title("Parameter count alone does not determine capability", pad=8)
    ax_c.text(
        0.03,
        0.96,
        "Evo2-1B excluded: failed FP8\nvalidation gate (Mendelian AUROC\n0.488 vs. released 0.598)",
        transform=ax_c.transAxes,
        ha="left",
        va="top",
        fontsize=6.7,
        color="#666666",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FAF5F8", edgecolor="#DDBBD0", alpha=0.92),
    )
    panel_label(ax_c, "C", x=-0.16, y=1.06)

    leg_handles = [
        mlines.Line2D([], [], color=col, marker="o", linestyle="None", ms=6.0, label=lbl)
        for lbl, col in REGIME_COLOR.items()
    ] + [
        mlines.Line2D([], [], color=REGIME_COLOR["All domains (OpenGenome2)"], marker="^", mfc="white", linestyle="None", ms=6.0, label="Evo2 released (whole-window)")
    ]
    fig.legend(handles=leg_handles, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.005), frameon=False, fontsize=7.7)
    fig.suptitle(
        "Scaling beyond parameter count: evolutionary corpus diversity and architecture match or outweigh model size",
        fontsize=10.5,
        fontweight="bold",
        y=0.95,
    )
    save_fig(fig, out_dir, "F5_scaling_beyond_params")


# --------------------------------------------------------------------------- F6: Biological interpretation [Exploratory]
def plot_F6_biological_interpretation(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    ph = tbls["table_F6_evo2_phylop"]
    bn = tbls["table_F6_evo2_binned"]

    cls_order = [
        "cds1",
        "cds2",
        "cds3",
        "utr5",
        "splice_donor",
        "promoter",
        "utr3",
        "splice_acceptor",
        "enhancer_dELS",
        "conserved_noncoding",
    ]
    evo = ph[ph["model"] == "evo2-7b-base"].set_index("cls").reindex(cls_order)
    nt2 = ph[ph["model"] == "nucleotide-transformer-v2-500m-multi-species"].set_index("cls").reindex(cls_order)
    hye = ph[ph["model"] == "hyenadna-large-1m-seqlen-hf"].set_index("cls").reindex(cls_order)
    gpn = ph[ph["model"] == "gpn-msa-sapiens"].set_index("cls").reindex(cls_order)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.8), gridspec_kw={"width_ratios": [1.12, 1.15], "wspace": 0.28})
    fig.subplots_adjust(top=0.84, bottom=0.28)

    # Panel A: Within-class Spearman rho(-s_ref, phyloP100way)
    style_grid(ax1, axis="x")
    y = np.arange(len(cls_order))
    ax1.axvline(0.0, color="#444444", lw=0.9, ls="--", zorder=1)

    # Context models with clean vertical separation (avoids Enhancer dELS collision between Evo2 & HyenaDNA)
    ax1.scatter(hye["rho_neg_sref_phylop"], y + 0.27, marker="D", s=26, color=FAM_COLOR["HyenaDNA"], alpha=0.72, label="HyenaDNA large-1m", zorder=3)
    ax1.scatter(nt2["rho_neg_sref_phylop"], y - 0.27, marker="o", s=28, color=FAM_COLOR["NT-v2"], alpha=0.78, label="NT-v2 500M", zorder=3)
    ax1.scatter(gpn["rho_neg_sref_phylop"], y, marker="P", s=34, facecolors="white", edgecolors=FAM_COLOR["GPN-MSA"], linewidths=1.1, label="GPN-MSA (MSA; circular)", zorder=3)

    # Primary: Evo2-7B-base with 95% bootstrap CIs
    ax1.errorbar(
        evo["rho_neg_sref_phylop"],
        y,
        xerr=[
            np.maximum(0.0, evo["rho_neg_sref_phylop"] - evo["rho_neg_sref_lo"]),
            np.maximum(0.0, evo["rho_neg_sref_hi"] - evo["rho_neg_sref_phylop"]),
        ],
        fmt="^",
        color=FAM_COLOR["Evo2"],
        ms=7.2,
        capsize=2.5,
        lw=1.5,
        markeredgecolor="white",
        markeredgewidth=0.6,
        label="Evo2-7B-base (95% CI)",
        zorder=5,
    )
    for i, c in enumerate(cls_order):
        rv = evo.loc[c, "rho_neg_sref_phylop"]
        rhi = evo.loc[c, "rho_neg_sref_hi"]
        ax1.text(rhi + 0.028, i, f"{rv:+.2f}", va="center", ha="left", fontsize=7.4, fontweight="bold", color="#8A3B6B")

    ax1.set_yticks(y)
    ax1.set_yticklabels([SITE_CLASS_FLAT[c] for c in cls_order], fontsize=8.1)
    ax1.invert_yaxis()
    ax1.set_xlim(-0.26, 0.98)
    ax1.set_xlabel("Within-class Spearman $\\rho$($-s_{\\mathrm{ref}}$, phyloP100way)")
    ax1.set_title("Within-class conservation correlation [Exploratory]", pad=8)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=7.5)
    panel_label(ax1, "A", x=-0.18, y=1.05)

    # Panel B: Evo2-7B-base decile profiles across phyloP100way deciles (all 5 computed regions)
    style_grid(ax2)
    reg_styles = [
        ("cds1+cds2", "CDS codon 1–2", "#0072B2", "o", "-"),
        ("cds3", "CDS codon 3", "#56B4E9", "s", "-"),
        ("promoter+utr5", "Promoter + 5' UTR", "#CC79A7", "^", "-"),
        ("enhancer_dELS", "Enhancer (dELS)", "#009E73", "v", "-."),
        ("conserved_noncoding", "Conserved noncoding*", "#777777", "D", "--"),
    ]
    for reg_key, lbl, col, mk, ls in reg_styles:
        sub = bn[(bn["model"] == "evo2-7b-base") & (bn["region"] == reg_key)].sort_values("decile")
        if len(sub) == 0:
            continue
        dec = sub["decile"].to_numpy()
        mu = sub["mean_sref"].to_numpy()
        se = sub["se_sref"].to_numpy()
        d1_med = float(sub.iloc[0]["phylop_median"])
        d10_med = float(sub.iloc[-1]["phylop_median"])
        lbl_full = f"{lbl} ({d1_med:+.1f}→{d10_med:+.1f})"
        ax2.fill_between(dec, mu - se, mu + se, color=col, alpha=0.13, zorder=2)
        ax2.plot(dec, mu, marker=mk, linestyle=ls, color=col, lw=1.7, ms=5.2, markeredgecolor="white", markeredgewidth=0.5, label=lbl_full, zorder=4)

    ax2.axhline(2.0, color="#555555", ls=":", lw=0.8)
    ax2.text(1.15, 2.02, "uniform (2.0 bits)", fontsize=7.0, color="#666666", va="bottom", ha="left")
    ax2.set_xticks(range(1, 11))
    ax2.set_xticklabels([f"D{i}" for i in range(1, 11)], fontsize=7.8)
    ax2.set_xlim(0.7, 10.3)
    ax2.set_ylim(0.0, 2.15)
    ax2.set_xlabel("Within-region phyloP100way decile (D1 = least conserved → D10 = most conserved)")
    ax2.set_ylabel("Evo2-7B mean predictive loss $s_{\\mathrm{ref}}$ (bits/nt ± 1 SE)")
    ax2.set_title("Evo2-7B loss across within-region conservation deciles [Exploratory]", pad=8)
    ax2.legend(
        loc="upper center",
        bbox_to_anchor=(0.48, -0.17),
        ncol=2,
        frameon=False,
        fontsize=7.1,
        title="Region (D1→D10 median phyloP100way)",
        title_fontsize=7.2,
    )
    panel_label(ax2, "B", x=-0.12, y=1.05)

    fig.suptitle(
        "[Exploratory] Biological interpretation: Evo2-7B predictive certainty tracks evolutionary conservation within functional classes",
        fontsize=10.3,
        fontweight="bold",
        y=0.96,
    )
    fig.text(
        0.08,
        0.012,
        "Explicitly post-hoc exploratory analysis (unmasked sites only). *Conserved noncoding sites are truncated at phyloP100way ≥ 3.0.",
        fontsize=7.3,
        color="#555555",
    )
    save_fig(fig, out_dir, "F6_biological_interpretation")


# --------------------------------------------------------------------------- S1: Context-length sensitivity
def plot_S1_context_sensitivity(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    s1 = tbls["table_S1_context_sensitivity"].copy()
    fam_rank = {"HyenaDNA": 0, "NT-v1": 1, "NT-v2": 2}
    s1["fr"] = s1["family"].map(fam_rank)
    s1 = s1.sort_values(["fr", "L_coding_long"], ascending=[True, False]).reset_index(drop=True)
    y = np.arange(len(s1))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2), sharey=True)
    fig.subplots_adjust(wspace=0.14, top=0.81, bottom=0.16, left=0.17, right=0.97)

    # Panel A: Coding L short vs long
    style_grid(ax1, axis="x")
    for i, r in enumerate(s1.itertuples()):
        fc = FAM_COLOR[r.family]
        ax1.plot([r.L_coding_short, r.L_coding_long], [i, i], color=fc, lw=1.6, alpha=0.8, zorder=2)
        ax1.scatter(r.L_coding_short, i, s=42, facecolors="white", edgecolors=fc, linewidths=1.3, zorder=4)
        ax1.scatter(r.L_coding_long, i, s=46, color=fc, edgecolors="white", linewidths=0.5, zorder=5)
        if abs(r.delta_L_coding) >= 0.04:
            x_txt = min(r.L_coding_short, r.L_coding_long) - 0.015
            ax1.text(x_txt, i, f"{r.delta_L_coding:+.2f}", va="center", ha="right", fontsize=7.2, fontweight="bold", color=fc)
    ax1.axvline(2.0, color="#555555", ls=":", lw=0.8)
    ax1.set_yticks(y)
    ax1.set_yticklabels([short_model(m) for m in s1["model"]], fontsize=8.0)
    for tl, fam in zip(ax1.get_yticklabels(), s1["family"]):
        tl.set_color(FAM_TEXT_COLOR[fam])
    ax1.invert_yaxis()
    ax1.set_xlim(1.50, 2.06)
    ax1.set_xlabel("Coding predictive loss $L_{\\mathrm{coding}}$ (bits/nt; lower = better)")
    ax1.set_title("Coding loss: short (~1 kb) vs. matched long (6–8 kb)", pad=8)
    panel_label(ax1, "A", x=-0.24, y=1.05)

    # Panel B: ClinVar AUROC short vs long
    style_grid(ax2, axis="x")
    ax2.axvline(0.5, color="#555555", ls=":", lw=0.8)
    for i, r in enumerate(s1.itertuples()):
        fc = FAM_COLOR[r.family]
        ax2.plot([r.clinvar_auroc_short, r.clinvar_auroc_long], [i, i], color=fc, lw=1.6, alpha=0.8, zorder=2)
        ax2.scatter(r.clinvar_auroc_short, i, s=42, facecolors="white", edgecolors=fc, linewidths=1.3, zorder=4)
        ax2.scatter(r.clinvar_auroc_long, i, s=46, color=fc, edgecolors="white", linewidths=0.5, zorder=5)
        if abs(r.delta_clinvar_auroc) >= 0.02:
            x_txt = max(r.clinvar_auroc_short, r.clinvar_auroc_long) + 0.008
            ax2.text(x_txt, i, f"{r.delta_clinvar_auroc:+.3f}", va="center", ha="left", fontsize=7.2, fontweight="bold", color=fc)
    ax2.set_xlim(0.47, 0.72)
    ax2.set_xlabel("Held-out ClinVar missense AUROC")
    ax2.set_title("ClinVar AUROC: short (1 kb) vs. matched long (6–8 kb)", pad=8)
    panel_label(ax2, "B", x=-0.05, y=1.05)

    h_short = mlines.Line2D([], [], color="#333333", marker="o", mfc="white", mew=1.3, linestyle="None", ms=6.2, label="Short context (NT: 1,002 bp; HyenaDNA: 1,024 bp)")
    h_long = mlines.Line2D([], [], color="#333333", marker="o", linestyle="None", ms=6.2, label="Matched long context (NT: 5,994 bp centered f=0; HyenaDNA: 8,192 bp)")
    fig.legend(handles=[h_short, h_long], loc="lower center", ncol=2, bbox_to_anchor=(0.55, 0.015), frameon=False, fontsize=8.0)
    fig.suptitle(
        "Supplementary Fig. S1 | Context-length and frame-centering sensitivity across Nucleotide Transformer and HyenaDNA",
        fontsize=10.3,
        fontweight="bold",
        y=0.95,
    )
    save_fig(fig, out_dir, "S1_context_sensitivity")


# --------------------------------------------------------------------------- S2: Strand aggregation & validation
def plot_S2_strand_and_validation(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    s2 = tbls["table_S2_validation_and_strands"]
    c2 = tbls["table_check2_strand_math"]

    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.9), gridspec_kw={"width_ratios": [1.05, 1.05, 0.95], "wspace": 0.44})
    fig.subplots_adjust(top=0.81, bottom=0.20, left=0.05, right=0.98)

    # Panel A: Evo2-7B-base strand aggregation on ClinVar & Mendelian held-out
    ax = axes[0]
    style_grid(ax, axis="y")
    sub_a = s2[(s2["section"] == "PartA_Evo2_strands_capability") & (s2["model"] == "evo2-7b-base")]
    methods = ["arith", "fwd", "rc", "geom", "released_7B"]
    mlabs = ["Arith.\n(prob.)", "Fwd\nonly", "RC\nonly", "Geom.\n(log-space)", "Released\n7B (8 kb)"]
    cv_a = sub_a[sub_a["benchmark"] == "clinvar_heldout"].set_index("method").reindex(methods)
    mn_a = sub_a[sub_a["benchmark"] == "mendel_heldout"].set_index("method").reindex(methods)

    x = np.arange(len(methods))
    w = 0.36
    ax.bar(
        x - w / 2,
        cv_a["value"],
        width=w,
        yerr=[cv_a["value"] - cv_a["lo"], cv_a["hi"] - cv_a["value"]],
        capsize=2.5,
        color=FAM_COLOR["Evo2"],
        edgecolor="#7A3B63",
        lw=0.7,
        label="ClinVar held-out",
    )
    ax.bar(
        x + w / 2,
        mn_a["value"],
        width=w,
        yerr=[mn_a["value"] - mn_a["lo"], mn_a["hi"] - mn_a["value"]],
        capsize=2.5,
        color="#E8C6DA",
        edgecolor=FAM_COLOR["Evo2"],
        lw=0.7,
        label="Mendelian held-out",
    )
    ax.axhline(0.5, color="#555555", ls=":", lw=0.8)
    d_ga = float(cv_a.loc["geom", "value"] - cv_a.loc["arith", "value"])
    ax.annotate(
        f"+{d_ga:.3f} vs arith.",
        xy=(3 - w / 2, cv_a.loc["geom", "hi"] + 0.005),
        xytext=(2.05, 0.905),
        fontsize=7.3,
        fontweight="bold",
        color="#7A3B63",
        ha="center",
        arrowprops=dict(arrowstyle="->", color="#7A3B63", lw=0.9),
    )
    max_llr_err = float(c2["max_llr_identity_err"].max())
    ax.set_xticks(x)
    ax.set_xticklabels(mlabs, fontsize=7.4)
    ax.set_ylim(0.45, 0.96)
    ax.set_ylabel("AUROC (95% bootstrap CI)")
    ax.set_title("Evo2-7B-base strand aggregation", pad=8)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.3)
    panel_label(ax, "A")

    # Panel B: NT-2.5B-MS & Evo2-7B validation against released predictions + Evo2-1B FP8 gate note
    ax = axes[1]
    style_grid(ax, axis="x")
    sub_b = s2[s2["section"] == "PartB_NT25B_validation"]
    items = [
        ("NT-2.5B ClinVar\n(own 6kb tok)", sub_b[(sub_b["benchmark"] == "clinvar_heldout") & (sub_b["method"] == "own_6kb_token_llr")].iloc[0], FAM_COLOR["NT-v1"]),
        ("NT-2.5B ClinVar\n(released)", sub_b[(sub_b["benchmark"] == "clinvar_heldout") & (sub_b["method"] == "released_NT_2.5B_MS")].iloc[0], "#888888"),
        ("NT-2.5B Mendel\n(own 6kb tok)", sub_b[(sub_b["benchmark"] == "mendel_heldout") & (sub_b["method"] == "own_6kb_token_llr")].iloc[0], FAM_COLOR["NT-v1"]),
        ("NT-2.5B Mendel\n(released)", sub_b[(sub_b["benchmark"] == "mendel_heldout") & (sub_b["method"] == "released_NT_2.5B_MS")].iloc[0], "#888888"),
        ("Evo2-7B ClinVar\n(own 1kb geom)", cv_a.loc["geom"], FAM_COLOR["Evo2"]),
        ("Evo2-7B ClinVar\n(released 8kb)", cv_a.loc["released_7B"], "#888888"),
    ]
    yb = np.arange(len(items))
    ax.axvline(0.5, color="#555555", ls=":", lw=0.8)
    for i, (lbl, row, col) in enumerate(items):
        ax.errorbar(
            row["value"],
            i,
            xerr=[[max(0.0, row["value"] - row["lo"])], [max(0.0, row["hi"] - row["value"])]],
            fmt="o",
            color=col,
            ms=6.0,
            capsize=2.2,
            lw=1.1,
            markeredgecolor="white",
            markeredgewidth=0.5,
        )
        sp_val = row["spearman_vs_released"]
        extra = f" ($\\rho$={sp_val:.2f})" if ("own" in lbl and np.isfinite(sp_val)) else ""
        ax.text(row["hi"] + 0.014, i, f"{row['value']:.3f}{extra}", va="center", ha="left", fontsize=7.0, color="#222222")
    ax.set_yticks(yb)
    ax.set_yticklabels([it[0] for it in items], fontsize=7.3)
    ax.invert_yaxis()
    ax.set_xlim(0.44, 1.08)
    ax.set_xlabel("Held-out AUROC (with Spearman $\\rho$ vs. released)")
    ax.set_title("Published DNA score validation", pad=8)
    ax.text(
        0.98,
        0.56,
        "FP8 gate exclusion:\nEvo2-1B-base failed\n(Mendelian AUROC 0.488\nvs. 0.598; Spearman ρ=0.35)",
        transform=ax.transAxes,
        ha="right",
        va="center",
        fontsize=6.7,
        color="#8B0000",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FDF2F2", edgecolor="#E6B8B8", alpha=0.95),
    )
    panel_label(ax, "B", x=-0.26, y=1.07)

    # Panel C: ESM-2 own masked-marginal vs ProteinGym released column
    ax = axes[2]
    style_grid(ax)
    sub_c = s2[s2["section"] == "PartC_ESM2_ProteinGym_validation"].copy()
    xv = sub_c["spearman_vs_released"].to_numpy(float)
    yv = sub_c["value"].to_numpy(float)
    ax.plot([0.18, 0.45], [0.18, 0.45], color="#666666", ls="--", lw=1.0, label="Identity ($y = x$)")
    ax.scatter(xv, yv, s=55, color=FAM_COLOR["ESM-2"], edgecolors="white", linewidths=0.7, zorder=4)
    off_c = {"8M": (9, -4, "left"), "35M": (9, -4, "left"), "150M": (10, -10, "left"), "650M": (-12, 12, "right"), "3B": (12, -14, "left")}
    for r in sub_c.itertuples():
        lbl = short_model(r.model)
        dx, dy, ha = off_c.get(lbl, (6, 6, "left"))
        ax.annotate(
            lbl,
            (r.spearman_vs_released, r.value),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.5,
            fontweight="bold",
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", color="#999999", lw=0.6) if lbl in ("650M", "3B") else None,
        )
    max_d = float(np.abs(sub_c["delta_vs_released"]).max())
    ax.text(
        0.05,
        0.93,
        f"Max $|\\Delta\\rho| = {max_d:.4f}$\n(176 UniProt clusters)",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
    )
    ax.set_xlim(0.18, 0.46)
    ax.set_ylim(0.18, 0.46)
    ax.set_xlabel("ProteinGym released Spearman $\\rho$")
    ax.set_ylabel("Own recomputed masked-marginal $\\rho$")
    ax.set_title("ESM-2 ProteinGym validation", pad=8)
    panel_label(ax, "C")

    fig.suptitle(
        "Supplementary Fig. S2 | Log-space strand aggregation and validation against published benchmark scores",
        fontsize=10.3,
        fontweight="bold",
        y=0.95,
    )
    fig.text(
        0.05,
        0.02,
        f"Log-space geometric strand averaging preserves exact LLR identity across all {len(c2)} autoregressive parquet files (max error = {max_llr_err:.1e} bits; Table check2).",
        fontsize=7.4,
        color="#555555",
    )
    save_fig(fig, out_dir, "S2_strand_and_validation")


# --------------------------------------------------------------------------- S3: Repeat-matched vs unmatched
def plot_S3_repeat_matched(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    f2 = tbls["table_F2_site_classes"]
    s3 = tbls["table_S3_repeat_matched"]

    # Panel A: Soft-masked fraction per site class (from first model, identical across models)
    m0 = f2["model"].iloc[0]
    cls_12 = [c for c in SITE_CLASS_ORDER if c != "genome_wide_random"]
    f2_m0 = f2[(f2["model"] == m0) & (f2["cls"].isin(cls_12))].set_index("cls").reindex(cls_12)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), gridspec_kw={"width_ratios": [1.0, 1.35], "wspace": 0.28})
    fig.subplots_adjust(top=0.82, bottom=0.15, left=0.14, right=0.97)

    style_grid(ax1, axis="x")
    y1 = np.arange(len(cls_12))
    fracs = f2_m0["frac_softmasked"].to_numpy(float) * 100.0
    cols_a = ["#D55E00" if f >= 20 else ("#E69F00" if f >= 5 else "#0072B2") for f in fracs]
    ax1.barh(y1, fracs, color=cols_a, height=0.65, edgecolor="white", lw=0.6)
    for i, fv in enumerate(fracs):
        ax1.text(fv + 1.5, i, f"{fv:.1f}%", va="center", ha="left", fontsize=7.5, fontweight="bold" if fv >= 20 else "normal")
    ax1.set_yticks(y1)
    ax1.set_yticklabels([SITE_CLASS_FLAT[c] for c in cls_12], fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 118)
    ax1.set_xlabel("Soft-masked repeat fraction (%)")
    ax1.set_title("Repeat content across pre-specified site classes", pad=8)
    panel_label(ax1, "A", x=-0.26, y=1.05)

    # Panel B: Repeat inflation (dL_all vs dL_unmasked) in enhancer_dELS vs coding across 14 models
    style_grid(ax2, axis="x")
    s3_ind = s3[~s3["near_duplicate"]].copy()
    enh = s3_ind[s3_ind["summary"] == "enhancer_dELS"].copy()
    cod = s3_ind[s3_ind["summary"] == "coding"].copy()
    fam_rank = {f: i for i, f in enumerate(FAM_ORDER)}
    enh["fr"] = enh["family"].map(fam_rank)
    enh = enh.sort_values(["fr", "dL_neutral_unmasked"], ascending=[True, True]).reset_index(drop=True)
    mods = enh["model"].tolist()
    cod = cod.set_index("model").reindex(mods).reset_index()

    y2 = np.arange(len(mods))
    ax2.axvline(0.0, color="#444444", ls="--", lw=0.9)
    for i, (re, rc) in enumerate(zip(enh.itertuples(), cod.itertuples())):
        fc = FAM_COLOR[re.family]
        # Enhancer arrow from all-sites -> unmasked (shows repeat inflation removal)
        ax2.plot([re.dL_neutral_all, re.dL_neutral_unmasked], [i - 0.14, i - 0.14], color=fc, lw=1.4, alpha=0.85, zorder=2)
        ax2.scatter(re.dL_neutral_all, i - 0.14, marker="s", s=34, facecolors="white", edgecolors=fc, linewidths=1.2, zorder=4)
        ax2.scatter(re.dL_neutral_unmasked, i - 0.14, marker="s", s=38, color=fc, edgecolors="white", linewidths=0.4, zorder=5)
        # Coding all vs unmasked (nearly identical)
        ax2.scatter(rc.dL_neutral_all, i + 0.18, marker="o", s=26, facecolors="white", edgecolors="#555555", linewidths=0.9, zorder=3)
        ax2.scatter(rc.dL_neutral_unmasked, i + 0.18, marker="o", s=30, color="#333333", edgecolors="white", linewidths=0.4, zorder=4)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([short_model(m) for m in mods], fontsize=7.8)
    for tl, fam in zip(ax2.get_yticklabels(), enh["family"]):
        tl.set_color(FAM_TEXT_COLOR[fam])
    ax2.invert_yaxis()
    ax2.set_xlabel("$\\Delta L_{\\mathrm{neutral}}$ (bits/nt): unmatched (open) → repeat-matched unmasked (filled)")
    ax2.set_title("Effect of repeat matching on functional gain ($\\Delta L$)", pad=8)

    max_inf = float(enh["repeat_inflation_bits"].max())
    ax2.text(
        0.98,
        0.96,
        f"Max enhancer repeat inflation:\n+{max_inf:.3f} bits (eliminated by unmasked matching)\nCoding inflation < {float(cod['repeat_inflation_bits'].abs().max()):.3f} bits",
        transform=ax2.transAxes,
        ha="right",
        va="top",
        fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#CCCCCC", alpha=0.94),
    )

    h1 = mlines.Line2D([], [], color="#0072B2", marker="s", mfc="white", mew=1.2, linestyle="None", ms=5.5, label="Enhancer dELS (all sites)")
    h2 = mlines.Line2D([], [], color="#0072B2", marker="s", linestyle="None", ms=5.5, label="Enhancer dELS (unmasked)")
    h3 = mlines.Line2D([], [], color="#333333", marker="o", linestyle="None", ms=5.2, label="Coding CDS 1–2 (unmasked ≈ all)")
    ax2.legend(handles=[h1, h2, h3], loc="center right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.2)
    panel_label(ax2, "B", x=-0.19, y=1.05)

    fig.suptitle(
        "Supplementary Fig. S3 | Repeat-matched (unmasked) audit eliminates repeat leakage in enhancers while preserving coding conclusions",
        fontsize=10.2,
        fontweight="bold",
        y=0.95,
    )
    save_fig(fig, out_dir, "S3_repeat_matched")


# --------------------------------------------------------------------------- S4: Leave-one-out & family sensitivity
def plot_S4_sensitivity_loo(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    s4 = tbls["table_S4_sensitivity_loo"]
    s5 = tbls["table_S5_correlations"]

    reg_labels = {
        "all_14": "All 14 checkpoints",
        "excl_GPN_MSA": "Excl. GPN-MSA (n=13)",
        "excl_Evo2": "Excl. Evo2 (n=13)",
        "excl_GPN_MSA_and_Evo2": "Excl. GPN-MSA & Evo2 (n=12)",
        "excl_HyenaDNA": "Excl. HyenaDNA (n=9)",
        "excl_NT_v1_human": "Excl. NT-v1 human (n=12)",
        "5_family_units": "5 family units (best/fam)",
        "4_family_units_excl_GPN_MSA": "4 families excl. GPN-MSA",
        "4_family_units_excl_Evo2": "4 families excl. Evo2",
        "Evo2_with_released_capability": "All 14 (Evo2 rel. cap.)",
        "5_family_units_Evo2_released": "5 families (Evo2 rel. cap.)",
        "within_NT_v2": "Within NT-v2 (n=4)",
        "within_NT_multispecies": "Within NT multi-sp. (n=5)",
    }

    order_s4 = [
        "all_14",
        "excl_GPN_MSA",
        "excl_Evo2",
        "excl_GPN_MSA_and_Evo2",
        "excl_HyenaDNA",
        "excl_NT_v1_human",
        "5_family_units",
        "4_family_units_excl_GPN_MSA",
        "4_family_units_excl_Evo2",
        "Evo2_with_released_capability",
        "5_family_units_Evo2_released",
    ]

    def _build_panel_df(axis: str, l_sum: str) -> pd.DataFrame:
        p1 = s4[s4["axis"] == axis].set_index("group").reindex(order_s4).reset_index()
        p2 = s5[(s5["axis"] == axis) & (s5["L_summary"] == l_sum) & (s5["group"].isin(["within_NT_v2", "within_NT_multispecies"]))].copy()
        return pd.concat([p1, p2], ignore_index=True)

    df_cv = _build_panel_df("clinvar", "coding_unmasked")
    df_mn = _build_panel_df("mendel", "regulatory_unmasked")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.6, 6.8), sharey=True)
    fig.subplots_adjust(wspace=0.46, top=0.84, bottom=0.16, left=0.17, right=0.88)

    for ax, dfp, ttl, let in [
        (ax1, df_cv, "ClinVar missense ($L_{\\mathrm{coding,unm}}$ vs. $L_{\\mathrm{gw}}$)", "A"),
        (ax2, df_mn, "TraitGym Mendelian ($L_{\\mathrm{reg,unm}}$ vs. $L_{\\mathrm{gw}}$)", "B"),
    ]:
        style_grid(ax, axis="x")
        y = np.arange(len(dfp))
        ax.axhline(5.5, color="#CCCCCC", ls="--", lw=0.8)
        ax.axhline(10.5, color="#CCCCCC", ls="--", lw=0.8)

        for i, r in enumerate(dfp.itertuples()):
            # Genome-wide R²
            ax.errorbar(
                r.R2_gw,
                i + 0.17,
                xerr=[[max(0.0, r.R2_gw - r.R2_gw_lo)], [max(0.0, r.R2_gw_hi - r.R2_gw)]],
                fmt="s",
                color="#888888",
                mfc="white",
                ms=5.2,
                capsize=2.0,
                lw=1.0,
                zorder=3,
            )
            # Functional R²
            ax.errorbar(
                r.R2_fn,
                i - 0.17,
                xerr=[[max(0.0, r.R2_fn - r.R2_fn_lo)], [max(0.0, r.R2_fn_hi - r.R2_fn)]],
                fmt="o",
                color="#0072B2",
                ms=6.0,
                capsize=2.2,
                lw=1.3,
                markeredgecolor="white",
                markeredgewidth=0.5,
                zorder=4,
            )
            # Right-hand delta annotation
            sig_col = "#005282" if r.R2_diff_lo > 0 else ("#B03030" if r.R2_diff < 0 else "#555555")
            ax.text(
                1.03,
                i,
                f"{r.R2_diff:+.2f} [{r.R2_diff_lo:+.2f}, {r.R2_diff_hi:+.2f}]",
                va="center",
                ha="left",
                fontsize=7.0,
                color=sig_col,
                fontweight="bold" if r.R2_diff_lo > 0 else "normal",
            )

        ax.set_yticks(y)
        ax.set_yticklabels([reg_labels.get(g, g) for g in dfp["group"]], fontsize=8.0)
        ax.set_xlim(-0.02, 1.02)
        ax.set_xlabel("$R^2$ (95% bootstrap CI); right margin: $\\Delta R^2$ [95% CI]")
        ax.set_title(ttl, pad=12)
        ax.text(1.03, -0.82, "$\\Delta R^2$ [95% CI]", fontsize=7.2, fontweight="bold", color="#333333", ha="left")
        panel_label(ax, let, x=-0.06 if let == "B" else -0.34, y=1.05)

    # Invert shared y-axis ONCE so "All 14 checkpoints" sits at top
    ax1.invert_yaxis()

    h_fn = mlines.Line2D([], [], color="#0072B2", marker="o", linestyle="None", ms=6.0, label="Functional-site $R^2_{\\mathrm{func}}$ (95% CI)")
    h_gw = mlines.Line2D([], [], color="#888888", marker="s", mfc="white", linestyle="None", ms=5.5, label="Genome-wide $R^2_{\\mathrm{gw}}$ (95% CI)")
    fig.legend(handles=[h_fn, h_gw], loc="lower center", ncol=2, bbox_to_anchor=(0.50, 0.042), frameon=False, fontsize=8.3)
    r_4f_ex_evo = df_cv[df_cv["group"] == "4_family_units_excl_Evo2"].iloc[0]
    fig.text(
        0.50,
        0.012,
        f"Sensitivity note: ClinVar functional advantage holds across 12 of 13 regimes (excl. 4 families without Evo2: ΔR² = {r_4f_ex_evo['R2_diff']:+.2f} [{r_4f_ex_evo['R2_diff_lo']:+.2f}, {r_4f_ex_evo['R2_diff_hi']:+.2f}]); Mendelian R² depends on GPN-MSA & Evo2 (12 NT/HyenaDNA models near chance).",
        ha="center",
        va="bottom",
        fontsize=7.2,
        color="#7A2E00",
    )
    fig.suptitle(
        "Supplementary Fig. S4 | Leave-one-out, family-unit, and within-family sensitivity analysis (ClinVar robust; Mendelian GPN-MSA-dependent)",
        fontsize=10.2,
        fontweight="bold",
        y=0.96,
    )
    save_fig(fig, out_dir, "S4_sensitivity_loo")


# --------------------------------------------------------------------------- S5: Complete correlations across all site classes & tests
def plot_S5_complete_correlations(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    f2 = tbls["table_F2_site_classes"]
    f3 = tbls["table_F3_summary"]
    s5 = tbls["table_S5_correlations"]

    d_ind = f3[~f3["near_duplicate"]].copy().set_index("model")
    f2_ind = f2[~f2["near_duplicate"]].copy()
    f2_ind["L_plot"] = np.where(f2_ind["L_unmasked"].notna(), f2_ind["L_unmasked"], f2_ind["L"])
    piv = f2_ind.pivot(index="model", columns="cls", values="L_plot").reindex(index=d_ind.index, columns=SITE_CLASS_ORDER)

    # Compute R² and signed r(L, E) across all 13 site classes for 4 benchmark columns
    cols_hm = [
        ("ClinVar\n(all 14)", d_ind.index.tolist(), "E_clinvar"),
        ("ClinVar\n(excl. GPN)", [m for m in d_ind.index if m != "gpn-msa-sapiens"], "E_clinvar"),
        ("Mendelian\n(all 14)", d_ind.index.tolist(), "E_mendel"),
        ("Mendelian\n(excl. GPN)", [m for m in d_ind.index if m != "gpn-msa-sapiens"], "E_mendel"),
    ]
    r2_mat = np.zeros((len(SITE_CLASS_ORDER), len(cols_hm)))
    r_mat = np.zeros((len(SITE_CLASS_ORDER), len(cols_hm)))
    rho_mat = np.zeros((len(SITE_CLASS_ORDER), len(cols_hm)))
    for i, cls in enumerate(SITE_CLASS_ORDER):
        for j, (_, ms, ecol) in enumerate(cols_hm):
            x = piv.loc[ms, cls].to_numpy(float)
            y = d_ind.loc[ms, ecol].to_numpy(float)
            rv = float(stats.pearsonr(x, y).statistic)
            rhov = float(stats.spearmanr(x, y).statistic)
            r_mat[i, j] = rv
            r2_mat[i, j] = rv**2
            rho_mat[i, j] = rhov

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.7), gridspec_kw={"width_ratios": [1.0, 1.25], "wspace": 0.56})
    fig.subplots_adjust(top=0.85, bottom=0.16, left=0.13, right=0.89)

    # Panel A: 13 site classes x 4 benchmark regimes heatmap of R² (annotated with R² and sign of r)
    im = ax1.imshow(r2_mat, cmap="YlGnBu", vmin=0.0, vmax=1.0, aspect="auto")
    for i in range(r2_mat.shape[0]):
        for j in range(r2_mat.shape[1]):
            v = r2_mat[i, j]
            sgn = "+" if r_mat[i, j] >= 0 else "−"
            txt_col = "white" if v >= 0.58 else "#111111"
            ax1.text(j, i, f"{v:.2f} ({sgn})", ha="center", va="center", fontsize=7.4, color=txt_col, fontweight="bold" if v >= 0.7 else "normal")
    ax1.axhline(2.5, color="#222222", lw=1.1)
    ax1.set_xticks(range(len(cols_hm)))
    ax1.set_xticklabels([c[0] for c in cols_hm], fontsize=7.8)
    ax1.set_yticks(range(len(SITE_CLASS_ORDER)))
    ax1.set_yticklabels([SITE_CLASS_FLAT[c] for c in SITE_CLASS_ORDER], fontsize=7.9)
    ax1.spines["top"].set_visible(True)
    ax1.spines["right"].set_visible(True)
    ax1.spines["top"].set_color("#999999")
    ax1.spines["right"].set_color("#999999")
    ax1.set_title("Per-class $R^2$ (sign of $r(L, E)$) vs. held-out error $E$", pad=8)
    cb = fig.colorbar(im, ax=ax1, orientation="horizontal", fraction=0.038, pad=0.11, aspect=32)
    cb.set_label("$R^2$ (variance explained)", fontsize=8.0)
    cb.ax.tick_params(labelsize=7.4)
    panel_label(ax1, "A", x=-0.28, y=1.04)

    # Panel B: Verified pre-specified & protein correlation summary from table_S5_correlations
    style_grid(ax2, axis="x")
    keep_rows = [
        ("all_14_checkpoints", "coding_unmasked", "clinvar", "ClinVar: All 14 (cod. unm.)"),
        ("5_family_units", "coding_unmasked", "clinvar", "ClinVar: 5 families (cod. unm.)"),
        ("within_NT_v2", "coding_unmasked", "clinvar", "ClinVar: Within NT-v2 (n=4)"),
        ("within_NT_multispecies", "coding_unmasked", "clinvar", "ClinVar: Within NT multi-sp. (n=5)"),
        ("within_HyenaDNA", "coding_unmasked", "clinvar", "ClinVar: Within HyenaDNA (n=5)\n(all at chance; untestable)"),
        ("all_14_checkpoints", "regulatory_unmasked", "mendel", "Mendelian: All 14 (reg. unm.)"),
        ("5_family_units", "regulatory_unmasked", "mendel", "Mendelian: 5 families (reg. unm.)"),
        ("within_NT_v2", "regulatory_unmasked", "mendel", "Mendelian: Within NT-v2 (n=4)"),
        ("within_NT_multispecies", "regulatory_unmasked", "mendel", "Mendelian: Within NT multi-sp. (n=5)"),
        ("ESM2_protein_ClinVar", "L_bits_per_res", "clinvar", "Protein ESM-2: ClinVar (n=5)"),
        ("ESM2_protein_ProteinGym", "L_bits_per_res", "proteingym", "Protein ESM-2: ProteinGym (n=5)"),
    ]
    sub_s5 = []
    for grp, lsum, axn, lbl in keep_rows:
        m = s5[(s5["group"] == grp) & (s5["L_summary"] == lsum) & (s5["axis"] == axn)]
        if len(m):
            row = m.iloc[0].to_dict()
            row["label"] = lbl
            sub_s5.append(row)
    df_b = pd.DataFrame(sub_s5)
    yb = np.arange(len(df_b))
    ax2.axvline(0.0, color="#444444", ls="--", lw=0.9)
    ax2.axhline(4.5, color="#CCCCCC", ls="--", lw=0.8)
    ax2.axhline(8.5, color="#CCCCCC", ls="--", lw=0.8)

    for i, r in enumerate(df_b.itertuples()):
        col = "#D55E00" if r.r_fn < 0 else ("#009E73" if "Protein" in r.label else "#0072B2")
        ax2.errorbar(
            r.r_fn,
            i,
            xerr=[[max(0.0, r.r_fn - r.r_fn_lo)], [max(0.0, r.r_fn_hi - r.r_fn)]],
            fmt="o",
            color=col,
            ms=6.0,
            capsize=2.2,
            lw=1.3,
            markeredgecolor="white",
            markeredgewidth=0.5,
            zorder=4,
        )
        ax2.text(
            1.04,
            i,
            f"$\\rho$={r.rho_fn:+.2f} (p {fmt_p_eq(r.p_exact_rho_fn)})",
            va="center",
            ha="left",
            fontsize=7.0,
            color="#222222",
        )
    ax2.set_yticks(yb)
    ax2.set_yticklabels(df_b["label"], fontsize=7.8)
    ax2.invert_yaxis()
    ax2.set_xlim(-1.05, 1.02)
    ax2.set_xlabel("Pearson $r(L, E)$ with 95% bootstrap CI (right: Spearman $\\rho$, exact perm. $p$)")
    ax2.set_title("Summary of verified correlation tests (DNA & protein)", pad=8)
    panel_label(ax2, "B", x=-0.30, y=1.04)

    fig.suptitle(
        "Supplementary Fig. S5 | Complete predictor-by-benchmark correlation matrix and verified statistical tests",
        fontsize=10.3,
        fontweight="bold",
        y=0.95,
    )
    save_fig(fig, out_dir, "S5_complete_correlations")


# --------------------------------------------------------------------------- S6: Token-level vs nucleotide-marginalized loss
def plot_S6_token_vs_marginal(tbls: dict[str, pd.DataFrame], chk: dict, out_dir: Path) -> None:
    s6 = tbls["table_S6_token_vs_marginal"].copy()
    s6 = s6.sort_values("L_coding_marg", ascending=False).reset_index(drop=True)
    x = np.arange(len(s6))
    xlabs = [short_model(m).replace("NT-v2 ", "v2 ").replace("NT-v1 ", "v1 ") for m in s6["model"]]

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.6))
    fig.subplots_adjust(wspace=0.26, top=0.80, bottom=0.24, left=0.06, right=0.98)

    # Panel A: Coding L marginalized vs token/6
    ax = axes[0]
    style_grid(ax, axis="y")
    for i, r in enumerate(s6.itertuples()):
        fc = FAM_COLOR[r.family]
        ax.plot([i, i], [r.L_coding_token_per_nt, r.L_coding_marg], color=fc, lw=1.4, alpha=0.8, zorder=2)
        ax.scatter(i, r.L_coding_marg, s=48, facecolors="white", edgecolors=fc, linewidths=1.4, zorder=4)
        ax.scatter(i, r.L_coding_token_per_nt, s=50, color=fc, edgecolors="white", linewidths=0.5, zorder=5)
    ax.axhline(2.0, color="#555555", ls=":", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(xlabs, rotation=38, ha="right", fontsize=7.5)
    ax.set_ylim(1.48, 2.06)
    ax.set_ylabel("Coding predictive loss $L$ (bits/nt)")
    ax.set_title("Coding loss: base-marginalized vs. token/6", pad=8)
    panel_label(ax, "A")

    # Panel B: Held-out ClinVar AUROC marginalized vs token-level 6-mer LLR
    ax = axes[1]
    style_grid(ax, axis="y")
    ax.axhline(0.5, color="#555555", ls=":", lw=0.8)
    for i, r in enumerate(s6.itertuples()):
        fc = FAM_COLOR[r.family]
        ax.errorbar(
            i - 0.14,
            r.clinvar_auroc_marg,
            yerr=[[max(0.0, r.clinvar_auroc_marg - r.clinvar_auroc_marg_lo)], [max(0.0, r.clinvar_auroc_marg_hi - r.clinvar_auroc_marg)]],
            fmt="o",
            color=fc,
            mfc="white",
            mew=1.3,
            ms=5.8,
            capsize=2.0,
            lw=1.0,
            zorder=4,
        )
        ax.errorbar(
            i + 0.14,
            r.clinvar_auroc_token,
            yerr=[[max(0.0, r.clinvar_auroc_token - r.clinvar_auroc_token_lo)], [max(0.0, r.clinvar_auroc_token_hi - r.clinvar_auroc_token)]],
            fmt="o",
            color=fc,
            ms=6.0,
            capsize=2.0,
            lw=1.1,
            markeredgecolor="white",
            markeredgewidth=0.5,
            zorder=5,
        )
    mean_gain = float((s6["clinvar_auroc_token"] - s6["clinvar_auroc_marg"]).mean())
    ax.text(
        0.04,
        0.94,
        f"Mean token-LLR gain:\n+{mean_gain:.3f} AUROC across 7 NT models",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
    )
    ax.set_xticks(x)
    ax.set_xticklabels(xlabs, rotation=38, ha="right", fontsize=7.5)
    ax.set_ylim(0.43, 0.72)
    ax.set_ylabel("Held-out ClinVar missense AUROC")
    ax.set_title("ClinVar AUROC (matched 6-kb context)", pad=8)
    panel_label(ax, "B")

    # Panel C: Held-out Mendelian AUROC marginalized vs token-level 6-mer LLR
    ax = axes[2]
    style_grid(ax, axis="y")
    ax.axhline(0.5, color="#555555", ls=":", lw=0.8)
    for i, r in enumerate(s6.itertuples()):
        fc = FAM_COLOR[r.family]
        ax.errorbar(
            i - 0.14,
            r.mendel_auroc_marg,
            yerr=[[max(0.0, r.mendel_auroc_marg - r.mendel_auroc_marg_lo)], [max(0.0, r.mendel_auroc_marg_hi - r.mendel_auroc_marg)]],
            fmt="o",
            color=fc,
            mfc="white",
            mew=1.3,
            ms=5.8,
            capsize=2.0,
            lw=1.0,
            zorder=4,
        )
        ax.errorbar(
            i + 0.14,
            r.mendel_auroc_token,
            yerr=[[max(0.0, r.mendel_auroc_token - r.mendel_auroc_token_lo)], [max(0.0, r.mendel_auroc_token_hi - r.mendel_auroc_token)]],
            fmt="o",
            color=fc,
            ms=6.0,
            capsize=2.0,
            lw=1.1,
            markeredgecolor="white",
            markeredgewidth=0.5,
            zorder=5,
        )
    ax.set_xticks(x)
    ax.set_xticklabels(xlabs, rotation=38, ha="right", fontsize=7.5)
    ax.set_ylim(0.40, 0.62)
    ax.set_ylabel("Held-out TraitGym Mendelian AUROC")
    ax.set_title("Mendelian AUROC (all NT near chance)", pad=8)
    panel_label(ax, "C")

    leg_h = [
        mlines.Line2D([], [], color="#333333", marker="o", mfc="white", mew=1.3, linestyle="None", ms=6.0, label="Base-marginalized single-nt (used for cross-family L)"),
        mlines.Line2D([], [], color="#333333", marker="o", linestyle="None", ms=6.0, label="6-mer token-level (used for NT variant LLR)"),
        mlines.Line2D([], [], color=FAM_COLOR["NT-v2"], marker="s", linestyle="None", ms=6.0, label="NT-v2"),
        mlines.Line2D([], [], color=FAM_COLOR["NT-v1"], marker="s", linestyle="None", ms=6.0, label="NT-v1"),
    ]
    fig.legend(handles=leg_h, loc="lower center", ncol=4, bbox_to_anchor=(0.52, 0.015), frameon=False, fontsize=7.7)
    fig.suptitle(
        "Supplementary Fig. S6 | Nucleotide Transformer 6-mer token-level vs. base-marginalized scoring at matched 6-kb context",
        fontsize=10.3,
        fontweight="bold",
        y=0.95,
    )
    save_fig(fig, out_dir, "S6_token_vs_marginal")


# --------------------------------------------------------------------------- CLI entrypoint
PROJECT_ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate all 12 publication figures (F1-F6, S1-S6) strictly on CPU.")
    ap.add_argument("--tables-dir", type=Path, default=PROJECT_ROOT / "results" / "tables")
    ap.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "paper" / "figures")
    ap.add_argument("--checklist", type=Path, default=PROJECT_ROOT / "results" / "verification_checklist.json")
    args = ap.parse_args()

    setup_style()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== 81_pub_figures.py | tables={args.tables_dir} | out={args.out_dir} | CPU-ONLY ===")
    tbls, chk = load_tables(args.tables_dir, args.checklist)

    plot_F1_protein_scaling(tbls, chk, args.out_dir)
    plot_F2_functional_predictability(tbls, chk, args.out_dir)
    plot_F3_repeat_trap(tbls, chk, args.out_dir)
    plot_F4_beyond_genome_perplexity(tbls, chk, args.out_dir)
    plot_F5_scaling_beyond_params(tbls, chk, args.out_dir)
    plot_F6_biological_interpretation(tbls, chk, args.out_dir)

    plot_S1_context_sensitivity(tbls, chk, args.out_dir)
    plot_S2_strand_and_validation(tbls, chk, args.out_dir)
    plot_S3_repeat_matched(tbls, chk, args.out_dir)
    plot_S4_sensitivity_loo(tbls, chk, args.out_dir)
    plot_S5_complete_correlations(tbls, chk, args.out_dir)
    plot_S6_token_vs_marginal(tbls, chk, args.out_dir)

    print(f"DONE: rendered 12 figures (24 PNG+PDF files) into {args.out_dir}")


if __name__ == "__main__":
    main()
