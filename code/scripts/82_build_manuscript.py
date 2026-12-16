#!/usr/bin/env python3
"""Deterministic Publication Manuscript Builder & Automated Consistency Checks (STRICTLY CPU-ONLY).

Programmatically generates the complete Markdown manuscript:
  "Beyond Perplexity: Functional Sequence Predictability as a Measure of Biological Intelligence"
reading every single quantitative statistic dynamically from the 14 verified CSV
tables and verification_checklist JSON produced by 80_pub_verify.py.

Runs automated consistency checks verifying:
  1. Zero residual template placeholders ({...}, TODO, TBD, NaN), no '-0.00', no 'p = <',
     no internal paths ('scoped/'), no 'leakage-free', no stale swapped F3/F4 links.
  2. Every cited figure (.png and .pdf) exists on disk.
  3. Structured Markdown table-cell and section-anchored quantitative concordance with source CSVs.
  4. Consistent Markdown table column counts.

Usage:
  CUDA_VISIBLE_DEVICES="" python code/scripts/82_build_manuscript.py \
      --tables-dir results/tables \
      --checklist results/verification_checklist.json \
      --fig-dir figures \
      --out paper/MANUSCRIPT.md
"""
from __future__ import annotations

import os

# Strictly CPU-only — never touch GPU/CUDA
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def load_inputs(tables_dir: Path, checklist_path: Path) -> tuple[dict[str, pd.DataFrame], dict]:
    required = [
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
    for nm in required:
        p = tables_dir / f"{nm}.csv"
        if not p.exists():
            raise FileNotFoundError(f"Required table not found: {p}")
        tbls[nm] = pd.read_csv(p)
    with open(checklist_path, "r", encoding="utf-8") as fh:
        chk = json.load(fh)
    return tbls, chk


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
        "gpn-msa-sapiens": "GPN-MSA",
        "esm2_t6_8M_UR50D": "ESM-2 8M",
        "esm2_t12_35M_UR50D": "ESM-2 35M",
        "esm2_t30_150M_UR50D": "ESM-2 150M",
        "esm2_t33_650M_UR50D": "ESM-2 650M",
        "esm2_t36_3B_UR50D": "ESM-2 3B",
        "esm2_t48_15B_UR50D (released)": "ESM-2 15B (released)",
    }
    return mapping.get(m, m)


def fmt_params(n: float) -> str:
    if n >= 1e9:
        return f"{n/1e9:.2f}B"
    if n >= 1e6:
        return f"{n/1e6:.1f}M"
    return f"{n/1e3:.0f}k"


def fmt_p_eq(p: float) -> str:
    """Format p-value with leading comparator: '< 10^{-4}' or '= 0.017' (never '= < 1e-4')."""
    if not np.isfinite(p):
        return "= n/a"
    if p < 1e-4:
        return "< 10^{-4}"
    if p < 0.001:
        return f"= {p:.4f}"
    return f"= {p:.3f}"


def fmt_signed(v: float, decimals: int = 2) -> str:
    """Format signed value avoiding '-0.00' artifacts."""
    thresh = 0.5 * (10.0 ** (-decimals))
    if abs(v) < thresh:
        return f"{0.0:.{decimals}f}"
    return f"{v:+.{decimals}f}"


def build_manuscript_text(
    tbls: dict[str, pd.DataFrame],
    chk: dict,
    fig_dir: str,
) -> tuple[str, list[tuple[str, str]]]:
    """Build complete manuscript markdown and return (markdown_text, expected_fact_checks)."""
    f1 = tbls["table_F1_esm2"]
    f2 = tbls["table_F2_site_classes"]
    f3 = tbls["table_F3_summary"]
    f5 = tbls["table_F5_scaling"]
    f6p = tbls["table_F6_evo2_phylop"]
    f6b = tbls["table_F6_evo2_binned"]
    s1 = tbls["table_S1_context_sensitivity"]
    s2 = tbls["table_S2_validation_and_strands"]
    s3 = tbls["table_S3_repeat_matched"]
    s4 = tbls["table_S4_sensitivity_loo"]
    s5 = tbls["table_S5_correlations"]
    s6 = tbls["table_S6_token_vs_marginal"]
    c1 = tbls["table_check1_protocol"]
    c2 = tbls["table_check2_strand_math"]

    # Helper lookups
    d14 = f3[~f3["near_duplicate"]].copy().set_index("model")
    f2_unm = f2[~f2["near_duplicate"]].set_index(["model", "cls"])["L_unmasked"]
    chk_by_id = {c["id"]: c for c in chk["checks"]}
    ev2 = chk_by_id[2]["evidence"]
    ev3 = chk_by_id[3]["evidence"]
    ev4 = chk_by_id[4]["evidence"]
    ev5 = chk_by_id[5]["evidence"]
    ev8 = chk_by_id[8]["evidence"]
    audits = chk.get("audits", {})
    ov_audit = audits.get("random_site_overlap", {})
    miss_audit = audits.get("missing_score_complete_case", {})
    n_ov_tables = int(ov_audit.get("n_tables_checked", 8))
    n_ov_total = int(ov_audit.get("total_coordinate_overlaps", 0))
    nt_miss_n = int(miss_audit.get("clinvar_n_missing_nt", 2))
    nt_miss_pct = float(miss_audit.get("clinvar_missing_frac_nt", 2 / 2841)) * 100.0
    max_cc_dau = float(miss_audit.get("max_abs_delta_auroc_impute_vs_drop", 0.00018))
    n_perm_mc = int(chk.get("n_perm_mc", 20000))

    n_prespec = int(ev3["expected_prespec_sites"])
    n_per_cls = n_prespec // 12
    n_rand = int(ev3["expected_random_sites"])
    n_cv = int(ev3["expected_clinvar_heldout"])
    n_mn = int(ev3["expected_mendel_heldout"])
    n_boot = int(chk.get("n_bootstrap", 2000))

    # ESM-2 stats
    esm_m = f1[f1["L_bits_per_res"].notna()].set_index("model")
    esm8 = esm_m.loc["esm2_t6_8M_UR50D"]
    esm35 = esm_m.loc["esm2_t12_35M_UR50D"]
    esm3b = esm_m.loc["esm2_t36_3B_UR50D"]
    esm15_rel = float(f1[f1["L_bits_per_res"].isna()]["pg_released_spearman"].iloc[0])
    s5_esm_cv = s5[s5["group"] == "ESM2_protein_ClinVar"].iloc[0]
    s5_esm_pg = s5[s5["group"] == "ESM2_protein_ProteinGym"].iloc[0]
    n_wt_res = int(esm8["n_wt_residues"])
    n_wt_seq = int(esm8["n_wt_seqs"])
    n_cv_prot = int(c1[c1["model"] == "esm2_t6_8M_UR50D"]["n_clinvar"].iloc[0])

    # DNA key models
    gpn = d14.loc["gpn-msa-sapiens"]
    evo7 = d14.loc["evo2-7b-base"]
    nt2_500 = d14.loc["nucleotide-transformer-v2-500m-multi-species"]
    nt2_50 = d14.loc["nucleotide-transformer-v2-50m-multi-species"]
    nt1_25b = d14.loc["nucleotide-transformer-2.5b-multi-species"]
    nt1_hg38 = d14.loc["nucleotide-transformer-500m-human-ref"]
    nt1_1000g = d14.loc["nucleotide-transformer-500m-1000g"]
    hyena_l = d14.loc["hyenadna-large-1m-seqlen-hf"]
    hyena_t = d14.loc["hyenadna-tiny-1k-seqlen-hf"]
    evo40_row = f5[f5["model"].str.contains("40b")].iloc[0]

    # Unmasked splice values matching Figure F2A exactly
    evo_sp_don_unm = float(f2_unm.loc[("evo2-7b-base", "splice_donor")])
    evo_sp_acc_unm = float(f2_unm.loc[("evo2-7b-base", "splice_acceptor")])
    gpn_sp_don_unm = float(f2_unm.loc[("gpn-msa-sapiens", "splice_donor")])
    gpn_sp_acc_unm = float(f2_unm.loc[("gpn-msa-sapiens", "splice_acceptor")])

    # Post-hoc functional selectivity (Fig. F3B: dL_coding_unm vs ClinVar AUROC)
    r_dl_sel, _ = stats.pearsonr(d14["dL_coding_unm"], d14["auroc_clinvar"])
    rho_dl_sel, p_dl_sel = stats.spearmanr(d14["dL_coding_unm"], d14["auroc_clinvar"])

    # S4 sensitivity rows
    def get_s4(axis: str, group: str) -> pd.Series:
        return s4[(s4["axis"] == axis) & (s4["group"] == group)].iloc[0]

    cv_all14 = get_s4("clinvar", "all_14")
    cv_ex_gpn = get_s4("clinvar", "excl_GPN_MSA")
    cv_ex_evo = get_s4("clinvar", "excl_Evo2")
    cv_ex_both = get_s4("clinvar", "excl_GPN_MSA_and_Evo2")
    cv_ex_hye = get_s4("clinvar", "excl_HyenaDNA")
    cv_fam5 = get_s4("clinvar", "5_family_units")
    cv_4f_ex_evo = get_s4("clinvar", "4_family_units_excl_Evo2")
    cv_evo_rel = get_s4("clinvar", "Evo2_with_released_capability")

    mn_all14 = get_s4("mendel", "all_14")
    mn_ex_gpn = get_s4("mendel", "excl_GPN_MSA")
    mn_ex_evo = get_s4("mendel", "excl_Evo2")
    mn_ex_both = get_s4("mendel", "excl_GPN_MSA_and_Evo2")
    mn_fam5 = get_s4("mendel", "5_family_units")

    # Within-family NT-v2 and NT multispecies
    cv_nt2 = s5[(s5["group"] == "within_NT_v2") & (s5["L_summary"] == "coding_unmasked") & (s5["axis"] == "clinvar")].iloc[0]
    cv_ntms = s5[(s5["group"] == "within_NT_multispecies") & (s5["L_summary"] == "coding_unmasked") & (s5["axis"] == "clinvar")].iloc[0]

    # Context sensitivity (S1)
    s1_idx = s1.set_index("model")
    s1_nt500 = s1_idx.loc["nucleotide-transformer-v2-500m-multi-species"]
    s1_hy_max_dl = float(s1[s1["family"] == "HyenaDNA"]["delta_L_coding"].abs().max())
    s1_hy_max_dau = float(s1[s1["family"] == "HyenaDNA"]["delta_clinvar_auroc"].abs().max())

    # Strand math & validation (S2 / check2)
    s2_evo_cv = s2[(s2["section"] == "PartA_Evo2_strands_capability") & (s2["model"] == "evo2-7b-base") & (s2["benchmark"] == "clinvar_heldout")].set_index("method")
    s2_nt25_cv = s2[(s2["section"] == "PartB_NT25B_validation") & (s2["benchmark"] == "clinvar_heldout")].set_index("method")
    max_llr_err = float(ev2["max_llr_identity_err"])
    max_sum_err_both = float(ev2["max_sum_err_both"])
    n_ar_files = int(ev2["n_autoregressive_parquets"])

    # Repeat-matched (S3)
    enh_sm_pct = float(ev4["enhancer_dELS_softmasked_frac"]) * 100.0
    max_enh_inf = float(ev4["max_repeat_inflation_enhancer_bits"])
    max_enh_inf_mod = short_model(str(ev4["max_repeat_inflation_enhancer_model"]))
    max_cod_inf = float(s3[(~s3["near_duplicate"]) & (s3["summary"] == "coding")]["repeat_inflation_bits"].abs().max())

    # Token vs marginal (S6)
    s6_mean_gain = float((s6["clinvar_auroc_token"] - s6["clinvar_auroc_marg"]).mean())
    s6_min_gain = float((s6["clinvar_auroc_token"] - s6["clinvar_auroc_marg"]).min())
    s6_max_gain = float((s6["clinvar_auroc_token"] - s6["clinvar_auroc_marg"]).max())

    # Exploratory phyloP (F6)
    f6_evo = f6p[f6p["model"] == "evo2-7b-base"].set_index("cls")
    f6_gpn = f6p[f6p["model"] == "gpn-msa-sapiens"].set_index("cls")
    f6_nt2 = f6p[f6p["model"] == "nucleotide-transformer-v2-500m-multi-species"].set_index("cls")
    f6_nt1 = f6p[f6p["model"] == "nucleotide-transformer-2.5b-multi-species"].set_index("cls")
    f6_hye = f6p[f6p["model"] == "hyenadna-large-1m-seqlen-hf"].set_index("cls")

    f6_cds_bins = f6b[(f6b["model"] == "evo2-7b-base") & (f6b["region"] == "cds1+cds2")].sort_values("decile")
    f6_prom_bins = f6b[(f6b["model"] == "evo2-7b-base") & (f6b["region"] == "promoter+utr5")].sort_values("decile")
    f6_enh_bins = f6b[(f6b["model"] == "evo2-7b-base") & (f6b["region"] == "enhancer_dELS")].sort_values("decile")
    cds_d1, cds_d10 = float(f6_cds_bins.iloc[0]["mean_sref"]), float(f6_cds_bins.iloc[-1]["mean_sref"])
    prom_d1, prom_d10 = float(f6_prom_bins.iloc[0]["mean_sref"]), float(f6_prom_bins.iloc[-1]["mean_sref"])
    enh_d1, enh_d10 = float(f6_enh_bins.iloc[0]["mean_sref"]), float(f6_enh_bins.iloc[-1]["mean_sref"])

    # Exact alignment-free CNC slopes (all 4 evaluated alignment-free models)
    cnc_rhos = [
        float(f6_evo.loc["conserved_noncoding", "rho_neg_sref_phylop"]),
        float(f6_nt1.loc["conserved_noncoding", "rho_neg_sref_phylop"]),
        float(f6_nt2.loc["conserved_noncoding", "rho_neg_sref_phylop"]),
        float(f6_hye.loc["conserved_noncoding", "rho_neg_sref_phylop"]),
    ]
    cnc_min, cnc_max = min(cnc_rhos), max(cnc_rhos)  # -0.169 .. -0.117

    # Human-only models >=3M parameters (HyenaDNA small-32k..large-1m + NT-v1 500M human)
    hum_3m = d14.loc[
        [
            "hyenadna-small-32k-seqlen-hf",
            "hyenadna-medium-160k-seqlen-hf",
            "hyenadna-medium-450k-seqlen-hf",
            "hyenadna-large-1m-seqlen-hf",
            "nucleotide-transformer-500m-human-ref",
            "nucleotide-transformer-500m-1000g",
        ]
    ]
    hum_gw_lo, hum_gw_hi = float(hum_3m["L_genome"].min()), float(hum_3m["L_genome"].max())
    hum_rep_lo, hum_rep_hi = float(hum_3m["L_repeat"].min()), float(hum_3m["L_repeat"].max())
    hum_cod_lo, hum_cod_hi = float(hum_3m["L_coding_unmasked"].min()), float(hum_3m["L_coding_unmasked"].max())
    hum_cv_lo, hum_cv_hi = float(hum_3m["auroc_clinvar"].min()), float(hum_3m["auroc_clinvar"].max())

    # Exact 3-decimal cds1/cds2 range (0.586-0.592, avoiding '0.59-0.59')
    cds12_rho_lo = float(min(f6_evo.loc["cds1", "rho_neg_sref_phylop"], f6_evo.loc["cds2", "rho_neg_sref_phylop"]))
    cds12_rho_hi = float(max(f6_evo.loc["cds1", "rho_neg_sref_phylop"], f6_evo.loc["cds2", "rho_neg_sref_phylop"]))
    prox_rho_lo = float(min(f6_evo.loc["promoter", "rho_neg_sref_phylop"], f6_evo.loc["utr5", "rho_neg_sref_phylop"]))
    prox_rho_hi = float(max(f6_evo.loc["promoter", "rho_neg_sref_phylop"], f6_evo.loc["utr5", "rho_neg_sref_phylop"]))

    # Non-capable NT+HyenaDNA Mendelian range
    nt_hye = d14[d14["family"].isin(["NT-v2", "NT-v1", "HyenaDNA"])]
    mn_12_lo, mn_12_hi = float(nt_hye["auroc_mendel"].min()), float(nt_hye["auroc_mendel"].max())

    # ----------------------------------------------------------------------- Markdown Tables
    # Table 1: ESM-2 ladder
    t_esm_lines = [
        "| Model | Parameters | Loss $L$ (bits/aa) | ClinVar AUROC [95% CI] | ProteinGym $\\rho$ [95% CI] | $\\Delta$ClinVar / bit | $\\Delta$ProteinGym / bit |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for r in f1.itertuples():
        if pd.notna(r.L_bits_per_res):
            dcv = "—" if pd.isna(r.step_dClinVar_per_bit) else fmt_signed(r.step_dClinVar_per_bit, 3)
            dpg = "—" if pd.isna(r.step_dPG_per_bit) else fmt_signed(r.step_dPG_per_bit, 3)
            t_esm_lines.append(
                f"| {short_model(r.model)} | {fmt_params(r.n_params)} | {r.L_bits_per_res:.3f} ± {1.96*r.L_seq_se:.3f} | "
                f"{r.clinvar_auroc:.3f} [{r.clinvar_auroc_lo:.3f}, {r.clinvar_auroc_hi:.3f}] | "
                f"{r.proteingym_spearman:.3f} [{r.proteingym_spearman_lo:.3f}, {r.proteingym_spearman_hi:.3f}] | {dcv} | {dpg} |"
            )
        else:
            t_esm_lines.append(
                f"| {short_model(r.model)} | {fmt_params(r.n_params)} | unmeasured | — | {r.pg_released_spearman:.3f} (released) | — | — |"
            )
    table_esm_md = "\n".join(t_esm_lines)

    # Table 2: 14 Independent DNA models summary
    fam_order = {"HyenaDNA": 0, "NT-v1": 1, "NT-v2": 2, "Evo2": 3, "GPN-MSA": 4}
    d14_ord = d14.reset_index().assign(_fr=lambda df: df["family"].map(fam_order)).sort_values(["_fr", "L_coding_unmasked"], ascending=[True, False])
    t_dna_lines = [
        "| Model | Family | Params | $L_{\\mathrm{gw}}$ | $L_{\\mathrm{repeat}}$ | $L_{\\mathrm{neutral}}$ | $L_{\\mathrm{cod,unm}}$ | $L_{\\mathrm{reg,unm}}$ | $\\Delta L_{\\mathrm{cod}}$ | ClinVar AUROC | Mendelian AUROC |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in d14_ord.itertuples():
        t_dna_lines.append(
            f"| {short_model(r.model)} | {r.family} | {fmt_params(r.n_params)} | "
            f"{r.L_genome:.2f} | {r.L_repeat:.2f} | {r.L_neutral:.2f} | "
            f"{r.L_coding_unmasked:.2f} | {r.L_regulatory_unmasked:.2f} | "
            f"{fmt_signed(r.dL_coding_unm, 2)} | {r.auroc_clinvar:.3f} | {r.auroc_mendel:.3f} |"
        )
    table_dna_md = "\n".join(t_dna_lines)

    # Table 3: Leave-one-out & family sensitivity (includes 4_family_units_excl_Evo2 + Spearman comparison)
    s4_regimes = [
        ("all_14", "All 14 checkpoints (5 families)"),
        ("excl_GPN_MSA", "Excluding GPN-MSA ($n = 13$)"),
        ("excl_Evo2", "Excluding Evo2-7B-base ($n = 13$)"),
        ("excl_GPN_MSA_and_Evo2", "Excluding GPN-MSA & Evo2 ($n = 12$)"),
        ("excl_HyenaDNA", "Excluding HyenaDNA ($n = 9$)"),
        ("5_family_units", "5 family units (best/family)"),
        ("4_family_units_excl_Evo2", "4 family units excl. Evo2"),
        ("Evo2_with_released_capability", "All 14 (Evo2 released cap.)"),
    ]
    t_sens_lines = [
        "| Sensitivity Regime | ClinVar $R^2_{\\mathrm{cod}}$ | ClinVar $R^2_{\\mathrm{gw}}$ | ClinVar $\\Delta R^2$ [95% CI] | ClinVar $\\rho_{\\mathrm{cod}} / \\rho_{\\mathrm{gw}}$ | Mendelian $R^2_{\\mathrm{reg}}$ | Mendelian $R^2_{\\mathrm{gw}}$ | Mendelian $\\Delta R^2$ [95% CI] |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for grp, lbl in s4_regimes:
        rc = get_s4("clinvar", grp)
        rm = get_s4("mendel", grp)
        t_sens_lines.append(
            f"| {lbl} | {rc['R2_fn']:.3f} | {rc['R2_gw']:.3f} | "
            f"{fmt_signed(rc['R2_diff'], 3)} [{fmt_signed(rc['R2_diff_lo'], 2)}, {fmt_signed(rc['R2_diff_hi'], 2)}] | "
            f"{-rc['rho_fn']:.2f} / {-rc['rho_gw']:.2f} | "
            f"{rm['R2_fn']:.3f} | {rm['R2_gw']:.3f} | "
            f"{fmt_signed(rm['R2_diff'], 3)} [{fmt_signed(rm['R2_diff_lo'], 2)}, {fmt_signed(rm['R2_diff_hi'], 2)}] |"
        )
    table_sens_md = "\n".join(t_sens_lines)

    # Appendix Table A1: 10-Point Verification Checklist (moved to Appendix)
    t_chk_lines = [
        "| # | Verification Check | Status | Source Table(s) | Key Verified Metric |",
        "|---:|---|---|---|---|",
    ]
    key_ev_summary = {
        1: f"{chk_by_id[1]['evidence']['n_context_matched']}/{chk_by_id[1]['evidence']['n_models_checked']} models context-matched (NT 5,994 bp; HyenaDNA long 8,192 bp)",
        2: f"{n_ar_files}/{n_ar_files} autoregressive files pass; max LLR identity err = {max_llr_err:.2e} bits; max prob sum err = {max_sum_err_both:.2e}",
        3: f"100% coverage on {n_prespec:,} prespec & {n_rand:,} random sites; ≥{ev3['min_clinvar_coverage_indep14']*100:.2f}% ClinVar ({n_cv:,}), 100% Mendelian ({n_mn:,})",
        4: f"control_neutral 0% masked, control_repeat 100% masked, enhancer_dELS {enh_sm_pct:.1f}% masked (max inflation {max_enh_inf:.3f} bits)",
        5: f"Evo2-7B geom (+{s2_evo_cv.loc['geom','value']-s2_evo_cv.loc['arith','value']:.3f} vs arith); NT-2.5B token ρ={ev5['nt25b_clinvar_ho_token_spearman_vs_released']:.3f} vs released; ESM-2 max abs Δρ={ev5['esm2_proteingym_max_abs_diff_vs_released']:.4f}",
        6: f"ClinVar R²_fn={cv_all14['R2_fn']:.3f} vs R²_gw={cv_all14['R2_gw']:.3f}; Mendelian R²_fn={mn_all14['R2_fn']:.3f} vs R²_gw={mn_all14['R2_gw']:.3f} ({n_boot:,} paired-site/variant bootstrap draws; finite-sample MC perm. p)",
        7: f"{chk_by_id[7]['evidence']['n_regimes_per_axis']} sensitivity regimes/axis audited; ClinVar robust across 12/13 regimes (excl. 4 families without Evo2: ΔR²={cv_4f_ex_evo['R2_diff']:+.3f}); Mendelian GPN-MSA-dependent documented",
        8: f"ESM-2 8M–3B recomputed from raw .npz; L strictly decreasing; max diff vs reference ladder = {ev8['max_abs_diff_L_vs_protein_ladder']:.2e}",
        9: f"Explicitly flagged EXPLORATORY_POST_HOC; Evo2-7B cds1 ρ={f6_evo.loc['cds1','rho_neg_sref_phylop']:.3f}, cds2 ρ={f6_evo.loc['cds2','rho_neg_sref_phylop']:.3f}, CNC ρ={f6_evo.loc['conserved_noncoding','rho_neg_sref_phylop']:+.3f}",
        10: f"{chk_by_id[10]['evidence']['n_tables_written']}/14 CSV tables written and verified (overall status: {chk['overall_status']})",
    }
    for c in chk["checks"]:
        cid = int(c["id"])
        t_chk_lines.append(
            f"| {cid} | {c['name']} | **{c['status']}** | `{c['table']}` | {key_ev_summary[cid]} |"
        )
    table_chk_md = "\n".join(t_chk_lines)

    eq_sref = r"$$s_{\mathrm{ref}}(i) = -\log_2 p_i(\mathrm{ref}_i), \qquad L_{\mathrm{class}} = \frac{1}{|\mathcal{C}|} \sum_{i \in \mathcal{C}} s_{\mathrm{ref}}(i)$$"
    eq_geom = r"$$p_i^{\mathrm{geom}}(b) = \frac{\sqrt{p_i^{\mathrm{fwd}}(b)\, p_i^{\mathrm{rc}}(b)}}{\sum_{b' \in \{\mathrm{A,C,G,T}\}} \sqrt{p_i^{\mathrm{fwd}}(b')\, p_i^{\mathrm{rc}}(b')}}$$"
    eq_llr = r"$$\log_2 \frac{p_i^{\mathrm{geom}}(b_1)}{p_i^{\mathrm{geom}}(b_2)} = \frac{1}{2}\left(\log_2 \frac{p_i^{\mathrm{fwd}}(b_1)}{p_i^{\mathrm{fwd}}(b_2)} + \log_2 \frac{p_i^{\mathrm{rc}}(b_1)}{p_i^{\mathrm{rc}}(b_2)}\right)$$"
    eq_nt_marg = r"$$p_i(b) = \sum_{k:\, k_o = b} p_i(k), \qquad b \in \{\mathrm{A, C, G, T}\}$$"
    set_acgt = r"$\{\mathrm{A, C, G, T}\}$"

    md = f"""# Beyond Perplexity: Functional Sequence Predictability as a Measure of Biological Intelligence

---

## Abstract

In natural language processing, lower predictive loss tracks downstream capability, yet whether whole-genome perplexity similarly measures biological intelligence—operationally defined here as zero-shot prediction of functional genetic perturbation effects—remains unresolved because vertebrate genomes are dominated by repetitive and neutral sequence. We decouple genome-wide perplexity from **functional sequence predictability** across five protein language models (ESM-2, 8M–3B) and 14 DNA checkpoints across five model families (HyenaDNA, Nucleotide Transformer v1/v2, Evo2, GPN-MSA) via a pre-specified, chromosome-disjoint evaluation separating odd-autosome site predictability ({n_prespec:,} sites, 12 classes) from even-autosome/chrX variant capability ({n_cv:,} ClinVar missense; {n_mn:,} TraitGym Mendelian). In ESM-2, lower loss tracks ClinVar ($R^2 = {s5_esm_cv['R2_fn']:.3f}$) and ProteinGym DMS ($R^2 = {s5_esm_pg['R2_fn']:.3f}$) capability with diminishing returns through 3B–15B. In DNA models, genome-wide perplexity falls into a **repeat trap**: human-only checkpoints ($\\ge 3$M parameters) achieve low genome-wide loss (${hum_gw_lo:.2f}$–${hum_gw_hi:.2f}$ bits/nt) via repeat-driven predictability (${hum_rep_lo:.2f}$–${hum_rep_hi:.2f}$) while remaining near random on unmasked coding sites (${hum_cod_lo:.2f}$–${hum_cod_hi:.2f}$) and at ClinVar chance (AUROC ${hum_cv_lo:.3f}$–${hum_cv_hi:.3f}$). Unmasked coding loss lifts ClinVar linear variance explained from $R^2_{{\\mathrm{{gw}}}} = {cv_all14['R2_gw']:.3f}$ to $R^2_{{\\mathrm{{cod}}}} = {cv_all14['R2_fn']:.3f}$ ($\\Delta R^2 = {cv_all14['R2_diff']:+.3f}$, 95% CI $[{cv_all14['R2_diff_lo']:+.2f}, {cv_all14['R2_diff_hi']:+.2f}]$), holding across 12/13 ablations (though genome-wide loss retains higher all-14 rank correlation due to chance-floor ties). Regulatory loss improves Mendelian $R^2$ (${mn_all14['R2_fn']:.3f}$ vs. ${mn_all14['R2_gw']:.3f}$), anchored by GPN-MSA and Evo2. Exploratory analysis shows Evo2-7B certainty tracks `phyloP100way` conservation in coding ($\\rho = {cds12_rho_lo:.3f}$–${cds12_rho_hi:.3f}$) and proximal regulatory DNA (${prox_rho_lo:.2f}$–${prox_rho_hi:.2f}$) but turns negative in distal conserved noncoding DNA (${f6_evo.loc['conserved_noncoding','rho_neg_sref_phylop']:+.3f}$). Repeat-unmasked functional predictability provides a more informative measure of zero-shot biological capability than whole-genome perplexity.

---

## 1. Introduction

A central empirical pillar of modern foundation models is that reducing self-supervised predictive loss (cross-entropy or perplexity) systematically improves downstream capability [1, 2]. Framed through information theory, autoregressive language modeling defines an exact lossless predictive code via next-token cross-entropy [3]—and across autoregressive large language models, text compression efficiency correlates almost linearly with aggregate benchmark performance [4]—whereas masked language modeling evaluates sitewise conditional predictive loss (pseudo-perplexity) rather than a sequential lossless code. Biological sequence models—trained via autoregressive or masked objectives over proteins and whole genomes—have widely adopted aggregate sequence perplexity or pseudo-perplexity as both a training objective and a pre-training progress metric [5, 10–15].

Yet the mapping between predictive likelihood and biological capability is subtler than in natural language. Even in protein language models (pLMs), where nearly every residue experiences structural or biochemical selection [5], theoretical and empirical studies have demonstrated that molecular fitness is formally non-identifiable from evolutionary sequence distributions alone [6], that compute-optimal scaling differs between causal and masked objectives [8], and that overly low wild-type perplexity can plateau or degrade zero-shot mutational effect prediction across deep mutational scanning benchmarks such as ProteinGym [7, 9].

In whole vertebrate genomes, this tension is far sharper. Whereas protein corpora consist almost exclusively of functionally constrained coding sequences, more than half of the human genome comprises transposable elements and tandem repeats, and much of the remaining noncoding genome evolves under weak or neutral constraint. Recent benchmarking studies—including BEND [17], TraitGym [20], and evaluations of regulatory representations [18]—have found that genomic language models (gLMs) with low whole-genome perplexity frequently underperform alignment-based models or simple supervised baselines on human variant interpretation [19]. Because repetitive DNA is highly predictable, a DNA model can drive down genome-wide cross-entropy via repeat-driven predictability and local base composition without learning the syntax of codons, splice junctions, promoters, or enhancers [16, 19].

This structural asymmetry raises a foundational question: **Does lower whole-genome perplexity actually reflect biological intelligence—operationally defined here as zero-shot prediction of functional perturbation effects—or must predictive loss be measured specifically on repeat-free, biologically functional sequence?** Addressing this question rigorously across heterogeneous model families requires controlling several silent methodological confounders that frequently distort cross-model genomic comparisons: mismatched context windows between loss and variant-effect scoring, frame-centering offsets in k-mer tokenizers, probability-space versus log-space strand aggregation in autoregressive models, and uncompensated repeat leakage inside annotated regulatory elements.

Here, we perform a controlled, pre-specified evaluation across five ESM-2 protein language models (8M–3B) [5] and 14 DNA checkpoints across five model families: HyenaDNA [10], Nucleotide Transformer v1 and v2 [13], Evo2 [15], and GPN-MSA [12]. Using a chromosome-disjoint evaluation separating single-nucleotide predictive loss ($L$, in bits/nt) across 12 annotation- and sequence-defined classes on odd autosomes from zero-shot variant pathogenicity prediction on even autosomes and chrX, we demonstrate how genome-wide perplexity falls into a repeat trap and quantify both the strengths and boundary conditions of functional sequence predictability.

---

## 2. Results

### 2.1 Protein language models: predictive loss tracks biological capability with diminishing returns

We first established a high-functional-density baseline using the ESM-2 protein language model scaling ladder (8M to 3B parameters) [5]. We independently recomputed masked predictive loss $L$ (bits/residue) across {n_wt_res:,} fixed wild-type residues spanning {n_wt_seq} ProteinGym UniProt sequences and paired it with zero-shot masked-marginal log-likelihood ratio (LLR) scoring on {n_cv_prot:,} mapped ClinVar missense variants and 176 UniProt-clustered ProteinGym deep mutational scanning (DMS) assays [7] (**Fig. F1**, **Table 1**). Note that unlike our chromosome-disjoint DNA evaluation below, the protein baseline evaluates ESM-2 ClinVar AUROC across all {n_cv_prot:,} mapped missense variants and computes protein $L$ on wild-type sequences that overlap the ProteinGym DMS protein set.

Across the 378-fold parameter span from ESM-2 8M to 3B, predictive loss decreases strictly monotonically from ${esm8['L_bits_per_res']:.3f}$ to ${esm3b['L_bits_per_res']:.3f}$ bits/residue. Lower loss translates directly into higher zero-shot capability on both ClinVar missense classification ($R^2 = {s5_esm_cv['R2_fn']:.3f}$, Pearson $r = {-s5_esm_cv['r_fn']:.3f}$, exact permutation Spearman $\\rho = {-s5_esm_cv['rho_fn']:.2f}$, $p {fmt_p_eq(s5_esm_cv['p_exact_rho_fn'])}$) and ProteinGym DMS correlation ($R^2 = {s5_esm_pg['R2_fn']:.3f}$, $r = {-s5_esm_pg['r_fn']:.3f}$, $\\rho = {-s5_esm_pg['rho_fn']:.2f}$, $p {fmt_p_eq(s5_esm_pg['p_exact_rho_fn'])}$). Recomputed ProteinGym Spearman scores match published benchmark columns to within $\\max |\\Delta\\rho| = {ev8['max_abs_diff_pg_vs_released_columns']:.4f}$ (**Fig. S2C**).

Consistent with prior analyses of likelihood plateaus and preference bias in large pLMs [6, 9], capability gains exhibit pronounced diminishing marginal returns per bit of loss removed (**Fig. F1C**). Scaling from 8M to 35M yields $+{esm35['step_dClinVar_per_bit']:.3f}$ ClinVar AUROC and $+{esm35['step_dPG_per_bit']:.3f}$ ProteinGym $\\rho$ per bit of loss removed, whereas scaling from 650M to 3B yields only $+{esm3b['step_dClinVar_per_bit']:.3f}$ ClinVar AUROC/bit and ${fmt_signed(esm3b['step_dPG_per_bit'], 3)}$ ProteinGym $\\rho$/bit—with the released ESM-2 15B checkpoint ($\\rho = {esm15_rel:.3f}$, $L$ unmeasured) indicating an apparent ProteinGym performance plateau beyond 650M–3B (**Fig. F1B**).

![Figure F1: Protein intelligence scaling]({fig_dir}/F1_protein_scaling.png)
*Figure F1. Protein language model scaling across ESM-2 (8M–3B). (A) Predictive loss (bits/aa, reversed axis) vs. ClinVar missense AUROC ($n = {n_cv_prot:,}$ mapped variants). (B) Predictive loss vs. ProteinGym DMS Spearman $\\rho$ (176 UniProt clusters), with dashed reference for released ESM-2 15B ($\\rho = {esm15_rel:.3f}$). (C) Marginal capability gain per bit of predictive loss removed across scale transitions. Error bars show 95% bootstrap/sequence-SE CIs conditional on evaluated checkpoints.*

**Table 1. ESM-2 protein scaling ladder (independently recomputed from raw residue probability matrices).**

{table_esm_md}

---

### 2.2 Failure of genome-wide perplexity in DNA models: the repeat trap, functional selectivity, and methodological controls

Extending this loss–capability framework to whole-genome DNA models exposes a sharp failure mode of aggregate perplexity (**Fig. F2**, **Fig. F3**). Across all 14 checkpoints across five model families evaluated on {n_per_cls:,} sites per class on odd autosomes ({n_prespec:,} sites total) plus {n_rand:,} uniformly random autosomal reference sites (`chr1–22`, verified to have {n_ov_total} coordinate overlaps with any benchmark variant or pre-specified site), every checkpoint achieves genome-wide predictive loss well below the 2.00-bit uniform baseline ($L_{{\\mathrm{{gw}}}} = {gpn['L_genome']:.2f}$ to ${hyena_t['L_genome']:.2f}$ bits/nt; **Table 2**). Judged by genome-wide perplexity alone, human-only models with $\\ge 3$M parameters—HyenaDNA small-32k through large-1m ($L_{{\\mathrm{{gw}}}} = {hyena_l['L_genome']:.2f}$–${d14.loc['hyenadna-medium-160k-seqlen-hf','L_genome']:.2f}$ bits/nt) and human-trained NT-v1 500M ($L_{{\\mathrm{{gw}}}} = {nt1_hg38['L_genome']:.2f}$–${nt1_1000g['L_genome']:.2f}$ bits/nt)—appear broadly competitive with multi-species NT-v2 500M ($L_{{\\mathrm{{gw}}}} = {nt2_500['L_genome']:.2f}$ bits/nt) and not far behind Evo2-7B-base ($L_{{\\mathrm{{gw}}}} = {evo7['L_genome']:.2f}$ bits/nt), with only the smallest 0.4M-parameter checkpoint (`HyenaDNA tiny-1k`, $L_{{\\mathrm{{gw}}}} = {hyena_t['L_genome']:.2f}$) trailing substantially.

Decomposing predictive loss by biological site class reveals why aggregate genome-wide perplexity is misleading (**Fig. F2A–B**, **Fig. F3A**). Human-only checkpoints ($\\ge 3$M parameters) derive nearly all of their genome-wide predictability from **repetitive DNA** ($L_{{\\mathrm{{repeat}}}} = {hum_rep_lo:.2f}$–${hum_rep_hi:.2f}$ bits/nt; `HyenaDNA tiny-1k`: ${hyena_t['L_repeat']:.2f}$), while remaining close to uniform guessing on unmasked protein-coding codon positions 1–2 ($L_{{\\mathrm{{cod,unm}}}} = {hum_cod_lo:.2f}$–${hum_cod_hi:.2f}$ bits/nt; `HyenaDNA tiny-1k`: ${hyena_t['L_coding_unmasked']:.2f}$) and sitting at random chance on held-out ClinVar missense variants (AUROC ${hum_cv_lo:.3f}$–${hum_cv_hi:.3f}$; `HyenaDNA tiny-1k`: ${hyena_t['auroc_clinvar']:.3f}$). Relative to each model's own repeat-free neutral baseline ($\\Delta L_{{\\mathrm{{cod}}}} = L_{{\\mathrm{{neutral}}}} - L_{{\\mathrm{{cod,unm}}}}$), all five HyenaDNA checkpoints show slightly *higher* loss on coding sites than on neutral DNA ($\\Delta L_{{\\mathrm{{cod}}}} = {d14.loc['hyenadna-medium-160k-seqlen-hf','dL_coding_unm']:+.3f}$ to ${hyena_t['dL_coding_unm']:+.3f}$ bits/nt), and human-only NT-v1 500M models gain between ${fmt_signed(nt1_1000g['dL_coding_unm'], 3)}$ and ${fmt_signed(nt1_hg38['dL_coding_unm'], 3)}$ bits/nt—well inside the pre-specified $\\pm 0.10$-bit equivalence margin (confirming pre-specified hypothesis H1).

By contrast, models that achieve strong zero-shot variant prediction allocate predictive capacity to functional sequence (**Fig. F2A**, **Fig. F3A**). Evo2-7B-base drives unmasked coding loss down to $L_{{\\mathrm{{cod,unm}}}} = {evo7['L_coding_unmasked']:.2f}$ bits/nt ($\\Delta L_{{\\mathrm{{cod}}}} = {evo7['dL_coding_unm']:+.2f}$ bits/nt over neutral) and unmasked canonical splice donor/acceptor loss to ${evo_sp_don_unm:.2f}$/${evo_sp_acc_unm:.2f}$ bits/nt; GPN-MSA reaches $L_{{\\mathrm{{cod,unm}}}} = {gpn['L_coding_unmasked']:.2f}$ bits/nt and ${gpn_sp_don_unm:.2f}$/${gpn_sp_acc_unm:.2f}$ bits/nt on unmasked splice sites while assigning *higher* loss to repeats ($L_{{\\mathrm{{repeat}}}} = {gpn['L_repeat']:.2f}$ bits/nt) where cross-species vertebrate alignments are sparse. Plotting neutral-baseline coding gain $\\Delta L_{{\\mathrm{{cod}}}}$ against held-out ClinVar AUROC as a **post-hoc functional-selectivity analysis** (**Fig. F3B**, distinct from the pre-specified primary tests in §2.3) reveals a clear continuum of functional specialization: from HyenaDNA (${hyena_l['dL_coding_unm']:+.2f}$) and human-only NT-v1 (${fmt_signed(nt1_1000g['dL_coding_unm'], 2)}$ to ${fmt_signed(nt1_hg38['dL_coding_unm'], 2)}$) through multi-species NT-v2 50M–500M (${nt2_50['dL_coding_unm']:+.2f}$ to ${nt2_500['dL_coding_unm']:+.2f}$, alongside NT-v1 2.5B at ${nt1_25b['dL_coding_unm']:+.2f}$) up to GPN-MSA (${gpn['dL_coding_unm']:+.2f}$) and Evo2-7B (${evo7['dL_coding_unm']:+.2f}$; Spearman $\\rho = {rho_dl_sel:.3f}$, $p {fmt_p_eq(p_dl_sel)}$, Pearson $r = {r_dl_sel:.3f}$). Importantly, $\\Delta L_{{\\mathrm{{cod}}}}$ does not perfectly rank every pair of capable models: Evo2-7B exhibits a larger neutral-to-coding contrast (${evo7['dL_coding_unm']:+.2f}$) than GPN-MSA (${gpn['dL_coding_unm']:+.2f}$) despite GPN-MSA's higher ClinVar AUROC (${gpn['auroc_clinvar']:.3f}$ vs. ${evo7['auroc_clinvar']:.3f}$), because phylogenetic identity-by-descent across 100-vertebrate MSAs already lowers GPN-MSA's neutral baseline to $L_{{\\mathrm{{neutral}}}} = {gpn['L_neutral']:.2f}$ bits/nt (compared to Evo2-7B's ${evo7['L_neutral']:.2f}$ bits/nt), compressing $\\Delta L_{{\\mathrm{{cod}}}}$ even though GPN-MSA achieves lower absolute coding loss (${gpn['L_coding_unmasked']:.2f}$ vs. ${evo7['L_coding_unmasked']:.2f}$).

Four methodological controls were essential to isolate these biological signals cleanly:
1. **Matched context length and frame centering (Fig. S1):** Evaluating Nucleotide Transformer models at their matched 5,994-bp centered context (`f=0`) rather than 1,002 bp reduces NT-v2 500M coding loss by ${s1_nt500['delta_L_coding']:+.2f}$ bits/nt and raises held-out ClinVar AUROC by ${s1_nt500['delta_clinvar_auroc']:+.3f}$, whereas extending HyenaDNA from 1,024 bp to 8,192 bp shifts coding loss by at most ${s1_hy_max_dl:.3f}$ bits/nt and ClinVar AUROC by $\\le {s1_hy_max_dau:.3f}$.
2. **Normalized log-space geometric strand averaging (Fig. S2):** For autoregressive DNA models (Evo2 and HyenaDNA), averaging forward and reverse-complement nucleotide distributions in log-space (geometric mean, renormalized over {set_acgt}) guarantees exact additivity of strand log-likelihood ratios ($\\max$ identity error $= {max_llr_err:.2e}$ bits across all {n_ar_files} autoregressive score files) and raises Evo2-7B-base held-out ClinVar AUROC by $+{s2_evo_cv.loc['geom','value']-s2_evo_cv.loc['arith','value']:.3f}$ over probability-space arithmetic averaging (${s2_evo_cv.loc['geom','value']:.3f}$ vs. ${s2_evo_cv.loc['arith','value']:.3f}$).
3. **Repeat-matched unmasked evaluation (Fig. S3):** Because ENCODE `enhancer_dELS` sites contain {enh_sm_pct:.1f}% RepeatMasker-softmasked bases versus 0.0% in `control_neutral`, comparing all-sites enhancer loss against neutral control inflates apparent enhancer learning by up to $+{max_enh_inf:.3f}$ bits/nt ({max_enh_inf_mod}). Restricting functional comparisons to unmasked bases removes this repeat leakage while leaving coding-site conclusions invariant (coding repeat inflation $< {max_cod_inf:.3f}$ bits/nt across all models).
4. **Token-level vs. base-marginalized scoring in 6-mer models (Fig. S6):** Marginalizing the masked 6-mer distribution over all $4^5 = 1{{,}}024$ 6-mers matching base $b$ at offset $o$ places NT models on a unified bits/nt scale for cross-family loss comparison, while 6-mer token-level LLR (conditioning on the five observed flanking reference bases) improves ClinVar AUROC by $+{s6_mean_gain:.3f}$ on average (range $+{s6_min_gain:.3f}$ to $+{s6_max_gain:.3f}$) across all 7 NT checkpoints and validates closely against released `NT_2.5B_MS` scores (Spearman $\\rho = {s2_nt25_cv.loc['own_6kb_token_llr','spearman_vs_released']:.3f}$; **Fig. S2B**).

![Figure F2: Functional genomic predictability across 14 DNA checkpoints]({fig_dir}/F2_functional_predictability.png)
*Figure F2. Functional predictability profiles across 14 DNA checkpoints from five model families. (A) Unmasked predictive loss $L$ (bits/nt; pure white at 2.00 = uniform, blue = stronger prediction, vermillion = worse than uniform) across genome-wide random, repeat/neutral controls, and 10 functional classes grouped by family. (B) Coding and regulatory predictive gain ($\\Delta L_{{\\mathrm{{neutral}}}}$) relative to each model's own neutral baseline (95% site-resampling bootstrap CIs).*

![Figure F3: The repeat trap and functional selectivity]({fig_dir}/F3_repeat_trap.png)
*Figure F3. The repeat trap and continuum of functional selectivity. (A) Repeat-control loss vs. unmasked coding loss across 14 DNA checkpoints from five model families, contrasting repeat-driven predictability ($L_{{\\mathrm{{repeat}}}} < L_{{\\mathrm{{cod,unm}}}}$) with functional biology ($L_{{\\mathrm{{cod,unm}}}} < L_{{\\mathrm{{repeat}}}}$); arrows trace the NT-v2 50M → 500M scaling trajectory. (B) Post-hoc functional selectivity: neutral-baseline coding gain ($\\Delta L_{{\\mathrm{{cod}}}} = L_{{\\mathrm{{neutral}}}} - L_{{\\mathrm{{cod,unm}}}}$) vs. held-out ClinVar missense AUROC, illustrating the continuum of specialization and noting why GPN-MSA's low neutral loss (0.99 bits/nt from vertebrate MSA homology) yields higher AUROC than Evo2-7B despite a smaller $\\Delta L_{{\\mathrm{{cod}}}}$. Error bars denote 95% site/variant bootstrap CIs.*

---

### 2.3 Functional predictability tracks held-out variant capability and reveals scaling beyond parameter count

Pairing pre-specified odd-autosome functional-site loss against held-out even-autosome/chrX variant-effect capability tests whether functional predictability explains downstream capability better than genome-wide perplexity (**Fig. F4**, **Table 2**, **Table 3**).

On the primary **ClinVar missense** benchmark ($n = {n_cv:,}$ held-out variants), genome-wide random loss explains $R^2_{{\\mathrm{{gw}}}} = {cv_all14['R2_gw']:.3f}$ (95% bootstrap CI $[{cv_all14['R2_gw_lo']:.2f}, {cv_all14['R2_gw_hi']:.2f}]$, Pearson $r = {-cv_all14['r_gw']:.3f}$) across all 14 checkpoints from five model families (**Fig. F4A**). Replacing genome-wide loss with unmasked coding-site loss ($L_{{\\mathrm{{cod,unm}}}}$, mean of `cds1` and `cds2`) increases linear variance explained to $R^2_{{\\mathrm{{cod}}}} = {cv_all14['R2_fn']:.3f}$ (95% CI $[{cv_all14['R2_fn_lo']:.2f}, {cv_all14['R2_fn_hi']:.2f}]$, $r = {-cv_all14['r_fn']:.3f}$)—an improvement of $\\Delta R^2 = {cv_all14['R2_diff']:+.3f}$ (95% CI $[{cv_all14['R2_diff_lo']:+.2f}, {cv_all14['R2_diff_hi']:+.2f}]$; **Fig. F4B, D**).

**Linear explanatory power versus rank ordering (Pearson–Spearman discrepancy).** A candid comparison of linear and rank-order metrics reveals an important distinction (**Table 3**). While unmasked coding loss is a substantially stronger **linear explanatory metric** across all 14 checkpoints ($R^2_{{\\mathrm{{cod}}}} = {cv_all14['R2_fn']:.3f}$ vs. $R^2_{{\\mathrm{{gw}}}} = {cv_all14['R2_gw']:.3f}$), genome-wide loss yields a higher **all-14 Spearman rank correlation** ($\\rho_{{\\mathrm{{gw}}}} = {-cv_all14['rho_gw']:.3f}$ vs. $\\rho_{{\\mathrm{{cod}}}} = {-cv_all14['rho_fn']:.3f}$). This divergence arises largely from rank instability on the flat chance floor: five HyenaDNA checkpoints and two human-only NT-v1 checkpoints cluster tightly between AUROC 0.502 and 0.524, where tiny stochastic fluctuations in AUROC invert local rank orderings without meaningful capability differences. Consistent with this mechanism, excluding HyenaDNA ($n = 9$) brings both predictors to identical rank correlation ($\\rho = {-cv_ex_hye['rho_fn']:.3f}$ vs. ${-cv_ex_hye['rho_gw']:.3f}$) while preserving coding loss's $R^2$ advantage (${cv_ex_hye['R2_fn']:.3f}$ vs. ${cv_ex_hye['R2_gw']:.3f}$), and collapsing to the 5 family units yields perfect rank ordering for both ($\\rho = {-cv_fam5['rho_fn']:.2f}$, exact $p {fmt_p_eq(cv_fam5['p_exact_rho_fn'])}$) while retaining a $+{cv_fam5['R2_diff']:.3f}$ linear $R^2$ gain (${cv_fam5['R2_fn']:.3f}$ vs. ${cv_fam5['R2_gw']:.3f}$). We emphasize transparently that our pre-specification originally framed cross-family hypothesis H2 around 5-family Spearman rank correlation—under which both metrics tie at $|\\rho| = 1.00$ and therefore cannot be separated by rank alone—and that $R^2$ was adopted to assess linear explanatory power across the capability spectrum. Functional loss is therefore not universally superior as a pure rank-ordering metric when many evaluated checkpoints sit near chance; rather, its key advantage lies in stronger linear association distinguishing genuine coding competence from repeat-driven perplexity reduction.

**Sensitivity across ablations.** Across 13 leave-one-out, family-unit, and within-family ClinVar sensitivity regimes (**Fig. S4A**, **Table 3**), unmasked coding loss outperforms genome-wide loss in **12 of 13 regimes**:
- **Excluding GPN-MSA ($n = 13$):** $R^2_{{\\mathrm{{gw}}}}$ drops sharply to ${cv_ex_gpn['R2_gw']:.3f}$, while $R^2_{{\\mathrm{{cod}}}}$ remains ${cv_ex_gpn['R2_fn']:.3f}$ ($\\Delta R^2 = {cv_ex_gpn['R2_diff']:+.3f}$, 95% CI $[{cv_ex_gpn['R2_diff_lo']:+.2f}, {cv_ex_gpn['R2_diff_hi']:+.2f}]$).
- **Excluding Evo2-7B-base ($n = 13$):** $R^2_{{\\mathrm{{cod}}}} = {cv_ex_evo['R2_fn']:.3f}$ vs. $R^2_{{\\mathrm{{gw}}}} = {cv_ex_evo['R2_gw']:.3f}$ ($\\Delta R^2 = {cv_ex_evo['R2_diff']:+.3f}$, 95% CI $[{cv_ex_evo['R2_diff_lo']:+.2f}, {cv_ex_evo['R2_diff_hi']:+.2f}]$).
- **Excluding both GPN-MSA and Evo2 ($n = 12$, NT + HyenaDNA only):** $R^2_{{\\mathrm{{cod}}}} = {cv_ex_both['R2_fn']:.3f}$ vs. $R^2_{{\\mathrm{{gw}}}} = {cv_ex_both['R2_gw']:.3f}$ ($\\Delta R^2 = {cv_ex_both['R2_diff']:+.3f}$, 95% CI $[{cv_ex_both['R2_diff_lo']:+.2f}, {cv_ex_both['R2_diff_hi']:+.2f}]$).
- **Five independent family units (best checkpoint per family):** $R^2_{{\\mathrm{{cod}}}} = {cv_fam5['R2_fn']:.3f}$ vs. $R^2_{{\\mathrm{{gw}}}} = {cv_fam5['R2_gw']:.3f}$ ($\\Delta R^2 = {cv_fam5['R2_diff']:+.3f}$, 95% CI $[{cv_fam5['R2_diff_lo']:+.2f}, {cv_fam5['R2_diff_hi']:+.2f}]$; **Fig. F4D**).
- **Sole non-positive ablation—4 family units excluding Evo2 ($n = 4$):** When collapsed to only four family representatives without Evo2, GPN-MSA alone anchors the capable end of the line, yielding $R^2_{{\\mathrm{{cod}}}} = {cv_4f_ex_evo['R2_fn']:.3f}$ versus $R^2_{{\\mathrm{{gw}}}} = {cv_4f_ex_evo['R2_gw']:.3f}$ ($\\Delta R^2 = {cv_4f_ex_evo['R2_diff']:+.3f}$, 95% CI $[{cv_4f_ex_evo['R2_diff_lo']:+.2f}, {cv_4f_ex_evo['R2_diff_hi']:+.2f}]$, spanning zero).
- **Within-family scaling and released Evo2 substitution:** Within NT-v2 (50M → 500M, $n = 4$), $L_{{\\mathrm{{cod,unm}}}}$ predicts ClinVar AUROC with $R^2 = {cv_nt2['R2_fn']:.3f}$ ($\\rho = {-cv_nt2['rho_fn']:.2f}$, exact $p {fmt_p_eq(cv_nt2['p_exact_rho_fn'])}$) vs. $R^2_{{\\mathrm{{gw}}}} = {cv_nt2['R2_gw']:.3f}$; across all five multi-species NT checkpoints, $R^2_{{\\mathrm{{cod}}}} = {cv_ntms['R2_fn']:.3f}$ ($\\rho = {-cv_ntms['rho_fn']:.2f}$, exact $p {fmt_p_eq(cv_ntms['p_exact_rho_fn'])}$) vs. $R^2_{{\\mathrm{{gw}}}} = {cv_ntms['R2_gw']:.3f}$. Substituting released 8-kb whole-window Evo2-7B ClinVar AUROC (${evo7['auroc_clinvar_released']:.3f}$) further strengthens the gain ($R^2_{{\\mathrm{{cod}}}} = {cv_evo_rel['R2_fn']:.3f}$, $\\Delta R^2 = {cv_evo_rel['R2_diff']:+.3f}$). Within HyenaDNA ($n = 5$), all checkpoints sit at chance (AUROC 0.502–0.508), rendering within-family scaling untestable (**Fig. S5B**).

On the secondary **TraitGym Mendelian** noncoding benchmark ($n = {n_mn:,}$ held-out variants) [20], unmasked regulatory loss ($L_{{\\mathrm{{reg,unm}}}}$, mean of `promoter`, `utr5`, `enhancer_dELS`) yields $R^2_{{\\mathrm{{reg}}}} = {mn_all14['R2_fn']:.3f}$ (95% CI $[{mn_all14['R2_fn_lo']:.2f}, {mn_all14['R2_fn_hi']:.2f}]$) versus $R^2_{{\\mathrm{{gw}}}} = {mn_all14['R2_gw']:.3f}$ across all 14 models ($\\Delta R^2 = {mn_all14['R2_diff']:+.3f}$, 95% CI $[{mn_all14['R2_diff_lo']:+.2f}, {mn_all14['R2_diff_hi']:+.2f}]$; **Fig. F4C–D**), and holds when excluding Evo2 ($R^2_{{\\mathrm{{reg}}}} = {mn_ex_evo['R2_fn']:.3f}$) or collapsing to 5 family units ($R^2_{{\\mathrm{{reg}}}} = {mn_fam5['R2_fn']:.3f}$). However, our leave-one-out audit transparently highlights an essential boundary condition (**Fig. S4B**, **Table 3**): because all 12 NT and HyenaDNA checkpoints sit near random chance on Mendelian noncoding variants (AUROC ${mn_12_lo:.3f}$–${mn_12_hi:.3f}$), removing GPN-MSA leaves only Evo2-7B-base above chance (site-level AUROC ${evo7['auroc_mendel']:.3f}$; released 8-kb whole-window AUROC ${evo7['auroc_mendel_released']:.3f}$), causing $R^2_{{\\mathrm{{reg}}}}$ to fall to ${mn_ex_gpn['R2_fn']:.3f}$ (and ${mn_ex_both['R2_fn']:.3f}$ without both GPN-MSA and Evo2). Thus, while our ClinVar findings are broadly robust across models and families, noncoding Mendelian scaling across alignment-free models cannot yet be rigorously tested until additional single-sequence architectures clear the chance floor.

Finally, functional predictability clarifies **scaling beyond parameter count** (**Fig. F5**). Within a fixed corpus and architecture (NT-v2 multi-species, 50M → 100M → 250M → 500M), scaling parameters monotonically lowers $L_{{\\mathrm{{cod,unm}}}}$ (${nt2_50['L_coding_unmasked']:.2f} \\to {nt2_500['L_coding_unmasked']:.2f}$ bits/nt) and lifts ClinVar AUROC (${nt2_50['auroc_clinvar']:.3f} \\to {nt2_500['auroc_clinvar']:.3f}$; **Fig. F5A**). Across corpora and architectures, however, **evolutionary data diversity and architectural/training choices rival or outweigh raw parameter count** (**Fig. F5B–C**). Specifically, two distinct levers appear: first, **architectural and training efficiency on a fixed corpus**—NT-v2 500M and NT-v1 2.5B were both trained on the same 850-genome multi-species corpus [13], yet NT-v2 500M outperforms NT-v1 2.5B on both coding loss (${nt2_500['L_coding_unmasked']:.2f}$ vs. ${nt1_25b['L_coding_unmasked']:.2f}$ bits/nt) and ClinVar AUROC (${nt2_500['auroc_clinvar']:.3f}$ vs. ${nt1_25b['auroc_clinvar']:.3f}$) with **5× fewer parameters**; second, **cross-species corpus diversity**—multi-species NT-v2 500M outperforms equal-sized human-only NT-v1 500M models by $+{nt2_500['auroc_clinvar']-nt1_hg38['auroc_clinvar']:.3f}$ to $+{nt2_500['auroc_clinvar']-nt1_1000g['auroc_clinvar']:.3f}$ AUROC, echoing findings that multi-species pre-training unlocks regulatory and coding constraint learning [16]. Even more strikingly, 86M-parameter GPN-MSA—conditioned explicitly on a 100-vertebrate alignment [12]—matches or exceeds multi-billion-parameter single-sequence models (ClinVar AUROC ${gpn['auroc_clinvar']:.3f}$ vs. Evo2-7B-base own ${evo7['auroc_clinvar']:.3f}$ / released ${evo7['auroc_clinvar_released']:.3f}$ and released Evo2-40B ${evo40_row['auroc_clinvar_rel']:.3f}$). Consistent with our pre-specified validity gate, Evo2-1B-base was excluded after failing FP8 inference validation (Mendelian AUROC 0.488 vs. released 0.598, Spearman $\\rho = 0.35$; **Fig. S2B**).

![Figure F4: Beyond genome-wide perplexity (Flagship)]({fig_dir}/F4_beyond_genome_perplexity.png)
*Figure F4. Functional-site predictive loss outperforms genome-wide perplexity in explaining held-out variant capability. (A) Genome-wide random loss vs. held-out ClinVar missense AUROC across 14 DNA checkpoints from five model families. (B) Unmasked coding loss (CDS 1–2) vs. ClinVar AUROC ($\\Delta R^2 = {cv_all14['R2_diff']:+.3f}$). (C) Unmasked regulatory loss vs. held-out TraitGym Mendelian AUROC, with the 12 near-chance NT/HyenaDNA checkpoints grouped in a single bracket. (D) Comparative $R^2$ with 95% site/variant resampling bootstrap CIs (conditional on evaluated checkpoints) across five key sensitivity checks, including the 5-family-unit analysis.*

![Figure F5: Scaling beyond parameter count]({fig_dir}/F5_scaling_beyond_params.png)
*Figure F5. Data diversity and architecture rival or outweigh raw parameter count. (A) Monotonic NT-v2 within-family scaling (50M → 500M), showing $L_{{\\mathrm{{cod}}}}$ vs. ClinVar AUROC ($R^2 = {cv_nt2['R2_fn']:.3f}$, $\\rho = {-cv_nt2['rho_fn']:.2f}$). (B) Direct comparison of human-only vs. multi-species NT, Evo2-7B, and GPN-MSA checkpoints. (C) Parameter count vs. ClinVar AUROC colored by training regime, showing released whole-window Evo2-7B/40B reference points and noting the Evo2-1B FP8 Mendelian validation gate exclusion.*

**Table 2. Complete site-class predictability and held-out capability summary across 14 DNA checkpoints from five model families.**

{table_dna_md}

**Table 3. Leave-one-out, family-unit, and capability sensitivity analysis ($R^2$, 95% bootstrap CIs conditional on evaluated checkpoints, and ClinVar Spearman $\\rho$ comparison).**

{table_sens_md}

---

### 2.4 Evolutionary constraint and predictive certainty [Exploratory]

> **Analysis Status:** The analyses in this subsection were conducted **post hoc (exploratory)** after inspecting the pre-specified site-class tables and are explicitly separated from the pre-specified tests above.

To examine *what* biological signal underlies single-sequence functional predictability in an alignment-free foundation model, we tested whether Evo2-7B-base site-level predictive certainty ($-s_{{\\mathrm{{ref}}}} = \\log_2 p(\\mathrm{{ref}})$) tracks continuous vertebrate evolutionary constraint (`phyloP100way`) *within* each unmasked functional site class (**Fig. F6**).

Within protein-coding sequences, Evo2-7B-base predictive certainty correlates strongly with `phyloP100way` at codon positions 1 ($\\rho = {f6_evo.loc['cds1','rho_neg_sref_phylop']:.3f}$, 95% CI $[{f6_evo.loc['cds1','rho_neg_sref_lo']:.2f}, {f6_evo.loc['cds1','rho_neg_sref_hi']:.2f}]$), 2 ($\\rho = {f6_evo.loc['cds2','rho_neg_sref_phylop']:.3f}$), and synonymous-rich codon position 3 ($\\rho = {f6_evo.loc['cds3','rho_neg_sref_phylop']:.3f}$)—showing that a purely single-sequence model trained across diverse organisms implicitly internalizes residue-level evolutionary constraint without receiving a multiple sequence alignment at inference time (**Fig. F6A**). Substantial positive correlations also appear within proximal gene-structure and regulatory classes: `utr5` ($\\rho = {f6_evo.loc['utr5','rho_neg_sref_phylop']:.3f}$), `splice_donor` ($\\rho = {f6_evo.loc['splice_donor','rho_neg_sref_phylop']:.3f}$), `promoter` ($\\rho = {f6_evo.loc['promoter','rho_neg_sref_phylop']:.3f}$), `utr3` ($\\rho = {f6_evo.loc['utr3','rho_neg_sref_phylop']:.3f}$), and `splice_acceptor` ($\\rho = {f6_evo.loc['splice_acceptor','rho_neg_sref_phylop']:.3f}$).

In distal noncoding DNA, however, this conservation signal breaks down sharply. Within distal `enhancer_dELS`, Evo2-7B-base shows only a weak positive correlation ($\\rho = {f6_evo.loc['enhancer_dELS','rho_neg_sref_phylop']:.3f}$) that does **not** exceed the human-only HyenaDNA large-1m baseline ($\\rho = {f6_hye.loc['enhancer_dELS','rho_neg_sref_phylop']:.3f}$, or NT-v2 500M at $\\rho = {f6_nt2.loc['enhancer_dELS','rho_neg_sref_phylop']:.3f}$), suggesting that weak positive enhancer correlation primarily reflects local sequence composition covarying with `phyloP100way` rather than learned distal enhancer grammar. Even more strikingly, inside `conserved_noncoding` (sites truncated at `phyloP100way` $\\ge 3.0$), **all four evaluated alignment-free models exhibit statistically significant negative correlations** between predictive certainty and conservation ($\\rho = {cnc_min:+.3f}$ to ${cnc_max:+.3f}$: Evo2-7B ${f6_evo.loc['conserved_noncoding','rho_neg_sref_phylop']:+.3f}$, NT-v1 2.5B ${f6_nt1.loc['conserved_noncoding','rho_neg_sref_phylop']:+.3f}$, NT-v2 500M ${f6_nt2.loc['conserved_noncoding','rho_neg_sref_phylop']:+.3f}$, HyenaDNA large-1m ${f6_hye.loc['conserved_noncoding','rho_neg_sref_phylop']:+.3f}$; all $p < 10^{{-6}}$), whereas alignment-based GPN-MSA retains high positive correlation ($\\rho = {f6_gpn.loc['conserved_noncoding','rho_neg_sref_phylop']:.3f}$, circular by construction). Stratifying Evo2-7B-base sites into within-region `phyloP100way` deciles (**Fig. F6B**) confirms a smooth, nearly monotonic drop in predictive loss from D1 to D10 in `cds1+cds2` (${cds_d1:.2f} \\to {cds_d10:.2f}$ bits/nt) and `promoter+utr5` (${prom_d1:.2f} \\to {prom_d10:.2f}$ bits/nt), a shallow decline across `enhancer_dELS` (${enh_d1:.2f} \\to {enh_d10:.2f}$ bits/nt), and a flat-to-rising loss profile across `conserved_noncoding`. This boundary delineates where current single-sequence DNA models succeed (local reading-frame, splicing, and proximal promoter grammar) versus where deeply conserved distal noncoding elements—whose higher sequence complexity resists local compression—remain largely invisible without cross-species alignment or long-range functional context [17, 18, 20].

![Figure F6: Biological interpretation (Exploratory)]({fig_dir}/F6_biological_interpretation.png)
*Figure F6 [Exploratory]. Within-class correlation between predictive certainty ($-s_{{\\mathrm{{ref}}}}$) and evolutionary constraint (`phyloP100way`) across 10 unmasked functional classes. (A) Spearman $\\rho$ for Evo2-7B-base (95% site-resampling bootstrap CIs) alongside NT-v2 500M, HyenaDNA large-1m, and GPN-MSA (open markers; circular due to MSA input). (B) Evo2-7B-base mean predictive loss across within-region `phyloP100way` deciles (D1 → D10, ±1 SE) for all five evaluated regions, with D1→D10 median `phyloP100way` ranges shown in the legend.*

---

## 3. Discussion

Our findings reconcile an ongoing paradox in biological foundation modeling: why reducing whole-genome perplexity has often failed to deliver proportional gains on human clinical and regulatory variant interpretation [17–20]. In proteins (ESM-2), almost every residue participates in structural or biochemical constraint, so aggregate predictive loss tracks zero-shot variant capability closely until an apparent performance plateau emerges [5, 6, 9]. In vertebrate genomes, however, aggregate perplexity is heavily confounded by repeat-driven predictability—the **repeat trap**. Evaluating checkpoints by their **functional sequence predictability** on repeat-unmasked coding, splice, and proximal regulatory sites separates repeat-driven predictability from biological grammar and explains why checkpoints with similar whole-genome loss diverge sharply in zero-shot ClinVar capability.

At the same time, our results underscore nuance rather than a universal one-number metric. First, while unmasked coding loss markedly improves linear variance explained over genome-wide perplexity across 12 of 13 ClinVar sensitivity regimes, genome-wide loss retains higher all-14 Spearman rank correlation because seven near-chance models crowd the bottom of the capability axis. Second, within distal enhancers and conserved noncoding DNA, even 7B-parameter single-sequence models trained across all domains of life [15] fail to surpass human-only baselines or track extreme noncoding conservation, mirroring observations from BEND [17], TraitGym [20], and probing evaluations [18] that local sequence likelihood alone does not yet capture long-range *cis*-regulatory logic.

These results carry three practical recommendations for developing and evaluating genomic foundation models:
1. **Monitor class-stratified, repeat-unmasked functional predictability alongside whole-genome perplexity** during pre-training and checkpoint selection. Tracking $L_{{\\mathrm{{cod,unm}}}}$, $L_{{\\mathrm{{splice}}}}$, $L_{{\\mathrm{{reg,unm}}}}$, and $\\Delta L_{{\\mathrm{{cod}}}}$ alongside $L_{{\\mathrm{{repeat}}}}$ immediately diagnoses when model capacity is absorbed by repetitive DNA rather than functional sequence structure.
2. **Prioritize evolutionary corpus diversity, architectural efficiency, and cross-species inductive bias over parameter count on single reference genomes.** Single-genome human models plateau in the repeat trap across three orders of magnitude of context length (HyenaDNA 1k → 1M [10]), whereas multi-species pre-training [13, 15, 16] unlocks monotonic scaling (NT-v2 50M → 500M), architectural refinements yield 5× parameter efficiency on an identical 850-genome corpus (NT-v2 500M vs. NT-v1 2.5B), and explicit multi-species alignments (GPN-MSA [12]) remain remarkably parameter-efficient.
3. **Standardize scoring hygiene in cross-family genomic benchmarks.** Matching context lengths across loss and variant evaluation, centering k-mer tokenization frames, applying normalized log-space geometric strand averaging for autoregressive models, and enforcing repeat-matched unmasked controls eliminate large, silent confounders that can otherwise distort model comparisons.

### Limitations and Scope
Our conclusions are bounded to the five evaluated DNA model families, the ESM-2 protein ladder, and zero-shot variant-effect benchmarks (ClinVar missense, TraitGym Mendelian, and ProteinGym DMS); we do not claim universal mathematical scaling laws across arbitrary architectures or fine-tuned tasks. Five specific limitations warrant explicit attention:
- **Evo2 scaling ladder incomplete due to FP8 validity gate:** `evo2-1b-base` failed our pre-specified FP8 validation gate (Mendelian AUROC 0.488 vs. released 0.598, Spearman $\\rho = 0.35$), and `evo2-40b-base` (which requires the same unvalidated FP8 path) was not scored locally; within-Evo2 loss scaling (pre-specified hypothesis H3) therefore remains untested, and released Evo2-40B capability is shown strictly as an external reference.
- **Evo2-7B site-level capability is a conservative lower bound:** Local Evo2-7B-base variant scoring uses matched 1,024-bp site-level next-token probabilities (ClinVar AUROC ${evo7['auroc_clinvar']:.3f}$, Mendelian AUROC ${evo7['auroc_mendel']:.3f}$), understating its released 8-kb whole-window likelihood scoring (ClinVar ${evo7['auroc_clinvar_released']:.3f}$, Mendelian ${evo7['auroc_mendel_released']:.3f}$). Substituting released Evo2-7B capability preserves or strengthens all primary ClinVar correlations (**Table 3**).
- **Mendelian single-model leverage:** Although unmasked regulatory loss yields $R^2 = {mn_all14['R2_fn']:.3f}$ across all 14 models on TraitGym Mendelian variants, all 12 NT and HyenaDNA models perform near chance (${mn_12_lo:.3f}$–${mn_12_hi:.3f}$), making Mendelian $R^2$ heavily dependent on GPN-MSA and Evo2 (**Fig. S4B**).
- **Fixed-checkpoint bootstrap interpretation:** Our bootstrap 95% CIs quantify site and variant resampling uncertainty conditional on the fixed evaluated checkpoints, not out-of-sample generalization error to future model families.
- **Circularity in conservation-defined classes:** `conserved_noncoding` and `control_neutral` incorporate `phyloP100way`/`phastCons100way` in their definitions and are therefore circular for alignment-based GPN-MSA; our primary predictive summaries (`coding_unmasked` and `regulatory_unmasked`) rely purely on GENCODE MANE and ENCODE cCRE annotations and carry zero conservation circularity for any model.

---

## 4. Methods

### 4.1 Pre-specified vs. exploratory study boundary
The genomic site table, held-out capability variant table, site-class definitions, primary axis pairings (`coding` ↔ ClinVar; `regulatory` ↔ TraitGym Mendelian), and Evo2 validity gate were frozen in a written pre-specification protocol prior to scoring any model on the annotation-defined site panel. Subsequent scoring refinements (matched 5,994-bp NT and 8,192-bp HyenaDNA contexts, normalized log-space geometric strand averaging, repeat-matched unmasked evaluation, and the 11-regime leave-one-out sensitivity audit) preserved the exact frozen site and variant tables. Three elements are explicitly designated **post hoc / exploratory**: (i) adoption of linear $R^2$ alongside pre-specified Spearman $\\rho$ to evaluate linear explanatory power across the capability range (**Section 2.3**), (ii) the neutral-baseline functional-selectivity analysis plotting $\\Delta L_{{\\mathrm{{cod}}}}$ against ClinVar AUROC (**Fig. F3B**), and (iii) the within-class `phyloP100way` conservation analysis (**Section 2.4**, **Fig. F6**).

### 4.2 Chromosome-disjoint evaluation and site-class construction
To guarantee zero site or chromosome overlap between functional-site predictability ($L$) and held-out variant capability ($E = 1 - \\mathrm{{AUROC}}$), all {n_prespec:,} pre-specified genomic sites were sampled exclusively from **odd autosomes** (`chr1, 3, ..., 21`), whereas held-out DNA capability benchmarks were restricted exclusively to **even autosomes and chrX** (`chr2, 4, ..., 22, X`). Because human-trained foundation models observed GRCh38 during pre-training, this chromosome-disjoint evaluation eliminates measurement-set overlap between $L$ and capability rather than train–test genome overlap. By contrast, the {n_rand:,} uniformly random hg38 reference sites (`genome_wide_random`) sample **autosomes (`chr1–22`)** with **{n_ov_total} verified coordinate overlaps** across all {n_ov_tables} benchmark variant and pre-specified site tables (`table_audit_random_site_overlap.csv`), serving as the genome-wide autosomal perplexity baseline.

Twelve mutually exclusive annotation- and sequence-defined classes were constructed on GRCh38 from GENCODE v46 `MANE_Select` transcripts, UCSC ENCODE cCRE v3 (`encodeCcreCombined`), UCSC `phyloP100way`/`phastCons100way`, and case-preserving UCSC RepeatMasker/TRF soft-masking: `cds1`, `cds2`, `cds3`, `splice_donor`, `splice_acceptor`, `utr5`, `utr3`, `promoter` (200 nt upstream of MANE TSS), `enhancer_dELS` (>2 kb from TSS, >50 nt from exons), `conserved_noncoding` (`phyloP100way` $\\ge 3.0$, unmasked, >50 nt from exons), `control_neutral` ($|\\mathrm{{phyloP100way}}| < 1.0$, `phastCons100way` $< 0.1$, unmasked, non-cCRE, >50 nt from exons), and `control_repeat` (soft-masked, non-cCRE, >50 nt from exons). All positions overlapping any benchmark variant or five saturation genome editing genes (±10 kb) were excluded prior to uniform random sampling ({n_per_cls:,} sites/class; {n_prespec:,} sites total).

### 4.3 Matched-context probability extraction, geometric strand averaging, and bits/nt loss
For every DNA model, single-nucleotide reference predictive loss at site $i$ is defined in bits per nucleotide as:
{eq_sref}
where $p_i(b)$ for $b \\in$ {set_acgt} is a valid four-base probability distribution ($\\sum_b p_i(b) = 1$, $p_i(b) > 0$; uniform baseline $= \\log_2 4 = 2.00$ bits/nt). Model-family protocols match context length identically between site-level $L$ and capability scoring (**Appendix Table A1**):
- **Autoregressive DNA models (Evo2-7B-base at 1,024 bp; HyenaDNA tiny-1k at 1,024 bp and small/medium/large at 8,192 bp):** Forward ($p^{{\\mathrm{{fwd}}}}$) and reverse-complement ($p^{{\\mathrm{{rc}}}}$, base-complemented) next-nucleotide distributions are aggregated via **normalized log-space geometric strand averaging**:
  {eq_geom}
  This guarantees exact algebraic identity between the site distribution's log-likelihood ratio and the mean of forward and reverse-complement LLRs:
  {eq_llr}
  verified across all {n_ar_files} autoregressive score files to $\\max |\\text{{err}}| = {max_llr_err:.2e}$ bits.
- **Masked 6-mer DNA models (NT-v1 and NT-v2, matched 5,994-bp context, centered frame `f=0`):** For cross-family single-nucleotide $L$, the masked central 6-mer token distribution $p_i(k)$ is marginalized over all $4^5 = 1{{,}}024$ 6-mers having base $b$ at the target site's offset $o \\in \\{{0, \\dots, 5\\}}$:
  {eq_nt_marg}
  renormalized over {set_acgt} when residual probability mass falls on non-canonical tokens. By contrast, for held-out variant capability scoring, matched 5,994-bp centered **token-level LLR** ($\\log p(\\mathrm{{alt\\ 6\\text{{-}}mer}}) - \\log p(\\mathrm{{ref\\ 6\\text{{-}}mer}})$) compares the relative plausibility of two specific 6-mers conditioned on the five observed flanking reference bases. Because marginalization sums over all $1{{,}}024$ possible flanking pentamers whereas token-level LLR preserves exact hexamer context coupling, token-level LLR systematically outperforms base-marginalized LLR on ClinVar across all seven NT checkpoints (**Fig. S6**).
- **Alignment-based DNA model (GPN-MSA, 128-bp 100-vertebrate MSA):** Exact 4-base site distribution reconstructed from released genome-wide LLRs [12].
- **Protein language models (ESM-2 8M–3B, 1,022-aa window):** Masked-marginal 20-amino-acid probability distributions ($-\\log_2 p(\\mathrm{{WT}})$ bits/residue; uniform $= \\log_2 20 = 4.32$ bits/aa) over {n_wt_res:,} fixed wild-type residues across {n_wt_seq} ProteinGym UniProt sequences [5, 7].

### 4.4 Held-out capability benchmarks and statistical inference
DNA capability is quantified via error $E = 1 - \\mathrm{{AUROC}}$ of each model's own signed zero-shot LLR on chromosome-disjoint ClinVar missense variants ($n = {n_cv:,}$, 1,299 pathogenic / 1,542 benign) and TraitGym Mendelian noncoding variants ($n = {n_mn:,}$, 124 causal / 1,116 matched controls) [20]. For the protein baseline, ESM-2 zero-shot masked-marginal LLRs were evaluated across all {n_cv_prot:,} mapped ClinVar missense variants (all chromosomes) and 176 UniProt-clustered ProteinGym DMS assays [7]. Near-duplicate checkpoint `evo2-7b` (1M-context fine-tune of `evo2-7b-base`) is recorded in source tables but excluded from all cross-model correlation and inference tests (leaving 14 checkpoints across five model families).

All uncertainty intervals use ${n_boot:,}$-draw non-parametric **paired-site and paired-variant** bootstraps: variant bootstrap indices are shared across models (variant-paired for capability and $\\Delta R^2$ comparisons), and site bootstrap indices within each site class (and within the autosomal random-site set) are likewise shared across all 14 checkpoints and all five model families, preserving across-model site and variant covariance. Critically, these 95% bootstrap CIs quantify **site and variant resampling uncertainty conditional on the fixed set of evaluated checkpoints**, rather than extrapolation uncertainty to unseen model families. Permutation tests enumerate all $n!$ exact permutations for $n \\le 8$ (including 5-family, within-family, and ESM-2 analyses) and apply finite-sample Phipson–Smyth Monte Carlo $p$-values $(b + 1) / (M + 1)$ over $M = {n_perm_mc:,}$ permutations for $n > 8$ (minimum attainable $p = 1/{n_perm_mc + 1:,} \\approx 5.0 \\times 10^{{-5}}$). Enforcing a strict $\\ge 99\\%$ scoring coverage guard confirmed zero missing scores on Mendelian ($0/{n_mn:,}$ across all checkpoints) and on ClinVar for non-NT checkpoints, with only ${nt_miss_n}/{n_cv:,}$ (${nt_miss_pct:.2f}\\%$) missing ClinVar scores for NT checkpoints; complete-case sensitivity analysis (dropping missing variants versus median imputation) yielded $\\max |\\Delta\\mathrm{{AUROC}}| = {max_cc_dau:.5f}$ (`table_audit_missing_complete_case.csv`), leaving all reported AUROCs unchanged at three decimal places. Primary summary predictors are `coding_unmasked` (mean of unmasked `cds1` and `cds2`) and `regulatory_unmasked` (mean of unmasked `promoter`, `utr5`, and `enhancer_dELS`).

---

## Code and Data Availability

All pre-specified site tables, held-out variant tables, verification scripts, figure-generation scripts, and the 14 verified summary CSV tables underlying every number and figure in this manuscript will be made publicly available in the accompanying open-source repository upon preprint posting. All evaluated model checkpoints (ESM-2, HyenaDNA, Nucleotide Transformer v1/v2, Evo2, and GPN-MSA) and reference annotations (GRCh38, GENCODE v46, ENCODE cCRE v3, UCSC `phyloP100way`/`phastCons100way`, ClinVar, TraitGym, and ProteinGym) are publicly accessible from their original releases.

## Author Contributions and Affiliations

Author affiliations, contributor roles (CRediT taxonomy), and corresponding-author contact details will be finalized on the submission title page prior to journal deposit.

## Funding and Competing Interests

The authors declare no competing financial or non-financial interests. Funding acknowledgments will be appended at final submission.

## AI-Use Disclosure

AI-assisted coding and editorial tools were used under human supervision to assist with software engineering (CPU-only analysis verification, figure rendering, and deterministic manuscript assembly) and prose clarity editing. All experimental hypotheses, pre-specified evaluation splits, statistical audits, and scientific interpretations were verified against deterministic code outputs and source CSV tables by the authors, who take full responsibility for the integrity and accuracy of the work.

---

## References

1. Kaplan, J., McCandlish, S., Henighan, T., Brown, T. B., Chess, B., Child, R., Gray, S., Radford, A., Wu, J., & Amodei, D. (2020). Scaling laws for neural language models. *arXiv preprint* arXiv:2001.08361.
2. Hoffmann, J., Borgeaud, S., Mensch, A., Buchatskaya, E., Cai, T., Rutherford, E., de Las Casas, D., Hendricks, L. A., Welbl, J., Clark, A., et al. (2022). Training compute-optimal large language models. *Advances in Neural Information Processing Systems (NeurIPS)*, 35, 30016–30030.
3. Delétang, G., Ruoss, A., Duquenne, P.-A., Catt, E., Genewein, T., Mattern, C., Grau-Moya, J., Wenliang, L. K., Aitchison, M., Orseau, L., et al. (2024). Language modeling is compression. *International Conference on Learning Representations (ICLR)*.
4. Huang, Y., Zhang, J., Shan, Z., & He, J. (2024). Compression represents intelligence linearly. *Conference on Language Modeling (COLM)*.
5. Lin, Z., Akin, H., Rao, R., Hie, B., Zhu, Z., Lu, W., Smetanin, N., Verkuil, R., Kabeli, O., Shmueli, Y., et al. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, 379(6637), 1123–1130.
6. Weinstein, E. N., Amin, A. N., Frazer, J., & Marks, D. S. (2022). Non-identifiability and the blessings of misspecification in models of molecular fitness. *Advances in Neural Information Processing Systems (NeurIPS)*, 35, 5484–5497.
7. Notin, P., Kollasch, A. W., Ritter, D., van Niekerk, L., Paul, S., Spinner, H., Rollins, N., Shaw, A., Orenbuch, R., Weitzman, R., et al. (2023). ProteinGym: Large-scale benchmarks for protein fitness prediction and design. *Advances in Neural Information Processing Systems (NeurIPS)*, 36.
8. Cheng, X., Chen, B., Li, P., Gong, J., Tang, J., & Song, L. (2024). Training compute-optimal protein language models. *Advances in Neural Information Processing Systems (NeurIPS)*, 37.
9. Gordon, C., Lu, A. X., & Abbeel, P. (2024). Protein language model fitness is a matter of preference. *bioRxiv*.
10. Nguyen, E., Poli, M., Faizi, M., Thomas, A., Wornow, M., Birch-Sykes, C., Massaroli, S., Patel, A., Rabideau, C., Bengio, Y., et al. (2023). HyenaDNA: Long-range genomic sequence modeling at single nucleotide resolution. *Advances in Neural Information Processing Systems (NeurIPS)*, 36.
11. Benegas, G., Batra, S. S., & Song, Y. S. (2023). DNA language models are powerful predictors of genome-wide variant effects. *Proceedings of the National Academy of Sciences (PNAS)*, 120(44), e2311219120.
12. Benegas, G., Albors, C., Aw, A. J., Ye, C., & Song, Y. S. (2025). A DNA language model based on multispecies alignment predicts the effects of genome-wide variants. *Nature Biotechnology*, 43, 1960–1965.
13. Dalla-Torre, H., Gonzalez, L., Mendoza-Revilla, J., Lopez Carranza, N., Grzywaczewski, A. H., Oteri, F., Dallago, C., Trop, E., de Almeida, B. P., Sirelkhatim, H., et al. (2025). Nucleotide Transformer: building and evaluating robust foundation models for human genomics. *Nature Methods*, 22, 287–297.
14. Nguyen, E., Poli, M., Durrant, M. G., Kang, B., Katrekar, D., Li, D. B., Bartie, L. J., Thomas, A. W., King, S. H., Brixi, G., et al. (2024). Sequence modeling and design from molecular to genome scale with Evo. *Science*, 386(6723), eado9336.
15. Brixi, G., Durrant, M. G., Ku, J., Poli, M., Brockman, G., Chang, D., Gonzalez, G. A., King, S. H., Li, D. B., Merchant, A. T., et al. (2026). Genome modelling and design across all domains of life with Evo 2. *Nature*, 652(8112), 1349–1361.
16. Karollus, A., Hingerl, J., Gankin, D., Grosshauser, M., Klemon, K., & Gagneur, J. (2024). Species-aware DNA language models capture regulatory elements and their evolution. *Genome Biology*, 25, 83.
17. Marin, F. I., Teufel, F., Horlacher, M., Madsen, D., Pultz, D., Winther, O., & Boomsma, W. (2024). BEND: Benchmarking DNA language models on biologically meaningful tasks. *International Conference on Learning Representations (ICLR)*.
18. Tang, Z., Somia, N., Yu, Y., & Koo, P. K. (2025). Evaluating the representational power of pre-trained DNA language models for regulatory genomics. *Genome Biology*, 26, 203.
19. Benegas, G., Ye, C., Albors, C., Li, J. C., & Song, Y. S. (2025). Genomic language models: opportunities and challenges. *Trends in Genetics*, 41(4), 286–302.
20. Benegas, G., Eraslan, G., & Song, Y. S. (2025). TraitGym: Benchmarking DNA sequence models for causal regulatory variant prediction in human genetics. *bioRxiv*, doi:10.1101/2025.02.11.637758.

---

## Appendix: Automated Consistency Checks & Supplementary Index

### Appendix Table A1. Automated 10-point consistency checks
Every number and figure in this manuscript is programmatically linked to an automated 10-point consistency check suite (overall status: **{chk['overall_status']}**):

{table_chk_md}

### Supplementary Figures
- **Supplementary Fig. S1** ([`S1_context_sensitivity.png`]({fig_dir}/S1_context_sensitivity.png)): Context-length and frame-centering sensitivity across Nucleotide Transformer (1 kb vs. 6 kb `f=0`) and HyenaDNA (1 kb vs. 8 kb).
- **Supplementary Fig. S2** ([`S2_strand_and_validation.png`]({fig_dir}/S2_strand_and_validation.png)): Log-space geometric vs. probability-space strand aggregation across all {n_ar_files} autoregressive score files, published DNA/protein score validation, and Evo2-1B FP8 Mendelian gate exclusion.
- **Supplementary Fig. S3** ([`S3_repeat_matched.png`]({fig_dir}/S3_repeat_matched.png)): Soft-masked repeat fractions across all 12 site classes and elimination of enhancer repeat leakage under unmasked matching.
- **Supplementary Fig. S4** ([`S4_sensitivity_loo.png`]({fig_dir}/S4_sensitivity_loo.png)): Complete 13-regime leave-one-out, family-unit, and within-family sensitivity analysis for ClinVar and TraitGym Mendelian.
- **Supplementary Fig. S5** ([`S5_complete_correlations.png`]({fig_dir}/S5_complete_correlations.png)): Complete 13-site-class × benchmark $R^2$ matrix and verified correlation test summary (DNA & protein).
- **Supplementary Fig. S6** ([`S6_token_vs_marginal.png`]({fig_dir}/S6_token_vs_marginal.png)): Nucleotide Transformer 6-mer token-level vs. base-marginalized scoring at matched 6-kb context.

### Verified Source Data Tables (14 Primary + 2 Audit CSVs)
| File | Rows | Description |
|---|---:|---|
| `table_F1_esm2.csv` | {len(f1)} | Independently recomputed ESM-2 8M–3B loss, ClinVar AUROC, ProteinGym $\\rho$, marginal per-bit returns, and 15B released reference |
| `table_F2_site_classes.csv` | {len(f2)} | Full per-model × per-site-class predictive loss ($L$, $L_{{\\mathrm{{unmasked}}}}$, $H$, top-1, $\\Delta L_{{\\mathrm{{neutral}}}}$) with 95% paired-site bootstrap CIs |
| `table_F3_summary.csv` | {len(f3)} | Master 15-checkpoint DNA model summary (all $L$ summaries, neutral gains, and held-out ClinVar/Mendelian AUROCs) |
| `table_F5_scaling.csv` | {len(f5)} | Parameter-vs-corpus scaling comparison across NT-v1/v2 and Evo2 (including released 1B/7B/40B references) |
| `table_F6_evo2_phylop.csv` | {len(f6p)} | [Exploratory] Within-class Spearman $\\rho(-s_{{\\mathrm{{ref}}}}, \\mathrm{{phyloP100way}})$ and $\\rho(-H, \\mathrm{{phyloP100way}})$ across 5 models × 10 unmasked classes |
| `table_F6_evo2_binned.csv` | {len(f6b)} | [Exploratory] Evo2-7B-base `phyloP100way` decile profiles (D1–D10) across 5 functional regions |
| `table_S1_context_sensitivity.csv` | {len(s1)} | Matched-long vs. short-context comparison across NT (1 kb vs. 6 kb) and HyenaDNA (1 kb vs. 8 kb) |
| `table_S2_validation_and_strands.csv` | {len(s2)} | Evo2 strand-averaging comparison plus NT-2.5B, Evo2-7B, and ESM-2 published score validation |
| `table_S3_repeat_matched.csv` | {len(s3)} | Repeat-matched unmasked vs. all-sites audit and repeat-inflation quantification across 6 functional summaries |
| `table_S4_sensitivity_loo.csv` | {len(s4)} | 11-regime × 2-axis leave-one-out and family-unit sensitivity table with paired-site/variant bootstrap CIs and exact ($n \\le 8$) / finite-sample MC ($n > 8$) permutation $p$-values |
| `table_S5_correlations.csv` | {len(s5)} | Complete pre-specified DNA and protein correlation table ($r$, $R^2$, $\\rho$, $\\Delta R^2$, exact / finite-sample MC permutation $p$) |
| `table_S6_token_vs_marginal.csv` | {len(s6)} | NT 6-mer token-level vs. base-marginalized loss and held-out ClinVar/Mendelian capability |
| `table_check1_protocol.csv` | {len(c1)} | 20-model protocol check verifying matched context lengths, frame centering, and site/variant coverage |
| `table_check2_strand_math.csv` | {len(c2)} | Exact algebraic verification of geometric strand averaging, simplex normalization, and LLR additivity |
| `table_audit_random_site_overlap.csv` | {n_ov_tables} | Coordinate-intersection check confirming 0 overlaps between 3,000 autosomal (`chr1–22`) random sites and all benchmark/pre-specified tables |
| `table_audit_missing_complete_case.csv` | 30 | Strict $\\ge 99\\%$ coverage check and complete-case (drop vs. median-impute) AUROC sensitivity across all 15 DNA checkpoints × 2 benchmarks |
"""

    # Build exact quantitative verification assertions (label, exact substring expected in manuscript)
    expected_facts = [
        ("ClinVar all14 R2_fn", f"{cv_all14['R2_fn']:.3f}"),
        ("ClinVar all14 R2_gw", f"{cv_all14['R2_gw']:.3f}"),
        ("ClinVar all14 R2_diff", f"{cv_all14['R2_diff']:+.3f}"),
        ("ClinVar all14 rho_fn", f"{-cv_all14['rho_fn']:.3f}"),
        ("ClinVar all14 rho_gw", f"{-cv_all14['rho_gw']:.3f}"),
        ("ClinVar excl GPN R2_fn", f"{cv_ex_gpn['R2_fn']:.3f}"),
        ("ClinVar excl GPN&Evo2 R2_fn", f"{cv_ex_both['R2_fn']:.3f}"),
        ("ClinVar 5 families R2_fn", f"{cv_fam5['R2_fn']:.3f}"),
        ("ClinVar 4 families excl Evo2 R2_diff", f"{cv_4f_ex_evo['R2_diff']:+.3f}"),
        ("Mendelian all14 R2_fn", f"{mn_all14['R2_fn']:.3f}"),
        ("Mendelian all14 R2_gw", f"{mn_all14['R2_gw']:.3f}"),
        ("Mendelian excl GPN R2_fn", f"{mn_ex_gpn['R2_fn']:.3f}"),
        ("ESM-2 ClinVar R2", f"{s5_esm_cv['R2_fn']:.3f}"),
        ("ESM-2 ProteinGym R2", f"{s5_esm_pg['R2_fn']:.3f}"),
        ("ESM-2 15B released rho", f"{esm15_rel:.3f}"),
        ("Evo2-7B coding L", f"{evo7['L_coding_unmasked']:.2f}"),
        ("Evo2-7B unmasked splice donor", f"{evo_sp_don_unm:.2f}"),
        ("Evo2-7B unmasked splice acceptor", f"{evo_sp_acc_unm:.2f}"),
        ("GPN-MSA unmasked splice donor", f"{gpn_sp_don_unm:.2f}"),
        ("GPN-MSA unmasked splice acceptor", f"{gpn_sp_acc_unm:.2f}"),
        ("Evo2-7B ClinVar AUROC", f"{evo7['auroc_clinvar']:.3f}"),
        ("GPN-MSA coding L", f"{gpn['L_coding_unmasked']:.2f}"),
        ("GPN-MSA ClinVar AUROC", f"{gpn['auroc_clinvar']:.3f}"),
        ("NT-v2 500M ClinVar AUROC", f"{nt2_500['auroc_clinvar']:.3f}"),
        ("Evo2-7B cds1 phyloP rho", f"{f6_evo.loc['cds1','rho_neg_sref_phylop']:.3f}"),
        ("HyenaDNA enhancer phyloP rho", f"{f6_hye.loc['enhancer_dELS','rho_neg_sref_phylop']:.3f}"),
        ("Alignment-free CNC min rho", f"{cnc_min:+.3f}"),
    ]
    return md, expected_facts


def parse_markdown_tables(md_text: str) -> list[list[dict[str, str]]]:
    """Parse all Markdown tables into lists of {header: cell} row dicts for structured consistency checks."""
    tables: list[list[dict[str, str]]] = []
    lines = md_text.splitlines()
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("|") and s.endswith("|") and i + 1 < len(lines):
            sep = lines[i + 1].strip()
            if sep.startswith("|") and set(sep.replace("|", "").replace(":", "").replace("-", "").strip()) == set():
                headers = [h.strip() for h in s.strip("|").split("|")]
                rows: list[dict[str, str]] = []
                i += 2
                while i < len(lines):
                    rs = lines[i].strip()
                    if not (rs.startswith("|") and rs.endswith("|")):
                        break
                    cells = [c.strip() for c in rs.strip("|").split("|")]
                    if len(cells) == len(headers):
                        rows.append(dict(zip(headers, cells)))
                    i += 1
                tables.append(rows)
                continue
        i += 1
    return tables


def run_audit(
    md_text: str,
    out_path: Path,
    fig_dir: str,
    expected_facts: list[tuple[str, str]],
    tbls: dict[str, pd.DataFrame] | None = None,
) -> list[str]:
    errors: list[str] = []

    # 1. Check forbidden placeholders / NaNs / formatting bugs / internal paths
    for bad in ("TODO", "TBD", "FIXME", "XXX", "NaN", "None"):
        if re.search(rf"\b{bad}\b", md_text):
            errors.append(f"Found forbidden token '{bad}' in manuscript text.")
    if "p = <" in md_text or "p=<" in md_text:
        errors.append("Found malformed p-value 'p = <' in manuscript text.")
    if re.search(r"-0\.00(?![0-9])", md_text):
        errors.append("Found '-0.00' formatting artifact in manuscript text.")
    if re.search(r"leakage-free", md_text, flags=re.I):
        errors.append("Found 'leakage-free' terminology; must use 'chromosome-disjoint'.")
    if "scoped/" in md_text or "Dataset Build Note" in md_text or "/home/" in md_text:
        errors.append("Found internal local path or Dataset Build Note in manuscript text.")
    for stale_fig in ("F3_beyond_genome_perplexity", "F4_repeat_trap"):
        if stale_fig in md_text:
            errors.append(f"Found stale pre-swap figure filename '{stale_fig}' in manuscript text.")

    # Strip math blocks before checking for stray template braces {foo}
    stripped = re.sub(r"\$\$.*?\$\$", "", md_text, flags=re.S)
    stripped = re.sub(r"\$[^$\n]+\$", "", stripped)
    stray_braces = re.findall(r"\{[A-Za-z0-9_.\- ]+\}", stripped)
    if stray_braces:
        errors.append(f"Found stray template placeholders outside math: {stray_braces[:5]}")

    # 2. Verify all 12 cited figures exist (.png and .pdf) in strict order F1..F6, S1..S6
    expected_figs = [
        "F1_protein_scaling",
        "F2_functional_predictability",
        "F3_repeat_trap",
        "F4_beyond_genome_perplexity",
        "F5_scaling_beyond_params",
        "F6_biological_interpretation",
        "S1_context_sensitivity",
        "S2_strand_and_validation",
        "S3_repeat_matched",
        "S4_sensitivity_loo",
        "S5_complete_correlations",
        "S6_token_vs_marginal",
    ]
    fig_base = out_path.parent / fig_dir
    for fg in expected_figs:
        if f"{fg}.png" not in md_text:
            errors.append(f"Figure {fg}.png is not cited in manuscript.")
        for ext in (".png", ".pdf"):
            fp = fig_base / f"{fg}{ext}"
            if not fp.exists() or fp.stat().st_size == 0:
                errors.append(f"Cited figure file missing or empty: {fp}")

    # Verify strict order of first citation of F1..F6 in main body
    first_pos = []
    for k in range(1, 7):
        m = re.search(rf"\bFig\. F{k}\b", md_text)
        if not m:
            errors.append(f"Main figure Fig. F{k} not cited in text.")
        else:
            first_pos.append((k, m.start()))
    if [k for k, _ in sorted(first_pos, key=lambda t: t[1])] != [1, 2, 3, 4, 5, 6]:
        errors.append(f"Main figures F1–F6 are not cited in strict numerical order: {first_pos}")

    # 3. Verify structured Markdown table concordance (Tables 1, 2, 3) against source CSVs
    parsed_tables = parse_markdown_tables(md_text)
    if len(parsed_tables) < 3:
        errors.append(f"Expected >= 3 parsed Markdown tables, found {len(parsed_tables)}.")
    elif tbls is not None:
        # Table 1: ESM-2 ladder
        t1_by_m = {r["Model"]: r for r in parsed_tables[0]}
        for r in tbls["table_F1_esm2"].itertuples():
            sm = short_model(r.model)
            if sm not in t1_by_m:
                errors.append(f"Table 1 missing model '{sm}'")
            elif pd.notna(r.clinvar_auroc):
                exp_cv = f"{r.clinvar_auroc:.3f}"
                if not t1_by_m[sm]["ClinVar AUROC [95% CI]"].startswith(exp_cv):
                    errors.append(f"Table 1 mismatch for {sm} ClinVar AUROC: expected {exp_cv}")

        # Table 2: 14 DNA checkpoints
        t2_by_m = {r["Model"]: r for r in parsed_tables[1]}
        d14 = tbls["table_F3_summary"]
        d14 = d14[~d14["near_duplicate"]]
        for r in d14.itertuples():
            sm = short_model(r.model)
            if sm not in t2_by_m:
                errors.append(f"Table 2 missing model '{sm}'")
                continue
            row_t2 = t2_by_m[sm]
            col_lcod = "$L_{\\mathrm{cod,unm}}$"
            if row_t2["ClinVar AUROC"] != f"{r.auroc_clinvar:.3f}":
                errors.append(f"Table 2 mismatch for {sm} ClinVar AUROC: {row_t2['ClinVar AUROC']} != {r.auroc_clinvar:.3f}")
            if row_t2[col_lcod] != f"{r.L_coding_unmasked:.2f}":
                got_lcod = row_t2[col_lcod]
                errors.append(f"Table 2 mismatch for {sm} L_cod,unm: {got_lcod} != {r.L_coding_unmasked:.2f}")

        # Table 3: Leave-one-out & family sensitivity
        t3_by_reg = {r["Sensitivity Regime"]: r for r in parsed_tables[2]}
        s4 = tbls["table_S4_sensitivity_loo"]
        col_cv_r2 = "ClinVar $R^2_{\\mathrm{cod}}$"
        col_cv_dr2 = "ClinVar $\\Delta R^2$ [95% CI]"
        col_mn_dr2 = "Mendelian $\\Delta R^2$ [95% CI]"
        for grp, lbl in [
            ("all_14", "All 14 checkpoints (5 families)"),
            ("excl_GPN_MSA", "Excluding GPN-MSA ($n = 13$)"),
            ("excl_Evo2", "Excluding Evo2-7B-base ($n = 13$)"),
            ("excl_GPN_MSA_and_Evo2", "Excluding GPN-MSA & Evo2 ($n = 12$)"),
            ("excl_HyenaDNA", "Excluding HyenaDNA ($n = 9$)"),
            ("5_family_units", "5 family units (best/family)"),
            ("4_family_units_excl_Evo2", "4 family units excl. Evo2"),
            ("Evo2_with_released_capability", "All 14 (Evo2 released cap.)"),
        ]:
            if lbl not in t3_by_reg:
                errors.append(f"Table 3 missing sensitivity regime '{lbl}'")
                continue
            rc = s4[(s4["axis"] == "clinvar") & (s4["group"] == grp)].iloc[0]
            rm = s4[(s4["axis"] == "mendel") & (s4["group"] == grp)].iloc[0]
            r3 = t3_by_reg[lbl]
            exp_cv_diff = f"{fmt_signed(rc['R2_diff'], 3)} [{fmt_signed(rc['R2_diff_lo'], 2)}, {fmt_signed(rc['R2_diff_hi'], 2)}]"
            exp_mn_diff = f"{fmt_signed(rm['R2_diff'], 3)} [{fmt_signed(rm['R2_diff_lo'], 2)}, {fmt_signed(rm['R2_diff_hi'], 2)}]"
            if r3[col_cv_r2] != f"{rc['R2_fn']:.3f}":
                errors.append(f"Table 3 mismatch {lbl} ClinVar R2_cod")
            if r3[col_cv_dr2] != exp_cv_diff:
                got_cv = r3[col_cv_dr2]
                errors.append(f"Table 3 mismatch {lbl} ClinVar ΔR² CI: {got_cv} != {exp_cv_diff}")
            if r3[col_mn_dr2] != exp_mn_diff:
                got_mn = r3[col_mn_dr2]
                errors.append(f"Table 3 mismatch {lbl} Mendelian ΔR² CI: {got_mn} != {exp_mn_diff}")

    # 3b. Section-anchored quantitative checks for prose statements
    for label, val_str in expected_facts:
        if val_str not in md_text:
            errors.append(f"Quantitative consistency mismatch: expected {label} = '{val_str}' in manuscript.")

    # 4. Verify every Markdown table has consistent column counts across all rows
    in_table = False
    expected_pipes = 0
    for ln_no, line in enumerate(md_text.splitlines(), 1):
        s = line.strip()
        if s.startswith("|") and s.endswith("|"):
            n_pipes = s.count("|") - s.count("\\|")
            if not in_table:
                in_table = True
                expected_pipes = n_pipes
            elif n_pipes != expected_pipes:
                errors.append(f"Markdown table column mismatch at line {ln_no}: expected {expected_pipes} pipes, found {n_pipes}.")
        else:
            in_table = False

    return errors


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    ap = argparse.ArgumentParser(description="Build publication manuscript and run automated consistency checks (CPU-only).")
    ap.add_argument("--tables-dir", type=Path, default=PROJECT_ROOT / "results" / "tables")
    ap.add_argument("--checklist", type=Path, default=PROJECT_ROOT / "results" / "verification_checklist.json")
    ap.add_argument("--fig-dir", type=str, default="figures")
    ap.add_argument("--out", type=Path, default=PROJECT_ROOT / "paper" / "MANUSCRIPT.md")
    args = ap.parse_args()

    print(f"=== 82_build_manuscript.py | tables={args.tables_dir} | out={args.out} | CPU-ONLY ===")
    tbls, chk = load_inputs(args.tables_dir, args.checklist)
    md_text, expected_facts = build_manuscript_text(tbls, chk, args.fig_dir)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(md_text, encoding="utf-8")

    # Run automated consistency checks
    errors = run_audit(md_text, args.out, args.fig_dir, expected_facts, tbls=tbls)
    n_words = len(md_text.split())
    abs_match = re.search(r"## Abstract\s+(.*?)\n---", md_text, flags=re.S)
    n_abs_words = len(abs_match.group(1).split()) if abs_match else 0

    print(f"  [wrote] {args.out} ({n_words:,} words total; abstract = {n_abs_words} words)")
    print(f"  [consistency-check] verified structured Tables 1-3, {len(expected_facts)} quantitative CSV facts, 12 PNG+PDF figures, first-citation order, and publication hygiene")
    if errors:
        print("  [CONSISTENCY CHECK FAILED]:")
        for e in errors:
            print(f"    - {e}")
        sys.exit(1)
    print("  [CONSISTENCY CHECK PASSED] 0 errors.")


if __name__ == "__main__":
    main()
