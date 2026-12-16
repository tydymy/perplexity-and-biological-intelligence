"""Compact tables for the report section on the pre-specified analysis (all values come from prespec_*<suf>.csv)."""
import argparse, os
import pandas as pd
from lib import OUT
ap = argparse.ArgumentParser(); ap.add_argument("--suf", default=""); a = ap.parse_args()
SUF = a.suf
ORDER = ["genome_wide_random", "control_repeat", "control_neutral", "enhancer_dELS", "utr3", "utr5", "promoter", "cds3", "conserved_noncoding", "cds1", "cds2", "splice_acceptor", "splice_donor"]
L = pd.read_csv(OUT / f"prespec_L_by_class{SUF}.csv"); S = pd.read_csv(OUT / f"prespec_summary{SUF}.csv").sort_values("L_coding", ascending=False)
cols_L = [c for c in ORDER if c in set(L.cls)]
pv = L.pivot(index="model", columns="cls", values="L")[cols_L].reindex(S.model); pv.insert(0, "family", S.set_index("model").family); pv.reset_index().to_csv(OUT / f"prespec_table_L{SUF}.csv", index=False)
if "L_unmasked" in L.columns:
    cols_u = [c for c in ORDER if c != "genome_wide_random" and c in set(L.cls)]
    pvu = L[L.cls.isin(cols_u)].pivot(index="model", columns="cls", values="L_unmasked")[cols_u].reindex(S.model)
    pvu.insert(0, "family", S.set_index("model").family); pvu.reset_index().to_csv(OUT / f"prespec_table_L_unmasked{SUF}.csv", index=False)
tk_src = L[L.L_token_per_nt.notna()]
if len(tk_src):
    cols_tk = [c for c in ORDER if c != "genome_wide_random" and c in set(tk_src.cls)]
    tk = tk_src.pivot(index="model", columns="cls", values="L_token_per_nt")[cols_tk]; tk.reset_index().to_csv(OUT / f"prespec_table_L_token{SUF}.csv", index=False)
aux = L[L.cls.isin(["control_neutral", "cds1", "cds2", "cds3", "splice_donor"])].pivot(index="model", columns="cls", values=["H", "top1"]); aux.columns = [f"{x}_{b}" for x, b in aux.columns]; aux.reindex(S.model).reset_index().to_csv(OUT / f"prespec_table_H_top1{SUF}.csv", index=False)
def f(v, lo, hi, nd=3):
    return ["—" if (pd.isna(x) or pd.isna(b) or pd.isna(c)) else f"{x:.{nd}f} [{b:.{nd}f}, {c:.{nd}f}]" for x, b, c in zip(v, lo, hi)]
def f_p(v, p, lo, hi, nd=2):
    return ["—" if pd.isna(x) else f"{x:.{nd}f} (p={pv_:.3f}) [{b:.{nd}f}, {c:.{nd}f}]" for x, pv_, b, c in zip(v, p, lo, hi)]
tbl = {"model": S.model, "family": S.family}
if "L_genome" in S.columns: tbl["genome-wide L"] = f(S.L_genome, S.L_genome_lo, S.L_genome_hi)
tbl["coding L"] = f(S.L_coding, S.L_coding_lo, S.L_coding_hi)
if "L_coding_unmasked" in S.columns: tbl["coding L (unmasked)"] = f(S.L_coding_unmasked, S.L_coding_unmasked_lo, S.L_coding_unmasked_hi)
tbl["regulatory L"] = f(S.L_regulatory, S.L_regulatory_lo, S.L_regulatory_hi)
if "L_regulatory_unmasked" in S.columns: tbl["regulatory L (unmasked)"] = f(S.L_regulatory_unmasked, S.L_regulatory_unmasked_lo, S.L_regulatory_unmasked_hi)
tbl["neutral-control L"] = S.L_neutral.round(3)
tbl["bits over uniform (coding)"] = (2 - S.L_coding).round(3)
tbl["bits over own neutral (coding)"] = f(S.dL_neutral_coding, S.dL_neutral_coding_lo, S.dL_neutral_coding_hi)
if "dL_neutral_coding_unmasked" in S.columns: tbl["bits over own neutral (coding, unmasked)"] = f(S.dL_neutral_coding_unmasked, S.dL_neutral_coding_unmasked_lo, S.dL_neutral_coding_unmasked_hi)
tbl["bits over own neutral (regulatory)"] = f(S.dL_neutral_regulatory, S.dL_neutral_regulatory_lo, S.dL_neutral_regulatory_hi)
if "dL_neutral_regulatory_unmasked" in S.columns: tbl["bits over own neutral (regulatory, unmasked)"] = f(S.dL_neutral_regulatory_unmasked, S.dL_neutral_regulatory_unmasked_lo, S.dL_neutral_regulatory_unmasked_hi)
if "auroc_clinvar" in S.columns:
    tbl["ClinVar AUROC (held out)"] = f(S.auroc_clinvar, S.auroc_clinvar_lo, S.auroc_clinvar_hi); tbl["status"] = S.status_clinvar
if "auroc_mendel" in S.columns:
    tbl["Mendelian AUROC (held out)"] = f(S.auroc_mendel, S.auroc_mendel_lo, S.auroc_mendel_hi); tbl["status "] = S.status_mendel
pd.DataFrame(tbl).to_csv(OUT / f"prespec_table_summary{SUF}.csv", index=False)
h = pd.read_csv(OUT / f"prespec_H1{SUF}.csv"); h["dL_neutral [95% CI]"] = f(h.dL_neutral, h.dL_lo, h.dL_hi); h[["summary", "axis", "model", "auroc", "status", "L", "dL_neutral [95% CI]", "H1"]].to_csv(OUT / f"prespec_table_H1{SUF}.csv", index=False)
h = pd.read_csv(OUT / f"prespec_H2{SUF}.csv")
h["rho functional-site L"] = f_p(h.rho_functional_L, h.p_exact_functional, h.rho_fn_lo, h.rho_fn_hi)
h["rho genome-wide L"] = f_p(h.rho_genome_L, h.p_exact_genome, h.rho_gw_lo, h.rho_gw_hi)
h["difference [95% CI]"] = f(h["diff"], h.diff_lo, h.diff_hi)
h["E range"] = [f"{x:.3f}-{b:.3f}" for x, b in zip(h.E_min, h.E_max)]
h2_cols = ["group", "L_summary", "axis", "n_points", "E range", "rho functional-site L", "rho genome-wide L", "difference [95% CI]"]
if "r_functional_L" in h.columns and "R2_functional_L" in h.columns:
    h["r functional-site L"] = f_p(h.r_functional_L, h.p_pearson_functional, h.r_fn_lo, h.r_fn_hi)
    h["r genome-wide L"] = f_p(h.r_genome_L, h.p_pearson_genome, h.r_gw_lo, h.r_gw_hi)
    h["R2 functional-site L"] = f(h.R2_functional_L, h.R2_fn_lo, h.R2_fn_hi, nd=2)
    h["R2 genome-wide L"] = f(h.R2_genome_L, h.R2_gw_lo, h.R2_gw_hi, nd=2)
    h["R2 diff [95% CI]"] = f(h.R2_diff, h.R2_diff_lo, h.R2_diff_hi, nd=2)
    h2_cols += ["r functional-site L", "r genome-wide L", "R2 functional-site L", "R2 genome-wide L", "R2 diff [95% CI]"]
h[h2_cols].to_csv(OUT / f"prespec_table_H2{SUF}.csv", index=False)
red_path = OUT / (f"prespec_summary{SUF}.csv" if "reduced" in SUF else "prespec_summary_reduced.csv")
if os.path.exists(red_path):
    R = pd.read_csv(red_path); R = R[R.family.isin(["Evo2"])]
    if len(R):
        rtbl = {"model": R.model, "near-duplicate": R.near_duplicate, "coding L (reduced)": f(R.L_coding, R.L_coding_lo, R.L_coding_hi),
                "regulatory L (reduced)": f(R.L_regulatory, R.L_regulatory_lo, R.L_regulatory_hi)}
        if "L_regulatory_unmasked" in R.columns:
            rtbl["regulatory L unmasked (reduced)"] = f(R.L_regulatory_unmasked, R.L_regulatory_unmasked_lo, R.L_regulatory_unmasked_hi)
        rtbl["neutral L"] = R.L_neutral.round(3); rtbl["repeat L"] = R.L_repeat.round(3)
        if "auroc_clinvar" in R.columns: rtbl["ClinVar AUROC (held out)"] = f(R.auroc_clinvar, R.auroc_clinvar_lo, R.auroc_clinvar_hi)
        if "auroc_mendel" in R.columns: rtbl["Mendelian AUROC (held out)"] = f(R.auroc_mendel, R.auroc_mendel_lo, R.auroc_mendel_hi)
        pd.DataFrame(rtbl).to_csv(OUT / f"prespec_table_evo2_reduced{SUF}.csv", index=False)
evo_path = OUT / f"prespec_evo2_ladder{SUF}.csv"
if os.path.exists(evo_path):
    E = pd.read_csv(evo_path); E = E[E.auroc.notna()]; E["AUROC [95% CI]"] = f(E.auroc, E.lo, E.hi); E[["model", "source", "axis", "n", "AUROC [95% CI]"]].to_csv(OUT / f"prespec_table_evo2_capability{SUF}.csv", index=False)
print("ok", SUF)
