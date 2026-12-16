"""Render every result table of the scoped analysis to markdown fragments (scoped/results/md/),
straight from the CSVs, so no number in REPORT.md is typed by hand."""
import numpy as np, pandas as pd
from lib import OUT
MD = OUT / "md"; MD.mkdir(exist_ok=True)

def md(df, floatfmt=3):
    df = df.copy()
    for c in df.columns:
        df[c] = df[c].map(lambda v: ("" if pd.isna(v) else f"{v:.{floatfmt}f}") if isinstance(v, (float, np.floating)) else v)
    return "| " + " | ".join(map(str, df.columns)) + " |\n|" + "---|" * len(df.columns) + "\n" + \
        "\n".join("| " + " | ".join(map(str, r)) + " |" for r in df.to_numpy()) + "\n"

LABEL = {"s_alt": "s_alt (allele-aware)", "llr": "llr (allele-aware)", "s_ref": "s_ref (position-only)", "H": "H (position-only)",
         "dI_gen": "ΔI, genome background", "dI_loc": "ΔI, local background", "Iref_gen": "I_ref, genome background",
         "Iref_loc": "I_ref, local background", "KL_gen": "KL, genome background", "KL_loc": "KL, local background"}
OURS = list(LABEL)

def layer_table(layer, subsets=None, comps=None, refs=("s_alt", "s_ref")):
    f = OUT / f"partB_{layer}.csv"
    if not f.exists():
        return f"(table for {layer} not available)\n"
    r = pd.read_csv(f); txt = ""
    for (sub, met), g in r.groupby(["subset", "metric"], sort=False):
        if subsets and sub not in subsets:
            continue
        lv = g[g.kind == "level"].set_index("a")
        rows = []
        for a in lv.index:
            if comps is not None and a not in OURS and a not in comps:
                continue
            rec = {"score": LABEL.get(a, a), "kind": "ours" if a in OURS else "comparator", "n": int(lv.n[a]),
                   met: f"{lv.value_a[a]:.3f} [{lv.lo[a]:.3f}, {lv.hi[a]:.3f}]"}
            for ref in refs:
                p = g[(g.kind == "paired") & (g.a == ref) & (g.b == a)]
                rec[f"{ref} − this (95% CI)"] = "" if p.empty else f"{p.delta.iloc[0]:+.3f} [{p.lo.iloc[0]:+.3f}, {p.hi.iloc[0]:+.3f}]"
                if not p.empty and int(p.n.iloc[0]) != int(lv.n[a]):
                    rec[f"{ref} − this (95% CI)"] += f" (n={int(p.n.iloc[0])})"
            rows.append(rec)
        npos = lv.n_pos.max()
        txt += f"\n**{sub} — {met}**" + (f" (positives up to {int(npos)})" if pd.notna(npos) else "") + "\n\n" + md(pd.DataFrame(rows))
    return txt

for layer in ["clinvar", "sge", "mfass", "mpra", "tg_mendelian", "tg_complex", "eqtl"]:
    (MD / f"partB_{layer}.md").write_text(layer_table(layer))

for name, f in [("partA_ladder", "partA_ladder.csv"), ("partA_tests", "partA_tests.csv"), ("partA_gpnstar", "partA_gpnstar.csv"),
                ("protein_ladder", "protein_ladder.csv"), ("constraint", "constraint_correlation.csv"),
                ("explain_sge", "explain_sge_position_vs_allele.csv"), ("explain_clinvar", "explain_clinvar_within_position_strata.csv"),
                ("explain_examples", "explain_examples_brca1.csv"), ("lofgof", "lofgof_results.csv"), ("partB_protein", "partB_protein.csv"),
                ("evo2_released", "evo2_released_ladder.csv"), ("nt25b_sanity", "nt25b_sanity.csv"), ("protein_clinvar", "protein_clinvar.csv"),
                ("protein_clinvar_ladder", "protein_clinvar_ladder.csv"), ("protein_ladder_test", "protein_ladder_test.csv"),
                ("protein_by_assay_type", "protein_by_assay_type.csv"), ("protein_law_fit", "protein_law_fit.csv"),
                ("protein_law_fit_clinvar", "protein_law_fit_clinvar.csv"), ("protein_clinvar_steps", "protein_clinvar_steps.csv"), ("nt_diag", "nt_diag_summary.csv"), ("nt_token_ladder", "nt_token_ladder.csv"), ("nt_token_ladder_tests", "nt_token_ladder_tests.csv"), ("nt_token_law_fit", "nt_token_law_fit.csv"), ("nt_token_6k_ladder", "nt_token_6k_ladder.csv"), ("nt_token_6k_tests", "nt_token_6k_tests.csv"), ("evo2_7b_sanity", "evo2_7b_sanity.csv"), ("evo2_ladder", "evo2_ladder.csv")] + [(n, n + ".csv") for n in ["prespec_table_L", "prespec_table_L_token", "prespec_table_H_top1", "prespec_table_summary", "prespec_table_H1", "prespec_table_H2", "prespec_table_evo2_reduced", "prespec_table_evo2_capability", "exploratory_clinvar_site_L", "fig3_per_bit_returns"]]:
    p = OUT / f
    if not p.exists() or p.stat().st_size < 5:
        continue
    d = pd.read_csv(p)
    if name == "partA_ladder":
        d = d[["model", "family", "tokeniser", "corpus", "n_params", "L", "L_se", "L_token_per_nt", "frac_argmax_correct",
               "auroc_mendel", "auroc_clinvar", "auroc_brca1", "auroc_constraint"]].rename(columns={
            "L": "L bits/nt (random sites)", "L_se": "SE", "L_token_per_nt": "6-mer CE/6", "frac_argmax_correct": "top-1 acc",
            "auroc_mendel": "AUROC Mendelian", "auroc_clinvar": "AUROC ClinVar", "auroc_brca1": "AUROC BRCA1 SGE", "auroc_constraint": "ρ(−H, phyloP)"})
    if name == "constraint":
        d = d[d.quantity == "-H"].pivot_table(index=["sites", "model", "n"], columns="track", values=["spearman", "lo", "hi"], sort=False)
        d = pd.DataFrame({"Spearman(−H, phyloP100) [95% CI]": [f"{r[('spearman','phyloP100way')]:.3f} [{r[('lo','phyloP100way')]:.3f}, {r[('hi','phyloP100way')]:.3f}]" for _, r in d.iterrows()],
                          "Spearman(−H, phastCons100) [95% CI]": [f"{r[('spearman','phastCons100way')]:.3f} [{r[('lo','phastCons100way')]:.3f}, {r[('hi','phastCons100way')]:.3f}]" for _, r in d.iterrows()]}, index=d.index).reset_index()
    if name == "partA_tests":
        keep = ["group", "benchmark", "n_models", "L_min", "L_max", "E_min", "E_max", "E_range", "mean_E_ci_halfwidth", "spearman_L_E",
                "exact_perm_p", "rho_boot_lo", "rho_boot_hi", "law_fit", "alpha", "alpha_lo", "alpha_hi", "Linf", "Linf_lo", "Linf_hi", "sse_law", "sse_linear", "sse_constant"]
        d = d[[c for c in keep if c in d.columns]]
    if name == "lofgof":
        d = d[d.kind.isin(["level", "GOF minus LOF (same score)", "LOF vs GOF among pathogenic"]) & ~d.set.str.startswith("G-within") & ~d.score.isin(["llr", "H"])]
        d = d[~((d.kind != "level") & d.score.str.contains("neg"))]
        d["value [95% CI]"] = d.apply(lambda r: f"{r.value:.3f} [{r.lo:.3f}, {r.hi:.3f}]", axis=1)
        d = d[["set", "kind", "score", "cls", "other", "n_pos", "n_neg", "value [95% CI]"]]
        d["n_pos"] = d.n_pos.map(lambda v: "" if pd.isna(v) else int(v)); d["n_neg"] = d.n_neg.map(lambda v: "" if pd.isna(v) else int(v))
        d = d.fillna("")
    if name == "partB_protein":
        d = d[d.ours.str.contains("650M")].copy()
        d["ours"] = d.ours.str.replace("esm2_t33_650M_UR50D", "ESM-2 650M").str.replace("esm2_t36_3B_UR50D", "ESM-2 3B").str.replace("esm2_t30_150M_UR50D", "ESM-2 150M")
    (MD / f"{name}.md").write_text(md(d.fillna("") if name != "partA_ladder" else d))
print("written", sorted(p.name for p in MD.glob("*.md")))
