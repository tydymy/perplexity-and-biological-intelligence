"""F1 (perplexity by site class), F2 (capability vs genome-wide L and vs functional-site L),
F4 (Evo2 ladder). Rendered from results/prespec_*<suf>.csv; F4 first writes prespec_evo2_ladder<suf>.csv
(own values from the pre-specified tables, released-column capability on the same held-out variants)."""
import argparse, importlib, os, numpy as np, pandas as pd
from lib import OUT, HERE, MAIN, auroc, bare
C = importlib.import_module("70_fig_common"); plt = C.plt; FAMC = C.FAMC
ap = argparse.ArgumentParser()
ap.add_argument("--reduced", action="store_true")
ap.add_argument("--v2", action="store_true")
ap.add_argument("--suf", default=None, help="Explicit suffix for input prespec_*.csv (e.g. _v2_reduced)")
ap.add_argument("--fig-suf", default=None, help="Explicit suffix for output figures (defaults to --suf)")
ap.add_argument("--full-capability", action="store_true")
a = ap.parse_args()
SUF = a.suf if a.suf is not None else (("_v2" if a.v2 else "") + ("_reduced" if a.reduced else ""))
FIG_SUF = a.fig_suf if a.fig_suf is not None else SUF
is_v2 = a.v2 or ("v2" in SUF)
is_reduced_sites = ("reduced" in SUF) or a.reduced
Lt = pd.read_csv(OUT / f"prespec_L_by_class{SUF}.csv"); Sm = pd.read_csv(OUT / f"prespec_summary{SUF}.csv")
ORDER = ["genome_wide_random", "control_repeat", "control_neutral", "enhancer_dELS", "utr3", "utr5", "promoter", "cds3", "conserved_noncoding", "cds1", "cds2", "splice_acceptor", "splice_donor"]
LAB = ["genome-wide\nrandom (ref.)", "repeat\n(control)", "neutral\n(control)", "enhancer\ndELS", "3'UTR", "5'UTR", "promoter", "CDS\ncodon pos 3", "conserved\nnon-coding*", "CDS\ncodon pos 1", "CDS\ncodon pos 2", "splice\nacceptor", "splice\ndonor"]
FO = ["HyenaDNA", "NT-v2", "NT-v1", "Evo2", "GPN-MSA"]
mods = Sm.assign(fo=Sm.family.map({f: i for i, f in enumerate(FO)})).sort_values(["fo", "L_genome"] if "L_genome" in Sm.columns else ["fo", "L_coding"], ascending=[True, False], na_position="last").model.tolist()
# ---------------- F1
M = Lt.pivot(index="model", columns="cls", values="L").reindex(index=mods, columns=[c for c in ORDER if c in set(Lt.cls)])
fig, ax = plt.subplots(1, 2, figsize=(13.5, 0.33 * len(mods) + 2.2), gridspec_kw={"width_ratios": [1.25, 1]})
im = ax[0].imshow(M.to_numpy(), cmap="RdBu", vmin=0, vmax=4, aspect="auto")       # white = 2.0 bits (uniform)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M.iat[i, j]
        if np.isfinite(v): ax[0].text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6.5, color="white" if v < 0.7 else "k")
ax[0].set_xticks(range(M.shape[1])); ax[0].set_xticklabels([LAB[ORDER.index(c)] for c in M.columns], fontsize=5.5); ax[0].set_yticks(range(len(mods))); ax[0].set_yticklabels([C.short(m) for m in mods], fontsize=7)
fam = Sm.set_index("model").family
for tl, m in zip(ax[0].get_yticklabels(), mods): tl.set_color(FAMC[fam[m]])
ax[0].axvline(0.5, color="k", lw=1); ax[0].set_title("a  L = mean −log2 p(ref), bits/nt (2.00 = uniform guess; redder = more learned)")
x = np.arange(M.shape[1])
for m in mods:
    ax[1].plot(x, M.loc[m].to_numpy(), "-o", color=FAMC[fam[m]], ms=3, lw=0.9, alpha=0.85)
for f in FO:
    if (fam == f).any(): ax[1].plot([], [], "-o", color=FAMC[f], label=f, ms=3)
ax[1].axhline(2.0, color="k", lw=0.7, ls=":"); ax[1].text(5.5, 2.04, "uniform", fontsize=6.5, ha="center", va="bottom"); ax[1].axvline(0.5, color="k", lw=1)
ax[1].set_xticks(x); ax[1].set_xticklabels([LAB[ORDER.index(c)] for c in M.columns], fontsize=6, rotation=60, ha="right"); ax[1].set_ylabel("L, bits/nt"); ax[1].legend(frameon=False, loc="lower left"); ax[1].set_title("b  same values, one line per checkpoint")
fig.suptitle("Pseudo-perplexity by annotation-defined site class (2,000 sites per class, odd chromosomes; classes ordered neutral → functional). *defined by phyloP: circular for alignment models" + ("  [reduced subset: 200 per class]" if is_reduced_sites else ""), fontsize=8.5, y=1.0)
fig.tight_layout(); C.save(fig, f"F1_perplexity_by_site_class{FIG_SUF}")
# ---------------- F2
KEY_LABS = {
    "nucleotide-transformer-v2-500m-multi-species": "NT-v2-500M",
    "nucleotide-transformer-2.5b-multi-species": "NT-2.5B",
    "evo2-7b-base": "Evo2-7B",
    "evo2-1b-base": "Evo2-1B",
    "gpn-msa-sapiens": "GPN-MSA",
}
# Per-panel annotation offsets (dx, dy, ha) in points so labels stay clean in reversed-x coordinates
KEY_OFF = {
    (0, 0): {"gpn-msa-sapiens": (-8, -2, "right"), "evo2-7b-base": (8, 2, "left"), "evo2-1b-base": (-8, -9, "right"), "nucleotide-transformer-v2-500m-multi-species": (8, 3, "left"), "nucleotide-transformer-2.5b-multi-species": (8, -2, "left")},
    (0, 1): {"gpn-msa-sapiens": (-8, -2, "right"), "evo2-7b-base": (-8, 5, "right"), "evo2-1b-base": (-8, -9, "right"), "nucleotide-transformer-v2-500m-multi-species": (8, 3, "left"), "nucleotide-transformer-2.5b-multi-species": (8, -2, "left")},
    (1, 0): {"gpn-msa-sapiens": (-8, -2, "right"), "evo2-7b-base": (8, 4, "left"), "evo2-1b-base": (-8, -9, "right"), "nucleotide-transformer-v2-500m-multi-species": (-8, 18, "right"), "nucleotide-transformer-2.5b-multi-species": (8, -10, "left")},
    (1, 1): {"gpn-msa-sapiens": (-8, -2, "right"), "evo2-7b-base": (8, 4, "left"), "evo2-1b-base": (-8, -9, "right"), "nucleotide-transformer-v2-500m-multi-species": (4, 22, "left"), "nucleotide-transformer-2.5b-multi-species": (8, -10, "left")},
}
use_unm_reg = is_v2 and ("L_regulatory_unmasked" in Sm.columns)
fig, ax = plt.subplots(2, 2, figsize=(10.5, 8), sharey="row")
for r, (st, fn, ttl) in enumerate([("clinvar", "coding", "ClinVar missense, held-out chromosomes"), ("mendel", "regulatory_unmasked" if use_unm_reg else "regulatory", "TraitGym Mendelian, held-out chromosomes")]):
    fn_lbl = ("coding L (CDS codon positions 1-2), bits/nt" if fn == "coding"
              else ("regulatory L, unmasked (promoter, 5′UTR, dELS), bits/nt" if fn == "regulatory_unmasked"
                    else "regulatory L (promoter, 5′UTR, dELS), bits/nt"))
    xs = [("genome", "genome-wide L (3,000 random sites), bits/nt"), (fn, fn_lbl)]
    for c, (xn, xl) in enumerate(xs):
        a_ = ax[r, c]
        for q in Sm.itertuples():
            y = getattr(q, f"auroc_{st}", np.nan); xv = getattr(q, f"L_{xn}", np.nan)
            if not (np.isfinite(y) and np.isfinite(xv)): continue
            lb = q.family == "Evo2"
            a_.errorbar(xv, y, xerr=[[xv - getattr(q, f"L_{xn}_lo")], [getattr(q, f"L_{xn}_hi") - xv]], yerr=[[y - getattr(q, f"auroc_{st}_lo")], [getattr(q, f"auroc_{st}_hi") - y]],
                        fmt="^" if lb else "o", color=FAMC[q.family], mfc="white" if q.near_duplicate else FAMC[q.family], ms=5, capsize=1.5, lw=0.8)
            if is_v2 and q.model in KEY_LABS and not q.near_duplicate:
                dx, dy, ha = KEY_OFF[(r, c)].get(q.model, (6, 4, "left"))
                a_.annotate(KEY_LABS[q.model], (xv, y), textcoords="offset points", xytext=(dx, dy), ha=ha, va="center", fontsize=6.5, color=FAMC[q.family])
        a_.axhline(0.5, color="k", lw=0.6, ls=":"); a_.axvline(2.0, color="k", lw=0.6, ls=":"); a_.set_xlim(2.15, 0.0); a_.set_xlabel(xl + "  (axis reversed: better →)"); a_.set_title(f"{'abcd'[2 * r + c]}  {ttl}")
        if c == 0: a_.set_ylabel("AUROC of the model's own zero-shot score")
for f in FO: ax[1, 0].plot([], [], "o", color=FAMC[f], label=f)
ax[1, 0].plot([], [], "^", color=FAMC["Evo2"], label="Evo2: site-level score\n(lower bound for the checkpoint)"); ax[1, 0].legend(frameon=False, loc="center right", fontsize=6.5)
fig.suptitle("Capability against genome-wide perplexity (left) and against perplexity at functional sites (right); same models, same axes.\nL and capability never share a site or a chromosome; vertical dotted line = uniform (2 bits), horizontal = chance" + ("  [reduced L subset]" if is_reduced_sites else ""), fontsize=8.5, y=0.99)
fig.tight_layout(); C.save(fig, f"F2_capability_vs_L{FIG_SUF}")
# ---------------- F4 Evo2 ladder
Cv = pd.read_csv(HERE / "prespec" / "capability_variants.tsv", sep="\t", dtype={"chrom": str})
is_reduced_cap = is_reduced_sites and (not a.full_capability)
cap_path = OUT / f"prespec_capability{SUF}.csv"
if is_reduced_cap and os.path.exists(cap_path):
    _cap = pd.read_csv(cap_path)
    if len(_cap) and _cap["n"].max() > 1000: is_reduced_cap = False
if is_reduced_cap: Cv = Cv[Cv.reduced]
rel = []; rng = np.random.default_rng(3)
for st, d in [("mendel", "omim_traitgym"), ("clinvar", "clinvar_vs_benign")]:
    t = pd.read_parquet(MAIN / "data" / d / "test.parquet")[["chrom", "pos", "ref", "alt"]]; t["chrom"] = bare(t.chrom).to_numpy(); cols = {}
    for nm, col in [("evo2-7b (released)", "Evo2_7B"), ("evo2-40b (released)", "Evo2_40B")]: cols[nm] = -pd.read_parquet(MAIN / "data" / d / "predictions" / f"{col}.parquet").iloc[:, 0].to_numpy(float)
    if st == "mendel": cols["evo2-1b-base (released)"] = -pd.read_parquet(MAIN / "data/traitgym/mendelian_traits_matched_9/features/evo2_1b_base_LLR.parquet").iloc[:, 0].to_numpy(float)
    for nm, v in cols.items():
        tt = t.assign(s=v).drop_duplicates(["chrom", "pos", "ref", "alt"]); g = Cv[Cv.set == st].merge(tt, on=["chrom", "pos", "ref", "alt"], how="inner"); g = g[np.isfinite(g.s)]
        y = g.y.to_numpy().astype(int); x = g.s.to_numpy(); bt = [auroc(y[i], x[i]) for i in rng.integers(0, len(g), (500, len(g)))]
        rel.append(dict(model=nm, source="released column (whole-window likelihood)", axis=st, n=len(g), auroc=auroc(y, x), lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5)))
NP = {"evo2-1b-base": 1.1e9, "evo2-7b-base": 6.5e9, "evo2-7b": 6.6e9, "evo2-40b-base": 4.0e10, "evo2-1b-base (released)": 1.1e9, "evo2-7b (released)": 6.6e9, "evo2-40b (released)": 4.0e10}
own = []
for q in Sm[Sm.family == "Evo2"].itertuples():
    for st in ["clinvar", "mendel"]:
        if np.isfinite(getattr(q, f"auroc_{st}", np.nan)): own.append(dict(model=q.model, source="own site-level score (lower bound)", axis=st, auroc=getattr(q, f"auroc_{st}"), lo=getattr(q, f"auroc_{st}_lo"), hi=getattr(q, f"auroc_{st}_hi")))
    for nm in ["genome", "coding", "regulatory", "regulatory_unmasked", "neutral", "repeat"]:
        if hasattr(q, f"L_{nm}") and np.isfinite(getattr(q, f"L_{nm}", np.nan)): own.append(dict(model=q.model, source="own", axis=f"L_{nm}", auroc=np.nan, L=getattr(q, f"L_{nm}"), lo=getattr(q, f"L_{nm}_lo"), hi=getattr(q, f"L_{nm}_hi")))
E = pd.concat([pd.DataFrame(own), pd.DataFrame(rel)], ignore_index=True); E["n_params"] = E.model.map(NP); E.to_csv(OUT / f"prespec_evo2_ladder{SUF}.csv", index=False)
E = pd.read_csv(OUT / f"prespec_evo2_ladder{SUF}.csv")
fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.6)); fig.subplots_adjust(wspace=0.34)
reg_axis = "L_regulatory_unmasked" if (is_v2 and (E.axis == "L_regulatory_unmasked").any()) else "L_regulatory"
reg_lab = "regulatory, unmasked" if reg_axis == "L_regulatory_unmasked" else "regulatory (prom/5′UTR/dELS)"
for nm, ls, lab, mk in [("L_neutral", "--", "neutral control", "s"), (reg_axis, "-.", reg_lab, "D"), ("L_genome", ":", "genome-wide random", "v"), ("L_repeat", ":", "repeat control", "x"), ("L_coding", "-", "coding (CDS pos 1–2)", "o")]:
    q = E[(E.axis == nm) & (E.model != "evo2-7b")].sort_values("n_params")
    if len(q): ax[0].errorbar(q.n_params, q.L, yerr=[q.L - q.lo, q.hi - q.L], fmt=mk + ls, color=FAMC["Evo2"], capsize=2, label=lab, ms=5)
meas = sorted(E[(E.axis == "L_coding") & (E.model != "evo2-7b")].model.unique())
meas_lbl = ", ".join(m.replace("evo2-", "").replace("-base", "").upper() for m in meas) if meas else "none"
l_min = E[E.axis.isin(["L_neutral", reg_axis, "L_genome", "L_repeat", "L_coding"]) & (E.model != "evo2-7b")].lo.min()
ax[0].axhline(2, color="k", lw=0.6, ls=":"); ax[0].set_xscale("log"); ax[0].set_xlim(6e8, 7e10); ax[0].set_ylim(min(0.15, float(l_min) - 0.1) if np.isfinite(l_min) else 0.15, 2.15)
ax[0].set_xlabel("parameters"); ax[0].set_ylabel("L, bits/nt (1,024-nt context)"); ax[0].legend(frameon=False, fontsize=6, loc="lower right")
ax[0].set_title(f"a  Evo2 base series: L by site class\n(measured: {meas_lbl})", fontsize=8.5)
for k, (st, ttl) in enumerate([("clinvar", "b  ClinVar missense\n(held-out chromosomes)"), ("mendel", "c  TraitGym Mendelian\n(held-out chromosomes)")]):
    a_ = ax[k + 1]
    q = E[(E.axis == st) & E.source.str.startswith("own") & (E.model != "evo2-7b")].sort_values("n_params"); a_.errorbar(q.n_params, q.auroc, yerr=[q.auroc - q.lo, q.hi - q.auroc], fmt="^-", color=FAMC["Evo2"], capsize=2, label="own site-level score (lower bound)")
    q = E[(E.axis == st) & E.source.str.startswith("released")].sort_values("n_params"); a_.errorbar(q.n_params, q.auroc, yerr=[q.auroc - q.lo, q.hi - q.auroc], fmt="s--", color=FAMC["Evo2"], mfc="white", capsize=2, label="released column (whole-window)")
    a_.axhline(0.5, color="k", lw=0.6, ls=":"); a_.set_xscale("log"); a_.set_xlim(6e8, 7e10); a_.set_xlabel("parameters"); a_.set_ylabel("AUROC"); a_.set_title(ttl, fontsize=8.5); a_.legend(frameon=False, fontsize=6.5)
fig.suptitle("Evo2 ladder: functional-site perplexity and capability against model size" + ("  [reduced L subset]" if is_reduced_sites else ""), fontsize=9, y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.93]); C.save(fig, f"F4_evo2_ladder{FIG_SUF}")
