"""Part A: log2 pseudo-perplexity L on the fixed site set versus downstream error E_bio, per
checkpoint; rank correlations within family; power-law fit only where the points allow it.

L  = mean over the 3,000 fixed random hg38 sites of -log2 p(reference nucleotide)   [bits/nt]
     (single-nucleotide predictive distribution: 6-mer masked models are marginalised to the
      nucleotide and phase-averaged; autoregressive models use the two-strand average; GPN-MSA
      is alignment-conditioned -- three DIFFERENT conditioning regimes, compared only within family)
E  = 1 - AUROC of the checkpoint's own llr (log2 p(alt)/p(ref)) on each benchmark.
"""
import glob, itertools, json
import numpy as np, pandas as pd
from scipy import stats, optimize
from lib import OUT, FIG, BASES, auroc, conservation

V = pd.read_parquet(OUT / "partA_variants.parquet")
sge = pd.read_parquet(OUT / "layers" / "sge.parquet")
sge = sge[(sge.gene == "BRCA1") & sge.primary].groupby(["chrom", "pos", "ref", "alt"], as_index=False).agg(
    effect=("effect", "mean"), consequence=("consequence", "first"))
med = sge.groupby("consequence").effect.median()
sge["lof"] = (sge.effect > (med["synonymous"] + med["nonsense"]) / 2).astype(float)
sge["chrom"] = sge.chrom.astype(str)
V = V.merge(sge[["chrom", "pos", "ref", "alt", "lof"]], on=["chrom", "pos", "ref", "alt"], how="left")
V.loc[V.set == "brca1", "y"] = V.loc[V.set == "brca1", "lof"]

META = {  # family, tokeniser, training corpus (as stated on the model cards / papers; not re-verified here)
 "nucleotide-transformer-v2-50m-multi-species": ("NT-v2", "6-mer, masked", "850 genomes, multi-species"),
 "nucleotide-transformer-v2-100m-multi-species": ("NT-v2", "6-mer, masked", "850 genomes, multi-species"),
 "nucleotide-transformer-v2-250m-multi-species": ("NT-v2", "6-mer, masked", "850 genomes, multi-species"),
 "nucleotide-transformer-v2-500m-multi-species": ("NT-v2", "6-mer, masked", "850 genomes, multi-species"),
 "nucleotide-transformer-500m-human-ref": ("NT-v1", "6-mer, masked", "human reference genome"),
 "nucleotide-transformer-500m-1000g": ("NT-v1", "6-mer, masked", "3,202 human genomes (1000G)"),
 "nucleotide-transformer-2.5b-1000g": ("NT-v1", "6-mer, masked", "3,202 human genomes (1000G)"),
 "nucleotide-transformer-2.5b-multi-species": ("NT-v1", "6-mer, masked", "850 genomes, multi-species"),
 "hyenadna-tiny-1k-seqlen-hf": ("HyenaDNA", "single nt, autoregressive", "human reference genome"),
 "hyenadna-small-32k-seqlen-hf": ("HyenaDNA", "single nt, autoregressive", "human reference genome"),
 "hyenadna-medium-160k-seqlen-hf": ("HyenaDNA", "single nt, autoregressive", "human reference genome"),
 "hyenadna-medium-450k-seqlen-hf": ("HyenaDNA", "single nt, autoregressive", "human reference genome"),
 "hyenadna-large-1m-seqlen-hf": ("HyenaDNA", "single nt, autoregressive", "human reference genome"),
 "evo2-7b": ("Evo2", "single nt, autoregressive", "OpenGenome2 (all domains of life)"),
 "evo2-7b-base": ("Evo2", "single nt, autoregressive", "OpenGenome2 (all domains of life)"),
 "gpn-msa-sapiens": ("GPN-MSA", "single nt, masked, 100-way alignment input", "100 vertebrate genomes (MSA)"),
}
rng = np.random.default_rng(20261124)
NB = 500
_R = V[V.set == "random"]
PHY = pd.DataFrame({"chrom": _R.chrom.to_numpy(), "pos": _R.pos.to_numpy(),
                    "phyloP": conservation(_R.chrom.to_numpy(), _R.pos.to_numpy()).phyloP100way.to_numpy()})
rows, boots = [], {}
for f in sorted(glob.glob(str(OUT / "partA_scores" / "*.parquet"))):
    tag = f.split("/")[-1][:-8]
    if tag not in META:
        continue
    s = pd.read_parquet(f)
    if "p_true_token" not in s:
        s["p_true_token"] = np.nan
    d = V.merge(s.drop(columns=["ref"]), on=["chrom", "pos"], how="left")
    P = np.clip(d[[f"p_{b}" for b in BASES]].to_numpy(float), 1e-12, None)
    ri = d.ref.map({b: i for i, b in enumerate(BASES)}).to_numpy()
    ai = d.alt.map({b: i for i, b in enumerate(BASES)}).fillna(0).astype(int).to_numpy()
    n = len(d)
    d["s_ref"] = -np.log2(P[np.arange(n), ri])
    d["H"] = -(P * np.log2(P)).sum(1)
    d["llr"] = np.log2(P[np.arange(n), ai]) - np.log2(P[np.arange(n), ri])
    d["tok"] = -np.log2(np.clip(d.p_true_token.to_numpy(float), 1e-12, None)) / 6 if d.p_true_token.notna().any() else np.nan
    r = d[d.set == "random"]
    rec = dict(model=tag, family=META[tag][0], tokeniser=META[tag][1], corpus=META[tag][2],
               n_params=int(s.n_params.iloc[0]), n_random=int(r.s_ref.notna().sum()),
               L=r.s_ref.mean(), L_se=r.s_ref.std() / np.sqrt(r.s_ref.notna().sum()),
               L_median=r.s_ref.median(), H_mean=r.H.mean(), L_token_per_nt=r.tok.mean(),
               frac_argmax_correct=float((P[(d.set == "random").to_numpy()].argmax(1) == ri[(d.set == "random").to_numpy()]).mean()))
    bt = {"L": np.array([r.s_ref.to_numpy()[rng.integers(0, len(r), len(r))].mean() for _ in range(NB)])}
    for st in ["mendel", "clinvar", "brca1"]:
        g = d[(d.set == st) & d.y.notna() & d.llr.notna()]
        y, x = g.y.to_numpy() > 0.5, -g.llr.to_numpy()
        a = auroc(y, x)
        rec[f"auroc_{st}"] = a; rec[f"E_{st}"] = 1 - a
        rec[f"auroc_{st}_sref"] = auroc(y, -g.s_ref.to_numpy())
        rec[f"L_ctrl_{st}"] = g.s_ref[~y].mean()
        bb = np.array([1 - auroc(y[i], x[i]) for i in (rng.integers(0, len(g), len(g)) for _ in range(NB))])
        rec[f"E_{st}_lo"], rec[f"E_{st}_hi"] = np.percentile(bb, [2.5, 97.5]); bt[f"E_{st}"] = bb
    # fourth "benchmark": evolutionary constraint, E = 1 - Spearman(-H, phyloP100way) on the random sites
    rc = r.merge(PHY, on=["chrom", "pos"], how="left"); okc = rc.H.notna() & rc.phyloP.notna()
    hh, pp_ = -rc.H[okc].to_numpy(), rc.phyloP[okc].to_numpy()
    rec["auroc_constraint"] = stats.spearmanr(hh, pp_).statistic      # (a Spearman, kept under the auroc_ prefix for the table)
    rec["E_constraint"] = 1 - rec["auroc_constraint"]
    bb = np.array([1 - stats.spearmanr(hh[i], pp_[i]).statistic for i in (rng.integers(0, len(hh), len(hh)) for _ in range(NB))])
    rec["E_constraint_lo"], rec["E_constraint_hi"] = np.percentile(bb, [2.5, 97.5]); bt["E_constraint"] = bb
    rows.append(rec); boots[tag] = bt
T = pd.DataFrame(rows).sort_values(["family", "n_params"])
T.to_csv(OUT / "partA_ladder.csv", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 60)
print(T[["model", "family", "n_params", "L", "L_se", "L_median", "H_mean", "L_token_per_nt", "frac_argmax_correct",
         "auroc_mendel", "auroc_clinvar", "auroc_brca1", "auroc_constraint", "auroc_mendel_sref", "auroc_clinvar_sref", "auroc_brca1_sref"]].round(4).to_string(index=False))

# GPN-Star: entropy only (H is the expected surprisal of a calibrated model; shown separately)
try:
    e = pd.read_parquet(OUT / "partA_scores_gpnstar_entropy.parquet")
    r = V[V.set == "random"].merge(e, on=["chrom", "pos"], how="left")
    from lib import RES
    lv = pd.read_csv(RES / "gpnstar_entropy_levels.csv")
    srows = []
    for tag in ["P243", "M447", "V100"]:
        g = lv[lv.score == f"GPN-Star {tag} variant score"].set_index("benchmark").auroc
        srows.append(dict(model=f"GPN-Star {tag} (200M)", mean_calibrated_H_random=r[f"star_H_{tag}"].mean(),
                          n=int(r[f"star_H_{tag}"].notna().sum()), auroc_clinvar_full=g.get("ClinVar missense"),
                          auroc_mendel_full=g.get("Mendelian regulatory"), auroc_complex_full=g.get("Complex traits")))
    S = pd.DataFrame(srows); S.to_csv(OUT / "partA_gpnstar.csv", index=False); print(S.round(4).to_string(index=False))
except Exception as ex:
    print("GPN-Star table skipped:", ex)

# ---------------------------------------------------------------- rank tests and the law
def perm_p(x, y):
    """exact two-sided permutation p for Spearman rho (all n! orderings; n <= 8)."""
    r0 = stats.spearmanr(x, y).statistic
    if not np.isfinite(r0):
        return np.nan, np.nan
    if len(x) > 8:   # too many orderings to enumerate: 20,000 random permutations
        _r = np.random.default_rng(11); rs = [stats.spearmanr(x, _r.permutation(np.asarray(y))).statistic for _ in range(20000)]
        return r0, float((1 + np.sum(np.abs(rs) >= abs(r0) - 1e-12)) / 20001)
    rs = [stats.spearmanr(x, np.asarray(y)[list(p)]).statistic for p in itertools.permutations(range(len(x)))]
    return r0, float(np.mean(np.abs(rs) >= abs(r0) - 1e-12))

def law(L, A, Linf, alpha, B):
    return A * np.clip(L - Linf, 1e-9, None) ** alpha + B

tests = []
groups = {f: T[T.family == f] for f in T.family.unique()}
groups["NT v1+v2 pooled (same tokeniser, same L definition)"] = T[T.family.isin(["NT-v1", "NT-v2"])]
groups["NT multi-species checkpoints only (v2 50M-500M + v1 2.5B; post hoc grouping)"] = T[T.model.str.contains("multi-species")]
DESC = "ALL DNA checkpoints incl. GPN-MSA (DESCRIPTIVE ONLY: different tokenisers, corpora, L definitions)"
groups[DESC] = T
groups["All single-sequence DNA checkpoints, no GPN-MSA (descriptive only)"] = T[T.family != "GPN-MSA"]
for fam, g in groups.items():
    for st in ["mendel", "clinvar", "brca1", "constraint"]:
        L, E = g.L.to_numpy(), g[f"E_{st}"].to_numpy()
        rec = dict(group=fam, benchmark=st, n_models=len(g), L_min=L.min(), L_max=L.max(),
                   E_min=E.min(), E_max=E.max())
        if len(g) >= 3:
            rho, p = perm_p(L, E)
            rb = [stats.spearmanr([boots[m]["L"][b] for m in g.model], [boots[m][f"E_{st}"][b] for m in g.model]).statistic
                  for b in range(NB)]
            rec.update(spearman_L_E=rho, exact_perm_p=p, rho_boot_lo=np.nanpercentile(rb, 2.5), rho_boot_hi=np.nanpercentile(rb, 97.5),
                       min_attainable_p=2 / float(np.prod(np.arange(1, len(g) + 1))))
            rp, pp = perm_p(np.log10(g.n_params.to_numpy()), E)
            rec.update(spearman_logparams_E=rp, logparams_perm_p=pp)
        # is the spread in E larger than its own sampling noise?
        half = np.mean([(g[f"E_{st}_hi"] - g[f"E_{st}_lo"]).mean() / 2])
        rec["E_range"] = E.max() - E.min(); rec["mean_E_ci_halfwidth"] = half
        rec["law_fit"] = "not attempted: fewer than 6 points for a 4-parameter law" if len(g) < 6 else ""
        if "escriptive" in fam.lower():
            rec["law_fit"] = "not attempted: mixed L definitions"
        if len(g) >= 6 and "escriptive" not in fam.lower():
            fits = []
            for b in range(-1, 200):
                Lb = L if b < 0 else np.array([boots[m]["L"][b] for m in g.model])
                Eb = E if b < 0 else np.array([boots[m][f"E_{st}"][b] for m in g.model])
                best = None
                for a0 in [0.3, 1, 3]:
                    for li in [Lb.min() - 0.5, Lb.min() - 0.05, 0.0]:
                        try:
                            pr, _ = optimize.curve_fit(law, Lb, Eb, p0=[0.1, li, a0, Eb.min()],
                                                       bounds=([-10, -5, 0.01, -1], [10, Lb.min() - 1e-6, 50, 1]), maxfev=20000)
                            sse = ((law(Lb, *pr) - Eb) ** 2).sum()
                            if best is None or sse < best[0]:
                                best = (sse, pr)
                        except Exception:
                            pass
                if best is not None:
                    fits.append((b, best[0], *best[1]))
            F = pd.DataFrame(fits, columns=["boot", "sse", "A", "Linf", "alpha", "B"])
            if len(F) and (F.boot == -1).any():
                pt = F[F.boot == -1].iloc[0]; fb = F[F.boot >= 0]
                lin = np.polyfit(L, E, 1); sse_lin = ((np.polyval(lin, L) - E) ** 2).sum(); sse_c = ((E - E.mean()) ** 2).sum()
                rec.update(alpha=pt.alpha, alpha_lo=fb.alpha.quantile(.025), alpha_hi=fb.alpha.quantile(.975),
                           Linf=pt.Linf, Linf_lo=fb.Linf.quantile(.025), Linf_hi=fb.Linf.quantile(.975),
                           sse_law=pt.sse, sse_linear=sse_lin, sse_constant=sse_c, linear_slope=lin[0])
                ident = (fb.alpha.quantile(.975) / max(fb.alpha.quantile(.025), 1e-9) < 5) and rec["E_range"] > 2 * half
                rec["law_fit"] = "identifiable" if ident else "fitted but NOT identifiable (alpha/L_inf intervals hit the bounds or E range within noise)"
        tests.append(rec)
R = pd.DataFrame(tests); R.to_csv(OUT / "partA_tests.csv", index=False)
print(R.round(4).to_string(index=False))

# ---------------------------------------------------------------- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 4, figsize=(20, 4.6), sharex=True)
col = {"NT-v2": "#1f77b4", "NT-v1": "#ff7f0e", "HyenaDNA": "#2ca02c", "GPN-MSA": "#d62728"}
for a_, st, ttl in zip(ax, ["mendel", "clinvar", "brca1", "constraint"], ["TraitGym Mendelian regulatory (n=3,380)", "ClinVar missense (fixed 6,000 subsample)", "BRCA1 saturation genome editing, LoF (all SNVs)", "Constraint: 1 - Spearman(-H, phyloP), random sites"]):
    for fam, g in T.groupby("family"):
        g = g.sort_values("n_params")
        a_.errorbar(g.L, g[f"E_{st}"], yerr=[g[f"E_{st}"] - g[f"E_{st}_lo"], g[f"E_{st}_hi"] - g[f"E_{st}"]],
                    xerr=1.96 * g.L_se, fmt="o-" if len(g) > 1 else "o", color=col.get(fam, "k"), label=fam, capsize=2, lw=1)
        for _, r_ in g.iterrows():
            a_.annotate(f"{r_.n_params/1e6:.0f}M" if r_.n_params < 1e9 else f"{r_.n_params/1e9:.1f}B", (r_.L, r_[f"E_{st}"]), fontsize=6, xytext=(3, 3), textcoords="offset points")
    a_.axhline(0.5 if st != "constraint" else 1.0, color="grey", ls=":", lw=0.8); a_.set_title(ttl, fontsize=9)
    a_.set_xlabel("L, bits/nt (3,000 fixed random hg38 sites)")
ax[0].set_ylabel("E_bio = 1 - AUROC of the model's own llr"); ax[0].legend(fontsize=7)
fig.suptitle("Part A: pseudo-perplexity versus downstream error. Families differ in conditioning; compare within a colour.", fontsize=9)
fig.tight_layout(); fig.savefig(FIG / "partA_L_vs_E.png", dpi=160); fig.savefig(FIG / "partA_L_vs_E.pdf")
