"""NT ladder, token-level 6-mer llr with 5,994-bp context (single centred frame) on Mendelian and
BRCA1 SGE: AUROC per checkpoint, against L (Part A, bits/nt) and against the Part A marginalised
score; rank tests (exact permutation) within NT-v2, the multi-species group, and all NT."""
import glob, itertools
import numpy as np, pandas as pd
from scipy import stats
from lib import OUT, auroc
Ld = pd.read_csv(OUT / "partA_ladder.csv").set_index("model")
sge = pd.read_parquet(OUT / "layers" / "sge.parquet")
sge = sge[(sge.gene == "BRCA1") & sge.primary].groupby(["chrom", "pos", "ref", "alt"], as_index=False).agg(effect=("effect", "mean"), consequence=("consequence", "first"))
med = sge.groupby("consequence").effect.median(); sge["lof"] = (sge.effect > (med["synonymous"] + med["nonsense"]) / 2).astype(float); sge["chrom"] = sge.chrom.astype(str)
rng = np.random.default_rng(17); rows = []; boots = {}
for f in sorted(glob.glob(str(OUT / "nt_tok_*_ctx5994_f1.parquet"))):
    st, m = f.split("nt_tok_")[1].split("_nucleotide")[0], "nucleotide" + f.split("_nucleotide")[1].split("_ctx")[0]
    d = pd.read_parquet(f); d["chrom"] = d.chrom.astype(str)
    if st == "brca1":
        d = d.drop(columns=["y"]).merge(sge[["chrom", "pos", "ref", "alt", "lof"]], on=["chrom", "pos", "ref", "alt"]).rename(columns={"lof": "y"})
    d = d[np.isfinite(d.llr_token) & d.y.notna()]; y = d.y.to_numpy().astype(int); tk = -d.llr_token.to_numpy()
    idx = rng.integers(0, len(d), (500, len(d))); bt = np.array([auroc(y[i], tk[i]) for i in idx]); boots[(st, m)] = bt
    rows.append(dict(benchmark=st, model=m, family=Ld.loc[m, "family"], L=Ld.loc[m, "L"], n=len(d), auroc_token_llr_6kb=auroc(y, tk), lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5),
                     auroc_marginal_partA=Ld.loc[m, f"auroc_{st}"]))
T = pd.DataFrame(rows).sort_values(["benchmark", "L"], ascending=[True, False]); T["E_token"] = 1 - T.auroc_token_llr_6kb
T.to_csv(OUT / "nt_token_6k_ladder.csv", index=False); pd.set_option("display.width", 250); print(T.round(3).to_string(index=False))
tests = []
for st, G in T.groupby("benchmark"):
    for name, g in [("NT-v2 (4 sizes)", G[G.family == "NT-v2"]), ("NT multi-species (v2 + v1 2.5B; post hoc)", G[G.model.str.contains("multi-species")]), ("all NT checkpoints scored", G)]:
        if len(g) < 3: continue
        r0 = stats.spearmanr(g.L, g.E_token).statistic
        ps = [stats.spearmanr(g.L, g.E_token.to_numpy()[list(p)]).statistic for p in itertools.permutations(range(len(g)))]
        rb = [stats.spearmanr(g.L, [1 - boots[(st, m)][b] for m in g.model]).statistic for b in range(500)]
        tests.append(dict(benchmark=st, group=name, n_models=len(g), E_min=g.E_token.min(), E_max=g.E_token.max(), spearman_L_E=r0,
                          exact_perm_p=float(np.mean(np.abs(ps) >= abs(r0) - 1e-12)), rho_boot_lo=np.nanpercentile(rb, 2.5), rho_boot_hi=np.nanpercentile(rb, 97.5)))
R = pd.DataFrame(tests); R.to_csv(OUT / "nt_token_6k_tests.csv", index=False); print(R.round(3).to_string(index=False))
