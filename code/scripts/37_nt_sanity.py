"""Pipeline sanity check: our own NT-2.5B-multi-species llr (1,002-bp context, six-frame
probability-averaged 6-mer marginalisation) versus the benchmark's RELEASED NT_2.5B_MS column,
on the same variants (Mendelian 3,380; fixed ClinVar 6,000 subsample)."""
import numpy as np, pandas as pd
from scipy import stats
from lib import MAIN, OUT, BASES, auroc, bare
rng = np.random.default_rng(3)
s = pd.read_parquet(OUT / "partA_scores" / "nucleotide-transformer-2.5b-multi-species.parquet"); s["chrom"] = bare(s.chrom).to_numpy()
V = pd.read_parquet(OUT / "partA_variants.parquet"); V["chrom"] = bare(V.chrom).to_numpy()
bi = {b: i for i, b in enumerate(BASES)}; rows = []
for setname, d in [("mendel", "omim_traitgym"), ("clinvar", "clinvar_vs_benign")]:
    t = pd.read_parquet(MAIN / "data" / d / "test.parquet"); t["chrom"] = bare(t.chrom).to_numpy()
    t["released"] = -pd.read_parquet(MAIN / "data" / d / "predictions" / "NT_2.5B_MS.parquet").iloc[:, 0].to_numpy(float)
    v = V[V.set == setname].merge(t[["chrom", "pos", "ref", "alt", "released"]], on=["chrom", "pos", "ref", "alt"], how="left")
    v = v.merge(s.drop(columns=["ref"]), on=["chrom", "pos"], how="left")
    P = np.clip(v[[f"p_{b}" for b in BASES]].to_numpy(float), 1e-12, None); n = np.arange(len(v))
    v["ours"] = np.log2(P[n, v.ref.map(bi).to_numpy()]) - np.log2(P[n, v.alt.map(bi).to_numpy()])   # -llr: higher = more damaging
    ok = np.isfinite(v.ours) & np.isfinite(v.released); v = v[ok]; y = v.y.to_numpy().astype(int)
    a_o, a_r = auroc(y, v.ours.to_numpy()), auroc(y, v.released.to_numpy())
    bo = []
    for _ in range(1000):
        i = rng.integers(0, len(v), len(v)); bo.append((auroc(y[i], v.ours.to_numpy()[i]), auroc(y[i], v.released.to_numpy()[i])))
    bo = np.array(bo); dd = bo[:, 0] - bo[:, 1]
    rows.append(dict(set=setname, n=len(v), n_pos=int(y.sum()), auroc_ours=a_o, ours_lo=np.percentile(bo[:, 0], 2.5), ours_hi=np.percentile(bo[:, 0], 97.5),
                     auroc_released=a_r, rel_lo=np.percentile(bo[:, 1], 2.5), rel_hi=np.percentile(bo[:, 1], 97.5),
                     diff=a_o - a_r, d_lo=np.percentile(dd, 2.5), d_hi=np.percentile(dd, 97.5),
                     spearman_ours_vs_released=stats.spearmanr(v.ours, v.released).statistic))
T = pd.DataFrame(rows); T.to_csv(OUT / "nt25b_sanity.csv", index=False); pd.set_option("display.width", 250); print(T.round(3).to_string(index=False))
