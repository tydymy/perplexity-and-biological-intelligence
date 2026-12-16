"""Merge the evo2_7b passes into partA_scores/evo2-7b.parquet and check our site-level llr
(next-nucleotide distribution, both strands, 1,024-nt context) against the benchmark's RELEASED
Evo2_7B columns on the same variants (ClinVar fixed 6,000 subsample; Mendelian 3,380)."""
import glob
import numpy as np, pandas as pd
from scipy import stats
from lib import MAIN, OUT, BASES, auroc, bare
parts = [pd.read_parquet(f) for f in sorted(glob.glob(str(OUT / "evo2_parts" / "evo2-7b_part*.parquet")))]
s = pd.concat(parts).drop_duplicates(["chrom", "pos"]); s.to_parquet(OUT / "partA_scores" / "evo2-7b.parquet", index=False)
print("sites", len(s), "from", len(parts), "parts"); s["chrom"] = bare(s.chrom).to_numpy()
V = pd.read_parquet(OUT / "partA_variants.parquet"); V["chrom"] = bare(V.chrom).to_numpy(); bi = {b: i for i, b in enumerate(BASES)}
rng = np.random.default_rng(21); rows = []
for setname, d in [("mendel", "omim_traitgym"), ("clinvar", "clinvar_vs_benign")]:
    t = pd.read_parquet(MAIN / "data" / d / "test.parquet"); t["chrom"] = bare(t.chrom).to_numpy()
    for col in ["Evo2_7B", "Evo2_40B"]:
        t[col] = -pd.read_parquet(MAIN / "data" / d / "predictions" / f"{col}.parquet").iloc[:, 0].to_numpy(float)
    v = V[V.set == setname].merge(t[["chrom", "pos", "ref", "alt", "Evo2_7B", "Evo2_40B"]], on=["chrom", "pos", "ref", "alt"], how="left").merge(s.drop(columns=["ref"]), on=["chrom", "pos"], how="inner")
    P = np.clip(v[[f"p_{b}" for b in BASES]].to_numpy(float), 1e-12, None); n = np.arange(len(v))
    v["ours"] = np.log2(P[n, v.ref.map(bi).to_numpy()]) - np.log2(P[n, v.alt.map(bi).to_numpy()])
    v = v[np.isfinite(v.ours) & np.isfinite(v.Evo2_7B)]
    if len(v) < 50: continue
    y = v.y.to_numpy().astype(int); idx = rng.integers(0, len(v), (1000, len(v)))
    A = {k: np.array([auroc(y[i], v[k].to_numpy()[i]) for i in idx]) for k in ["ours", "Evo2_7B", "Evo2_40B"]}
    rows.append(dict(set=setname, n=len(v), n_pos=int(y.sum()), auroc_ours_7B=auroc(y, v.ours.to_numpy()), ours_lo=np.percentile(A["ours"], 2.5), ours_hi=np.percentile(A["ours"], 97.5),
                     auroc_released_7B=auroc(y, v.Evo2_7B.to_numpy()), rel_lo=np.percentile(A["Evo2_7B"], 2.5), rel_hi=np.percentile(A["Evo2_7B"], 97.5),
                     diff=auroc(y, v.ours.to_numpy()) - auroc(y, v.Evo2_7B.to_numpy()), d_lo=np.percentile(A["ours"] - A["Evo2_7B"], 2.5), d_hi=np.percentile(A["ours"] - A["Evo2_7B"], 97.5),
                     spearman_ours_vs_released=stats.spearmanr(v.ours, v.Evo2_7B).statistic, auroc_released_40B_same_variants=auroc(y, v.Evo2_40B.to_numpy())))
T = pd.DataFrame(rows); T.to_csv(OUT / "evo2_7b_sanity.csv", index=False); pd.set_option("display.width", 250); print(T.round(3).to_string(index=False))
