"""Summarise the NT-2.5B-multi-species protocol diagnostic on the fixed ClinVar subsample:
AUROC of each scoring variant versus the benchmark's released NT_2.5B_MS column, same variants."""
import glob
import numpy as np, pandas as pd
from scipy import stats
from lib import MAIN, OUT, auroc, bare
t = pd.read_parquet(MAIN / "data" / "clinvar_vs_benign" / "test.parquet"); t["chrom"] = bare(t.chrom).to_numpy()
t["released"] = -pd.read_parquet(MAIN / "data" / "clinvar_vs_benign" / "predictions" / "NT_2.5B_MS.parquet").iloc[:, 0].to_numpy(float)
rng = np.random.default_rng(9); rows = []
for f in sorted(glob.glob(str(OUT / "nt_diag_*.parquet"))):
    d = pd.read_parquet(f).merge(t[["chrom", "pos", "ref", "alt", "released"]], on=["chrom", "pos", "ref", "alt"], how="left")
    d = d[np.isfinite(d.llr_marg) & np.isfinite(d.llr_token) & np.isfinite(d.released)]; y = d.y.to_numpy().astype(int)
    S = {"marginalised base llr (Part A protocol)": -d.llr_marg.to_numpy(), "token-level 6-mer llr": -d.llr_token.to_numpy(), "released NT_2.5B_MS column": d.released.to_numpy()}
    idx = rng.integers(0, len(d), (500, len(d))); B = {k: np.array([auroc(y[i], v[i]) for i in idx]) for k, v in S.items()}
    for k, v in S.items():
        dd = B[k] - B["released NT_2.5B_MS column"]
        rows.append(dict(run=f.split("nt_diag_")[1][:-8], score=k, n=len(d), auroc=auroc(y, v), lo=np.percentile(B[k], 2.5), hi=np.percentile(B[k], 97.5),
                         minus_released=auroc(y, v) - auroc(y, S["released NT_2.5B_MS column"]), d_lo=np.percentile(dd, 2.5), d_hi=np.percentile(dd, 97.5),
                         spearman_with_released=stats.spearmanr(v, S["released NT_2.5B_MS column"]).statistic))
T = pd.DataFrame(rows); T.to_csv(OUT / "nt_diag_summary.csv", index=False); pd.set_option("display.width", 250); print(T.round(3).to_string(index=False))
