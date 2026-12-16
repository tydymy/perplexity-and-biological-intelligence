"""EXPLORATORY (post hoc, label-selected sites; motivated the pre-specified analysis, not part of it):
mean -log2 p(ref) at the positions of the 6,000 ClinVar-subsample variants vs at the 3,000 random sites."""
import glob, os, numpy as np, pandas as pd
from lib import OUT, BASES
V = pd.read_parquet(OUT / "partA_variants.parquet").astype({"chrom": str}); bi = {b: i for i, b in enumerate(BASES)}; rows = []
for f in sorted(glob.glob(str(OUT / "partA_scores" / "*.parquet"))):
    s = pd.read_parquet(f).astype({"chrom": str}); r = dict(model=os.path.basename(f)[:-8])
    for st in ["random", "clinvar", "mendel"]:
        v = V[V.set == st].drop_duplicates(["chrom", "pos"]).merge(s.drop(columns=["ref"]), on=["chrom", "pos"]); P = np.clip(v[[f"p_{b}" for b in BASES]].to_numpy(float), 1e-12, None)
        x = -np.log2(P[np.arange(len(v)), v.ref.map(bi).to_numpy()]); r[f"L_{st}_sites"] = np.nanmean(x)
        if st == "clinvar":
            for lab, nm in [(1, "pathogenic"), (0, "benign")]: r[f"L_clinvar_{nm}_sites"] = np.nanmean(x[(v.y == lab).to_numpy()])
    rows.append(r)
T = pd.DataFrame(rows).sort_values("L_random_sites"); T.to_csv(OUT / "exploratory_clinvar_site_L.csv", index=False); print(T.round(3).to_string(index=False))
