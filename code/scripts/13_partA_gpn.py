"""Part A: alignment-conditioned models on the same fixed site set, from released files (CPU).
GPN-MSA: full per-site distribution (tabix on the released LLR file) -> s_ref, H, llr.
GPN-Star P243/M447/V100 (200M): only the calibrated-entropy track is released, so only H."""
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.dataset as ds
from lib import OUT, DATA, gpn_site, BASES
s = pd.read_parquet(OUT / "partA_sites.parquet")
g = gpn_site(s)
out = s.merge(g.drop(columns=["gref"]), on=["chrom", "pos"], how="left")
out["model"] = "songlab/gpn-msa-sapiens"; out["n_params"] = 85749510
out.to_parquet(OUT / "partA_scores" / "gpn-msa-sapiens.parquet", index=False)
print("GPN-MSA coverage", out.p_A.notna().mean(), flush=True)
MODELS = {"P243": "gpn-star-hg38-p243-200m", "M447": "gpn-star-hg38-m447-200m", "V100": "gpn-star-hg38-v100-200m"}
res = s.copy()
for tag, folder in MODELS.items():
    parts = []
    for c, grp in s.groupby("chrom"):
        f = DATA / "gpn_star_scores" / "data" / folder / "entropy" / f"entropy_chr{c}.parquet"
        if not f.exists():
            continue
        t = ds.dataset(f).to_table(columns=["pos", "entropy_calibrated"],
                                   filter=ds.field("pos").isin(grp.pos.to_numpy())).to_pandas()
        t["chrom"] = c; parts.append(t)
    e = pd.concat(parts).rename(columns={"entropy_calibrated": f"star_H_{tag}"})
    res = res.merge(e, on=["chrom", "pos"], how="left")
    print(tag, res[f"star_H_{tag}"].notna().mean(), flush=True)
res.to_parquet(OUT / "partA_scores_gpnstar_entropy.parquet", index=False)
