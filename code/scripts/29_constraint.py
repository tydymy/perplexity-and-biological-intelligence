"""Evolutionary-constraint layer: rank correlation of the position-only quantities with
phyloP / phastCons (100-way), on the 3,000 fixed random hg38 sites (unbiased) and on each
benchmark's sites, for GPN-MSA and for every Part A checkpoint. Sign convention: constraint =
-H and -s_ref, so a positive correlation means 'predictable site = conserved site'."""
import glob
import numpy as np, pandas as pd
from scipy import stats
from lib import OUT, BASES, conservation

rng = np.random.default_rng(20261124)
def rho_ci(a, b, nb=1000):
    ok = np.isfinite(a) & np.isfinite(b); a, b = a[ok], b[ok]
    r = stats.spearmanr(a, b).statistic
    bs = [stats.spearmanr(a[i], b[i]).statistic for i in (rng.integers(0, len(a), len(a)) for _ in range(nb))]
    return r, np.percentile(bs, 2.5), np.percentile(bs, 97.5), len(a)

rows = []
V = pd.read_parquet(OUT / "partA_variants.parquet"); R = V[V.set == "random"][["chrom", "pos", "ref"]]
cv = conservation(R.chrom.to_numpy(), R.pos.to_numpy())
for f in sorted(glob.glob(str(OUT / "partA_scores" / "*.parquet"))):
    s = pd.read_parquet(f); tag = f.split("/")[-1][:-8]
    d = R.merge(s.drop(columns=["ref"]), on=["chrom", "pos"], how="left")
    P = np.clip(d[[f"p_{b}" for b in BASES]].to_numpy(float), 1e-12, None)
    ri = d.ref.map({b: i for i, b in enumerate(BASES)}).to_numpy()
    q = {"-H": (P * np.log2(P)).sum(1), "-s_ref": np.log2(P[np.arange(len(d)), ri])}
    for qn, x in q.items():
        for tr in ["phyloP100way", "phastCons100way"]:
            r, lo, hi, n = rho_ci(x, cv[tr].to_numpy())
            rows.append(dict(sites="3,000 random hg38 sites", model=tag, quantity=qn, track=tr, n=n, spearman=r, lo=lo, hi=hi))
e = pd.read_parquet(OUT / "partA_scores_gpnstar_entropy.parquet")
d = R.merge(e, on=["chrom", "pos"], how="left")
for tag in ["P243", "M447", "V100"]:
    for tr in ["phyloP100way", "phastCons100way"]:
        r, lo, hi, n = rho_ci(-d[f"star_H_{tag}"].to_numpy(float), cv[tr].to_numpy())
        rows.append(dict(sites="3,000 random hg38 sites", model=f"GPN-Star {tag} (calibrated entropy)", quantity="-H", track=tr, n=n, spearman=r, lo=lo, hi=hi))
for layer in ["clinvar", "tg_mendelian", "tg_complex", "sge", "mpra", "mfass", "eqtl"]:
    d = pd.read_parquet(OUT / "layers" / f"{layer}.parquet").drop_duplicates(["chrom", "pos"])
    for qn in ["H", "s_ref"]:
        for tr in ["phyloP100", "phastCons100"]:
            r, lo, hi, n = rho_ci(-d[qn].to_numpy(float), d[tr].to_numpy(float), nb=300)
            rows.append(dict(sites=f"{layer} benchmark sites", model="gpn-msa-sapiens", quantity="-" + qn, track=tr + "way", n=n, spearman=r, lo=lo, hi=hi))
T = pd.DataFrame(rows); T.to_csv(OUT / "constraint_correlation.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 300)
print(T.round(3).to_string(index=False))
