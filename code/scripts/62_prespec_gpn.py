"""GPN-MSA site distribution at the pre-specified sites, from the released genome-wide LLR file."""
import pandas as pd
from lib import OUT, HERE, gpn_site
s = pd.read_csv(HERE / "prespec" / "sites.tsv", sep="\t", dtype={"chrom": str})[["chrom", "pos", "ref"]]
g = gpn_site(s); out = s.merge(g, on=["chrom", "pos"], how="left")
print("coverage", out.p_A.notna().mean(), "ref agreement", (out.gref == out.ref)[out.gref.notna()].mean(), flush=True)
out = out.drop(columns=["gref"]); out["model"] = "songlab/gpn-msa-sapiens"; out["n_params"] = 85749510
(OUT / "prespec_scores").mkdir(exist_ok=True); out.to_parquet(OUT / "prespec_scores" / "gpn-msa-sapiens.parquet", index=False)
