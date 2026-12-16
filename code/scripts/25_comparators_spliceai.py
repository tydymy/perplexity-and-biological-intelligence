"""SpliceAI (Ensembl release-110 precomputed, masked, MANE; model v1.3.1; local parquet cache in
data/spliceai_vepyr) for a variant table: max of the four delta scores, as in 27_mfass_analysis.py.
usage: 25_comparators_spliceai.py <name> <parquet>"""
import sys
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.compute as pc
from lib import DATA, OUT, bare
name, src = sys.argv[1], sys.argv[2]
d = pd.read_parquet(src).rename(columns={"chr": "chrom"})
k = pd.DataFrame({"chrom": bare(d.chrom).to_numpy(), "pos": d.pos.astype(int).to_numpy(),
                  "ref": d.ref.to_numpy(), "alt": d.alt.to_numpy()}).drop_duplicates()
parts = []
for c, g in k.groupby("chrom"):
    f = DATA / "spliceai_vepyr" / f"chr{c}.parquet"
    if not f.exists():
        continue
    t = pq.read_table(f, columns=["start", "allele_string", "ds_ag", "ds_al", "ds_dg", "ds_dl"],
                      filters=[("start", ">=", int(g.pos.min())), ("start", "<=", int(g.pos.max()))]).to_pandas()
    t = t[t.start.isin(set(g.pos))]
    for col in ["ds_ag", "ds_al", "ds_dg", "ds_dl"]:
        t[col] = pd.to_numeric(t[col], errors="coerce")
    t["SpliceAI"] = t[["ds_ag", "ds_al", "ds_dg", "ds_dl"]].max(axis=1)
    t[["ref", "alt"]] = t.allele_string.str.split("/", expand=True)
    t["chrom"] = c; t["pos"] = t.start.astype(int)
    parts.append(t.groupby(["chrom", "pos", "ref", "alt"], as_index=False).SpliceAI.max())
m = k.merge(pd.concat(parts), on=["chrom", "pos", "ref", "alt"], how="inner")
m.to_parquet(OUT / "comparators" / f"{name}_SpliceAI.parquet", index=False)
print(name, "SpliceAI rows", len(m), "of", len(k))
