"""Pangolin precomputed masked SNV scores (Zenodo 10.5281/zenodo.15649338, Wagner & Neverov 2025;
a THIRD-PARTY genome-wide run of Pangolin, hg38, one TSV per Ensembl gene). Only the members for
genes overlapping the benchmark variants are read, by HTTP range, from the 13 GB archive.
Score = max(gain_score, |loss_score|); if a variant lies in several genes, the maximum.
Run isolated: ./runI.sh 27_comparators_pangolin.py <name> <parquet>"""
import gzip, io, sys, zipfile, hashlib
import numpy as np, pandas as pd
from httpzip import HttpFile
from lib import DATA, NEW, OUT, bare

URL = "https://zenodo.org/api/records/15649338/files/Pangolin_hg38_snvs_masked.zip/content"
name, src = sys.argv[1], sys.argv[2]
d = pd.read_parquet(src).rename(columns={"chr": "chrom"})
k = pd.DataFrame({"chrom": bare(d.chrom).to_numpy(), "pos": d.pos.astype(int).to_numpy(),
                  "ref": d.ref.to_numpy(), "alt": d.alt.to_numpy()}).drop_duplicates()
g = pd.read_csv(DATA / "gencode" / "gencode.v46.basic.annotation.gtf.gz", sep="\t", comment="#", header=None,
                usecols=[0, 2, 3, 4, 8], names=["chrom", "feat", "start", "end", "attr"])
g = g[g.feat == "gene"].copy()
g["gid"] = g.attr.str.extract(r'gene_id "([^".]+)')[0]
g["chrom"] = g.chrom.str.removeprefix("chr")
z = zipfile.ZipFile(io.BufferedReader(HttpFile(URL), 1 << 20))
have = {i.filename.split("/")[-1].split(".")[0]: i for i in z.infolist() if i.filename.endswith(".tsv.gz")}
need = set()
for c, v in k.groupby("chrom"):
    gg = g[g.chrom == c]
    p = v.pos.to_numpy()
    for s, e, gid in zip(gg.start, gg.end, gg.gid):
        if gid in have and ((p >= s) & (p <= e)).any():
            need.add(gid)
print(name, len(k), "variants in", len(need), "genes with a Pangolin file", flush=True)
cache = NEW / "pangolin" / "members"; cache.mkdir(parents=True, exist_ok=True)
key = set(zip(k.chrom, k.pos))
parts = []
for i, gid in enumerate(sorted(need)):
    f = cache / f"{gid}.tsv.gz"
    if not f.exists():
        f.write_bytes(z.read(have[gid]))
    t = pd.read_csv(f, sep="\t", dtype={0: str})
    t.columns = [c.lower().lstrip("#") for c in t.columns]
    t["chrom"] = t.chrom.astype(str).str.removeprefix("chr")
    t = t[[(c, p) in key for c, p in zip(t.chrom, t.pos)]]
    t["Pangolin"] = np.maximum(t.gain_score.astype(float), t.loss_score.astype(float).abs())
    parts.append(t[["chrom", "pos", "ref", "alt", "Pangolin"]])
    if i % 100 == 0:
        print(i, len(need), flush=True)
a = pd.concat(parts).groupby(["chrom", "pos", "ref", "alt"], as_index=False).Pangolin.max()
m = k.merge(a, on=["chrom", "pos", "ref", "alt"], how="inner")
m.to_parquet(OUT / "comparators" / f"{name}_Pangolin.parquet", index=False)
print(name, "Pangolin rows", len(m), "of", len(k), flush=True)
