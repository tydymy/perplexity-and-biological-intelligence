"""CADD v1.7 GRCh38 raw scores for a variant table, by remote tabix (HTTP range requests) against
https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz
(the 87 GB file is not downloaded; the 2.8 MB index is cached in data_new/cadd).
usage: 24_comparators_cadd.py <name> <parquet with chrom,pos,ref,alt> [nproc]
"""
import os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from lib import NEW, OUT, TABIX, bare, _merge_intervals

URL = "https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz"
name, src = sys.argv[1], sys.argv[2]
nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
d = pd.read_parquet(src).rename(columns={"chr": "chrom"})
k = pd.DataFrame({"chrom": bare(d.chrom).to_numpy(), "pos": d.pos.astype(int).to_numpy(),
                  "ref": d.ref.to_numpy(), "alt": d.alt.to_numpy()}).drop_duplicates()
regs = []
for c, g in k.groupby("chrom"):
    for a, b in _merge_intervals(g.pos.to_numpy(), 300):
        regs.append(f"{c}:{a}-{b}")
print(name, len(k), "variants", len(regs), "regions", flush=True)
os.chdir(NEW / "cadd")


def fetch(chunk):
    out = []
    for i in range(0, len(chunk), 40):
        for attempt in range(4):
            r = subprocess.run([TABIX, URL, *chunk[i:i + 40]], capture_output=True, text=True)
            if r.returncode == 0:
                out.append(r.stdout); break
        else:
            raise RuntimeError(r.stderr[-300:])
    return "".join(out)


parts = [regs[i::nproc] for i in range(nproc)]
with ThreadPoolExecutor(nproc) as ex:
    txt = "".join(ex.map(fetch, parts))
rows = [l.split("\t") for l in txt.splitlines() if l and not l.startswith("#")]
c = pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt", "CADD", "CADD_phred"])
c["pos"] = c.pos.astype(int); c["CADD"] = c.CADD.astype(float); c["CADD_phred"] = c.CADD_phred.astype(float)
m = k.merge(c.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="inner")
(OUT / "comparators").mkdir(exist_ok=True)
m[["chrom", "pos", "ref", "alt", "CADD"]].to_parquet(OUT / "comparators" / f"{name}_CADD.parquet", index=False)
print(name, "CADD rows", len(m), "of", len(k), flush=True)
