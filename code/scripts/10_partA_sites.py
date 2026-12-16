"""Part A: the FIXED site set on which every checkpoint's pseudo-perplexity is measured.

Four components, all hg38, all single sites:
  random   3,000 uniformly random autosomal (chr1-22) positions (seeded), >=3.1 kb from any N,
           explicitly checked to exclude all benchmark and pre-specified variant/site coordinates
  mendel   every site of the TraitGym Mendelian matched set (3,380 variants)
  clinvar  a fixed random 6,000-variant subsample of the ClinVar missense benchmark
  brca1    every site of the BRCA1 saturation-genome-editing experiment
L (log2 pseudo-perplexity) is reported on `random` (the unbiased autosomal sample of sequence) and,
separately, on the control sites of each benchmark. NOTE: this is a fixed set, not a held-out
one: hg38 is in the training data of every human-trained checkpoint, and no human sequence
absent from all of the training corpora is available locally.
"""
import numpy as np, pandas as pd
from lib import DATA, HERE, OUT, PROJECT_ROOT, RES, bare, fasta

rng = np.random.default_rng(20261124)
fai = pd.read_csv(DATA / "genome" / "hg38.fa.fai", sep="\t", header=None,
                  names=["name", "len", "off", "lb", "lw"]).set_index("name")
# Strictly autosomes chr1-22 (excluding chrX, chrY, chrM)
chroms = [f"chr{i}" for i in range(1, 23)]
w = fai.loc[chroms, "len"].to_numpy(float)
fa = fasta()

# Load benchmark variant tables first so random autosomal sites explicitly exclude their coordinates
m = pd.read_parquet(RES / "variants_tg_mendelian.parquet")[["chrom", "pos", "ref", "alt", "y"]]
m["set"] = "mendel"
c_full = pd.read_parquet(RES / "variants.parquet")[["chrom", "pos", "ref", "alt", "y"]]
s_full = pd.read_parquet(RES / "variants_sge.parquet")
s = s_full[(s_full.gene == "BRCA1") & s_full.primary][["chrom", "pos", "ref", "alt"]].drop_duplicates()
s["y"] = np.nan
s["set"] = "brca1"

exclude_coords: set[tuple[str, int]] = set()
for df_ex in (m, c_full, s_full):
    exclude_coords.update(zip(bare(df_ex["chrom"]).to_numpy(), df_ex["pos"].astype(int).to_numpy()))
for prespec_root in (PROJECT_ROOT / "prespec", HERE / "prespec"):
    for fname in ("sites.tsv", "capability_variants.tsv"):
        fp = prespec_root / fname
        if fp.exists():
            t_ex = pd.read_csv(fp, sep="\t", usecols=["chrom", "pos"], dtype={"chrom": str})
            exclude_coords.update(zip(bare(t_ex["chrom"]).to_numpy(), t_ex["pos"].astype(int).to_numpy()))

rows = []
seen_random: set[tuple[str, int]] = set()
while len(rows) < 3000:
    c = chroms[rng.choice(22, p=w / w.sum())]
    p = int(rng.integers(4000, fai.loc[c, "len"] - 4000))
    coord = (c[3:], p)
    if coord in exclude_coords or coord in seen_random:
        continue
    s_win = fa.fetch(c, p - 1 - 3100, p + 3100).upper()
    if set(s_win) <= set("ACGT"):
        seen_random.add(coord)
        rows.append(dict(set="random", chrom=c[3:], pos=p, ref=s_win[3100], alt="", y=np.nan))

# Verify 0 overlap with all benchmark/prespec coordinates and autosomes-only chr1-22
assert len(seen_random & exclude_coords) == 0, "Random autosomal site overlapped excluded benchmark coordinates!"
assert all(r["chrom"] in {str(i) for i in range(1, 23)} for r in rows), "Non-autosomal site detected!"

c_sub = c_full.iloc[np.sort(rng.choice(len(c_full), 6000, replace=False))].copy()
c_sub["set"] = "clinvar"
parts = [pd.DataFrame(rows), m, c_sub, s]
d = pd.concat(parts, ignore_index=True)
d["chrom"] = bare(d.chrom).to_numpy()
d.to_parquet(OUT / "partA_variants.parquet", index=False)
sites = d[["chrom", "pos"]].drop_duplicates().reset_index(drop=True)
sites["ref"] = [fa.fetch(f"chr{c}", int(p) - 1, int(p)).upper() for c, p in zip(sites.chrom, sites.pos)]
sites.to_parquet(OUT / "partA_sites.parquet", index=False)
print("Verified 0 overlaps across", len(exclude_coords), "excluded benchmark/prespec coordinates (autosomes chr1-22).")
print(d.groupby("set").size(), len(sites), "distinct sites")
