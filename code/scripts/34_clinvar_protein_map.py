"""Map the fixed Part A ClinVar missense subsample (6,000 variants) to UniProt protein changes via
the AlphaMissense hg38 table, and attach the reviewed human UniProt sequence (release in
data_new/uniprot/headers.txt). Variants whose stated wild-type residue does not match the
downloaded sequence are dropped (counted). Run isolated: ./runI.sh 34_clinvar_protein_map.py"""
import gzip
import numpy as np, pandas as pd
from lib import NEW, OUT, bare

V = pd.read_parquet(OUT / "partA_variants.parquet"); V = V[V.set == "clinvar"].copy()
V["chrom"] = bare(V.chrom).to_numpy(); V["pos"] = V.pos.astype(int)
poskey = set(zip(V.chrom, V.pos)); keep = []
for ch in pd.read_csv(NEW / "alphamissense" / "AlphaMissense_hg38.tsv.gz", sep="\t", skiprows=3,
                      chunksize=4_000_000, dtype={"#CHROM": str}):
    ch = ch.rename(columns={"#CHROM": "chrom", "POS": "pos", "REF": "ref", "ALT": "alt"})
    ch["chrom"] = ch.chrom.str.removeprefix("chr")
    m = np.fromiter(((c, p) in poskey for c, p in zip(ch.chrom, ch.pos)), bool, len(ch))
    keep.append(ch[m])
a = pd.concat(keep)
d = V.merge(a[["chrom", "pos", "ref", "alt", "uniprot_id", "protein_variant", "am_pathogenicity"]], on=["chrom", "pos", "ref", "alt"])
d = d.drop_duplicates(["chrom", "pos", "ref", "alt"])
seqs = {}; acc = None
with gzip.open(NEW / "uniprot" / "uniprot_human_reviewed.fasta.gz", "rt") as f:
    for l in f:
        if l[0] == ">":
            acc = l.split("|")[1]; seqs[acc] = []
        else:
            seqs[acc].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
d["seq"] = d.uniprot_id.map(seqs)
d["ppos"] = d.protein_variant.str[1:-1].astype(int); d["wt"] = d.protein_variant.str[0]; d["mt"] = d.protein_variant.str[-1]
n0 = len(d); d = d[d.seq.notna()]; n1 = len(d)
d = d[[len(s) >= p and s[p - 1] == w for s, p, w in zip(d.seq, d.ppos, d.wt)]]
print(f"clinvar subsample {len(V)}; in AlphaMissense {n0}; with UniProt sequence {n1}; WT residue matches {len(d)}; proteins {d.uniprot_id.nunique()}")
print(d.columns.tolist())
d.to_parquet(OUT / "layers" / "clinvar6k_protein.parquet", index=False)
