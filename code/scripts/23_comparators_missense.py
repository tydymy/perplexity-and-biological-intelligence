"""Extract AlphaMissense (Zenodo 8208688, hg38) and REVEL v1.3 (Zenodo 7072866) for the
benchmark variants. Real downloaded files only; run in isolated mode (./runI.sh).
usage: runI.sh 23_comparators_missense.py am|revel
REVEL lists one row per (variant, amino-acid change); where a variant has several rows the
maximum is kept. AlphaMissense: mean over rows of the same variant (canonical transcripts).
"""
import sys, zipfile
import numpy as np, pandas as pd
from lib import NEW, OUT, PROTEINGYM_DATA, RES, bare

which = sys.argv[1]
(OUT / "comparators").mkdir(exist_ok=True)
want = {}
for name, f in [("clinvar", RES / "variants.parquet"), ("sge", RES / "variants_sge.parquet"),
                ("lofgofclinvar", OUT / "lofgof_clinvar_missense_all.parquet"),
                ("lofgofV", OUT / "layers" / "lofgof_V.parquet")]:
    d = pd.read_parquet(f)
    d = d.rename(columns={"chr": "chrom"})
    k = pd.DataFrame({"chrom": bare(d.chrom).to_numpy(), "pos": d.pos.astype(int).to_numpy(),
                      "ref": d.ref.to_numpy(), "alt": d.alt.to_numpy()}).drop_duplicates()
    want[name] = k
allk = pd.concat(want.values()).drop_duplicates()
poskey = set(zip(allk.chrom, allk.pos))
print({k: len(v) for k, v in want.items()}, len(allk), flush=True)

if which == "am":
    V = pd.read_parquet(OUT / "lofgof_V_protein.parquet")
    ref = pd.read_csv(PROTEINGYM_DATA / "raw" / "DMS_substitutions.csv")
    uni = set(V.Uniprot_id) | {"Q9BXL7"}
    keep, prot = [], []
    for ch in pd.read_csv(NEW / "alphamissense" / "AlphaMissense_hg38.tsv.gz", sep="\t", skiprows=3,
                          chunksize=4_000_000, dtype={"#CHROM": str}):
        ch = ch.rename(columns={"#CHROM": "chrom", "POS": "pos", "REF": "ref", "ALT": "alt"})
        ch["chrom"] = ch.chrom.str.removeprefix("chr")
        m = np.fromiter(((c, p) in poskey for c, p in zip(ch.chrom, ch.pos)), bool, len(ch))
        keep.append(ch[m]); prot.append(ch[ch.uniprot_id.isin(uni)])
        print(len(keep), sum(len(x) for x in keep), sum(len(x) for x in prot), flush=True)
    a = pd.concat(keep); pr = pd.concat(prot)
    pr.to_parquet(OUT / "comparators" / "am_protein_subset.parquet", index=False)
    a = a.groupby(["chrom", "pos", "ref", "alt"], as_index=False).am_pathogenicity.mean()
    for name, k in want.items():
        m = k.merge(a, on=["chrom", "pos", "ref", "alt"], how="inner")
        col = "AlphaMissense_zenodo" if name == "clinvar" else "AlphaMissense"
        m.rename(columns={"am_pathogenicity": col}).to_parquet(OUT / "comparators" / f"{name}_{col}.parquet", index=False)
        print(name, "AlphaMissense rows", len(m), "of", len(k))
else:
    keep = []
    z = zipfile.ZipFile(NEW / "revel" / "revel-v1.3_all_chromosomes.zip")
    with z.open("revel_with_transcript_ids") as fh:
        for ch in pd.read_csv(fh, chunksize=4_000_000, dtype={"chr": str, "grch38_pos": str},
                              usecols=["chr", "grch38_pos", "ref", "alt", "REVEL"]):
            ch = ch[ch.grch38_pos.str.isdigit()]
            pos = ch.grch38_pos.astype(int).to_numpy()
            m = np.fromiter(((c, p) in poskey for c, p in zip(ch.chr, pos)), bool, len(ch))
            x = ch[m].copy(); x["pos"] = pos[m]
            keep.append(x.rename(columns={"chr": "chrom"})[["chrom", "pos", "ref", "alt", "REVEL"]])
            print(len(keep), sum(len(x) for x in keep), flush=True)
    a = pd.concat(keep).groupby(["chrom", "pos", "ref", "alt"], as_index=False).REVEL.max()
    for name, k in want.items():
        m = k.merge(a, on=["chrom", "pos", "ref", "alt"], how="inner")
        m.to_parquet(OUT / "comparators" / f"{name}_REVEL.parquet", index=False)
        print(name, "REVEL rows", len(m), "of", len(k))
