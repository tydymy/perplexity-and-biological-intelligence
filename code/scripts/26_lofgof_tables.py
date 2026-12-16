"""Assemble the LoF/GoF variant tables with hg38 alleles and annotate them (GPN-MSA, phyloP).
set G: ClinVar P/LP (and B/LB) missense SNVs in genes with exactly one curated mechanism class.
set V: variant-level LOF/GOF missense (Gerasimavicius 2022 HGMD_variant_level), mapped to every
       hg38 SNV that encodes the same UniProt change in the AlphaMissense hg38 table; benign =
       ClinVar B/LB missense in the same proteins.
"""
import numpy as np, pandas as pd
from lib import NEW, OUT, annotate
B = NEW / "lofgof" / "badonyi_marsh2024_osf_z4dcp"
g2u = pd.read_csv(B / "gene_to_uniprot_2023_02.tsv", sep="\t")
print(g2u.columns.tolist())
gc, uc = g2u.columns[0], g2u.columns[1]
cls = pd.read_parquet(OUT / "lofgof_gene_classes.parquet")
cls = cls.merge(g2u.rename(columns={gc: "gene", uc: "uniprot_id"})[["gene", "uniprot_id"]], on="gene", how="left")
c = pd.read_parquet(OUT / "lofgof_clinvar_missense_all.parquet").rename(columns={"chr": "chrom"})
c = c[c.chrom != "MT"].copy(); c["pos"] = c.pos.astype(int)
c["path"] = c["class"].isin(["P", "LP"]).astype(int)
G = c.merge(cls.dropna(subset=["uniprot_id"]).drop_duplicates("uniprot_id"), on="uniprot_id", how="inner")
G = G[G.gene_class.isin(["lof", "gof", "dn"])].drop_duplicates(["chrom", "pos", "ref", "alt"])
print("set G:\n", G.groupby(["gene_class", "path"]).agg(n=("pos", "size"), genes=("gene", "nunique")))
G = annotate(G[["chrom", "pos", "ref", "alt", "gene", "uniprot_id", "gene_class", "path", "class", "aa_change", "uniprot_res"]])
G.to_parquet(OUT / "layers" / "lofgof_G.parquet", index=False)

V = pd.read_parquet(OUT / "lofgof_V_protein.parquet")
am = pd.read_parquet(OUT / "comparators" / "am_protein_subset.parquet")
V["protein_variant"] = V.Uniprot_variant.astype(str)
m = V.merge(am, left_on=["Uniprot_id", "protein_variant"], right_on=["uniprot_id", "protein_variant"], how="left")
print("set V: protein variants", len(V), "mapped to >=1 hg38 SNV:", m.dropna(subset=["pos"]).groupby(["Uniprot_id", "protein_variant"]).ngroups)
m = m.dropna(subset=["pos"]).copy(); m["pos"] = m.pos.astype(int)
pv = m[["chrom", "pos", "ref", "alt", "Gene", "Uniprot_id", "protein_variant", "Disease_mechanism", "Inheritance", "am_pathogenicity"]].rename(
    columns={"Gene": "gene", "Uniprot_id": "uniprot_id", "Disease_mechanism": "mech"})
pv["path"] = 1
ben = c[(c.path == 0) & c.uniprot_id.isin(set(V.Uniprot_id))][["chrom", "pos", "ref", "alt", "uniprot_id", "aa_change", "uniprot_res"]].copy()
ben["protein_variant"] = ben.aa_change.str.split("/").str[0] + ben.uniprot_res.astype(str) + ben.aa_change.str.split("/").str[1]
ben["mech"] = "benign"; ben["path"] = 0
ben = ben.merge(am.groupby(["chrom", "pos", "ref", "alt"], as_index=False).am_pathogenicity.mean().assign(chrom=lambda x: x.chrom.astype(str)),
                on=["chrom", "pos", "ref", "alt"], how="left")
ben = ben.merge(V[["Uniprot_id", "Gene"]].drop_duplicates("Uniprot_id").rename(columns={"Uniprot_id": "uniprot_id", "Gene": "gene"}), on="uniprot_id")
Vt = pd.concat([pv, ben[pv.columns.intersection(ben.columns)]], ignore_index=True)
Vt["chrom"] = Vt.chrom.astype(str)
Vt = annotate(Vt)
Vt.to_parquet(OUT / "layers" / "lofgof_V.parquet", index=False)
print(Vt.groupby("mech").agg(snvs=("pos", "size"), variants=("protein_variant", "nunique"), genes=("gene", "nunique"), gpn=("s_ref", lambda s: s.notna().mean())))
