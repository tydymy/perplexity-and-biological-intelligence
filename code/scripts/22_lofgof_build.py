"""LoF / GoF labelled sets (no labels are invented here; each comes from a published file).

set G (gene-level mechanism): Badonyi & Marsh 2024 (PLOS ONE e0307312, OSF Z4DCP) table_S1 gene
   classes (literature-curated lof / gof / dn, with PMID) x their ClinVar 2023-06-03 GRCh38 table.
   Pathogenic = ClinVar P/LP missense in genes with exactly one class; benign = ClinVar B/LB
   missense in the same genes. The mechanism label belongs to the GENE, not the variant.
set V (variant-level mechanism): Gerasimavicius, Livesey & Marsh 2022 (Nat Commun; OSF H62FQ)
   sheet HGMD_variant_level: missense variants labelled LOF / GOF (labels originate from the
   Bayrak et al. 2021 text-mined HGMD database). Protein-level (UniProt change); mapped to hg38
   SNVs through the AlphaMissense hg38 table (same UniProt id and protein change) in step 23.
Outputs: scoped/results/lofgof_G.parquet, lofgof_V_protein.parquet
"""
import numpy as np, pandas as pd
from lib import NEW, OUT

B = NEW / "lofgof" / "badonyi_marsh2024_osf_z4dcp"
t = pd.read_csv(B / "table_S1.csv", encoding="latin-1")
cls = t.groupby("gene")["class"].agg(lambda s: "+".join(sorted(set(s))))
g2u = None
import glob
print([f.split("/")[-1] for f in glob.glob(str(B / "*"))])
c = pd.read_csv(B / "clinvar_all_uniprot_2023-06-03.tsv.gz", sep="\t", dtype={"chr": str})
c = c[c.consequence.astype(str).str.split(",").str[0].eq("missense_variant") & c["class"].isin(["P", "LP", "B", "LB"])
      & c.ref.isin(list("ACGT")) & c.alt.isin(list("ACGT"))].copy()
print("ClinVar missense P/LP/B/LB SNVs:", len(c))
c.to_parquet(OUT / "lofgof_clinvar_missense_all.parquet", index=False)

G = pd.read_excel(NEW / "lofgof" / "gerasimavicius2022_osf_h62fq" / "DiseaseMech_Stability_VEPS.xlsx",
                  sheet_name="HGMD_variant_level", engine="openpyxl")
print(G.shape, G.columns.tolist()); print(G.groupby(["Disease_mechanism", "Inheritance"]).size())
G[["Gene", "Uniprot_id", "Uniprot_position", "Uniprot_variant", "Inheritance", "Disease_mechanism"]].to_parquet(
    OUT / "lofgof_V_protein.parquet", index=False)
# gene symbol for the ClinVar table comes from the UniProt id: use the Gerasimavicius / AlphaMissense ids later;
# here keep the gene-class table keyed by gene symbol
cls.rename("gene_class").reset_index().to_parquet(OUT / "lofgof_gene_classes.parquet", index=False)
print(cls.value_counts())
