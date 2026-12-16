"""Part B: pseudo-perplexity quantities versus field-specific comparators, layer by layer.

usage: 21_partB.py <layer> [n_boot]
Writes scoped/results/partB_<layer>.csv (levels and paired differences, 95% block-bootstrap CI).
Every comparator is a downloaded, published score; a comparator whose file is absent is skipped
and the cell stays empty. All scores oriented higher = more damaging BEFORE any label is seen
(songlab prediction columns: higher = more tolerated, negated; AlphaMissense/REVEL/CADD-phred/
SpliceAI/phyloP natural). AUROC is signed.
"""
import sys
import numpy as np, pandas as pd
from lib import OUT, DATA, RES, DIRECTION, paired_table, bare
from vfi.data import LOWER_IS_WORSE

layer = sys.argv[1]
NB = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
OURS = ["s_alt", "llr", "s_ref", "H", "dI_gen", "dI_loc", "Iref_gen", "Iref_loc", "KL_gen", "KL_loc"]
REF = ["s_alt", "s_ref", "H", "dI_loc", "Iref_loc"]          # paired against every comparator
COMPDIR = OUT / "comparators"


def ours(d):
    return {k: DIRECTION[k] * d[k].to_numpy(float) for k in OURS}


def add_comp(d, sc, layer_name, names):
    """Merge downloaded comparator tables keyed on chrom(bare),pos,ref,alt if present."""
    key = pd.DataFrame({"chrom": bare(d.chrom).to_numpy(), "pos": d.pos.to_numpy(),
                        "ref": d.ref.to_numpy(), "alt": d.alt.to_numpy()})
    for nm in names:
        f = COMPDIR / f"{layer_name}_{nm}.parquet"
        if not f.exists():
            print(f"  comparator {nm} absent for {layer_name}: cell left empty")
            continue
        c = pd.read_parquet(f).drop_duplicates(["chrom", "pos", "ref", "alt"])
        c["chrom"] = c.chrom.astype(str)
        m = key.merge(c, on=["chrom", "pos", "ref", "alt"], how="left")
        for col in c.columns:
            if col not in ("chrom", "pos", "ref", "alt"):
                sc[col] = m[col].to_numpy(float)
                print(f"  {col}: coverage {np.isfinite(sc[col]).mean():.3f}")


def run(tag, y, sc, blocks, metrics, groups=None, subset=None, ref=REF):
    out = []
    idx = np.arange(len(y)) if subset is None else np.flatnonzero(subset)
    for m in metrics:
        t = paired_table(np.asarray(y, float)[idx], {k: v[idx] for k, v in sc.items()},
                         np.asarray(blocks)[idx], metric=m, reference=[r for r in ref if r in sc],
                         n_boot=NB, groups=None if groups is None else np.asarray(groups)[idx])
        t.insert(0, "subset", tag)
        out.append(t)
    return pd.concat(out)


res = []
d = pd.read_parquet(OUT / "layers" / f"{layer if layer not in ('sge_splice',) else 'sge'}.parquet")

if layer == "clinvar":
    sc = ours(d)
    for c in ["AlphaMissense", "CADD", "ESM-1b", "Evo2_40B", "GPN-Star-V100", "GPN-Star-M447",
              "PhyloP-V100", "PhyloP-M447", "NT_2.5B_MS"]:
        sc[c] = (-1 if c in LOWER_IS_WORSE else 1) * d[c].to_numpy(float)
    sc["phyloP100"] = d.phyloP100.to_numpy(float)
    add_comp(d, sc, "clinvar", ["REVEL", "AlphaMissense_zenodo"])
    res.append(run("ClinVar missense, all", d.y, sc, d.block, ["AUROC"]))
    two = d.review_status.astype(str).str.contains("multiple_submitters|expert_panel|practice_guideline").to_numpy()
    res.append(run("ClinVar missense, >=2 review stars", d.y, sc, d.block, ["AUROC"], subset=two))

elif layer in ("tg_mendelian", "tg_complex"):
    repo = "omim_traitgym" if layer == "tg_mendelian" else "ukb_finemapped_nc_traitgym"
    t = pd.read_parquet(DATA / repo / "test.parquet")
    assert (t.pos.to_numpy() == d.pos.to_numpy()).all() and (t.alt.to_numpy() == d.alt.to_numpy()).all()
    sc = ours(d)
    for c in ["CADD", "Enformer", "Borzoi", "AlphaGenome", "GPN-Star-M447", "GPN-Star-V100",
              "GPN-Star-P243", "Evo2_40B", "GPN-Promoter", "SpeciesLM_Metazoa", "NT_2.5B_MS",
              "PhyloP-M447", "PhyloP-V100", "PhastCons-P43"]:
        sc[c] = -pd.read_parquet(DATA / repo / "predictions" / f"{c}.parquet").iloc[:, 0].to_numpy(float)
    sc["phyloP100"] = d.phyloP100.to_numpy(float)
    res.append(run(layer, d.y, sc, d.block, ["AUROC", "AUPRC"]))

elif layer == "sge":
    d = d[d.primary & (d.gene != "DDX3X")].copy()     # DDX3X score set is a classifier posterior
    d = d.groupby(["gene", "chrom", "pos", "ref", "alt"], as_index=False).agg(
        {**{c: "first" for c in d.columns if c not in ("gene", "chrom", "pos", "ref", "alt", "effect", "score")},
         "effect": "mean"})
    for gene, g in d.groupby("gene"):
        med = g.groupby("consequence").effect.median()
        d.loc[g.index, "lof"] = g.effect > (med["synonymous"] + med["nonsense"]) / 2
    d["lof"] = d.lof.astype(bool)
    sc = ours(d)
    sc["phyloP100"] = d.phyloP100.to_numpy(float)
    add_comp(d, sc, "sge", ["CADD", "AlphaMissense", "REVEL", "SpliceAI", "Pangolin"])
    mis = (d.consequence == "missense").to_numpy()
    nc = d.consequence.isin(["intron", "UTR", "splice_site", "splice_region"]).to_numpy()
    print(d.groupby(["gene", "consequence"]).lof.agg(["size", "sum"]))
    scm = {k: v for k, v in sc.items() if k not in ("SpliceAI", "Pangolin")}
    res.append(run("SGE all SNVs (3 genes, mean of genes)", d.lof, {k: v for k, v in sc.items() if k not in ("AlphaMissense", "REVEL")},
                   d.exon_block, ["AUROC", "AUPRC"], groups=d.gene))
    res.append(run("SGE missense (3 genes, mean of genes)", d.lof, scm, d.exon_block, ["AUROC", "AUPRC"],
                   groups=d.gene, subset=mis))
    res.append(run("SGE missense, Spearman with measured effect", d.effect, scm, d.exon_block, ["Spearman"],
                   groups=d.gene, subset=mis))
    res.append(run("SGE non-coding+splice (3 genes, mean of genes)", d.lof,
                   {k: v for k, v in sc.items() if k not in ("AlphaMissense", "REVEL")},
                   d.exon_block, ["AUROC", "AUPRC"], groups=d.gene, subset=nc))
    for gene in d.gene.unique():
        gm = (d.gene == gene).to_numpy()
        res.append(run(f"SGE missense, {gene}", d.lof, scm, d.exon_block, ["AUROC"], subset=mis & gm, ref=["s_alt", "s_ref"]))

elif layer == "mfass":
    sc = ours(d)
    sc["SpliceAI"] = d.spliceai.to_numpy(float)
    sc["MaxEntScan_loss"] = -d.mes_loss.to_numpy(float)
    sc["neg_distance_to_splice_site"] = d.neg_distance.to_numpy(float)
    sc["phyloP100"] = d.phyloP100.to_numpy(float)
    add_comp(d, sc, "mfass", ["CADD", "Pangolin"])
    res.append(run("MFASS all SNVs", d.y, sc, d.block, ["AUPRC", "AUROC"]))
    res.append(run("MFASS non-canonical (intronic +/-2 removed)", d.y, sc, d.block, ["AUPRC", "AUROC"],
                   subset=(d.canonical_2bp == 0).to_numpy()))
    res.append(run("MFASS exonic", d.y, sc, d.block, ["AUPRC", "AUROC"],
                   subset=(d.region == "exonic").to_numpy() if "exonic" in set(d.region) else (d.region != "intronic").to_numpy()))

elif layer == "mpra":
    sc = ours(d)
    sc["phyloP100"] = d.phyloP100.to_numpy(float)
    sc["phastCons100"] = d.phastCons100.to_numpy(float)
    add_comp(d, sc, "mpra", ["CADD"])
    res.append(run("MPRA pooled, functional (main-project label)", d.y, sc, d.element, ["AUROC", "AUPRC"]))
    res.append(run("MPRA per-element mean Spearman with |effect|", d.abs_effect, sc, d.element, ["Spearman"],
                   groups=d.element))

elif layer == "eqtl":
    sc = ours(d)
    sc["phyloP100"] = d.phyloP100.to_numpy(float)
    add_comp(d, sc, "eqtl", ["CADD"])
    res.append(run("fine-mapped eQTL (PIP>0.9 vs locally matched)", d.y, sc, d.block, ["AUROC", "AUPRC"]))

r = pd.concat(res)
r.insert(0, "layer", layer)
r.to_csv(OUT / f"partB_{layer}.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print(r[r.kind == "level"].round(4).to_string(index=False))
print(r[(r.kind == "paired") & r.a.isin(["s_alt", "s_ref"])].round(4).to_string(index=False))
