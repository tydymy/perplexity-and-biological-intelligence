"""Loss-of-function versus gain-of-function: do the pseudo-perplexity quantities separate
pathogenic GoF variants from benign as well as they separate pathogenic LoF variants, and how
does that compare with AlphaMissense / REVEL / CADD / phyloP?

Three sets (labels are published, none assigned here):
  G  gene-level mechanism (Badonyi & Marsh 2024) x ClinVar P/LP vs B/LB missense   [ClinVar labels: CIRCULAR for AM/REVEL/CADD]
  V  variant-level mechanism (Gerasimavicius 2022 / Bayrak 2021, HGMD text-mined) vs ClinVar B/LB in the same proteins
  C  CARD11 deep mutational scan, GoF and LoF read out in two assays (Meitlis 2020, ProteinGym) [measured; label-independent]
AUROC is of class k (positive) against ONE common negative pool per set, so the GoF and LoF
numbers share their negatives. Bootstrap unit: gene (G, V), residue position (C).
"""
import numpy as np, pandas as pd
from lib import OUT, DIRECTION, auroc, bare

rng = np.random.default_rng(20261124); NB = 1000
OURS = ["s_alt", "llr", "s_ref", "H"]
res = []

def add(d, name, col, fname):
    f = OUT / "comparators" / fname
    if not f.exists():
        print("absent:", fname); return
    c = pd.read_parquet(f); c["chrom"] = c.chrom.astype(str)
    d[name] = d[["chrom", "pos", "ref", "alt"]].assign(chrom=bare(d.chrom).to_numpy()).merge(
        c.drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")[col].to_numpy()

def evaluate(setname, d, cls_col, classes, neg, unit, scores):
    """AUROC of each class vs the common negative pool, class contrasts, and ours-minus-comparator."""
    u = pd.factorize(d[unit].astype(str))[0]; nu = u.max() + 1
    members = [np.flatnonzero(u == i) for i in range(nu)]
    draws = [np.concatenate([members[j] for j in rng.integers(0, nu, nu)]) for _ in range(NB)]
    lab = d[cls_col].to_numpy(); isneg = (lab == neg)
    def A(idx, x, k):
        l = lab[idx]; m = (l == k) | (l == neg)
        xx = x[idx][m]; ok = np.isfinite(xx)
        return auroc((l[m] == k)[ok], xx[ok])
    allidx = np.arange(len(d))
    val, bs = {}, {}
    for s, x in scores.items():
        for k in classes:
            val[s, k] = A(allidx, x, k); bs[s, k] = np.array([A(i, x, k) for i in draws])
            res.append(dict(set=setname, kind="level", score=s, cls=k, other="", n_pos=int(((lab == k) & np.isfinite(x)).sum()),
                            n_neg=int((isneg & np.isfinite(x)).sum()), value=val[s, k], lo=np.nanpercentile(bs[s, k], 2.5), hi=np.nanpercentile(bs[s, k], 97.5)))
        if "GOF" in classes and "LOF" in classes:
            dd = bs[s, "GOF"] - bs[s, "LOF"]
            res.append(dict(set=setname, kind="GOF minus LOF (same score)", score=s, cls="GOF-LOF", other="", value=val[s, "GOF"] - val[s, "LOF"],
                            lo=np.nanpercentile(dd, 2.5), hi=np.nanpercentile(dd, 97.5)))
            # can the score tell LoF from GoF among pathogenic variants (LoF = positive)?
            m = np.isin(lab, ["GOF", "LOF"]) & np.isfinite(x)
            b2 = []
            for i in draws:
                l = lab[i]; mm = np.isin(l, ["GOF", "LOF"]) & np.isfinite(x[i]); b2.append(auroc(l[mm] == "LOF", x[i][mm]))
            res.append(dict(set=setname, kind="LOF vs GOF among pathogenic", score=s, cls="LOF>GOF", other="", n_pos=int((lab[m] == "LOF").sum()),
                            n_neg=int((lab[m] == "GOF").sum()), value=auroc(lab[m] == "LOF", x[m]), lo=np.nanpercentile(b2, 2.5), hi=np.nanpercentile(b2, 97.5)))
    # paired ours minus comparator on jointly finite variants
    comps = [s for s in scores if s not in OURS]
    for o in ["s_alt", "s_ref"]:
        for c in comps:
            x, z = np.where(np.isfinite(scores[c]), scores[o], np.nan), np.where(np.isfinite(scores[o]), scores[c], np.nan)
            for k in classes:
                dv = A(allidx, x, k) - A(allidx, z, k)
                db = np.array([A(i, x, k) - A(i, z, k) for i in draws[:500]])
                res.append(dict(set=setname, kind="ours minus comparator", score=o, cls=k, other=c, value=dv,
                                lo=np.nanpercentile(db, 2.5), hi=np.nanpercentile(db, 97.5)))

# ------------------------------------------------------------------ G
G = pd.read_parquet(OUT / "layers" / "lofgof_G.parquet")
G["cls"] = np.where(G.path == 1, G.gene_class.str.upper(), "benign")
add(G, "AlphaMissense", "AlphaMissense", "lofgofclinvar_AlphaMissense.parquet")
add(G, "REVEL", "REVEL", "lofgofclinvar_REVEL.parquet")
add(G, "CADD", "CADD", "lofgof_G_CADD.parquet")
sc = {k: DIRECTION[k] * G[k].to_numpy(float) for k in OURS}
for c in ["AlphaMissense", "REVEL", "CADD", "phyloP100"]:
    if c in G: sc[c] = G[c].to_numpy(float)
evaluate("G: gene-level mechanism x ClinVar (common benign pool)", G, "cls", ["GOF", "LOF", "DN"], "benign", "gene", sc)
# within-class negatives (benign variants of the same class's genes)
for k in ["gof", "lof", "dn"]:
    g = G[G.gene_class == k].reset_index(drop=True)
    evaluate(f"G-within: {k.upper()} genes only (own benign)", g, "cls", [k.upper()], "benign", "gene",
             {s: v[(G.gene_class == k).to_numpy()] for s, v in sc.items()})

# ------------------------------------------------------------------ V
V = pd.read_parquet(OUT / "layers" / "lofgof_V.parquet")
add(V, "REVEL", "REVEL", "lofgofV_REVEL.parquet"); add(V, "CADD", "CADD", "lofgof_V_CADD.parquet")
V = V.rename(columns={"am_pathogenicity": "AlphaMissense"})
num = [c for c in OURS + ["AlphaMissense", "REVEL", "CADD", "phyloP100"] if c in V]
Vc = V.groupby(["uniprot_id", "gene", "protein_variant", "mech"], as_index=False).agg({**{c: "mean" for c in num}, "Inheritance": "first"})
sc = {k: DIRECTION[k] * Vc[k].to_numpy(float) for k in OURS}
for c in num:
    if c not in OURS: sc[c] = Vc[c].to_numpy(float)
evaluate("V: variant-level mechanism (HGMD text-mined) vs ClinVar benign", Vc, "mech", ["GOF", "LOF"], "benign", "gene", sc)
ad = (Vc.mech == "benign") | (Vc.Inheritance == "AD")
evaluate("V-AD: autosomal-dominant pathogenic only", Vc[ad].reset_index(drop=True), "mech", ["GOF", "LOF"], "benign", "gene",
         {s: v[ad.to_numpy()] for s, v in sc.items()})

# ------------------------------------------------------------------ C (CARD11, measured)
from lib import PROTEINGYM_DATA
PG = PROTEINGYM_DATA / "processed"
a = pd.read_parquet(PG / "CAR11_HUMAN_Meitlis_2020_gof.parquet"); b = pd.read_parquet(PG / "CAR11_HUMAN_Meitlis_2020_lof.parquet")
m = a.merge(b[["mutant", "DMS_score", "DMS_score_bin"]], on="mutant", suffixes=("_gof", "_lof"))
m["cls"] = np.where(m.DMS_score_bin_gof == 1, "GOF", np.where(m.DMS_score_bin_lof == 0, "LOF", "neutral"))
m["resid"] = m.mutant.str[1:-1]
am = pd.read_parquet(OUT / "comparators" / "am_protein_subset.parquet"); am = am[am.uniprot_id == "Q9BXL7"].copy()
from lib import annotate
am["chrom"] = am.chrom.astype(str)
an = annotate(am[["chrom", "pos", "ref", "alt", "protein_variant", "am_pathogenicity"]], cons=True)
pv = an.groupby("protein_variant", as_index=False)[OURS + ["am_pathogenicity", "phyloP100"]].mean()
m = m.merge(pv, left_on="mutant", right_on="protein_variant", how="left")
print("CARD11: variants", len(m), m.cls.value_counts().to_dict(), "with an hg38 SNV:", int(m.s_ref.notna().sum()))
sc = {k: DIRECTION[k] * m[k].to_numpy(float) for k in OURS}
sc["AlphaMissense"] = m.am_pathogenicity.to_numpy(float); sc["phyloP100"] = m.phyloP100.to_numpy(float)
for c in ["ESM2_650M", "ESM1b", "TranceptEVE_L", "GEMME", "VenusREM", "ProSST-2048"]:
    sc[c + " (neg)"] = -m[c].to_numpy(float)          # ProteinGym columns: higher = fitter
f = OUT / "protein_scores" / "esm2_t33_650M_UR50D.npz"
if f.exists():
    z = np.load(f, allow_pickle=True); pm = dict(zip(z["seqs"], z["probs"]))
    seq = pd.read_csv(PROTEINGYM_DATA / "raw" / "DMS_substitutions.csv").set_index("DMS_id").loc["CAR11_HUMAN_Meitlis_2020_gof", "target_seq"]
    AA = "ACDEFGHIKLMNPQRSTVWY"; p = np.clip(pm[seq], 1e-12, None)
    pos = m.mutant.str[1:-1].astype(int).to_numpy() - 1
    sc["ESM2-650M s_ref (position-only, neg)"] = np.log2(p[pos, [AA.index(c) for c in m.mutant.str[0]]])
    sc["ESM2-650M H (position-only, neg)"] = (p[pos] * np.log2(p[pos])).sum(1)
evaluate("C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020)", m, "cls", ["GOF", "LOF"], "neutral", "resid", sc)

R = pd.DataFrame(res); R.to_csv(OUT / "lofgof_results.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 600)
print(R[R.kind != "ours minus comparator"].round(4).to_string(index=False))
print(R[R.kind == "ours minus comparator"].round(4).to_string(index=False))
