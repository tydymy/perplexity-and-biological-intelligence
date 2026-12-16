"""ESM-2 ladder, second capability axis: ClinVar missense (fixed 6,000-variant subsample; the
5,6xx variants that map to a reviewed UniProt sequence). AUROC of each checkpoint's quantities,
with AlphaMissense and GPN-MSA s_alt on the SAME variants (paired bootstrap over variants).
Then L (from protein_ladder.csv; ProteinGym wild-type sequences) versus E = 1 - AUROC."""
import itertools
import numpy as np, pandas as pd
from scipy import stats
from lib import OUT, auroc, bare
SIZES = ["esm2_t6_8M_UR50D", "esm2_t12_35M_UR50D", "esm2_t30_150M_UR50D", "esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D"]
g = pd.read_parquet(OUT / "layers" / "clinvar.parquet"); g["chrom"] = bare(g.chrom).to_numpy()
g = g[["chrom", "pos", "ref", "alt", "s_alt"]].rename(columns={"s_alt": "GPN-MSA s_alt"})
S = {}; base = None
for m in SIZES:
    f = OUT / "protein_scores" / f"clinvar_{m}.parquet"
    if not f.exists():
        continue
    d = pd.read_parquet(f); d["chrom"] = bare(d.chrom).to_numpy()
    if base is None:
        base = d[["chrom", "pos", "ref", "alt", "y", "am_pathogenicity"]].merge(g, on=["chrom", "pos", "ref", "alt"], how="left")
    k = base[["chrom", "pos", "ref", "alt"]].merge(d, on=["chrom", "pos", "ref", "alt"], how="left")
    S[m] = dict(llr=-k.llr.to_numpy(float), s_alt=k.s_alt.to_numpy(float), s_ref=-k.s_ref.to_numpy(float), H=-k.H.to_numpy(float), L_clinvar_sites=float(k.s_ref.mean()))
y = base.y.to_numpy().astype(int); rng = np.random.default_rng(5); draws = rng.integers(0, len(y), (1000, len(y)))
comp = {"AlphaMissense": base.am_pathogenicity.to_numpy(float), "GPN-MSA s_alt": base["GPN-MSA s_alt"].to_numpy(float)}
def ci(x):
    b = [auroc(y[i], x[i]) for i in draws]; return auroc(y, x), np.percentile(b, 2.5), np.percentile(b, 97.5), np.array(b)
rows = []; cb = {c: ci(np.nan_to_num(x, nan=np.nanmedian(x))) for c, x in comp.items()}
for c, (a, lo, hi, _) in cb.items():
    rows.append(dict(model=c, quantity="", n=len(y), n_pos=int(y.sum()), auroc=a, lo=lo, hi=hi))
L = pd.read_csv(OUT / "protein_ladder.csv").set_index("model") if (OUT / "protein_ladder.csv").exists() else None
lad = []
for m, q in S.items():
    for qn in ["llr", "s_alt", "s_ref", "H"]:
        a, lo, hi, b = ci(q[qn]); r = dict(model=m, quantity=qn + (" (position-only)" if qn in ("s_ref", "H") else ""), n=len(y), n_pos=int(y.sum()), auroc=a, lo=lo, hi=hi)
        for c in comp:
            dd = b - cb[c][3]; r[f"minus {c}"] = a - cb[c][0]; r[f"minus {c} lo"] = np.percentile(dd, 2.5); r[f"minus {c} hi"] = np.percentile(dd, 97.5)
        rows.append(r)
        if qn == "llr":
            lad.append(dict(model=m, L_ProteinGym_WT=(L.loc[m, "L_bits_per_residue"] if L is not None and m in L.index else np.nan),
                            L_clinvar_sites=q["L_clinvar_sites"], auroc_clinvar=a, lo=lo, hi=hi, E_clinvar=1 - a))
T = pd.DataFrame(rows); T.to_csv(OUT / "protein_clinvar.csv", index=False)
Ld = pd.DataFrame(lad); pd.set_option("display.width", 250); print(T.round(3).to_string(index=False))
if len(Ld) >= 3:
    for lc in ["L_ProteinGym_WT", "L_clinvar_sites"]:
        if Ld[lc].notna().all():
            rho = stats.spearmanr(Ld[lc], Ld.E_clinvar).statistic
            perms = [stats.spearmanr(Ld[lc], Ld.E_clinvar.to_numpy()[list(p)]).statistic for p in itertools.permutations(range(len(Ld)))]
            Ld[f"spearman_{lc}_E"] = rho; Ld[f"perm_p_{lc}"] = float(np.mean(np.abs(perms) >= abs(rho) - 1e-12))
Ld.to_csv(OUT / "protein_clinvar_ladder.csv", index=False); print(Ld.round(4).to_string(index=False))
