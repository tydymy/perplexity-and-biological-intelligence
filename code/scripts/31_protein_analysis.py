"""Protein (molecular, allele-specific) layer on ProteinGym v1.3 substitutions (217 assays).

A. ESM-2 ladder: L = mean wild-type surprisal (bits/residue, one-position-masked) over every
   residue of the 187 distinct assay wild-type sequences; E = 1 - mean Spearman (assay -> UniProt
   mean) of the checkpoint's masked-marginal llr on single substitutions.
B. Pseudo-perplexity quantities (position-only s_ref, H; allele-aware llr, s_alt) from ESM-2
   versus ProteinGym's published zero-shot leaders, same variants, paired bootstrap over proteins.
Only single substitutions are used (position-only scores are undefined for multi-mutants).
"""
import glob, itertools
import numpy as np, pandas as pd
from scipy import stats
from lib import OUT, FIG, PROTEINGYM_DATA

AA = "ACDEFGHIKLMNPQRSTVWY"; AI = {a: i for i, a in enumerate(AA)}
PG = str(PROTEINGYM_DATA)
ref = pd.read_csv(PROTEINGYM_DATA / "raw" / "DMS_substitutions.csv")
SIZES = ["esm2_t6_8M_UR50D", "esm2_t12_35M_UR50D", "esm2_t30_150M_UR50D", "esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D"]
PGCOL = {"esm2_t6_8M_UR50D": "ESM2_8M", "esm2_t12_35M_UR50D": "ESM2_35M", "esm2_t30_150M_UR50D": "ESM2_150M",
         "esm2_t33_650M_UR50D": "ESM2_650M", "esm2_t36_3B_UR50D": "ESM2_3B"}
COMP = ["TranceptEVE_L", "GEMME", "VenusREM", "ProSST-2048", "SaProt_650M_AF2", "PoET", "ESM1b", "ESM-IF1",
        "EVE_ensemble", "MSA_Transformer_ensemble", "Tranception_L", "ESM3", "ESMC-600M", "ESM2_15B", "Site_Independent"]
probs = {}
for m in SIZES:
    f = OUT / "protein_scores" / f"sub40_{m}.npz"
    if f.exists():
        z = np.load(f, allow_pickle=True)
        probs[m] = (dict(zip(z["seqs"], z["probs"])), int(z["n_params"]))
print("checkpoints scored:", list(probs))

def sp(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return stats.spearmanr(a[ok], b[ok]).statistic if ok.sum() > 10 else np.nan

rows = []
for _, r in ref.iterrows():
    d = pd.read_parquet(f"{PG}/processed/{r.DMS_id}.parquet")
    d = d[d.is_single].copy()
    wt = d.mutant.str[0].map(AI); mt = d.mutant.str[-1].map(AI); pos = d.mutant.str[1:-1].astype(int) - 1
    ok = wt.notna() & mt.notna() & (pos < len(r.target_seq))
    if probs:   # keep only variants at the fixed scored positions (40 random positions per sequence)
        scored = np.isfinite(next(iter(probs.values()))[0][r.target_seq][:, 0])
        ok &= pd.Series(scored[np.minimum(pos.to_numpy(), len(scored) - 1)], index=pos.index)
    d, wt, mt, pos = d[ok], wt[ok].astype(int).to_numpy(), mt[ok].astype(int).to_numpy(), pos[ok].to_numpy()
    if len(d) < 20:
        continue
    y = d.DMS_score.to_numpy(float)
    rec = dict(DMS_id=r.DMS_id, UniProt_ID=r.UniProt_ID, n=len(d), kind=r.coarse_selection_type, seq_len=len(r.target_seq))
    for m, (pm, _) in probs.items():
        p = np.clip(pm[r.target_seq][pos], 1e-12, None).astype(float)
        lp = np.log2(p)
        sref = -lp[np.arange(len(d)), wt]; salt = -lp[np.arange(len(d)), mt]; H = -(p * lp).sum(1)
        rec[f"{m}|llr"] = sp(sref - salt, y)        # llr = s_ref - s_alt ; higher = fitter
        rec[f"{m}|neg_s_alt"] = sp(-salt, y)
        rec[f"{m}|s_ref"] = sp(sref, y)             # position-only: tolerant (surprising WT) site -> higher fitness
        rec[f"{m}|H"] = sp(H, y)                    # position-only
        rec[f"{m}|L_protein"] = float(np.nanmean(-np.log2(np.clip(pm[r.target_seq][np.arange(len(r.target_seq)), [AI.get(c, 0) for c in r.target_seq]], 1e-12, None))))
        rec[f"{m}|PG_column"] = sp(d[PGCOL[m]].to_numpy(float), y)
    for c in COMP + list(PGCOL.values()):
        if c in d.columns:
            rec[f"PG|{c}"] = sp(d[c].to_numpy(float), y)
    rows.append(rec)
A = pd.DataFrame(rows); A.to_csv(OUT / "protein_per_assay.csv", index=False)
U = A.groupby("UniProt_ID").mean(numeric_only=True)          # protein is the unit
rng = np.random.default_rng(20261124); NB = 2000
draws = rng.integers(0, len(U), (NB, len(U)))

# ---- A. ladder
lad = []
for m, (pm, npar) in probs.items():
    seqs = list(pm)
    sr = np.concatenate([-np.log2(np.clip(pm[s][np.arange(len(s)), [AI.get(c, 0) for c in s]], 1e-12, None)) for s in seqs])
    per_seq = np.array([np.nanmean(-np.log2(np.clip(pm[s][np.arange(len(s)), [AI.get(c, 0) for c in s]], 1e-12, None))) for s in seqs])
    v = U[f"{m}|llr"].to_numpy()
    bs = np.nanmean(v[draws], 1)
    sr = sr[np.isfinite(sr)]
    lad.append(dict(model=m, n_params=npar, L_bits_per_residue=sr.mean(), L_mean_over_sequences=per_seq.mean(),
                    L_seq_se=per_seq.std() / np.sqrt(len(per_seq)), n_residues=len(sr), n_seqs=len(seqs),
                    spearman_own_llr=np.nanmean(v), sp_lo=np.percentile(bs, 2.5), sp_hi=np.percentile(bs, 97.5),
                    spearman_ProteinGym_column=np.nanmean(U[f"{m}|PG_column"]), E=1 - np.nanmean(v),
                    spearman_s_ref_position_only=np.nanmean(U[f"{m}|s_ref"]), spearman_H_position_only=np.nanmean(U[f"{m}|H"])))
Ld = pd.DataFrame(lad)
if "PG|ESM2_15B" in U:
    Ld = pd.concat([Ld, pd.DataFrame([dict(model="esm2_t48_15B_UR50D (released capability only; L not measured)", n_params=15e9,
                                           spearman_ProteinGym_column=np.nanmean(U["PG|ESM2_15B"]))])], ignore_index=True)
Ld.to_csv(OUT / "protein_ladder.csv", index=False); Ld = Ld[Ld.L_bits_per_residue.notna()].copy()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
print(Ld.round(4).to_string(index=False))
if len(Ld) >= 3:
    rho = stats.spearmanr(Ld.L_bits_per_residue, Ld.E).statistic
    perms = [stats.spearmanr(Ld.L_bits_per_residue, Ld.E.to_numpy()[list(p)]).statistic for p in itertools.permutations(range(len(Ld)))]
    print(f"ladder: Spearman(L, E) = {rho:.3f}, exact permutation p = {np.mean(np.abs(perms) >= abs(rho) - 1e-12):.4f}, n = {len(Ld)}")
    pd.DataFrame([dict(n_models=len(Ld), spearman_L_E=rho, exact_perm_p=float(np.mean(np.abs(perms) >= abs(rho) - 1e-12)),
                       pearson_L_E=stats.pearsonr(Ld.L_bits_per_residue, Ld.E).statistic)]).to_csv(OUT / "protein_ladder_test.csv", index=False)
    # within-model, across proteins: does a protein the model finds more predictable get better variant ranking?
    for m in probs:
        g = A.groupby("UniProt_ID").agg(L=(f"{m}|L_protein", "mean"), s=(f"{m}|llr", "mean"))
        print(f"  across proteins, {m}: Spearman(L_protein, assay Spearman) = {stats.spearmanr(g.L, g.s).statistic:.3f} (n={len(g)})")
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    ax.errorbar(Ld.L_bits_per_residue, Ld.E, yerr=[Ld.sp_hi - Ld.spearman_own_llr, Ld.spearman_own_llr - Ld.sp_lo], fmt="o-", capsize=2)
    for _, r_ in Ld.iterrows():
        ax.annotate(r_.model.split("_")[2], (r_.L_bits_per_residue, r_.E), fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("L = log2 pseudo-perplexity, ProteinGym wild-type sequences (bits/residue)")
    ax.set_ylabel("E = 1 - mean Spearman (ProteinGym, singles, protein mean)")
    ax.set_title("ESM-2 ladder: pseudo-perplexity vs variant-effect error", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "protein_L_vs_E.png", dpi=160)

# ---- B. versus ProteinGym leaders (paired over proteins)
out = []
for m in [x for x in ["esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D", "esm2_t30_150M_UR50D"] if x in probs]:
    for q in ["llr", "neg_s_alt", "s_ref", "H"]:
        a = U[f"{m}|{q}"].to_numpy()
        ba = np.nanmean(a[draws], 1)
        out.append(dict(ours=f"{m}|{q}", comparator="", n_proteins=int(np.isfinite(a).sum()), value_ours=np.nanmean(a),
                        value_comp=np.nan, delta=np.nan, lo=np.percentile(ba, 2.5), hi=np.percentile(ba, 97.5)))
        for c in COMP:
            if f"PG|{c}" not in U:
                continue
            b = U[f"PG|{c}"].to_numpy(); ok = np.isfinite(a) & np.isfinite(b)
            dd = np.where(ok, a - b, np.nan); bd = np.nanmean(dd[draws], 1)
            out.append(dict(ours=f"{m}|{q}", comparator=c, n_proteins=int(ok.sum()), value_ours=np.nanmean(a[ok]),
                            value_comp=np.nanmean(b[ok]), delta=np.nanmean(dd), lo=np.percentile(bd, 2.5), hi=np.percentile(bd, 97.5)))
B = pd.DataFrame(out); B.to_csv(OUT / "partB_protein.csv", index=False)
print(B[B.ours.str.contains("650M")].round(4).to_string(index=False))
# by assay type
if "esm2_t33_650M_UR50D" in probs:
    K = A.groupby(["kind", "UniProt_ID"]).mean(numeric_only=True).groupby("kind").mean()
    cols = ["esm2_t33_650M_UR50D|llr", "esm2_t33_650M_UR50D|s_ref", "esm2_t33_650M_UR50D|H"] + [f"PG|{c}" for c in COMP[:6] if f"PG|{c}" in K]
    K[cols].to_csv(OUT / "protein_by_assay_type.csv"); print(K[cols].round(3).to_string())
