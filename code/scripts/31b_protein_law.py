"""ESM-2 ladder: attempt E = A (L - L_inf)^alpha + B on the five checkpoints (ProteinGym axis),
bootstrap over proteins for E. Five points, four parameters: reported with intervals and compared
with a straight line and with a 'linear then flat' hinge; identifiability judged from the intervals."""
import numpy as np, pandas as pd
from scipy import optimize
from lib import OUT
SIZES = ["esm2_t6_8M_UR50D", "esm2_t12_35M_UR50D", "esm2_t30_150M_UR50D", "esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D"]
A = pd.read_csv(OUT / "protein_per_assay.csv"); U = A.groupby("UniProt_ID").mean(numeric_only=True)
Ld = pd.read_csv(OUT / "protein_ladder.csv").set_index("model").loc[SIZES]; L = Ld.L_bits_per_residue.to_numpy()
M = np.column_stack([U[f"{m}|llr"].to_numpy() for m in SIZES]); rng = np.random.default_rng(7)
def law(L, A_, Linf, al, B): return A_ * np.clip(L - Linf, 1e-9, None) ** al + B
def fit(E):
    best = None
    for a0 in [0.5, 1, 2, 4]:
        for li in [0.0, 1.0, 1.7]:
            try:
                p, _ = optimize.curve_fit(law, L, E, p0=[0.1, li, a0, E.min() - 0.02], bounds=([0, -5, 0.05, 0], [10, L.min() - 1e-6, 30, 1]), maxfev=20000)
                s = ((law(L, *p) - E) ** 2).sum()
                if best is None or s < best[0]: best = (s, p)
            except Exception: pass
    return best
E0 = 1 - np.nanmean(M, 0); b0 = fit(E0); bs = []
for _ in range(500):
    i = rng.integers(0, len(M), len(M)); f = fit(1 - np.nanmean(M[i], 0))
    if f: bs.append(f[1])
bs = np.array(bs); lin = np.polyfit(L, E0, 1)
rows = [dict(model="power law A(L-Linf)^alpha+B", n_points=5, n_params=4, sse=b0[0], A=b0[1][0], L_inf=b0[1][1], alpha=b0[1][2], B=b0[1][3],
             L_inf_lo=np.percentile(bs[:, 1], 2.5), L_inf_hi=np.percentile(bs[:, 1], 97.5), alpha_lo=np.percentile(bs[:, 2], 2.5), alpha_hi=np.percentile(bs[:, 2], 97.5),
             B_lo=np.percentile(bs[:, 3], 2.5), B_hi=np.percentile(bs[:, 3], 97.5),
             frac_boot_at_bound=float(np.mean((bs[:, 2] > 29.9) | (bs[:, 2] < 0.051) | (bs[:, 1] < -4.99) | (bs[:, 1] > L.min() - 1e-3) | (bs[:, 3] < 1e-4)))),
        dict(model="straight line", n_points=5, n_params=2, sse=((np.polyval(lin, L) - E0) ** 2).sum()),
        dict(model="constant", n_points=5, n_params=1, sse=((E0 - E0.mean()) ** 2).sum())]
# successive steps: change in E per bit of L, with protein-bootstrap CI
for k in range(4):
    d = (M[:, k + 1] - M[:, k]); db = [np.nanmean(d[rng.integers(0, len(d), len(d))]) for _ in range(2000)]
    rows.append(dict(model=f"step {SIZES[k].split('_')[2]} -> {SIZES[k+1].split('_')[2]}", dL=L[k + 1] - L[k], dSpearman=np.nanmean(d),
                     dSpearman_lo=np.percentile(db, 2.5), dSpearman_hi=np.percentile(db, 97.5)))
T = pd.DataFrame(rows); T.to_csv(OUT / "protein_law_fit.csv", index=False); pd.set_option("display.width", 250); print(T.round(4).to_string(index=False))

# ---- ClinVar axis: same law, bootstrap over variants; L from the ProteinGym fixed set (and, as a check, from the ClinVar sites)
from lib import auroc
D = [pd.read_parquet(OUT / "protein_scores" / f"clinvar_{m}.parquet") for m in SIZES]
y = D[0].y.to_numpy().astype(int); S = np.column_stack([-d.llr.to_numpy(float) for d in D])
Lc = np.array([d.s_ref.mean() for d in D])
def fitL(Lx, E):
    best = None
    for a0 in [0.5, 1, 2, 4]:
        for li in [0.0, 1.0, 1.7]:
            try:
                f = lambda L_, A_, Linf, al, B: A_ * np.clip(L_ - Linf, 1e-9, None) ** al + B
                p, _ = optimize.curve_fit(f, Lx, E, p0=[0.1, min(li, Lx.min() - 0.05), a0, max(E.min() - 0.02, 0)], bounds=([0, -5, 0.05, 0], [10, Lx.min() - 1e-6, 30, 1]), maxfev=20000)
                s = ((f(Lx, *p) - E) ** 2).sum()
                if best is None or s < best[0]: best = (s, p)
            except Exception: pass
    return best
rows2 = []
for lname, Lx in [("L on ProteinGym WT set", L), ("L on the ClinVar sites", Lc)]:
    E0 = np.array([1 - auroc(y, S[:, k]) for k in range(5)]); b0 = fitL(Lx, E0); bs = []
    for _ in range(300):
        i = rng.integers(0, len(y), len(y)); f = fitL(Lx, np.array([1 - auroc(y[i], S[i, k]) for k in range(5)]))
        if f: bs.append(f[1])
    bs = np.array(bs); lin = np.polyfit(Lx, E0, 1)
    rows2.append(dict(axis="ClinVar missense, E = 1 - AUROC", L_used=lname, sse_law=b0[0], A=b0[1][0], L_inf=b0[1][1], alpha=b0[1][2], B=b0[1][3],
                      L_inf_lo=np.percentile(bs[:, 1], 2.5), L_inf_hi=np.percentile(bs[:, 1], 97.5), alpha_lo=np.percentile(bs[:, 2], 2.5), alpha_hi=np.percentile(bs[:, 2], 97.5),
                      B_lo=np.percentile(bs[:, 3], 2.5), B_hi=np.percentile(bs[:, 3], 97.5),
                      frac_boot_at_bound=float(np.mean((bs[:, 2] > 29.9) | (bs[:, 2] < 0.051) | (bs[:, 1] < -4.99) | (bs[:, 1] > Lx.min() - 1e-3) | (bs[:, 3] < 1e-4))),
                      sse_line=((np.polyval(lin, Lx) - E0) ** 2).sum(), line_slope_E_per_bit=lin[0], sse_constant=((E0 - E0.mean()) ** 2).sum()))
T2 = pd.DataFrame(rows2); T2.to_csv(OUT / "protein_law_fit_clinvar.csv", index=False); print(T2.round(4).to_string(index=False))
st = []
for k in range(4):
    db = []
    for _ in range(500):
        i = rng.integers(0, len(y), len(y)); db.append(auroc(y[i], S[i, k + 1]) - auroc(y[i], S[i, k]))
    st.append(dict(step=f"{SIZES[k].split('_')[2]} -> {SIZES[k+1].split('_')[2]}", dL=L[k + 1] - L[k], dAUROC=auroc(y, S[:, k + 1]) - auroc(y, S[:, k]), lo=np.percentile(db, 2.5), hi=np.percentile(db, 97.5)))
T3 = pd.DataFrame(st); T3.to_csv(OUT / "protein_clinvar_steps.csv", index=False); print(T3.round(4).to_string(index=False))
