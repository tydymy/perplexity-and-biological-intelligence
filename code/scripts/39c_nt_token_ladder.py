"""NT ladder re-scored with the token-level 6-mer llr on the fixed ClinVar subsample (same 1,002-bp
context, six frames): E_token = 1 - AUROC, against L (bits/nt, Part A). Rank tests within NT-v2,
within the multi-species checkpoints and over all NT checkpoints (exact permutation p)."""
import glob, itertools
import numpy as np, pandas as pd
from scipy import stats
from lib import OUT, auroc
Ld = pd.read_csv(OUT / "partA_ladder.csv").set_index("model"); rng = np.random.default_rng(13); rows = []; boots = {}
for f in sorted(glob.glob(str(OUT / "nt_diag_*_ctx1002_f6.parquet"))):
    m = f.split("nt_diag_")[1].split("_ctx")[0]; d = pd.read_parquet(f); d = d[np.isfinite(d.llr_token) & np.isfinite(d.llr_marg)]
    y = d.y.to_numpy().astype(int); tk, mg = -d.llr_token.to_numpy(), -d.llr_marg.to_numpy()
    idx = rng.integers(0, len(d), (500, len(d))); bt = np.array([auroc(y[i], tk[i]) for i in idx]); bm = np.array([auroc(y[i], mg[i]) for i in idx])
    boots[m] = bt
    rows.append(dict(model=m, family=Ld.loc[m, "family"], n_params=int(Ld.loc[m, "n_params"]), L=Ld.loc[m, "L"], n=len(d),
                     auroc_token_llr=auroc(y, tk), tok_lo=np.percentile(bt, 2.5), tok_hi=np.percentile(bt, 97.5),
                     auroc_marginal_llr=auroc(y, mg), marg_lo=np.percentile(bm, 2.5), marg_hi=np.percentile(bm, 97.5),
                     token_minus_marginal=auroc(y, tk) - auroc(y, mg), d_lo=np.percentile(bt - bm, 2.5), d_hi=np.percentile(bt - bm, 97.5)))
T = pd.DataFrame(rows).sort_values("L", ascending=False); T["E_token"] = 1 - T.auroc_token_llr; T.to_csv(OUT / "nt_token_ladder.csv", index=False)
pd.set_option("display.width", 250); print(T.round(3).to_string(index=False))
tests = []
for name, g in [("NT-v2 (4 sizes)", T[T.family == "NT-v2"]), ("NT multi-species (v2 + v1 2.5B; post hoc)", T[T.model.str.contains("multi-species")]), ("all NT checkpoints scored", T)]:
    if len(g) < 3: continue
    r0 = stats.spearmanr(g.L, g.E_token).statistic
    ps = [stats.spearmanr(g.L, g.E_token.to_numpy()[list(p)]).statistic for p in itertools.permutations(range(len(g)))]
    rb = [stats.spearmanr(g.L, [1 - boots[m][b] for m in g.model]).statistic for b in range(500)]
    tests.append(dict(group=name, n_models=len(g), L_min=g.L.min(), L_max=g.L.max(), E_min=g.E_token.min(), E_max=g.E_token.max(),
                      spearman_L_E=r0, exact_perm_p=float(np.mean(np.abs(ps) >= abs(r0) - 1e-12)), rho_boot_lo=np.percentile(rb, 2.5), rho_boot_hi=np.percentile(rb, 97.5)))
R = pd.DataFrame(tests); R.to_csv(OUT / "nt_token_ladder_tests.csv", index=False); print(R.round(3).to_string(index=False))

# ---- law attempt on all NT checkpoints (>= 6 points; same tokeniser and L definition, corpora differ)
from scipy import optimize
if len(T) >= 6:
    Lx = T.L.to_numpy()
    def fitL(E):
        best = None
        for a0 in [0.5, 1, 2, 4]:
            for li in [0.0, 1.0, Lx.min() - 0.05]:
                try:
                    f = lambda L_, A_, Linf, al, B: A_ * np.clip(L_ - Linf, 1e-9, None) ** al + B
                    p, _ = optimize.curve_fit(f, Lx, E, p0=[0.1, li, a0, max(E.min() - 0.02, 0)], bounds=([0, -5, 0.05, 0], [10, Lx.min() - 1e-6, 30, 1]), maxfev=20000)
                    s = ((f(Lx, *p) - E) ** 2).sum()
                    if best is None or s < best[0]: best = (s, p)
                except Exception: pass
        return best
    E0 = T.E_token.to_numpy(); b0 = fitL(E0); bs = np.array([fitL(np.array([1 - boots[m][b] for m in T.model]))[1] for b in range(300)])
    lin = np.polyfit(Lx, E0, 1)
    F = pd.DataFrame([dict(group="all NT checkpoints, token-level llr, ClinVar", n_points=len(T), sse_law=b0[0], A=b0[1][0], L_inf=b0[1][1], alpha=b0[1][2], B=b0[1][3],
                           L_inf_lo=np.percentile(bs[:, 1], 2.5), L_inf_hi=np.percentile(bs[:, 1], 97.5), alpha_lo=np.percentile(bs[:, 2], 2.5), alpha_hi=np.percentile(bs[:, 2], 97.5),
                           frac_boot_at_bound=float(np.mean((bs[:, 2] > 29.9) | (bs[:, 2] < 0.051) | (bs[:, 1] < -4.99) | (bs[:, 1] > Lx.min() - 1e-3) | (bs[:, 3] < 1e-4))),
                           sse_line=((np.polyval(lin, Lx) - E0) ** 2).sum(), line_slope_E_per_bit=lin[0], sse_constant=((E0 - E0.mean()) ** 2).sum())])
    F.to_csv(OUT / "nt_token_law_fit.csv", index=False); print(F.round(4).to_string(index=False))
