"""Pre-specified functional-site perplexity analysis (scoped/PRESPEC.md). Everything here follows
the committed plan; anything not in the plan is written to files named *_exploratory*.
  --reduced         : restrict L sites (and capability variants unless --full-capability) to the pre-specified reduced subset.
  --v2              : read v2 score directories/files and write *_v2*.csv without overwriting v1.
  --unmasked-only   : restrict primary L evaluation to non-softmasked sites (appends _unmasked to suffix).
  --full-capability : keep all held-out capability variants even when --reduced is set."""
import argparse, glob, itertools, os
import numpy as np, pandas as pd
from scipy import stats
from lib import OUT, HERE, BASES, auroc, bare
ap = argparse.ArgumentParser()
ap.add_argument("--reduced", action="store_true")
ap.add_argument("--v2", action="store_true")
ap.add_argument("--unmasked-only", action="store_true")
ap.add_argument("--full-capability", action="store_true")
a = ap.parse_args()
SUF = ("_v2" if a.v2 else "") + ("_reduced" if a.reduced else "") + ("_unmasked" if a.unmasked_only else "")
NB = 2000; rng = np.random.default_rng(20261127); rng_unm = np.random.default_rng(20261128)
S = pd.read_csv(HERE / "prespec" / "sites.tsv", sep="\t", dtype={"chrom": str})
S["softmasked"] = S["softmasked"].astype(bool)
C = pd.read_csv(HERE / "prespec" / "capability_variants.tsv", sep="\t", dtype={"chrom": str})
if a.reduced:
    S = S[S.reduced]
    if not a.full_capability:
        C = C[C.reduced]
if a.unmasked_only:
    S = S[~S.softmasked]
ORDER = ["control_repeat", "control_neutral", "enhancer_dELS", "utr3", "utr5", "promoter", "cds3", "conserved_noncoding", "cds1", "cds2", "splice_acceptor", "splice_donor"]
FAM = {"nucleotide-transformer-v2-50m-multi-species": "NT-v2", "nucleotide-transformer-v2-100m-multi-species": "NT-v2", "nucleotide-transformer-v2-250m-multi-species": "NT-v2",
       "nucleotide-transformer-v2-500m-multi-species": "NT-v2", "nucleotide-transformer-500m-human-ref": "NT-v1", "nucleotide-transformer-500m-1000g": "NT-v1",
       "nucleotide-transformer-2.5b-multi-species": "NT-v1", "hyenadna-tiny-1k-seqlen-hf": "HyenaDNA", "hyenadna-small-32k-seqlen-hf": "HyenaDNA",
       "hyenadna-medium-160k-seqlen-hf": "HyenaDNA", "hyenadna-medium-450k-seqlen-hf": "HyenaDNA", "hyenadna-large-1m-seqlen-hf": "HyenaDNA",
       "evo2-1b-base": "Evo2", "evo2-7b-base": "Evo2", "evo2-7b": "Evo2", "evo2-40b-base": "Evo2", "gpn-msa-sapiens": "GPN-MSA"}
NEARDUP = {"evo2-7b"}                                   # PRESPEC §5: never an independent point
bi = {b: i for i, b in enumerate(BASES)}
def dist(df):
    P = np.clip(df[[f"p_{b}" for b in BASES]].to_numpy(float), 1e-12, None); return P / P.sum(1, keepdims=True)
def boot_mean(x, nb=NB, gen=None):
    if gen is None: gen = rng
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) == 0: return np.full(nb, np.nan)
    return x[gen.integers(0, len(x), (nb, len(x)))].mean(1)
def ci95(arr):
    arr = np.asarray(arr, float); arr = arr[np.isfinite(arr)]
    if len(arr) == 0: return np.nan, np.nan
    return float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))
def discover_prespec_files(v2, reduced):
    dirs = []
    if v2:
        dirs.append(OUT / "prespec_scores_v2")
        if reduced: dirs.append(OUT / "prespec_scores_reduced_v2")
    dirs.append(OUT / "prespec_scores")
    if reduced: dirs.append(OUT / "prespec_scores_reduced")
    chosen = {}
    for d in dirs:
        for f in sorted(glob.glob(str(d / "*.parquet"))):
            m = os.path.basename(f)[:-8]
            if m in FAM and m not in chosen: chosen[m] = f
    return sorted(chosen.items())
def find_partA(m, v2):
    cands = [OUT / "partA_scores_v2" / f"{m}.parquet", OUT / "partA_scores" / f"{m}.parquet"] if v2 else [OUT / "partA_scores" / f"{m}.parquet"]
    for p in cands:
        if os.path.exists(p): return p
    return None
def find_nt_cap(m, st, v2):
    pref = f"nt_diag_{m}_ctx5994" if st == "clinvar" else f"nt_tok_mendel_{m}_ctx5994"
    cands = [f"{pref}_f0_ho.parquet", f"{pref}_f0.parquet", f"{pref}_f1.parquet"] if v2 else [f"{pref}_f1.parquet"]
    for name in cands:
        p = OUT / name
        if os.path.exists(p): return p
    return None
# ------------------------------------------------------------------ L by class
rowsL, BOOT, BOOT_UNM = [], {}, {}
models = []
for m, f in discover_prespec_files(a.v2, a.reduced):
    s = pd.read_parquet(f); s["chrom"] = bare(s.chrom).to_numpy()
    d = S.merge(s.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]), on=["chrom", "pos"], how="left")
    if d.p_A.notna().sum() < 0.5 * len(d): print("skip (incomplete)", m); continue
    if a.v2: print(f"[v2] L source for {m}: {os.path.relpath(f, OUT)}")
    models.append(m); P = dist(d); n = np.arange(len(d)); ri = d.ref.map(bi).to_numpy()
    d["s_ref"] = -np.log2(P[n, ri]); d["H"] = -(P * np.log2(P)).sum(1); d["top1"] = (P.argmax(1) == ri).astype(float)
    d.loc[d.p_A.isna(), ["s_ref", "H", "top1"]] = np.nan
    d["tok"] = -np.log2(np.clip(d.p_true_token.to_numpy(float), 1e-300, None)) / 6 if "p_true_token" in d and d.p_true_token.notna().any() else np.nan
    # genome-wide reference: the existing 3,000 random sites (or first 1,000 in --v2 --reduced so all models match identically)
    gp = find_partA(m, a.v2)
    g = pd.read_parquet(gp) if gp is not None else None
    if g is not None:
        V = pd.read_parquet(OUT / "partA_variants.parquet"); r = V[V.set == "random"][["chrom", "pos", "ref"]].astype({"chrom": str})
        if a.v2 and a.reduced: r = r.iloc[:1000].reset_index(drop=True)
        g["chrom"] = bare(g.chrom).to_numpy()
        r = r.merge(g.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]), on=["chrom", "pos"], how="left")
        Pg = dist(r); sg = -np.log2(Pg[np.arange(len(r)), r.ref.map(bi).to_numpy()]); sg[r.p_A.isna().to_numpy()] = np.nan
        if np.isfinite(sg).sum() >= 0.5 * len(r):
            BOOT[(m, "genome_wide")] = boot_mean(sg)
            lo_g, hi_g = ci95(BOOT[(m, "genome_wide")])
            rowsL.append(dict(model=m, family=FAM[m], cls="genome_wide_random", n=int(np.isfinite(sg).sum()), L=float(np.nanmean(sg)), L_lo=lo_g, L_hi=hi_g,
                              H=np.nan, top1=float((Pg.argmax(1) == r.ref.map(bi).to_numpy())[np.isfinite(sg)].mean()), L_token_per_nt=np.nan,
                              n_unmasked=np.nan, frac_softmasked=np.nan, L_unmasked=np.nan, L_unmasked_lo=np.nan, L_unmasked_hi=np.nan))
    for k in ORDER:
        x = d[d.cls == k]; BOOT[(m, k)] = boot_mean(x.s_ref.to_numpy())
        lo_k, hi_k = ci95(BOOT[(m, k)])
        xu = x[~x.softmasked]; BOOT_UNM[(m, k)] = boot_mean(xu.s_ref.to_numpy(), gen=rng_unm)
        lou_k, hiu_k = ci95(BOOT_UNM[(m, k)])
        n_unm = int(xu.s_ref.notna().sum())
        rowsL.append(dict(model=m, family=FAM[m], cls=k, n=int(x.s_ref.notna().sum()), L=float(x.s_ref.mean()) if x.s_ref.notna().any() else np.nan, L_lo=lo_k, L_hi=hi_k,
                          H=float(x.H.mean()) if x.H.notna().any() else np.nan, top1=float(x.top1.mean()) if x.top1.notna().any() else np.nan,
                          L_token_per_nt=float(x.tok.mean()) if x.tok.notna().any() else np.nan,
                          n_unmasked=n_unm, frac_softmasked=float(x.softmasked.mean()) if len(x) else np.nan,
                          L_unmasked=float(xu.s_ref.mean()) if n_unm > 0 else np.nan, L_unmasked_lo=lou_k, L_unmasked_hi=hiu_k))
Lt = pd.DataFrame(rowsL); Lt["info_over_uniform"] = 2 - Lt.L
for m in models:
    l_neut = Lt[(Lt.model == m) & (Lt.cls == "control_neutral")].L.iloc[0]
    for k in ORDER:
        dd = BOOT[(m, "control_neutral")] - BOOT[(m, k)]; ix = (Lt.model == m) & (Lt.cls == k)
        Lt.loc[ix, "dL_neutral"] = l_neut - Lt.loc[ix, "L"].iloc[0]
        Lt.loc[ix, "dL_neutral_lo"], Lt.loc[ix, "dL_neutral_hi"] = ci95(dd)
        ddu = BOOT[(m, "control_neutral")] - BOOT_UNM[(m, k)]
        Lt.loc[ix, "dL_neutral_unmasked"] = l_neut - Lt.loc[ix, "L_unmasked"].iloc[0]
        Lt.loc[ix, "dL_neutral_unmasked_lo"], Lt.loc[ix, "dL_neutral_unmasked_hi"] = ci95(ddu)
Lt.to_csv(OUT / f"prespec_L_by_class{SUF}.csv", index=False)
# ------------------------------------------------------------------ capability (held out by chromosome)
rowsC, CB = [], {}
vidx = {st: rng.integers(0, (C.set == st).sum(), (NB, (C.set == st).sum())) for st in ["clinvar", "mendel"]}
for m in models:
    for st in ["clinvar", "mendel"]:
        v = C[C.set == st].reset_index(drop=True); kind = None
        if FAM[m].startswith("NT"):
            f = find_nt_cap(m, st, a.v2)
            if f is None: continue
            if a.v2: print(f"[v2] cap source for {m} ({st}): {os.path.basename(f)}")
            t = pd.read_parquet(f); t["chrom"] = bare(t.chrom).to_numpy()
            v = v.merge(t[["chrom", "pos", "ref", "alt", "llr_token"]].drop_duplicates(["chrom", "pos", "ref", "alt"]), on=["chrom", "pos", "ref", "alt"], how="left")
            x = -v.llr_token.to_numpy(float); kind = f"token-level llr, 6-kb context ({os.path.basename(f)})" if a.v2 else "token-level llr, 6-kb context"
        else:
            f = find_partA(m, a.v2)
            if f is None: continue
            t = pd.read_parquet(f); t["chrom"] = bare(t.chrom).to_numpy()
            v = v.merge(t.drop(columns=["ref"], errors="ignore").drop_duplicates(["chrom", "pos"]), on=["chrom", "pos"], how="left"); P = dist(v); n = np.arange(len(v))
            x = np.log2(P[n, v.ref.map(bi).to_numpy()]) - np.log2(P[n, v.alt.map(bi).to_numpy()]); x[v.p_A.isna().to_numpy()] = np.nan
            kind = "site llr" + (" (lower bound: next-nt, 1,024-nt context)" if FAM[m] == "Evo2" else "")
        y = v.y.to_numpy().astype(int); ok = np.isfinite(x)
        if ok.mean() < 0.9: print("capability incomplete", m, st, ok.mean()); continue
        x = np.where(ok, x, np.nanmedian(x))                      # rare missing: neutral value, counted in n_missing
        bt = np.array([auroc(y[i], x[i]) for i in vidx[st]]); CB[(m, st)] = bt
        rowsC.append(dict(model=m, family=FAM[m], axis=st, n=len(v), n_pos=int(y.sum()), n_missing=int((~ok).sum()), auroc=auroc(y, x), lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5), E=1 - auroc(y, x), score=kind))
Ct = pd.DataFrame(rowsC); Ct["status"] = np.where(Ct.auroc < 0.60, "at chance", np.where(Ct.auroc >= 0.70, "capable", "intermediate")); Ct.to_csv(OUT / f"prespec_capability{SUF}.csv", index=False)
# ------------------------------------------------------------------ summaries
def summ(m, ks, boot=BOOT): return np.mean([boot[(m, k)] for k in ks], 0)
COD, REG = ["cds1", "cds2"], ["promoter", "utr5", "enhancer_dELS"]
rows = []; SB = {}
for m in models:
    Lm = Lt[Lt.model == m].set_index("cls")
    L = Lm.L; Lu = Lm.L_unmasked; r = dict(model=m, family=FAM[m], near_duplicate=m in NEARDUP)
    for nm, ks in [("coding", COD), ("regulatory", REG), ("neutral", ["control_neutral"]), ("repeat", ["control_repeat"]), ("cds3", ["cds3"])]:
        b = summ(m, ks, BOOT); SB[(m, nm)] = b; r[f"L_{nm}"] = float(L[ks].mean()); r[f"L_{nm}_lo"], r[f"L_{nm}_hi"] = ci95(b)
    for nm, ks in [("coding_unmasked", COD), ("regulatory_unmasked", REG)]:
        b = summ(m, ks, BOOT_UNM); SB[(m, nm)] = b; r[f"L_{nm}"] = float(Lu[ks].mean()); r[f"L_{nm}_lo"], r[f"L_{nm}_hi"] = ci95(b)
    if (m, "genome_wide") in BOOT:
        SB[(m, "genome")] = BOOT[(m, "genome_wide")]; r["L_genome"] = float(L["genome_wide_random"]); r["L_genome_lo"], r["L_genome_hi"] = ci95(SB[(m, "genome")])
    for nm in ["coding", "regulatory", "coding_unmasked", "regulatory_unmasked"]:
        dd = SB[(m, "neutral")] - SB[(m, nm)]; r[f"dL_neutral_{nm}"] = r["L_neutral"] - r[f"L_{nm}"]; r[f"dL_neutral_{nm}_lo"], r[f"dL_neutral_{nm}_hi"] = ci95(dd)
    for st in ["clinvar", "mendel"]:
        c = Ct[(Ct.model == m) & (Ct.axis == st)]
        if len(c): r[f"auroc_{st}"], r[f"auroc_{st}_lo"], r[f"auroc_{st}_hi"], r[f"status_{st}"] = c.auroc.iloc[0], c.lo.iloc[0], c.hi.iloc[0], c.status.iloc[0]
    rows.append(r)
Sm = pd.DataFrame(rows); Sm.to_csv(OUT / f"prespec_summary{SUF}.csv", index=False)
# ------------------------------------------------------------------ H1
h1 = []
for nm, st in [("coding", "clinvar"), ("regulatory", "mendel"), ("coding_unmasked", "clinvar"), ("regulatory_unmasked", "mendel")]:
    for r in Sm.itertuples():
        stt = getattr(r, f"status_{st}", None)
        if not isinstance(stt, str): continue
        lo, hi = getattr(r, f"dL_neutral_{nm}_lo"), getattr(r, f"dL_neutral_{nm}_hi"); Llo, Lhi = getattr(r, f"L_{nm}_lo"), getattr(r, f"L_{nm}_hi")
        if not (np.isfinite(lo) and np.isfinite(hi)): continue
        inside = (lo > -0.10 and hi < 0.10) or (Llo > 1.90 and Lhi < 2.10); above = lo > 0.10
        verdict = {"at chance": "consistent" if inside else ("REFUTES" if above else "neither (CI straddles the margin)"),
                   "capable": "consistent" if above else ("REFUTES" if (lo > -0.10 and hi < 0.10) else "neither (CI straddles the margin)"), "intermediate": "not covered by H1"}[stt]
        h1.append(dict(summary=nm, axis=st, model=r.model, family=r.family, auroc=getattr(r, f"auroc_{st}"), status=stt, L=getattr(r, f"L_{nm}"), L_lo=Llo, L_hi=Lhi, L_neutral=r.L_neutral,
                       dL_neutral=getattr(r, f"dL_neutral_{nm}"), dL_lo=lo, dL_hi=hi, H1=verdict))
pd.DataFrame(h1).to_csv(OUT / f"prespec_H1{SUF}.csv", index=False)
# ------------------------------------------------------------------ H2
def _pearson(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    dx = x - x.mean(); dy = y - y.mean()
    den = np.sqrt((dx * dx).sum() * (dy * dy).sum())
    return float((dx * dy).sum() / den) if den > 0 else np.nan
def perm_p(x, y):
    r0 = stats.spearmanr(x, y).statistic; n = len(x)
    if n <= 8: ps = [stats.spearmanr(x, np.asarray(y)[list(p)]).statistic for p in itertools.permutations(range(n))]
    else:
        r2 = np.random.default_rng(1); ps = [stats.spearmanr(x, r2.permutation(y)).statistic for _ in range(20000)]
    return r0, float(np.mean(np.abs(ps) >= abs(r0) - 1e-12))
def perm_p_pearson(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    r0 = _pearson(x, y); n = len(x)
    if not np.isfinite(r0): return np.nan, np.nan
    if n <= 8: ps = [_pearson(x, y[list(p)]) for p in itertools.permutations(range(n))]
    else:
        r2 = np.random.default_rng(2); ps = [_pearson(x, r2.permutation(y)) for _ in range(20000)]
    return r0, float(np.mean(np.abs(ps) >= abs(r0) - 1e-12))
h2 = []
def h2_group(name, ms, nm, st, note=""):
    ms = [m for m in ms if (m, "genome") in SB and (m, nm) in SB and (m, st) in CB and np.isfinite(Sm.set_index("model").loc[m, f"L_{nm}"])]
    if len(ms) < 3: return
    g = Sm.set_index("model").loc[ms]; E = 1 - g[f"auroc_{st}"].to_numpy()
    x_fn = g[f"L_{nm}"].to_numpy(); x_gw = g.L_genome.to_numpy()
    rc, pc = perm_p(x_fn, E); rg, pg = perm_p(x_gw, E)
    pr_fn, pp_fn = perm_p_pearson(x_fn, E); pr_gw, pp_gw = perm_p_pearson(x_gw, E)
    R2_fn, R2_gw = pr_fn ** 2, pr_gw ** 2
    bs_idx = range(0, NB, 2)
    bc = np.array([stats.spearmanr([SB[(m, nm)][b] for m in ms], [1 - CB[(m, st)][b] for m in ms]).statistic for b in bs_idx])
    bg = np.array([stats.spearmanr([SB[(m, "genome")][b] for m in ms], [1 - CB[(m, st)][b] for m in ms]).statistic for b in bs_idx])
    brc = np.array([_pearson([SB[(m, nm)][b] for m in ms], [1 - CB[(m, st)][b] for m in ms]) for b in bs_idx])
    brg = np.array([_pearson([SB[(m, "genome")][b] for m in ms], [1 - CB[(m, st)][b] for m in ms]) for b in bs_idx])
    bR2c, bR2g = brc ** 2, brg ** 2
    h2.append(dict(group=name, L_summary=nm, axis=st, n_points=len(ms), models="; ".join(ms), E_min=E.min(), E_max=E.max(),
                   rho_functional_L=rc, p_exact_functional=pc, rho_fn_lo=np.nanpercentile(bc, 2.5), rho_fn_hi=np.nanpercentile(bc, 97.5),
                   rho_genome_L=rg, p_exact_genome=pg, rho_gw_lo=np.nanpercentile(bg, 2.5), rho_gw_hi=np.nanpercentile(bg, 97.5),
                   diff=rc - rg, diff_lo=np.nanpercentile(bc - bg, 2.5), diff_hi=np.nanpercentile(bc - bg, 97.5),
                   r_functional_L=pr_fn, p_pearson_functional=pp_fn, r_fn_lo=np.nanpercentile(brc, 2.5), r_fn_hi=np.nanpercentile(brc, 97.5),
                   R2_functional_L=R2_fn, R2_fn_lo=np.nanpercentile(bR2c, 2.5), R2_fn_hi=np.nanpercentile(bR2c, 97.5),
                   r_genome_L=pr_gw, p_pearson_genome=pp_gw, r_gw_lo=np.nanpercentile(brg, 2.5), r_gw_hi=np.nanpercentile(brg, 97.5),
                   R2_genome_L=R2_gw, R2_gw_lo=np.nanpercentile(bR2g, 2.5), R2_gw_hi=np.nanpercentile(bR2g, 97.5),
                   r_diff=pr_fn - pr_gw, r_diff_lo=np.nanpercentile(brc - brg, 2.5), r_diff_hi=np.nanpercentile(brc - brg, 97.5),
                   R2_diff=R2_fn - R2_gw, R2_diff_lo=np.nanpercentile(bR2c - bR2g, 2.5), R2_diff_hi=np.nanpercentile(bR2c - bR2g, 97.5),
                   note=note))
indep = [m for m in models if m not in NEARDUP]
for nm, st in [("coding", "clinvar"), ("regulatory", "mendel"), ("coding_unmasked", "clinvar"), ("regulatory_unmasked", "mendel")]:
    elig = [m for m in indep if (m, "genome") in SB and (m, nm) in SB and (m, st) in CB]
    Sm_e = Sm[Sm.model.isin(elig)]
    units = [Sm_e[Sm_e.family == f].sort_values("L_coding").model.iloc[0] for f in ["NT-v2", "NT-v1", "HyenaDNA", "Evo2", "GPN-MSA"] if (Sm_e.family == f).any()]
    h2_group("across families: one unit per family (lowest coding-L checkpoint)", units, nm, st, "the pre-specified cross-family test")
    h2_group("within NT-v2", [m for m in indep if FAM[m] == "NT-v2"], nm, st)
    h2_group("within NT multi-species (post hoc grouping)", [m for m in indep if "multi-species" in m], nm, st)
    h2_group("within HyenaDNA (about 3 effective points)", [m for m in indep if FAM[m] == "HyenaDNA"], nm, st)
    h2_group("within Evo2", [m for m in indep if FAM[m] == "Evo2"], nm, st)
    h2_group("all checkpoints (DESCRIPTIVE ONLY; not independent)", indep, nm, st)
pd.DataFrame(h2).to_csv(OUT / f"prespec_H2{SUF}.csv", index=False)
# ------------------------------------------------------------------ H3 (Evo2 base series)
h3 = []; ev = [m for m in ["evo2-1b-base", "evo2-7b-base", "evo2-40b-base"] if m in models]
for m0, m1 in zip(ev[:-1], ev[1:]):
    r = dict(step=f"{m0} -> {m1}")
    for nm in ["coding", "regulatory", "coding_unmasked", "regulatory_unmasked", "genome"]:
        if (m0, nm) in SB and (m1, nm) in SB:
            dd = SB[(m1, nm)] - SB[(m0, nm)]; r[f"dL_{nm}"] = float(np.nanmean(dd)); r[f"dL_{nm}_lo"], r[f"dL_{nm}_hi"] = ci95(dd)
    for st in ["clinvar", "mendel"]:
        if (m0, st) in CB and (m1, st) in CB:
            dd = CB[(m1, st)] - CB[(m0, st)]; r[f"dAUROC_{st}"] = Ct[(Ct.model == m1) & (Ct.axis == st)].auroc.iloc[0] - Ct[(Ct.model == m0) & (Ct.axis == st)].auroc.iloc[0]; r[f"dAUROC_{st}_lo"], r[f"dAUROC_{st}_hi"] = ci95(dd)
    h3.append(r)
pd.DataFrame(h3).to_csv(OUT / f"prespec_H3{SUF}.csv", index=False)
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50)
print(Lt.pivot(index="model", columns="cls", values="L")[["genome_wide_random"] + ORDER].round(3).to_string() if "genome_wide_random" in set(Lt.cls) else Lt.pivot(index="model", columns="cls", values="L").round(3).to_string())
print(Sm[[c for c in ["model", "L_genome", "L_coding", "L_regulatory", "L_regulatory_unmasked", "L_neutral", "dL_neutral_coding", "dL_neutral_regulatory_unmasked", "auroc_clinvar", "status_clinvar", "auroc_mendel", "status_mendel"] if c in Sm]].round(3).to_string(index=False))
for nm in ["H1", "H2", "H3"]:
    t = pd.read_csv(OUT / f"prespec_{nm}{SUF}.csv") if os.path.getsize(OUT / f"prespec_{nm}{SUF}.csv") > 5 else pd.DataFrame(); print("\n", nm); print(t.drop(columns=[c for c in ["models"] if c in t]).round(3).to_string(index=False))
