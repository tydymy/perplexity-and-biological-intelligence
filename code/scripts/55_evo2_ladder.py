"""Evo2 ladder: own L (bits/nt, 3,000 random sites, next-nt both strands, 1,024-nt context) and own
capability axes per checkpoint, next to the capability computed from RELEASED Evo2 columns on the
same variants. Released scores are whole-window likelihood differences (alt window vs ref window);
ours is the site-level next-nucleotide llr, so agreement is a pipeline check, not an identity."""
import os
import numpy as np, pandas as pd
from scipy import stats
from lib import MAIN, OUT, BASES, auroc, bare, conservation
V = pd.read_parquet(OUT / "partA_variants.parquet"); V["chrom"] = bare(V.chrom).to_numpy(); bi = {b: i for i, b in enumerate(BASES)}
sge = pd.read_parquet(OUT / "layers" / "sge.parquet")
sge = sge[(sge.gene == "BRCA1") & sge.primary].groupby(["chrom", "pos", "ref", "alt"], as_index=False).agg(effect=("effect", "mean"), consequence=("consequence", "first"))
med = sge.groupby("consequence").effect.median(); sge["lof"] = (sge.effect > (med["synonymous"] + med["nonsense"]) / 2).astype(float); sge["chrom"] = bare(sge.chrom).to_numpy()
V = V.merge(sge[["chrom", "pos", "ref", "alt", "lof"]], on=["chrom", "pos", "ref", "alt"], how="left"); V.loc[V.set == "brca1", "y"] = V.loc[V.set == "brca1", "lof"]
REL = {}
for setname, d in [("mendel", "omim_traitgym"), ("clinvar", "clinvar_vs_benign")]:
    t = pd.read_parquet(MAIN / "data" / d / "test.parquet")[["chrom", "pos", "ref", "alt"]]; t["chrom"] = bare(t.chrom).to_numpy()
    for col in ["Evo2_7B", "Evo2_40B"]:
        t[col] = -pd.read_parquet(MAIN / "data" / d / "predictions" / f"{col}.parquet").iloc[:, 0].to_numpy(float)
    if setname == "mendel":
        t["Evo2_1B"] = -pd.read_parquet(MAIN / "data/traitgym/mendelian_traits_matched_9/features/evo2_1b_base_LLR.parquet").iloc[:, 0].to_numpy(float)
    REL[setname] = t.drop_duplicates(["chrom", "pos", "ref", "alt"])
CK = [("evo2_1b_base (8k ctx training), NO FP8: diagnostic", OUT / "evo2_parts" / "evo2-1b-base_nofp8.parquet", "Evo2_1B"),
      ("evo2_7b_base (8k ctx training)", OUT / "partA_scores" / "evo2-7b-base.parquet", "Evo2_7B"),
      ("evo2_7b (1M ctx training)", OUT / "partA_scores" / "evo2-7b.parquet", "Evo2_7B")]
rng = np.random.default_rng(5); rows = []
for name, f, relcol in CK:
    if not os.path.exists(f): continue
    s = pd.read_parquet(f); s["chrom"] = bare(s.chrom).to_numpy()
    d = V.merge(s.drop(columns=["ref"]), on=["chrom", "pos"], how="inner")
    P = np.clip(d[[f"p_{b}" for b in BASES]].to_numpy(float), 1e-12, None); n = np.arange(len(d))
    ri = d.ref.map(bi).to_numpy(); d["s_ref"] = -np.log2(P[n, ri]); d["H"] = -(P * np.log2(P)).sum(1)
    d["path"] = d.s_ref - (-np.log2(P[n, d.alt.map(bi).fillna(0).astype(int).to_numpy()]))  # = log2 p(alt)/p(ref) negated below
    d["path"] = -d["path"]                                                                  # llr_ref_over_alt: higher = more pathogenic
    r = d[d.set == "random"]; row = dict(checkpoint=name, n_params=int(s.n_params.iloc[0]), context_nt=int(s.ctx.iloc[0]), n_random=int(r.s_ref.notna().sum()), L_bits_per_nt=r.s_ref.mean(),
                                         L_se=r.s_ref.std() / np.sqrt(r.s_ref.notna().sum()), top1_acc=float((P[(d.set == "random").to_numpy()].argmax(1) == ri[(d.set == "random").to_numpy()]).mean()))
    ph = conservation(r.chrom.to_numpy(), r.pos.to_numpy()).phyloP100way.to_numpy(); ok = np.isfinite(ph) & r.H.notna().to_numpy()
    row["rho_negH_phyloP"] = stats.spearmanr(-r.H.to_numpy()[ok], ph[ok]).statistic
    for st in ["clinvar", "mendel", "brca1"]:
        g = d[(d.set == st) & d.y.notna() & np.isfinite(d.path)]
        if len(g) < 50: continue
        y = g.y.to_numpy().astype(int); x = g.path.to_numpy(); idx = rng.integers(0, len(g), (500, len(g))); bt = np.array([auroc(y[i], x[i]) for i in idx])
        row[f"auroc_{st}_own"] = auroc(y, x); row[f"{st}_lo"] = np.percentile(bt, 2.5); row[f"{st}_hi"] = np.percentile(bt, 97.5); row[f"n_{st}"] = len(g)
        if st in REL and relcol in REL[st]:
            m = g.merge(REL[st][["chrom", "pos", "ref", "alt", relcol]], on=["chrom", "pos", "ref", "alt"], how="inner"); m = m[np.isfinite(m[relcol])]
            row[f"auroc_{st}_released_{relcol[5:]}_same_variants"] = auroc(m.y.to_numpy().astype(int), m[relcol].to_numpy()); row[f"spearman_{st}_own_vs_released"] = stats.spearmanr(m.path, m[relcol]).statistic
    rows.append(row)
T = pd.DataFrame(rows); T.to_csv(OUT / "evo2_ladder.csv", index=False); pd.set_option("display.width", 300); print(T.round(4).T.to_string())
