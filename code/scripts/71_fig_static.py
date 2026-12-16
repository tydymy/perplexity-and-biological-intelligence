"""F3 (protein ladder), F5 (state-of-the-art forest), F6 (explainability), supplement S1-S3.
Every panel is drawn from a CSV in results/ (F6b writes its own CSV first)."""
import argparse, importlib, os, numpy as np, pandas as pd
from lib import OUT, HERE, auroc, bare
C = importlib.import_module("70_fig_common"); plt = C.plt; FAMC = C.FAMC
ap = argparse.ArgumentParser()
ap.add_argument("--v2", action="store_true", help="Use v2 6-kb NT files (f0_ho/f0/f1) and save S3_nt_marginal_vs_token_v2")
ap.add_argument("--only", default=None, help="Comma-separated subset of figures to render (e.g. F3,F6,S3)")
a = ap.parse_args()
WANT = set(x.strip() for x in a.only.split(",")) if a.only else {"F3", "F5", "F6", "S1", "S2", "S3"}
# ------------------------------------------------------------------ F3 protein ladder
if "F3" in WANT:
    P = pd.read_csv(OUT / "protein_ladder.csv"); K = pd.read_csv(OUT / "protein_clinvar_ladder.csv"); St = pd.read_csv(OUT / "protein_clinvar_steps.csv")
    m = P[P.L_bits_per_residue.notna()].merge(K[["model", "auroc_clinvar", "lo", "hi"]], on="model").sort_values("L_bits_per_residue", ascending=False)
    lab = [s.split("_")[2] for s in m.model]
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.4)); fig.subplots_adjust(wspace=0.32)
    ax[0].errorbar(m.L_bits_per_residue, m.auroc_clinvar, yerr=[m.auroc_clinvar - m.lo, m.hi - m.auroc_clinvar], xerr=1.96 * m.L_seq_se, fmt="o-", color=FAMC["ESM-2"], capsize=2)
    ax[1].errorbar(m.L_bits_per_residue, m.spearman_own_llr, yerr=[m.spearman_own_llr - m.sp_lo, m.sp_hi - m.spearman_own_llr], xerr=1.96 * m.L_seq_se, fmt="o-", color=FAMC["ESM-2"], capsize=2, label="own llr (measured L)")
    r15 = P[P.L_bits_per_residue.isna()].spearman_ProteinGym_column.iloc[0]
    ax[1].axhline(r15, color=FAMC["ESM-2"], ls=":", lw=1)
    ax[1].set_xlim(m.L_bits_per_residue.max() + 0.15, m.L_bits_per_residue.min() - 0.25)
    ax[1].text(m.L_bits_per_residue.min() - 0.18, 0.20, f"dotted: ESM-2 15B released column ({r15:.3f});\nits L was not measured", fontsize=6.5, ha="right", va="bottom")
    for a_, y in [(ax[0], m.auroc_clinvar), (ax[1], m.spearman_own_llr)]:
        for x, yy, l in zip(m.L_bits_per_residue, y, lab): a_.annotate(l, (x, yy), textcoords="offset points", xytext=(4, -9), fontsize=7)
        a_.set_xlabel("L, bits/residue (lower = better; axis reversed)")
    ax[0].invert_xaxis()
    ax[0].set_ylabel("ClinVar missense AUROC (own llr)"); ax[0].set_title("a  ESM-2: perplexity vs ClinVar capability")
    ax[1].set_ylabel("ProteinGym mean Spearman (own llr)"); ax[1].set_title("b  ESM-2: perplexity vs ProteinGym")
    sp = m.spearman_own_llr.to_numpy(); L = m.L_bits_per_residue.to_numpy(); au = m.auroc_clinvar.to_numpy(); steps = [f"{a_}→{b_}" for a_, b_ in zip(lab[:-1], lab[1:])]
    x = np.arange(len(steps)); w = 0.38
    ax[2].bar(x - w / 2, np.diff(au) / -np.diff(L), w, color=FAMC["ESM-2"], label="ClinVar AUROC per bit"); ax[2].bar(x + w / 2, np.diff(sp) / -np.diff(L), w, color=FAMC["ESM-2"], alpha=0.45, label="ProteinGym Spearman per bit")
    ax[2].axhline(0, color="k", lw=0.6); ax[2].set_xticks(x); ax[2].set_xticklabels(steps, fontsize=6.5); ax[2].set_ylabel("capability gained per bit of L removed"); ax[2].set_title("c  Return per bit of L, per step"); ax[2].legend(frameon=False)
    pd.DataFrame({"step": steps, "dL": np.diff(L), "clinvar_auroc_per_bit": np.diff(au) / -np.diff(L), "proteingym_spearman_per_bit": np.diff(sp) / -np.diff(L)}).to_csv(OUT / "fig3_per_bit_returns.csv", index=False)
    fig.suptitle("ESM-2 ladder (8M to 3B): L = masked pseudo-perplexity at 40 fixed positions per ProteinGym wild-type sequence; monotone, then saturating", fontsize=9, y=1.02)
    C.save(fig, "F3_protein_ladder")
# ------------------------------------------------------------------ F5 forest
if "F5" in WANT:
    SPEC = [("Missense (ClinVar, AUROC)", "partB_clinvar", "ClinVar missense, all", "AUROC", ["REVEL", "AlphaMissense", "ESM-1b", "CADD", "GPN-Star-V100", "Evo2_40B", "phyloP100"], {"REVEL", "AlphaMissense"}),
            ("Measured function (SGE missense, AUROC)", "partB_sge", "SGE missense (3 genes, mean of genes)", "AUROC", ["AlphaMissense", "REVEL", "CADD", "phyloP100"], set()),
            ("Splicing (SGE non-coding + splice, AUROC)", "partB_sge", "SGE non-coding+splice (3 genes, mean of genes)", "AUROC", ["Pangolin", "CADD", "SpliceAI"], set()),
            ("Splicing (MFASS, AUPRC)", "partB_mfass", "MFASS all SNVs", "AUPRC", ["Pangolin", "SpliceAI", "CADD", "phyloP100"], set()),
            ("Regulatory (TraitGym Mendelian, AUROC)", "partB_tg_mendelian", "tg_mendelian", "AUROC", ["GPN-Star-M447", "CADD", "AlphaGenome", "Borzoi", "Enformer"], set()),
            ("Regulatory (TraitGym complex, AUROC)", "partB_tg_complex", "tg_complex", "AUROC", ["AlphaGenome", "Enformer", "Borzoi", "GPN-Star-M447", "CADD"], set()),
            ("Regulatory (MPRA, per-element Spearman)", "partB_mpra", "MPRA per-element mean Spearman with |effect|", None, ["CADD", "phastCons100", "phyloP100"], set()),
            ("Regulatory (fine-mapped eQTL, AUROC)", "partB_eqtl", "fine-mapped eQTL (PIP>0.9 vs locally matched)", "AUROC", ["CADD", "phyloP100"], set())]
    rows = []
    for layer, f, sub, met, comps, circ in SPEC:
        d = pd.read_csv(OUT / f"{f}.csv"); d = d[(d.kind == "paired") & (d.a == "s_alt") & (d.subset == sub)]
        if met: d = d[d.metric == met]
        else: d = d[d.metric == d.metric.iloc[0]]
        for c in comps:
            r = d[d.b == c]
            if len(r): r = r.iloc[0]; rows.append(dict(layer=layer, ours="GPN-MSA s_alt", comparator=c, metric=r.metric, value_ours=r.value_a, value_comparator=r.value_b, delta=r.delta, lo=r.lo, hi=r.hi, circular=c in circ))
    d = pd.read_csv(OUT / "partB_protein.csv"); d = d[d.ours == "esm2_t33_650M_UR50D|llr"]
    for c in ["VenusREM", "ProSST-2048", "SaProt_650M_AF2", "PoET", "GEMME", "TranceptEVE_L", "ESM1b"]:
        r = d[d.comparator == c]
        if len(r): r = r.iloc[0]; rows.append(dict(layer="Protein (ProteinGym, Spearman)", ours="ESM-2 650M llr", comparator=c, metric="Spearman", value_ours=r.value_ours, value_comparator=r.value_comp, delta=r.delta, lo=r.lo, hi=r.hi, circular=False))
    F = pd.DataFrame(rows); F.to_csv(OUT / "fig5_forest.csv", index=False)
    fig, ax = plt.subplots(figsize=(7.2, 0.19 * len(F) + 1.6)); y = 0; yt, yl = [], []
    for layer, g in F.groupby("layer", sort=False):
        ax.text(-0.47, y - 0.75, layer, fontsize=7.5, fontweight="bold", va="center"); col = FAMC["ESM-2"] if "Protein" in layer else FAMC["GPN-MSA"]
        for r in g.itertuples():
            ax.errorbar(r.delta, y, xerr=[[r.delta - r.lo], [r.hi - r.delta]], fmt="o", color=col, mfc="white" if r.circular else col, ms=4, capsize=2, lw=1)
            yt.append(y); yl.append(f"{r.comparator}{' *' if r.circular else ''}  ({r.value_ours:.3f} vs {r.value_comparator:.3f})"); y += 1
        y += 1.4
    ax.axvline(0, color="k", lw=0.7); ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=6.5); ax.invert_yaxis(); ax.set_xlim(-0.48, 0.33)
    ax.set_xlabel("paired difference, ours − comparator (95 % block-bootstrap CI); right of 0 = ours better")
    ax.set_title("Pseudo-perplexity score vs field comparators, per layer\nred: GPN-MSA s_alt; teal: ESM-2 650M llr; open marker / * = comparator trained on or calibrated with ClinVar-like labels (circular)", fontsize=8)
    C.save(fig, "F5_sota_forest")
# ------------------------------------------------------------------ F6 explainability
if "F6" in WANT:
    E = pd.read_csv(OUT / "explain_sge_position_vs_allele.csv"); E = E[E.subset == "missense"]
    pos = E[E.statistic.str.startswith("position term")].set_index("score"); al = E[E.statistic.str.startswith("allele term")].set_index("score")
    s = pd.read_parquet(OUT / "layers" / "sge.parquet"); b = s[(s.gene == "BRCA1") & s.primary].copy()
    med = b.groupby("consequence").effect.median(); thr = (med["synonymous"] + med["nonsense"]) / 2; b["lof"] = b.effect > thr
    blk = b[b.consequence == "missense"].groupby("exon_block").size().idxmax(); t = b[b.exon_block == blk].sort_values("pos")
    t = t[["chrom", "pos", "ref", "alt", "consequence", "s_ref", "llr", "s_alt", "phyloP100", "effect", "lof", "exon_block"]]; t.to_csv(OUT / "fig6_brca1_track.csv", index=False)
    fig = plt.figure(figsize=(12.5, 3.8)); gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.7], hspace=0.12, wspace=0.25)
    # Explicit data-coordinate placements with subtle leader lines so zero labels touch markers or error bars
    LAB_POS = {
        "GPN-MSA s_alt": (0.340, 0.614, "left", "bottom"),
        "AlphaMissense": (0.576, 0.616, "left", "bottom"),
        "CADD": (0.430, 0.546, "center", "top"),
        "REVEL": (0.568, 0.546, "center", "top"),
        "GPN-MSA s_ref (position-only)": (0.478, 0.514, "left", "bottom"),
        "phyloP100 (position-only)": (0.332, 0.514, "left", "bottom"),
    }
    a0 = fig.add_subplot(gs[:, 0])
    for sc in pos.index:
        col = FAMC["GPN-MSA"] if sc.startswith("GPN-MSA s_alt") else (FAMC["position-only"] if "position-only" in sc else FAMC["comparator"])
        xv, yv = pos.loc[sc, "value"], al.loc[sc, "value"]
        a0.errorbar(xv, yv, xerr=[[xv - pos.loc[sc, "lo"]], [pos.loc[sc, "hi"] - xv]],
                    yerr=[[yv - al.loc[sc, "lo"]], [al.loc[sc, "hi"] - yv]], fmt="o", color=col, capsize=2, zorder=3)
        if sc in LAB_POS:
            tx, ty, ha, va = LAB_POS[sc]
            a0.annotate(sc, (xv, yv), xytext=(tx, ty), xycoords="data", textcoords="data", ha=ha, va=va, fontsize=6.5,
                        color=col if sc.startswith("GPN-MSA s_alt") else "k",
                        arrowprops=dict(arrowstyle="-", color="#aaaaaa", lw=0.6, shrinkA=2, shrinkB=4))
        else:
            a0.annotate(sc, (xv, yv), textcoords="offset points", xytext=(5, 4), fontsize=6.5)
    a0.set_xlim(0.325, 0.650); a0.set_ylim(0.490, 0.626)
    a0.axhline(0.5, color="k", lw=0.5, ls=":"); a0.set_xlabel("position term: Spearman of position means\n(score vs measured effect)"); a0.set_ylabel("allele term: same-position pair concordance")
    a0.set_title("a  SGE missense, 3 genes: the gap is in the position term")
    a1 = fig.add_subplot(gs[0, 1]); a2 = fig.add_subplot(gs[1, 1], sharex=a1)
    up = np.sort(t.pos.unique()); t["idx"] = np.searchsorted(up, t.pos); t.to_csv(OUT / "fig6_brca1_track.csv", index=False)
    ps = t.drop_duplicates("pos"); a1.vlines(ps.idx, 0, ps.s_ref, color=FAMC["GPN-MSA"], lw=0.8); a1.set_ylabel("s_ref (bits)\nposition term"); a1.set_title(f"b  BRCA1 SGE region {blk}: position and allele terms with the measured outcome")
    for gp in np.flatnonzero(np.diff(up) > 1):
        for ax_ in (a1,): ax_.axvline(gp + 0.5, color="k", lw=0.4, ls=":"); plt.setp(a1.get_xticklabels(), visible=False)
    for lof, col, lab in [(False, "#bbbbbb", "SGE functional"), (True, "k", "SGE loss of function")]:
        q = t[t.lof == lof]; a2.scatter(q.idx, q.llr, s=5, color=col, label=lab, lw=0)
    a2.set_ylabel("llr (bits)\nallele term"); a2.set_xlabel(f"assayed positions in genomic order (chr17:{up.min():,}-{up.max():,}, hg38; dotted = segment gaps)", fontsize=7.5); a2.legend(frameon=True, ncol=2, loc="upper right", fontsize=6.5)
    for gp in np.flatnonzero(np.diff(up) > 1): a2.axvline(gp + 0.5, color="k", lw=0.4, ls=":")
    C.save(fig, "F6_explainability")
# ------------------------------------------------------------------ S1 background choice
if "S1" in WANT:
    LAY = [("ClinVar", "partB_clinvar", "ClinVar missense, all", "AUROC"), ("SGE all", "partB_sge", "SGE all SNVs (3 genes, mean of genes)", "AUROC"), ("Mendelian", "partB_tg_mendelian", "tg_mendelian", "AUROC"),
           ("complex", "partB_tg_complex", "tg_complex", "AUROC"), ("eQTL", "partB_eqtl", "fine-mapped eQTL (PIP>0.9 vs locally matched)", "AUROC")]
    SC = [("s_ref", "I_ref, uniform (= surprisal)", "#333333", "o"), ("Iref_gen", "I_ref, genome composition", "#1f77b4", "s"), ("Iref_loc", "I_ref, local composition", "#6baed6", "^"),
          ("H", "KL, uniform (= entropy)", "#333333", "o"), ("KL_gen", "KL, genome composition", "#1f77b4", "s"), ("KL_loc", "KL, local composition", "#6baed6", "^"),
          ("llr", "dI, uniform (= llr)", "#333333", "o"), ("dI_gen", "dI, genome composition", "#1f77b4", "s"), ("dI_loc", "dI, local composition", "#6baed6", "^")]
    rows = []
    for nm, f, sub, met in LAY:
        d = pd.read_csv(OUT / f"{f}.csv"); d = d[(d.kind == "level") & (d.subset == sub) & (d.metric == met)]
        for sc, lb, _, _ in SC:
            r = d[d.a == sc]
            if len(r): rows.append(dict(layer=nm, score=sc, label=lb, value=r.value_a.iloc[0], lo=r.lo.iloc[0], hi=r.hi.iloc[0]))
    B = pd.DataFrame(rows); B.to_csv(OUT / "figS1_background.csv", index=False)
    fig, ax = plt.subplots(1, 3, figsize=(11, 3), sharey=True)
    for k, (ttl, grp) in enumerate([("position-only I_ref", SC[:3]), ("expected information KL", SC[3:6]), ("allele-aware dI", SC[6:])]):
        for j, (sc, lb, col, mk) in enumerate(grp):
            q = B[B.score == sc].set_index("layer").reindex([l[0] for l in LAY]); x = np.arange(len(q)) + (j - 1) * 0.2
            ax[k].errorbar(x, q.value, yerr=[q.value - q.lo, q.hi - q.value], fmt=mk, color=col, capsize=2, ms=4, label=lb.split(", ")[1])
        ax[k].set_xticks(range(len(LAY))); ax[k].set_xticklabels([l[0] for l in LAY], fontsize=7); ax[k].set_title(ttl); ax[k].axhline(0.5, color="k", lw=0.5, ls=":"); ax[k].legend(frameon=False)
    ax[0].set_ylabel("AUROC (GPN-MSA)"); fig.suptitle("S1  Effect of the background p0 in I(x) = log2 p(x)/p0(x): uniform is best for position-only scores; the allele-aware score is insensitive", fontsize=9, y=1.03)
    C.save(fig, "S1_background_choice")
# ------------------------------------------------------------------ S2 LoF vs GoF
if "S2" in WANT:
    Lg = pd.read_csv(OUT / "lofgof_results.csv"); Lg = Lg[(Lg.kind == "level") & Lg.cls.isin(["GOF", "LOF"])]
    sets = [("G: gene-level mechanism x ClinVar (common benign pool)", "gene-level mechanism"), ("V: variant-level mechanism (HGMD text-mined) vs ClinVar benign", "variant-level mechanism"), ("C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020)", "CARD11 measured")]
    scs = ["s_alt", "AlphaMissense", "REVEL", "CADD", "phyloP100"]; Lg[Lg.set.isin([s[0] for s in sets]) & Lg.score.isin(scs)].to_csv(OUT / "figS2_lofgof.csv", index=False)
    fig, ax = plt.subplots(1, 3, figsize=(11, 3), sharey=True)
    for k, (st, ttl) in enumerate(sets):
        for j, (cl, mk) in enumerate([("GOF", "o"), ("LOF", "s")]):
            q = Lg[(Lg.set == st) & (Lg.cls == cl)].set_index("score").reindex(scs); x = np.arange(len(scs)) + (j - 0.5) * 0.25
            cols = [FAMC["GPN-MSA"] if s_ == "s_alt" else FAMC["comparator"] for s_ in scs]
            for xi, v, lo, hi, c_ in zip(x, q.value, q.lo, q.hi, cols):
                if np.isfinite(v): ax[k].errorbar(xi, v, yerr=[[v - lo], [hi - v]], fmt=mk, color=c_, mfc=c_ if cl == "LOF" else "white", capsize=2, ms=5)
        ax[k].set_xticks(range(len(scs))); ax[k].set_xticklabels(["GPN-MSA\ns_alt", "Alpha-\nMissense", "REVEL", "CADD", "phyloP"]); ax[k].set_title(ttl)
    ax[0].set_ylabel("AUROC vs benign / neutral"); ax[0].plot([], [], "o", color="k", mfc="white", label="GoF"); ax[0].plot([], [], "s", color="k", label="LoF"); ax[0].legend(frameon=False)
    fig.suptitle("S2  Loss- versus gain-of-function across three label sets", fontsize=9, y=1.03); C.save(fig, "S2_lof_gof")
# ------------------------------------------------------------------ S3 NT marginal vs token-level (matched 6-kb context)
if "S3" in WANT:
    A = pd.read_csv(OUT / "nt_token_ladder.csv"); B6 = pd.read_csv(OUT / "nt_token_6k_ladder.csv")
    L_map = dict(zip(A.model, A.L))
    if a.v2:
        for cand_sm in [OUT / "prespec_summary_v2.csv", OUT / "prespec_summary_v2_reduced.csv"]:
            if os.path.exists(cand_sm):
                sm2 = pd.read_csv(cand_sm)
                if "L_genome" in sm2.columns:
                    L_map.update({r.model: r.L_genome for r in sm2.itertuples() if np.isfinite(getattr(r, "L_genome", np.nan))})
                break
    def _find_nt_6k(prefix, model):
        cands = ([f"{prefix}_{model}_ctx5994_f0_ho.parquet", f"{prefix}_{model}_ctx5994_f0.parquet", f"{prefix}_{model}_ctx5994_f1.parquet"]
                 if a.v2 else [f"{prefix}_{model}_ctx5994_f1.parquet"])
        for nm in cands:
            p = OUT / nm
            if os.path.exists(p): return p
        return None
    def _eval_6k(meta_df, prefix, bench_set):
        rng_s3 = np.random.default_rng(20261129)
        cap_df = pd.read_csv(HERE / "prespec" / "capability_variants.tsv", sep="\t", dtype={"chrom": str})
        cap_df = cap_df[cap_df.set == bench_set][["chrom", "pos", "ref", "alt", "y"]].drop_duplicates(["chrom", "pos", "ref", "alt"])
        rows_s3 = []; used_ho = False
        for r in meta_df.itertuples():
            p = _find_nt_6k(prefix, r.model)
            if p is None: continue
            if "_ho." in os.path.basename(p): used_ho = True
            d = pd.read_parquet(p)
            if "y" not in d.columns or d["y"].isna().all():
                d["chrom"] = bare(d.chrom).to_numpy()
                d = d.drop(columns=["y"], errors="ignore").merge(cap_df, on=["chrom", "pos", "ref", "alt"], how="inner")
            ok_t = np.isfinite(d.llr_token) & np.isfinite(d.y)
            if ok_t.sum() < 20: continue
            yt = d.y[ok_t].to_numpy().astype(int); xt = -d.llr_token[ok_t].to_numpy(float)
            at = auroc(yt, xt)
            idx = rng_s3.integers(0, len(yt), (500, len(yt)))
            bt = np.array([auroc(yt[i], xt[i]) for i in idx])
            am = np.nan
            if "llr_marg" in d.columns:
                ok_m = np.isfinite(d.llr_marg) & np.isfinite(d.y)
                if ok_m.sum() >= 20: am = auroc(d.y[ok_m].to_numpy().astype(int), -d.llr_marg[ok_m].to_numpy(float))
            if not np.isfinite(am):
                am = getattr(r, "auroc_marginal_llr", getattr(r, "auroc_marginal_partA", np.nan))
            rows_s3.append(dict(model=r.model, family=r.family, L=L_map.get(r.model, r.L),
                                auroc_tok=at, lo=float(np.percentile(bt, 2.5)), hi=float(np.percentile(bt, 97.5)), auroc_marg=am))
        return pd.DataFrame(rows_s3), used_ho
    C6, c_ho = _eval_6k(A, "nt_diag", "clinvar")
    M6, m_ho = _eval_6k(B6[B6.benchmark == "mendel"], "nt_tok_mendel", "mendel")
    BR6 = B6[B6.benchmark == "brca1"].copy()
    BR6["L"] = BR6.model.map(lambda m_: L_map.get(m_, np.nan)).fillna(BR6.L)
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2), sharey=True)
    def pan(a_, d, tok, tlo, thi, marg, ttl):
        d = d.sort_values("L", ascending=False); x = np.arange(len(d)); cols = [FAMC[f] for f in d.family]
        for xi, r, c_ in zip(x, d.itertuples(), cols):
            a_.errorbar(xi + 0.12, getattr(r, tok), yerr=[[getattr(r, tok) - getattr(r, tlo)], [getattr(r, thi) - getattr(r, tok)]], fmt="o", color=c_, capsize=2, ms=5)
            a_.plot(xi - 0.12, getattr(r, marg), "o", color=c_, mfc="white", ms=5)
        a_.set_xticks(x); a_.set_xticklabels([C.short(m_) + f"\nL={l:.2f}" for m_, l in zip(d.model, d.L)], rotation=60, fontsize=6, ha="right"); a_.axhline(0.5, color="k", lw=0.5, ls=":"); a_.set_title(ttl)
    if len(C6):
        pan(ax[0], C6, "auroc_tok", "lo", "hi", "auroc_marg", "ClinVar (6-kb, held-out)" if c_ho else "ClinVar (6-kb)")
    else:
        pan(ax[0], A, "auroc_token_llr", "tok_lo", "tok_hi", "auroc_marginal_llr", "ClinVar (token: 1-kb, 6 frames)")
    if len(M6):
        pan(ax[1], M6, "auroc_tok", "lo", "hi", "auroc_marg", "Mendelian (6-kb, held-out)" if m_ho else "Mendelian (6-kb)")
    else:
        pan(ax[1], B6[B6.benchmark == "mendel"], "auroc_token_llr_6kb", "lo", "hi", "auroc_marginal_partA", "Mendelian (6-kb)")
    pan(ax[2], BR6, "auroc_token_llr_6kb", "lo", "hi", "auroc_marginal_partA", "BRCA1 SGE (6-kb)")
    ax[0].set_ylabel("AUROC"); ax[0].set_ylim(0.42, 0.72)
    ax[2].plot([], [], "o", color="k", label="token-level 6-mer llr (6-kb)"); ax[2].plot([], [], "o", color="k", mfc="white", label="base-marginalised llr"); ax[2].legend(frameon=False, loc="upper right")
    fig.suptitle("S3  Nucleotide Transformer: base-marginalised vs token-level scoring at matched 6-kb context (blue NT-v2, orange NT-v1), ordered by falling L", fontsize=8.8, y=1.03)
    C.save(fig, "S3_nt_marginal_vs_token_v2" if a.v2 else "S3_nt_marginal_vs_token")
