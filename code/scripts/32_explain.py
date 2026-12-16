"""What the decomposition explains, and where the gap to the state of the art sits.

Saturation genome editing gives up to three measured alleles at one position, so a predictor
can be split into
   POSITION term: its per-position mean  -> does it find the sensitive positions?
                  (Spearman of position-mean score with position-mean measured effect)
   ALLELE term:   its within-position deviation -> with the position fixed, does it order the alleles?
                  (share of same-position allele pairs ordered correctly; 0.5 = chance; a
                   position-only score is 0.5 by construction)
and `icc` = share of the predictor's own variance that lies between positions.
All predictors are evaluated on the SAME variants (missense with every score present), per gene,
averaged over genes; exon-sized (2-kb) blocks resampled; paired differences use shared draws.
Also: ClinVar missense, AUROC within deciles of the position term s_ref (what is left once the
position is held approximately fixed), and worked examples.
"""
import numpy as np, pandas as pd
from scipy.stats import rankdata
from lib import OUT, DIRECTION, auroc, bare

def spear(a, b):
    if len(a) < 3: return np.nan
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0: return np.nan
    return float(np.corrcoef(ra, rb)[0, 1])

def icc1(x, sid):
    G = sid.max() + 1; k = np.bincount(sid, minlength=G).astype(float)
    m = np.bincount(sid, x, minlength=G) / k
    ssw = np.bincount(sid, (x - m[sid]) ** 2, minlength=G)
    n = k.sum(); grand = x.mean()
    msb = (k * (m - grand) ** 2).sum() / (G - 1); msw = ssw.sum() / (n - G)
    k0 = (n - (k ** 2).sum() / n) / (G - 1)
    return float((msb - msw) / (msb + (k0 - 1) * msw))

d = pd.read_parquet(OUT / "layers" / "sge.parquet")
d = d[d.primary & (d.gene != "DDX3X")].copy()
d = d.groupby(["gene", "chrom", "pos", "ref", "alt"], as_index=False).agg(
    {**{c: "first" for c in d.columns if c not in ("gene", "chrom", "pos", "ref", "alt", "effect", "score")}, "effect": "mean"})
key = d[["chrom", "pos", "ref", "alt"]].assign(chrom=bare(d.chrom).to_numpy())
for nm in ["CADD", "AlphaMissense", "REVEL"]:
    c = pd.read_parquet(OUT / "comparators" / f"sge_{nm}.parquet"); c["chrom"] = c.chrom.astype(str)
    d[nm] = key.merge(c, on=["chrom", "pos", "ref", "alt"], how="left")[nm].to_numpy()
d["GPN-MSA s_alt"] = d.s_alt; d["GPN-MSA s_ref (position-only)"] = -d.s_ref; d["GPN-MSA llr (neg)"] = -d.llr
d["phyloP100 (position-only)"] = d.phyloP100
rng = np.random.default_rng(20261124); NB = 1000
out = []
for subset, mask, scores in [
        ("missense", d.consequence == "missense", ["GPN-MSA s_alt", "GPN-MSA s_ref (position-only)", "phyloP100 (position-only)", "CADD", "AlphaMissense", "REVEL"]),
        ("all SNVs", d.consequence.notna(), ["GPN-MSA s_alt", "GPN-MSA s_ref (position-only)", "phyloP100 (position-only)", "CADD"])]:
    g = d[mask].dropna(subset=scores + ["effect"]).copy()
    g = g[g.groupby(["gene", "pos"]).effect.transform("size") >= 2].reset_index(drop=True)
    genes = g.gene.unique()
    per_gene = {}
    for gene in genes:
        q = g[g.gene == gene].reset_index(drop=True)
        sid = pd.factorize(q.pos)[0]; blk = pd.factorize(q.exon_block)[0]; nb = blk.max() + 1
        e = q.effect.to_numpy(float); G = sid.max() + 1; k = np.bincount(sid, minlength=G).astype(float)
        em = np.bincount(sid, e, minlength=G) / k
        site_blk = np.zeros(G, int); site_blk[sid] = blk
        order = np.argsort(sid, kind="stable"); st = np.r_[0, np.cumsum(k.astype(int))]
        pi, pj = [], []
        for s in range(G):
            idx = order[st[s]:st[s + 1]]
            for x in range(len(idx)):
                for y in range(x + 1, len(idx)):
                    pi.append(idx[x]); pj.append(idx[y])
        pi, pj = np.array(pi), np.array(pj); de = e[pi] - e[pj]; keep = de != 0; pi, pj, de = pi[keep], pj[keep], de[keep]
        X = {s: q[s].to_numpy(float) for s in scores}
        xm = {s: np.bincount(sid, X[s], minlength=G) / k for s in scores}
        conc = {s: np.where(X[s][pi] == X[s][pj], 0.5, (np.sign(X[s][pi] - X[s][pj]) == np.sign(de)).astype(float)) for s in scores}
        sb = [np.flatnonzero(site_blk == b) for b in range(nb)]; pb = [np.flatnonzero(blk[pi] == b) for b in range(nb)]
        rb = [np.flatnonzero(blk == b) for b in range(nb)]
        def stat(sites, pairs, rows):
            return {s: (spear(xm[s][sites], em[sites]), conc[s][pairs].mean() if len(pairs) else np.nan, spear(X[s][rows], e[rows])) for s in scores}
        pt = stat(np.arange(G), np.arange(len(de)), np.arange(len(q)))
        bs = []
        for _ in range(NB):
            pick = rng.integers(0, nb, nb)
            bs.append(stat(np.concatenate([sb[b] for b in pick]), np.concatenate([pb[b] for b in pick]), np.concatenate([rb[b] for b in pick])))
        per_gene[gene] = (pt, bs, {s: icc1(X[s], sid) for s in scores}, icc1(e, sid), len(q), G, len(de))
    names = ["position term: Spearman(position-mean score, position-mean effect)", "allele term: same-position pair concordance", "pooled Spearman with effect"]
    for j, nm in enumerate(names):
        mean_pt = {s: np.mean([per_gene[x][0][s][j] for x in genes]) for s in scores}
        mean_bs = {s: np.array([np.mean([per_gene[x][1][b][s][j] for x in genes]) for b in range(NB)]) for s in scores}
        for s in scores:
            rec = dict(subset=subset, statistic=nm, score=s, n_variants=sum(per_gene[x][4] for x in genes),
                       n_positions=sum(per_gene[x][5] for x in genes), n_pairs=sum(per_gene[x][6] for x in genes),
                       value=mean_pt[s], lo=np.nanpercentile(mean_bs[s], 2.5), hi=np.nanpercentile(mean_bs[s], 97.5),
                       icc_of_score=np.mean([per_gene[x][2][s] for x in genes]), icc_of_measured_effect=np.mean([per_gene[x][3] for x in genes]))
            dd = mean_bs["GPN-MSA s_alt"] - mean_bs[s]
            rec.update(gpn_s_alt_minus_this=mean_pt["GPN-MSA s_alt"] - mean_pt[s], d_lo=np.nanpercentile(dd, 2.5), d_hi=np.nanpercentile(dd, 97.5))
            out.append(rec)
T = pd.DataFrame(out); T.to_csv(OUT / "explain_sge_position_vs_allele.csv", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_rows", 200); pd.set_option("display.max_colwidth", 70)
print(T.round(3).to_string(index=False))

# ---- ClinVar: hold the position term approximately fixed
c = pd.read_parquet(OUT / "layers" / "clinvar.parquet")
k2 = c[["chrom", "pos", "ref", "alt"]].assign(chrom=bare(c.chrom).to_numpy())
rv = pd.read_parquet(OUT / "comparators" / "clinvar_REVEL.parquet"); rv["chrom"] = rv.chrom.astype(str)
c["REVEL"] = k2.merge(rv, on=["chrom", "pos", "ref", "alt"], how="left").REVEL.to_numpy()
c["CADDo"] = -c.CADD; c["ESM1bo"] = -c["ESM-1b"]; c["neg_llr"] = -c.llr; c["neg_s_ref"] = -c.s_ref
c = c.dropna(subset=["s_ref", "llr", "AlphaMissense", "REVEL", "CADDo", "ESM1bo"]).reset_index(drop=True)
c["dec"] = pd.qcut(c.s_ref.rank(method="first"), 10, labels=False)
rows = []
for sc_, lab in [("neg_s_ref", "GPN-MSA s_ref (position-only)"), ("s_alt", "GPN-MSA s_alt"), ("neg_llr", "GPN-MSA llr"), ("AlphaMissense", "AlphaMissense"),
                 ("REVEL", "REVEL"), ("CADDo", "CADD"), ("ESM1bo", "ESM-1b")]:
    w = [auroc(g.y.to_numpy() > 0, g[sc_].to_numpy()) for _, g in c.groupby("dec") if 5 < g.y.sum() < len(g) - 5]
    rows.append(dict(score=lab, n=len(c), pooled_auroc=auroc(c.y.to_numpy() > 0, c[sc_].to_numpy()), mean_auroc_within_s_ref_decile=float(np.mean(w)),
                     min_decile=float(np.min(w)), max_decile=float(np.max(w))))
W = pd.DataFrame(rows); W.to_csv(OUT / "explain_clinvar_within_position_strata.csv", index=False); print(W.round(4).to_string(index=False))
# rank correlations between predictors and the position term
cc = c[["neg_s_ref", "s_alt", "neg_llr", "AlphaMissense", "REVEL", "CADDo", "ESM1bo"]].corr(method="spearman")
cc.to_csv(OUT / "explain_clinvar_score_correlations.csv"); print(cc.round(3).to_string())

# ---- worked examples (BRCA1): the same s_alt reached two different ways
b = d[(d.gene == "BRCA1") & (d.consequence == "missense")].dropna(subset=["AlphaMissense"]).copy()
med = d[d.gene == "BRCA1"].groupby("consequence").effect.median(); b["lof"] = b.effect > (med["synonymous"] + med["nonsense"]) / 2
hi = b[b.s_alt > b.s_alt.quantile(0.9)]
ex = pd.concat([hi.nsmallest(4, "s_ref").assign(why="high s_alt because the POSITION is constrained (s_ref ~ 0): any change is surprising"),
                hi.nlargest(4, "s_ref").assign(why="high s_alt with the largest s_ref among high-s_alt variants: the REFERENCE residue is itself unexpected, or the specific allele is disfavoured"),
                b[(b.s_alt < b.s_alt.quantile(0.3)) & b.lof].nlargest(4, "AlphaMissense").assign(why="measured LoF in the bottom 30% of s_alt (missed by GPN-MSA), ordered by AlphaMissense")])
ex = ex[["why", "hgvs", "aa_ref", "aa_alt", "s_ref", "llr", "s_alt", "H", "phyloP100", "AlphaMissense", "REVEL", "CADD", "effect", "lof"]]
ex.to_csv(OUT / "explain_examples_brca1.csv", index=False); print(ex.round(3).to_string(index=False))
