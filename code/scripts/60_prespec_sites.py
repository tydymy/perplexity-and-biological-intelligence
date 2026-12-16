"""Build the pre-specified site table from ANNOTATION ONLY (no model scores, no clinical or
functional labels). Rules are those written in scoped/PRESPEC.md. Deterministic given SEED.
Outputs scoped/prespec/sites.tsv (+ sha256) and scoped/prespec/capability_variants.tsv."""
import gzip, hashlib, sys
import numpy as np, pandas as pd
from lib import MAIN, OUT, HERE, NEW, PYBW, fasta, bare, conservation
sys.path.append(PYBW); import pyBigWig
SEED = 20261125; N = 2000; NRED = 200
LCHR = [str(i) for i in range(1, 22, 2)]                      # L sites: odd autosomes
ECHR = [str(i) for i in range(2, 23, 2)] + ["X"]              # capability variants: even autosomes + X
rng = np.random.default_rng(SEED); fa = fasta(); CL = {c: fa.chrom_length("chr" + c) for c in LCHR}
# ---------------- annotation
rows = []
with gzip.open(MAIN / "data/gencode/gencode.v46.basic.annotation.gtf.gz", "rt") as fh:
    for ln in fh:
        if ln[0] == "#": continue
        f = ln.rstrip("\n").split("\t")
        if f[2] not in ("exon", "CDS", "transcript", "gene"): continue
        c = f[0][3:]
        a = f[8]
        gn = a.split('gene_name "')[1].split('"')[0]
        tid = a.split('transcript_id "')[1].split('"')[0] if "transcript_id" in a else ""
        rows.append((c, f[2], int(f[3]), int(f[4]), f[6], gn, tid, "MANE_Select" in a, 'gene_type "protein_coding"' in a))
G = pd.DataFrame(rows, columns=["chrom", "feat", "start", "end", "strand", "gene", "tid", "mane", "pc"])
SGE = ["BRCA1", "DDX3X", "BAP1", "RAD51C", "CARD11"]
sge_iv = G[(G.feat == "gene") & G.gene.isin(SGE)]
# benchmark variant positions (every benchmark layer used anywhere in the project report)
bpos = {c: set() for c in LCHR}
V = pd.read_parquet(OUT / "partA_variants.parquet")
srcs = [V[V.set != "random"]] + [pd.read_parquet(OUT / "layers" / f"{n}.parquet", columns=["chrom", "pos"]) for n in
        ["clinvar", "eqtl", "lofgof_G", "lofgof_V", "mfass", "mpra", "sge", "tg_complex", "tg_mendelian"]]
for d in srcs:
    ch = bare(d.chrom).to_numpy()
    for c in LCHR: bpos[c].update(d.pos.to_numpy()[ch == c].tolist())
old_random = V[V.set == "random"]; ch = bare(old_random.chrom).to_numpy()
for c in LCHR: bpos[c].update(old_random.pos.to_numpy()[ch == c].tolist())        # keep the genome-wide reference set disjoint too
bb = pyBigWig.open(str(NEW / "ccre" / "encodeCcreCombined.bb"))
cand = {k: [] for k in ["cds1", "cds2", "cds3", "splice_donor", "splice_acceptor", "utr5", "utr3", "promoter", "enhancer_dELS"]}
masks = {}
def mark(m, s, e):  # 1-based inclusive
    m[max(s, 1):e + 1] = True
for c in LCHR:
    L = CL[c]; g = G[G.chrom == c]
    exon_any = np.zeros(L + 2, bool); exon_pad = np.zeros(L + 2, bool); cds_any = np.zeros(L + 2, bool); excl = np.zeros(L + 2, bool); ccre = np.zeros(L + 2, bool); dels = np.zeros(L + 2, bool); genic = np.zeros(L + 2, bool)
    for s, e in g[g.feat == "exon"][["start", "end"]].drop_duplicates().itertuples(index=False): mark(exon_any, s, e); mark(exon_pad, s - 50, e + 50)
    for s, e in g[g.feat == "CDS"][["start", "end"]].drop_duplicates().itertuples(index=False): mark(cds_any, s, e)
    for s, e in g[g.feat == "gene"][["start", "end"]].itertuples(index=False): mark(genic, s, e)
    for s, e in sge_iv[sge_iv.chrom == c][["start", "end"]].itertuples(index=False): mark(excl, s - 10000, e + 10000)
    excl[np.fromiter(bpos[c], int, len(bpos[c]))] = True
    for s, e, rest in bb.entries("chr" + c, 0, L):
        mark(ccre, s + 1, e)
        if rest.split("\t")[7] == "dELS": mark(dels, s + 1, e)
    tss = g[(g.feat == "transcript")]; tss_pos = np.where(tss.strand == "+", tss.start, tss.end)
    near_tss = np.zeros(L + 2, bool)
    for p in tss_pos: mark(near_tss, p - 2000, p + 2000)
    masks[c] = dict(exon_any=exon_any, exon_pad=exon_pad, ccre=ccre, excl=excl, genic=genic)
    m = g[g.mane & g.pc]
    for tid, t in m[m.feat.isin(["exon", "CDS"])].groupby("tid"):
        st = t.strand.iloc[0]; gene = t.gene.iloc[0]
        ex = t[t.feat == "exon"].sort_values("start"); cd = t[t.feat == "CDS"].sort_values("start")
        if len(cd) == 0: continue
        cp = np.concatenate([np.arange(s, e + 1) for s, e in zip(cd.start, cd.end)])
        if st == "-": cp = cp[::-1]
        if len(cp) % 3 == 0:
            for k in range(3):
                p = cp[k::3]; p = p[~excl[p]]
                cand[f"cds{k+1}"].append(pd.DataFrame({"chrom": c, "pos": p, "gene": gene, "strand": st, "detail": f"codon_pos{k+1}"}))
        cmin, cmax = cd.start.min(), cd.end.max()
        ep = np.concatenate([np.arange(s, e + 1) for s, e in zip(ex.start, ex.end)])
        up = ep[(ep < cmin) & ~cds_any[ep] & ~excl[ep]]; dn = ep[(ep > cmax) & ~cds_any[ep] & ~excl[ep]]
        u5, u3 = (up, dn) if st == "+" else (dn, up)
        if st == "+": u3 = u3[u3 > cmax + 3]
        else: u3 = u3[u3 < cmin - 3]                                   # drop the stop codon
        cand["utr5"].append(pd.DataFrame({"chrom": c, "pos": u5, "gene": gene, "strand": st, "detail": "MANE 5'UTR, not CDS in any basic transcript"}))
        cand["utr3"].append(pd.DataFrame({"chrom": c, "pos": u3, "gene": gene, "strand": st, "detail": "MANE 3'UTR, not CDS in any basic transcript"}))
        es, ee = ex.start.to_numpy(), ex.end.to_numpy()
        for i in range(len(es) - 1):                                    # intron between exon i and i+1 (genomic order)
            a5, a3 = (ee[i] + 1, ee[i] + 2), (es[i + 1] - 2, es[i + 1] - 1)
            if es[i + 1] - ee[i] - 1 < 20: continue
            don, acc = (a5, a3) if st == "+" else (a3, a5)
            for nm, pp in [("splice_donor", don), ("splice_acceptor", acc)]:
                pp = [q for q in pp if not excl[q] and not exon_any[q]]
                cand[nm].append(pd.DataFrame({"chrom": c, "pos": pp, "gene": gene, "strand": st, "detail": "canonical dinucleotide of a MANE intron"}))
        t0 = ex.start.min() if st == "+" else ex.end.max()
        pr = np.arange(t0 - 200, t0) if st == "+" else np.arange(t0 + 1, t0 + 201)
        pr = pr[(pr > 0) & (pr <= L)]; pr = pr[~exon_any[pr] & ~excl[pr]]
        cand["promoter"].append(pd.DataFrame({"chrom": c, "pos": pr, "gene": gene, "strand": st, "detail": "200 nt upstream of MANE TSS, not exonic"}))
    p = np.flatnonzero(dels & ~exon_pad & ~near_tss & ~excl)
    cand["enhancer_dELS"].append(pd.DataFrame({"chrom": c, "pos": p, "gene": "", "strand": ".", "detail": "ENCODE dELS cCRE, >2 kb from any TSS, >50 nt from any exon"}))
    print("annotated chr" + c, flush=True)
def window_ok(c, p):
    s = fa.fetch("chr" + c, p - 3001, p + 3000)
    return len(s) == 6001 and "N" not in s.upper()
def raw_fetch(c, s, e):
    """case-preserving read (the project reader upper-cases); 0-based half-open, in range"""
    length, offset, lb, lw = fa.index["chr" + c]
    b0 = offset + s // lb * lw + s % lb; b1 = offset + (e - 1) // lb * lw + (e - 1) % lb + 1
    fa._fh.seek(b0); return fa._fh.read(b1 - b0).replace(b"\n", b"").decode()
def raw_base(c, p):
    return raw_fetch(c, int(p) - 1, int(p))
def take(df, n, need_upper=None):
    df = df.drop_duplicates(["chrom", "pos"]); df = df.iloc[rng.permutation(len(df))]
    out = []
    for r in df.itertuples(index=False):
        b = raw_base(r.chrom, r.pos)
        if b.upper() not in "ACGT" or not window_ok(r.chrom, r.pos): continue
        if need_upper is True and not b.isupper(): continue
        if need_upper is False and not b.islower(): continue
        out.append(r._asdict() | {"ref": b.upper(), "softmasked": b.islower()})
        if len(out) == n: break
    return pd.DataFrame(out)
S = []
CAND = {k: pd.concat(lst).astype({"pos": int}).drop_duplicates(["chrom", "pos"]) for k, lst in cand.items()}
allc = pd.concat([d[["chrom", "pos"]] for d in CAND.values()]); amb = allc[allc.duplicated(keep=False)].drop_duplicates()
print("positions qualifying for more than one annotation class (removed from all):", len(amb), flush=True)
ambset = set(zip(amb.chrom, amb.pos))
for k, d in CAND.items():
    d = d[[(c, q) not in ambset for c, q in zip(d.chrom, d.pos)]]
    print(k, "candidates", len(d), flush=True)
    d = take(d, N); d["cls"] = k; S.append(d); print(k, len(d), flush=True)
taken = set(zip(pd.concat(S).chrom, pd.concat(S).pos))
# genome-wide candidate draw for the three sequence-defined classes
tot = sum(CL.values()); n_c = 4_000_000
cc = rng.choice(LCHR, n_c, p=[CL[c] / tot for c in LCHR]); pp = (rng.random(n_c) * np.array([CL[c] for c in cc])).astype(int) + 1
keepR, keepU = [], []
for c in LCHR:
    p = np.unique(pp[cc == c]); m = masks[c]
    p = p[~m["exon_pad"][p] & ~m["excl"][p]]
    seq = raw_fetch(c, 0, CL[c]); b = np.frombuffer(seq.encode(), "S1")[p - 1].astype(str)
    lower = np.char.islower(b); acgt = np.isin(np.char.upper(b), list("ACGT"))
    keepR.append(pd.DataFrame({"chrom": c, "pos": p[lower & acgt & ~m["ccre"][p]]}))
    keepU.append(pd.DataFrame({"chrom": c, "pos": p[~lower & acgt], "ccre": m["ccre"][p[~lower & acgt]]}))
    del seq
R = pd.concat(keepR); U = pd.concat(keepU)
cons = conservation(U.chrom.to_numpy(), U.pos.to_numpy()); U["phyloP"] = cons.phyloP100way.to_numpy(); U["phastCons"] = cons.phastCons100way.to_numpy()
for nm, d, det, up in [
    ("conserved_noncoding", U[U.phyloP >= 3.0], "phyloP100way >= 3.0, not soft-masked, >50 nt from any exon", True),
    ("control_neutral", U[(U.phyloP.abs() < 1.0) & (U.phastCons < 0.1) & ~U.ccre], "|phyloP100way| < 1 and phastCons100way < 0.1, not soft-masked, not cCRE, >50 nt from any exon", True),
    ("control_repeat", R, "soft-masked (RepeatMasker/TRF lowercase in UCSC hg38.fa), not cCRE, >50 nt from any exon", False)]:
    d = d[["chrom", "pos"]].assign(gene="", strand=".", detail=det); d = d[[(c, q) not in taken for c, q in zip(d.chrom, d.pos)]]; t = take(d, N, up); taken |= set(zip(t.chrom, t.pos)); t["cls"] = nm; S.append(t); print(nm, len(d), len(t), flush=True)
S = pd.concat(S, ignore_index=True)
assert not S.duplicated(["chrom", "pos"]).any(), "a site falls in two classes"
S["rank_in_class"] = S.groupby("cls").cumcount(); S["reduced"] = S.rank_in_class < NRED
cons = conservation(S.chrom.to_numpy(), S.pos.to_numpy()); S["phyloP100way"] = cons.phyloP100way.to_numpy().round(3)
S = S[["cls", "chrom", "pos", "ref", "strand", "gene", "softmasked", "phyloP100way", "rank_in_class", "reduced", "detail"]]
(HERE / "prespec").mkdir(exist_ok=True); S.to_csv(HERE / "prespec" / "sites.tsv", sep="\t", index=False)
# capability variants: existing fixed benchmark subsets restricted to the capability chromosomes
C = V[(V.set.isin(["clinvar", "mendel"])) & bare(V.chrom).isin(ECHR).to_numpy()].copy(); C["chrom"] = bare(C.chrom).to_numpy()
r2 = np.random.default_rng(SEED + 1); C["reduced"] = False
for st in ["clinvar", "mendel"]:
    ix = C.index[C.set == st].to_numpy(); C.loc[r2.permutation(ix)[:800], "reduced"] = True
C.to_csv(HERE / "prespec" / "capability_variants.tsv", sep="\t", index=False)
for f in ["sites.tsv", "capability_variants.tsv"]:
    print(f, hashlib.sha256(open(HERE / "prespec" / f, "rb").read()).hexdigest())
print(S.groupby("cls").agg(n=("pos", "size"), soft=("softmasked", "mean"), phyloP=("phyloP100way", "mean")).round(3).to_string())
print(C.groupby("set").agg(n=("y", "size"), pos=("y", "sum"), red=("reduced", "sum"), redpos=("y", lambda s: s[C.loc[s.index, "reduced"]].sum())).to_string())
