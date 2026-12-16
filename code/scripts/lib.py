"""Shared helpers for the Beyond Perplexity functional sequence predictability analysis.

Everything here is CPU-only and reads cached data directories read-only.
Configure paths via CLI arguments or environment variables:
    BEYOND_PERPLEXITY_DATA_DIR       (default: repository root)
    BEYOND_PERPLEXITY_MAIN_DIR       (default: <repo>/data)
    BEYOND_PERPLEXITY_PROTEINGYM_DIR (default: <repo>/data/proteingym)
    TABIX_BIN                        (default: tabix on PATH)
    VFI_EXTRA_SITE                   (optional extra site-packages path)

Quantities (bits; GPN-MSA distribution p over A,C,G,T reconstructed from the released LLRs):
    s_ref = -log2 p(ref)            position-only
    H     = -sum p log2 p           position-only
    llr   = log2 p(alt)/p(ref)      allele-aware
    s_alt = -log2 p(alt) = s_ref - llr

Learned information relative to a background p0 (the PI's I(x) = log2 p_theta(x)/p0(x)):
    I_ref(p0) = log2 p(ref)/p0(ref)   = log2(1/p0(ref)) - s_ref
    I_alt(p0) = log2 p(alt)/p0(alt)   = log2(1/p0(alt)) - s_alt
    dI(p0)    = I_alt - I_ref         = llr - log2 p0(alt)/p0(ref)
    KL(p0)    = sum_b p(b) log2 p(b)/p0(b)      (expected information at the site)
With the uniform background (2 bits) these are exact affine maps of s_ref, s_alt, llr, H:
    I_ref = 2 - s_ref, I_alt = 2 - s_alt, dI = llr, KL = 2 - H
so they carry the same ranking; only the genome-composition and local-composition backgrounds
can change a rank-based metric, and only through a term that depends on the identity of the
reference/alternate base (genome) or on the flanking sequence (local).

Orientation: every score handed to a metric is oriented so that HIGHER = more damaging.
AUROC is signed (never max(a, 1-a)).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(os.environ.get("BEYOND_PERPLEXITY_MAIN_DIR", str(PROJECT_ROOT / "data"))).resolve()
DATA = MAIN / "data"
RES = MAIN / "results"
HERE = Path(os.environ.get("BEYOND_PERPLEXITY_DATA_DIR", str(PROJECT_ROOT))).resolve()
OUT = HERE / "results"
FIG = HERE / "figures"
NEW = Path(os.environ.get("BEYOND_PERPLEXITY_NEW_DIR", str(HERE.parent / "data_new"))).resolve()
PROTEINGYM_DATA = Path(
    os.environ.get("BEYOND_PERPLEXITY_PROTEINGYM_DIR", str(PROJECT_ROOT / "data" / "proteingym"))
).resolve()
TABIX = os.environ.get("TABIX_BIN") or shutil.which("tabix") or "tabix"
GPN = DATA / "gpnmsa" / "scores.tsv.bgz"
BASES = "ACGT"
PYBW = os.environ.get("VFI_EXTRA_SITE", "")

_BUNDLE_SRC = PROJECT_ROOT / "code" / "src"
if _BUNDLE_SRC.exists() and str(_BUNDLE_SRC) not in sys.path:
    sys.path.insert(0, str(_BUNDLE_SRC))
elif (MAIN / "src").exists() and str(MAIN / "src") not in sys.path:
    sys.path.insert(0, str(MAIN / "src"))


def bare(c) -> pd.Series:
    return pd.Series(c).astype(str).str.removeprefix("chr")


# ----------------------------------------------------------------------------- tabix
def _merge_intervals(pos: np.ndarray, gap: int = 50):
    pos = np.unique(pos)
    starts, ends = [pos[0]], []
    for a, b in zip(pos[:-1], pos[1:]):
        if b - a > gap:
            ends.append(a)
            starts.append(b)
    ends.append(pos[-1])
    return list(zip(starts, ends))


def tabix_fetch(path: str, chrom_pos: pd.DataFrame, chrom_prefix: str = "", gap: int = 50,
                tabix_args: tuple = ()) -> list[str]:
    """Lines of a tabix-indexed file overlapping the positions in chrom_pos[chrom,pos]."""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        for c, g in chrom_pos.groupby("chrom"):
            for a, b in _merge_intervals(g.pos.to_numpy(np.int64), gap):
                fh.write(f"{chrom_prefix}{c}\t{a - 1}\t{b}\n")
        name = fh.name
    out = subprocess.run([TABIX, *tabix_args, str(path), "-R", name], capture_output=True,
                         text=True, check=True).stdout
    os.unlink(name)
    return out.splitlines()


def gpn_site(sites: pd.DataFrame) -> pd.DataFrame:
    """Per-site GPN-MSA distribution for sites[chrom(bare), pos]."""
    s = sites[["chrom", "pos"]].drop_duplicates()
    want = set(zip(s.chrom, s.pos))
    acc: dict[tuple[str, int], dict] = {}
    for line in tabix_fetch(GPN, s):
        f = line.split("\t")
        k = (f[0], int(f[1]))
        if k not in want:
            continue
        d = acc.setdefault(k, {"ref": f[2]})
        d[f[3]] = float(f[4])
    rows = []
    for (c, p), d in acc.items():
        ref = d["ref"]
        llr = np.array([0.0 if b == ref else d.get(b, np.nan) for b in BASES])
        if not np.isfinite(llr).all():
            continue
        pb = np.exp(llr - llr.max())
        pb /= pb.sum()
        rows.append((c, p, ref, *pb))
    return pd.DataFrame(rows, columns=["chrom", "pos", "gref"] + [f"p_{b}" for b in BASES])


# ----------------------------------------------------------------------------- genome
_fa = None


def fasta():
    global _fa
    if _fa is None:
        from vfi.genome import Fasta
        _fa = Fasta(DATA / "genome" / "hg38.fa")
    return _fa


def genome_composition() -> np.ndarray:
    """Genome-wide base composition of hg38 (primary chromosomes, both cases, N excluded)."""
    cache = OUT / "genome_base_composition.csv"
    if cache.exists():
        return pd.read_csv(cache).set_index("base").loc[list(BASES), "freq"].to_numpy()
    fai = pd.read_csv(str(DATA / "genome" / "hg38.fa.fai"), sep="\t", header=None,
                      names=["name", "len", "off", "lb", "lw"])
    keep = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    cnt = np.zeros(4, np.int64)
    with open(DATA / "genome" / "hg38.fa", "rb") as fh:
        for _, r in fai[fai.name.isin(keep)].iterrows():
            fh.seek(int(r.off))
            nbytes = int(r.len // r.lb * r.lw + r.len % r.lb)
            buf = fh.read(nbytes).upper()
            for i, b in enumerate(BASES):
                cnt[i] += buf.count(b.encode())
    freq = cnt / cnt.sum()
    pd.DataFrame({"base": list(BASES), "count": cnt, "freq": freq}).to_csv(cache, index=False)
    return freq


def local_composition(chrom_bare: np.ndarray, pos: np.ndarray, radius: int = 100) -> np.ndarray:
    """[n,4] base composition in +/-radius bp around each site, site excluded, +1 pseudocount."""
    fa = fasta()
    out = np.zeros((len(pos), 4))
    for i, (c, p) in enumerate(zip(chrom_bare, pos)):
        p = int(p)
        s = fa.fetch(f"chr{c}", max(p - 1 - radius, 0), p + radius).upper()
        k = min(radius, p - 1)
        s = s[:k] + s[k + 1:]
        cnt = np.array([s.count(b) for b in BASES], float) + 1.0
        out[i] = cnt / cnt.sum()
    return out


def conservation(chrom_bare: np.ndarray, pos: np.ndarray) -> pd.DataFrame:
    if PYBW and PYBW not in sys.path:
        sys.path.append(PYBW)
    import pyBigWig
    res = {}
    for name in ["phyloP100way", "phastCons100way"]:
        bw = pyBigWig.open(str(DATA / "conservation" / f"hg38.{name}.bw"))
        v = np.full(len(pos), np.nan)
        for i, (c, p) in enumerate(zip(chrom_bare, pos)):
            try:
                x = bw.values(f"chr{c}", int(p) - 1, int(p))[0]
                v[i] = x
            except Exception:
                pass
        res[name] = v
    return pd.DataFrame(res)


# ----------------------------------------------------------------------------- annotate
def annotate(d: pd.DataFrame, radius: int = 100, cons: bool = True) -> pd.DataFrame:
    """Add GPN-MSA quantities, the three backgrounds, and conservation to d[chrom,pos,ref,alt]."""
    d = d.reset_index(drop=True).copy()
    d["_c"] = bare(d.chrom).to_numpy()
    site = gpn_site(pd.DataFrame({"chrom": d["_c"], "pos": d.pos.astype(int)}))
    d = d.merge(site.rename(columns={"chrom": "_c"}), on=["_c", "pos"], how="left")
    P = d[[f"p_{b}" for b in BASES]].to_numpy(float)
    ok = np.isfinite(P).all(1) & d.ref.isin(list(BASES)).to_numpy() & d.alt.isin(list(BASES)).to_numpy()
    ok &= (d.gref == d.ref).fillna(False).to_numpy()      # strand/reference sanity
    ri = d.ref.map({b: i for i, b in enumerate(BASES)}).fillna(0).astype(int).to_numpy()
    ai = d.alt.map({b: i for i, b in enumerate(BASES)}).fillna(0).astype(int).to_numpy()
    n = len(d)
    Pc = np.clip(np.where(np.isfinite(P), P, 0.25), 1e-12, None)
    lp = np.log2(Pc)
    pr, pa = lp[np.arange(n), ri], lp[np.arange(n), ai]
    d["s_ref"], d["s_alt"] = -pr, -pa
    d["llr"] = pa - pr
    d["H"] = -(Pc * lp).sum(1)
    g = genome_composition()
    loc = local_composition(d["_c"].to_numpy(), d.pos.to_numpy(), radius)
    for tag, p0 in [("uni", np.full((n, 4), 0.25)), ("gen", np.tile(g, (n, 1))), ("loc", loc)]:
        l0 = np.log2(p0)
        d[f"Iref_{tag}"] = pr - l0[np.arange(n), ri]
        d[f"Ialt_{tag}"] = pa - l0[np.arange(n), ai]
        d[f"dI_{tag}"] = d[f"Ialt_{tag}"] - d[f"Iref_{tag}"]
        d[f"KL_{tag}"] = (Pc * (lp - l0)).sum(1)
    cols = ["s_ref", "s_alt", "llr", "H"] + [f"{q}_{t}" for t in ("uni", "gen", "loc")
                                             for q in ("Iref", "Ialt", "dI", "KL")]
    d.loc[~ok, cols] = np.nan
    if cons:
        cv = conservation(d["_c"].to_numpy(), d.pos.to_numpy())
        d["phyloP100"], d["phastCons100"] = cv.phyloP100way.to_numpy(), cv.phastCons100way.to_numpy()
    return d.drop(columns=["_c"])


# direction so that higher = more damaging
DIRECTION = {"s_ref": -1, "H": -1, "llr": -1, "s_alt": +1,
             **{f"Iref_{t}": +1 for t in ("uni", "gen", "loc")},
             **{f"KL_{t}": +1 for t in ("uni", "gen", "loc")},
             **{f"Ialt_{t}": -1 for t in ("uni", "gen", "loc")},
             **{f"dI_{t}": -1 for t in ("uni", "gen", "loc")},
             "phyloP100": +1, "phastCons100": +1}
POSITION_ONLY = {"s_ref", "H", "Iref_uni", "Iref_gen", "Iref_loc", "KL_uni", "KL_gen", "KL_loc",
                 "phyloP100", "phastCons100"}


# ----------------------------------------------------------------------------- metrics
def auroc(y, x) -> float:
    y = np.asarray(y).astype(bool)
    x = np.asarray(x, float)
    n1, n0 = int(y.sum()), int((~y).sum())
    if n1 == 0 or n0 == 0:
        return np.nan
    from scipy import stats
    r = stats.rankdata(x)
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def auprc(y, x) -> float:
    """Average precision with ties handled by grouping equal scores (sklearn definition)."""
    from sklearn.metrics import average_precision_score
    y = np.asarray(y).astype(int)
    if y.sum() == 0:
        return np.nan
    return float(average_precision_score(y, np.asarray(x, float)))


def spearman(y, x) -> float:
    if len(y) < 3:
        return np.nan
    from scipy import stats
    return float(stats.spearmanr(y, x).statistic)


METRICS = {"AUROC": auroc, "AUPRC": auprc, "Spearman": spearman}


def block_members(blocks: np.ndarray):
    uniq, inv = np.unique(np.asarray(blocks).astype(str), return_inverse=True)
    return [np.flatnonzero(inv == i) for i in range(len(uniq))]


def paired_table(y, scores: dict[str, np.ndarray], blocks, metric: str = "AUROC",
                 reference: list[str] | None = None, n_boot: int = 1000, seed: int = 20261124,
                 common: bool = False, groups=None, min_group_pos: int = 5) -> pd.DataFrame:
    """Level of every score and paired difference (our score minus comparator).

    Each pair is evaluated on the variants where BOTH scores are finite, with one shared set of
    block-bootstrap draws (blocks resampled with replacement). `reference` lists our scores;
    every other key is a comparator. If `groups` is given the metric is computed within each
    group (gene, element) and averaged over groups, so between-group differences in scale or
    base rate cannot contribute. Scores must already be oriented higher = more damaging.
    """
    f0 = METRICS[metric]
    y = np.asarray(y, float)
    yb = y if metric == "Spearman" else (y > 0.5)
    gc = None if groups is None else pd.factorize(np.asarray(groups).astype(str))[0]

    def f(idx, x):
        if gc is None:
            return f0(yb[idx], x[idx])
        vals = []
        g = gc[idx]
        for k in np.unique(g):
            j = idx[g == k]
            if metric != "Spearman" and (yb[j].sum() < min_group_pos or (~yb[j]).sum() < min_group_pos):
                continue
            if len(j) < 10:
                continue
            vals.append(f0(yb[j], x[j]))
        return float(np.nanmean(vals)) if vals else np.nan

    members = block_members(blocks)
    rng = np.random.default_rng(seed)
    draws = [np.concatenate([members[p] for p in rng.integers(0, len(members), len(members))])
             for _ in range(n_boot)]
    X = {k: np.asarray(v, float) for k, v in scores.items()}
    fin = {k: np.isfinite(v) & np.isfinite(y) for k, v in X.items()}
    if common:
        allok = np.logical_and.reduce(list(fin.values()))
        fin = {k: allok for k in X}
    allidx = np.arange(len(y))
    npos = (lambda ok: int(yb[ok].sum())) if metric != "Spearman" else (lambda ok: np.nan)
    rows = []
    for k in X:
        ok = fin[k]
        bs = np.array([f(i[ok[i]], X[k]) for i in draws])
        bs = bs[np.isfinite(bs)]
        rows.append(dict(kind="level", a=k, b="", metric=metric, n=int(ok.sum()), n_pos=npos(ok),
                         value_a=f(allidx[ok], X[k]), value_b=np.nan, delta=np.nan,
                         lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
    for a in reference or []:
        for b in X:
            if b == a or b in (reference or []):
                continue
            ok = fin[a] & fin[b]
            if ok.sum() < 20:
                continue
            ds = np.array([f(i[ok[i]], X[a]) - f(i[ok[i]], X[b]) for i in draws])
            ds = ds[np.isfinite(ds)]
            va, vb = f(allidx[ok], X[a]), f(allidx[ok], X[b])
            rows.append(dict(kind="paired", a=a, b=b, metric=metric, n=int(ok.sum()), n_pos=npos(ok),
                             value_a=va, value_b=vb, delta=va - vb,
                             lo=np.percentile(ds, 2.5), hi=np.percentile(ds, 97.5)))
    return pd.DataFrame(rows)


def sha256(path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()
