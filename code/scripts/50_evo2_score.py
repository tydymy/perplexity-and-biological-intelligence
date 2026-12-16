"""Evo2 (autoregressive, single nucleotide) on the Part A fixed sites, same definition as HyenaDNA:
next-nucleotide distribution given the preceding --ctx nt, forward strand and reverse-complement
strand, averaged in log space (geometric mean), renormalised over A,C,G,T. L = true bits/nt.

Environment notes (data_new/evo2_env, evo2 0.6.0 / vtx 1.1.0, nothing installed by this script):
  * the compiled FlashAttention extension (flash_attn_2_cuda) is absent; vortex imports it
    unconditionally, so a stub module is registered and the model is built with
    use_flash_attn=False (vortex's own PyTorch attention path);
  * Transformer Engine is absent, so use_fp8_input_projections=False, which the evo2 package itself
    permits ONLY for 7B checkpoints (it refuses 1B and 40B without FP8; that guard is respected).
Validity is checked downstream against the benchmark's released Evo2_7B columns."""
import argparse, sys, time, types
sys.modules.setdefault("flash_attn_2_cuda", types.ModuleType("flash_attn_2_cuda"))
import numpy as np, pandas as pd, torch, yaml, pkgutil
from huggingface_hub import hf_hub_download
from lib import OUT, fasta, BASES

ap = argparse.ArgumentParser()
ap.add_argument("--model", default="evo2_7b"); ap.add_argument("--ctx", type=int, default=1024)
ap.add_argument("--batch", type=int, default=32); ap.add_argument("--limit", type=int, default=0)
ap.add_argument("--sets", default="random,clinvar,mendel,brca1"); ap.add_argument("--tag", default=None)
ap.add_argument("--sites", default=None, help="TSV with chrom,pos,ref; overrides --sets"); ap.add_argument("--outdir", default=None); ap.add_argument("--reduced", action="store_true")
ap.add_argument("--fp8", action="store_true", help="use Transformer Engine FP8 input projections (native config); requires the TE venv")
ap.add_argument("--allow-no-fp8", action="store_true", help="DIAGNOSTIC ONLY: build a non-7B checkpoint without FP8 input projections; the evo2 package refuses this, so the output is only usable if it reproduces released scores")
a = ap.parse_args()
if "7b" not in a.model and not a.allow_no_fp8 and not a.fp8:
    sys.exit("only 7B checkpoints can run without Transformer Engine FP8 (evo2 package guard); not overriding it")
from evo2.utils import HF_MODEL_NAME_MAP, CONFIG_MAP
from vortex.model.model import StripedHyena
from vortex.model.utils import dotdict, load_checkpoint
cfg = dotdict(yaml.safe_load(pkgutil.get_data("evo2", CONFIG_MAP[a.model])))
cfg.use_flash_attn = False
if a.fp8:
    from vortex.model.layers import HAS_TE
    assert HAS_TE, "Transformer Engine not importable"
else:
    cfg.use_fp8_input_projections = False
wp = hf_hub_download(repo_id=HF_MODEL_NAME_MAP[a.model], filename=f"{a.model}.pt")
model = StripedHyena(cfg); load_checkpoint(model, wp); model.eval()
nparams = sum(p.numel() for p in model.parameters()); dev = next(model.parameters()).device
print("loaded", a.model, "params", nparams, "device", dev, flush=True)
V = pd.read_parquet(OUT / "partA_variants.parquet"); keep = set(a.sets.split(","))
S = pd.read_parquet(OUT / "partA_sites.parquet")
want = V[V.set.isin(keep)][["chrom", "pos"]].astype({"chrom": str}).drop_duplicates()
S["chrom"] = S.chrom.astype(str); sites = S.merge(want, on=["chrom", "pos"]).reset_index(drop=True)
if a.sites:
    sites = pd.concat([pd.read_csv(f, sep="\t", dtype={"chrom": str}) for f in a.sites.split(",")])
    if a.reduced: sites = sites[sites.reduced]
    sites = sites[["chrom", "pos", "ref"]].drop_duplicates(["chrom", "pos"]).reset_index(drop=True)
if a.limit: sites = sites.iloc[:a.limit].copy()
fa = fasta(); COMP = str.maketrans("ACGT", "TGCA"); CTX = a.ctx; bid = [ord(b) for b in BASES]
fw, rv = [], []
for c, p in zip(sites.chrom, sites.pos):
    left = fa.fetch(f"chr{c}", p - 1 - CTX, p - 1).upper(); right = fa.fetch(f"chr{c}", p, p + CTX).upper()
    fw.append(left); rv.append(right.translate(COMP)[::-1])
t0 = time.time()
def run(seqs, name):
    res = np.full((len(seqs), 4), np.nan)
    with torch.no_grad():
        for b0 in range(0, len(seqs), a.batch):
            sb = seqs[b0:b0 + a.batch]; good = [j for j, s in enumerate(sb) if len(s) == CTX and set(s) <= set(BASES)]
            if not good: continue
            ids = torch.tensor([[ord(ch) for ch in sb[j]] for j in good], dtype=torch.long, device=dev)
            lg = model(ids)[0][:, -1, :].float()
            res[[b0 + j for j in good]] = torch.softmax(lg[:, bid], -1).cpu().numpy()
            if (b0 // a.batch) % 20 == 0: print(name, b0, len(seqs), f"{time.time()-t0:.0f}s", flush=True)
    return res
def _geom_strand(pf: np.ndarray, pr: np.ndarray) -> np.ndarray:
    """Log-space (geometric mean) strand combination, with single-strand fallback on NaN."""
    P = np.full_like(pf, np.nan, dtype=float)
    ok_f = np.isfinite(pf).all(axis=1)
    ok_r = np.isfinite(pr).all(axis=1)
    both = ok_f & ok_r
    if both.any():
        lp = 0.5 * (np.log(np.clip(pf[both], 1e-12, None)) + np.log(np.clip(pr[both], 1e-12, None)))
        lp -= lp.max(axis=1, keepdims=True)
        w = np.exp(lp)
        P[both] = w / w.sum(axis=1, keepdims=True)
    only_f = ok_f & ~ok_r
    if only_f.any():
        P[only_f] = pf[only_f]
    only_r = ~ok_f & ok_r
    if only_r.any():
        P[only_r] = pr[only_r]
    return P


pf = run(fw, "fwd"); pr_ = run(rv, "rc")[:, ::-1]
P = _geom_strand(pf, pr_); out = sites.copy()
for i, b in enumerate(BASES):
    out[f"p_{b}"] = P[:, i]; out[f"pfwd_{b}"] = pf[:, i]; out[f"prc_{b}"] = pr_[:, i]
out["p_true_token"] = np.nan; out["n_frames"] = 2; out["model"] = a.model; out["n_params"] = nparams; out["ctx"] = CTX; out["fp8"] = bool(a.fp8)
tag = a.tag or a.model.replace("_", "-")
D = OUT / ("evo2_smoke" if a.limit else ("evo2_parts" if ("part" in (a.tag or "") or a.allow_no_fp8) else "partA_scores")); D = OUT / a.outdir if a.outdir else D; D.mkdir(exist_ok=True)
out.to_parquet(D / f"{tag}.parquet", index=False)
ri = out.ref.map({b: i for i, b in enumerate(BASES)}).to_numpy(); pm = out[[f"p_{b}" for b in BASES]].to_numpy()
print(f"DONE {tag} params={nparams} sites={len(out)} ctx={CTX} mean s_ref={np.nanmean(-np.log2(pm[np.arange(len(out)), ri])):.4f} bits/nt top1={np.nanmean(pm.argmax(1) == ri):.3f} {time.time()-t0:.0f}s", flush=True)
