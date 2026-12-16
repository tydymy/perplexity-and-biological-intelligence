"""Part A: per-site predictive distribution of one checkpoint on the fixed site set (GPU).

Masked 6-mer models (Nucleotide Transformer v1/v2): the token holding the site is masked in a
1,002-bp window, at each of the six tokenisation phases; the 6-mer distribution is marginalised
to the site's nucleotide and averaged over phases in probability space (same definition as
src/vfi/score.py). Also kept: the 6-mer cross-entropy of the true token (bits/token).

Autoregressive single-nucleotide models (HyenaDNA): next-nucleotide distribution given the
--context nt to the left, averaged in log space (geometric mean) with the reverse-complement
strand's prediction given the --context nt to the right.

One model in memory; writes scoped/results/partA_scores/<tag>.parquet.
"""
import argparse, time, sys
import numpy as np, pandas as pd, torch
from lib import OUT, fasta, BASES, bare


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


ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True)
ap.add_argument("--family", choices=["nt", "hyena"], required=True)
ap.add_argument("--context", type=int, default=None, help="context length in bp (default: 1002 for nt, 1024 for hyena)")
ap.add_argument("--frames", type=int, choices=[1, 6], default=6, help="NT reading frames: 6 (all) or 1 (centered in 6-mer, f=0)")
ap.add_argument("--batch", type=int, default=128)
ap.add_argument("--limit", type=int, default=0)
ap.add_argument("--device", default="cuda")
ap.add_argument("--tag", default=None)
ap.add_argument("--sites", default=None, help="comma-separated TSV/parquet files with chrom,pos,ref; default = Part A sites")
ap.add_argument("--reduced", action="store_true", help="filter --sites rows to reduced==True when column exists")
ap.add_argument("--random-subset", type=int, default=0, help="when --sites is not given, restrict to first N random-set sites from partA_variants.parquet")
ap.add_argument("--outdir", default="partA_scores")
ap.add_argument("--bf16", action="store_true", help="2.5B checkpoints only: 3x faster, site probabilities differ from fp32 by <0.01")
ap.add_argument("--amp-bf16", action="store_true", help="wrap forward pass in torch.amp.autocast('cuda', bfloat16) keeping weights fp32")
ap.add_argument("--sdpa", action="store_true", help="use PyTorch scaled_dot_product_attention for fixed-length unpadded NT batches (exact, ~2x faster)")
a = ap.parse_args()
if a.context is None:
    a.context = 1002 if a.family == "nt" else 1024
tag = a.tag or a.model.split("/")[-1]
dev = a.device
if a.sites is not None:
    dfs = []
    for f in a.sites.split(","):
        f = f.strip()
        df = pd.read_parquet(f) if f.endswith(".parquet") else pd.read_csv(f, sep="\t", dtype={"chrom": str})
        df["chrom"] = bare(df["chrom"]).to_numpy()
        if a.reduced and "reduced" in df.columns:
            df = df[df["reduced"].astype(bool)]
        dfs.append(df[["chrom", "pos", "ref"]])
    sites = pd.concat(dfs, ignore_index=True).drop_duplicates(["chrom", "pos"]).reset_index(drop=True)
else:
    sites = pd.read_parquet(OUT / "partA_sites.parquet")
    sites["chrom"] = bare(sites["chrom"]).to_numpy()
    if a.random_subset > 0:
        V = pd.read_parquet(OUT / "partA_variants.parquet")
        want = V[V.set == "random"][["chrom", "pos"]].copy()
        want["chrom"] = bare(want["chrom"]).to_numpy()
        want = want.drop_duplicates(["chrom", "pos"]).iloc[:a.random_subset]
        sites = want.merge(sites, on=["chrom", "pos"], how="inner")[["chrom", "pos", "ref"]].reset_index(drop=True)
if a.limit:
    sites = sites.iloc[:a.limit]
fa = fasta()
COMP = str.maketrans("ACGT", "TGCA")
import transformers
_dt = torch.bfloat16 if a.bf16 else torch.float32   # bf16 changed site probabilities by up to 0.008; fp32 throughout
DT = {"dtype": _dt} if int(transformers.__version__.split(".")[0]) >= 5 else {"torch_dtype": _dt}
t0 = time.time()

if a.family == "nt":
    from transformers import AutoTokenizer, AutoModelForMaskedLM, EsmForMaskedLM
    import transformers.pytorch_utils as _pu
    if not hasattr(_pu, "find_pruneable_heads_and_indices"):
        # the NT-v2 hub code imports a helper removed in transformers 5; it is only used by
        # head pruning, which is never called here
        def _fp(*args, **kw):
            raise NotImplementedError
        _pu.find_pruneable_heads_and_indices = _fp
    tok = AutoTokenizer.from_pretrained(a.model, trust_remote_code=True)
    if "-v2-" in a.model:
        model = AutoModelForMaskedLM.from_pretrained(a.model, trust_remote_code=True, **DT)
    else:
        model = EsmForMaskedLM.from_pretrained(a.model, **DT)
    model = model.eval().to(dev)
    if a.sdpa:
        import types
        import torch.nn.functional as _F
        for _layer in model.esm.encoder.layer:
            _sa = _layer.attention.self
            def _sdpa_fwd(self, hidden_states, attention_mask=None, head_mask=None, encoder_hidden_states=None, encoder_attention_mask=None, past_key_value=None, output_attentions=False):
                q = self.transpose_for_scores(self.query(hidden_states))
                k = self.transpose_for_scores(self.key(hidden_states))
                v = self.transpose_for_scores(self.value(hidden_states))
                if getattr(self, "position_embedding_type", None) == "rotary":
                    q, k = self.rotary_embeddings(q, k)
                ctx_layer = _F.scaled_dot_product_attention(q, k, v, dropout_p=0.0, is_causal=False)
                ctx_layer = ctx_layer.permute(0, 2, 1, 3).contiguous()
                ctx_layer = ctx_layer.view(ctx_layer.size()[:-2] + (self.all_head_size,))
                return (ctx_layer,)
            _sa.forward = types.MethodType(_sdpa_fwd, _sa)
    nparams = sum(p.numel() for p in model.parameters())
    vocab = tok.get_vocab()
    V = max(vocab.values()) + 1
    oh = torch.zeros(V, 6, 4)
    for s, i in vocab.items():
        if len(s) == 6 and set(s) <= set(BASES):
            for o, ch in enumerate(s):
                oh[i, o, BASES.index(ch)] = 1.0
    oh = oh.to(dev)
    ctx = a.context - a.context % 6
    half = ctx // 2
    ntok = ctx // 6 + 1
    if a.frames == 1:
        assert (half % 6) in (2, 3), f"half={half} not centered in 6-mer"
    frames = range(6) if a.frames == 6 else [0]
    seqs, meta = [], []
    for si, (c, p) in enumerate(zip(sites.chrom, sites.pos)):
        for f in frames:
            start = (p - 1) - half + f
            s = fa.fetch(f"chr{c}", start, start + ctx).upper()
            i = (p - 1) - start
            seqs.append(s); meta.append((si, i // 6 + 1, i % 6))
    P = np.zeros((len(sites), 4)); NF = np.zeros(len(sites), int)
    PT = np.zeros(len(sites))            # frame-mean probability of the true 6-mer
    with torch.no_grad():
        for b0 in range(0, len(seqs), a.batch):
            sb, mb = seqs[b0:b0 + a.batch], meta[b0:b0 + a.batch]
            enc = [tok(s)["input_ids"] for s in sb]
            keep = [j for j, e in enumerate(enc) if len(e) == ntok]
            if not keep:
                continue
            ids = torch.tensor([enc[j] for j in keep], device=dev)
            tp = torch.tensor([mb[j][1] for j in keep], device=dev)
            off = torch.tensor([mb[j][2] for j in keep], device=dev)
            ar = torch.arange(len(keep), device=dev)
            true = ids[ar, tp].clone()
            ids[ar, tp] = tok.mask_token_id
            with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=a.amp_bf16):
                lg = model(input_ids=ids, attention_mask=torch.ones_like(ids)).logits[ar, tp]
            lg = lg.float()
            pr = torch.softmax(lg, -1)
            Vm = pr.shape[-1]
            pb = torch.einsum("nv,nvb->nb", pr, oh[:Vm][:, off, :].permute(1, 0, 2))
            pb = (pb / pb.sum(-1, keepdim=True).clamp_min(1e-12)).cpu().numpy()
            pt = pr[ar, true.clamp_max(Vm - 1)].cpu().numpy()
            clean = (oh[true.clamp_max(V - 1)].sum((1, 2)) == 6).cpu().numpy()
            for k, j in enumerate(keep):
                if not clean[k]:
                    continue
                si = mb[j][0]
                P[si] += pb[k]; PT[si] += pt[k]; NF[si] += 1
            if (b0 // a.batch) % 50 == 0:
                print(f"{tag} {b0}/{len(seqs)} {time.time()-t0:.0f}s", flush=True)
    ok = NF > 0
    P[ok] /= NF[ok, None]; PT[ok] /= NF[ok]
    out = sites.copy()
    for i, b in enumerate(BASES):
        out[f"p_{b}"] = np.where(ok, P[:, i], np.nan)
    out["p_true_token"] = np.where(ok, PT, np.nan)
    out["n_frames"] = NF
    out["ctx"] = ctx
else:
    from transformers import AutoModelForCausalLM, AutoTokenizer
    tok = AutoTokenizer.from_pretrained(a.model, trust_remote_code=True)
    model = AutoModelForCausalLM.from_pretrained(a.model, trust_remote_code=True, **DT).eval().to(dev)
    nparams = sum(p.numel() for p in model.parameters())
    vocab = tok.get_vocab()
    bid = [vocab[b] for b in BASES]
    CTX = a.context
    fw, rv = [], []
    for c, p in zip(sites.chrom, sites.pos):
        left = fa.fetch(f"chr{c}", p - 1 - CTX, p - 1).upper()
        right = fa.fetch(f"chr{c}", p, p + CTX).upper()
        fw.append(left); rv.append(right.translate(COMP)[::-1])
    def run(seqs):
        res = np.full((len(seqs), 4), np.nan)
        with torch.no_grad():
            for b0 in range(0, len(seqs), a.batch):
                sb = seqs[b0:b0 + a.batch]
                good = [j for j, s in enumerate(sb) if len(s) == CTX and set(s) <= set(BASES)]
                if not good:
                    continue
                ids = torch.tensor([[vocab[ch] for ch in sb[j]] for j in good], device=dev)
                with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=a.amp_bf16):
                    lg = model(input_ids=ids).logits[:, -1, :]
                lg = lg.float()
                pr = torch.softmax(lg[:, bid], -1).cpu().numpy()   # renormalised over A,C,G,T
                res[[b0 + j for j in good]] = pr
        return res
    pf = run(fw)
    pr_ = run(rv)[:, ::-1]        # complement: A<->T, C<->G is index reversal in ACGT order
    P = _geom_strand(pf, pr_)
    out = sites.copy()
    for i, b in enumerate(BASES):
        out[f"p_{b}"] = P[:, i]
        out[f"pfwd_{b}"] = pf[:, i]
        out[f"prc_{b}"] = pr_[:, i]
    out["p_true_token"] = np.nan
    out["n_frames"] = 2
    out["ctx"] = CTX
out["model"] = a.model; out["n_params"] = nparams
(OUT / a.outdir).mkdir(parents=True, exist_ok=True)
out.to_parquet(OUT / a.outdir / f"{tag}.parquet", index=False)
ri = out.ref.map({b: i for i, b in enumerate(BASES)}).to_numpy()
pm = out[[f"p_{b}" for b in BASES]].to_numpy()
print(f"DONE {tag} params={nparams} sites={len(out)} mean s_ref={np.nanmean(-np.log2(pm[np.arange(len(out)), ri])):.4f} bits/nt  {time.time()-t0:.0f}s", flush=True)
