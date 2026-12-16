"""Protein ladder: masked-marginal distribution of an ESM-2 checkpoint at EVERY position of
every ProteinGym v1.3 substitution-assay wild-type sequence (one position masked at a time).

Gives, per position: p over the 20 amino acids (renormalised over the 20), hence
  s_ref (wild-type surprisal), H (entropy)  -- position-only
  llr / s_alt for any substitution          -- allele-aware (masked-marginal score)
and the model's log2 pseudo-perplexity L = mean s_ref over all positions of the fixed set.
Sequences longer than 1,022 are scored in a 1,022-residue window centred on the position.
Output: scoped/results/protein_scores/<tag>.npz  (one [len,20] array per unique sequence).
"""
import argparse, time
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from lib import OUT, PROTEINGYM_DATA

AA = "ACDEFGHIKLMNPQRSTVWY"
ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True)
ap.add_argument("--limit", type=int, default=0)
ap.add_argument("--tokens", type=int, default=60000, help="tokens per batch")
ap.add_argument("--bf16", action="store_true")
ap.add_argument("--subsample", type=int, default=0, help="score only this many fixed random positions per sequence (seeded by sequence index)")
a = ap.parse_args()
tag = a.model.split("/")[-1]
ref = pd.read_csv(PROTEINGYM_DATA / "raw" / "DMS_substitutions.csv")
seqs = sorted(set(ref.target_seq), key=len)
if a.limit:
    seqs = seqs[:a.limit]
tok = AutoTokenizer.from_pretrained(a.model)
model = EsmForMaskedLM.from_pretrained(a.model).eval().to("cuda")
if a.bf16:
    model = model.to(torch.bfloat16)
nparams = sum(p.numel() for p in model.parameters())
aid = torch.tensor([tok.convert_tokens_to_ids(x) for x in AA], device="cuda")
W = 1022
t0 = time.time(); res = {}
with torch.no_grad():
    for si, s in enumerate(seqs):
        n = len(s); out = np.full((n, 20), np.nan, np.float32)
        allpos = np.arange(n) if not a.subsample or n <= a.subsample else np.sort(np.random.default_rng(20261124 + n * 7919 + sum(map(ord, s[:50]))).choice(n, a.subsample, replace=False))
        if n <= W:
            base = tok(s, return_tensors="pt")["input_ids"].to("cuda")[0]
            bs = max(1, a.tokens // (n + 2))
            for b0 in range(0, len(allpos), bs):
                idx = torch.tensor(allpos[b0:b0 + bs], device="cuda")
                ids = base.repeat(len(idx), 1)
                ids[torch.arange(len(idx)), idx + 1] = tok.mask_token_id
                lg = model(input_ids=ids).logits[torch.arange(len(idx)), idx + 1].float()
                out[allpos[b0:b0 + len(idx)]] = torch.softmax(lg[:, aid], -1).cpu().numpy()
        else:
            bs = max(1, a.tokens // (W + 2))
            for b0 in range(0, len(allpos), bs):
                pos = [int(x) for x in allpos[b0:b0 + bs]]
                st = [min(max(p - W // 2, 0), n - W) for p in pos]
                enc = tok([s[x:x + W] for x in st], return_tensors="pt")["input_ids"].to("cuda")
                rel = torch.tensor([p - x + 1 for p, x in zip(pos, st)], device="cuda")
                ar = torch.arange(len(pos), device="cuda")
                enc[ar, rel] = tok.mask_token_id
                lg = model(input_ids=enc).logits[ar, rel].float()
                out[pos] = torch.softmax(lg[:, aid], -1).cpu().numpy()
        res[s] = out
        if si % 20 == 0:
            print(f"{tag} {si}/{len(seqs)} len={n} {time.time()-t0:.0f}s", flush=True)
(OUT / "protein_scores").mkdir(exist_ok=True)
np.savez_compressed(OUT / "protein_scores" / (f"{tag}.npz" if not a.subsample else f"sub{a.subsample}_{tag}.npz"), seqs=np.array(list(res), dtype=object),
                    probs=np.array(list(res.values()), dtype=object), n_params=nparams, allow_pickle=True)
sr = np.concatenate([-np.log2(np.clip(p[np.arange(len(s)), [AA.index(c) if c in AA else 0 for c in s]], 1e-12, None))
                     for s, p in res.items()])
sr = sr[np.isfinite(sr)]
print(f"DONE {tag} params={nparams} seqs={len(res)} residues={len(sr)} L={sr.mean():.4f} bits/res {time.time()-t0:.0f}s", flush=True)
