"""Diagnostic for the NT 6-mer scoring protocol on the fixed ClinVar subsample (6,000 variants).
For each variant and reading frame the 6-mer holding the site is masked; two scores are kept:
  llr_marg  : log2 of base marginals (alt/ref), frames averaged in probability space  [Part A protocol]
  llr_token : log2 p(alt 6-mer token)/p(ref 6-mer token), the other five bases held at reference,
              mean over frames                                                         [token-level LLR]
Options: --context (bp), --frames (6 = all, 1 = site centred in its token window only)."""
import argparse, time
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from lib import HERE, OUT, fasta, BASES, bare
ap = argparse.ArgumentParser(); ap.add_argument("--model", default="InstaDeepAI/nucleotide-transformer-2.5b-multi-species")
ap.add_argument("--context", type=int, default=1002); ap.add_argument("--frames", type=int, choices=[1, 6], default=6)
ap.add_argument("--set", default="clinvar"); ap.add_argument("--batch", type=int, default=64); ap.add_argument("--limit", type=int, default=0)
ap.add_argument("--amp-bf16", action="store_true", help="wrap forward pass in torch.amp.autocast('cuda', bfloat16)")
ap.add_argument("--heldout-only", action="store_true", help="filter to held-out capability variants (even autosomes + X)")
ap.add_argument("--out-tag", default="", help="optional filename suffix tag (e.g. f0 or f0_ho)")
a = ap.parse_args()
V = pd.read_parquet(OUT / "partA_variants.parquet"); V = V[V.set == a.set].reset_index(drop=True)
V["chrom"] = bare(V.chrom).to_numpy()
if a.heldout_only:
    cap = pd.read_csv(HERE / "prespec" / "capability_variants.tsv", sep="\t", dtype={"chrom": str})
    cap["chrom"] = bare(cap.chrom).to_numpy()
    V = V.merge(cap[["chrom", "pos", "ref", "alt"]].drop_duplicates(), on=["chrom", "pos", "ref", "alt"], how="inner").reset_index(drop=True)
if a.limit: V = V.iloc[:a.limit].copy()
fa = fasta()
tok = AutoTokenizer.from_pretrained(a.model); vocab = tok.get_vocab()
if "-v2-" in a.model:      # NT-v2 hub code; fp32 as in Part A
    from transformers import AutoModelForMaskedLM
    import transformers.pytorch_utils as _pu
    if not hasattr(_pu, "find_pruneable_heads_and_indices"):
        _pu.find_pruneable_heads_and_indices = lambda *x, **k: (_ for _ in ()).throw(NotImplementedError())
    tok = AutoTokenizer.from_pretrained(a.model, trust_remote_code=True); vocab = tok.get_vocab()
    model = AutoModelForMaskedLM.from_pretrained(a.model, trust_remote_code=True, torch_dtype=torch.float32).eval().to("cuda")
else:
    model = EsmForMaskedLM.from_pretrained(a.model, torch_dtype=torch.bfloat16).eval().to("cuda")
ctx = a.context - a.context % 6; half = ctx // 2; ntok = ctx // 6 + 1
if a.frames == 1:
    assert (half % 6) in (2, 3), f"half={half} not centered in 6-mer"
Vn = max(vocab.values()) + 1; oh = torch.zeros(Vn, 6, 4)
for s, i in vocab.items():
    if len(s) == 6 and set(s) <= set(BASES):
        for o, ch in enumerate(s): oh[i, o, BASES.index(ch)] = 1.0
oh = oh.to("cuda")
items = []
for vi, (c, p, r, al) in enumerate(zip(V.chrom, V.pos, V.ref, V.alt)):
    for f in (range(6) if a.frames == 6 else [0]):
        start = (p - 1) - half + f; s = fa.fetch(f"chr{c}", start, start + ctx).upper(); i = (p - 1) - start
        k = (i // 6) * 6; ref6 = s[k:k + 6]
        if len(s) != ctx or s[i] != r or set(ref6) - set(BASES): continue
        alt6 = ref6[:i % 6] + al + ref6[i % 6 + 1:]
        if alt6 not in vocab or ref6 not in vocab: continue
        items.append((vi, s, i // 6 + 1, i % 6, vocab[ref6], vocab[alt6], BASES.index(r), BASES.index(al)))
print(len(V), "variants", len(items), "windows; tokens/window", ntok, flush=True)
Pm = np.zeros((len(V), 2)); T = np.zeros(len(V)); N = np.zeros(len(V), int); t0 = time.time()
with torch.no_grad():
    for b0 in range(0, len(items), a.batch):
        B = items[b0:b0 + a.batch]; enc = [tok(x[1])["input_ids"] for x in B]
        keep = [j for j, e in enumerate(enc) if len(e) == ntok]
        if not keep: continue
        ids = torch.tensor([enc[j] for j in keep], device="cuda"); ar = torch.arange(len(keep), device="cuda")
        tp = torch.tensor([B[j][2] for j in keep], device="cuda"); off = torch.tensor([B[j][3] for j in keep], device="cuda")
        ids[ar, tp] = tok.mask_token_id
        with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=a.amp_bf16):
            lg = model(input_ids=ids, attention_mask=torch.ones_like(ids)).logits[ar, tp]
        lg = lg.float(); lp = torch.log_softmax(lg, -1); pr = lp.exp()
        pb = torch.einsum("nv,nvb->nb", pr, oh[:pr.shape[-1]][:, off, :].permute(1, 0, 2)); pb = (pb / pb.sum(-1, keepdim=True)).cpu().numpy()
        lpc = lp.cpu().numpy()
        for k, j in enumerate(keep):
            vi, _, _, _, r6, a6, rb, ab = B[j]
            Pm[vi, 0] += pb[k, rb]; Pm[vi, 1] += pb[k, ab]; T[vi] += (lpc[k, a6] - lpc[k, r6]) / np.log(2); N[vi] += 1
        if (b0 // a.batch) % 40 == 0: print(b0, len(items), f"{time.time()-t0:.0f}s", flush=True)
ok = N > 0; V["n_frames"] = N
V["llr_marg"] = np.where(ok, np.log2(np.clip(Pm[:, 1], 1e-12, None) / np.clip(Pm[:, 0], 1e-12, None)), np.nan)
V["llr_token"] = np.where(ok, T / np.maximum(N, 1), np.nan)
tagm = a.model.split("/")[-1]
suffix = a.out_tag if a.out_tag else f"f{a.frames}"
V.to_parquet(OUT / (f"nt_diag_{tagm}_ctx{ctx}_{suffix}.parquet" if a.set == "clinvar" else f"nt_tok_{a.set}_{tagm}_ctx{ctx}_{suffix}.parquet"), index=False)
print(f"DONE diag {a.set} {tagm} ctx={ctx} frames={a.frames} n={int(ok.sum())} {time.time()-t0:.0f}s", flush=True)
