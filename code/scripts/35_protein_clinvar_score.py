"""ESM-2 masked marginals at the variant position for the fixed ClinVar missense subsample
(5,682 variants mapped to reviewed UniProt sequences). 1,022-residue window centred on the site.
Output: results/protein_scores/clinvar_<tag>.parquet with s_ref, s_alt, llr, H (bits)."""
import argparse, time
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from lib import OUT
AA = "ACDEFGHIKLMNPQRSTVWY"; AI = {a: i for i, a in enumerate(AA)}
ap = argparse.ArgumentParser(); ap.add_argument("--model", required=True); a = ap.parse_args()
tag = a.model.split("/")[-1]
d = pd.read_parquet(OUT / "layers" / "clinvar6k_protein.parquet")
u = d.drop_duplicates(["uniprot_id", "ppos"])[["uniprot_id", "ppos", "seq"]].copy()
W = 1022; win, rel = [], []
for s, p in zip(u.seq, u.ppos):
    p0 = p - 1; st = 0 if len(s) <= W else min(max(p0 - W // 2, 0), len(s) - W)
    win.append(s[st:st + W]); rel.append(p0 - st + 1)
u["win"], u["rel"], u["wl"] = win, rel, [len(x) for x in win]
u = u.sort_values("wl").reset_index(drop=True)
tok = AutoTokenizer.from_pretrained(a.model); model = EsmForMaskedLM.from_pretrained(a.model).eval().to("cuda").to(torch.bfloat16)
aid = torch.tensor([tok.convert_tokens_to_ids(x) for x in AA], device="cuda")
P = np.zeros((len(u), 20), np.float32); t0 = time.time(); i = 0
with torch.no_grad():
    while i < len(u):
        L = u.wl.iloc[i]; j = i
        while j < len(u) and u.wl.iloc[j] == L and (j - i + 1) * (L + 2) <= 40000:
            j += 1
        j = max(j, i + 1)
        ids = tok(list(u.win.iloc[i:j]), return_tensors="pt")["input_ids"].to("cuda")
        ar = torch.arange(j - i, device="cuda"); r = torch.tensor(u.rel.iloc[i:j].to_numpy(), device="cuda")
        ids[ar, r] = tok.mask_token_id
        P[i:j] = torch.softmax(model(input_ids=ids).logits[ar, r].float()[:, aid], -1).cpu().numpy()
        i = j
for k, c in enumerate(AA):
    u[f"p_{c}"] = P[:, k]
m = d.merge(u.drop(columns=["seq", "win", "rel", "wl"]), on=["uniprot_id", "ppos"])
Pm = np.clip(m[[f"p_{c}" for c in AA]].to_numpy(float), 1e-12, None); lp = np.log2(Pm); n = np.arange(len(m))
ok = m.wt.isin(list(AA)) & m.mt.isin(list(AA)); m = m[ok].copy(); lp = lp[ok.to_numpy()]; Pm = Pm[ok.to_numpy()]; n = np.arange(len(m))
m["s_ref"] = -lp[n, m.wt.map(AI).to_numpy()]; m["s_alt"] = -lp[n, m.mt.map(AI).to_numpy()]
m["llr"] = m.s_ref - m.s_alt; m["H"] = -(Pm * lp).sum(1)
m[["chrom", "pos", "ref", "alt", "y", "uniprot_id", "protein_variant", "am_pathogenicity", "s_ref", "s_alt", "llr", "H"]].to_parquet(
    OUT / "protein_scores" / f"clinvar_{tag}.parquet", index=False)
print(f"DONE clinvar {tag} n={len(m)} mean s_ref={m.s_ref.mean():.4f} {time.time()-t0:.0f}s", flush=True)
