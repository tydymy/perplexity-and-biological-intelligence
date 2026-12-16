"""Predictability scores for single-nucleotide variants under a masked nucleotide language model.

All quantities are in bits and are defined at the nucleotide, not the 6-mer token, level.

For a variant at genomic position p, a context window is tokenised into 6-mers. The window
start is shifted so that the variant falls at each of the six possible offsets within its
token (a *frame*); every per-site quantity is averaged over frames in probability space,
which removes the arbitrary tokenisation phase.

Per-site quantities, with the variant's token masked and the rest of the window visible:

    p(b)      marginal probability of nucleotide b at the variant position, obtained by
              summing the model's 6-mer distribution over all tokens carrying b at that offset
    s_ref     -log2 p(ref)      surprisal of the allele the genome actually carries
    s_alt     -log2 p(alt)      surprisal of the variant allele
    H         -sum_b p(b) log2 p(b)   nucleotide entropy: how predictable the site is at all
    llr       log2 p(alt) - log2 p(ref)   the standard masked-marginal variant score

Window quantities (pseudo-perplexity, frame 0 only): each token in a window of
2*ppl_halfwidth+1 tokens centred on the variant is masked in turn and the true token's
negative log2 probability recorded; the mean over those positions is the pseudo-perplexity
(bits/token) of the reference and of the alternate sequence.

    pppl_ref, pppl_alt, d_pppl = pppl_alt - pppl_ref
"""
from __future__ import annotations

import numpy as np
import torch

BASES = "ACGT"


def build_kmer_base_map(tokenizer, k: int = 6) -> np.ndarray:
    """[vocab, k] array of base indices (0..3), -1 where the token is not a clean k-mer."""
    vocab = tokenizer.get_vocab()
    m = np.full((max(vocab.values()) + 1, k), -1, dtype=np.int8)
    for tokstr, idx in vocab.items():
        if len(tokstr) == k and set(tokstr) <= set(BASES):
            m[idx] = [BASES.index(c) for c in tokstr]
    return m


class VariantScorer:
    def __init__(self, model, tokenizer, fasta, context_bp: int = 1002,
                 n_frames: int = 6, ppl_halfwidth: int = 5, batch_size: int = 64,
                 device: str = "cuda"):
        self.model, self.tok, self.fa = model, tokenizer, fasta
        self.context_bp = context_bp - context_bp % 6
        self.n_frames, self.ppl_halfwidth = n_frames, ppl_halfwidth
        self.batch_size, self.device = batch_size, device
        self.kmap = torch.from_numpy(build_kmer_base_map(tokenizer)).long().to(device)
        self.mask_id = tokenizer.mask_token_id
        # onehot[vocab, offset, base] for marginalising the 6-mer distribution to one position
        v, k = self.kmap.shape
        oh = torch.zeros(v, k, 4, device=device)
        valid = self.kmap >= 0
        idx = torch.nonzero(valid, as_tuple=False)
        oh[idx[:, 0], idx[:, 1], self.kmap[valid]] = 1.0
        self.onehot = oh

    # ---------- window construction ----------
    def _window(self, chrom: str, pos: int, frame: int) -> tuple[str, int]:
        """Return (sequence, index of the variant inside it) for the given frame."""
        half = self.context_bp // 2
        start = (pos - 1) - half + frame
        seq = self.fa.fetch(chrom, start, start + self.context_bp)
        return seq, (pos - 1) - start

    @staticmethod
    def _sub(seq: str, i: int, base: str) -> str:
        return seq[:i] + base + seq[i + 1:]

    def _ids(self, seqs: list[str]) -> torch.Tensor:
        enc = self.tok(seqs, return_tensors="pt", padding=False)
        return enc["input_ids"].to(self.device)

    # ---------- batched forward ----------
    @torch.no_grad()
    def _logits_at(self, ids: torch.Tensor, positions: torch.Tensor) -> torch.Tensor:
        """Forward `ids` in batches; return logits at one position per row. [N, vocab]"""
        out = []
        for s in range(0, ids.shape[0], self.batch_size):
            chunk, pos = ids[s:s + self.batch_size], positions[s:s + self.batch_size]
            lg = self.model(chunk).logits
            out.append(lg[torch.arange(chunk.shape[0], device=lg.device), pos].float())
        return torch.cat(out, 0)

    # ---------- per-variant scoring ----------
    def score_batch(self, rows) -> list[dict]:
        """rows: iterable of (chrom, pos, ref, alt). Returns one dict per row."""
        rows = list(rows)
        seq_ids, seq_pos, owner, kind, meta = [], [], [], [], []
        tok_pairs: dict[int, list[tuple[int, int]]] = {}

        for vi, (chrom, pos, ref, alt) in enumerate(rows):
            # (a) frame-averaged marginals at the variant site
            for f in range(self.n_frames):
                seq, i = self._window(chrom, pos, f)
                tok_i, off = i // 6, i % 6
                ids = self._ids([seq])[0]
                tpos = tok_i + 1  # <cls>
                if tpos >= ids.shape[0]:
                    continue
                ref_tok = int(ids[tpos])
                alt_ids = self._ids([self._sub(seq, i, alt)])[0]
                alt_tok = int(alt_ids[tpos]) if tpos < alt_ids.shape[0] else -1
                ids = ids.clone()
                ids[tpos] = self.mask_id
                seq_ids.append(ids)
                seq_pos.append(tpos)
                owner.append(vi)
                kind.append(0)
                meta.append(off)
                tok_pairs.setdefault(vi, []).append((ref_tok, alt_tok))
            # (b) pseudo-perplexity window, frame 0, reference and alternate sequence
            seq, i = self._window(chrom, pos, 0)
            tok_i = i // 6
            for which, s in ((1, seq), (2, self._sub(seq, i, alt))):
                ids0 = self._ids([s])[0]
                for d in range(-self.ppl_halfwidth, self.ppl_halfwidth + 1):
                    tpos = tok_i + 1 + d
                    if tpos < 1 or tpos >= ids0.shape[0]:
                        continue
                    ids = ids0.clone()
                    true_tok = int(ids0[tpos])
                    ids[tpos] = self.mask_id
                    seq_ids.append(ids)
                    seq_pos.append(tpos)
                    owner.append(vi)
                    kind.append(which)
                    meta.append(true_tok)

        L = max(x.shape[0] for x in seq_ids)
        pad = self.tok.pad_token_id
        ids = torch.full((len(seq_ids), L), pad, dtype=torch.long, device=self.device)
        for j, x in enumerate(seq_ids):
            ids[j, :x.shape[0]] = x
        logits = self._logits_at(ids, torch.tensor(seq_pos, device=self.device))
        logprobs = torch.log_softmax(logits, -1)

        owner = np.asarray(owner)
        kind = np.asarray(kind)
        meta = np.asarray(meta)
        out = []
        probs = logprobs.exp()
        for vi, (chrom, pos, ref, alt) in enumerate(rows):
            rec = dict(chrom=chrom, pos=pos, ref=ref, alt=alt)
            m = (owner == vi) & (kind == 0)
            if m.sum():
                offs = torch.from_numpy(meta[m]).long().to(self.device)
                # marginalise each frame's 6-mer distribution to the variant position
                # (the tokenizer declares a few ids the output head does not emit)
                V = probs.shape[-1]
                pb = torch.einsum("nv,nvb->nb", probs[torch.from_numpy(np.flatnonzero(m)).to(self.device)],
                                  self.onehot[:V, offs, :].permute(1, 0, 2))
                pb = pb / pb.sum(-1, keepdim=True).clamp_min(1e-12)
                p = pb.mean(0).clamp_min(1e-12)  # frame average in probability space
                lp = torch.log2(p)
                rec.update(
                    s_ref=float(-lp[BASES.index(ref)]), s_alt=float(-lp[BASES.index(alt)]),
                    H=float(-(p * lp).sum()), llr=float(lp[BASES.index(alt)] - lp[BASES.index(ref)]),
                    n_frames_used=int(m.sum()),
                )
                # token-level (6-mer) versions of the same quantities, frame-averaged in
                # probability space: this is how the published NT variant score is defined
                sel = torch.from_numpy(np.flatnonzero(m)).to(self.device)
                pk = probs[sel]                                  # [F, vocab]
                pairs = tok_pairs.get(vi, [])[:pk.shape[0]]
                if pairs:
                    rt = torch.tensor([a for a, _ in pairs], device=self.device)
                    at = torch.tensor([b for _, b in pairs], device=self.device)
                    ok = at >= 0
                    pr = pk[torch.arange(pk.shape[0], device=self.device), rt].clamp_min(1e-12)
                    pa = pk[torch.arange(pk.shape[0], device=self.device), at.clamp_min(0)].clamp_min(1e-12)
                    rec["s_ref_tok"] = float(-torch.log2(pr.mean()))
                    rec["s_alt_tok"] = float(-torch.log2(pa[ok].mean())) if ok.any() else float("nan")
                    rec["llr_tok"] = rec["s_ref_tok"] - rec["s_alt_tok"]
                    pm = pk.mean(0).clamp_min(1e-12)
                    rec["H_tok"] = float(-(pm * torch.log2(pm)).sum())
            for which, name in ((1, "pppl_ref"), (2, "pppl_alt")):
                m = (owner == vi) & (kind == which)
                if m.sum():
                    sel = torch.from_numpy(np.flatnonzero(m)).to(self.device)
                    tt = torch.from_numpy(meta[m]).long().to(self.device)
                    nll = -logprobs[sel, tt] / np.log(2)
                    rec[name] = float(nll.mean())
                    rec[name + "_n"] = int(m.sum())
            if "pppl_ref" in rec and "pppl_alt" in rec:
                rec["d_pppl"] = rec["pppl_alt"] - rec["pppl_ref"]
            out.append(rec)
        return out
