"""Gate diagnostic for evo2_1b_base with FP8: reproduce the RELEASED scoring definition (whole-window
log-likelihood, alternate minus reference, 8,192-nt window centred on the variant, forward and
reverse-complement) on a fixed subset of TraitGym Mendelian variants and compare with the released column."""
import sys, types, argparse
sys.modules.setdefault("flash_attn_2_cuda", types.ModuleType("flash_attn_2_cuda"))
import numpy as np, pandas as pd, torch, yaml, pkgutil
from scipy import stats
from huggingface_hub import hf_hub_download
from lib import MAIN, OUT, fasta, bare, auroc
ap = argparse.ArgumentParser(); ap.add_argument("--model", default="evo2_1b_base"); ap.add_argument("--groups", type=int, default=40); ap.add_argument("--fp8", action="store_true"); ap.add_argument("--win", type=int, default=8192); a = ap.parse_args()
from evo2.utils import HF_MODEL_NAME_MAP, CONFIG_MAP
from vortex.model.model import StripedHyena
from vortex.model.utils import dotdict, load_checkpoint
cfg = dotdict(yaml.safe_load(pkgutil.get_data("evo2", CONFIG_MAP[a.model]))); cfg.use_flash_attn = False
if not a.fp8: cfg.use_fp8_input_projections = False
model = StripedHyena(cfg); load_checkpoint(model, hf_hub_download(repo_id=HF_MODEL_NAME_MAP[a.model], filename=f"{a.model}.pt")); model.eval(); dev = next(model.parameters()).device
t = pd.read_parquet(MAIN / "data/omim_traitgym/test.parquet"); t["chrom"] = bare(t.chrom).to_numpy()
rel = "Evo2_7B" if "7b" in a.model else None
t["released"] = pd.read_parquet(MAIN / "data/omim_traitgym/predictions/Evo2_7B.parquet").iloc[:, 0].to_numpy(float) if rel else pd.read_parquet(MAIN / "data/traitgym/mendelian_traits_matched_9/features/evo2_1b_base_LLR.parquet").iloc[:, 0].to_numpy(float)
g = np.random.default_rng(11).permutation(t.match_group.unique())[:a.groups]; t = t[t.match_group.isin(g)].reset_index(drop=True)
fa = fasta(); COMP = str.maketrans("ACGT", "TGCA"); W = a.win
def ll(seq):
    ids = torch.tensor([[ord(c) for c in seq]], device=dev)
    with torch.no_grad(): lg = model(ids)[0][0].float()
    lp = torch.log_softmax(lg[:-1], -1); return lp[torch.arange(len(seq) - 1, device=dev), ids[0, 1:]].sum().item()
rows = []
for i, r in enumerate(t.itertuples()):
    s = fa.fetch("chr" + r.chrom, r.pos - 1 - W // 2, r.pos - 1 + W // 2).upper()
    if "N" in s or s[W // 2] != r.ref: rows.append((np.nan, np.nan)); continue
    alt = s[:W // 2] + r.alt + s[W // 2 + 1:]
    f = ll(alt) - ll(s); rc = ll(alt.translate(COMP)[::-1]) - ll(s.translate(COMP)[::-1]); rows.append((f, rc))
    if i % 50 == 0: print(i, len(t), flush=True)
t["llr_fwd"], t["llr_rc"] = zip(*rows); t["llr_mean"] = (t.llr_fwd + t.llr_rc) / 2; t = t[np.isfinite(t.llr_mean)]
t.to_parquet(OUT / f"evo2_window_check_{a.model}{'_fp8' if a.fp8 else ''}.parquet", index=False); y = t.label.astype(str).eq("True").astype(int).to_numpy() if t.label.dtype != bool else t.label.astype(int).to_numpy()
for k in ["llr_fwd", "llr_mean"]:
    print(f"RESULT {a.model} fp8={a.fp8} n={len(t)} {k}: Spearman with released {stats.spearmanr(t[k], t.released).statistic:.3f}; AUROC own {auroc(y, -t[k].to_numpy()):.3f} released {auroc(y, -t.released.to_numpy()):.3f}", flush=True)
