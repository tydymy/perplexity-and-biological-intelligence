"""Evo2 within-family ladder from RELEASED prediction columns only (no forward pass here):
songlab/{clinvar_vs_benign,omim_traitgym,ukb_finemapped_nc_traitgym}/predictions/Evo2_{7B,40B};
Evo2-1B (Mendelian, complex) from the main project's results/scaling_ladder.csv.
Released columns are 'higher = more tolerated' and are negated. Capability only: L not measured."""
import numpy as np, pandas as pd
from lib import MAIN, OUT, auroc
rng = np.random.default_rng(1); rows = []
for name, d in [("ClinVar missense", "clinvar_vs_benign"), ("TraitGym Mendelian", "omim_traitgym"), ("TraitGym complex", "ukb_finemapped_nc_traitgym")]:
    t = pd.read_parquet(MAIN / "data" / d / "test.parquet"); y = (t.label.astype(str).str.lower().isin(["pathogenic", "true", "1"])).to_numpy().astype(int); print(name, t.label.astype(str).value_counts().to_dict())
    S = {m: -pd.read_parquet(MAIN / "data" / d / "predictions" / f"Evo2_{m}.parquet").iloc[:, 0].to_numpy(float) for m in ["7B", "40B"]}
    ok = np.isfinite(S["7B"]) & np.isfinite(S["40B"]); idx = np.where(ok)[0]
    bs = {m: [] for m in S}; dd = []
    for _ in range(500):
        i = rng.choice(idx, len(idx)); a7, a40 = auroc(y[i], S["7B"][i]), auroc(y[i], S["40B"][i])
        bs["7B"].append(a7); bs["40B"].append(a40); dd.append(a40 - a7)
    for m in S:
        rows.append(dict(benchmark=name, model=f"Evo2-{m}", source="released column", n=int(ok.sum()), auroc=auroc(y[ok], S[m][ok]),
                         lo=np.percentile(bs[m], 2.5), hi=np.percentile(bs[m], 97.5)))
    rows.append(dict(benchmark=name, model="Evo2-40B minus Evo2-7B", source="paired", n=int(ok.sum()), auroc=np.mean(dd) * 0 + (auroc(y[ok], S["40B"][ok]) - auroc(y[ok], S["7B"][ok])),
                     lo=np.percentile(dd, 2.5), hi=np.percentile(dd, 97.5)))
sl = pd.read_csv(MAIN / "results" / "scaling_ladder.csv")
for _, r in sl[sl.model.str.startswith("Evo2")].iterrows():
    rows.append(dict(benchmark=f"{r.benchmark} (main project scaling_ladder.csv)", model=r.model, source="main project (released TraitGym column)", n=int(r.n), auroc=r.auroc))
T = pd.DataFrame(rows); T.to_csv(OUT / "evo2_released_ladder.csv", index=False); print(T.round(3).to_string(index=False))
