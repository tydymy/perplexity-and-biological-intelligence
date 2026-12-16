"""Part B step 1: add GPN-MSA quantities, the three information backgrounds and phyloP/phastCons
to every benchmark table (CPU; local files only). Output scoped/results/layers/<name>.parquet."""
import sys, time
import numpy as np, pandas as pd
from lib import RES, OUT, DATA, annotate, bare

(OUT / "layers").mkdir(exist_ok=True)
SETS = {"clinvar": "variants.parquet", "tg_mendelian": "variants_tg_mendelian.parquet",
        "tg_complex": "variants_tg_complex.parquet", "sge": "variants_sge.parquet",
        "mpra": "variants_mpra.parquet", "mfass": "mfass_scored.parquet",
        "eqtl": "variants_eqtl.parquet"}
only = sys.argv[1:] or list(SETS)
for name in only:
    t0 = time.time()
    d = pd.read_parquet(RES / SETS[name])
    d = d[[c for c in d.columns if not c.startswith("gpn_") and c != "gref"]]
    d["pos"] = d.pos.astype(int)
    old = pd.read_parquet(RES / SETS[name])
    a = annotate(d)
    # consistency with the main project's own reconstruction where it exists
    if "gpn_s_ref" in old.columns:
        chk = np.nanmax(np.abs(a.s_ref.to_numpy() - old.gpn_s_ref.to_numpy()))
        print(f"  {name}: max |s_ref - main-project gpn_s_ref| = {chk:.2e}")
    cov = a.s_ref.notna().mean()
    print(f"{name}: n={len(a)} GPN coverage {cov:.3f} phyloP coverage {a.phyloP100.notna().mean():.3f} {time.time()-t0:.0f}s", flush=True)
    assert cov > 0.9, name
    a.to_parquet(OUT / "layers" / f"{name}.parquet", index=False)
