"""Two-panel figure for the ESM-2 ladder: L versus E on ProteinGym and on ClinVar missense."""
import pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from lib import OUT, FIG
a = pd.read_csv(OUT / "protein_ladder.csv"); a = a[a.L_bits_per_residue.notna()]; c = pd.read_csv(OUT / "protein_clinvar_ladder.csv")
fig, ax = plt.subplots(1, 2, figsize=(9.5, 4))
ax[0].errorbar(a.L_bits_per_residue, a.E, yerr=[a.sp_hi - a.spearman_own_llr, a.spearman_own_llr - a.sp_lo], fmt="o-", capsize=2)
ax[0].set_ylabel("E = 1 - mean Spearman"); ax[0].set_title("ProteinGym (176 proteins, single substitutions)", fontsize=9)
ax[1].errorbar(c.L_ProteinGym_WT, c.E_clinvar, yerr=[c.hi - c.auroc_clinvar, c.auroc_clinvar - c.lo], fmt="o-", capsize=2, color="C3")
ax[1].set_ylabel("E = 1 - AUROC"); ax[1].set_title("ClinVar missense (5,682 variants)", fontsize=9)
for k, (x, y) in enumerate([(a.L_bits_per_residue, a.E), (c.L_ProteinGym_WT, c.E_clinvar)]):
    for xi, yi, m in zip(x, y, a.model):
        ax[k].annotate(m.split("_")[2], (xi, yi), fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax[k].set_xlabel("L, bits/residue (fixed ProteinGym wild-type positions)")
fig.suptitle("ESM-2 8M to 3B: pseudo-perplexity versus variant-effect error", fontsize=10); fig.tight_layout()
fig.savefig(FIG / "protein_L_vs_E.png", dpi=160); fig.savefig(FIG / "protein_L_vs_E.pdf")
