"""Shared style for the figure set: one colour per model family, used in every figure."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lib import FIG
FAMC = {"NT-v2": "#1f77b4", "NT-v1": "#ff7f0e", "HyenaDNA": "#2ca02c", "Evo2": "#7b3294", "GPN-MSA": "#d62728", "ESM-2": "#008b8b",
        "comparator": "#555555", "position-only": "#999999"}
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})
def save(fig, name):
    fig.savefig(FIG / f"{name}.png", dpi=200, bbox_inches="tight"); fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight"); plt.close(fig); print("wrote", name)
def short(m):
    return (m.replace("nucleotide-transformer-", "NT-").replace("-multi-species", "-MS").replace("hyenadna-", "Hyena-").replace("-seqlen-hf", "").replace("-sapiens", "")
            .replace("evo2-", "Evo2-").replace("-human-ref", "-human").replace("esm2_", "ESM2-").replace("_UR50D", ""))
