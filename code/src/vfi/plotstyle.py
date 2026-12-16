"""Figure style: validated categorical palette, family encodings, save helper.

Palette is the dataviz reference instance (light mode), validated with
`validate_palette.js`: lightness band PASS, chroma floor PASS, CVD separation PASS
(worst adjacent dE 9.1 protan), normal-vision floor PASS (22.9). Two slots warn on
contrast vs surface, so every family also carries a marker shape and a direct label --
identity is never colour alone.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#8a8982"
GRID = "#e3e2dd"

# Full 8-slot categorical order from the dataviz reference palette. Validated on the
# *adjacent* pairlist (the one that applies to lines/bars): worst adjacent CVD dE 9.1,
# normal-vision dE 19.6. For scatter/all-pairs forms only the first three are safe, so
# scatter panels here encode families by marker shape as well as colour.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]

FAMILY_COLOR = {"alignment": "#2a78d6", "hybrid_msa": "#4a3aa7", "plm_seq": "#eb6834",
                "structure_plm": "#1baf7a", "inverse_folding": "#eda100"}
FAMILY_MARKER = {"alignment": "o", "hybrid_msa": "D", "plm_seq": "s",
                 "structure_plm": "^", "inverse_folding": "v"}
FAMILY_SHORT = {"alignment": "Alignment", "hybrid_msa": "Hybrid MSA", "plm_seq": "PLM (seq)",
                "structure_plm": "Struct. PLM", "inverse_folding": "Inverse folding"}

REF_PERFECT = "#0b0b0b"
REF_RANDOM = MUTED


def apply():
    mpl.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 9, "legend.fontsize": 7.2,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
        "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK,
        "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "grid.alpha": 1.0,
        "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
        "lines.linewidth": 1.6, "lines.markersize": 4.0,
        "legend.frameon": False, "legend.handlelength": 1.6, "legend.handletextpad": 0.5,
        "legend.labelspacing": 0.35, "legend.borderaxespad": 0.3,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "figure.dpi": 110, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    })


def save(fig, out_dir: Path, name: str, dpi=300):
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in ("pdf", "svg", "png"):
        p = out_dir / f"{name}.{ext}"
        fig.savefig(p, dpi=dpi)
        paths.append(p)
    plt.close(fig)
    return paths


def family_legend(ax, families, title=None, **kw):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=FAMILY_COLOR[f], marker=FAMILY_MARKER[f], linestyle="none",
                markersize=4.5, label=FAMILY_SHORT[f]) for f in families]
    return ax.legend(handles=h, title=title, **kw)


def panel_label(ax, letter, dx=-0.13, dy=1.04):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="bottom", ha="left", color=INK)
