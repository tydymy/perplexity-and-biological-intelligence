"""Load the variant table, the model scores and the GPN-MSA site distributions into one frame."""
from __future__ import annotations

import glob
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results"
BASES = "ACGT"

# Orientation of the published baseline columns. songlab release every baseline except
# AlphaMissense with the convention "higher = more tolerated", CADD, phyloP and phastCons
# included (they are usually published the other way round). Checked against the labels in
# results/orientation_check.csv.
LOWER_IS_WORSE = {"Evo2_40B", "Evo2_7B", "GPN-MSA", "GPN-Star-V100", "GPN-Star-M447",
                  "GPN-Star-P243", "GPN-Star-P36", "GPN-Star-V100_AF_adjusted",
                  "ESM-1b", "NT_2.5B_MS", "NT", "HyenaDNA", "CADD", "PhyloP-M447",
                  "PhyloP-V100", "PhyloP-P243", "PhastCons-M470", "PhastCons-V100",
                  "PhastCons-P43", "Roulette", "phyloP-100v", "phyloP-241m",
                  "phastCons-100v"}

# Direction declared from the hypothesis, before seeing any label:
#   s_alt  high -> variant allele unpredictable            -> deleterious  (+1)
#   s_ref  low  -> reference allele confidently called     -> deleterious  (-1)
#   H      low  -> site itself predictable (constrained)   -> deleterious  (-1)
#   llr    low  -> model prefers the reference             -> deleterious  (-1)
#   d_pppl high -> substitution makes the window less predictable -> deleterious (+1)
OUR_DIRECTION = {"s_alt": +1, "s_ref": -1, "H": -1, "llr": -1, "d_pppl": +1,
                 "pppl_ref": -1, "pppl_alt": -1,
                 "s_alt_tok": +1, "s_ref_tok": -1, "H_tok": -1, "llr_tok": -1,
                 "gpn_s_alt": +1, "gpn_s_ref": -1, "gpn_H": -1, "gpn_llr": -1}


# TraitGym publishes its feature columns in their own natural convention, unlike the ClinVar
# benchmarks: a log-likelihood ratio is low for a causal variant, its absolute value is high,
# and phyloP / phastCons / s_het are high. Verified on both matched sets.
def traitgym_direction(col: str) -> int:
    if col.endswith("_absLLR"):
        return +1
    if col.endswith("_LLR"):
        return -1
    if col.startswith(("phyloP", "phastCons")) or col in ("s_het", "RawScore", "CADD"):
        return +1
    return +1


class JoinCoverageError(RuntimeError):
    """A cross-source join matched too few rows; almost always a key-convention mismatch."""


def require_coverage(covered, label: str, minimum: float = 0.9) -> float:
    """Fail loudly when a join between two sources matched too few rows.

    `covered` is either a fraction or a boolean/NaN-able array marking the rows that found a
    partner. Every join between independently released tables in this project goes through
    this: on 2026-11-13 a `chr1` versus `1` mismatch made six joins silently match nothing.
    A raise, not an assert, so it survives `python -O`.
    """
    if np.ndim(covered) == 0:
        frac = float(covered)
    else:
        a = pd.Series(np.asarray(covered))
        frac = float(a.mean()) if a.dtype == bool else float(a.notna().mean())
        if len(a) == 0:
            frac = 0.0
    if not frac > minimum:
        raise JoinCoverageError(
            f"{label}: join covered only {frac:.1%} of rows (need > {minimum:.0%}). "
            "Check the chromosome naming convention ('chr1' vs '1') and the coordinate "
            "system on both sides before trusting anything downstream.")
    return frac


def load(tag: str | None = None, variants: str = "variants.parquet",
         gpn: bool = True, min_gpn_coverage: float = 0.9) -> pd.DataFrame:
    d = pd.read_parquet(OUT / variants)
    traitgym = "_tg_" in variants
    d["chrom"] = d.chrom.astype(str)
    if tag:
        files = glob.glob(str(OUT / "scores" / tag / "*.parquet"))
        if not files:
            raise FileNotFoundError(f"no scores under results/scores/{tag}")
        s = pd.concat([pd.read_parquet(f) for f in files])
        s["chrom"] = s.chrom.astype(str)
        n_before = len(d)
        d = d.merge(s, on=["chrom", "pos", "ref", "alt"], how="inner")
        # a score run may legitimately cover a subset (pilots, ablations); matching
        # nothing at all never is
        require_coverage(len(d) / max(n_before, 1), f"scores/{tag} -> {variants}",
                         minimum=0.0)
    if gpn and (OUT / "gpnmsa_site.parquet").exists():
        g = pd.read_parquet(OUT / "gpnmsa_site.parquet")
        g["chrom"] = g.chrom.astype(str)
        # the released GPN-MSA file names chromosomes without the "chr" prefix; the MPRA and
        # MFASS tables carry it, so translate only the join key and leave `chrom` as it is
        d["_c"] = d.chrom.str.removeprefix("chr")
        d = d.merge(g.drop(columns=["ref"]).rename(columns={"chrom": "_c"}),
                    on=["_c", "pos"], how="left").drop(columns=["_c"])
        require_coverage(d.gpn_H, f"gpnmsa_site -> {variants}", minimum=min_gpn_coverage)
        pcols = {b: f"gpn_p_{b}" for b in BASES}
        pa = np.full(len(d), np.nan)
        for b, c in pcols.items():
            if c in d.columns:
                m = (d.alt == b).to_numpy()
                pa[m] = d.loc[m, c].to_numpy()
        d["gpn_s_alt"] = -np.log2(np.clip(pa, 1e-12, None))
        d["gpn_s_alt"] = np.where(np.isfinite(pa), d["gpn_s_alt"], np.nan)
        d["gpn_llr"] = d.gpn_s_ref - d.gpn_s_alt
    # set last: pandas drops .attrs through merge
    d.attrs["traitgym"] = traitgym
    return d


def oriented(d: pd.DataFrame, col: str) -> np.ndarray:
    """Score oriented so that HIGHER = more likely deleterious."""
    x = d[col].to_numpy(float)
    if col in OUR_DIRECTION:
        return OUR_DIRECTION[col] * x
    if d.attrs.get("traitgym"):
        return traitgym_direction(col) * x
    return -x if col in LOWER_IS_WORSE else x
