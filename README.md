# Beyond Perplexity: Functional Sequence Predictability as a Measure of Biological Intelligence

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![Reproducibility: CPU-Only](https://img.shields.io/badge/reproduce-CPU--only-brightgreen.svg)](REPRODUCIBILITY.md)
[![Audit Status](https://img.shields.io/badge/verification-10%2F10%20checks%20passed-success.svg)](results/verification_checklist.json)

Official code, verified summary tables, pre-specified genomic site/variant manifests, and figure-generation pipeline for ***Beyond Perplexity: Functional Sequence Predictability as a Measure of Biological Intelligence***.

<p align="center">
  <img src="paper/figures/F4_beyond_genome_perplexity.png" alt="Beyond Genome-Wide Perplexity: Functional Sequence Predictability vs. ClinVar Capability" width="90%" />
</p>

---

## Key Findings

| Domain / Regime | Predictor | Held-Out Capability Metric | $R^2$ (95% Paired Bootstrap CI) | $\Delta R^2$ vs. Genome-Wide |
|---|---|---|---:|---:|
| **Protein (ESM-2, 8M–3B)** | Masked sitewise loss | ClinVar missense AUROC | **`0.932`** ($\rho = -1.00$, exact $p = 0.017$) | — |
| **Protein (ESM-2, 8M–3B)** | Masked sitewise loss | ProteinGym DMS Spearman $\rho$ | **`0.829`** ($\rho = -0.90$, exact $p = 0.083$) | — |
| **DNA (14 checkpoints, 5 families)** | Genome-wide autosomal random loss | ClinVar missense AUROC | `0.731` `[0.667, 0.774]` | baseline |
| **DNA (14 checkpoints, 5 families)** | **Unmasked coding loss (`cds1`/`cds2`)** | ClinVar missense AUROC | **`0.934`** `[0.906, 0.954]` | **`+0.203`** `[+0.144, +0.277]` |
| **DNA (14 checkpoints, 5 families)** | **Unmasked canonical splice donor loss** | ClinVar missense AUROC | **`0.977`** `[0.958, 0.986]` | **`+0.245`** `[+0.204, +0.302]` |
| **DNA (5 family units)** | **Unmasked coding loss (`cds1`/`cds2`)** | ClinVar missense AUROC | **`0.971`** | **`+0.115`** `[+0.057, +0.180]` |
| **DNA (14 checkpoints, 5 families)** | **Unmasked regulatory loss** | Mendelian noncoding AUROC | **`0.785`** | **`+0.259`** `[+0.124, +0.403]` |

- **The Repeat Trap:** Human-only DNA checkpoints ($\ge 3\text{M}$ parameters) achieve low genome-wide loss (`1.48–1.54` bits/nt) primarily via repeat-driven predictability (`1.02–1.24` bits/nt) while remaining near uniform guessing on unmasked coding sites (`1.89–1.93` bits/nt) and at chance on held-out ClinVar missense variants (AUROC `0.502–0.524`).
- **Functional Selectivity Continuum:** Measuring coding-vs-neutral predictability ($\Delta L_{\mathrm{cod}} = L_{\mathrm{neutral}} - L_{\mathrm{coding}}$) cleanly separates models along a continuum of biological specialization, from negative values in human-only checkpoints (`-0.04` to `-0.02` bits/nt) to `+0.77` (GPN-MSA) and `+1.42` (Evo2-7B).
- **Evolutionary Constraint:** Within-class Evo2-7B certainty tracks `phyloP100way` strongly in coding ($\rho = 0.586\text{–}0.592$) and proximal regulatory DNA ($\rho = 0.34\text{–}0.35$) while inverting in deeply conserved distal noncoding DNA ($\rho = -0.117$).

<p align="center">
  <img src="paper/figures/F3_repeat_trap.png" alt="The Repeat Trap and Functional Selectivity Continuum" width="90%" />
</p>

---

## Repository Structure

```text
beyond_perplexity/
├── README.md                          # Project overview & quickstart
├── REPRODUCIBILITY.md                 # End-to-end reproduction guide
├── CHANGELOG_REVIEW_FIXES.md          # Pre-release statistical & code audit ledger
├── requirements.txt                   # Pinned CPU dependencies
├── pyproject.toml                     # Installable package config (code/src/vfi)
├── environment.yml                    # Conda / micromamba spec
├── prespec/
│   ├── sites.tsv                      # 24,000 pre-specified odd-autosome sites (12 classes)
│   └── capability_variants.tsv        # 4,081 held-out even-autosome/chrX variants
├── code/
│   ├── src/vfi/                       # Core helper library
│   └── scripts/
│       ├── lib.py                     # Configurable project/data paths & utilities
│       ├── 10_partA_sites.py          # Autosomal random-site & Part A site builder
│       ├── 80_pub_verify.py           # Paired-site bootstrap, permutation & audit pipeline
│       ├── 81_pub_figures.py          # Renders all 12 figures (F1–F6, S1–S6; PNG + PDF)
│       └── 82_build_manuscript.py     # Builds paper/MANUSCRIPT.md + automated consistency checks
├── results/
│   ├── verification_checklist.json    # Structured 10-point verification summary
│   └── tables/                        # 14 primary CSVs + 2 audit CSVs (overlap & missingness)
├── paper/
│   ├── MANUSCRIPT.md                  # Full manuscript synced to results/tables/
│   └── figures/                       # Final F1–F6 and S1–S6 (300-DPI PNG & vector PDF)
└── docs/
    ├── PRESPEC.md                     # Pre-specification protocol
    ├── DATA_SOURCES.md                # Public dataset provenance
    └── REPORT.md                      # Exploratory study report
```

---

## Quickstart (CPU-Only)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pip install -e . --no-deps

# 1. Regenerate all 12 publication figures (F1–F6, S1–S6; PNG + PDF) from bundled CSV tables
python code/scripts/81_pub_figures.py

# 2. Rebuild paper/MANUSCRIPT.md and run automated table-cell consistency checks
python code/scripts/82_build_manuscript.py
```

For regenerating `results/tables/` from cached per-site/variant `.parquet`/`.npz` score tables (or scoring checkpoints from scratch), see [REPRODUCIBILITY.md](REPRODUCIBILITY.md). For full statistical audit details (paired genomic-site bootstrap, finite-sample `(b+1)/(M+1)` MC permutation p-values, `0` verified random-site overlaps on autosomes `chr1–22`, and `0.07%` complete-case sensitivity), see [CHANGELOG_REVIEW_FIXES.md](CHANGELOG_REVIEW_FIXES.md).

---

## Citation

If you use this code, manifests, or analysis, please cite:

```bibtex
@article{beyond_perplexity_2026,
  title   = {Beyond Perplexity: Functional Sequence Predictability as a Measure of Biological Intelligence},
  author  = {Author(s)},
  year    = {2026},
  note    = {Preprint}
}
```
