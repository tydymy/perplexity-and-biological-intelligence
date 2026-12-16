# Changelog: Pre-Release Code-Review & Statistical Validation Fixes

**Release Date:** 2026-12-16  
**Scope:** Standalone release bundle for *Beyond Perplexity: Functional Sequence Predictability as a Measure of Biological Intelligence*  
**Execution Mode:** Strictly CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=2`), zero new model training or inference; all tables, figures, and manuscript text regenerated end-to-end from existing cached per-site and variant score tables.

---

## Summary of Reviewer Items & Verified Outcomes

| # | Audit Finding | File(s) & Line(s) Fixed | Quantitative Before → After (Verified on Disk) | Status |
|---|---|---|---|---|
| 1 | **Paired genomic-site bootstrap** (replacing independent per-model site resampling) | `code/scripts/80_pub_verify.py` (`L156-172`, `L461-489`, `L686`, `L723-730`, `L800-805`, `L1071-1097`); `code/scripts/82_build_manuscript.py` (`L559`); `paper/MANUSCRIPT.md` (`Abstract`, `§2.3`, `Table 3`, `§4.4`); `paper/figures/F2–F5, S3–S5` | **All-14 ClinVar `ΔR² = +0.203`**: `[+0.140, +0.292]` → **`[+0.144, +0.277]`** (**-12.7% width**)<br>**All-14 ClinVar `R²_gw = 0.731`**: `[0.651, 0.783]` → **`[0.667, 0.774]`** (**-19.2% width**)<br>**All-14 Splice Donor Unmasked `R² = 0.977`**: `[0.958, 0.986]` → **`[0.9581, 0.9862]`**, `ΔR² = +0.245` **`[+0.204, +0.302]`**<br>**5-Family ClinVar `ΔR² = +0.115`**: `[+0.024, +0.247]` → **`[+0.057, +0.180]`** (**-44.8% width**)<br>**5-Family ClinVar `ρ_gw = 1.00`**: `[+0.70, +1.00]` → **`[+1.00, +1.00]`** (zero spurious flips)<br>**5-Family Mendelian `ΔR² = +0.076`**: `[-0.013, +0.202]` → **`[-0.009, +0.196]`**<br>**All-14 Mendelian `ΔR² = +0.259`**: `[+0.138, +0.395]` → **`[+0.124, +0.403]`** | **FIXED & RERUN** |
| 2 | **Finite-sample Monte Carlo permutation p-values** (`(b+1)/(M+1)` for `n > 8`, exact `n!` for `n <= 8`) | `code/scripts/80_pub_verify.py` (`L243-279`); `code/scripts/82_build_manuscript.py` (`L559`, `L633-634`); `results/tables/table_S4_sensitivity_loo.csv`, `table_S5_correlations.csv` | `n > 8` (`M = 20,000`): **0** literal `0.0` p-values remain (previously 6 cells in `table_S5` and 10 cells in `table_S4`); minimum MC p-value is **`1/20001 = 0.000050`** (`5.0 × 10^{-5}`).<br>`n <= 8` exact `n!` rows (5-family `p = 0.016667`, within-NT-v2 `p = 0.083333`, within-NT-MS `p = 0.016667`, ESM-2 `p = 0.016667 / 0.083333`) strictly unchanged. | **FIXED & RERUN** |
| 3 | **Random-site coordinate exclusion & autosomes (`chr1–22`) clarification** | `code/scripts/10_partA_sites.py` (`L4-70`); `code/scripts/80_pub_verify.py` (`L401-443`); `code/scripts/82_build_manuscript.py` (`L439`, `L537`, `L638`); `paper/MANUSCRIPT.md` (`§2.2`, `§4.2`); `results/tables/table_audit_random_site_overlap.csv` | Explicit coordinate-exclusion guard added to `10_partA_sites.py` and automated coordinate-intersection check added to `80_pub_verify.py`. Verified all **3,000** random sites lie strictly on autosomes **`chr1–22`** with **`0` overlaps** across all **8** benchmark and pre-specified tables (`prespec_sites_24k`, `prespec_capability_variants_ho`, `partA_{mendel,clinvar,brca1}`, `full_{clinvar,mendelian,sge}`). Manuscript updated from "all chromosomes" to "autosomes (`chr1–22`) with `0` verified coordinate overlaps". | **FIXED & VERIFIED** |
| 4 | **Missing-score threshold (`>= 99%`) & complete-case sensitivity audit** | `code/scripts/80_pub_verify.py` (`L879-951`, `L2210-2218`); `code/scripts/82_build_manuscript.py` (`L559`, `L639`); `paper/MANUSCRIPT.md` (`§4.4`); `results/tables/table_audit_missing_complete_case.csv` | Coverage guard tightened from `0.90` to **`>= 0.99`** (raising `RuntimeError` if violated). Explicitly asserted observed missingness: **`0/1,240` (0.00%)** on Mendelian (all 15 models), **`0/2,841` (0.00%)** on ClinVar (HyenaDNA, Evo2, GPN-MSA), and **`2/2,841` (0.070%, 99.93% complete)** on ClinVar (7 NT models). Complete-case drop vs. median-imputation sensitivity confirms **`max |ΔAUROC| = 0.000179`** (`<= 0.0002`, NT-v1 2.5B: `0.569588` vs. `0.569767`; zero change at 3 decimals). | **FIXED & VERIFIED** |
| 5 | **Hardcoded local paths, temp scratchpad refs, standalone packaging & structured consistency checks** | `code/scripts/lib.py` (`L1-63`, `L168`); `code/scripts/80_pub_verify.py`, `81_pub_figures.py`, `82_build_manuscript.py` (`L675-845`); `code/scripts/{12,21,23,28,30,31}_*.py`; all 16 `code/scripts/*.sh`; root `requirements.txt`, `pyproject.toml`, `README.md`, `REPRODUCIBILITY.md`, `prespec/*.tsv` | Removed temp scratchpad fallback in `lib.py` and **100%** of user-specific absolute paths across all `.py` and `.sh` files (`0` hits verified via `grep`). Added configurable `PROJECT_ROOT`, CLI flags (`--data-dir`, `--main-dir`, `--prespec-dir`, `--out-dir`), and env vars. Bundled `prespec/sites.tsv` (2.3 MB) and `prespec/capability_variants.tsv` (132 KB), removed debug log `activations_debug.log`, upgraded `82_build_manuscript.py` to structured Markdown table-cell **automated consistency checks** (0 errors), and verified `py_compile` + clean-directory import across all scripts. | **FIXED & VERIFIED** |

---

## Detailed Paired-Site Bootstrap Verification (ClinVar & Mendelian, `NB = 2,000`)

| Regime | Axis | Metric | Point Est. | Independent-Site 95% CI | **Paired-Site 95% CI** |
|---|---|---|---:|---|---|
| All 14 checkpoints | ClinVar | `R²_cod` | `0.9339` | `[0.9079, 0.9539]` | **`[0.9064, 0.9544]`** |
| All 14 checkpoints | ClinVar | `R²_gw` | `0.7313` | `[0.6509, 0.7831]` | **`[0.6673, 0.7741]`** |
| All 14 checkpoints | ClinVar | `ΔR²` | **`+0.2026`** | `[+0.1398, +0.2921]` | **`[+0.1445, +0.2774]`** |
| All 14 checkpoints | ClinVar | Splice Donor Unm. `R²` | **`0.9766`** | `[0.9583, 0.9859]` | **`[0.9581, 0.9862]`** |
| All 14 checkpoints | ClinVar | Splice Donor Unm. `ΔR²` | `+0.2452` | `[+0.1954, +0.3204]` | **`[+0.2040, +0.3024]`** |
| Excl. GPN-MSA (`n=13`) | ClinVar | `ΔR²` | `+0.3694` | `[+0.2538, +0.5104]` | **`[+0.2741, +0.4712]`** |
| Excl. Evo2 (`n=13`) | ClinVar | `ΔR²` | `+0.1383` | `[+0.0749, +0.2317]` | **`[+0.0609, +0.2330]`** |
| Excl. GPN-MSA & Evo2 (`n=12`) | ClinVar | `ΔR²` | `+0.3180` | `[+0.1555, +0.4887]` | **`[+0.1779, +0.4451]`** |
| Excl. HyenaDNA (`n=9`) | ClinVar | `ΔR²` | `+0.1545` | `[+0.0839, +0.2656]` | **`[+0.1066, +0.2127]`** |
| 5 family units (`n=5`) | ClinVar | `ΔR²` | **`+0.1148`** | `[+0.0235, +0.2465]` | **`[+0.0568, +0.1798]`** |
| 5 family units (`n=5`) | ClinVar | `ρ_gw` | `+1.0000` | `[+0.7000, +1.0000]` | **`[+1.0000, +1.0000]`** |
| All 14 checkpoints | Mendelian | `ΔR²` | `+0.2590` | `[+0.1380, +0.3952]` | **`[+0.1239, +0.4028]`** |
| 5 family units (`n=5`) | Mendelian | `ΔR²` | `+0.0765` | `[-0.0129, +0.2017]` | **`[-0.0094, +0.1958]`** |
