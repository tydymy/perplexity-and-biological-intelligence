# Reproducibility Guide

All verification statistics, summary tables, figures, and manuscript text in this release are generated deterministically on CPU with zero GPU requirement once per-site and per-variant model score tables are available.

## 1. Environment Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pip install -e . --no-deps
```

Alternatively, create a conda/micromamba environment from `environment.yml`.

Set CPU thread limits and disable GPU visibility for deterministic CPU-only execution:

```bash
export CUDA_VISIBLE_DEVICES=""
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=2
```

## 2. Fast Path: Regenerate All 12 Figures & Manuscript From Bundled Tables (~15 s, CPU-only)

The release includes all 14 primary CSV tables, 2 audit CSV tables, and `results/verification_checklist.json`. Running with default arguments reads `results/tables/` and writes to `paper/figures/` and `paper/MANUSCRIPT.md`:

```bash
python code/scripts/81_pub_figures.py
python code/scripts/82_build_manuscript.py
```

`82_build_manuscript.py` executes automated consistency checks verifying structured table cell concordance (Tables 1–3), 27 quantitative CSV facts, all 12 PNG+PDF figure files, first-citation order, and publication hygiene.

## 3. Intermediate Path: Regenerate All CSV Tables From Cached Per-Site & Variant Scores (~70 s, CPU-only)

Point `80_pub_verify.py` at the directory containing cached model score parquets/npz files (`--data-dir`) and the benchmark reference directory containing released benchmark prediction tables (`--main-dir`):

```bash
python code/scripts/80_pub_verify.py \
    --data-dir /path/to/cached_scoped \
    --main-dir /path/to/variant_fi_reference \
    --prespec-dir ./prespec \
    --out-dir ./results
```

Environment variable equivalents are also supported (`BEYOND_PERPLEXITY_DATA_DIR`, `BEYOND_PERPLEXITY_MAIN_DIR`, `BEYOND_PERPLEXITY_PROTEINGYM_DIR`, `TABIX_BIN`).

This regenerates:
- All 14 primary tables (`table_F1_esm2.csv` through `table_check2_strand_math.csv`) using **paired genomic-site and paired variant 2,000-draw bootstraps**, **exact `n!` (`n <= 8`) / Phipson–Smyth `(b+1)/(M+1)` (`n > 8`, `M = 20,000`) permutation p-values**, and a strict **$\ge 99\%$ scoring coverage guard**.
- `table_audit_random_site_overlap.csv`: verifies all 3,000 random sites lie strictly on autosomes (`chr1–22`) with `0` coordinate overlap across all 8 benchmark/pre-specified tables.
- `table_audit_missing_complete_case.csv`: verifies exact missing counts (`0/1,240` Mendelian; `0/2,841` non-NT ClinVar; `2/2,841 = 0.070%` NT ClinVar) and complete-case sensitivity (`max |ΔAUROC| = 0.000179 <= 0.0002`).
- `results/verification_checklist.json`.

A reduced-site smoke mode (`2,400` pre-specified + `1,000` random sites) is also available via `--reduced`.

## 4. Full From-Scratch Path (Reference Annotations + GPU Model Inference)

1. **Reference datasets:** Download public reference annotations and benchmarks listed in `docs/DATA_SOURCES.md` (GRCh38 `hg38.fa`, GENCODE v46, UCSC ENCODE cCRE v3, UCSC `phyloP100way`/`phastCons100way`, GPN-MSA scores, ClinVar, TraitGym Mendelian, ProteinGym v1.3).
2. **Pre-specified site and variant manifests:** Bundled directly in `prespec/sites.tsv` (24,000 odd-autosome sites across 12 classes, 2.3 MB) and `prespec/capability_variants.tsv` (4,081 held-out even-autosome/chrX variants, 132 KB). Autosomal random sites (`chr1–22`, explicitly excluding all benchmark/pre-specified coordinates) are constructed by `code/scripts/10_partA_sites.py`.
3. **Model scoring (GPU):** Score checkpoints using `code/scripts/11_partA_score.py`, `code/scripts/30_protein_score.py`, `code/scripts/35_protein_clinvar_score.py`, `code/scripts/39_nt_diag.py`, `code/scripts/50_evo2_score.py`, and the serialized queue scripts (`76_run_v2_gpu_queue.sh`, `77_run_pub_full24k_gpu.sh`), setting `PYTHON`, `EVO2_PYTHON`, and `TF4_PYTHONPATH` for your environment.
4. **Statistical verification, figures, and manuscript:** Execute Sections 3 and 2 above.

## 5. Offline Integrity & Syntax Verification

```bash
python -m py_compile code/scripts/*.py code/src/vfi/*.py
python -c "import sys; sys.path.insert(0, 'code/scripts'); import lib; print('OK:', lib.PROJECT_ROOT)"
```
