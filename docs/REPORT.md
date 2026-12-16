# Pseudo-perplexity as an explainable variant-effect metric: scoped test against the state of the art

Branch `scoped/perplexity-intelligence` (worktree `~/variant-fi-bioint`), built 2026-11-24. Exploratory
analysis; nothing here was specified in advance. Every table is rendered from a CSV in
`scoped/results/` by `scoped/scripts/40_report_tables.py`; narrative numbers are copied from those
tables. `~/variant-fi` main, the manuscript and the audit worktrees were not modified.

## 0. The question, and the short answer

**Hypothesis.** Does pseudo-perplexity from a DNA language model (per-position surprisal, entropy,
log-likelihood ratio) give an *explainable* metric whose performance is *comparable to
state-of-the-art* pathogenic-variant predictors? And (Part A) does lower pseudo-perplexity go with
higher downstream capability across checkpoints, as E_bio = A (L − L_inf)^α + B?

**Short answer, per layer.** "Ours" = GPN-MSA pseudo-perplexity quantities (allele-aware `s_alt`
unless stated; position-only = `s_ref` / `H`) at the DNA layers, ESM-2 masked-marginal llr at the
protein layer. Differences are paired, same variants, 95 % block-bootstrap intervals.

| layer (metric) | ours | best comparator obtained | paired difference [95 % CI] | comparable to state of the art? |
|---|---|---|---|---|
| Missense, ClinVar (AUROC, n 50,164) — *circular for AM/REVEL* | 0.905 | REVEL 0.959; AlphaMissense 0.955; CADD 0.909 | −0.054 [−0.060, −0.048]; −0.048 [−0.053, −0.044]; −0.003 [−0.008, +0.001] | **No vs AlphaMissense/REVEL (0.05 behind); yes vs CADD and ESM-1b (within 0.01)** |
| Measured function, SGE missense, 3 genes (AUROC, n 9,087) — *label-independent* | 0.808 | AlphaMissense 0.905; REVEL 0.886; CADD 0.855 | −0.096 [−0.132, −0.033]; −0.077 [−0.113, −0.007]; −0.046 [−0.074, −0.018] | **No (0.05–0.10 behind)**; beats phyloP by +0.066 |
| Measured function, SGE all SNVs (AUROC, n 17,972) | 0.852 | CADD 0.881 | −0.029 [−0.051, −0.010] | Within 0.03 of CADD, behind |
| Splicing, SGE non-coding + splice sites (AUROC, n 5,383) | 0.912 | Pangolin 0.967; CADD 0.890; SpliceAI (masked) 0.800 | −0.055 [−0.076, −0.032]; +0.022 [−0.001, +0.040]; +0.112 | **No vs Pangolin; level with CADD** |
| Splicing, MFASS minigene (AUPRC / AUROC, n 27,733) | 0.079 / 0.675 | Pangolin 0.435 / 0.893; SpliceAI (masked) 0.234 / 0.725; CADD 0.126 / 0.696 | AUPRC −0.356 [−0.392, −0.323]; −0.155 [−0.183, −0.125]; −0.047 [−0.067, −0.032] | **No, far behind** |
| Regulatory, TraitGym Mendelian (AUROC / AUPRC, n 3,380) | 0.907 / 0.692 | GPN-Star-M447 0.921 / 0.765; CADD 0.893 / 0.694; AlphaGenome 0.778 / 0.483 | −0.014 [−0.029, +0.006] / −0.073 [−0.122, −0.033]; +0.014 [−0.010, +0.042]; +0.129 | **Yes: level with CADD, ahead of Enformer/Borzoi/AlphaGenome, slightly behind GPN-Star** |
| Regulatory, TraitGym complex traits (AUROC, n 11,400) | 0.576 (position-only H: 0.624) | AlphaGenome 0.661; Enformer 0.647; GPN-Star-M447 0.643; CADD 0.615 | −0.085 [−0.109, −0.059]; H: −0.037 [−0.061, −0.012] | **No** (allele-aware); position-only H within 0.04 |
| Regulatory, MPRA saturation mutagenesis (mean within-element Spearman, 21 elements) | 0.160 | CADD 0.125; phastCons 0.118 | +0.035 [+0.013, +0.058] | Ahead of the comparators obtained, but all are weak and the sequence-to-activity models that lead this task could not be obtained: **not answerable** |
| Regulatory, fine-mapped eQTL (AUROC, n 8,840) | 0.540 | CADD 0.565 | −0.025 [−0.050, 0.000] | All near chance; **no useful signal** |
| Evolutionary constraint (Spearman of −H with phyloP, 3,000 random sites) | 0.381 [0.349, 0.414] | — (phyloP is the target) | — | Position term is a moderate proxy for conservation genome-wide, strong at benchmark sites (0.81–0.91) |
| LoF vs GoF (AUROC vs benign; three label sets) | GoF 0.851 / LoF 0.896 (gene-level); 0.824 / 0.810 (variant-level); 0.667 / 0.729 (CARD11 measured) | AlphaMissense 0.927 / 0.946; 0.888 / 0.885; 0.729 / 0.836 | ours − AM: −0.078 / −0.052; −0.068 / −0.080; −0.062 / −0.107 | **No**; GoF is harder in 2 of 3 sets for most predictors (not REVEL); no score separates LoF from GoF |
| Protein, ProteinGym (Spearman, 176 proteins) — ESM-2 650M llr | 0.413 | VenusREM 0.529; TranceptEVE 0.431 | −0.116 [−0.145, −0.088]; −0.018 [−0.047, +0.010] | **No vs structure-aware leaders; yes vs alignment-based leaders** |
| Cellular (Perturb-seq) | not done | — | — | Dropped (§5) |

**Explainability (§3.7).** The decomposition s_alt = s_ref − llr is concrete and checkable. Held at
the same position, GPN-MSA orders alleles as well as AlphaMissense, REVEL and CADD (pair
concordance 0.588 versus 0.594 / 0.579 / 0.580); the deficit to those predictors is in ranking
*positions* (Spearman 0.481 versus 0.564 / 0.535 / 0.520). So the state-of-the-art gap at the
missense layer is a position-term gap, i.e. what protein-level context adds to nucleotide
conservation — not a failure of the allele term.

**Part A (§2, §4).**
- *DNA*: pseudo-perplexity falls with scale inside every family, but every NT and HyenaDNA
  checkpoint (NT v1/v2 50M–2.5B, HyenaDNA 0.4–6.6M) is at or near the capability floor, so
  **E = A (L − L_inf)^α + B is not identifiable** on the DNA ladders. Capability appears as a
  threshold between families (alignment input, corpus), not as a smooth within-family curve.
  A check against the released NT-2.5B column showed that the base-marginalised score under-states 6-mer models; re-scored with the token-level llr, the five multi-species NT checkpoints rise monotonically on ClinVar as L falls (AUROC 0.516 → 0.585 for L 1.75 → 1.38; exact p = 0.017, post hoc grouping), but the range is small, human-only checkpoints break the ordering, and the law is still not identifiable (L_inf on the boundary). Evo2: L was measured for the 7B rung only (1.364 bits/nt for `evo2_7b`, 1.365 for `evo2_7b_base`, 1,024-nt context; 1B and 40B need FP8 kernels that are not installed), so there is no Evo2 L-ladder and no law fit. That one rung has NT-2.5B's L (1.383) and far higher capability (ClinVar AUROC 0.774 vs 0.585), i.e. equal *genome-wide* pseudo-perplexity does not imply equal capability; at coding sites the two are 1.24 bits apart (§2b). Released columns still show capability climbing with size (Mendelian 0.598 → 0.710 → 0.850, 1B → 40B).
- *DNA, pre-specified functional-site analysis (§2b; plan committed before scoring)*: genome-wide
  L of single-sequence models is earned on repeats (repeat L 0.9–1.6 bits; coding L 1.74–1.98,
  i.e. within 0.26 bits of uniform, for all twelve NT/HyenaDNA checkpoints). Evo2-7B (coding L
  0.50) and GPN-MSA (0.22) are the only models that have learned coding sequence and the only
  capable ones. **H1** (at-chance models have coding L indistinguishable from their own neutral
  control): supported for 10 of 11 at-chance checkpoints, one straddles the margin, none refutes;
  its regulatory/Mendelian counterpart is refuted by Evo2 (0.26 bits learned, site-level score at
  chance). **H2** (capability ordered by coding L and not by genome-wide L): not supported as
  stated — coding L orders the five family units perfectly (ρ = 1.0, p = 0.017) but genome-wide L
  nearly does too (0.9), the difference interval includes 0, and within NT-v2 genome-wide L
  orders capability better. The data are three clusters; the difference between the two L's is
  one of magnitude, not rank. **H3** (Evo2 size ladder): not tested — the 1B checkpoint failed
  the validity gate even with FP8, 40B not attempted.
- *Protein (ESM-2 8M → 3B)*: the one clean within-family ladder. L falls 3.59 → 1.85
  bits/residue; ClinVar AUROC rises 0.634 → 0.891 monotonically (Spearman(L, E) = 1.0, exact
  p = 0.017, five points); ProteinGym rises 0.214 → 0.413 and then stops (650M → 3B: −0.001).
  **Monotone and saturating; the power law's parameters are not identifiable from five points
  (L_inf lands on the boundary).**

**What is and is not established.** Established: the numbers in the table; the background
choice (uniform = plain surprisal is best; composition backgrounds hurt the position-only score);
the position-versus-allele localisation of the gap on SGE; L falling with scale; the ESM-2
monotone-then-flat relation. Not established: any scaling-law functional form; that lower
perplexity *causes* capability (corpus and alignment input confound it across DNA families);
comparability on MPRA (comparators missing); a variant-level LoF/GoF conclusion (labels disagree
across sets); anything at the cellular layer.

## 1. Sources for the framing (what was and was not verified)

- **"Perplexity and Intelligence"** — Jakub Pachocki (OpenAI), blog post dated 2026-11-22,
  https://openai.com/index/perplexity-and-intelligence. Read through an automated page fetch (a
  summarising reader, twice, independently), not as raw HTML. As relayed: OpenAI tracks the log of
  perplexity (cross-entropy) on a held-out set drawn from an internal codebase; quoted
  values ~0.99 (GPT-3.5), ~0.91 (GPT-4), "below 0.8", ~0.76, and an expected ~0.68–0.70 window, each
  tied to qualitative capabilities. **The post contains no equation**: no power law, no L_inf, no
  fitted exponent. Its own caveats: not comparable across developers (different evaluation data and
  training mixtures), perplexity "does not directly correspond to a task", the entropy floor is
  unknown. The functional form E = A (L − L_inf)^α + B tested here is therefore the PI's plan, not a
  result of that post, and should not be attributed to it.
- **"Prediction and Entropy of Evolving Sequences: A Transformer-Based Estimator of Functional
  Information"** — ALIFE 2026 proceedings (MIT Press), DOI 10.1162/isal.a.974. The PDF could not be
  retrieved (publisher returns HTTP 403 to automated requests); only the Crossref abstract and the
  paper's public repository were read. From those: pseudo-perplexity is defined as the per-position
  surprisal −log P(true token | context) of a masked model (Nucleotide Transformer v2 50M, 6-mer
  tokens) and proposed as an estimator of functional information; no background distribution p0 is
  defined there. The I(x) = log2 p/p0 form analysed in §3.0 comes from the PI's written plan.
  Anything beyond the abstract-level statements above is unverified here.

## 2. Part A — pseudo-perplexity versus capability across checkpoints

**Fixed set.** 3,000 hg38 positions drawn uniformly (seed fixed) from non-N sequence of chr1–22,
X; plus the sites of three benchmarks (TraitGym Mendelian 3,380 variants; a fixed 6,000-variant
ClinVar missense subsample; BRCA1 SGE 3,893 SNVs). 13,650 distinct sites, identical for every
checkpoint. "Held-out" is only partly true: every human-trained checkpoint has seen hg38 (§7).

**One definition of L for every model: bits per nucleotide of the reference base.**
- *Masked 6-mer models (Nucleotide Transformer v1, v2).* The 6-mer containing the site is masked;
  the 4,096-way token distribution is marginalised to the four bases at the site; this is repeated
  in all six reading frames and averaged in probability space; 1,002-bp context centred on the
  site. L = mean −log2 p(ref). The token-level cross-entropy divided by 6 is reported next to it
  (it is lower, because a masked 6-mer is predicted jointly); it is not used for comparisons.
- *Autoregressive single-nucleotide models (HyenaDNA).* Next-nucleotide probability given the
  preceding 1,024 nt, averaged in probability space with the reverse-complement strand. Same unit,
  but one-sided context, so the family is not pooled with the masked models.
- *Evo2 (7B, 7B-base).* Identical to HyenaDNA: next-nucleotide probability given the preceding
  1,024 nt, both strands averaged in probability space.
- *Alignment models.* GPN-MSA: site distribution from the released genome-wide scores. GPN-Star:
  only calibrated entropy tracks are released, so mean H stands in for L (flagged; separate table).
- Cross-entropies are compared **within family first**; the only pooled group is NT v1 + v2 (same
  tokeniser, same L definition, different corpora — flagged). GPN-MSA conditions on a 100-species
  alignment and is shown for scale, never pooled.

**Capability E, same variants for every checkpoint, the checkpoint's own zero-shot score:**
E = 1 − AUROC of its llr (Mendelian, ClinVar subsample, BRCA1 SGE; signed), and for constraint
E = 1 − Spearman(−H, phyloP100) on the 3,000 random sites. Uncertainty: bootstrap over variants for
E, over sites for L. Rank correlation with an exact permutation p-value (with n checkpoints the
smallest attainable two-sided p is 2/n!).

| model | family | tokeniser | corpus | n_params | L bits/nt (random sites) | SE | 6-mer CE/6 | top-1 acc | AUROC Mendelian | AUROC ClinVar | AUROC BRCA1 SGE | ρ(−H, phyloP) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| evo2-7b-base | Evo2 | single nt, autoregressive | OpenGenome2 (all domains of life) | 6481059584 | 1.365 | 0.017 |  | 0.612 | 0.639 | 0.781 | 0.633 | 0.054 |
| evo2-7b | Evo2 | single nt, autoregressive | OpenGenome2 (all domains of life) | 6581722880 | 1.364 | 0.017 |  | 0.609 | 0.646 | 0.774 | 0.624 | 0.053 |
| gpn-msa-sapiens | GPN-MSA | single nt, masked, 100-way alignment input | 100 vertebrate genomes (MSA) | 85749510 | 1.146 | 0.017 |  | 0.745 | 0.905 | 0.901 | 0.864 | 0.381 |
| hyenadna-tiny-1k-seqlen-hf | HyenaDNA | single nt, autoregressive | human reference genome | 438144 | 1.719 | 0.009 |  | 0.469 | 0.504 | 0.513 | 0.438 | 0.020 |
| hyenadna-small-32k-seqlen-hf | HyenaDNA | single nt, autoregressive | human reference genome | 3281664 | 1.548 | 0.015 |  | 0.522 | 0.508 | 0.502 | 0.438 | 0.018 |
| hyenadna-large-1m-seqlen-hf | HyenaDNA | single nt, autoregressive | human reference genome | 6554624 | 1.570 | 0.015 |  | 0.514 | 0.503 | 0.499 | 0.438 | 0.025 |
| hyenadna-medium-160k-seqlen-hf | HyenaDNA | single nt, autoregressive | human reference genome | 6554624 | 1.566 | 0.015 |  | 0.512 | 0.506 | 0.503 | 0.440 | 0.024 |
| hyenadna-medium-450k-seqlen-hf | HyenaDNA | single nt, autoregressive | human reference genome | 6554624 | 1.551 | 0.015 |  | 0.518 | 0.509 | 0.500 | 0.437 | 0.016 |
| nucleotide-transformer-500m-1000g | NT-v1 | 6-mer, masked | 3,202 human genomes (1000G) | 485699306 | 1.478 | 0.017 | 1.368 | 0.553 | 0.503 | 0.492 | 0.451 | 0.016 |
| nucleotide-transformer-500m-human-ref | NT-v1 | 6-mer, masked | human reference genome | 485699306 | 1.474 | 0.018 | 1.371 | 0.542 | 0.497 | 0.484 | 0.439 | -0.001 |
| nucleotide-transformer-2.5b-multi-species | NT-v1 | 6-mer, masked | 850 genomes, multi-species | 2547801226 | 1.383 | 0.021 | 1.274 | 0.583 | 0.518 | 0.542 | 0.483 | 0.004 |
| nucleotide-transformer-v2-50m-multi-species | NT-v2 | 6-mer, masked | 850 genomes, multi-species | 55904972 | 1.753 | 0.018 | 1.695 | 0.433 | 0.496 | 0.488 | 0.460 | -0.036 |
| nucleotide-transformer-v2-100m-multi-species | NT-v2 | 6-mer, masked | 850 genomes, multi-species | 97889132 | 1.697 | 0.018 | 1.602 | 0.455 | 0.504 | 0.489 | 0.462 | 0.012 |
| nucleotide-transformer-v2-250m-multi-species | NT-v2 | 6-mer, masked | 850 genomes, multi-species | 235120780 | 1.587 | 0.019 | 1.495 | 0.503 | 0.492 | 0.506 | 0.479 | 0.002 |
| nucleotide-transformer-v2-500m-multi-species | NT-v2 | 6-mer, masked | 850 genomes, multi-species | 498345436 | 1.548 | 0.022 | 1.478 | 0.526 | 0.519 | 0.536 | 0.490 | 0.025 |


![L versus E](figures/partA_L_vs_E.png)

**Tests (per family and benchmark).** `E_range` is the spread of E across the family's checkpoints;
`mean_E_ci_halfwidth` the typical 95 % half-width of one E. A law fit is attempted only with ≥ 6
checkpoints and is called identifiable only if bootstrap intervals for α and L_inf stay off the
search bounds and the E range exceeds its own noise.

| group | benchmark | n_models | L_min | L_max | E_min | E_max | E_range | mean_E_ci_halfwidth | spearman_L_E | exact_perm_p | rho_boot_lo | rho_boot_hi | law_fit | alpha | alpha_lo | alpha_hi | Linf | Linf_lo | Linf_hi | sse_law | sse_linear | sse_constant |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Evo2 | mendel | 2 | 1.364 | 1.365 | 0.354 | 0.361 | 0.007 | 0.031 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| Evo2 | clinvar | 2 | 1.364 | 1.365 | 0.219 | 0.226 | 0.007 | 0.012 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| Evo2 | brca1 | 2 | 1.364 | 1.365 | 0.367 | 0.376 | 0.009 | 0.021 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| Evo2 | constraint | 2 | 1.364 | 1.365 | 0.946 | 0.947 | 0.001 | 0.036 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| GPN-MSA | mendel | 1 | 1.146 | 1.146 | 0.095 | 0.095 | 0.000 | 0.018 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| GPN-MSA | clinvar | 1 | 1.146 | 1.146 | 0.099 | 0.099 | 0.000 | 0.007 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| GPN-MSA | brca1 | 1 | 1.146 | 1.146 | 0.136 | 0.136 | 0.000 | 0.013 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| GPN-MSA | constraint | 1 | 1.146 | 1.146 | 0.619 | 0.619 | 0.000 | 0.035 |  |  |  |  | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| HyenaDNA | mendel | 5 | 1.548 | 1.719 | 0.491 | 0.497 | 0.007 | 0.029 | 0.800 | 0.133 | -0.852 | 0.900 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| HyenaDNA | clinvar | 5 | 1.548 | 1.719 | 0.487 | 0.501 | 0.013 | 0.014 | -0.300 | 0.683 | -1.000 | 0.600 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| HyenaDNA | brca1 | 5 | 1.548 | 1.719 | 0.560 | 0.563 | 0.004 | 0.021 | -0.500 | 0.450 | -0.900 | 0.900 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| HyenaDNA | constraint | 5 | 1.548 | 1.719 | 0.975 | 0.984 | 0.010 | 0.034 | -0.600 | 0.350 | -0.900 | 0.900 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v1 | mendel | 3 | 1.383 | 1.478 | 0.482 | 0.503 | 0.021 | 0.026 | 0.500 | 1.000 | -1.000 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v1 | clinvar | 3 | 1.383 | 1.478 | 0.458 | 0.516 | 0.058 | 0.014 | 0.500 | 1.000 | 0.500 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v1 | brca1 | 3 | 1.383 | 1.478 | 0.517 | 0.561 | 0.043 | 0.021 | 0.500 | 1.000 | 0.500 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v1 | constraint | 3 | 1.383 | 1.478 | 0.984 | 1.001 | 0.017 | 0.035 | -0.500 | 1.000 | -1.000 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v2 | mendel | 4 | 1.548 | 1.753 | 0.481 | 0.508 | 0.027 | 0.029 | 0.400 | 0.750 | -0.800 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v2 | clinvar | 4 | 1.548 | 1.753 | 0.464 | 0.512 | 0.048 | 0.014 | 1.000 | 0.083 | 0.400 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v2 | brca1 | 4 | 1.548 | 1.753 | 0.510 | 0.540 | 0.030 | 0.021 | 1.000 | 0.083 | 0.000 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT-v2 | constraint | 4 | 1.548 | 1.753 | 0.975 | 1.036 | 0.061 | 0.034 | 0.800 | 0.333 | 0.000 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT v1+v2 pooled (same tokeniser, same L definition) | mendel | 7 | 1.383 | 1.753 | 0.481 | 0.508 | 0.027 | 0.027 | 0.393 | 0.396 | -0.429 | 0.804 | fitted but NOT identifiable (alpha/L_inf intervals hit the bounds or E range within noise) | 0.102 | 0.010 | 50.000 | 1.383 | -1.794 | 1.420 | 0.000 | 0.001 | 0.001 |
| NT v1+v2 pooled (same tokeniser, same L definition) | clinvar | 7 | 1.383 | 1.753 | 0.458 | 0.516 | 0.058 | 0.014 | 0.357 | 0.444 | 0.000 | 0.714 | fitted but NOT identifiable (alpha/L_inf intervals hit the bounds or E range within noise) | 0.010 | 0.010 | 4.426 | 1.383 | 1.345 | 1.423 | 0.002 | 0.003 | 0.003 |
| NT v1+v2 pooled (same tokeniser, same L definition) | brca1 | 7 | 1.383 | 1.753 | 0.510 | 0.561 | 0.050 | 0.021 | 0.000 | 1.000 | -0.429 | 0.483 | fitted but NOT identifiable (alpha/L_inf intervals hit the bounds or E range within noise) | 0.010 | 0.010 | 50.000 | 1.383 | 0.855 | 1.420 | 0.002 | 0.002 | 0.002 |
| NT v1+v2 pooled (same tokeniser, same L definition) | constraint | 7 | 1.383 | 1.753 | 0.975 | 1.036 | 0.061 | 0.034 | 0.214 | 0.662 | -0.321 | 0.786 | fitted but NOT identifiable (alpha/L_inf intervals hit the bounds or E range within noise) | 50.000 | 0.010 | 50.000 | 0.855 | -2.806 | 1.396 | 0.000 | 0.002 | 0.002 |
| NT multi-species checkpoints only (v2 50M-500M + v1 2.5B; post hoc grouping) | mendel | 5 | 1.383 | 1.753 | 0.481 | 0.508 | 0.027 | 0.028 | 0.600 | 0.350 | -0.552 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT multi-species checkpoints only (v2 50M-500M + v1 2.5B; post hoc grouping) | clinvar | 5 | 1.383 | 1.753 | 0.458 | 0.512 | 0.054 | 0.014 | 1.000 | 0.017 | 0.600 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT multi-species checkpoints only (v2 50M-500M + v1 2.5B; post hoc grouping) | brca1 | 5 | 1.383 | 1.753 | 0.510 | 0.540 | 0.030 | 0.021 | 0.900 | 0.083 | 0.000 | 1.000 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| NT multi-species checkpoints only (v2 50M-500M + v1 2.5B; post hoc grouping) | constraint | 5 | 1.383 | 1.753 | 0.975 | 1.036 | 0.061 | 0.034 | 0.500 | 0.450 | -0.200 | 0.900 | not attempted: fewer than 6 points for a 4-parameter law |  |  |  |  |  |  |  |  |  |
| ALL DNA checkpoints incl. GPN-MSA (DESCRIPTIVE ONLY: different tokenisers, corpora, L definitions) | mendel | 15 | 1.146 | 1.753 | 0.095 | 0.508 | 0.412 | 0.028 | 0.704 | 0.004 | 0.305 | 0.816 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |
| ALL DNA checkpoints incl. GPN-MSA (DESCRIPTIVE ONLY: different tokenisers, corpora, L definitions) | clinvar | 15 | 1.146 | 1.753 | 0.099 | 0.516 | 0.417 | 0.013 | 0.575 | 0.028 | 0.412 | 0.700 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |
| ALL DNA checkpoints incl. GPN-MSA (DESCRIPTIVE ONLY: different tokenisers, corpora, L definitions) | brca1 | 15 | 1.146 | 1.753 | 0.136 | 0.563 | 0.428 | 0.020 | 0.550 | 0.037 | 0.345 | 0.688 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |
| ALL DNA checkpoints incl. GPN-MSA (DESCRIPTIVE ONLY: different tokenisers, corpora, L definitions) | constraint | 15 | 1.146 | 1.753 | 0.619 | 1.036 | 0.418 | 0.034 | 0.500 | 0.059 | 0.203 | 0.777 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |
| All single-sequence DNA checkpoints, no GPN-MSA (descriptive only) | mendel | 14 | 1.364 | 1.753 | 0.354 | 0.508 | 0.153 | 0.028 | 0.635 | 0.017 | 0.145 | 0.774 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |
| All single-sequence DNA checkpoints, no GPN-MSA (descriptive only) | clinvar | 14 | 1.364 | 1.753 | 0.219 | 0.516 | 0.297 | 0.014 | 0.477 | 0.084 | 0.277 | 0.631 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |
| All single-sequence DNA checkpoints, no GPN-MSA (descriptive only) | brca1 | 14 | 1.364 | 1.753 | 0.367 | 0.563 | 0.196 | 0.021 | 0.446 | 0.111 | 0.193 | 0.615 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |
| All single-sequence DNA checkpoints, no GPN-MSA (descriptive only) | constraint | 14 | 1.364 | 1.753 | 0.946 | 1.036 | 0.090 | 0.034 | 0.385 | 0.171 | 0.019 | 0.725 | not attempted: mixed L definitions |  |  |  |  |  |  |  |  |  |


GPN-Star (entropy as proxy for L; three checkpoints of one size, different alignment depth):

| model | mean_calibrated_H_random | n | auroc_clinvar_full | auroc_mendel_full | auroc_complex_full |
|---|---|---|---|---|---|
| GPN-Star P243 (200M) | 0.955 | 3000 | 0.857 | 0.910 | 0.631 |
| GPN-Star M447 (200M) | 0.903 | 3000 | 0.907 | 0.921 | 0.643 |
| GPN-Star V100 (200M) | 0.922 | 3000 | 0.925 | 0.912 | 0.614 |


**Evo2 (added after the package was installed with the owner's approval).** Two checkpoints could
be run validly: `evo2_7b` (trained to 1 Mb context) and `evo2_7b_base` (trained to 8,192 nt).
Both were scored exactly like HyenaDNA: next-nucleotide distribution given the preceding
**1,024 nt** (the context shared by all Evo2 checkpoints *and* by the HyenaDNA runs; 8 kb was not
practical — at 1,024 nt one checkpoint already took 2.3 h for the 13,650 sites on both strands),
forward and reverse-complement strands averaged in probability space, renormalised over A/C/G/T.
L is true bits/nt.

| checkpoint | n_params | context_nt | n_random | L_bits_per_nt | L_se | top1_acc | rho_negH_phyloP | auroc_clinvar_own | clinvar_lo | clinvar_hi | n_clinvar | auroc_mendel_own | mendel_lo | mendel_hi | n_mendel | auroc_mendel_released_1B_same_variants | spearman_mendel_own_vs_released | auroc_brca1_own | brca1_lo | brca1_hi | n_brca1 | auroc_clinvar_released_7B_same_variants | spearman_clinvar_own_vs_released | auroc_mendel_released_7B_same_variants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| evo2_1b_base (8k ctx training), NO FP8: diagnostic | 1107989760 | 1024 | 3000 | 1.951 | 0.004 | 0.335 | 0.006 | 0.488 | 0.472 | 0.503 | 6000 | 0.512 | 0.478 | 0.540 | 3380 | 0.598 | 0.257 | 0.492 | 0.470 | 0.514 | 3893 |  |  |  |
| evo2_7b_base (8k ctx training) | 6481059584 | 1024 | 3000 | 1.365 | 0.017 | 0.612 | 0.054 | 0.781 | 0.770 | 0.793 | 6000 | 0.639 | 0.611 | 0.667 | 3380 |  | 0.733 | 0.633 | 0.611 | 0.654 | 3893 | 0.856 | 0.559 | 0.710 |
| evo2_7b (1M ctx training) | 6581722880 | 1024 | 3000 | 1.364 | 0.017 | 0.609 | 0.053 | 0.774 | 0.762 | 0.785 | 6000 | 0.646 | 0.615 | 0.676 | 3380 |  | 0.749 | 0.624 | 0.603 | 0.642 | 3893 | 0.856 | 0.557 | 0.710 |


- **L = 1.364 (7B) and 1.365 (7B-base) bits/nt** (SE 0.017): indistinguishable. At a 1,024-nt
  window the 1 Mb-context training of `evo2_7b` buys nothing measurable, in L or in capability
  (ClinVar 0.774 vs 0.781, Mendelian 0.646 vs 0.639, BRCA1 0.624 vs 0.633; all inside each other's
  intervals). The two checkpoints differ in training context, not size, so **they are one rung of
  a size ladder, not two.**
- **`evo2_1b_base` and `evo2_40b`: L not measured.** (Update: Transformer Engine was later
  installed in a separate environment; the FP8 run of 1B still failed the validity gate — §2b,
  H3.) Both require FP8 input projections through
  NVIDIA Transformer Engine, which was not installed at the time of this run; the `evo2` package refuses to build them
  without it and permits a bf16 fallback only for the 7B checkpoints. As a labelled diagnostic the
  1B checkpoint was built once with the guard overridden (table, first row): the output is
  near-uniform (L = 1.951 bits/nt against 2.0 for a uniform guess; AUROC 0.49–0.51 on every axis;
  Spearman 0.26 with the released 1B scores, which reach 0.598 on Mendelian). That reproduces
  nothing and confirms the guard: **the 1B number is not a measurement and is not used.** 40B was
  not attempted (same FP8 requirement; ~80 GB of weights on a shared 121 GB machine).
- **Pipeline check against the released Evo2 7B columns, same variants:**

| set | n | n_pos | auroc_ours_7B | ours_lo | ours_hi | auroc_released_7B | rel_lo | rel_hi | diff | d_lo | d_hi | spearman_ours_vs_released | auroc_released_40B_same_variants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mendel | 3380 | 338 | 0.646 | 0.616 | 0.675 | 0.710 | 0.677 | 0.741 | -0.064 | -0.089 | -0.039 | 0.749 | 0.850 |
| clinvar | 6000 | 2650 | 0.774 | 0.762 | 0.786 | 0.856 | 0.846 | 0.864 | -0.082 | -0.094 | -0.069 | 0.557 | 0.870 |


  Our 7B score has the right sign and ranks variants like the released one (Spearman 0.75
  Mendelian, 0.56 ClinVar) but is lower: ClinVar 0.774 vs 0.856 (−0.082 [−0.094, −0.069]),
  Mendelian 0.646 vs 0.710 (−0.064 [−0.089, −0.039]). The released columns are whole-window
  likelihood differences (alternate window vs reference window, 8,192 nt, so the model also sees
  the allele's effect on everything downstream); ours is the site-level next-nucleotide llr from
  1,024 nt of one-sided context per strand. The gap was not decomposed into its two causes
  (context length, site vs window likelihood) as was done for NT; **our Evo2 capability values are
  therefore lower bounds for the checkpoint, valid as the capability of the same quantity whose
  cross-entropy is L.**
- **What it adds to Part A.** Evo2-7B and NT-2.5B have almost the same L (1.364 vs 1.383 bits/nt)
  and very different capability on the same variants (ClinVar AUROC 0.774 vs 0.542 marginal /
  0.585 token-level; Mendelian 0.646 vs 0.518). HyenaDNA, scored with the identical autoregressive
  definition, sits at L 1.55–1.72 and AUROC ≈ 0.5. So across families, **equal pseudo-perplexity
  does not mean equal capability** (the L definitions differ between masked 6-mer and
  autoregressive models, which is itself part of the point), and within the autoregressive
  definition the single Evo2 rung lies below HyenaDNA in L and well above it in capability.
  **Correction after the pre-specified analysis (§2b): this holds for genome-wide L only.** At
  coding sites the two are 1.24 bits apart (Evo2-7B 0.50, NT-2.5B 1.74 bits/nt); the genome-wide
  equality arises because single-sequence models earn their genome-wide L on repeats.
- **Law fit on the Evo2 ladder: not attempted, not identifiable.** One measured L value (two
  checkpoints at the same L). Rank order and per-bit returns within Evo2 cannot be computed from
  one rung. The size trend remains available only from released columns, without L:

| benchmark | model | source | n | auroc | lo | hi |
|---|---|---|---|---|---|---|
| ClinVar missense | Evo2-7B | released column | 50164 | 0.856 | 0.853 | 0.859 |
| ClinVar missense | Evo2-40B | released column | 50164 | 0.865 | 0.862 | 0.868 |
| ClinVar missense | Evo2-40B minus Evo2-7B | paired | 50164 | 0.009 | 0.007 | 0.011 |
| TraitGym Mendelian | Evo2-7B | released column | 3380 | 0.710 | 0.678 | 0.741 |
| TraitGym Mendelian | Evo2-40B | released column | 3380 | 0.850 | 0.824 | 0.873 |
| TraitGym Mendelian | Evo2-40B minus Evo2-7B | paired | 3380 | 0.140 | 0.114 | 0.170 |
| TraitGym complex | Evo2-7B | released column | 11400 | 0.506 | 0.487 | 0.523 |
| TraitGym complex | Evo2-40B | released column | 11400 | 0.516 | 0.498 | 0.534 |
| TraitGym complex | Evo2-40B minus Evo2-7B | paired | 11400 | 0.010 | -0.002 | 0.023 |
| Mendelian (main project scaling_ladder.csv) | Evo2-1B | main project (released TraitGym column) | 3380 | 0.598 |  |  |
| Mendelian (main project scaling_ladder.csv) | Evo2-7B | main project (released TraitGym column) | 3380 | 0.710 |  |  |
| Mendelian (main project scaling_ladder.csv) | Evo2-40B | main project (released TraitGym column) | 3380 | 0.850 |  |  |
| complex (main project scaling_ladder.csv) | Evo2-1B | main project (released TraitGym column) | 11400 | 0.499 |  |  |
| complex (main project scaling_ladder.csv) | Evo2-7B | main project (released TraitGym column) | 11400 | 0.506 |  |  |
| complex (main project scaling_ladder.csv) | Evo2-40B | main project (released TraitGym column) | 11400 | 0.516 |  |  |


**Pipeline check against the benchmark's released NT-2.5B column (same variants).**

| set | n | n_pos | auroc_ours | ours_lo | ours_hi | auroc_released | rel_lo | rel_hi | diff | d_lo | d_hi | spearman_ours_vs_released |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mendel | 3380 | 338 | 0.518 | 0.490 | 0.544 | 0.534 | 0.508 | 0.564 | -0.017 | -0.043 | 0.005 | 0.736 |
| clinvar | 6000 | 2650 | 0.542 | 0.527 | 0.556 | 0.596 | 0.581 | 0.611 | -0.054 | -0.067 | -0.042 | 0.642 |


Our Part A score for NT-2.5B is **materially lower than the released column on ClinVar** (0.542
versus 0.596 on the same 6,000 variants; −0.054 [−0.067, −0.042]) and slightly lower on Mendelian
(0.518 versus 0.534; −0.017 [−0.043, +0.005]). So the scoring was examined before concluding that
the family is at chance. Two protocol variables were tested on the same 6,000 ClinVar variants
with the same checkpoint:

| run | score | n | auroc | lo | hi | minus_released | d_lo | d_hi | spearman_with_released |
|---|---|---|---|---|---|---|---|---|---|
| nucleotide-transformer-2.5b-multi-species_ctx1002_f6 | marginalised base llr (Part A protocol) | 6000 | 0.542 | 0.529 | 0.556 | -0.054 | -0.066 | -0.042 | 0.642 |
| nucleotide-transformer-2.5b-multi-species_ctx1002_f6 | token-level 6-mer llr | 6000 | 0.585 | 0.571 | 0.598 | -0.012 | -0.019 | -0.005 | 0.878 |
| nucleotide-transformer-2.5b-multi-species_ctx1002_f6 | released NT_2.5B_MS column | 6000 | 0.596 | 0.584 | 0.609 | 0.000 | 0.000 | 0.000 | 1.000 |
| nucleotide-transformer-2.5b-multi-species_ctx5994_f1 | marginalised base llr (Part A protocol) | 5998 | 0.567 | 0.553 | 0.582 | -0.029 | -0.039 | -0.018 | 0.739 |
| nucleotide-transformer-2.5b-multi-species_ctx5994_f1 | token-level 6-mer llr | 5998 | 0.589 | 0.576 | 0.601 | -0.007 | -0.018 | 0.003 | 0.763 |
| nucleotide-transformer-2.5b-multi-species_ctx5994_f1 | released NT_2.5B_MS column | 5998 | 0.596 | 0.582 | 0.610 | 0.000 | 0.000 | 0.000 | 1.000 |


- **The cause is the base-level marginalisation, not a bug.** Part A masks the 6-mer that holds
  the site and marginalises the 4,096-way prediction to the four bases at that position. That
  hides the five neighbouring bases from the model as well. Scoring instead with the
  *token-level* llr — log p(alt 6-mer)/p(ref 6-mer), the five neighbours held at reference — on
  the same windows gives 0.585 [0.571, 0.598] (Spearman 0.88 with the released column) versus
  0.542 for the marginal.
- **Context length accounts for the rest.** With 5,994 bp of context and the token-level llr the
  released column is reproduced within noise: 0.589 versus 0.596 (−0.007 [−0.018, +0.003]).
- Consequence for Part A. The marginalised base distribution is the right object for L (it is the
  only per-nucleotide cross-entropy a 6-mer model offers, and it is what makes L comparable in
  bits/nt), but it under-states the capability E of 6-mer models. The NT ladder was therefore
  re-scored on the ClinVar subsample with the token-level llr (same 1,002-bp context, six frames),
  keeping L as defined:

| model | family | n_params | L | n | auroc_token_llr | tok_lo | tok_hi | auroc_marginal_llr | marg_lo | marg_hi | token_minus_marginal | d_lo | d_hi | E_token |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| nucleotide-transformer-v2-50m-multi-species | NT-v2 | 55904972 | 1.753 | 6000 | 0.516 | 0.502 | 0.532 | 0.488 | 0.472 | 0.503 | 0.028 | 0.015 | 0.041 | 0.484 |
| nucleotide-transformer-v2-100m-multi-species | NT-v2 | 97889132 | 1.697 | 6000 | 0.529 | 0.516 | 0.544 | 0.489 | 0.473 | 0.504 | 0.041 | 0.030 | 0.053 | 0.471 |
| nucleotide-transformer-v2-250m-multi-species | NT-v2 | 235120780 | 1.587 | 6000 | 0.553 | 0.539 | 0.567 | 0.506 | 0.490 | 0.520 | 0.047 | 0.035 | 0.060 | 0.447 |
| nucleotide-transformer-v2-500m-multi-species | NT-v2 | 498345436 | 1.548 | 6000 | 0.564 | 0.548 | 0.579 | 0.536 | 0.520 | 0.550 | 0.028 | 0.017 | 0.039 | 0.436 |
| nucleotide-transformer-500m-1000g | NT-v1 | 485699306 | 1.478 | 6000 | 0.535 | 0.521 | 0.550 | 0.492 | 0.477 | 0.507 | 0.044 | 0.032 | 0.055 | 0.465 |
| nucleotide-transformer-500m-human-ref | NT-v1 | 485699306 | 1.474 | 6000 | 0.526 | 0.511 | 0.540 | 0.484 | 0.470 | 0.498 | 0.042 | 0.030 | 0.054 | 0.474 |
| nucleotide-transformer-2.5b-multi-species | NT-v1 | 2547801226 | 1.383 | 6000 | 0.585 | 0.571 | 0.599 | 0.542 | 0.529 | 0.555 | 0.043 | 0.032 | 0.054 | 0.415 |


| group | n_models | L_min | L_max | E_min | E_max | spearman_L_E | exact_perm_p | rho_boot_lo | rho_boot_hi |
|---|---|---|---|---|---|---|---|---|---|
| NT-v2 (4 sizes) | 4 | 1.548 | 1.753 | 0.436 | 0.484 | 1.000 | 0.083 | 0.800 | 1.000 |
| NT multi-species (v2 + v1 2.5B; post hoc) | 5 | 1.383 | 1.753 | 0.415 | 0.484 | 1.000 | 0.017 | 0.900 | 1.000 |
| all NT checkpoints scored | 7 | 1.383 | 1.753 | 0.415 | 0.484 | 0.536 | 0.236 | 0.250 | 0.714 |


| group | n_points | sse_law | A | L_inf | alpha | B | L_inf_lo | L_inf_hi | alpha_lo | alpha_hi | frac_boot_at_bound | sse_line | line_slope_E_per_bit | sse_constant |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all NT checkpoints, token-level llr, ClinVar | 7 | 0.002 | 0.072 | 1.383 | 0.149 | 0.407 | 0.943 | 1.383 | 0.050 | 21.961 | 0.960 | 0.002 | 0.120 | 0.004 |


Reading: with the token-level llr **every NT checkpoint is above chance on ClinVar, and within the
multi-species checkpoints capability rises as L falls**: NT-v2 0.516 → 0.529 → 0.553 → 0.564
(50M → 500M; Spearman(L, E) = 1.0, exact p = 0.083, the minimum four points can give); adding
NT-2.5B multi-species (0.585) the five multi-species checkpoints are perfectly ordered (exact
p = 0.017; post hoc grouping, two architectures). The two human-only 500M checkpoints (0.526,
0.535) sit *below* NT-v2-250M although their L is lower (1.47 versus 1.59): over all seven NT
checkpoints Spearman(L, E) = 0.54, exact p = 0.24. The whole range is E = 0.415–0.484, i.e. AUROC
0.52–0.59 against GPN-MSA's 0.90 on the same variants. The law fit on the seven points is not
identifiable: L_inf sits on the search boundary in 96 % of bootstrap draws and α ranges over
0.05–22. HyenaDNA is single-nucleotide and unaffected.

**Mendelian and BRCA1 re-scored the same way (token-level llr, 5,994-bp context, one centred
frame), so the NT values on those axes are no longer lower bounds.** Seven NT checkpoints
(NT-2.5B-1000G was not run); `auroc_marginal_partA` is the Part A value for comparison. For
NT-2.5B the Mendelian value (0.541) reproduces the released column (0.534).

| benchmark | model | family | L | n | auroc_token_llr_6kb | lo | hi | auroc_marginal_partA | E_token |
|---|---|---|---|---|---|---|---|---|---|
| brca1 | nucleotide-transformer-v2-50m-multi-species | NT-v2 | 1.753 | 3893 | 0.474 | 0.453 | 0.497 | 0.460 | 0.526 |
| brca1 | nucleotide-transformer-v2-100m-multi-species | NT-v2 | 1.697 | 3893 | 0.523 | 0.499 | 0.544 | 0.462 | 0.477 |
| brca1 | nucleotide-transformer-v2-250m-multi-species | NT-v2 | 1.587 | 3893 | 0.546 | 0.523 | 0.570 | 0.479 | 0.454 |
| brca1 | nucleotide-transformer-v2-500m-multi-species | NT-v2 | 1.548 | 3893 | 0.567 | 0.545 | 0.589 | 0.490 | 0.433 |
| brca1 | nucleotide-transformer-500m-1000g | NT-v1 | 1.478 | 3893 | 0.469 | 0.449 | 0.489 | 0.451 | 0.531 |
| brca1 | nucleotide-transformer-500m-human-ref | NT-v1 | 1.474 | 3893 | 0.463 | 0.441 | 0.483 | 0.439 | 0.537 |
| brca1 | nucleotide-transformer-2.5b-multi-species | NT-v1 | 1.383 | 3893 | 0.525 | 0.506 | 0.542 | 0.483 | 0.475 |
| mendel | nucleotide-transformer-v2-50m-multi-species | NT-v2 | 1.753 | 3380 | 0.535 | 0.506 | 0.566 | 0.496 | 0.465 |
| mendel | nucleotide-transformer-v2-100m-multi-species | NT-v2 | 1.697 | 3380 | 0.522 | 0.492 | 0.551 | 0.504 | 0.478 |
| mendel | nucleotide-transformer-v2-250m-multi-species | NT-v2 | 1.587 | 3380 | 0.530 | 0.502 | 0.559 | 0.492 | 0.470 |
| mendel | nucleotide-transformer-v2-500m-multi-species | NT-v2 | 1.548 | 3380 | 0.598 | 0.566 | 0.628 | 0.519 | 0.402 |
| mendel | nucleotide-transformer-500m-1000g | NT-v1 | 1.478 | 3380 | 0.512 | 0.486 | 0.539 | 0.503 | 0.488 |
| mendel | nucleotide-transformer-500m-human-ref | NT-v1 | 1.474 | 3380 | 0.494 | 0.465 | 0.520 | 0.497 | 0.506 |
| mendel | nucleotide-transformer-2.5b-multi-species | NT-v1 | 1.383 | 3380 | 0.541 | 0.516 | 0.567 | 0.518 | 0.459 |


| benchmark | group | n_models | E_min | E_max | spearman_L_E | exact_perm_p | rho_boot_lo | rho_boot_hi |
|---|---|---|---|---|---|---|---|---|
| brca1 | NT-v2 (4 sizes) | 4 | 0.433 | 0.526 | 1.000 | 0.083 | 0.800 | 1.000 |
| brca1 | NT multi-species (v2 + v1 2.5B; post hoc) | 5 | 0.433 | 0.526 | 0.700 | 0.233 | 0.300 | 0.900 |
| brca1 | all NT checkpoints scored | 7 | 0.433 | 0.537 | -0.143 | 0.783 | -0.357 | 0.214 |
| mendel | NT-v2 (4 sizes) | 4 | 0.402 | 0.478 | 0.400 | 0.750 | 0.200 | 1.000 |
| mendel | NT multi-species (v2 + v1 2.5B; post hoc) | 5 | 0.402 | 0.478 | 0.600 | 0.350 | -0.200 | 0.900 |
| mendel | all NT checkpoints scored | 7 | 0.402 | 0.506 | -0.107 | 0.840 | -0.571 | 0.286 |


Reading: the fairer score lifts most checkpoints by 0.01–0.08 but **no NT checkpoint exceeds
AUROC 0.60 on either axis** (best: NT-v2-500M, 0.598 Mendelian, 0.567 BRCA1). On BRCA1 the four
NT-v2 sizes are perfectly ordered by L (0.474 → 0.523 → 0.546 → 0.567; Spearman 1.0, exact
p = 0.083, the minimum for four points); on Mendelian they are not (0.535, 0.522, 0.530, 0.598;
ρ = 0.4, p = 0.75). NT-2.5B, with the lowest L, is *below* NT-v2-500M on both (0.541, 0.525), so
the five multi-species checkpoints are not monotone here (ρ = 0.6–0.7, p ≥ 0.23), unlike on
ClinVar. The human-only 500M checkpoints are at or below chance (0.46–0.51) despite lower L than
any NT-v2; over all seven, Spearman(L, E) is −0.11 to −0.14 (p ≥ 0.78). The constraint axis uses
entropy, not an llr, and is unchanged.

### Verdict on the scaling law (DNA)

1. **Pseudo-perplexity does fall with scale inside every family.** NT-v2: 1.753 → 1.697 → 1.587 →
   1.548 bits/nt from 50M to 500M; NT-v1: 1.474–1.478 (500M) → 1.383 (2.5B multi-species);
   HyenaDNA: 1.719 (0.4M) → 1.548–1.570 (3.3–6.6M). Standard errors are ~0.02, so these steps are
   real. The upstream half of the hypothesis holds.
2. **Capability barely moves, because it is near the floor.** Under the Part A (marginalised)
   score every NT and HyenaDNA checkpoint has AUROC 0.44–0.54 on every axis and an entropy–phyloP
   correlation within ±0.04 of zero; with the fairer token-level llr the NT checkpoints reach
   0.52–0.59 on ClinVar (above). The spread of E across a family (0.004–0.06) is of the same order as the 95 %
   half-width of a single E (0.015–0.035). No family has six checkpoints; the only group that
   does (NT v1 + v2, same tokeniser, same L definition, seven checkpoints) gives rank correlations
   between L and E of 0.39 (Mendelian), 0.36 (ClinVar), 0.00 (BRCA1), 0.21 (constraint) with exact permutation p ≥ 0.40, and the four-parameter law
   there is **not identifiable**: the bootstrap intervals for α and L_inf run to the search bounds.
   The same holds for the token-level ClinVar ladder (seven points; L_inf on the boundary).
   **The power law E = A (L − L_inf)^α + B is not identifiable on these ladders; nothing here
   supports its form and nothing refutes it.**
3. **There is a small, monotone within-family relation among the multi-species NT checkpoints, on
   ClinVar.** Token-level AUROC 0.516 → 0.529 → 0.553 → 0.564 → 0.585 as L falls 1.753 → 1.383
   (five checkpoints, Spearman 1.0, exact p = 0.017, the smallest value five points can give; the
   grouping was chosen after seeing the data and spans two architectures). The marginalised score
   shows the same ordering on ClinVar (0.488 → 0.542; p = 0.017) and, not significantly, on BRCA1
   (ρ = 0.9, p = 0.083) and Mendelian (ρ = 0.6, p = 0.35). Re-scored at token level with 6-kb
   context, Mendelian and BRCA1 do **not** reproduce it across the five (ρ = 0.6 and 0.7,
   p = 0.35 and 0.23; NT-2.5B falls below NT-v2-500M), although NT-v2 alone is monotone on BRCA1
   (p = 0.083). The monotone relation is therefore a ClinVar result, not a general one. The slope is shallow: about 0.19 AUROC
   per bit, with the best checkpoint still at 0.585. The two human-only 500M checkpoints have
   lower L (1.47) than NT-v2-500M (1.55) and lower capability (0.526–0.535 versus 0.564): at equal
   tokeniser, **training corpus moves capability independently of L**. This is the caveat the OpenAI post itself makes (perplexity is
   not comparable across training mixtures).
4. **Across families the picture is a threshold, not a curve.** GPN-MSA (L 1.146, 86M parameters,
   alignment input) has E 0.10–0.14; every single-sequence checkpoint, at L 1.38–1.75 and up to
   2.5B parameters, has E 0.41–0.56 (token-level score included); Evo2-7B (L 1.364) sits between,
   at E 0.22–0.38. Descriptive rank correlation of L with E over all
   15 DNA checkpoints (different tokenisers, corpora and L definitions — not a test):
   0.70 (Mendelian, p = 0.004), 0.58 (ClinVar, p = 0.028), 0.55 (BRCA1, p = 0.037), 0.50 (constraint, p = 0.059); without GPN-MSA, 0.64 (p = 0.017), 0.48 (p = 0.084), 0.45 (p = 0.11), 0.38 (p = 0.17). A rank
   statistic cannot see the size of the gaps between GPN-MSA, the Evo2 pair and the twelve
   checkpoints at the floor, and the two Evo2 checkpoints are near-duplicates (so the p-values
   overstate the evidence); these numbers under-describe the plot; they are given for completeness, not as evidence. Parameter count does not order capability either (GPN-MSA is the
   second-smallest masked model and the only capable one). Evo2 (released columns) shows that
   an alignment-free family can climb with scale — Mendelian 0.598 → 0.710 → 0.850 from 1B to 40B,
   ClinVar 0.856 → 0.865 from 7B to 40B — which is the within-family ladder on which the law could
   be tested. L could be measured for the 7B rung only (1.364 bits/nt; 1B and 40B need FP8, above),
   and three points would not identify four parameters in any case.
5. GPN-Star (three checkpoints, one size, entropy as a proxy): mean entropy does not order
   capability consistently (lowest entropy M447 is best on Mendelian and complex traits, V100 is
   best on ClinVar). Three points; no conclusion.

**Not established:** any functional form; an L_inf; that the relation is causal rather than
confounded by corpus and conditioning information (alignment). **Established:** L decreases with
scale within family; capability on these benchmarks is small (AUROC ≤ 0.59) for every NT and HyenaDNA
checkpoint, intermediate for Evo2-7B (0.62–0.78 by our site-level score) at an L equal to
NT-2.5B's, and rises weakly but monotonically with falling L among the multi-species NT models; the
large step is between families; corpus and alignment input dominate L as
predictors of capability in the available models.

## 2b. Pre-specified analysis: pseudo-perplexity at functional sites

Plan: `scoped/PRESPEC.md`, committed with the site and variant tables (commit 4c00b21) before any
model was scored on the new sites. "Pre-specified" here means exactly that and no more: the plan
was written after the Part A results and after an exploratory observation (reproduced below), so
it is blind only with respect to the 24,000 new sites. Results against H1–H3 follow the plan's own
support/refutation rules; everything else in this section is labelled exploratory.

**The exploratory observation that motivated it** (post hoc, label-selected sites, *not* part of
the test; `exploratory_clinvar_site_L.csv`): at the positions of the 6,000 ClinVar-subsample
variants, mean −log2 p(ref) is 1.84–2.08 bits for every NT and HyenaDNA checkpoint (uniform =
2.0), 0.73 for Evo2-7B and 0.49 for GPN-MSA, although the same checkpoints reach 1.38–1.75
genome-wide.

| model | L_random_sites | L_clinvar_sites | L_clinvar_pathogenic_sites | L_clinvar_benign_sites | L_mendel_sites |
|---|---|---|---|---|---|
| gpn-msa-sapiens | 1.146 | 0.487 | 0.052 | 0.829 | 1.558 |
| evo2-7b | 1.364 | 0.733 | 0.329 | 1.051 | 1.870 |
| evo2-7b-base | 1.365 | 0.731 | 0.326 | 1.049 | 1.873 |
| nucleotide-transformer-2.5b-multi-species | 1.383 | 1.835 | 1.748 | 1.903 | 1.968 |
| nucleotide-transformer-500m-human-ref | 1.474 | 1.967 | 1.980 | 1.956 | 1.968 |
| nucleotide-transformer-500m-1000g | 1.478 | 1.978 | 1.986 | 1.972 | 1.973 |
| nucleotide-transformer-v2-500m-multi-species | 1.548 | 1.993 | 1.910 | 2.058 | 2.103 |
| hyenadna-small-32k-seqlen-hf | 1.548 | 2.060 | 2.048 | 2.069 | 1.974 |
| hyenadna-medium-450k-seqlen-hf | 1.551 | 2.072 | 2.060 | 2.082 | 1.976 |
| hyenadna-medium-160k-seqlen-hf | 1.566 | 2.069 | 2.055 | 2.080 | 1.978 |
| hyenadna-large-1m-seqlen-hf | 1.570 | 2.078 | 2.066 | 2.087 | 1.981 |
| nucleotide-transformer-v2-250m-multi-species | 1.587 | 1.966 | 1.958 | 1.972 | 2.035 |
| nucleotide-transformer-v2-100m-multi-species | 1.697 | 2.035 | 2.047 | 2.026 | 2.074 |
| hyenadna-tiny-1k-seqlen-hf | 1.719 | 2.062 | 2.047 | 2.074 | 1.966 |
| nucleotide-transformer-v2-50m-multi-species | 1.753 | 2.035 | 2.045 | 2.027 | 2.083 |


**Design (from PRESPEC).** Twelve site classes chosen from annotation only (GENCODE v46 MANE
Select, ENCODE cCREs, phyloP/phastCons, soft-masking), 2,000 sites each on the odd autosomes;
benchmark variant positions and the five SGE genes excluded. Capability is the model's own
zero-shot AUROC on the ClinVar subsample (2,841 variants) and TraitGym Mendelian (1,240) restricted
to the even autosomes and chrX, so L and capability share no site and no chromosome. Coding L =
mean of CDS codon positions 1 and 2; regulatory L = mean of promoter, 5′UTR and distal-enhancer
classes. NT capability is the token-level llr at 6-kb context; Evo2 capability is the site-level
next-nucleotide llr (a lower bound for the checkpoint, §2).

### L by site class (bits/nt; 2.00 = uniform)

![Perplexity by site class](figures/F1_perplexity_by_site_class.png)

| model | family | genome_wide_random | control_repeat | control_neutral | enhancer_dELS | utr3 | utr5 | promoter | cds3 | conserved_noncoding | cds1 | cds2 | splice_acceptor | splice_donor |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| nucleotide-transformer-v2-50m-multi-species | NT-v2 | 1.753 | 1.467 | 2.000 | 1.992 | 1.867 | 1.951 | 1.890 | 1.892 | 1.898 | 1.980 | 1.979 | 2.294 | 2.160 |
| nucleotide-transformer-v2-100m-multi-species | NT-v2 | 1.697 | 1.416 | 1.972 | 1.940 | 1.835 | 1.927 | 1.865 | 1.859 | 1.874 | 1.961 | 1.963 | 2.215 | 2.091 |
| nucleotide-transformer-v2-500m-multi-species | NT-v2 | 1.548 | 1.123 | 2.000 | 1.888 | 1.835 | 1.949 | 1.879 | 1.883 | 1.948 | 1.953 | 1.911 | 2.086 | 1.977 |
| hyenadna-tiny-1k-seqlen-hf | HyenaDNA | 1.719 | 1.557 | 1.890 | 1.863 | 1.804 | 1.874 | 1.867 | 1.868 | 1.831 | 1.922 | 1.926 | 1.888 | 2.063 |
| hyenadna-large-1m-seqlen-hf | HyenaDNA | 1.570 | 1.271 | 1.870 | 1.790 | 1.729 | 1.805 | 1.798 | 1.796 | 1.765 | 1.884 | 1.917 | 1.854 | 2.128 |
| hyenadna-medium-160k-seqlen-hf | HyenaDNA | 1.566 | 1.259 | 1.864 | 1.791 | 1.719 | 1.796 | 1.790 | 1.790 | 1.768 | 1.879 | 1.919 | 1.855 | 2.117 |
| hyenadna-medium-450k-seqlen-hf | HyenaDNA | 1.551 | 1.248 | 1.864 | 1.779 | 1.719 | 1.798 | 1.785 | 1.794 | 1.764 | 1.879 | 1.914 | 1.862 | 2.123 |
| nucleotide-transformer-500m-human-ref | NT-v1 | 1.474 | 1.043 | 1.894 | 1.780 | 1.724 | 1.833 | 1.816 | 1.808 | 1.825 | 1.897 | 1.893 | 2.101 | 2.036 |
| hyenadna-small-32k-seqlen-hf | HyenaDNA | 1.548 | 1.229 | 1.863 | 1.770 | 1.714 | 1.793 | 1.782 | 1.780 | 1.765 | 1.878 | 1.911 | 1.873 | 2.124 |
| nucleotide-transformer-v2-250m-multi-species | NT-v2 | 1.587 | 1.254 | 1.919 | 1.839 | 1.766 | 1.882 | 1.821 | 1.823 | 1.838 | 1.879 | 1.885 | 2.086 | 1.922 |
| nucleotide-transformer-500m-1000g | NT-v1 | 1.478 | 1.066 | 1.878 | 1.767 | 1.717 | 1.835 | 1.802 | 1.785 | 1.811 | 1.878 | 1.876 | 2.058 | 2.060 |
| nucleotide-transformer-2.5b-multi-species | NT-v1 | 1.383 | 0.910 | 1.843 | 1.674 | 1.676 | 1.803 | 1.746 | 1.726 | 1.776 | 1.739 | 1.744 | 1.717 | 1.364 |
| evo2-7b-base | Evo2 | 1.365 | 0.961 | 1.816 | 1.658 | 1.513 | 1.449 | 1.549 | 0.852 | 1.704 | 0.530 | 0.471 | 0.810 | 0.914 |
| gpn-msa-sapiens | GPN-MSA | 1.146 | 1.437 | 0.993 | 0.950 | 0.810 | 0.710 | 0.768 | 0.586 | 0.066 | 0.250 | 0.192 | 0.037 | 0.040 |


Entropy and top-1 accuracy for selected classes; token-level cross-entropy / 6 for the 6-mer models
(reported, not used for comparisons):

| model | H_cds1 | H_cds2 | H_cds3 | H_control_neutral | H_splice_donor | top1_cds1 | top1_cds2 | top1_cds3 | top1_control_neutral | top1_splice_donor |
|---|---|---|---|---|---|---|---|---|---|---|
| nucleotide-transformer-v2-50m-multi-species | 1.794 | 1.803 | 1.771 | 1.806 | 1.824 | 0.330 | 0.341 | 0.383 | 0.335 | 0.267 |
| nucleotide-transformer-v2-100m-multi-species | 1.805 | 1.819 | 1.778 | 1.813 | 1.831 | 0.334 | 0.335 | 0.381 | 0.338 | 0.288 |
| nucleotide-transformer-v2-500m-multi-species | 1.737 | 1.736 | 1.692 | 1.738 | 1.758 | 0.351 | 0.368 | 0.386 | 0.347 | 0.372 |
| hyenadna-tiny-1k-seqlen-hf | 1.969 | 1.970 | 1.965 | 1.954 | 1.974 | 0.359 | 0.346 | 0.415 | 0.360 | 0.115 |
| hyenadna-large-1m-seqlen-hf | 1.919 | 1.926 | 1.908 | 1.901 | 1.928 | 0.375 | 0.335 | 0.431 | 0.365 | 0.139 |
| hyenadna-medium-160k-seqlen-hf | 1.919 | 1.925 | 1.909 | 1.904 | 1.928 | 0.376 | 0.337 | 0.433 | 0.368 | 0.150 |
| hyenadna-medium-450k-seqlen-hf | 1.920 | 1.927 | 1.909 | 1.901 | 1.929 | 0.376 | 0.334 | 0.427 | 0.369 | 0.142 |
| nucleotide-transformer-500m-human-ref | 1.892 | 1.900 | 1.830 | 1.897 | 1.914 | 0.367 | 0.358 | 0.406 | 0.363 | 0.257 |
| hyenadna-small-32k-seqlen-hf | 1.917 | 1.926 | 1.898 | 1.901 | 1.924 | 0.373 | 0.348 | 0.434 | 0.371 | 0.152 |
| nucleotide-transformer-v2-250m-multi-species | 1.829 | 1.842 | 1.789 | 1.859 | 1.856 | 0.368 | 0.367 | 0.391 | 0.354 | 0.356 |
| nucleotide-transformer-500m-1000g | 1.904 | 1.908 | 1.836 | 1.892 | 1.923 | 0.384 | 0.370 | 0.426 | 0.359 | 0.229 |
| nucleotide-transformer-2.5b-multi-species | 1.796 | 1.770 | 1.743 | 1.826 | 1.717 | 0.455 | 0.436 | 0.453 | 0.391 | 0.686 |
| evo2-7b-base | 0.851 | 0.787 | 1.166 | 1.885 | 1.524 | 0.908 | 0.921 | 0.824 | 0.406 | 0.869 |
| gpn-msa-sapiens | 0.279 | 0.261 | 0.618 | 1.496 | 0.062 | 0.959 | 0.967 | 0.881 | 0.850 | 0.994 |


| model | control_repeat | control_neutral | enhancer_dELS | utr3 | utr5 | promoter | cds3 | conserved_noncoding | cds1 | cds2 | splice_acceptor | splice_donor |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| nucleotide-transformer-2.5b-multi-species | 0.773 | 1.799 | 1.591 | 1.631 | 1.722 | 1.664 | 1.637 | 1.844 | 1.622 | 1.626 | 1.543 | 1.375 |
| nucleotide-transformer-500m-1000g | 0.945 | 1.802 | 1.667 | 1.647 | 1.743 | 1.731 | 1.776 | 1.818 | 1.765 | 1.767 | 1.832 | 1.923 |
| nucleotide-transformer-500m-human-ref | 0.927 | 1.817 | 1.678 | 1.660 | 1.749 | 1.744 | 1.793 | 1.835 | 1.789 | 1.788 | 1.845 | 1.911 |
| nucleotide-transformer-v2-100m-multi-species | 1.294 | 1.904 | 1.846 | 1.781 | 1.849 | 1.815 | 1.877 | 1.920 | 1.869 | 1.872 | 1.905 | 1.966 |
| nucleotide-transformer-v2-250m-multi-species | 1.126 | 1.849 | 1.754 | 1.708 | 1.790 | 1.755 | 1.801 | 1.869 | 1.782 | 1.785 | 1.809 | 1.835 |
| nucleotide-transformer-v2-500m-multi-species | 1.002 | 1.972 | 1.803 | 1.790 | 1.863 | 1.826 | 1.835 | 1.996 | 1.833 | 1.819 | 1.893 | 1.884 |
| nucleotide-transformer-v2-50m-multi-species | 1.392 | 1.967 | 1.930 | 1.842 | 1.897 | 1.870 | 1.935 | 1.981 | 1.930 | 1.920 | 1.993 | 2.073 |


What the table shows (descriptive):
- **Genome-wide L of the single-sequence models is carried by repeats.** At soft-masked repeat
  sites L is 0.91–1.56 for NT and HyenaDNA; at non-repeat neutral sequence it is 1.84–2.00, and at
  coding positions 1–2 it is 1.74–1.98 — within 0.26 bits of a uniform guess for all twelve
  checkpoints. Their fall in genome-wide L with scale (Part A: 1.75 → 1.38) is mostly better
  prediction of repeats (NT-v2 50M → NT-2.5B: repeat L 1.47 → 0.91; coding L 1.98 → 1.74).
- **Evo2-7B and GPN-MSA have learned coding sequence.** Coding L 0.50 (Evo2-7B-base) and 0.22
  (GPN-MSA); splice dinucleotides 0.81–0.91 and 0.04. Evo2 shows the codon structure without an
  alignment: L 0.53 / 0.47 at codon positions 1 / 2 against 0.85 at position 3. At regulatory
  classes Evo2 is much weaker (1.45–1.66; neutral 1.82), GPN-MSA 0.71–0.95 (neutral 0.99).
- GPN-MSA is *worse* than every other model at repeats (1.44) and its neutral-control L is 0.99
  (the alignment predicts the reference base even where phyloP is flat); the `conserved_noncoding`
  value 0.07 is circular for it by construction.
- Several single-sequence models are worse than uniform at splice sites (L 2.04–2.29); NT-2.5B is
  the exception at donors (1.36).

### Summary per model, with held-out capability

| model | family | genome-wide L | coding L | regulatory L | neutral-control L | bits over uniform (coding) | bits over own neutral (coding) | bits over own neutral (regulatory) | ClinVar AUROC (held out) | status | Mendelian AUROC (held out) | status  |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| nucleotide-transformer-v2-50m-multi-species | NT-v2 | 1.753 [1.718, 1.789] | 1.979 [1.956, 2.004] | 1.945 [1.923, 1.967] | 2.000 | 0.021 | 0.021 [-0.020, 0.063] | 0.056 [0.017, 0.098] | 0.530 [0.508, 0.552] | at chance | 0.504 [0.456, 0.553] | at chance |
| nucleotide-transformer-v2-100m-multi-species | NT-v2 | 1.697 [1.664, 1.731] | 1.962 [1.938, 1.985] | 1.911 [1.891, 1.930] | 1.972 | 0.038 | 0.010 [-0.029, 0.049] | 0.061 [0.023, 0.101] | 0.557 [0.536, 0.579] | at chance | 0.482 [0.437, 0.526] | at chance |
| nucleotide-transformer-v2-500m-multi-species | NT-v2 | 1.548 [1.506, 1.590] | 1.932 [1.906, 1.959] | 1.906 [1.882, 1.928] | 2.000 | 0.068 | 0.068 [0.020, 0.117] | 0.094 [0.047, 0.140] | 0.670 [0.650, 0.691] | intermediate | 0.518 [0.474, 0.561] | at chance |
| hyenadna-tiny-1k-seqlen-hf | HyenaDNA | 1.719 [1.701, 1.737] | 1.924 [1.915, 1.932] | 1.868 [1.860, 1.876] | 1.890 | 0.076 | -0.034 [-0.049, -0.018] | 0.022 [0.007, 0.037] | 0.505 [0.484, 0.527] | at chance | 0.476 [0.426, 0.524] | at chance |
| hyenadna-large-1m-seqlen-hf | HyenaDNA | 1.570 [1.542, 1.599] | 1.900 [1.887, 1.914] | 1.798 [1.783, 1.812] | 1.870 | 0.100 | -0.031 [-0.055, -0.006] | 0.072 [0.046, 0.096] | 0.493 [0.472, 0.515] | at chance | 0.468 [0.421, 0.513] | at chance |
| hyenadna-medium-160k-seqlen-hf | HyenaDNA | 1.566 [1.537, 1.593] | 1.899 [1.885, 1.913] | 1.792 [1.778, 1.807] | 1.864 | 0.101 | -0.035 [-0.058, -0.009] | 0.072 [0.047, 0.097] | 0.497 [0.475, 0.519] | at chance | 0.469 [0.422, 0.513] | at chance |
| hyenadna-medium-450k-seqlen-hf | HyenaDNA | 1.551 [1.521, 1.580] | 1.896 [1.883, 1.910] | 1.788 [1.773, 1.802] | 1.864 | 0.104 | -0.032 [-0.057, -0.007] | 0.076 [0.052, 0.101] | 0.492 [0.470, 0.513] | at chance | 0.475 [0.428, 0.520] | at chance |
| nucleotide-transformer-500m-human-ref | NT-v1 | 1.474 [1.439, 1.507] | 1.895 [1.878, 1.911] | 1.810 [1.794, 1.827] | 1.894 | 0.105 | -0.000 [-0.029, 0.030] | 0.085 [0.057, 0.113] | 0.515 [0.494, 0.536] | at chance | 0.462 [0.416, 0.506] | at chance |
| hyenadna-small-32k-seqlen-hf | HyenaDNA | 1.548 [1.520, 1.579] | 1.894 [1.881, 1.908] | 1.782 [1.767, 1.796] | 1.863 | 0.106 | -0.031 [-0.056, -0.006] | 0.082 [0.057, 0.108] | 0.496 [0.475, 0.517] | at chance | 0.469 [0.423, 0.512] | at chance |
| nucleotide-transformer-v2-250m-multi-species | NT-v2 | 1.587 [1.551, 1.624] | 1.882 [1.860, 1.904] | 1.848 [1.830, 1.867] | 1.919 | 0.118 | 0.037 [0.003, 0.072] | 0.072 [0.039, 0.103] | 0.576 [0.556, 0.598] | at chance | 0.494 [0.452, 0.538] | at chance |
| nucleotide-transformer-500m-1000g | NT-v1 | 1.478 [1.444, 1.511] | 1.877 [1.861, 1.892] | 1.801 [1.784, 1.817] | 1.878 | 0.123 | 0.001 [-0.027, 0.030] | 0.077 [0.048, 0.106] | 0.524 [0.503, 0.545] | at chance | 0.485 [0.440, 0.529] | at chance |
| nucleotide-transformer-2.5b-multi-species | NT-v1 | 1.383 [1.341, 1.424] | 1.742 [1.720, 1.764] | 1.741 [1.722, 1.761] | 1.843 | 0.258 | 0.101 [0.065, 0.135] | 0.102 [0.066, 0.135] | 0.577 [0.558, 0.596] | at chance | 0.504 [0.462, 0.546] | at chance |
| evo2-7b-base | Evo2 | 1.365 [1.331, 1.400] | 0.501 [0.478, 0.522] | 1.552 [1.534, 1.571] | 1.816 | 1.499 | 1.315 [1.283, 1.347] | 0.264 [0.234, 0.293] | 0.771 [0.754, 0.787] | capable | 0.561 [0.514, 0.606] | at chance |
| gpn-msa-sapiens | GPN-MSA | 1.146 [1.113, 1.179] | 0.221 [0.197, 0.247] | 0.809 [0.785, 0.834] | 0.993 | 1.779 | 0.772 [0.731, 0.817] | 0.184 [0.139, 0.226] | 0.896 [0.885, 0.907] | capable | 0.876 [0.838, 0.910] | capable |


![Capability versus genome-wide and functional-site L](figures/F2_capability_vs_L.png)

### H1 — models at chance have functional-site L indistinguishable from their own neutral control

| summary | axis | model | auroc | status | L | dL_neutral [95% CI] | H1 |
|---|---|---|---|---|---|---|---|
| coding | clinvar | evo2-7b-base | 0.771 | capable | 0.501 | 1.315 [1.283, 1.347] | consistent |
| coding | clinvar | gpn-msa-sapiens | 0.896 | capable | 0.221 | 0.772 [0.731, 0.817] | consistent |
| coding | clinvar | hyenadna-large-1m-seqlen-hf | 0.493 | at chance | 1.900 | -0.031 [-0.055, -0.006] | consistent |
| coding | clinvar | hyenadna-medium-160k-seqlen-hf | 0.497 | at chance | 1.899 | -0.035 [-0.058, -0.009] | consistent |
| coding | clinvar | hyenadna-medium-450k-seqlen-hf | 0.492 | at chance | 1.896 | -0.032 [-0.057, -0.007] | consistent |
| coding | clinvar | hyenadna-small-32k-seqlen-hf | 0.496 | at chance | 1.894 | -0.031 [-0.056, -0.006] | consistent |
| coding | clinvar | hyenadna-tiny-1k-seqlen-hf | 0.505 | at chance | 1.924 | -0.034 [-0.049, -0.018] | consistent |
| coding | clinvar | nucleotide-transformer-2.5b-multi-species | 0.577 | at chance | 1.742 | 0.101 [0.065, 0.135] | neither (CI straddles the margin) |
| coding | clinvar | nucleotide-transformer-500m-1000g | 0.524 | at chance | 1.877 | 0.001 [-0.027, 0.030] | consistent |
| coding | clinvar | nucleotide-transformer-500m-human-ref | 0.515 | at chance | 1.895 | -0.000 [-0.029, 0.030] | consistent |
| coding | clinvar | nucleotide-transformer-v2-100m-multi-species | 0.557 | at chance | 1.962 | 0.010 [-0.029, 0.049] | consistent |
| coding | clinvar | nucleotide-transformer-v2-250m-multi-species | 0.576 | at chance | 1.882 | 0.037 [0.003, 0.072] | consistent |
| coding | clinvar | nucleotide-transformer-v2-500m-multi-species | 0.670 | intermediate | 1.932 | 0.068 [0.020, 0.117] | not covered by H1 |
| coding | clinvar | nucleotide-transformer-v2-50m-multi-species | 0.530 | at chance | 1.979 | 0.021 [-0.020, 0.063] | consistent |
| regulatory | mendel | evo2-7b-base | 0.561 | at chance | 1.552 | 0.264 [0.234, 0.293] | REFUTES |
| regulatory | mendel | gpn-msa-sapiens | 0.876 | capable | 0.809 | 0.184 [0.139, 0.226] | consistent |
| regulatory | mendel | hyenadna-large-1m-seqlen-hf | 0.468 | at chance | 1.798 | 0.072 [0.046, 0.096] | consistent |
| regulatory | mendel | hyenadna-medium-160k-seqlen-hf | 0.469 | at chance | 1.792 | 0.072 [0.047, 0.097] | consistent |
| regulatory | mendel | hyenadna-medium-450k-seqlen-hf | 0.475 | at chance | 1.788 | 0.076 [0.052, 0.101] | neither (CI straddles the margin) |
| regulatory | mendel | hyenadna-small-32k-seqlen-hf | 0.469 | at chance | 1.782 | 0.082 [0.057, 0.108] | neither (CI straddles the margin) |
| regulatory | mendel | hyenadna-tiny-1k-seqlen-hf | 0.476 | at chance | 1.868 | 0.022 [0.007, 0.037] | consistent |
| regulatory | mendel | nucleotide-transformer-2.5b-multi-species | 0.504 | at chance | 1.741 | 0.102 [0.066, 0.135] | neither (CI straddles the margin) |
| regulatory | mendel | nucleotide-transformer-500m-1000g | 0.485 | at chance | 1.801 | 0.077 [0.048, 0.106] | neither (CI straddles the margin) |
| regulatory | mendel | nucleotide-transformer-500m-human-ref | 0.462 | at chance | 1.810 | 0.085 [0.057, 0.113] | neither (CI straddles the margin) |
| regulatory | mendel | nucleotide-transformer-v2-100m-multi-species | 0.482 | at chance | 1.911 | 0.061 [0.023, 0.101] | neither (CI straddles the margin) |
| regulatory | mendel | nucleotide-transformer-v2-250m-multi-species | 0.494 | at chance | 1.848 | 0.072 [0.039, 0.103] | neither (CI straddles the margin) |
| regulatory | mendel | nucleotide-transformer-v2-500m-multi-species | 0.518 | at chance | 1.906 | 0.094 [0.047, 0.140] | neither (CI straddles the margin) |
| regulatory | mendel | nucleotide-transformer-v2-50m-multi-species | 0.504 | at chance | 1.945 | 0.056 [0.017, 0.098] | consistent |


- **Primary (coding L, ClinVar): supported with one unresolved model; no refutation.** All five
  HyenaDNA checkpoints and five of the six at-chance NT checkpoints have coding L within ±0.10
  bits of their own neutral-control L (differences −0.035 to +0.037). Both capable models are far
  above the margin: Evo2-7B-base 1.32 bits [1.28, 1.35], GPN-MSA 0.77 [0.73, 0.82]. NT-2.5B
  (AUROC 0.577, at chance by the 0.60 rule) gains 0.10 bits [0.07, 0.14] over its neutral control:
  its interval straddles the margin, so by the plan's rule it is neither support nor refutation.
  NT-v2-500M is *intermediate* (AUROC 0.670) and therefore outside H1; note that its marginalised
  coding L is 1.93, i.e. it ranks missense variants with a 6-mer token score while its
  per-nucleotide L is at the uniform level (see "limits" below).
- **Secondary (regulatory L, Mendelian): refuted as stated, by Evo2.** Evo2-7B-base gains 0.26
  bits [0.23, 0.29] over neutral at promoter/5′UTR/enhancer sites, yet its site-level score is at
  chance on held-out Mendelian variants (0.561 [0.514, 0.606]). Two caveats, both stated in the
  plan: that score is a lower bound (the released whole-window 7B column reaches 0.641
  [0.593, 0.688] on the same variants, still below "capable"), and 0.26 bits is small. Eight of
  the twelve NT/HyenaDNA checkpoints also gain 0.06–0.10 bits at regulatory sites with intervals
  that straddle the margin. So at regulatory sites "at chance" does **not** imply "nothing
  learned"; a few tenths of a bit of site-level information is not sufficient for variant ranking.

### H2 — capability is ordered by coding-site L and not by genome-wide L

| group | L_summary | axis | n_points | E range | rho functional-site L | rho genome-wide L | difference [95% CI] |
|---|---|---|---|---|---|---|---|
| across families: one unit per family (lowest coding-L checkpoint) | coding | clinvar | 5 | 0.104-0.504 | 1.00 (p=0.017) [0.70, 1.00] | 0.90 (p=0.083) [0.50, 0.90] | 0.100 [0.000, 0.400] |
| within NT-v2 | coding | clinvar | 4 | 0.330-0.470 | 0.80 (p=0.333) [0.40, 0.80] | 1.00 (p=0.083) [0.80, 1.00] | -0.200 [-0.600, 0.000] |
| within NT multi-species (post hoc grouping) | coding | clinvar | 5 | 0.330-0.470 | 0.70 (p=0.233) [0.30, 0.70] | 0.90 (p=0.083) [0.60, 0.90] | -0.200 [-0.500, 0.000] |
| within HyenaDNA (about 3 effective points) | coding | clinvar | 5 | 0.495-0.508 | -0.50 (p=0.450) [-1.00, 0.00] | -0.50 (p=0.450) [-1.00, 0.00] | 0.000 [-0.600, 0.800] |
| all checkpoints (DESCRIPTIVE ONLY; not independent) | coding | clinvar | 14 | 0.104-0.508 | 0.37 (p=0.191) [0.22, 0.47] | 0.45 (p=0.104) [0.26, 0.54] | -0.084 [-0.237, 0.127] |
| across families: one unit per family (lowest coding-L checkpoint) | regulatory | mendel | 5 | 0.124-0.531 | 0.90 (p=0.083) [0.60, 1.00] | 0.90 (p=0.083) [0.50, 1.00] | 0.000 [-0.100, 0.200] |
| within NT-v2 | regulatory | mendel | 4 | 0.482-0.518 | 0.00 (p=1.000) [-0.80, 0.80] | 0.40 (p=0.750) [-0.40, 1.00] | -0.400 [-1.000, 0.000] |
| within NT multi-species (post hoc grouping) | regulatory | mendel | 5 | 0.482-0.518 | -0.10 (p=0.950) [-0.80, 0.80] | 0.20 (p=0.783) [-0.40, 0.90] | -0.300 [-0.700, 0.000] |
| within HyenaDNA (about 3 effective points) | regulatory | mendel | 5 | 0.524-0.532 | -0.30 (p=0.683) [-0.90, 0.90] | -0.30 (p=0.683) [-0.90, 0.90] | 0.000 [-0.702, 0.700] |
| all checkpoints (DESCRIPTIVE ONLY; not independent) | regulatory | mendel | 14 | 0.124-0.538 | 0.11 (p=0.715) [-0.06, 0.46] | 0.31 (p=0.289) [0.06, 0.55] | -0.198 [-0.378, 0.097] |


- **Across families (five units, the pre-specified test): not supported as stated.** Coding L
  orders the five family representatives perfectly on ClinVar (Spearman 1.0, exact p = 0.017, the
  minimum five points can give) — but genome-wide L orders them almost as well (0.90, p = 0.083;
  one swap), and the bootstrap interval of the difference is [0.00, 0.40], which does not exclude
  zero. The plan required the difference to exclude zero; it does not. For the regulatory summary
  on Mendelian the two are identical (0.90 vs 0.90). **Five units cannot separate the two
  orderings by rank.**
- **Within family: not supported.** NT-v2 (four sizes): capability is ordered perfectly by
  genome-wide L (ρ = 1.0, p = 0.083) and less well by coding L (0.8, p = 0.33); the same for the
  five multi-species NT checkpoints (0.9 vs 0.7). HyenaDNA has no capability range (all at
  chance): not testable. Evo2: one independent checkpoint: not testable.
- **What the plot shows instead of what the ranks show.** F2 is three clusters, not a 14-point
  curve: a floor (twelve NT/HyenaDNA checkpoints, coding L 1.74–1.98, ClinVar AUROC 0.49–0.67),
  Evo2-7B (0.50; 0.771) and GPN-MSA (0.22; 0.896). The difference between the two L definitions is
  one of *magnitude*, which a rank statistic on five units does not see: genome-wide, Evo2-7B
  (1.365) and NT-2.5B (1.383) are 0.02 bits apart; at coding sites they are 1.24 bits apart
  (0.50 vs 1.74), and their capability differs by 0.19 AUROC. That statement is descriptive; with
  three clusters it rests on effectively three independent points.
- All-checkpoint correlations (14 points, not independent, descriptive): 0.37 for coding L and
  0.46 for genome-wide L on ClinVar — both weak, because twelve of the points are one cluster in
  which the ordering is noise or, for NT-v2, runs with genome-wide L.

### H3 — within Evo2, coding-site L falls and capability rises with size: NOT TESTED

Only one Evo2 size could be measured. `evo2_1b_base` was run with FP8 (Transformer Engine 2.12.0,
built in a separate environment) and **failed the pre-specified validity gate**: genome-wide L
1.682 [1.658, 1.705] (passes "clearly below 2.0"), but its Mendelian scores do not reproduce the
released 1B column — site-level AUROC 0.488 against the released 0.598, Spearman 0.35; and when
the released scoring definition itself was reproduced (whole-window log-likelihood difference,
8,192-nt window, both strands; 400 variants; a diagnostic added after the plan) the Spearman with
the released scores was still 0.31 (0.25 forward only). For comparison the 7B checkpoints reach
Spearman 0.73–0.75 with their released column even with the site-level definition. The 1B numbers
are therefore not reported as measurements (`results/gate_failed/`). 40B needs the same FP8 path,
which is not validated on this machine, so it was not attempted. Released capability columns,
on the same held-out variants, remain the only size ladder:

| model | source | axis | n | AUROC [95% CI] |
|---|---|---|---|---|
| evo2-7b-base | own site-level score (lower bound) | clinvar |  | 0.771 [0.754, 0.787] |
| evo2-7b-base | own site-level score (lower bound) | mendel |  | 0.561 [0.514, 0.606] |
| evo2-7b (released) | released column (whole-window likelihood) | mendel | 1240.000 | 0.641 [0.593, 0.688] |
| evo2-40b (released) | released column (whole-window likelihood) | mendel | 1240.000 | 0.824 [0.781, 0.861] |
| evo2-1b-base (released) | released column (whole-window likelihood) | mendel | 1240.000 | 0.563 [0.512, 0.613] |
| evo2-7b (released) | released column (whole-window likelihood) | clinvar | 2841.000 | 0.839 [0.824, 0.852] |
| evo2-40b (released) | released column (whole-window likelihood) | clinvar | 2841.000 | 0.863 [0.851, 0.876] |


![Evo2 ladder](figures/F4_evo2_ladder.png)

`evo2_7b` (1 Mb training context), scored on the reduced subset only as the plan's near-duplicate
check, agrees with `evo2_7b_base` on that subset:

| model | near-duplicate | coding L (reduced) | regulatory L (reduced) | neutral L | repeat L | ClinVar AUROC (reduced, n=800) | Mendelian AUROC (reduced, n=800) |
|---|---|---|---|---|---|---|---|
| evo2-7b-base | False | 0.439 [0.385, 0.497] | 1.578 [1.517, 1.640] | 1.856 | 0.954 | 0.776 [0.744, 0.807] | 0.585 [0.526, 0.643] |
| evo2-7b | True | 0.453 [0.397, 0.514] | 1.591 [1.532, 1.653] | 1.845 | 0.939 | 0.770 [0.738, 0.802] | 0.608 [0.546, 0.662] |


### Limits of this analysis

- **Marginalised L under-states 6-mer models.** NT-v2-500M reaches 0.670 on held-out ClinVar with
  the token-level 6-kb score while its marginalised coding L is 1.93 and its token cross-entropy
  / 6 is 1.83. For 6-mer masked models the per-nucleotide L (the only definition comparable in
  bits/nt across families) and the score that carries their capability are different objects; H1
  and H2 inherit this.
- Evo2 capability is a lower bound (site-level, 1,024-nt context); the comparison of Evo2 with
  other families on Mendelian depends on it.
- Every model has seen hg38; the chromosome split separates the two measurements, not training
  from test. Sites are sampled uniformly over positions, so long genes weigh more.
- `conserved_noncoding` and `control_neutral` are phyloP-defined: circular for GPN-MSA and for the
  constraint axis; the coding, splice, UTR, promoter and enhancer classes are not.
- Three clusters. No statement here is supported by more than three to five effectively
  independent points across families.

### Deviations from PRESPEC (also recorded in PRESPEC §10)

1. Evo2 1B failed the validity gate and 40B was not attempted; H3 is not tested. The plan allowed
   for this outcome.
2. One diagnostic not in the plan was run after the 1B gate failed (whole-window scoring on 400
   Mendelian variants). It is reported above and used only to interpret the failed gate.
3. The NT token-level ClinVar score is missing for 2 of the 2,841 held-out variants (window not
   scorable); they were given the median score and are counted in `n_missing`.
4. Three build-time fixes to the site script before the committed table was produced (a case
   bug that made the "not soft-masked" filter vacuous, an empty-class type error, and removal of
   positions qualifying for two classes); no site table from the faulty builds was scored.
5. `evo2_7b_base` was scored on the new sites in the same bf16 environment as its capability
   scores (the package's own fallback for 7B), not with FP8.

## 3. Part B — functional information versus the field-specific state of the art

### 3.0 Definitions, and what the background does

GPN-MSA (85.7 M parameters; released genome-wide scores) gives a distribution p over A, C, G, T at
every hg38 position. The four README quantities are `s_ref = −log2 p(ref)` and `H` (position-only),
`llr = log2 p(alt)/p(ref)` and `s_alt = s_ref − llr` (allele-aware). The PI's learned information
relative to a background p0, I(x) = log2 p(x)/p0(x), gives per variant

- `I_ref(p0) = log2 1/p0(ref) − s_ref`, `I_alt(p0) = log2 1/p0(alt) − s_alt`,
- `ΔI(p0) = I_alt − I_ref = llr − log2 p0(alt)/p0(ref)`, and the site's expected information
  `KL(p‖p0) = Σ p log2 p/p0`.

Three backgrounds were computed: **uniform** (2 bits), **genome-wide base composition** of hg38
(A 0.295, C 0.204, G 0.205, T 0.296; counted here over chr1–22, X, Y), and **local composition**
(±100 bp around the site, site excluded, +1 pseudocount).

- With the uniform background the four information quantities are exact affine maps of the README
  quantities (`I_ref = 2 − s_ref`, `I_alt = 2 − s_alt`, `ΔI = llr`, `KL = 2 − H`): same ranking, same
  AUROC/AUPRC/Spearman. They are therefore not listed twice.
- A non-uniform background changes a rank metric only through a term that depends on *which base*
  is the reference (genome) or on the flank (local). Measured effect: the allele-aware `ΔI` is
  unchanged (ClinVar 0.906 genome / 0.904 local versus 0.905 for llr), but the position-only
  `I_ref` gets **worse** (ClinVar 0.729 genome, 0.685 local, versus 0.872 for s_ref; Mendelian
  0.864 / 0.850 versus 0.898). At constrained sites s_ref is close to 0, so a base-dependent offset
  of ~0.5 bit reorders them by base identity (G/C versus A/T) rather than by constraint.
  **Conclusion: the uniform background, i.e. plain surprisal, is the defensible choice; composition
  backgrounds add nothing to the allele-aware score and damage the position-only one.**

Conventions for every table below: scores oriented so that higher = more damaging *before* any
label is seen (songlab prediction columns are "higher = more tolerated" and are negated;
AlphaMissense, REVEL, CADD raw, SpliceAI, Pangolin, phyloP are used as published); AUROC is
signed, never max(a, 1−a); intervals are 95 % block-bootstrap (1-Mb blocks genome-wide sets, 2-kb
exon blocks for SGE, elements for MPRA; 1,000 draws, 500 for the 50 k ClinVar table); paired
differences are computed on the variants where both scores exist, with shared draws. "s_alt − this"
is the paired difference (our allele-aware score minus the row's score); negative = we are worse.

### 3.1 Missense pathogenicity — ClinVar (AUROC). **Circular for several comparators.**

Set: `songlab/clinvar_vs_benign` (50,164 missense; 22,254 pathogenic). Comparator columns
AlphaMissense, CADD, ESM-1b, Evo2, GPN-Star, phyloP are the benchmark's released columns (reused);
REVEL v1.3 and AlphaMissense (Zenodo) were downloaded and joined here (the Zenodo AlphaMissense
join reproduces the released column exactly: same n, same AUROC). EVE: not obtained (see §7).


**ClinVar missense, all — AUROC** (positives up to 22254)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 50164 | 0.905 [0.899, 0.912] |  |  |
| llr (allele-aware) | ours | 50164 | 0.905 [0.899, 0.911] | +0.000 [+0.000, +0.001] | -0.034 [-0.036, -0.031] |
| s_ref (position-only) | ours | 50164 | 0.872 [0.865, 0.878] |  |  |
| H (position-only) | ours | 50164 | 0.868 [0.861, 0.875] |  |  |
| ΔI, genome background | ours | 50164 | 0.906 [0.899, 0.912] | -0.000 [-0.001, +0.000] | -0.034 [-0.037, -0.032] |
| ΔI, local background | ours | 50164 | 0.904 [0.898, 0.910] |  |  |
| I_ref, genome background | ours | 50164 | 0.729 [0.719, 0.738] | +0.177 [+0.166, +0.186] | +0.143 [+0.134, +0.150] |
| I_ref, local background | ours | 50164 | 0.685 [0.676, 0.692] |  |  |
| KL, genome background | ours | 50164 | 0.760 [0.750, 0.769] | +0.146 [+0.137, +0.154] | +0.112 [+0.105, +0.119] |
| KL, local background | ours | 50164 | 0.723 [0.714, 0.731] | +0.183 [+0.175, +0.191] | +0.149 [+0.142, +0.156] |
| AlphaMissense | comparator | 47783 | 0.955 [0.952, 0.959] | -0.048 [-0.053, -0.044] | -0.084 [-0.090, -0.079] |
| CADD | comparator | 50164 | 0.909 [0.904, 0.914] | -0.003 [-0.008, +0.001] | -0.037 [-0.042, -0.032] |
| ESM-1b | comparator | 48270 | 0.914 [0.909, 0.920] | -0.007 [-0.013, -0.001] | -0.042 [-0.049, -0.037] |
| Evo2_40B | comparator | 50164 | 0.865 [0.859, 0.872] | +0.040 [+0.035, +0.046] | +0.006 [+0.001, +0.013] |
| GPN-Star-V100 | comparator | 50164 | 0.925 [0.919, 0.931] | -0.020 [-0.022, -0.018] | -0.054 [-0.057, -0.051] |
| GPN-Star-M447 | comparator | 50164 | 0.907 [0.900, 0.914] | -0.002 [-0.005, +0.003] | -0.035 [-0.040, -0.031] |
| PhyloP-V100 | comparator | 50164 | 0.851 [0.844, 0.859] | +0.054 [+0.049, +0.059] | +0.020 [+0.016, +0.024] |
| PhyloP-M447 | comparator | 50164 | 0.825 [0.815, 0.834] | +0.081 [+0.074, +0.089] | +0.047 [+0.040, +0.053] |
| NT_2.5B_MS | comparator | 50164 | 0.603 [0.585, 0.620] | +0.303 [+0.286, +0.320] | +0.269 [+0.253, +0.285] |
| phyloP100 | comparator | 50164 | 0.851 [0.844, 0.859] | +0.054 [+0.049, +0.059] | +0.020 [+0.016, +0.024] |
| REVEL | comparator | 49585 | 0.959 [0.955, 0.963] | -0.054 [-0.060, -0.048] | -0.088 [-0.094, -0.082] |
| AlphaMissense_zenodo | comparator | 47783 | 0.955 [0.952, 0.959] | -0.048 [-0.053, -0.044] | -0.084 [-0.090, -0.079] |

**ClinVar missense, >=2 review stars — AUROC** (positives up to 4349)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 12336 | 0.920 [0.913, 0.928] |  |  |
| llr (allele-aware) | ours | 12336 | 0.921 [0.914, 0.928] | -0.001 [-0.001, +0.000] | -0.024 [-0.029, -0.020] |
| s_ref (position-only) | ours | 12336 | 0.897 [0.889, 0.904] |  |  |
| H (position-only) | ours | 12336 | 0.887 [0.878, 0.895] |  |  |
| ΔI, genome background | ours | 12336 | 0.925 [0.919, 0.932] | -0.005 [-0.006, -0.004] | -0.029 [-0.034, -0.025] |
| ΔI, local background | ours | 12336 | 0.918 [0.911, 0.926] |  |  |
| I_ref, genome background | ours | 12336 | 0.812 [0.799, 0.824] | +0.109 [+0.094, +0.122] | +0.085 [+0.072, +0.096] |
| I_ref, local background | ours | 12336 | 0.706 [0.693, 0.718] |  |  |
| KL, genome background | ours | 12336 | 0.824 [0.812, 0.836] | +0.096 [+0.083, +0.108] | +0.073 [+0.062, +0.083] |
| KL, local background | ours | 12336 | 0.731 [0.717, 0.742] | +0.190 [+0.178, +0.202] | +0.166 [+0.154, +0.178] |
| AlphaMissense | comparator | 11689 | 0.970 [0.967, 0.975] | -0.049 [-0.056, -0.043] | -0.074 [-0.081, -0.067] |
| CADD | comparator | 12336 | 0.942 [0.937, 0.948] | -0.022 [-0.029, -0.015] | -0.046 [-0.052, -0.040] |
| ESM-1b | comparator | 11835 | 0.935 [0.925, 0.944] | -0.013 [-0.023, -0.001] | -0.038 [-0.047, -0.026] |
| Evo2_40B | comparator | 12336 | 0.877 [0.868, 0.886] | +0.044 [+0.035, +0.053] | +0.020 [+0.011, +0.030] |
| GPN-Star-V100 | comparator | 12336 | 0.953 [0.948, 0.958] | -0.033 [-0.037, -0.029] | -0.057 [-0.062, -0.052] |
| GPN-Star-M447 | comparator | 12336 | 0.941 [0.934, 0.946] | -0.020 [-0.026, -0.015] | -0.044 [-0.050, -0.037] |
| PhyloP-V100 | comparator | 12336 | 0.872 [0.862, 0.882] | +0.048 [+0.040, +0.056] | +0.024 [+0.019, +0.031] |
| PhyloP-M447 | comparator | 12336 | 0.865 [0.855, 0.875] | +0.055 [+0.045, +0.063] | +0.031 [+0.023, +0.038] |
| NT_2.5B_MS | comparator | 12336 | 0.540 [0.516, 0.566] | +0.380 [+0.355, +0.403] | +0.356 [+0.332, +0.381] |
| phyloP100 | comparator | 12336 | 0.872 [0.862, 0.882] | +0.048 [+0.040, +0.056] | +0.024 [+0.019, +0.031] |
| REVEL | comparator | 12211 | 0.981 [0.976, 0.985] | -0.061 [-0.069, -0.052] | -0.084 [-0.093, -0.076] |
| AlphaMissense_zenodo | comparator | 11689 | 0.970 [0.967, 0.975] | -0.049 [-0.056, -0.043] | -0.074 [-0.081, -0.067] |


Reading: the allele-aware surprisal (0.905) equals CADD (0.909; difference −0.003, CI spans 0) and
ESM-1b (0.914), beats phyloP by 0.054, and is **0.048 below AlphaMissense and 0.054 below REVEL**
(0.049 / 0.061 on the ≥2-star subset). Circularity: REVEL is trained on HGMD disease variants;
AlphaMissense is calibrated on ClinVar and trained on population frequency, which also defines
this benchmark's benign class; CADD and GPN-MSA are not trained on clinical labels but both see
conservation, which ClinVar curation also uses. This table cannot rank methods fairly; §3.2 can.

### 3.2 Gene function disruption — saturation genome editing (label-independent; the fair test)

Set: BRCA1 (Findlay 2018), BAP1 (Waters 2024), RAD51C (Olvera-León 2024); 17,972 SNVs after
averaging replicates, loss of function defined inside each experiment (past the midpoint between
the median synonymous and median nonsense effect). **DDX3X is excluded** (its MaveDB score set is a
classifier posterior, not a measurement — audit finding). Metrics are computed within gene and
averaged over the three genes; 2-kb blocks resampled. CADD v1.7 by remote tabix; AlphaMissense and
REVEL from the downloaded files; SpliceAI/Pangolin shown for the non-coding subset.


**SGE all SNVs (3 genes, mean of genes) — AUROC** (positives up to 2586)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 17972 | 0.852 [0.835, 0.871] |  |  |
| llr (allele-aware) | ours | 17972 | 0.850 [0.831, 0.870] | +0.002 [-0.000, +0.005] | -0.047 [-0.061, -0.038] |
| s_ref (position-only) | ours | 17972 | 0.803 [0.777, 0.827] |  |  |
| H (position-only) | ours | 17972 | 0.808 [0.784, 0.831] |  |  |
| ΔI, genome background | ours | 17972 | 0.852 [0.834, 0.872] | -0.000 [-0.002, +0.003] | -0.049 [-0.063, -0.039] |
| ΔI, local background | ours | 17972 | 0.848 [0.830, 0.868] |  |  |
| I_ref, genome background | ours | 17972 | 0.687 [0.672, 0.710] | +0.165 [+0.147, +0.180] | +0.116 [+0.092, +0.131] |
| I_ref, local background | ours | 17972 | 0.624 [0.605, 0.645] |  |  |
| KL, genome background | ours | 17972 | 0.729 [0.714, 0.752] | +0.123 [+0.107, +0.136] | +0.074 [+0.052, +0.086] |
| KL, local background | ours | 17972 | 0.691 [0.673, 0.715] | +0.161 [+0.143, +0.179] | +0.111 [+0.094, +0.127] |
| phyloP100 | comparator | 17972 | 0.793 [0.772, 0.817] | +0.059 [+0.047, +0.073] | +0.010 [+0.000, +0.023] |
| CADD | comparator | 17972 | 0.881 [0.862, 0.901] | -0.029 [-0.051, -0.010] | -0.078 [-0.109, -0.056] |
| SpliceAI | comparator | 17972 | 0.626 [0.601, 0.663] | +0.226 [+0.180, +0.259] | +0.177 [+0.124, +0.212] |
| Pangolin | comparator | 17972 | 0.705 [0.682, 0.741] | +0.147 [+0.103, +0.181] | +0.098 [+0.046, +0.138] |

**SGE all SNVs (3 genes, mean of genes) — AUPRC** (positives up to 2586)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 17972 | 0.525 [0.466, 0.591] |  |  |
| llr (allele-aware) | ours | 17972 | 0.524 [0.463, 0.591] | +0.001 [+0.000, +0.003] | -0.072 [-0.082, -0.054] |
| s_ref (position-only) | ours | 17972 | 0.452 [0.395, 0.532] |  |  |
| H (position-only) | ours | 17972 | 0.455 [0.397, 0.534] |  |  |
| ΔI, genome background | ours | 17972 | 0.534 [0.480, 0.601] | -0.008 [-0.016, -0.003] | -0.082 [-0.095, -0.061] |
| ΔI, local background | ours | 17972 | 0.514 [0.452, 0.583] |  |  |
| I_ref, genome background | ours | 17972 | 0.350 [0.304, 0.410] | +0.176 [+0.143, +0.215] | +0.102 [+0.070, +0.144] |
| I_ref, local background | ours | 17972 | 0.230 [0.193, 0.279] |  |  |
| KL, genome background | ours | 17972 | 0.380 [0.336, 0.443] | +0.145 [+0.115, +0.179] | +0.072 [+0.043, +0.107] |
| KL, local background | ours | 17972 | 0.277 [0.236, 0.330] | +0.249 [+0.209, +0.287] | +0.175 [+0.139, +0.220] |
| phyloP100 | comparator | 17972 | 0.399 [0.348, 0.450] | +0.126 [+0.100, +0.164] | +0.053 [+0.031, +0.095] |
| CADD | comparator | 17972 | 0.678 [0.656, 0.707] | -0.152 [-0.215, -0.094] | -0.226 [-0.287, -0.159] |
| SpliceAI | comparator | 17972 | 0.340 [0.300, 0.400] | +0.185 [+0.135, +0.235] | +0.111 [+0.063, +0.167] |
| Pangolin | comparator | 17972 | 0.467 [0.421, 0.533] | +0.059 [-0.001, +0.117] | -0.015 [-0.070, +0.048] |

**SGE missense (3 genes, mean of genes) — AUROC** (positives up to 1334)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 9087 | 0.808 [0.754, 0.844] |  |  |
| llr (allele-aware) | ours | 9087 | 0.807 [0.750, 0.844] | +0.001 [-0.000, +0.005] | -0.051 [-0.085, -0.037] |
| s_ref (position-only) | ours | 9087 | 0.756 [0.693, 0.793] |  |  |
| H (position-only) | ours | 9087 | 0.759 [0.696, 0.796] |  |  |
| ΔI, genome background | ours | 9087 | 0.807 [0.750, 0.843] | +0.002 [-0.003, +0.007] | -0.051 [-0.089, -0.035] |
| ΔI, local background | ours | 9087 | 0.803 [0.748, 0.839] |  |  |
| I_ref, genome background | ours | 9087 | 0.619 [0.594, 0.648] | +0.189 [+0.145, +0.215] | +0.137 [+0.070, +0.162] |
| I_ref, local background | ours | 9087 | 0.546 [0.521, 0.568] |  |  |
| KL, genome background | ours | 9087 | 0.645 [0.617, 0.678] | +0.164 [+0.125, +0.187] | +0.112 [+0.050, +0.133] |
| KL, local background | ours | 9087 | 0.591 [0.558, 0.621] | +0.217 [+0.175, +0.250] | +0.165 [+0.114, +0.197] |
| phyloP100 | comparator | 9087 | 0.742 [0.687, 0.772] | +0.066 [+0.048, +0.095] | +0.014 [-0.005, +0.041] |
| CADD | comparator | 9087 | 0.855 [0.805, 0.873] | -0.046 [-0.074, -0.018] | -0.098 [-0.130, -0.073] |
| AlphaMissense | comparator | 9087 | 0.905 [0.825, 0.920] | -0.096 [-0.132, -0.033] | -0.148 [-0.183, -0.108] |
| REVEL | comparator | 9087 | 0.886 [0.804, 0.901] | -0.077 [-0.113, -0.007] | -0.130 [-0.166, -0.090] |

**SGE missense (3 genes, mean of genes) — AUPRC** (positives up to 1334)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 9087 | 0.441 [0.361, 0.521] |  |  |
| llr (allele-aware) | ours | 9087 | 0.440 [0.361, 0.520] | +0.000 [-0.001, +0.002] | -0.054 [-0.069, -0.027] |
| s_ref (position-only) | ours | 9087 | 0.387 [0.314, 0.474] |  |  |
| H (position-only) | ours | 9087 | 0.388 [0.316, 0.474] |  |  |
| ΔI, genome background | ours | 9087 | 0.442 [0.364, 0.523] | -0.001 [-0.008, +0.004] | -0.055 [-0.072, -0.029] |
| ΔI, local background | ours | 9087 | 0.429 [0.352, 0.510] |  |  |
| I_ref, genome background | ours | 9087 | 0.284 [0.230, 0.355] | +0.157 [+0.108, +0.195] | +0.102 [+0.060, +0.143] |
| I_ref, local background | ours | 9087 | 0.202 [0.158, 0.259] |  |  |
| KL, genome background | ours | 9087 | 0.305 [0.249, 0.375] | +0.136 [+0.093, +0.171] | +0.081 [+0.043, +0.122] |
| KL, local background | ours | 9087 | 0.227 [0.182, 0.286] | +0.214 [+0.154, +0.260] | +0.160 [+0.108, +0.216] |
| phyloP100 | comparator | 9087 | 0.361 [0.292, 0.417] | +0.080 [+0.052, +0.123] | +0.026 [+0.002, +0.085] |
| CADD | comparator | 9087 | 0.525 [0.424, 0.585] | -0.084 [-0.128, -0.033] | -0.138 [-0.177, -0.086] |
| AlphaMissense | comparator | 9087 | 0.670 [0.516, 0.741] | -0.229 [-0.276, -0.129] | -0.283 [-0.322, -0.180] |
| REVEL | comparator | 9087 | 0.636 [0.453, 0.686] | -0.195 [-0.244, -0.064] | -0.249 [-0.292, -0.118] |

**SGE missense, Spearman with measured effect — Spearman**

| score | kind | n | Spearman | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 9087 | 0.419 [0.332, 0.458] |  |  |
| llr (allele-aware) | ours | 9087 | 0.415 [0.327, 0.457] | +0.003 [-0.001, +0.008] | -0.080 [-0.096, -0.059] |
| s_ref (position-only) | ours | 9087 | 0.335 [0.252, 0.374] |  |  |
| H (position-only) | ours | 9087 | 0.341 [0.258, 0.380] |  |  |
| ΔI, genome background | ours | 9087 | 0.423 [0.337, 0.464] | -0.005 [-0.010, +0.001] | -0.088 [-0.106, -0.066] |
| ΔI, local background | ours | 9087 | 0.418 [0.329, 0.457] |  |  |
| I_ref, genome background | ours | 9087 | 0.221 [0.183, 0.249] | +0.198 [+0.117, +0.230] | +0.115 [+0.042, +0.146] |
| I_ref, local background | ours | 9087 | 0.087 [0.045, 0.125] |  |  |
| KL, genome background | ours | 9087 | 0.255 [0.217, 0.284] | +0.163 [+0.092, +0.196] | +0.080 [+0.014, +0.111] |
| KL, local background | ours | 9087 | 0.150 [0.095, 0.188] | +0.269 [+0.197, +0.315] | +0.186 [+0.127, +0.224] |
| phyloP100 | comparator | 9087 | 0.326 [0.243, 0.364] | +0.093 [+0.064, +0.119] | +0.009 [-0.005, +0.034] |
| CADD | comparator | 9087 | 0.443 [0.335, 0.496] | -0.025 [-0.062, +0.010] | -0.108 [-0.147, -0.070] |
| AlphaMissense | comparator | 9087 | 0.506 [0.390, 0.577] | -0.088 [-0.148, -0.053] | -0.171 [-0.234, -0.120] |
| REVEL | comparator | 9087 | 0.459 [0.327, 0.542] | -0.041 [-0.114, +0.006] | -0.124 [-0.200, -0.065] |

**SGE non-coding+splice (3 genes, mean of genes) — AUROC** (positives up to 708)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 5383 | 0.912 [0.890, 0.939] |  |  |
| llr (allele-aware) | ours | 5383 | 0.912 [0.890, 0.939] | +0.000 [-0.002, +0.003] | -0.012 [-0.021, -0.003] |
| s_ref (position-only) | ours | 5383 | 0.900 [0.874, 0.929] |  |  |
| H (position-only) | ours | 5383 | 0.903 [0.878, 0.931] |  |  |
| ΔI, genome background | ours | 5383 | 0.911 [0.888, 0.938] | +0.001 [-0.002, +0.004] | -0.011 [-0.020, -0.003] |
| ΔI, local background | ours | 5383 | 0.911 [0.888, 0.938] |  |  |
| I_ref, genome background | ours | 5383 | 0.780 [0.744, 0.818] | +0.132 [+0.108, +0.155] | +0.120 [+0.100, +0.136] |
| I_ref, local background | ours | 5383 | 0.743 [0.710, 0.784] |  |  |
| KL, genome background | ours | 5383 | 0.845 [0.810, 0.882] | +0.067 [+0.047, +0.087] | +0.054 [+0.038, +0.069] |
| KL, local background | ours | 5383 | 0.823 [0.789, 0.863] | +0.089 [+0.066, +0.109] | +0.076 [+0.056, +0.095] |
| phyloP100 | comparator | 5383 | 0.903 [0.884, 0.926] | +0.009 [-0.004, +0.023] | -0.003 [-0.018, +0.011] |
| CADD | comparator | 5383 | 0.890 [0.860, 0.931] | +0.022 [-0.001, +0.040] | +0.010 [-0.012, +0.025] |
| SpliceAI | comparator | 5383 | 0.800 [0.757, 0.845] | +0.112 [+0.073, +0.155] | +0.100 [+0.057, +0.144] |
| Pangolin | comparator | 5383 | 0.967 [0.956, 0.979] | -0.055 [-0.076, -0.032] | -0.067 [-0.092, -0.043] |

**SGE non-coding+splice (3 genes, mean of genes) — AUPRC** (positives up to 708)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 5383 | 0.737 [0.681, 0.815] |  |  |
| llr (allele-aware) | ours | 5383 | 0.738 [0.681, 0.817] | -0.001 [-0.002, +0.002] | +0.001 [-0.015, +0.021] |
| s_ref (position-only) | ours | 5383 | 0.739 [0.683, 0.812] |  |  |
| H (position-only) | ours | 5383 | 0.740 [0.685, 0.814] |  |  |
| ΔI, genome background | ours | 5383 | 0.738 [0.679, 0.816] | -0.001 [-0.007, +0.004] | +0.001 [-0.015, +0.018] |
| ΔI, local background | ours | 5383 | 0.735 [0.674, 0.815] |  |  |
| I_ref, genome background | ours | 5383 | 0.516 [0.484, 0.568] | +0.220 [+0.177, +0.270] | +0.222 [+0.188, +0.268] |
| I_ref, local background | ours | 5383 | 0.298 [0.258, 0.407] |  |  |
| KL, genome background | ours | 5383 | 0.581 [0.541, 0.644] | +0.156 [+0.118, +0.194] | +0.158 [+0.122, +0.194] |
| KL, local background | ours | 5383 | 0.424 [0.373, 0.539] | +0.313 [+0.226, +0.356] | +0.315 [+0.224, +0.362] |
| phyloP100 | comparator | 5383 | 0.731 [0.688, 0.804] | +0.006 [-0.034, +0.036] | +0.008 [-0.028, +0.038] |
| CADD | comparator | 5383 | 0.710 [0.659, 0.791] | +0.027 [-0.013, +0.068] | +0.029 [-0.013, +0.075] |
| SpliceAI | comparator | 5383 | 0.586 [0.518, 0.678] | +0.151 [+0.074, +0.217] | +0.152 [+0.077, +0.219] |
| Pangolin | comparator | 5383 | 0.831 [0.763, 0.901] | -0.094 [-0.145, -0.031] | -0.092 [-0.144, -0.037] |

**SGE missense, BAP1 — AUROC** (positives up to 377)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 4720 | 0.753 [0.645, 0.840] |  |  |
| llr (allele-aware) | ours | 4720 | 0.753 [0.646, 0.840] | +0.000 [-0.000, +0.010] | -0.050 [-0.115, -0.026] |
| s_ref (position-only) | ours | 4720 | 0.703 [0.551, 0.783] |  |  |
| H (position-only) | ours | 4720 | 0.704 [0.552, 0.784] | +0.050 [+0.026, +0.124] | -0.001 [-0.001, -0.000] |
| ΔI, genome background | ours | 4720 | 0.748 [0.640, 0.841] | +0.005 [+0.000, +0.012] | -0.045 [-0.113, -0.017] |
| ΔI, local background | ours | 4720 | 0.749 [0.641, 0.833] | +0.004 [+0.003, +0.007] | -0.046 [-0.119, -0.019] |
| I_ref, genome background | ours | 4720 | 0.567 [0.528, 0.609] | +0.186 [+0.107, +0.231] | +0.136 [-0.003, +0.186] |
| I_ref, local background | ours | 4720 | 0.547 [0.507, 0.573] | +0.206 [+0.132, +0.276] | +0.156 [+0.032, +0.235] |
| KL, genome background | ours | 4720 | 0.572 [0.527, 0.612] | +0.181 [+0.114, +0.228] | +0.131 [+0.002, +0.174] |
| KL, local background | ours | 4720 | 0.565 [0.512, 0.598] | +0.188 [+0.125, +0.251] | +0.138 [+0.006, +0.209] |
| phyloP100 | comparator | 4720 | 0.679 [0.559, 0.755] | +0.075 [+0.050, +0.131] | +0.024 [-0.017, +0.092] |
| CADD | comparator | 4720 | 0.865 [0.746, 0.900] | -0.112 [-0.156, -0.059] | -0.162 [-0.223, -0.103] |
| AlphaMissense | comparator | 4720 | 0.895 [0.697, 0.920] | -0.142 [-0.197, -0.021] | -0.192 [-0.257, -0.113] |
| REVEL | comparator | 4720 | 0.898 [0.664, 0.919] | -0.144 [-0.203, +0.012] | -0.195 [-0.265, -0.107] |

**SGE missense, BRCA1 — AUROC** (positives up to 486)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 2032 | 0.837 [0.793, 0.870] |  |  |
| llr (allele-aware) | ours | 2032 | 0.834 [0.789, 0.870] | +0.003 [-0.001, +0.007] | -0.051 [-0.068, -0.032] |
| s_ref (position-only) | ours | 2032 | 0.783 [0.741, 0.820] |  |  |
| H (position-only) | ours | 2032 | 0.787 [0.745, 0.825] | +0.049 [+0.031, +0.066] | -0.005 [-0.007, -0.003] |
| ΔI, genome background | ours | 2032 | 0.838 [0.796, 0.871] | -0.001 [-0.008, +0.005] | -0.055 [-0.073, -0.038] |
| ΔI, local background | ours | 2032 | 0.833 [0.790, 0.868] | +0.004 [-0.002, +0.011] | -0.050 [-0.065, -0.035] |
| I_ref, genome background | ours | 2032 | 0.660 [0.616, 0.706] | +0.176 [+0.134, +0.221] | +0.123 [+0.084, +0.160] |
| I_ref, local background | ours | 2032 | 0.548 [0.498, 0.611] | +0.289 [+0.247, +0.325] | +0.235 [+0.201, +0.265] |
| KL, genome background | ours | 2032 | 0.690 [0.644, 0.737] | +0.147 [+0.109, +0.188] | +0.093 [+0.062, +0.124] |
| KL, local background | ours | 2032 | 0.614 [0.554, 0.686] | +0.223 [+0.173, +0.268] | +0.169 [+0.127, +0.206] |
| phyloP100 | comparator | 2032 | 0.781 [0.745, 0.822] | +0.055 [+0.034, +0.077] | +0.001 [-0.015, +0.016] |
| CADD | comparator | 2032 | 0.813 [0.779, 0.848] | +0.023 [-0.005, +0.050] | -0.031 [-0.057, -0.009] |
| AlphaMissense | comparator | 2032 | 0.887 [0.847, 0.924] | -0.051 [-0.079, -0.026] | -0.105 [-0.143, -0.067] |
| REVEL | comparator | 2032 | 0.866 [0.832, 0.898] | -0.029 [-0.072, +0.002] | -0.083 [-0.127, -0.049] |

**SGE missense, RAD51C — AUROC** (positives up to 471)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 2335 | 0.836 [0.752, 0.890] |  |  |
| llr (allele-aware) | ours | 2335 | 0.834 [0.741, 0.891] | +0.001 [-0.002, +0.010] | -0.051 [-0.077, -0.020] |
| s_ref (position-only) | ours | 2335 | 0.783 [0.706, 0.848] |  |  |
| H (position-only) | ours | 2335 | 0.786 [0.714, 0.850] | +0.049 [+0.019, +0.075] | -0.003 [-0.010, -0.001] |
| ΔI, genome background | ours | 2335 | 0.835 [0.744, 0.889] | +0.001 [-0.006, +0.012] | -0.052 [-0.082, -0.018] |
| ΔI, local background | ours | 2335 | 0.829 [0.739, 0.883] | +0.007 [-0.000, +0.017] | -0.046 [-0.076, -0.013] |
| I_ref, genome background | ours | 2335 | 0.630 [0.593, 0.657] | +0.206 [+0.144, +0.255] | +0.153 [+0.098, +0.211] |
| I_ref, local background | ours | 2335 | 0.544 [0.512, 0.563] | +0.292 [+0.206, +0.355] | +0.239 [+0.164, +0.311] |
| KL, genome background | ours | 2335 | 0.672 [0.632, 0.711] | +0.163 [+0.110, +0.202] | +0.111 [+0.064, +0.158] |
| KL, local background | ours | 2335 | 0.595 [0.556, 0.630] | +0.240 [+0.164, +0.294] | +0.188 [+0.125, +0.242] |
| phyloP100 | comparator | 2335 | 0.767 [0.687, 0.829] | +0.068 [+0.022, +0.105] | +0.016 [-0.009, +0.049] |
| CADD | comparator | 2335 | 0.885 [0.854, 0.918] | -0.050 [-0.117, -0.010] | -0.102 [-0.157, -0.067] |
| AlphaMissense | comparator | 2335 | 0.931 [0.910, 0.951] | -0.096 [-0.168, -0.050] | -0.148 [-0.209, -0.095] |
| REVEL | comparator | 2335 | 0.894 [0.856, 0.924] | -0.058 [-0.139, -0.004] | -0.111 [-0.177, -0.057] |


Reading: on measured function the gap to the missense state of the art is **larger, not smaller**,
than on ClinVar: missense AUROC 0.808 versus AlphaMissense 0.905 (−0.096 [−0.132, −0.033]), REVEL
0.886 (−0.077 [−0.113, −0.007]) and CADD 0.855 (−0.046 [−0.074, −0.018]); Spearman with the measured
effect 0.419 versus 0.506 (AlphaMissense). Over all SNV classes CADD leads by 0.029. Against
conservation alone the model wins (+0.066 over phyloP on missense). Per gene the deficit is
smallest in BRCA1 (−0.051 vs AlphaMissense; +0.023 vs CADD, CI spans 0) and largest in BAP1.
Caveats: three genes, all tumour suppressors assayed by cell survival; REVEL (2016) predates all
three experiments, AlphaMissense (2023) predates BAP1 and RAD51C; none was trained on these scores.

### 3.3 Splicing (AUPRC and AUROC)

Two sets. (i) MFASS minigene assay (Cheung 2019; 27,733 exonic/intronic SNVs, 1,053 splice-disrupting; 27,687 with a GPN-MSA score);
(ii) the non-coding + canonical-splice-site SNVs of the three SGE genes (5,383 SNVs, 708 LoF),
which is measured in the endogenous locus. Comparators: SpliceAI (Ensembl release-110 precomputed,
masked, v1.3.1; local), Pangolin (third-party genome-wide precomputation, Zenodo 15649338; only the
needed genes fetched), MaxEntScan (as in the main project), CADD v1.7, phyloP.


**MFASS all SNVs — AUPRC** (positives up to 1053)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 27687 | 0.079 [0.070, 0.090] |  |  |
| llr (allele-aware) | ours | 27687 | 0.079 [0.069, 0.090] | +0.000 [-0.000, +0.001] | -0.002 [-0.007, +0.004] |
| s_ref (position-only) | ours | 27687 | 0.077 [0.068, 0.088] |  |  |
| H (position-only) | ours | 27687 | 0.077 [0.069, 0.088] |  |  |
| ΔI, genome background | ours | 27687 | 0.079 [0.070, 0.091] | -0.000 [-0.002, +0.001] | -0.002 [-0.008, +0.004] |
| ΔI, local background | ours | 27687 | 0.081 [0.071, 0.092] |  |  |
| I_ref, genome background | ours | 27687 | 0.065 [0.057, 0.074] | +0.014 [+0.007, +0.022] | +0.012 [+0.006, +0.020] |
| I_ref, local background | ours | 27687 | 0.057 [0.050, 0.065] |  |  |
| KL, genome background | ours | 27687 | 0.069 [0.061, 0.078] | +0.010 [+0.003, +0.018] | +0.008 [+0.002, +0.015] |
| KL, local background | ours | 27687 | 0.065 [0.057, 0.074] | +0.014 [+0.006, +0.024] | +0.012 [+0.004, +0.021] |
| SpliceAI | comparator | 27450 | 0.234 [0.204, 0.267] | -0.155 [-0.183, -0.125] | -0.157 [-0.185, -0.127] |
| MaxEntScan_loss | comparator | 27687 | 0.070 [0.062, 0.078] | +0.009 [+0.001, +0.019] | +0.007 [-0.001, +0.017] |
| neg_distance_to_splice_site | comparator | 27778 | 0.127 [0.111, 0.143] | -0.048 [-0.062, -0.034] (n=27687) | -0.050 [-0.064, -0.035] (n=27687) |
| phyloP100 | comparator | 27778 | 0.062 [0.056, 0.069] | +0.017 [+0.011, +0.025] (n=27687) | +0.015 [+0.010, +0.022] (n=27687) |
| CADD | comparator | 27687 | 0.126 [0.107, 0.148] | -0.047 [-0.067, -0.032] | -0.049 [-0.069, -0.032] |
| Pangolin | comparator | 27636 | 0.435 [0.397, 0.475] | -0.356 [-0.392, -0.323] | -0.358 [-0.394, -0.324] |

**MFASS all SNVs — AUROC** (positives up to 1053)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 27687 | 0.675 [0.656, 0.695] |  |  |
| llr (allele-aware) | ours | 27687 | 0.677 [0.659, 0.696] | -0.002 [-0.005, +0.002] | -0.005 [-0.012, +0.001] |
| s_ref (position-only) | ours | 27687 | 0.671 [0.654, 0.691] |  |  |
| H (position-only) | ours | 27687 | 0.679 [0.662, 0.699] |  |  |
| ΔI, genome background | ours | 27687 | 0.673 [0.655, 0.693] | +0.002 [-0.002, +0.006] | -0.001 [-0.008, +0.005] |
| ΔI, local background | ours | 27687 | 0.677 [0.658, 0.697] |  |  |
| I_ref, genome background | ours | 27687 | 0.628 [0.611, 0.646] | +0.047 [+0.034, +0.062] | +0.044 [+0.033, +0.055] |
| I_ref, local background | ours | 27687 | 0.629 [0.610, 0.647] |  |  |
| KL, genome background | ours | 27687 | 0.655 [0.639, 0.672] | +0.020 [+0.009, +0.031] | +0.016 [+0.005, +0.027] |
| KL, local background | ours | 27687 | 0.660 [0.642, 0.680] | +0.015 [+0.003, +0.026] | +0.012 [-0.000, +0.022] |
| SpliceAI | comparator | 27450 | 0.725 [0.704, 0.745] | -0.049 [-0.070, -0.024] | -0.052 [-0.075, -0.027] |
| MaxEntScan_loss | comparator | 27687 | 0.641 [0.622, 0.665] | +0.034 [+0.010, +0.056] | +0.030 [+0.006, +0.052] |
| neg_distance_to_splice_site | comparator | 27778 | 0.700 [0.678, 0.722] | -0.025 [-0.047, -0.003] (n=27687) | -0.028 [-0.050, -0.007] (n=27687) |
| phyloP100 | comparator | 27778 | 0.661 [0.645, 0.680] | +0.014 [+0.003, +0.024] (n=27687) | +0.010 [+0.000, +0.020] (n=27687) |
| CADD | comparator | 27687 | 0.696 [0.679, 0.713] | -0.021 [-0.034, -0.009] | -0.024 [-0.037, -0.012] |
| Pangolin | comparator | 27636 | 0.893 [0.878, 0.907] | -0.217 [-0.236, -0.197] | -0.221 [-0.239, -0.201] |

**MFASS non-canonical (intronic +/-2 removed) — AUPRC** (positives up to 874)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 27471 | 0.048 [0.042, 0.056] |  |  |
| llr (allele-aware) | ours | 27471 | 0.048 [0.042, 0.056] | +0.000 [-0.000, +0.001] | -0.004 [-0.007, -0.001] |
| s_ref (position-only) | ours | 27471 | 0.045 [0.039, 0.051] |  |  |
| H (position-only) | ours | 27471 | 0.045 [0.040, 0.052] |  |  |
| ΔI, genome background | ours | 27471 | 0.049 [0.042, 0.056] | -0.000 [-0.002, +0.001] | -0.004 [-0.008, -0.001] |
| ΔI, local background | ours | 27471 | 0.050 [0.043, 0.059] |  |  |
| I_ref, genome background | ours | 27471 | 0.042 [0.038, 0.049] | +0.006 [+0.002, +0.011] | +0.002 [-0.001, +0.006] |
| I_ref, local background | ours | 27471 | 0.044 [0.038, 0.051] |  |  |
| KL, genome background | ours | 27471 | 0.044 [0.039, 0.051] | +0.004 [+0.001, +0.009] | +0.000 [-0.002, +0.004] |
| KL, local background | ours | 27471 | 0.046 [0.040, 0.054] | +0.002 [-0.003, +0.008] | -0.002 [-0.006, +0.003] |
| SpliceAI | comparator | 27234 | 0.115 [0.098, 0.136] | -0.067 [-0.085, -0.051] | -0.071 [-0.089, -0.055] |
| MaxEntScan_loss | comparator | 27471 | 0.040 [0.036, 0.047] | +0.008 [+0.002, +0.014] | +0.004 [-0.001, +0.009] |
| neg_distance_to_splice_site | comparator | 27560 | 0.072 [0.062, 0.084] | -0.024 [-0.035, -0.014] (n=27471) | -0.028 [-0.039, -0.017] (n=27471) |
| phyloP100 | comparator | 27560 | 0.042 [0.037, 0.048] | +0.007 [+0.003, +0.012] (n=27471) | +0.003 [+0.001, +0.006] (n=27471) |
| CADD | comparator | 27471 | 0.068 [0.057, 0.084] | -0.020 [-0.033, -0.010] | -0.024 [-0.038, -0.014] |
| Pangolin | comparator | 27420 | 0.283 [0.250, 0.319] | -0.234 [-0.268, -0.202] | -0.238 [-0.272, -0.206] |

**MFASS non-canonical (intronic +/-2 removed) — AUROC** (positives up to 874)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 27471 | 0.625 [0.606, 0.644] |  |  |
| llr (allele-aware) | ours | 27471 | 0.627 [0.608, 0.646] | -0.002 [-0.006, +0.002] | -0.008 [-0.016, -0.001] |
| s_ref (position-only) | ours | 27471 | 0.619 [0.600, 0.637] |  |  |
| H (position-only) | ours | 27471 | 0.629 [0.610, 0.646] |  |  |
| ΔI, genome background | ours | 27471 | 0.623 [0.603, 0.641] | +0.003 [-0.002, +0.007] | -0.004 [-0.011, +0.004] |
| ΔI, local background | ours | 27471 | 0.627 [0.608, 0.646] |  |  |
| I_ref, genome background | ours | 27471 | 0.592 [0.574, 0.612] | +0.033 [+0.018, +0.049] | +0.027 [+0.015, +0.039] |
| I_ref, local background | ours | 27471 | 0.600 [0.579, 0.620] |  |  |
| KL, genome background | ours | 27471 | 0.616 [0.599, 0.635] | +0.009 [-0.003, +0.022] | +0.003 [-0.009, +0.015] |
| KL, local background | ours | 27471 | 0.624 [0.604, 0.643] | +0.002 [-0.011, +0.014] | -0.004 [-0.017, +0.007] |
| SpliceAI | comparator | 27234 | 0.694 [0.671, 0.715] | -0.068 [-0.094, -0.041] | -0.074 [-0.099, -0.047] |
| MaxEntScan_loss | comparator | 27471 | 0.581 [0.560, 0.603] | +0.044 [+0.018, +0.072] | +0.038 [+0.011, +0.065] |
| neg_distance_to_splice_site | comparator | 27560 | 0.643 [0.621, 0.665] | -0.017 [-0.044, +0.007] (n=27471) | -0.024 [-0.050, +0.002] (n=27471) |
| phyloP100 | comparator | 27560 | 0.615 [0.596, 0.635] | +0.011 [-0.002, +0.024] (n=27471) | +0.005 [-0.007, +0.016] (n=27471) |
| CADD | comparator | 27471 | 0.643 [0.625, 0.659] | -0.017 [-0.032, -0.002] | -0.024 [-0.039, -0.009] |
| Pangolin | comparator | 27420 | 0.872 [0.855, 0.888] | -0.245 [-0.269, -0.223] | -0.252 [-0.277, -0.228] |

**MFASS exonic — AUPRC** (positives up to 490)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 14108 | 0.039 [0.033, 0.047] |  |  |
| llr (allele-aware) | ours | 14108 | 0.039 [0.033, 0.047] | +0.000 [-0.000, +0.000] | -0.002 [-0.005, +0.003] |
| s_ref (position-only) | ours | 14108 | 0.037 [0.032, 0.045] |  |  |
| H (position-only) | ours | 14108 | 0.037 [0.032, 0.045] |  |  |
| ΔI, genome background | ours | 14108 | 0.040 [0.034, 0.048] | -0.001 [-0.002, +0.000] | -0.003 [-0.006, +0.002] |
| ΔI, local background | ours | 14108 | 0.041 [0.034, 0.049] |  |  |
| I_ref, genome background | ours | 14108 | 0.041 [0.035, 0.048] | -0.001 [-0.006, +0.004] | -0.003 [-0.007, +0.002] |
| I_ref, local background | ours | 14108 | 0.042 [0.034, 0.051] |  |  |
| KL, genome background | ours | 14108 | 0.040 [0.035, 0.047] | -0.001 [-0.005, +0.004] | -0.003 [-0.006, +0.002] |
| KL, local background | ours | 14108 | 0.041 [0.034, 0.051] | -0.002 [-0.009, +0.005] | -0.004 [-0.011, +0.003] |
| SpliceAI | comparator | 13973 | 0.100 [0.080, 0.124] | -0.061 [-0.085, -0.041] | -0.063 [-0.087, -0.042] |
| MaxEntScan_loss | comparator | 14108 | 0.041 [0.035, 0.050] | -0.002 [-0.009, +0.005] | -0.004 [-0.011, +0.002] |
| neg_distance_to_splice_site | comparator | 14156 | 0.072 [0.058, 0.091] | -0.033 [-0.050, -0.019] (n=14108) | -0.035 [-0.051, -0.020] (n=14108) |
| phyloP100 | comparator | 14156 | 0.036 [0.031, 0.041] | +0.004 [+0.000, +0.009] (n=14108) | +0.002 [-0.000, +0.008] (n=14108) |
| CADD | comparator | 14108 | 0.078 [0.060, 0.102] | -0.039 [-0.060, -0.023] | -0.041 [-0.063, -0.024] |
| Pangolin | comparator | 14075 | 0.262 [0.221, 0.310] | -0.223 [-0.267, -0.183] | -0.225 [-0.270, -0.184] |

**MFASS exonic — AUROC** (positives up to 490)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 14108 | 0.526 [0.499, 0.554] |  |  |
| llr (allele-aware) | ours | 14108 | 0.529 [0.503, 0.556] | -0.003 [-0.006, +0.001] | -0.004 [-0.015, +0.007] |
| s_ref (position-only) | ours | 14108 | 0.525 [0.499, 0.550] |  |  |
| H (position-only) | ours | 14108 | 0.524 [0.497, 0.550] |  |  |
| ΔI, genome background | ours | 14108 | 0.535 [0.508, 0.562] | -0.008 [-0.013, -0.003] | -0.010 [-0.022, +0.001] |
| ΔI, local background | ours | 14108 | 0.534 [0.506, 0.560] |  |  |
| I_ref, genome background | ours | 14108 | 0.553 [0.524, 0.581] | -0.027 [-0.049, -0.003] | -0.028 [-0.047, -0.009] |
| I_ref, local background | ours | 14108 | 0.545 [0.513, 0.575] |  |  |
| KL, genome background | ours | 14108 | 0.552 [0.523, 0.580] | -0.026 [-0.046, -0.005] | -0.027 [-0.043, -0.010] |
| KL, local background | ours | 14108 | 0.541 [0.510, 0.572] | -0.015 [-0.038, +0.008] | -0.016 [-0.035, +0.002] |
| SpliceAI | comparator | 13973 | 0.653 [0.624, 0.680] | -0.125 [-0.161, -0.087] | -0.126 [-0.163, -0.089] |
| MaxEntScan_loss | comparator | 14108 | 0.550 [0.524, 0.578] | -0.023 [-0.062, +0.013] | -0.025 [-0.064, +0.012] |
| neg_distance_to_splice_site | comparator | 14156 | 0.572 [0.540, 0.604] | -0.045 [-0.083, -0.009] (n=14108) | -0.046 [-0.083, -0.010] (n=14108) |
| phyloP100 | comparator | 14156 | 0.523 [0.497, 0.551] | +0.004 [-0.014, +0.022] (n=14108) | +0.003 [-0.011, +0.015] (n=14108) |
| CADD | comparator | 14108 | 0.564 [0.537, 0.592] | -0.038 [-0.058, -0.019] | -0.039 [-0.060, -0.019] |
| Pangolin | comparator | 14075 | 0.846 [0.822, 0.867] | -0.319 [-0.351, -0.286] | -0.321 [-0.355, -0.288] |


SGE non-coding + splice subset: see the last two blocks of the §3.2 table.

Reading: **not comparable to the splicing state of the art.**
- MFASS, all SNVs: AUPRC 0.079 (s_alt) versus Pangolin 0.435 (−0.356 [−0.392, −0.323]) and SpliceAI
  0.234 (−0.155 [−0.183, −0.125]); AUROC 0.675 versus 0.893 and 0.725. Even distance to the nearest
  splice site (AUPRC 0.127) and CADD (0.126) are ahead. The position-only and allele-aware
  quantities are indistinguishable here (0.077 / 0.079), and on exonic variants the model is at
  chance (AUROC 0.526) while Pangolin reaches 0.846: an exonic splice-disrupting variant sits at a
  site the alignment model sees as coding sequence, and neither the position term nor the allele
  term encodes splice-regulatory grammar.
- SGE non-coding + splice-site SNVs (endogenous locus): s_alt AUROC 0.912, level with CADD 0.890
  (+0.022 [−0.001, +0.040]), behind Pangolin 0.967 (−0.055 [−0.076, −0.032]), ahead of the masked
  SpliceAI scores 0.800. This set includes the canonical ±1/±2 sites, which are both conserved and
  damaging (the easy end of splicing for a conservation-like score); the subset was not split
  further.
- Caveats: Pangolin scores come from a third-party precomputation; SpliceAI scores are Ensembl's
  *masked* precomputed values (2 decimals; raw SpliceAI was not available, so SpliceAI may be
  under-stated); MFASS is a minigene assay with a 3.8 % positive rate.

### 3.4 Regulatory / non-coding

**TraitGym Mendelian (3,380 matched variants, 338 causal; OMIM-curated labels).** Comparator
columns are the released predictions of `songlab/omim_traitgym` (row-identical to the TraitGym
matched set): CADD, Enformer, Borzoi, AlphaGenome, GPN-Star, Evo2-40B and others. GPN-MSA values
are our own reconstruction from the genome-wide file (the released TraitGym GPN-MSA column has a
sign flip on chr9 and is not used). TraitGym's official metric is AUPRC; pooled AUPRC and AUROC
are both shown.


**tg_mendelian — AUROC** (positives up to 338)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 3380 | 0.907 [0.875, 0.929] |  |  |
| llr (allele-aware) | ours | 3380 | 0.905 [0.872, 0.927] | +0.003 [-0.006, +0.014] | -0.007 [-0.017, +0.001] |
| s_ref (position-only) | ours | 3380 | 0.898 [0.859, 0.924] |  |  |
| H (position-only) | ours | 3380 | 0.879 [0.834, 0.911] |  |  |
| ΔI, genome background | ours | 3380 | 0.904 [0.871, 0.928] | +0.004 [-0.006, +0.015] | -0.006 [-0.016, +0.001] |
| ΔI, local background | ours | 3380 | 0.904 [0.870, 0.927] |  |  |
| I_ref, genome background | ours | 3380 | 0.864 [0.826, 0.894] | +0.043 [+0.023, +0.065] | +0.033 [+0.022, +0.043] |
| I_ref, local background | ours | 3380 | 0.850 [0.820, 0.875] |  |  |
| KL, genome background | ours | 3380 | 0.858 [0.809, 0.891] | +0.050 [+0.033, +0.072] | +0.040 [+0.016, +0.062] |
| KL, local background | ours | 3380 | 0.865 [0.823, 0.893] | +0.043 [+0.025, +0.063] | +0.033 [+0.007, +0.053] |
| CADD | comparator | 3380 | 0.893 [0.855, 0.918] | +0.014 [-0.010, +0.042] | +0.004 [-0.024, +0.031] |
| Enformer | comparator | 3380 | 0.761 [0.695, 0.821] | +0.147 [+0.078, +0.215] | +0.137 [+0.058, +0.206] |
| Borzoi | comparator | 3380 | 0.767 [0.700, 0.828] | +0.140 [+0.065, +0.213] | +0.131 [+0.049, +0.212] |
| AlphaGenome | comparator | 3380 | 0.778 [0.709, 0.843] | +0.129 [+0.052, +0.201] | +0.119 [+0.035, +0.196] |
| GPN-Star-M447 | comparator | 3380 | 0.921 [0.877, 0.946] | -0.014 [-0.029, +0.006] | -0.024 [-0.044, -0.004] |
| GPN-Star-V100 | comparator | 3380 | 0.912 [0.876, 0.935] | -0.004 [-0.018, +0.009] | -0.014 [-0.028, -0.005] |
| GPN-Star-P243 | comparator | 3380 | 0.910 [0.874, 0.933] | -0.003 [-0.023, +0.019] | -0.013 [-0.037, +0.012] |
| Evo2_40B | comparator | 3380 | 0.850 [0.786, 0.895] | +0.058 [+0.003, +0.123] | +0.048 [-0.005, +0.111] |
| GPN-Promoter | comparator | 3380 | 0.716 [0.638, 0.787] | +0.191 [+0.128, +0.265] | +0.181 [+0.109, +0.258] |
| SpeciesLM_Metazoa | comparator | 3380 | 0.620 [0.564, 0.680] | +0.288 [+0.219, +0.350] | +0.278 [+0.209, +0.339] |
| NT_2.5B_MS | comparator | 3380 | 0.534 [0.500, 0.569] | +0.373 [+0.331, +0.411] | +0.363 [+0.319, +0.402] |
| PhyloP-M447 | comparator | 3379 | 0.849 [0.783, 0.888] | +0.059 [+0.035, +0.095] | +0.049 [+0.018, +0.083] |
| PhyloP-V100 | comparator | 3371 | 0.858 [0.811, 0.891] | +0.049 [+0.031, +0.076] | +0.040 [+0.014, +0.065] |
| PhastCons-P43 | comparator | 3378 | 0.859 [0.814, 0.889] | +0.048 [+0.018, +0.086] | +0.038 [+0.003, +0.076] |
| phyloP100 | comparator | 3371 | 0.858 [0.811, 0.891] | +0.049 [+0.031, +0.076] | +0.040 [+0.014, +0.065] |

**tg_mendelian — AUPRC** (positives up to 338)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 3380 | 0.692 [0.558, 0.778] |  |  |
| llr (allele-aware) | ours | 3380 | 0.688 [0.552, 0.774] | +0.004 [-0.004, +0.015] | +0.011 [-0.006, +0.033] |
| s_ref (position-only) | ours | 3380 | 0.699 [0.578, 0.779] |  |  |
| H (position-only) | ours | 3380 | 0.666 [0.535, 0.755] |  |  |
| ΔI, genome background | ours | 3380 | 0.681 [0.544, 0.768] | +0.011 [-0.002, +0.028] | +0.019 [-0.000, +0.043] |
| ΔI, local background | ours | 3380 | 0.692 [0.556, 0.777] |  |  |
| I_ref, genome background | ours | 3380 | 0.530 [0.386, 0.635] | +0.162 [+0.102, +0.225] | +0.169 [+0.118, +0.229] |
| I_ref, local background | ours | 3380 | 0.363 [0.262, 0.451] |  |  |
| KL, genome background | ours | 3380 | 0.535 [0.383, 0.641] | +0.157 [+0.111, +0.215] | +0.164 [+0.121, +0.221] |
| KL, local background | ours | 3380 | 0.462 [0.335, 0.562] | +0.230 [+0.168, +0.284] | +0.238 [+0.177, +0.288] |
| CADD | comparator | 3380 | 0.694 [0.570, 0.774] | -0.002 [-0.053, +0.047] | +0.005 [-0.037, +0.053] |
| Enformer | comparator | 3380 | 0.380 [0.262, 0.505] | +0.312 [+0.157, +0.443] | +0.320 [+0.166, +0.450] |
| Borzoi | comparator | 3380 | 0.411 [0.286, 0.533] | +0.281 [+0.122, +0.424] | +0.288 [+0.133, +0.430] |
| AlphaGenome | comparator | 3380 | 0.483 [0.322, 0.627] | +0.209 [+0.034, +0.384] | +0.216 [+0.042, +0.395] |
| GPN-Star-M447 | comparator | 3380 | 0.765 [0.648, 0.832] | -0.073 [-0.122, -0.033] | -0.065 [-0.110, -0.028] |
| GPN-Star-V100 | comparator | 3380 | 0.729 [0.609, 0.803] | -0.037 [-0.069, -0.012] | -0.030 [-0.054, -0.012] |
| GPN-Star-P243 | comparator | 3380 | 0.658 [0.524, 0.749] | +0.034 [-0.036, +0.105] | +0.041 [-0.024, +0.117] |
| Evo2_40B | comparator | 3380 | 0.534 [0.392, 0.648] | +0.158 [+0.039, +0.272] | +0.165 [+0.054, +0.278] |
| GPN-Promoter | comparator | 3380 | 0.415 [0.246, 0.553] | +0.277 [+0.156, +0.410] | +0.284 [+0.154, +0.424] |
| SpeciesLM_Metazoa | comparator | 3380 | 0.160 [0.103, 0.238] | +0.531 [+0.406, +0.620] | +0.539 [+0.420, +0.622] |
| NT_2.5B_MS | comparator | 3380 | 0.103 [0.070, 0.140] | +0.589 [+0.475, +0.657] | +0.597 [+0.496, +0.660] |
| PhyloP-M447 | comparator | 3379 | 0.673 [0.556, 0.749] | +0.019 [-0.031, +0.056] | +0.026 [-0.015, +0.059] |
| PhyloP-V100 | comparator | 3371 | 0.653 [0.502, 0.747] | +0.039 [-0.005, +0.086] | +0.047 [+0.006, +0.096] |
| PhastCons-P43 | comparator | 3378 | 0.497 [0.374, 0.602] | +0.195 [+0.122, +0.269] | +0.202 [+0.134, +0.277] |
| phyloP100 | comparator | 3371 | 0.653 [0.502, 0.747] | +0.039 [-0.005, +0.086] | +0.047 [+0.006, +0.096] |


**TraitGym complex traits (11,400 matched variants, 1,140 fine-mapped causal).** Comparators from
`songlab/ukb_finemapped_nc_traitgym`.


**tg_complex — AUROC** (positives up to 1140)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 11400 | 0.576 [0.556, 0.596] |  |  |
| llr (allele-aware) | ours | 11400 | 0.580 [0.560, 0.599] | -0.004 [-0.011, +0.004] | +0.006 [-0.000, +0.012] |
| s_ref (position-only) | ours | 11400 | 0.586 [0.566, 0.605] |  |  |
| H (position-only) | ours | 11400 | 0.624 [0.602, 0.645] |  |  |
| ΔI, genome background | ours | 11400 | 0.580 [0.560, 0.600] | -0.004 [-0.012, +0.005] | +0.006 [-0.001, +0.013] |
| ΔI, local background | ours | 11400 | 0.575 [0.555, 0.595] |  |  |
| I_ref, genome background | ours | 11400 | 0.581 [0.562, 0.601] | -0.006 [-0.019, +0.008] | +0.004 [+0.000, +0.009] |
| I_ref, local background | ours | 11400 | 0.575 [0.555, 0.594] |  |  |
| KL, genome background | ours | 11400 | 0.620 [0.598, 0.641] | -0.045 [-0.064, -0.024] | -0.035 [-0.055, -0.014] |
| KL, local background | ours | 11400 | 0.618 [0.597, 0.638] | -0.042 [-0.062, -0.021] | -0.032 [-0.054, -0.010] |
| CADD | comparator | 11400 | 0.615 [0.593, 0.636] | -0.039 [-0.060, -0.018] | -0.030 [-0.049, -0.009] |
| Enformer | comparator | 11400 | 0.647 [0.627, 0.666] | -0.071 [-0.096, -0.044] | -0.062 [-0.086, -0.036] |
| Borzoi | comparator | 11400 | 0.645 [0.626, 0.663] | -0.069 [-0.092, -0.043] | -0.059 [-0.084, -0.033] |
| AlphaGenome | comparator | 11400 | 0.661 [0.641, 0.680] | -0.085 [-0.109, -0.059] | -0.076 [-0.100, -0.049] |
| GPN-Star-M447 | comparator | 11400 | 0.643 [0.624, 0.663] | -0.067 [-0.090, -0.045] | -0.058 [-0.081, -0.036] |
| GPN-Star-V100 | comparator | 11400 | 0.614 [0.592, 0.632] | -0.038 [-0.058, -0.016] | -0.028 [-0.048, -0.007] |
| GPN-Star-P243 | comparator | 11400 | 0.631 [0.611, 0.650] | -0.055 [-0.077, -0.033] | -0.045 [-0.066, -0.022] |
| Evo2_40B | comparator | 11400 | 0.516 [0.496, 0.536] | +0.060 [+0.037, +0.084] | +0.069 [+0.047, +0.093] |
| GPN-Promoter | comparator | 11400 | 0.510 [0.492, 0.527] | +0.066 [+0.044, +0.091] | +0.076 [+0.053, +0.100] |
| SpeciesLM_Metazoa | comparator | 11400 | 0.495 [0.478, 0.513] | +0.080 [+0.058, +0.104] | +0.090 [+0.068, +0.114] |
| NT_2.5B_MS | comparator | 11400 | 0.484 [0.467, 0.500] | +0.092 [+0.070, +0.115] | +0.102 [+0.079, +0.126] |
| PhyloP-M447 | comparator | 11392 | 0.600 [0.578, 0.621] | -0.024 [-0.045, -0.001] | -0.015 [-0.036, +0.007] |
| PhyloP-V100 | comparator | 11344 | 0.583 [0.563, 0.603] | -0.007 [-0.026, +0.013] | +0.002 [-0.017, +0.023] |
| PhastCons-P43 | comparator | 11382 | 0.617 [0.596, 0.637] | -0.041 [-0.063, -0.019] | -0.031 [-0.053, -0.010] |
| phyloP100 | comparator | 11344 | 0.583 [0.563, 0.603] | -0.007 [-0.026, +0.013] | +0.002 [-0.017, +0.023] |

**tg_complex — AUPRC** (positives up to 1140)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 11400 | 0.191 [0.172, 0.216] |  |  |
| llr (allele-aware) | ours | 11400 | 0.195 [0.175, 0.220] | -0.004 [-0.009, +0.000] | +0.011 [+0.003, +0.019] |
| s_ref (position-only) | ours | 11400 | 0.206 [0.185, 0.232] |  |  |
| H (position-only) | ours | 11400 | 0.223 [0.199, 0.250] |  |  |
| ΔI, genome background | ours | 11400 | 0.197 [0.176, 0.222] | -0.006 [-0.011, -0.000] | +0.009 [+0.001, +0.018] |
| ΔI, local background | ours | 11400 | 0.194 [0.175, 0.219] |  |  |
| I_ref, genome background | ours | 11400 | 0.192 [0.172, 0.216] | -0.002 [-0.017, +0.013] | +0.013 [+0.001, +0.026] |
| I_ref, local background | ours | 11400 | 0.148 [0.135, 0.164] |  |  |
| KL, genome background | ours | 11400 | 0.211 [0.189, 0.236] | -0.020 [-0.035, -0.004] | -0.005 [-0.019, +0.009] |
| KL, local background | ours | 11400 | 0.180 [0.163, 0.202] | +0.010 [-0.007, +0.029] | +0.025 [+0.008, +0.045] |
| CADD | comparator | 11400 | 0.236 [0.211, 0.263] | -0.045 [-0.063, -0.028] | -0.030 [-0.047, -0.013] |
| Enformer | comparator | 11400 | 0.224 [0.202, 0.250] | -0.033 [-0.060, -0.005] | -0.018 [-0.046, +0.010] |
| Borzoi | comparator | 11400 | 0.217 [0.195, 0.241] | -0.026 [-0.053, +0.004] | -0.011 [-0.038, +0.019] |
| AlphaGenome | comparator | 11400 | 0.237 [0.211, 0.265] | -0.046 [-0.073, -0.016] | -0.031 [-0.056, -0.002] |
| GPN-Star-M447 | comparator | 11400 | 0.257 [0.229, 0.284] | -0.066 [-0.085, -0.047] | -0.051 [-0.070, -0.031] |
| GPN-Star-V100 | comparator | 11400 | 0.225 [0.200, 0.251] | -0.034 [-0.048, -0.019] | -0.019 [-0.034, -0.004] |
| GPN-Star-P243 | comparator | 11400 | 0.235 [0.211, 0.262] | -0.045 [-0.062, -0.027] | -0.029 [-0.047, -0.010] |
| Evo2_40B | comparator | 11400 | 0.126 [0.111, 0.147] | +0.064 [+0.047, +0.087] | +0.079 [+0.059, +0.101] |
| GPN-Promoter | comparator | 11400 | 0.104 [0.095, 0.115] | +0.086 [+0.067, +0.108] | +0.101 [+0.082, +0.126] |
| SpeciesLM_Metazoa | comparator | 11400 | 0.096 [0.089, 0.106] | +0.094 [+0.076, +0.116] | +0.109 [+0.090, +0.133] |
| NT_2.5B_MS | comparator | 11400 | 0.093 [0.086, 0.103] | +0.097 [+0.079, +0.119] | +0.113 [+0.093, +0.137] |
| PhyloP-M447 | comparator | 11392 | 0.214 [0.191, 0.240] | -0.024 [-0.038, -0.007] | -0.009 [-0.023, +0.007] |
| PhyloP-V100 | comparator | 11344 | 0.172 [0.154, 0.197] | +0.020 [+0.005, +0.034] | +0.034 [+0.021, +0.050] |
| PhastCons-P43 | comparator | 11382 | 0.225 [0.199, 0.250] | -0.034 [-0.051, -0.016] | -0.019 [-0.036, +0.000] |
| phyloP100 | comparator | 11344 | 0.172 [0.154, 0.197] | +0.020 [+0.005, +0.034] | +0.034 [+0.021, +0.050] |


**MPRA saturation mutagenesis (Kircher 2019; 29,444 SNVs in 21 elements).** Comparators available
with real files: CADD v1.7 (remote tabix), phyloP/phastCons. Enformer/Borzoi/Sei-type scores for
these variants are not distributed in any file we could obtain, and computing them is a model run
outside scope, so those cells are empty.


**MPRA pooled, functional (main-project label) — AUROC** (positives up to 4868)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 29444 | 0.569 [0.485, 0.647] |  |  |
| llr (allele-aware) | ours | 29444 | 0.574 [0.490, 0.652] | -0.005 [-0.011, -0.002] | +0.012 [+0.008, +0.017] |
| s_ref (position-only) | ours | 29444 | 0.586 [0.501, 0.663] |  |  |
| H (position-only) | ours | 29444 | 0.592 [0.501, 0.677] |  |  |
| ΔI, genome background | ours | 29444 | 0.576 [0.492, 0.653] | -0.007 [-0.018, +0.000] | +0.010 [+0.002, +0.018] |
| ΔI, local background | ours | 29444 | 0.573 [0.480, 0.656] |  |  |
| I_ref, genome background | ours | 29444 | 0.564 [0.490, 0.629] | +0.005 [-0.021, +0.027] | +0.022 [-0.001, +0.044] |
| I_ref, local background | ours | 29444 | 0.579 [0.507, 0.637] |  |  |
| KL, genome background | ours | 29444 | 0.581 [0.498, 0.658] | -0.012 [-0.022, -0.000] | +0.005 [-0.006, +0.020] |
| KL, local background | ours | 29444 | 0.597 [0.511, 0.672] | -0.028 [-0.053, -0.005] | -0.012 [-0.039, +0.013] |
| phyloP100 | comparator | 29444 | 0.557 [0.482, 0.626] | +0.012 [-0.011, +0.031] | +0.029 [+0.006, +0.049] |
| phastCons100 | comparator | 29444 | 0.574 [0.488, 0.656] | -0.005 [-0.027, +0.016] | +0.011 [-0.010, +0.037] |
| CADD | comparator | 29444 | 0.574 [0.486, 0.652] | -0.005 [-0.062, +0.045] | +0.012 [-0.043, +0.060] |

**MPRA pooled, functional (main-project label) — AUPRC** (positives up to 4868)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 29444 | 0.189 [0.112, 0.318] |  |  |
| llr (allele-aware) | ours | 29444 | 0.190 [0.113, 0.319] | -0.001 [-0.003, -0.000] | +0.008 [+0.004, +0.024] |
| s_ref (position-only) | ours | 29444 | 0.198 [0.118, 0.341] |  |  |
| H (position-only) | ours | 29444 | 0.200 [0.118, 0.343] |  |  |
| ΔI, genome background | ours | 29444 | 0.191 [0.113, 0.320] | -0.001 [-0.005, +0.001] | +0.008 [+0.004, +0.025] |
| ΔI, local background | ours | 29444 | 0.192 [0.115, 0.321] |  |  |
| I_ref, genome background | ours | 29444 | 0.190 [0.113, 0.309] | -0.000 [-0.011, +0.020] | +0.009 [-0.002, +0.047] |
| I_ref, local background | ours | 29444 | 0.201 [0.126, 0.296] |  |  |
| KL, genome background | ours | 29444 | 0.195 [0.115, 0.321] | -0.006 [-0.014, +0.005] | +0.003 [-0.003, +0.031] |
| KL, local background | ours | 29444 | 0.215 [0.133, 0.330] | -0.026 [-0.038, -0.003] | -0.017 [-0.030, +0.022] |
| phyloP100 | comparator | 29444 | 0.185 [0.114, 0.305] | +0.004 [-0.005, +0.021] | +0.013 [+0.003, +0.043] |
| phastCons100 | comparator | 29444 | 0.198 [0.118, 0.323] | -0.008 [-0.021, +0.008] | +0.001 [-0.010, +0.026] |
| CADD | comparator | 29444 | 0.190 [0.113, 0.339] | -0.001 [-0.064, +0.023] | +0.008 [-0.052, +0.039] |

**MPRA per-element mean Spearman with |effect| — Spearman**

| score | kind | n | Spearman | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 29444 | 0.160 [0.109, 0.206] |  |  |
| llr (allele-aware) | ours | 29444 | 0.145 [0.092, 0.192] | +0.015 [+0.008, +0.022] | -0.033 [-0.040, -0.025] |
| s_ref (position-only) | ours | 29444 | 0.112 [0.054, 0.163] |  |  |
| H (position-only) | ours | 29444 | 0.122 [0.061, 0.175] |  |  |
| ΔI, genome background | ours | 29444 | 0.127 [0.074, 0.175] | +0.033 [+0.022, +0.043] | -0.015 [-0.025, -0.005] |
| ΔI, local background | ours | 29444 | 0.147 [0.094, 0.195] |  |  |
| I_ref, genome background | ours | 29444 | 0.104 [0.058, 0.145] | +0.056 [+0.039, +0.073] | +0.008 [-0.010, +0.025] |
| I_ref, local background | ours | 29444 | 0.086 [0.042, 0.126] |  |  |
| KL, genome background | ours | 29444 | 0.116 [0.063, 0.162] | +0.044 [+0.030, +0.057] | -0.004 [-0.019, +0.011] |
| KL, local background | ours | 29444 | 0.108 [0.055, 0.154] | +0.052 [+0.037, +0.066] | +0.004 [-0.011, +0.018] |
| phyloP100 | comparator | 29444 | 0.097 [0.046, 0.143] | +0.063 [+0.046, +0.080] | +0.015 [+0.001, +0.031] |
| phastCons100 | comparator | 29444 | 0.118 [0.060, 0.169] | +0.042 [+0.028, +0.058] | -0.005 [-0.018, +0.006] |
| CADD | comparator | 29444 | 0.125 [0.064, 0.179] | +0.035 [+0.013, +0.058] | -0.013 [-0.030, +0.007] |


**Fine-mapped eQTL (eQTL Catalogue r7 GTEx; 884 PIP > 0.9 versus 7,956 locally matched controls).**
Comparators: CADD v1.7, phyloP. No precomputed Enformer/Borzoi/AlphaGenome column exists for this
project-specific matched set; cells left empty.


**fine-mapped eQTL (PIP>0.9 vs locally matched) — AUROC** (positives up to 884)

| score | kind | n | AUROC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 8840 | 0.540 [0.518, 0.562] |  |  |
| llr (allele-aware) | ours | 8840 | 0.543 [0.520, 0.566] | -0.002 [-0.012, +0.006] | +0.002 [-0.006, +0.010] |
| s_ref (position-only) | ours | 8840 | 0.545 [0.522, 0.566] |  |  |
| H (position-only) | ours | 8840 | 0.547 [0.527, 0.567] |  |  |
| ΔI, genome background | ours | 8840 | 0.546 [0.524, 0.569] | -0.006 [-0.016, +0.004] | -0.002 [-0.010, +0.007] |
| ΔI, local background | ours | 8840 | 0.539 [0.516, 0.562] |  |  |
| I_ref, genome background | ours | 8840 | 0.548 [0.525, 0.568] | -0.007 [-0.023, +0.010] | -0.003 [-0.007, +0.002] |
| I_ref, local background | ours | 8840 | 0.534 [0.512, 0.555] |  |  |
| KL, genome background | ours | 8840 | 0.553 [0.533, 0.573] | -0.013 [-0.038, +0.012] | -0.008 [-0.030, +0.016] |
| KL, local background | ours | 8840 | 0.537 [0.519, 0.555] | +0.003 [-0.020, +0.028] | +0.008 [-0.015, +0.032] |
| phyloP100 | comparator | 8731 | 0.531 [0.510, 0.551] | +0.009 [-0.017, +0.031] | +0.014 [-0.008, +0.037] |
| CADD | comparator | 8840 | 0.565 [0.545, 0.585] | -0.025 [-0.050, +0.000] | -0.020 [-0.043, +0.003] |

**fine-mapped eQTL (PIP>0.9 vs locally matched) — AUPRC** (positives up to 884)

| score | kind | n | AUPRC | s_alt − this (95% CI) | s_ref − this (95% CI) |
|---|---|---|---|---|---|
| s_alt (allele-aware) | ours | 8840 | 0.134 [0.121, 0.150] |  |  |
| llr (allele-aware) | ours | 8840 | 0.139 [0.125, 0.156] | -0.005 [-0.009, -0.001] | +0.004 [-0.002, +0.009] |
| s_ref (position-only) | ours | 8840 | 0.142 [0.128, 0.159] |  |  |
| H (position-only) | ours | 8840 | 0.140 [0.127, 0.158] |  |  |
| ΔI, genome background | ours | 8840 | 0.141 [0.128, 0.158] | -0.007 [-0.012, -0.002] | +0.001 [-0.005, +0.006] |
| ΔI, local background | ours | 8840 | 0.135 [0.122, 0.151] |  |  |
| I_ref, genome background | ours | 8840 | 0.139 [0.126, 0.156] | -0.005 [-0.016, +0.005] | +0.003 [-0.005, +0.011] |
| I_ref, local background | ours | 8840 | 0.114 [0.106, 0.124] |  |  |
| KL, genome background | ours | 8840 | 0.140 [0.127, 0.157] | -0.007 [-0.020, +0.005] | +0.002 [-0.010, +0.014] |
| KL, local background | ours | 8840 | 0.120 [0.111, 0.131] | +0.014 [+0.003, +0.027] | +0.023 [+0.010, +0.036] |
| phyloP100 | comparator | 8731 | 0.127 [0.116, 0.141] | +0.007 [-0.005, +0.018] | +0.016 [+0.004, +0.028] |
| CADD | comparator | 8840 | 0.159 [0.143, 0.179] | -0.025 [-0.042, -0.011] | -0.017 [-0.032, -0.002] |


Reading (regulatory):
- *Mendelian*: comparable to or better than every published comparator except the same group's
  newer model. s_alt 0.907 versus CADD 0.893 (+0.014 [−0.010, +0.042]); +0.13 to +0.15 over
  Enformer / Borzoi / AlphaGenome (0.76–0.78); GPN-Star-M447 leads by 0.014 AUROC (CI spans 0) and
  by 0.073 AUPRC (CI excludes 0). The position-only s_ref alone is 0.898.
- *Complex traits*: not comparable. s_alt 0.576 versus AlphaGenome 0.661 (−0.085 [−0.109, −0.059]),
  Enformer 0.647, Borzoi 0.645, GPN-Star-M447 0.643, CADD 0.615. The position-only entropy H
  (0.624) is the best of our quantities and is within 0.04 of the leader; here the allele term
  *hurts*.
- *MPRA*: every score is weak (pooled AUROC 0.56–0.59, intervals include 0.5 for most). Within
  elements s_alt has the highest mean Spearman (0.160 versus CADD 0.125, +0.035 [+0.013, +0.058]);
  the sequence-to-activity models that lead this benchmark in the literature could not be put in
  the table.
- *eQTL*: weak for all (s_alt 0.540, CADD 0.565; −0.025 [−0.050, 0.000]).

### 3.5 Evolutionary constraint

Spearman correlation of the position-only quantities (sign: −H, −s_ref, so positive means
"predictable = conserved") with phyloP / phastCons 100-way, on the 3,000 fixed random hg38 sites
and on each benchmark's sites; every Part A checkpoint included. The main project's window analysis
(`results/window_conservation*.csv`, script 38) is reused unchanged and not repeated here.

| sites | model | n | Spearman(−H, phyloP100) [95% CI] | Spearman(−H, phastCons100) [95% CI] |
|---|---|---|---|---|
| 3,000 random hg38 sites | evo2-7b-base | 2898 | 0.054 [0.016, 0.087] | 0.304 [0.268, 0.339] |
| 3,000 random hg38 sites | evo2-7b | 2898 | 0.053 [0.018, 0.086] | 0.298 [0.261, 0.331] |
| 3,000 random hg38 sites | gpn-msa-sapiens | 2898 | 0.381 [0.348, 0.415] | 0.233 [0.187, 0.275] |
| 3,000 random hg38 sites | hyenadna-large-1m-seqlen-hf | 2898 | 0.025 [-0.009, 0.063] | 0.218 [0.183, 0.251] |
| 3,000 random hg38 sites | hyenadna-medium-160k-seqlen-hf | 2898 | 0.024 [-0.009, 0.058] | 0.219 [0.183, 0.253] |
| 3,000 random hg38 sites | hyenadna-medium-450k-seqlen-hf | 2898 | 0.016 [-0.019, 0.052] | 0.216 [0.180, 0.250] |
| 3,000 random hg38 sites | hyenadna-small-32k-seqlen-hf | 2898 | 0.018 [-0.018, 0.052] | 0.217 [0.181, 0.249] |
| 3,000 random hg38 sites | hyenadna-tiny-1k-seqlen-hf | 2898 | 0.020 [-0.013, 0.055] | 0.129 [0.095, 0.167] |
| 3,000 random hg38 sites | nucleotide-transformer-2.5b-multi-species | 2898 | 0.004 [-0.031, 0.035] | 0.262 [0.228, 0.296] |
| 3,000 random hg38 sites | nucleotide-transformer-500m-1000g | 2898 | 0.016 [-0.021, 0.051] | 0.229 [0.193, 0.264] |
| 3,000 random hg38 sites | nucleotide-transformer-500m-human-ref | 2898 | -0.001 [-0.037, 0.034] | 0.227 [0.192, 0.263] |
| 3,000 random hg38 sites | nucleotide-transformer-v2-100m-multi-species | 2898 | 0.012 [-0.025, 0.050] | 0.180 [0.144, 0.216] |
| 3,000 random hg38 sites | nucleotide-transformer-v2-250m-multi-species | 2898 | 0.002 [-0.035, 0.039] | 0.194 [0.160, 0.229] |
| 3,000 random hg38 sites | nucleotide-transformer-v2-500m-multi-species | 2898 | 0.025 [-0.013, 0.060] | 0.222 [0.190, 0.254] |
| 3,000 random hg38 sites | nucleotide-transformer-v2-50m-multi-species | 2898 | -0.036 [-0.072, 0.003] | 0.119 [0.084, 0.155] |
| 3,000 random hg38 sites | GPN-Star P243 (calibrated entropy) | 2898 | 0.229 [0.197, 0.264] | 0.248 [0.211, 0.284] |
| 3,000 random hg38 sites | GPN-Star M447 (calibrated entropy) | 2898 | 0.303 [0.269, 0.337] | 0.330 [0.292, 0.365] |
| 3,000 random hg38 sites | GPN-Star V100 (calibrated entropy) | 2898 | 0.375 [0.340, 0.409] | 0.222 [0.179, 0.264] |
| clinvar benchmark sites | gpn-msa-sapiens | 48751 | 0.890 [0.888, 0.891] | 0.788 [0.784, 0.791] |
| tg_mendelian benchmark sites | gpn-msa-sapiens | 3345 | 0.606 [0.578, 0.629] | 0.583 [0.554, 0.613] |
| tg_complex benchmark sites | gpn-msa-sapiens | 11344 | 0.443 [0.427, 0.460] | 0.325 [0.305, 0.345] |
| sge benchmark sites | gpn-msa-sapiens | 8979 | 0.913 [0.910, 0.917] | 0.770 [0.761, 0.779] |
| mpra benchmark sites | gpn-msa-sapiens | 9840 | 0.768 [0.759, 0.777] | 0.850 [0.845, 0.856] |
| mfass benchmark sites | gpn-msa-sapiens | 26519 | 0.814 [0.807, 0.818] | 0.850 [0.847, 0.853] |
| eqtl benchmark sites | gpn-msa-sapiens | 8731 | 0.311 [0.290, 0.333] | 0.095 [0.069, 0.120] |


Reading: on unbiased random sites GPN-MSA's entropy tracks base-level conservation moderately
(Spearman 0.381 [0.349, 0.414] with phyloP; 0.233 with phastCons); GPN-Star V100 is the same (0.375),
M447 0.303, P243 0.229. On benchmark sites, which are enriched for coding sequence, the correlation
is far higher (ClinVar 0.890, SGE 0.913, MFASS 0.814) and it drops in non-coding sets (complex
traits 0.443, eQTL 0.311): where the model does well, its position term is close to a conservation
score. No single-sequence checkpoint (NT v1/v2 at any size, HyenaDNA) has entropy that tracks
phyloP at all (|ρ| ≤ 0.04, intervals include 0). Their entropy does correlate ~0.2 with phastCons;
with phyloP at zero this is more likely sequence composition (conserved elements are GC-richer and
phastCons is zero at most random sites) than learned constraint — not investigated further.
There is no external "state of the art" for this layer beyond phyloP/phastCons themselves, which
are the target, so the layer says how much of the position term *is* conservation, not whether it
beats it; §3.1–3.4 show where it adds to conservation (ClinVar +0.054, SGE missense +0.066,
Mendelian +0.049 AUROC over phyloP).

### 3.6 Loss of function versus gain of function

No open set gives variant-level LoF/GoF labels *with* genomic alleles (LoGoFunc's training rows are
anonymised; the Bayrak HGMD table has positions without alleles). Three defensible sets were built
from published files, none with labels assigned here:

- **G — gene-level mechanism.** Badonyi & Marsh 2024 literature-curated gene classes (LoF / GoF /
  dominant-negative, with PMIDs), restricted to genes with exactly one class, crossed with their
  ClinVar 2023-06-03 GRCh38 table: pathogenic = P/LP missense, benign = B/LB missense in the same
  genes. The mechanism belongs to the gene, not to the variant. ClinVar labels: circular for
  AlphaMissense/REVEL.
- **V — variant-level mechanism.** Gerasimavicius, Livesey & Marsh 2022, sheet `HGMD_variant_level`
  (3,560 LoF / 715 GoF missense; labels text-mined from HGMD abstracts by Bayrak 2021), mapped to
  hg38 through the AlphaMissense table (4,230 of 4,275 protein changes map to ≥1 SNV; where
  several SNVs encode the change the scores are averaged); benign = ClinVar B/LB missense in the
  same proteins. Also shown restricted to autosomal-dominant disease (recessive LoF sits in less
  constrained genes).
- **C — measured.** CARD11 deep mutational scan (Meitlis 2020, via ProteinGym): the same variants
  read out for loss of signalling and, under ibrutinib, for gain of signalling; classes from
  ProteinGym's binarisation (GoF 309, LoF 1,219, neutral 826). Label-independent, one gene,
  residues 4–146. GPN-MSA applies only to the 792 amino-acid changes reachable by one SNV.

Each cell is the AUROC of that class against one common negative pool; `GOF − LOF` is the same
score's difference with a gene-level (G, V) or residue-level (C) bootstrap; `LOF > GOF` asks whether
the score separates the two pathogenic classes from each other. CADD v1.7 by remote tabix for sets G and V
(27,445 / 22,137 variants, all found).

| set | kind | score | cls | other | n_pos | n_neg | value [95% CI] |
|---|---|---|---|---|---|---|---|
| G: gene-level mechanism x ClinVar (common benign pool) | level | s_alt | GOF |  | 2904 | 16444 | 0.851 [0.818, 0.881] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | s_alt | LOF |  | 4610 | 16444 | 0.896 [0.874, 0.917] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | s_alt | DN |  | 3487 | 16444 | 0.856 [0.829, 0.881] |
| G: gene-level mechanism x ClinVar (common benign pool) | GOF minus LOF (same score) | s_alt | GOF-LOF |  |  |  | -0.046 [-0.084, -0.008] |
| G: gene-level mechanism x ClinVar (common benign pool) | LOF vs GOF among pathogenic | s_alt | LOF>GOF |  | 4610 | 2904 | 0.584 [0.513, 0.654] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | s_ref | GOF |  | 2904 | 16444 | 0.802 [0.772, 0.832] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | s_ref | LOF |  | 4610 | 16444 | 0.850 [0.827, 0.872] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | s_ref | DN |  | 3487 | 16444 | 0.818 [0.794, 0.840] |
| G: gene-level mechanism x ClinVar (common benign pool) | GOF minus LOF (same score) | s_ref | GOF-LOF |  |  |  | -0.048 [-0.085, -0.012] |
| G: gene-level mechanism x ClinVar (common benign pool) | LOF vs GOF among pathogenic | s_ref | LOF>GOF |  | 4610 | 2904 | 0.573 [0.509, 0.633] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | AlphaMissense | GOF |  | 2849 | 15796 | 0.927 [0.912, 0.940] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | AlphaMissense | LOF |  | 4568 | 15796 | 0.946 [0.934, 0.955] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | AlphaMissense | DN |  | 3429 | 15796 | 0.940 [0.929, 0.950] |
| G: gene-level mechanism x ClinVar (common benign pool) | GOF minus LOF (same score) | AlphaMissense | GOF-LOF |  |  |  | -0.019 [-0.037, -0.001] |
| G: gene-level mechanism x ClinVar (common benign pool) | LOF vs GOF among pathogenic | AlphaMissense | LOF>GOF |  | 4568 | 2849 | 0.629 [0.567, 0.689] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | REVEL | GOF |  | 2885 | 16331 | 0.923 [0.905, 0.937] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | REVEL | LOF |  | 4600 | 16331 | 0.920 [0.906, 0.933] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | REVEL | DN |  | 3485 | 16331 | 0.946 [0.931, 0.957] |
| G: gene-level mechanism x ClinVar (common benign pool) | GOF minus LOF (same score) | REVEL | GOF-LOF |  |  |  | 0.003 [-0.017, 0.021] |
| G: gene-level mechanism x ClinVar (common benign pool) | LOF vs GOF among pathogenic | REVEL | LOF>GOF |  | 4600 | 2885 | 0.521 [0.463, 0.576] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | CADD | GOF |  | 2904 | 16444 | 0.847 [0.821, 0.868] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | CADD | LOF |  | 4610 | 16444 | 0.888 [0.871, 0.903] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | CADD | DN |  | 3487 | 16444 | 0.885 [0.866, 0.900] |
| G: gene-level mechanism x ClinVar (common benign pool) | GOF minus LOF (same score) | CADD | GOF-LOF |  |  |  | -0.041 [-0.068, -0.014] |
| G: gene-level mechanism x ClinVar (common benign pool) | LOF vs GOF among pathogenic | CADD | LOF>GOF |  | 4610 | 2904 | 0.591 [0.537, 0.645] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | phyloP100 | GOF |  | 2904 | 16444 | 0.794 [0.769, 0.818] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | phyloP100 | LOF |  | 4610 | 16444 | 0.818 [0.795, 0.839] |
| G: gene-level mechanism x ClinVar (common benign pool) | level | phyloP100 | DN |  | 3487 | 16444 | 0.804 [0.780, 0.828] |
| G: gene-level mechanism x ClinVar (common benign pool) | GOF minus LOF (same score) | phyloP100 | GOF-LOF |  |  |  | -0.024 [-0.052, 0.001] |
| G: gene-level mechanism x ClinVar (common benign pool) | LOF vs GOF among pathogenic | phyloP100 | LOF>GOF |  | 4610 | 2904 | 0.516 [0.471, 0.560] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | s_alt | GOF |  | 714 | 17378 | 0.824 [0.781, 0.859] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | s_alt | LOF |  | 3516 | 17378 | 0.810 [0.786, 0.832] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | GOF minus LOF (same score) | s_alt | GOF-LOF |  |  |  | 0.014 [-0.025, 0.050] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | LOF vs GOF among pathogenic | s_alt | LOF>GOF |  | 3516 | 714 | 0.465 [0.407, 0.519] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | s_ref | GOF |  | 714 | 17378 | 0.769 [0.727, 0.807] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | s_ref | LOF |  | 3516 | 17378 | 0.778 [0.754, 0.800] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | GOF minus LOF (same score) | s_ref | GOF-LOF |  |  |  | -0.008 [-0.047, 0.030] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | LOF vs GOF among pathogenic | s_ref | LOF>GOF |  | 3516 | 714 | 0.479 [0.427, 0.529] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | AlphaMissense | GOF |  | 714 | 16703 | 0.888 [0.861, 0.911] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | AlphaMissense | LOF |  | 3516 | 16703 | 0.885 [0.872, 0.898] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | GOF minus LOF (same score) | AlphaMissense | GOF-LOF |  |  |  | 0.002 [-0.025, 0.027] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | LOF vs GOF among pathogenic | AlphaMissense | LOF>GOF |  | 3516 | 714 | 0.503 [0.453, 0.550] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | REVEL | GOF |  | 714 | 17275 | 0.919 [0.895, 0.939] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | REVEL | LOF |  | 3516 | 17275 | 0.920 [0.907, 0.931] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | GOF minus LOF (same score) | REVEL | GOF-LOF |  |  |  | -0.001 [-0.024, 0.021] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | LOF vs GOF among pathogenic | REVEL | LOF>GOF |  | 3516 | 714 | 0.528 [0.479, 0.574] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | CADD | GOF |  | 714 | 17378 | 0.818 [0.783, 0.848] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | CADD | LOF |  | 3516 | 17378 | 0.851 [0.832, 0.866] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | GOF minus LOF (same score) | CADD | GOF-LOF |  |  |  | -0.033 [-0.065, -0.002] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | LOF vs GOF among pathogenic | CADD | LOF>GOF |  | 3516 | 714 | 0.568 [0.523, 0.612] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | phyloP100 | GOF |  | 714 | 17378 | 0.761 [0.722, 0.797] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | level | phyloP100 | LOF |  | 3516 | 17378 | 0.769 [0.746, 0.792] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | GOF minus LOF (same score) | phyloP100 | GOF-LOF |  |  |  | -0.008 [-0.046, 0.026] |
| V: variant-level mechanism (HGMD text-mined) vs ClinVar benign | LOF vs GOF among pathogenic | phyloP100 | LOF>GOF |  | 3516 | 714 | 0.494 [0.448, 0.542] |
| V-AD: autosomal-dominant pathogenic only | level | s_alt | GOF |  | 529 | 17378 | 0.840 [0.801, 0.878] |
| V-AD: autosomal-dominant pathogenic only | level | s_alt | LOF |  | 1742 | 17378 | 0.843 [0.814, 0.871] |
| V-AD: autosomal-dominant pathogenic only | GOF minus LOF (same score) | s_alt | GOF-LOF |  |  |  | -0.004 [-0.049, 0.039] |
| V-AD: autosomal-dominant pathogenic only | LOF vs GOF among pathogenic | s_alt | LOF>GOF |  | 1742 | 529 | 0.507 [0.439, 0.577] |
| V-AD: autosomal-dominant pathogenic only | level | s_ref | GOF |  | 529 | 17378 | 0.782 [0.741, 0.822] |
| V-AD: autosomal-dominant pathogenic only | level | s_ref | LOF |  | 1742 | 17378 | 0.811 [0.783, 0.837] |
| V-AD: autosomal-dominant pathogenic only | GOF minus LOF (same score) | s_ref | GOF-LOF |  |  |  | -0.030 [-0.077, 0.017] |
| V-AD: autosomal-dominant pathogenic only | LOF vs GOF among pathogenic | s_ref | LOF>GOF |  | 1742 | 529 | 0.515 [0.450, 0.578] |
| V-AD: autosomal-dominant pathogenic only | level | AlphaMissense | GOF |  | 529 | 16703 | 0.902 [0.875, 0.927] |
| V-AD: autosomal-dominant pathogenic only | level | AlphaMissense | LOF |  | 1742 | 16703 | 0.891 [0.873, 0.908] |
| V-AD: autosomal-dominant pathogenic only | GOF minus LOF (same score) | AlphaMissense | GOF-LOF |  |  |  | 0.011 [-0.019, 0.040] |
| V-AD: autosomal-dominant pathogenic only | LOF vs GOF among pathogenic | AlphaMissense | LOF>GOF |  | 1742 | 529 | 0.532 [0.471, 0.594] |
| V-AD: autosomal-dominant pathogenic only | level | REVEL | GOF |  | 529 | 17275 | 0.914 [0.888, 0.939] |
| V-AD: autosomal-dominant pathogenic only | level | REVEL | LOF |  | 1742 | 17275 | 0.922 [0.906, 0.937] |
| V-AD: autosomal-dominant pathogenic only | GOF minus LOF (same score) | REVEL | GOF-LOF |  |  |  | -0.008 [-0.036, 0.019] |
| V-AD: autosomal-dominant pathogenic only | LOF vs GOF among pathogenic | REVEL | LOF>GOF |  | 1742 | 529 | 0.544 [0.482, 0.600] |
| V-AD: autosomal-dominant pathogenic only | level | CADD | GOF |  | 529 | 17378 | 0.827 [0.788, 0.864] |
| V-AD: autosomal-dominant pathogenic only | level | CADD | LOF |  | 1742 | 17378 | 0.858 [0.834, 0.880] |
| V-AD: autosomal-dominant pathogenic only | GOF minus LOF (same score) | CADD | GOF-LOF |  |  |  | -0.031 [-0.076, 0.009] |
| V-AD: autosomal-dominant pathogenic only | LOF vs GOF among pathogenic | CADD | LOF>GOF |  | 1742 | 529 | 0.574 [0.516, 0.633] |
| V-AD: autosomal-dominant pathogenic only | level | phyloP100 | GOF |  | 529 | 17378 | 0.766 [0.722, 0.807] |
| V-AD: autosomal-dominant pathogenic only | level | phyloP100 | LOF |  | 1742 | 17378 | 0.779 [0.751, 0.809] |
| V-AD: autosomal-dominant pathogenic only | GOF minus LOF (same score) | phyloP100 | GOF-LOF |  |  |  | -0.014 [-0.065, 0.035] |
| V-AD: autosomal-dominant pathogenic only | LOF vs GOF among pathogenic | phyloP100 | LOF>GOF |  | 1742 | 529 | 0.502 [0.440, 0.571] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | s_alt | GOF |  | 105 | 289 | 0.667 [0.595, 0.728] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | s_alt | LOF |  | 398 | 289 | 0.729 [0.682, 0.772] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | GOF minus LOF (same score) | s_alt | GOF-LOF |  |  |  | -0.062 [-0.136, 0.004] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | LOF vs GOF among pathogenic | s_alt | LOF>GOF |  | 398 | 105 | 0.559 [0.488, 0.635] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | s_ref | GOF |  | 105 | 289 | 0.592 [0.520, 0.659] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | s_ref | LOF |  | 398 | 289 | 0.675 [0.626, 0.721] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | GOF minus LOF (same score) | s_ref | GOF-LOF |  |  |  | -0.083 [-0.159, -0.015] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | LOF vs GOF among pathogenic | s_ref | LOF>GOF |  | 398 | 105 | 0.573 [0.512, 0.640] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | AlphaMissense | GOF |  | 105 | 289 | 0.729 [0.651, 0.790] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | AlphaMissense | LOF |  | 398 | 289 | 0.836 [0.790, 0.876] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | GOF minus LOF (same score) | AlphaMissense | GOF-LOF |  |  |  | -0.107 [-0.187, -0.040] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | LOF vs GOF among pathogenic | AlphaMissense | LOF>GOF |  | 398 | 105 | 0.604 [0.519, 0.701] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | phyloP100 | GOF |  | 105 | 289 | 0.621 [0.549, 0.692] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | phyloP100 | LOF |  | 398 | 289 | 0.713 [0.662, 0.758] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | GOF minus LOF (same score) | phyloP100 | GOF-LOF |  |  |  | -0.092 [-0.162, -0.021] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | LOF vs GOF among pathogenic | phyloP100 | LOF>GOF |  | 398 | 105 | 0.587 [0.513, 0.656] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | ESM2_650M (neg) | GOF |  | 309 | 826 | 0.630 [0.571, 0.688] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | ESM2_650M (neg) | LOF |  | 1219 | 826 | 0.808 [0.765, 0.847] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | ESM1b (neg) | GOF |  | 309 | 826 | 0.662 [0.604, 0.709] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | ESM1b (neg) | LOF |  | 1219 | 826 | 0.799 [0.751, 0.839] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | TranceptEVE_L (neg) | GOF |  | 309 | 826 | 0.693 [0.634, 0.738] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | TranceptEVE_L (neg) | LOF |  | 1219 | 826 | 0.752 [0.700, 0.798] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | GEMME (neg) | GOF |  | 309 | 826 | 0.675 [0.615, 0.724] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | GEMME (neg) | LOF |  | 1219 | 826 | 0.748 [0.691, 0.793] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | VenusREM (neg) | GOF |  | 309 | 826 | 0.645 [0.577, 0.705] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | VenusREM (neg) | LOF |  | 1219 | 826 | 0.797 [0.751, 0.840] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | ProSST-2048 (neg) | GOF |  | 309 | 826 | 0.594 [0.531, 0.655] |
| C: CARD11 measured GoF / LoF vs neutral (Meitlis 2020) | level | ProSST-2048 (neg) | LOF |  | 1219 | 826 | 0.761 [0.710, 0.807] |


Reading:
- **Gene-level (G):** the pseudo-perplexity quantities separate GoF-gene pathogenic variants less
  well than LoF-gene ones: s_alt 0.851 versus 0.896 (GoF − LoF = −0.046 [−0.084, −0.008]); s_ref
  0.802 versus 0.850 (−0.048 [−0.085, −0.012]). AlphaMissense drops less (0.927 versus 0.946,
  −0.019 [−0.037, −0.001]) and REVEL not at all (+0.003). So the gap to the state of the art is
  wider for GoF (−0.078 vs AlphaMissense) than for LoF (−0.052). Dominant-negative genes behave
  like GoF (0.856). CADD shows the same GoF deficit as GPN-MSA (0.847 versus 0.888, −0.041
  [−0.068, −0.014]) and the two are level in both classes (s_alt − CADD +0.004 GoF, +0.009 LoF):
  the deficit belongs to conservation-driven scores generally.
- **Variant-level (V):** no GoF deficit: s_alt 0.824 (GoF) versus 0.810 (LoF), difference +0.014
  [−0.025, +0.050]; same for AlphaMissense and REVEL. Restricting to dominant disease does not
  change this (0.840 versus 0.843). The gap to REVEL/AlphaMissense is the same for both classes.
  Against CADD: level on GoF (+0.006 [−0.021, +0.029]), 0.041 behind on LoF.
- **Measured (C, CARD11):** every predictor finds GoF variants less well than LoF variants.
  GPN-MSA s_alt 0.667 versus 0.729 (−0.062 [−0.136, +0.004]); AlphaMissense 0.729 versus 0.836
  (−0.107 [−0.187, −0.040]); protein language models lose most (ESM-2 650M 0.630 versus 0.808).
  On GoF, GPN-MSA is within noise of ESM-1b, GEMME and VenusREM and 0.06 below AlphaMissense.
- **No score tells LoF from GoF.** Among pathogenic variants the AUROC for "LoF rather than GoF" is
  0.47–0.58 for the pseudo-perplexity quantities in all three sets (CARD11: up to 0.71 for
  structure-aware protein models). A high surprisal says "damaging", not "which direction".
- Verdict: the hypothesis that GoF is harder is supported in the gene-level and the measured set,
  not in the text-mined variant-level set; the three disagree, the labels differ in kind, and the
  one measured set is a single 143-residue region. Treat as suggestive.

### 3.7 What "explainable" buys: position term versus allele term

`s_alt = s_ref − llr` splits every score into a statement about the *position* (how confidently
the model calls the reference base: s_ref, H) and one about the *allele* (llr). Three concrete
uses, all on real variants:

**(a) Why a variant scores high.** BRCA1 examples (measured effect and comparators alongside):

| why | hgvs | aa_ref | aa_alt | s_ref | llr | s_alt | H | phyloP100 | AlphaMissense | REVEL | CADD | effect | lof |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| high s_alt because the POSITION is constrained (s_ref ~ 0): any change is surprising | NM_007294.3:c.5107T>G | Y | D | 0.000 | -16.201 | 16.202 | 0.002 | 5.760 | 0.988 | 0.882 | 5.078 | 2.349 | True |
| high s_alt because the POSITION is constrained (s_ref ~ 0): any change is surprising | NM_007294.3:c.5107T>C | Y | H | 0.000 | -14.369 | 14.369 | 0.002 | 5.760 | 0.991 | 0.789 | 4.787 | 1.702 | True |
| high s_alt because the POSITION is constrained (s_ref ~ 0): any change is surprising | NM_007294.3:c.5107T>A | Y | N | 0.000 | -14.831 | 14.831 | 0.002 | 5.760 | 0.966 | 0.874 | 4.743 | 2.213 | True |
| high s_alt because the POSITION is constrained (s_ref ~ 0): any change is surprising | NM_007294.3:c.5102T>G | L | R | 0.000 | -14.138 | 14.139 | 0.002 | 5.760 | 0.771 | 0.790 | 4.280 | 0.467 | False |
| high s_alt with the largest s_ref among high-s_alt variants: the REFERENCE residue is itself unexpected, or the specific allele is disfavoured | NM_007294.3:c.189A>T | L | F | 6.024 | -6.867 | 12.892 | 0.119 | 1.812 | 0.841 | 0.613 | 3.669 | 0.448 | False |
| high s_alt with the largest s_ref among high-s_alt variants: the REFERENCE residue is itself unexpected, or the specific allele is disfavoured | NM_007294.3:c.141C>G | C | W | 5.219 | -7.690 | 12.909 | 0.183 | 0.771 | 0.997 | 0.881 | 3.807 | 2.257 | True |
| high s_alt with the largest s_ref among high-s_alt variants: the REFERENCE residue is itself unexpected, or the specific allele is disfavoured | NM_007294.3:c.5301T>G | C | W | 0.087 | -12.826 | 12.913 | 0.324 | 1.271 | 0.699 | 0.741 | 4.002 | 1.195 | True |
| high s_alt with the largest s_ref among high-s_alt variants: the REFERENCE residue is itself unexpected, or the specific allele is disfavoured | NM_007294.3:c.5304C>G | C | W | 0.058 | -13.201 | 13.259 | 0.241 | 1.528 | 0.968 | 0.620 | 3.282 | 1.884 | True |
| measured LoF in the bottom 30% of s_alt (missed by GPN-MSA), ordered by AlphaMissense | NM_007294.3:c.5489C>A | A | E | 0.104 | -5.901 | 6.005 | 0.459 | 1.082 | 0.447 | 0.507 | 1.955 | 1.126 | True |
| measured LoF in the bottom 30% of s_alt (missed by GPN-MSA), ordered by AlphaMissense | NM_007294.3:c.43A>T | I | F | 3.842 | -3.506 | 7.348 | 0.455 | 1.418 | 0.425 | 0.550 | 3.063 | 1.320 | True |
| measured LoF in the bottom 30% of s_alt (missed by GPN-MSA), ordered by AlphaMissense | NM_007294.3:c.254A>G | E | G | 0.010 | -7.704 | 7.714 | 0.066 | 2.250 | 0.290 | 0.619 | 3.647 | 1.456 | True |
| measured LoF in the bottom 30% of s_alt (missed by GPN-MSA), ordered by AlphaMissense | NM_007294.3:c.4987A>T | M | L | 0.115 | -5.684 | 5.799 | 0.489 | -0.356 | 0.100 | 0.514 | 0.382 | 2.123 | True |


**(b) Where the gap to the state of the art sits (SGE, position held fixed).** For any predictor,
the *position term* is its per-position mean (does it find the sensitive positions?) and the
*allele term* its within-position ordering (share of same-position allele pairs ordered correctly;
0.5 = chance; a position-only score is exactly 0.5). Same variants for every predictor.

| subset | statistic | score | n_variants | n_positions | n_pairs | value | lo | hi | icc_of_score | icc_of_measured_effect | gpn_s_alt_minus_this | d_lo | d_hi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| missense | position term: Spearman(position-mean score, position-mean effect) | GPN-MSA s_alt | 8919 | 3323 | 7869 | 0.481 | 0.388 | 0.522 | 0.760 | 0.559 | 0.000 | 0.000 | 0.000 |
| missense | position term: Spearman(position-mean score, position-mean effect) | GPN-MSA s_ref (position-only) | 8919 | 3323 | 7869 | 0.423 | 0.341 | 0.462 | 1.000 | 0.559 | 0.058 | 0.039 | 0.071 |
| missense | position term: Spearman(position-mean score, position-mean effect) | phyloP100 (position-only) | 8919 | 3323 | 7869 | 0.419 | 0.339 | 0.455 | 1.000 | 0.559 | 0.062 | 0.038 | 0.085 |
| missense | position term: Spearman(position-mean score, position-mean effect) | CADD | 8919 | 3323 | 7869 | 0.520 | 0.416 | 0.574 | 0.907 | 0.559 | -0.039 | -0.082 | 0.000 |
| missense | position term: Spearman(position-mean score, position-mean effect) | AlphaMissense | 8919 | 3323 | 7869 | 0.564 | 0.456 | 0.617 | 0.797 | 0.559 | -0.083 | -0.129 | -0.049 |
| missense | position term: Spearman(position-mean score, position-mean effect) | REVEL | 8919 | 3323 | 7869 | 0.535 | 0.418 | 0.607 | 0.847 | 0.559 | -0.054 | -0.125 | -0.000 |
| missense | allele term: same-position pair concordance | GPN-MSA s_alt | 8919 | 3323 | 7869 | 0.588 | 0.571 | 0.604 | 0.760 | 0.559 | 0.000 | 0.000 | 0.000 |
| missense | allele term: same-position pair concordance | GPN-MSA s_ref (position-only) | 8919 | 3323 | 7869 | 0.500 | 0.500 | 0.500 | 1.000 | 0.559 | 0.088 | 0.071 | 0.104 |
| missense | allele term: same-position pair concordance | phyloP100 (position-only) | 8919 | 3323 | 7869 | 0.500 | 0.500 | 0.500 | 1.000 | 0.559 | 0.088 | 0.071 | 0.104 |
| missense | allele term: same-position pair concordance | CADD | 8919 | 3323 | 7869 | 0.580 | 0.557 | 0.607 | 0.907 | 0.559 | 0.008 | -0.009 | 0.020 |
| missense | allele term: same-position pair concordance | AlphaMissense | 8919 | 3323 | 7869 | 0.594 | 0.577 | 0.615 | 0.797 | 0.559 | -0.006 | -0.019 | 0.005 |
| missense | allele term: same-position pair concordance | REVEL | 8919 | 3323 | 7869 | 0.579 | 0.559 | 0.601 | 0.847 | 0.559 | 0.008 | -0.003 | 0.018 |
| missense | pooled Spearman with effect | GPN-MSA s_alt | 8919 | 3323 | 7869 | 0.418 | 0.339 | 0.456 | 0.760 | 0.559 | 0.000 | 0.000 | 0.000 |
| missense | pooled Spearman with effect | GPN-MSA s_ref (position-only) | 8919 | 3323 | 7869 | 0.344 | 0.272 | 0.383 | 1.000 | 0.559 | 0.073 | 0.058 | 0.087 |
| missense | pooled Spearman with effect | phyloP100 (position-only) | 8919 | 3323 | 7869 | 0.333 | 0.258 | 0.369 | 1.000 | 0.559 | 0.085 | 0.062 | 0.112 |
| missense | pooled Spearman with effect | CADD | 8919 | 3323 | 7869 | 0.444 | 0.354 | 0.495 | 0.907 | 0.559 | -0.027 | -0.064 | 0.008 |
| missense | pooled Spearman with effect | AlphaMissense | 8919 | 3323 | 7869 | 0.506 | 0.407 | 0.567 | 0.797 | 0.559 | -0.088 | -0.140 | -0.054 |
| missense | pooled Spearman with effect | REVEL | 8919 | 3323 | 7869 | 0.459 | 0.353 | 0.529 | 0.847 | 0.559 | -0.042 | -0.103 | 0.002 |
| all SNVs | position term: Spearman(position-mean score, position-mean effect) | GPN-MSA s_alt | 17957 | 6012 | 17878 | 0.490 | 0.429 | 0.546 | 0.734 | 0.518 | 0.000 | 0.000 | 0.000 |
| all SNVs | position term: Spearman(position-mean score, position-mean effect) | GPN-MSA s_ref (position-only) | 17957 | 6012 | 17878 | 0.451 | 0.392 | 0.505 | 1.000 | 0.518 | 0.039 | 0.031 | 0.045 |
| all SNVs | position term: Spearman(position-mean score, position-mean effect) | phyloP100 (position-only) | 17957 | 6012 | 17878 | 0.455 | 0.397 | 0.506 | 1.000 | 0.518 | 0.035 | 0.021 | 0.048 |
| all SNVs | position term: Spearman(position-mean score, position-mean effect) | CADD | 17957 | 6012 | 17878 | 0.520 | 0.465 | 0.570 | 0.747 | 0.518 | -0.030 | -0.046 | -0.016 |
| all SNVs | allele term: same-position pair concordance | GPN-MSA s_alt | 17957 | 6012 | 17878 | 0.593 | 0.581 | 0.605 | 0.734 | 0.518 | 0.000 | 0.000 | 0.000 |
| all SNVs | allele term: same-position pair concordance | GPN-MSA s_ref (position-only) | 17957 | 6012 | 17878 | 0.500 | 0.500 | 0.500 | 1.000 | 0.518 | 0.093 | 0.081 | 0.105 |
| all SNVs | allele term: same-position pair concordance | phyloP100 (position-only) | 17957 | 6012 | 17878 | 0.500 | 0.500 | 0.500 | 1.000 | 0.518 | 0.093 | 0.081 | 0.105 |
| all SNVs | allele term: same-position pair concordance | CADD | 17957 | 6012 | 17878 | 0.569 | 0.553 | 0.583 | 0.747 | 0.518 | 0.024 | 0.016 | 0.033 |
| all SNVs | pooled Spearman with effect | GPN-MSA s_alt | 17957 | 6012 | 17878 | 0.416 | 0.361 | 0.463 | 0.734 | 0.518 | 0.000 | 0.000 | 0.000 |
| all SNVs | pooled Spearman with effect | GPN-MSA s_ref (position-only) | 17957 | 6012 | 17878 | 0.345 | 0.293 | 0.391 | 1.000 | 0.518 | 0.071 | 0.060 | 0.081 |
| all SNVs | pooled Spearman with effect | phyloP100 (position-only) | 17957 | 6012 | 17878 | 0.344 | 0.292 | 0.389 | 1.000 | 0.518 | 0.072 | 0.058 | 0.086 |
| all SNVs | pooled Spearman with effect | CADD | 17957 | 6012 | 17878 | 0.424 | 0.368 | 0.475 | 0.747 | 0.518 | -0.008 | -0.019 | 0.002 |


Reading: **the gap to AlphaMissense/REVEL/CADD is in the position term, not the allele term.**
With the position fixed, GPN-MSA orders missense allele pairs as well as AlphaMissense (0.588
versus 0.594; difference −0.006 [−0.019, +0.005]), REVEL (0.579) and CADD (0.580). What the
state-of-the-art predictors do better is rank *positions*: Spearman of position-mean score with
position-mean effect 0.481 (GPN-MSA) versus 0.564 (AlphaMissense; −0.083 [−0.129, −0.049]), 0.535
(REVEL), 0.520 (CADD). Roughly 56 % of the variance of the *measured* effect lies between
positions; 76 % of s_alt's variance does (80 % for AlphaMissense, 91 % for CADD), so every one of
these scores is mostly a statement about the site.

**(c) Holding the position term roughly fixed on ClinVar** (AUROC within deciles of s_ref):

| score | n | pooled_auroc | mean_auroc_within_s_ref_decile | min_decile | max_decile |
|---|---|---|---|---|---|
| GPN-MSA s_ref (position-only) | 46953 | 0.871 | 0.570 | 0.511 | 0.628 |
| GPN-MSA s_alt | 46953 | 0.907 | 0.730 | 0.613 | 0.904 |
| GPN-MSA llr | 46953 | 0.906 | 0.730 | 0.613 | 0.909 |
| AlphaMissense | 46953 | 0.955 | 0.902 | 0.870 | 0.929 |
| REVEL | 46953 | 0.961 | 0.917 | 0.892 | 0.943 |
| CADD | 46953 | 0.912 | 0.798 | 0.768 | 0.853 |
| ESM-1b | 46953 | 0.915 | 0.839 | 0.806 | 0.880 |


Reading: once s_ref is held within a decile, llr retains 0.73, while AlphaMissense and REVEL retain
0.90–0.92: they carry a large amount of information that the nucleotide-level conservation
position term does not (protein context, structure, and — for this benchmark — clinical-label
circularity). On ClinVar this cannot be separated into "position" and "allele"; (b) can, and says
position.

What the decomposition does **not** give: a mechanism. It says "this base is conserved across 100
vertebrates and/or this allele is not seen there"; it does not say splice, fold or binding, and it
does not distinguish loss from gain of function (§3.6).

## 4. Molecular (protein, allele-specific) layer — ESM-2 ladder and ProteinGym

This is the cleanest within-family test of Part A available today: one architecture, one corpus
(UniRef50), one tokeniser (one residue = one token), five sizes.

**Fixed set and L.** Every residue of the 187 distinct wild-type sequences of the ProteinGym v1.3
substitution assays (72,933 residues) is masked one at a time; L = mean −log2 p(wild-type residue),
bits per residue (1,022-residue window centred on the site for longer proteins). Not held out from
training: UniRef50 contains these proteins or close homologues (true for every ESM-2 size alike).

**Capability, two axes.**
1. *ProteinGym*: Spearman between the checkpoint's masked-marginal llr and the measured effect,
   single substitutions only, averaged assay → protein → mean (protein as the bootstrap unit).
   Our own masked-marginal number is shown next to ProteinGym's released column for the same
   checkpoint (their protocol; agreement is the pipeline check). ESM-2 15B: released capability
   only, L not measured (weights not run).
2. *ClinVar missense*: the fixed 6,000-variant subsample of §2, mapped to reviewed UniProt
   sequences through the AlphaMissense table (5,682 variants with a matching wild-type residue,
   2,827 proteins); AUROC of −llr; AlphaMissense and GPN-MSA s_alt on the same variants.

| model | n_params | L_bits_per_residue | L_mean_over_sequences | L_seq_se | n_residues | n_seqs | spearman_own_llr | sp_lo | sp_hi | spearman_ProteinGym_column | E | spearman_s_ref_position_only | spearman_H_position_only |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| esm2_t6_8M_UR50D | 7512474.000 | 3.595 | 3.594 | 0.036 | 7475.000 | 187.000 | 0.214 | 0.185 | 0.241 | 0.214 | 0.786 | 0.180 | 0.122 |
| esm2_t12_35M_UR50D | 33501394.000 | 3.197 | 3.196 | 0.049 | 7475.000 | 187.000 | 0.310 | 0.273 | 0.344 | 0.309 | 0.690 | 0.219 | 0.188 |
| esm2_t30_150M_UR50D | 148140154.000 | 2.782 | 2.782 | 0.056 | 7475.000 | 187.000 | 0.389 | 0.353 | 0.422 | 0.388 | 0.611 | 0.271 | 0.262 |
| esm2_t33_650M_UR50D | 651043254.000 | 2.216 | 2.216 | 0.065 | 7475.000 | 187.000 | 0.413 | 0.380 | 0.444 | 0.412 | 0.587 | 0.277 | 0.274 |
| esm2_t36_3B_UR50D | 2839005634.000 | 1.846 | 1.846 | 0.070 | 7475.000 | 187.000 | 0.412 | 0.380 | 0.442 | 0.412 | 0.588 | 0.274 | 0.275 |
| esm2_t48_15B_UR50D (released capability only; L not measured) | 15000000000.000 |  |  |  |  |  |  |  |  | 0.404 |  |  |  |


| n_models | spearman_L_E | exact_perm_p | pearson_L_E |
|---|---|---|---|
| 5 | 0.900 | 0.083 | 0.911 |


![ESM-2 L versus E](figures/protein_L_vs_E.png)

ClinVar axis:

| model | L_ProteinGym_WT | L_clinvar_sites | auroc_clinvar | lo | hi | E_clinvar | spearman_L_ProteinGym_WT_E | perm_p_L_ProteinGym_WT | spearman_L_clinvar_sites_E | perm_p_L_clinvar_sites |
|---|---|---|---|---|---|---|---|---|---|---|
| esm2_t6_8M_UR50D | 3.595 | 3.514 | 0.634 | 0.619 | 0.647 | 0.366 | 1.000 | 0.017 | 1.000 | 0.017 |
| esm2_t12_35M_UR50D | 3.197 | 3.131 | 0.729 | 0.715 | 0.743 | 0.271 | 1.000 | 0.017 | 1.000 | 0.017 |
| esm2_t30_150M_UR50D | 2.782 | 2.700 | 0.817 | 0.806 | 0.829 | 0.183 | 1.000 | 0.017 | 1.000 | 0.017 |
| esm2_t33_650M_UR50D | 2.216 | 2.144 | 0.881 | 0.872 | 0.890 | 0.119 | 1.000 | 0.017 | 1.000 | 0.017 |
| esm2_t36_3B_UR50D | 1.846 | 1.809 | 0.891 | 0.882 | 0.900 | 0.109 | 1.000 | 0.017 | 1.000 | 0.017 |


| model | quantity | n | n_pos | auroc | lo | hi | minus AlphaMissense | minus AlphaMissense lo | minus AlphaMissense hi | minus GPN-MSA s_alt | minus GPN-MSA s_alt lo | minus GPN-MSA s_alt hi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AlphaMissense |  | 5682 | 2495 | 0.955 | 0.949 | 0.960 |  |  |  |  |  |  |
| GPN-MSA s_alt |  | 5682 | 2495 | 0.904 | 0.897 | 0.912 |  |  |  |  |  |  |
| esm2_t6_8M_UR50D | llr | 5682 | 2495 | 0.634 | 0.619 | 0.647 | -0.321 | -0.336 | -0.307 | -0.271 | -0.288 | -0.255 |
| esm2_t6_8M_UR50D | s_alt | 5682 | 2495 | 0.645 | 0.631 | 0.659 | -0.310 | -0.324 | -0.296 | -0.260 | -0.275 | -0.243 |
| esm2_t6_8M_UR50D | s_ref (position-only) | 5682 | 2495 | 0.589 | 0.574 | 0.604 | -0.365 | -0.381 | -0.350 | -0.315 | -0.331 | -0.299 |
| esm2_t6_8M_UR50D | H (position-only) | 5682 | 2495 | 0.534 | 0.519 | 0.550 | -0.421 | -0.436 | -0.404 | -0.370 | -0.387 | -0.354 |
| esm2_t12_35M_UR50D | llr | 5682 | 2495 | 0.729 | 0.715 | 0.743 | -0.226 | -0.240 | -0.214 | -0.176 | -0.191 | -0.161 |
| esm2_t12_35M_UR50D | s_alt | 5682 | 2495 | 0.720 | 0.706 | 0.733 | -0.235 | -0.248 | -0.222 | -0.185 | -0.199 | -0.170 |
| esm2_t12_35M_UR50D | s_ref (position-only) | 5682 | 2495 | 0.679 | 0.664 | 0.694 | -0.276 | -0.290 | -0.261 | -0.225 | -0.241 | -0.210 |
| esm2_t12_35M_UR50D | H (position-only) | 5682 | 2495 | 0.661 | 0.646 | 0.676 | -0.294 | -0.309 | -0.279 | -0.244 | -0.260 | -0.228 |
| esm2_t30_150M_UR50D | llr | 5682 | 2495 | 0.817 | 0.806 | 0.829 | -0.137 | -0.148 | -0.127 | -0.087 | -0.099 | -0.074 |
| esm2_t30_150M_UR50D | s_alt | 5682 | 2495 | 0.797 | 0.786 | 0.809 | -0.158 | -0.169 | -0.147 | -0.107 | -0.120 | -0.095 |
| esm2_t30_150M_UR50D | s_ref (position-only) | 5682 | 2495 | 0.769 | 0.755 | 0.782 | -0.185 | -0.199 | -0.173 | -0.135 | -0.150 | -0.122 |
| esm2_t30_150M_UR50D | H (position-only) | 5682 | 2495 | 0.768 | 0.755 | 0.782 | -0.187 | -0.201 | -0.174 | -0.136 | -0.151 | -0.122 |
| esm2_t33_650M_UR50D | llr | 5682 | 2495 | 0.881 | 0.872 | 0.890 | -0.073 | -0.082 | -0.065 | -0.023 | -0.033 | -0.013 |
| esm2_t33_650M_UR50D | s_alt | 5682 | 2495 | 0.871 | 0.861 | 0.880 | -0.084 | -0.093 | -0.075 | -0.034 | -0.044 | -0.024 |
| esm2_t33_650M_UR50D | s_ref (position-only) | 5682 | 2495 | 0.833 | 0.821 | 0.843 | -0.122 | -0.133 | -0.113 | -0.072 | -0.084 | -0.060 |
| esm2_t33_650M_UR50D | H (position-only) | 5682 | 2495 | 0.840 | 0.829 | 0.850 | -0.115 | -0.126 | -0.106 | -0.065 | -0.076 | -0.053 |
| esm2_t36_3B_UR50D | llr | 5682 | 2495 | 0.891 | 0.882 | 0.900 | -0.064 | -0.071 | -0.056 | -0.013 | -0.023 | -0.004 |
| esm2_t36_3B_UR50D | s_alt | 5682 | 2495 | 0.883 | 0.873 | 0.891 | -0.072 | -0.081 | -0.065 | -0.022 | -0.032 | -0.012 |
| esm2_t36_3B_UR50D | s_ref (position-only) | 5682 | 2495 | 0.836 | 0.825 | 0.847 | -0.118 | -0.129 | -0.109 | -0.068 | -0.080 | -0.057 |
| esm2_t36_3B_UR50D | H (position-only) | 5682 | 2495 | 0.841 | 0.831 | 0.851 | -0.114 | -0.123 | -0.104 | -0.064 | -0.075 | -0.053 |


**Part B at the protein layer: pseudo-perplexity quantities versus the ProteinGym leaders**
(same variants, paired over proteins; `delta` = ours − comparator, Spearman):

| ours | comparator | n_proteins | value_ours | value_comp | delta | lo | hi |
|---|---|---|---|---|---|---|---|
| ESM-2 650M|llr |  | 176 | 0.413 |  |  | 0.380 | 0.444 |
| ESM-2 650M|llr | TranceptEVE_L | 176 | 0.413 | 0.431 | -0.018 | -0.047 | 0.010 |
| ESM-2 650M|llr | GEMME | 176 | 0.413 | 0.435 | -0.022 | -0.051 | 0.008 |
| ESM-2 650M|llr | VenusREM | 176 | 0.413 | 0.529 | -0.116 | -0.145 | -0.088 |
| ESM-2 650M|llr | ProSST-2048 | 176 | 0.413 | 0.521 | -0.108 | -0.138 | -0.081 |
| ESM-2 650M|llr | SaProt_650M_AF2 | 176 | 0.413 | 0.461 | -0.048 | -0.073 | -0.023 |
| ESM-2 650M|llr | PoET | 176 | 0.413 | 0.449 | -0.036 | -0.064 | -0.010 |
| ESM-2 650M|llr | ESM1b | 176 | 0.413 | 0.376 | 0.037 | 0.015 | 0.057 |
| ESM-2 650M|llr | ESM-IF1 | 176 | 0.413 | 0.462 | -0.049 | -0.081 | -0.016 |
| ESM-2 650M|llr | EVE_ensemble | 176 | 0.413 | 0.415 | -0.002 | -0.031 | 0.028 |
| ESM-2 650M|llr | MSA_Transformer_ensemble | 176 | 0.413 | 0.423 | -0.010 | -0.039 | 0.017 |
| ESM-2 650M|llr | Tranception_L | 176 | 0.413 | 0.404 | 0.009 | -0.019 | 0.037 |
| ESM-2 650M|llr | ESM3 | 176 | 0.413 | 0.505 | -0.092 | -0.119 | -0.066 |
| ESM-2 650M|llr | ESMC-600M | 176 | 0.413 | 0.409 | 0.004 | -0.015 | 0.021 |
| ESM-2 650M|llr | ESM2_15B | 176 | 0.413 | 0.404 | 0.009 | -0.013 | 0.030 |
| ESM-2 650M|llr | Site_Independent | 176 | 0.413 | 0.321 | 0.092 | 0.057 | 0.127 |
| ESM-2 650M|neg_s_alt |  | 176 | 0.386 |  |  | 0.354 | 0.416 |
| ESM-2 650M|neg_s_alt | TranceptEVE_L | 176 | 0.386 | 0.431 | -0.045 | -0.071 | -0.019 |
| ESM-2 650M|neg_s_alt | GEMME | 176 | 0.386 | 0.435 | -0.049 | -0.075 | -0.021 |
| ESM-2 650M|neg_s_alt | VenusREM | 176 | 0.386 | 0.529 | -0.143 | -0.172 | -0.115 |
| ESM-2 650M|neg_s_alt | ProSST-2048 | 176 | 0.386 | 0.521 | -0.135 | -0.164 | -0.108 |
| ESM-2 650M|neg_s_alt | SaProt_650M_AF2 | 176 | 0.386 | 0.461 | -0.075 | -0.100 | -0.049 |
| ESM-2 650M|neg_s_alt | PoET | 176 | 0.386 | 0.449 | -0.063 | -0.089 | -0.039 |
| ESM-2 650M|neg_s_alt | ESM1b | 176 | 0.386 | 0.376 | 0.010 | -0.012 | 0.030 |
| ESM-2 650M|neg_s_alt | ESM-IF1 | 176 | 0.386 | 0.462 | -0.076 | -0.108 | -0.042 |
| ESM-2 650M|neg_s_alt | EVE_ensemble | 176 | 0.386 | 0.415 | -0.029 | -0.056 | -0.001 |
| ESM-2 650M|neg_s_alt | MSA_Transformer_ensemble | 176 | 0.386 | 0.423 | -0.037 | -0.064 | -0.011 |
| ESM-2 650M|neg_s_alt | Tranception_L | 176 | 0.386 | 0.404 | -0.018 | -0.044 | 0.008 |
| ESM-2 650M|neg_s_alt | ESM3 | 176 | 0.386 | 0.505 | -0.119 | -0.147 | -0.092 |
| ESM-2 650M|neg_s_alt | ESMC-600M | 176 | 0.386 | 0.409 | -0.023 | -0.044 | -0.003 |
| ESM-2 650M|neg_s_alt | ESM2_15B | 176 | 0.386 | 0.404 | -0.018 | -0.039 | 0.003 |
| ESM-2 650M|neg_s_alt | Site_Independent | 176 | 0.386 | 0.321 | 0.065 | 0.033 | 0.096 |
| ESM-2 650M|s_ref |  | 176 | 0.277 |  |  | 0.243 | 0.312 |
| ESM-2 650M|s_ref | TranceptEVE_L | 176 | 0.277 | 0.431 | -0.154 | -0.189 | -0.122 |
| ESM-2 650M|s_ref | GEMME | 176 | 0.277 | 0.435 | -0.158 | -0.191 | -0.126 |
| ESM-2 650M|s_ref | VenusREM | 176 | 0.277 | 0.529 | -0.252 | -0.283 | -0.223 |
| ESM-2 650M|s_ref | ProSST-2048 | 176 | 0.277 | 0.521 | -0.244 | -0.277 | -0.215 |
| ESM-2 650M|s_ref | SaProt_650M_AF2 | 176 | 0.277 | 0.461 | -0.184 | -0.214 | -0.155 |
| ESM-2 650M|s_ref | PoET | 176 | 0.277 | 0.449 | -0.172 | -0.204 | -0.142 |
| ESM-2 650M|s_ref | ESM1b | 176 | 0.277 | 0.376 | -0.099 | -0.127 | -0.071 |
| ESM-2 650M|s_ref | ESM-IF1 | 176 | 0.277 | 0.462 | -0.184 | -0.217 | -0.151 |
| ESM-2 650M|s_ref | EVE_ensemble | 176 | 0.277 | 0.415 | -0.138 | -0.173 | -0.105 |
| ESM-2 650M|s_ref | MSA_Transformer_ensemble | 176 | 0.277 | 0.423 | -0.146 | -0.180 | -0.115 |
| ESM-2 650M|s_ref | Tranception_L | 176 | 0.277 | 0.404 | -0.127 | -0.162 | -0.094 |
| ESM-2 650M|s_ref | ESM3 | 176 | 0.277 | 0.505 | -0.228 | -0.258 | -0.198 |
| ESM-2 650M|s_ref | ESMC-600M | 176 | 0.277 | 0.409 | -0.132 | -0.156 | -0.107 |
| ESM-2 650M|s_ref | ESM2_15B | 176 | 0.277 | 0.404 | -0.127 | -0.158 | -0.100 |
| ESM-2 650M|s_ref | Site_Independent | 176 | 0.277 | 0.321 | -0.044 | -0.084 | -0.006 |
| ESM-2 650M|H |  | 176 | 0.274 |  |  | 0.236 | 0.311 |
| ESM-2 650M|H | TranceptEVE_L | 176 | 0.274 | 0.431 | -0.157 | -0.196 | -0.121 |
| ESM-2 650M|H | GEMME | 176 | 0.274 | 0.435 | -0.161 | -0.198 | -0.124 |
| ESM-2 650M|H | VenusREM | 176 | 0.274 | 0.529 | -0.255 | -0.293 | -0.219 |
| ESM-2 650M|H | ProSST-2048 | 176 | 0.274 | 0.521 | -0.247 | -0.285 | -0.212 |
| ESM-2 650M|H | SaProt_650M_AF2 | 176 | 0.274 | 0.461 | -0.187 | -0.222 | -0.150 |
| ESM-2 650M|H | PoET | 176 | 0.274 | 0.449 | -0.175 | -0.211 | -0.141 |
| ESM-2 650M|H | ESM1b | 176 | 0.274 | 0.376 | -0.102 | -0.136 | -0.069 |
| ESM-2 650M|H | ESM-IF1 | 176 | 0.274 | 0.462 | -0.188 | -0.226 | -0.147 |
| ESM-2 650M|H | EVE_ensemble | 176 | 0.274 | 0.415 | -0.141 | -0.180 | -0.104 |
| ESM-2 650M|H | MSA_Transformer_ensemble | 176 | 0.274 | 0.423 | -0.149 | -0.186 | -0.115 |
| ESM-2 650M|H | Tranception_L | 176 | 0.274 | 0.404 | -0.130 | -0.169 | -0.093 |
| ESM-2 650M|H | ESM3 | 176 | 0.274 | 0.505 | -0.231 | -0.267 | -0.196 |
| ESM-2 650M|H | ESMC-600M | 176 | 0.274 | 0.409 | -0.135 | -0.166 | -0.105 |
| ESM-2 650M|H | ESM2_15B | 176 | 0.274 | 0.404 | -0.130 | -0.165 | -0.097 |
| ESM-2 650M|H | Site_Independent | 176 | 0.274 | 0.321 | -0.047 | -0.092 | -0.004 |


By assay type (ESM-2 650M):

| kind | esm2_t33_650M_UR50D|llr | esm2_t33_650M_UR50D|s_ref | esm2_t33_650M_UR50D|H | PG|TranceptEVE_L | PG|GEMME | PG|VenusREM | PG|ProSST-2048 | PG|SaProt_650M_AF2 | PG|PoET |
|---|---|---|---|---|---|---|---|---|---|
| Activity | 0.410 | 0.239 | 0.286 | 0.483 | 0.467 | 0.479 | 0.458 | 0.452 | 0.475 |
| Binding | 0.298 | 0.172 | 0.105 | 0.308 | 0.372 | 0.420 | 0.444 | 0.391 | 0.378 |
| Expression | 0.442 | 0.286 | 0.197 | 0.475 | 0.466 | 0.522 | 0.509 | 0.506 | 0.471 |
| OrganismalFitness | 0.341 | 0.200 | 0.202 | 0.427 | 0.405 | 0.441 | 0.426 | 0.354 | 0.439 |
| Stability | 0.505 | 0.400 | 0.391 | 0.421 | 0.451 | 0.646 | 0.647 | 0.566 | 0.456 |


Law fit, ProteinGym axis (five points, four parameters; bootstrap over proteins) and step-wise
change in Spearman per step in L:

| model | n_points | n_params | sse | A | L_inf | alpha | B | L_inf_lo | L_inf_hi | alpha_lo | alpha_hi | B_lo | B_hi | frac_boot_at_bound | dL | dSpearman | dSpearman_lo | dSpearman_hi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| power law A(L-Linf)^alpha+B | 5.000 | 4.000 | 0.000 | 0.042 | 1.846 | 2.817 | 0.584 | 1.377 | 1.846 | 2.289 | 4.011 | 0.553 | 0.617 | 0.948 |  |  |  |  |
| straight line | 5.000 | 2.000 | 0.005 |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| constant | 5.000 | 1.000 | 0.030 |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| step 8M -> 35M |  |  |  |  |  |  |  |  |  |  |  |  |  |  | -0.398 | 0.096 | 0.074 | 0.119 |
| step 35M -> 150M |  |  |  |  |  |  |  |  |  |  |  |  |  |  | -0.414 | 0.079 | 0.060 | 0.098 |
| step 150M -> 650M |  |  |  |  |  |  |  |  |  |  |  |  |  |  | -0.567 | 0.024 | 0.007 | 0.042 |
| step 650M -> 3B |  |  |  |  |  |  |  |  |  |  |  |  |  |  | -0.370 | -0.001 | -0.016 | 0.016 |


Law fit, ClinVar axis (bootstrap over variants), and step-wise change in AUROC:

| axis | L_used | sse_law | A | L_inf | alpha | B | L_inf_lo | L_inf_hi | alpha_lo | alpha_hi | B_lo | B_hi | frac_boot_at_bound | sse_line | line_slope_E_per_bit | sse_constant |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ClinVar missense, E = 1 - AUROC | L on ProteinGym WT set | 0.000 | 0.090 | 1.846 | 1.915 | 0.107 | 1.846 | 1.846 | 1.772 | 2.080 | 0.097 | 0.116 | 0.993 | 0.003 | 0.148 | 0.048 |
| ClinVar missense, E = 1 - AUROC | L on the ClinVar sites | 0.000 | 0.095 | 1.809 | 1.881 | 0.108 | 1.676 | 1.809 | 1.719 | 2.141 | 0.099 | 0.116 | 0.873 | 0.003 | 0.152 | 0.048 |


| step | dL | dAUROC | lo | hi |
|---|---|---|---|---|
| 8M -> 35M | -0.398 | 0.095 | 0.085 | 0.104 |
| 35M -> 150M | -0.414 | 0.089 | 0.080 | 0.098 |
| 150M -> 650M | -0.567 | 0.064 | 0.056 | 0.073 |
| 650M -> 3B | -0.370 | 0.010 | 0.004 | 0.016 |


**Reading — Part A at the protein layer (this is the usable ladder).**

- **L falls monotonically with size**: 3.59 → 3.20 → 2.78 → 2.22 → 1.85 bits/residue from 8M to 3B
  (per-sequence SE 0.04–0.07). Our own masked-marginal Spearman reproduces ProteinGym's released
  column for every checkpoint to within 0.001 on the same variants (pipeline check passes).
- **ClinVar missense: capability is monotone in L.** AUROC 0.634 → 0.729 → 0.817 → 0.881 → 0.891;
  Spearman(L, E) = 1.0 over five checkpoints, exact permutation p = 0.017 (the minimum five points
  can give). Each step is individually significant, but shrinking: +0.095, +0.089, +0.064, and
  only +0.010 [0.005, 0.016] for the last 0.37-bit drop (650M → 3B).
- **ProteinGym: monotone, then flat.** Spearman 0.214 → 0.310 → 0.389 → 0.413 → 0.412; the 650M → 3B
  step is −0.001 [−0.016, +0.016] although L drops by 0.37 bits, and the released 15B column is
  lower again (0.404; its L was not measured). Spearman(L, E) = 0.9, exact p = 0.083.
- **The power law is not identifiable, and the shape it would have to take is a saturation.**
  On both axes the least-squares fit puts L_inf *at the lowest observed L* (the search boundary,
  1.846; with L taken on the ClinVar sites, 1.809) in 87–99 % of bootstrap draws; the fitted exponent is α ≈ 1.9 [1.8, 2.1] (ClinVar) and
  2.8 [2.3, 4.0] (ProteinGym), i.e. E flattens as L approaches the best checkpoint. A straight
  line fits clearly worse (SSE 0.003 versus ~0 on ClinVar), so the relation is curved; but with
  five points and L_inf on the boundary, α, L_inf and B trade off freely. What the data say
  without a model: **the return per bit of pseudo-perplexity shrinks step by step — ClinVar
  0.24, 0.21, 0.11, 0.03 AUROC per bit across the four steps; ProteinGym 0.24, 0.19, 0.04, 0.00
  Spearman per bit.** Gains in L past ~2.2 bits/residue are barely converted into variant-effect
  capability; ProteinGym's own released columns show the same plateau (650M 0.412, 3B 0.412,
  15B 0.404 on these variants).
- Within a checkpoint, across proteins, a more predictable protein (lower L) is scored better by
  small models (Spearman of protein-level L with assay Spearman −0.61 at 8M, −0.64 at 35M) and the
  dependence fades with size (−0.26 at 650M, −0.10 at 3B): per-protein perplexity stops being the
  limiting factor exactly where the ladder saturates.

**Reading — Part B at the protein layer (pseudo-perplexity versus the field's leaders, same
variants: the 40 fixed random positions per protein, 176 proteins with ≥20 single substitutions).**

- Allele-aware llr of ESM-2 650M: Spearman 0.413 [0.380, 0.444]. Leaders on the same variants:
  VenusREM 0.529 (−0.116 [−0.145, −0.088]), ProSST 0.521 (−0.108), ESM3 0.505 (−0.092), SaProt 0.461,
  PoET 0.450, GEMME 0.435 (−0.022 [−0.051, +0.008]), TranceptEVE 0.431 (−0.018 [−0.047, +0.010]),
  EVE 0.415 (−0.002). **Not comparable to the structure-aware state of the art (0.09–0.12 behind);
  level with the alignment-based leaders of 2022–23 (TranceptEVE, GEMME, EVE: within 0.02, intervals
  include 0).**
- Position-only quantities (s_ref 0.277, H 0.274) carry about two thirds of the llr signal and are
  below even the site-independent alignment model (0.321). The allele term adds +0.136 Spearman
  here, far more than at the DNA level (where s_alt adds +0.03 AUROC to s_ref on ClinVar): at the
  amino-acid level "which substitution" matters, and that is where the leaders are ahead.
- On ClinVar (same 5,682 variants): ESM-2 3B llr 0.891, 650M 0.881; GPN-MSA s_alt 0.904
  (3B − GPN-MSA = −0.013 [−0.023, −0.004]); AlphaMissense 0.955 (3B − AM = −0.064 [−0.071, −0.056];
  circular, §3.1). A 3B-parameter single-sequence protein model and an 86M-parameter
  alignment-conditioned DNA model end up within 0.013 AUROC of each other.
- By assay type the deficit to the leaders is largest for stability (0.505 versus 0.646–0.647 for
  the structure-aware models) and smallest for binding/activity against the alignment models.

Caveats: 40 positions per protein rather than all (chosen so the 3B checkpoint could be scored in
the time available; identical positions for all checkpoints and all comparators, so comparisons are
paired, but absolute Spearman values differ slightly from the published full-benchmark averages);
ESM-2 650M/3B were run in bf16 (all five sizes alike); nothing is held out from UniRef50.

## 4b. Figure set

All figures are in `scoped/figures/` as PNG and PDF; each panel is drawn from a CSV in
`scoped/results/` (scripts `71_fig_static.py`, `72_fig_prespec.py`). One colour per model family
throughout (HyenaDNA green, NT-v2 blue, NT-v1 orange, Evo2 purple, GPN-MSA red, ESM-2 teal).
Triangles = lower-bound values (Evo2 site-level score); open markers = released-column values,
near-duplicate checkpoints, or circular comparators, as stated in each figure.

- **F1** `F1_perplexity_by_site_class` — L by annotation-defined site class, all models (§2b).
  `_reduced` variants of F1, F2, F4 use the pre-specified 200-per-class subset.
- **F2** `F2_capability_vs_L` — held-out capability against genome-wide L and against
  functional-site L, same models and axes (§2b).
- **F3** `F3_protein_ladder` — ESM-2: L versus ClinVar AUROC and ProteinGym Spearman, per-bit
  return per step, released 15B point (§4).

![ESM-2 ladder](figures/F3_protein_ladder.png)

| step | dL | clinvar_auroc_per_bit | proteingym_spearman_per_bit |
|---|---|---|---|
| 8M→35M | -0.398 | 0.239 | 0.241 |
| 35M→150M | -0.414 | 0.214 | 0.191 |
| 150M→650M | -0.567 | 0.113 | 0.043 |
| 650M→3B | -0.370 | 0.027 | -0.002 |


- **F4** `F4_evo2_ladder` — Evo2: L by site class (7B only) and capability against size, own
  versus released columns (§2b).
- **F5** `F5_sota_forest` — paired differences, ours minus comparator, per layer (§3).

![State-of-the-art forest plot](figures/F5_sota_forest.png)

- **F6** `F6_explainability` — position term versus allele term on SGE missense; position and
  allele terms along one BRCA1 SGE region with the measured outcome (§3.7).

![Explainability](figures/F6_explainability.png)

- **S1** `S1_background_choice` — effect of the background p0. **S2** `S2_lof_gof` — LoF versus
  GoF across three label sets. **S3** `S3_nt_marginal_vs_token` — NT base-marginalised versus
  token-level scoring.

![Background choice](figures/S1_background_choice.png)

![LoF versus GoF](figures/S2_lof_gof.png)

![NT marginal versus token-level](figures/S3_nt_marginal_vs_token.png)

## 5. Cellular layer (Perturb-seq) — not done (dropped for today; future work)

The cellular layer was dropped from today's scope by decision once the time box was set; it was
not attempted. For the record, what it would need:

A cellular test of the hypothesis needs three things together: (i) a family of expression models
with several checkpoints whose pseudo-perplexity (masked-gene cross-entropy) can be measured on one
fixed held-out cell set; (ii) perturbation-response predictions from those *same* checkpoints
without training anything (the brief excludes training, and fine-tuning is how every published
perturbation predictor built on a cell foundation model is obtained); (iii) the field's
state-of-the-art comparator on the same perturbations. None of the three could be set up properly
in this session:

- No cell-model ladder is installed, and installing new model packages was refused by the
  session's permission system.
- A zero-shot "perplexity → perturbation error" link is not defined for unseen genetic
  perturbations: a masked expression model scores how typical a profile is, it does not emit the
  post-perturbation profile. The project owner's own Virtual Cell Challenge notes record that the
  released STATE checkpoints cover none of the 2026 perturbation panel and that Stack in-context
  generation fails a same-context self-consistency check, so an "applicable model" does not exist
  locally.
- A defensible comparator would be the additive / mean-shift baselines that current benchmarks
  report as matching or beating foundation models; a table with only baselines and no
  perplexity-bearing model would not test the hypothesis.

Nothing was computed for this layer; it is listed as future work.

## 6. Reused versus newly computed

**Reused unchanged from `~/variant-fi` (read-only):** benchmark variant tables
(`results/variants*.parquet`, `mfass_scored.parquet` with SpliceAI/MaxEntScan/distance columns),
GPN-MSA genome-wide score file, GPN-Star entropy tracks and the GPN-Star variant-score AUROCs
(`results/gpnstar_entropy_levels.csv`), the released comparator columns of
`songlab/clinvar_vs_benign`, `songlab/omim_traitgym`, `songlab/ukb_finemapped_nc_traitgym`
(AlphaMissense, CADD, ESM-1b, Evo2, Enformer, Borzoi, AlphaGenome, GPN-Star, phyloP/phastCons),
the SGE loss-of-function definition (script 36), the eQTL matched set (script 39), phyloP/phastCons
bigWigs, the SpliceAI parquet cache, `results/scaling_ladder.csv` (Evo2 capability by size), and
the window-conservation analysis (script 38; cited, not re-run). From `~/proteingym-fi`
(read-only): ProteinGym v1.3 assays and every model's zero-shot score column.

**Checked against the main project:** the tabix-based GPN-MSA reconstruction here reproduces the
main project's `gpn_s_ref` exactly on SGE and MFASS (max abs difference 0); headline cells
reproduce (ClinVar s_alt 0.905, s_ref 0.872; Mendelian 0.907 / 0.898; complex H 0.624; MFASS).
The Zenodo AlphaMissense join reproduces the released column (n 47,783, AUROC 0.955).

**Newly computed (all under `scoped/`):**

| script | output | what |
|---|---|---|
| `10_partA_sites.py` | `results/partA_sites.parquet`, `partA_variants.parquet` | fixed site set (3,000 random + benchmark sites) |
| `11_partA_score.py`, `11_run_ladder*.sh` | `results/partA_scores/*.parquet` | per-site distributions, 12 single-sequence checkpoints (GPU) |
| `37_nt_sanity.py`, `39_nt_diag.py`, `39b_nt_diag_summary.py`, `39c_nt_token_ladder.py` | `nt25b_sanity.csv`, `nt_diag_*.parquet`, `nt_diag_summary.csv`, `nt_token_ladder*.csv`, `nt_token_law_fit.csv` | NT scoring-protocol check against the released NT-2.5B column; token-level llr |
| `36_evo2_released.py` | `evo2_released_ladder.csv` | Evo2 7B/40B capability from released columns |
| `50_evo2_score.py` (evo2 venv), `51_run_evo2.sh`, `54_queue.sh` | `partA_scores/evo2-7b*.parquet`, `evo2_parts/` | Evo2 next-nucleotide distributions, both strands, 1,024-nt context |
| `60_prespec_sites.py` | `prespec/sites.tsv`, `prespec/capability_variants.tsv` | Annotation-only site table and held-out variant table (committed with PRESPEC.md) |
| `61_run_prespec_cheap.sh`, `62_prespec_gpn.py`, `66_run_7b_prespec.sh` | `prespec_scores/*.parquet`, `nt_diag_*_ctx5994_f1.parquet` | All models on the 24,000 pre-specified sites; NT token-level ClinVar llr at 6 kb |
| `63_prespec_analysis.py`, `68_prespec_tables.py` | `prespec_*.csv` | L by class, held-out capability, H1–H3 (full and reduced subset) |
| `64_run_evo2_ladder.sh`, `65_evo2_1b_window_check.py` | `gate_failed/`, `evo2_window_check_*.parquet` | FP8 Evo2 1B and its failed validity gate |
| `67_exploratory_clinvar_site_L.py` | `exploratory_clinvar_site_L.csv` | Exploratory: L at ClinVar-variant positions |
| `70_fig_common.py`, `71_fig_static.py`, `72_fig_prespec.py` | `figures/F1`–`F6`, `S1`–`S3` (PNG + PDF), `fig*_*.csv`, `prespec_evo2_ladder.csv` | Figure set; every panel drawn from a CSV in `results/` |
| `52_evo2_merge_check.py`, `55_evo2_ladder.py` | `evo2_7b_sanity.csv`, `evo2_ladder.csv` | Evo2 pipeline check against released columns; Evo2 L and capability |
| `39_nt_diag.py --set`, `53_run_nt_token_6k.sh`, `39d_nt_token_6k_analysis.py` | `nt_tok_*.parquet`, `nt_token_6k_ladder.csv`, `nt_token_6k_tests.csv` | NT token-level llr at 6-kb context on Mendelian and BRCA1 |
| `13_partA_gpn.py` | `partA_scores/gpn-msa-sapiens.parquet`, `partA_scores_gpnstar_entropy.parquet` | alignment models on the same sites (CPU) |
| `12_partA_analysis.py` | `partA_ladder.csv`, `partA_tests.csv`, `partA_gpnstar.csv`, `figures/partA_L_vs_E.png` | L versus E, rank tests, law fit |
| `20_annotate_layers.py` | `results/layers/*.parquet` (untracked) | GPN-MSA quantities, three backgrounds, conservation per benchmark |
| `22`–`27_*.py` | `results/comparators/*.parquet` (untracked; licence) | AlphaMissense, REVEL, CADD, SpliceAI, Pangolin joins; LoF/GoF tables |
| `21_partB.py` | `partB_<layer>.csv` | per-layer levels and paired differences |
| `28_lofgof_analysis.py` | `lofgof_results.csv` | LoF versus GoF |
| `29_constraint.py` | `constraint_correlation.csv` | entropy versus phyloP/phastCons |
| `30_protein_score.py`, `31_protein_analysis.py`, `31b_protein_law.py` | `protein_scores/sub40_*.npz` (untracked), `protein_ladder.csv`, `partB_protein.csv`, `protein_per_assay.csv`, `protein_law_fit*.csv`, `figures/protein_L_vs_E.png` | ESM-2 ladder (40 fixed positions per protein), ProteinGym comparison, law fit |
| `34_clinvar_protein_map.py`, `35_protein_clinvar_score.py`, `38_protein_clinvar.py` | `layers/clinvar6k_protein.parquet`, `protein_scores/clinvar_*.parquet`, `protein_clinvar*.csv` | ESM-2 ladder on ClinVar missense |
| `32_explain.py` | `explain_*.csv` | position term versus allele term |
| `40_report_tables.py`, `41_build_report.py` | `results/md/`, `REPORT.md` | tables and this document |

## 7. Downloads, deferred items, failures

**Downloads (all into `~/variant-fi-bioint/data_new/`, untracked; machine-readable list with
checksums in `data_new/SOURCES_2026-11-24.tsv` for the first block).**

| file | source | version | sha256 | licence |
|---|---|---|---|---|
| `alphamissense/AlphaMissense_hg38.tsv.gz` | https://zenodo.org/api/records/8208688/files/AlphaMissense_hg38.tsv.gz/content | Zenodo 10.5281/zenodo.8208688, hg38 | `0516cfd71c0767ac8f9c469252d429000e94e02c008b6e3a46d4b4646fcd3475` | CC BY-NC-SA 4.0 |
| `revel/revel-v1.3_all_chromosomes.zip` | https://zenodo.org/api/records/7072866/files/revel-v1.3_all_chromosomes.zip/content | REVEL v1.3 (GRCh38 column) | `815801d832e4ab76922dddfd901d7f24a755df57078a7138aa14f615da86a8a2` | ODbL (Zenodo) |
| CADD, *not downloaded*: remote tabix; index `cadd/whole_genome_SNVs.tsv.gz.tbi` | https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz | CADD v1.7 GRCh38, raw score | index `bf21382da1faa72dfee9dd0905bc294b9e074f70b31daaed370f19b0db4ce8f4`; the 87 GB score file itself has no local checksum | non-commercial |
| Pangolin, *members only*: `pangolin/members/ENSG*.tsv.gz`, listing `pangolin/zip_listing.json` | https://zenodo.org/api/records/15649338/files/Pangolin_hg38_snvs_masked.zip/content (HTTP range) | Zenodo 10.5281/zenodo.15649338; third-party precomputation of Pangolin, hg38, masked | listing `27c5b09831599b26a7528205a5ab051dc8a9aeec4fb4224fd746f06951eed32a`; archive not downloaded whole | CC BY 4.0 |
| `lofgof/badonyi_marsh2024_osf_z4dcp/table_S1.csv` | https://osf.io/download/wr45g/ | OSF 10.17605/OSF.IO/Z4DCP | `328b3fbb5f1b66812ed288033d704245154d1478d85dd23c5893b21ee9b53fcf` | CC BY 4.0 |
| `lofgof/badonyi_marsh2024_osf_z4dcp/clinvar_all_uniprot_2023-06-03.tsv.gz` | https://osf.io/download/43c5s/ | ClinVar 2023-06-03, VEP-mapped | `1f82bb7adf91edc9151fdf937a836a172f37345122439179e7be976b80487bfd` | CC BY 4.0 |
| `lofgof/gerasimavicius2022_osf_h62fq/DiseaseMech_Stability_VEPS.xlsx` | https://osf.io/download/rct6d/ | OSF 10.17605/OSF.IO/H62FQ | `efe81d100e04fdcfc0f2df1dadb9043267005c11fce48c40aca789a395500b18` | CC BY 4.0 |
| `lofgof/bayrak2021_ajhg/mmc3.xlsx` (inspected, not used: no alleles) | https://ars.els-cdn.com/content/image/1-s2.0-S0002929721003840-mmc3.xlsx | AJHG 2021 Table S2 | `81bf25801ae1f2135ec9c11a3ced7ff3813db89bd5f4e0eafd32c00582a50c44` | journal supplement |
| `lofgof/logofunc_zenodo7916161/logofunc.zip` (inspected, not used: rows anonymised) | https://zenodo.org/api/records/7916161/files/logofunc.zip/content | Zenodo 7916161 | `9c619e62e78d4ec28d82b586d78c2e030d38620c591b1aeaac61e18b4bcb1a37` | CC BY 4.0 |
| model weights (Hugging Face cache) | InstaDeepAI/nucleotide-transformer-{v2-50m,v2-100m,v2-250m,v2-500m}-multi-species, -{500m-human-ref,500m-1000g,2.5b-multi-species}; LongSafari/hyenadna-{tiny-1k,small-32k,medium-160k,medium-450k,large-1m}-seqlen-hf; facebook/esm2_t{6_8M,12_35M,30_150M,33_650M,36_3B}_UR50D | hub revisions as cached on 2026-11-24 | not checksummed here | per model card |
| `uniprot/uniprot_human_reviewed.fasta.gz` | https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=(reviewed:true) AND (organism_id:9606) | UniProt release 2026_04 (response header), 20,429 sequences | `40a8856b4e3f3620b11635143b501ef701558ed97309b0cdb4423ef09e4618d0` | CC BY 4.0 |
| `pylibs_tf4/` | PyPI `transformers==4.44.2` (+ tokenizers, huggingface-hub) installed to a private directory | needed because the NT-v2 hub code does not import under transformers 5 | — | Apache-2.0 |

**Comparator cells left empty, and why.**
- *EVE*: the bulk archive is 9.6 GB, the server ignores range requests, and the scores are
  protein-indexed; not obtained. (EVE is present as a ProteinGym column in §4.)
- *ESM-1b on SGE / LoF-GoF sets*: the Brandes et al. bulk file is protein-indexed (1.3 GB) and was
  not mapped; ESM-1b appears only where the benchmark already ships it (ClinVar, CARD11).
- *Enformer / Borzoi / AlphaGenome on MPRA and eQTL*: no precomputed file for those variants.
- *Pangolin*: available only as a third-party precomputation; used and labelled as such.
- *SpliceAI*: Ensembl's precomputed *masked* scores (2-decimal, MANE). Raw (unmasked) SpliceAI was
  not available locally.

**Deferred (ready or blocked).**
- *Evo2 L for 1B and 40B — NOT MEASURED (validity gate failed).* History: (i) in the first
  environment (`data_new/evo2_env`, no Transformer Engine) the package refuses 1B/40B; a
  guard-overridden 1B run gave near-uniform output. (ii) After the owner approved it, Transformer
  Engine was built in a second environment, `data_new/evo2_te_env` (venv over the same torch
  2.13+cu130; `transformer-engine`, `-cu13`, `-torch` 2.12.0 with `--no-deps`, the torch extension
  compiled with `--no-build-isolation` against the existing torch using cuDNN/NCCL headers from
  the existing nvidia wheels; plus `onnx`, `onnxscript`, `onnx-ir`, `nvdlfw-inspect`,
  `ml_dtypes`, `importlib-metadata`, `zipp`, all `--no-deps`). Version 2.21.0 was built first but
  its core library needs a cuBLAS symbol absent from the installed cuBLAS 13.1; 2.12.0 loads.
  (iii) With FP8, `evo2_1b_base` runs and gives genome-wide L 1.68, but fails the pre-specified
  gate (§2b, H3): its scores do not reproduce the released 1B column under either scoring
  definition (Spearman 0.31–0.35). Cause not established (candidates: FP8 scaling state handling
  under this Transformer Engine version, FP8 GEMM behaviour on this GPU, or the absent
  FlashAttention path). 40B (~80 GB) was not downloaded or attempted. The first environment is
  unchanged.
- *Evo2 at 8 kb context and whole-window likelihood scoring*: not run (2.3 h per checkpoint at
  1 kb already). Our Evo2 capability values are 0.06–0.08 AUROC below the released columns for
  that reason and the gap was not decomposed.
- *ENCODE cCREs*: UCSC `encodeCcreCombined.bb` (ENCODE Registry V3 as distributed by UCSC),
  https://hgdownload.soe.ucsc.edu/gbdb/hg38/encode3/ccre/encodeCcreCombined.bb, downloaded
  2026-11-24 to `data_new/ccre/`, sha256 42a9cf761ed87e2ce7b26d60a84b9b623848a2a8c2de9c84c246eb4c6d38417c.
- *Evo2 weights*: Hugging Face `arcinstitute/evo2_7b` (revision bda0089f…, `evo2_7b.pt` sha256
  c66645929dc1b9c6…fcecf4), `arcinstitute/evo2_7b_base` (revision 074097e9…, sha256
  d8a0e775a5d84992…ad29b), `arcinstitute/evo2_1b_base` (revision 2279e1df…, sha256
  8ffba7d0e6445a8f…66f64). They were downloaded by the package into the user-level Hugging Face
  cache (`~/.cache/huggingface/hub`, about 30 GB), not into `data_new/`.
- *NT-2.5B-1000G* (Part A): not run. Its GPU slot was given to the scoring-protocol diagnostic and
  the token-level re-scoring of the NT ladder, which bear directly on the conclusion.
- *ESM-2 at every residue* (rather than 40 fixed positions per protein) and *ESM-2 15B* L: not run
  (time; 15B ≈ 60 GB of weights).
- *GPN-Promoter / GPN (no alignment)*: needs the `gpn` package (same restriction).
- *Truly held-out sequence*: every human-trained checkpoint has seen hg38. A non-reference
  assembly (e.g. T2T-CHM13 regions absent from hg38) would be needed; not available locally.
- *Cellular layer*: §5.

**Failures and incidents.**
- NT-v2 hub code fails under transformers 5.19 (removed helper, changed config attributes); solved
  with a private transformers 4.44.2 overlay. bf16 changed site probabilities by up to 0.008–0.011
  in a spot check, so the NT-v2 and HyenaDNA families were run in fp32 and the NT-v1 family
  (500M and 2.5B) in bf16 throughout (consistent within family).
- The first ladder runner was stopped after NT-v2-500M (39 min in fp32) and restarted with the
  NT-v1 settings above; no partial outputs were kept.
- The first ESM-2 run (every residue, fp32) was stopped during the 8M checkpoint when the token
  budget showed the 3B checkpoint would take hours; the ladder was re-run on 40 fixed random
  positions per protein for all five sizes.
- The Part A base-marginalised llr under-states NT capability on ClinVar relative to the
  token-level llr (§2); found by the check against the released column, and corrected by reporting
  both.
- `pos` is a string column in the Badonyi ClinVar table; an early run of the LoF/GoF build failed
  on it and was fixed.
- MIT Press PDF of the ALIFE paper: HTTP 403. OpenAI post: read only through a summarising fetch.
- During source scouting a sub-task's range request to the EVE server was ignored and ~775 MB
  streamed to a scratch file before timing out; it was deleted and nothing from EVE is kept.
- More than four CPU-bound processes ran at once for stretches (remote-tabix workers plus
  analysis); load average peaked near 6 of 20 cores, resident memory stayed far below 30 GB.

