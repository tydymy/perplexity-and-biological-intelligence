# Pre-specification: functional-site pseudo-perplexity

Written and committed before any model is scored on the new sites defined here. Site table and
capability-variant table are committed with this file; their sha256 are in §9.

## 0. What is and is not blind

This plan is specified in advance **with respect to the new sites only**. It was written after
seeing (i) every result in `scoped/REPORT.md` as of commit c21db92, including each checkpoint's
genome-wide L (3,000 random sites) and its benchmark capability, and (ii) an exploratory
observation by the coordinating session that mean −log2 p(ref) at the ClinVar-subsample positions
is about 2.0 bits for NT and HyenaDNA and well below 2 for Evo2-7B and GPN-MSA. The hypotheses
below were motivated by that observation. What is new and unseen: every model's distribution at
the 24,000 annotation-selected sites of §2, the Evo2 1B / 40B checkpoints (if they can be run),
and the NT token-level ClinVar scores at 6-kb context for six checkpoints. Capability scores on
the benchmark variants already exist for most models; the capability *subset* used here (§4) is
fixed by chromosome, not by inspection.

## 1. Chromosome split

- **L sites:** odd autosomes (chr1, 3, …, 21).
- **Capability variants:** even autosomes and chrX (chr2, 4, …, 22, X).
- L and capability never share a site or a chromosome. (Every human-trained model has seen all of
  hg38 in training; the split separates the two *measurements*, not training from test.)

## 2. Site classes (annotation only)

No model score and no clinical or functional label is used to choose a site. Sources:

| source | version | location | sha256 |
|---|---|---|---|
| GENCODE basic annotation | v46 (GRCh38) | `~/variant-fi/data/gencode/gencode.v46.basic.annotation.gtf.gz` (already on disk) | d620d548ad23dad6c2d67486b7679d12f00f02f66dd5787183d8e6678dceb9b4 |
| ENCODE cCRE registry (cell-type agnostic), UCSC `encodeCcreCombined` track | ENCODE Registry V3 as distributed by UCSC, downloaded 2026-11-24 from https://hgdownload.soe.ucsc.edu/gbdb/hg38/encode3/ccre/encodeCcreCombined.bb | `data_new/ccre/encodeCcreCombined.bb` | 42a9cf761ed87e2ce7b26d60a84b9b623848a2a8c2de9c84c246eb4c6d38417c |
| phyloP100way, phastCons100way | UCSC hg38 bigWigs | `~/variant-fi/data/conservation/` (already on disk) | as recorded in the main project |
| Repeat annotation | soft-masking (lowercase = RepeatMasker + TRF) of UCSC `hg38.fa` | `~/variant-fi/data/genome/hg38.fa` (already on disk) | as recorded in the main project |

"MANE" = transcripts tagged `MANE_Select` of protein-coding genes. "Any exon" = exon of any
transcript in the basic set. Twelve classes, **2,000 sites each (24,000 sites)**:

| class | rule |
|---|---|
| `cds1`, `cds2`, `cds3` | CDS positions of MANE transcripts (CDS length divisible by 3; stop codon not included, as in GENCODE CDS features), by codon position 1 / 2 / 3 |
| `splice_donor`, `splice_acceptor` | the two intronic positions adjacent to the exon at the 5′ / 3′ end of each MANE intron ≥ 20 nt (the canonical GT / AG dinucleotide positions; the reference base is not required to be G/T/A/G), not exonic in any basic transcript |
| `utr5`, `utr3` | MANE exonic positions upstream / downstream of the CDS that are not CDS in any basic transcript (3′UTR: the three stop-codon positions removed) |
| `promoter` | the 200 nt immediately upstream of the MANE transcription start, not exonic in any basic transcript |
| `enhancer_dELS` | positions inside ENCODE cCREs labelled dELS, > 2 kb from any basic-set TSS, > 50 nt from any exon |
| `conserved_noncoding` | phyloP100way ≥ 3.0, not soft-masked, > 50 nt from any exon (may overlap cCREs) |
| `control_neutral` (the matched neutral control) | \|phyloP100way\| < 1.0 and phastCons100way < 0.1, not soft-masked, not in any cCRE, > 50 nt from any exon (intronic or intergenic) |
| `control_repeat` | soft-masked, not in any cCRE, > 50 nt from any exon |

The existing 3,000 uniformly random hg38 sites (all chromosomes; `results/partA_sites`, set
`random`) are kept as the **genome-wide reference** and are not redrawn.

**Sampling.** Seed 20261125 (`numpy.random.default_rng`), script
`scripts/60_prespec_sites.py`. Annotation-defined classes: all qualifying positions on the L
chromosomes are pooled, de-duplicated, permuted, and the first 2,000 passing the exclusions are
taken (uniform over positions, so long genes contribute in proportion to length). Sequence-defined
classes (`conserved_noncoding`, `control_neutral`, `control_repeat`): 4,000,000 uniform positions
on the L chromosomes are drawn, filtered by the rule, permuted, first 2,000 taken.

**Exclusions (all classes).**
- the position of any variant in any benchmark layer used in the project (ClinVar, TraitGym
  Mendelian and complex, SGE, MFASS, MPRA, eQTL, the LoF/GoF sets, the Part A subsamples) and the
  3,000 genome-wide reference sites;
- the five saturation-genome-editing genes entirely (BRCA1, DDX3X, BAP1, RAD51C, CARD11; gene
  body ± 10 kb);
- reference base not A/C/G/T, or any N within ± 3,000 nt (so that every model's context window is
  complete);
- a site may belong to one class only: positions qualifying for more than one annotation-defined
  class (7,636 positions, e.g. overlapping genes in different frames) are removed from all of
  them before sampling; sequence-defined classes skip positions already sampled; the build fails
  if a duplicate remains.
- "soft-masked" is read from the raw FASTA with a case-preserving reader (the project's reader
  upper-cases). Annotation-defined classes are not filtered on soft-masking; the realised
  soft-masked fraction per class is in the site table (`softmasked`).

**Circularity, stated in advance.** `conserved_noncoding` and `control_neutral` are defined by
phyloP/phastCons. For alignment-based models (GPN-MSA) and for the constraint axis they are
circular: low L at conserved sites is partly the definition. For single-sequence models they are
not circular. The coding, splice, UTR, promoter and enhancer classes use no conservation
information and are not circular for any model.

## 3. Quantities per model × class

- **L** = mean −log2 p(ref), bits/nt, with the family's definition below; SE and 95 % CI by
  bootstrap over sites (2,000 resamples).
- **Functional information**: (a) 2 − L (bits gained over a uniform guess); (b) ΔL_neutral =
  L(`control_neutral`) − L(class) for the same model (bits gained over the model's own neutral
  baseline). Bootstrap CI over sites, the two classes resampled independently.
- **H** = mean entropy of the model's four-base distribution; **top-1** = fraction of sites where
  the most probable base is the reference.
- **Coding L** (the summary used in H1–H3) = mean of L(`cds1`) and L(`cds2`). `cds3` is reported
  separately (largely synonymous) and is not part of the summary.
- **Regulatory L** (secondary summary, paired with the Mendelian axis) = mean of L(`promoter`),
  L(`utr5`), L(`enhancer_dELS`).

**L definition per family (unchanged from Part A):**
- NT v1 / v2 (masked 6-mer): mask the 6-mer holding the site, marginalise to the four bases, six
  frames averaged in probability space, 1,002-bp context. The token-level cross-entropy / 6 is
  reported next to it and not used for comparisons.
- HyenaDNA and Evo2 (autoregressive): next-nucleotide distribution given the preceding 1,024 nt,
  forward and reverse-complement strands averaged in probability space, renormalised over A/C/G/T.
- GPN-MSA: site distribution reconstructed from the released genome-wide LLR file.

## 4. Capability (held out by chromosome)

Variants: the project's fixed ClinVar missense subsample (6,000) and TraitGym Mendelian set
(3,380), **restricted to the capability chromosomes**: 2,841 ClinVar variants (1,299 pathogenic)
and 1,240 Mendelian variants (124 causal). E = 1 − AUROC of the model's own zero-shot score
(signed; higher = more damaging), bootstrap over variants.

- NT: token-level llr, log p(alt 6-mer)/p(ref 6-mer), 5,994-bp context, one centred frame
  (Mendelian already scored; ClinVar at 6 kb to be scored for the six checkpoints that lack it).
- HyenaDNA, Evo2, GPN-MSA: site llr from the same distribution that defines L (already scored for
  the existing checkpoints). For Evo2 this is a lower bound on what the checkpoint achieves with
  whole-window scoring; released Evo2 columns are shown separately and never mixed into a test.
- BRCA1 SGE is **not** a capability set here (chr17 is an L chromosome).

Axis pairing fixed in advance: **coding L ↔ ClinVar missense** (primary); **regulatory L ↔
Mendelian** (secondary).

## 5. Models

Existing: GPN-MSA; NT-v2 50M / 100M / 250M / 500M multi-species; NT-v1 500M human-ref, 500M
1000G, 2.5B multi-species; HyenaDNA tiny-1k, small-32k, medium-160k, medium-450k, large-1m; Evo2
`evo2_7b_base`. New if they pass the gate in §7: `evo2_1b_base`; `evo2_40b_base` (reduced subset
only). `evo2_7b` (1 Mb-context training) is a near-duplicate of `evo2_7b_base` (Part A: L 1.364
vs 1.365, capability within CI); it is scored on the reduced subset only and never counted as an
independent point. The protein analogue is the existing ESM-2 ladder; no new protein runs.

**Effective independent points.** Checkpoints of one family share corpus, tokeniser and
architecture. For cross-family statements the unit is the family (NT-v2, NT-v1, HyenaDNA, Evo2,
GPN-MSA: five units; smallest attainable two-sided exact p = 2/5! = 0.017), represented by the
family's best (lowest coding-L) checkpoint, with the all-checkpoint statistic given as descriptive
only. Within-family statements use that family's checkpoints: NT-v2 (4), NT multi-species (5,
post hoc grouping, two architectures), HyenaDNA (5; medium-160k/450k and large are close in size
and were near-identical in Part A, so about 3 effective points), Evo2 base series (2 or 3).

## 6. Hypotheses, tests, and what counts as support or refutation

"At chance" is defined from capability alone, before looking at the new sites: a model is
**at chance on an axis** if its held-out AUROC is < 0.60, **capable** if ≥ 0.70, **intermediate**
otherwise. Equivalence margin for L differences: **0.10 bits**.

**H1. Models at chance on ClinVar have coding-site L indistinguishable from their own neutral
control (or from 2.0), whatever their genome-wide L.**
Test per model: ΔL_neutral(coding) with bootstrap 95 % CI.
- *Support:* every at-chance model has ΔL_neutral(coding) CI inside (−0.10, +0.10) bits **or**
  coding L CI inside (1.90, 2.10); and every capable model has ΔL_neutral(coding) CI entirely
  above +0.10.
- *Refuted:* any at-chance model has ΔL_neutral(coding) CI entirely above +0.10 (it has learned
  coding sequence yet cannot rank variants), or any capable model's CI lies inside ±0.10.
- Anything else is reported as *mixed*, naming the models. The same test is reported for the
  regulatory summary against the Mendelian axis as a secondary result.

**H2. Held-out capability is ordered by coding-site L, within family and across families, and is
not ordered by random-site (genome-wide) L.**
Tests: Spearman(L, E) with exact permutation p, bootstrap CI (sites and variants resampled),
for L = coding L and for L = genome-wide L, on ClinVar (primary) and with regulatory L on
Mendelian (secondary); (i) across the five family units, (ii) within NT-v2, NT multi-species,
HyenaDNA, (iii) all checkpoints, descriptive only.
- *Support (across families):* Spearman(coding L, E) ≥ 0.9 over the five units (exact p ≤ 0.083)
  and Spearman(genome-wide L, E) lower than it, with the bootstrap CI of the difference
  ρ_coding − ρ_genome-wide excluding 0.
- *Refuted:* ρ_coding ≤ ρ_genome-wide, or ρ_coding < 0.5.
- *Within family:* supported in a family if ρ_coding = 1 (the only outcome that reaches the
  minimum p with 4–5 points) and E range exceeds its own CI half-width; if capability has no range
  in a family (all at chance), the within-family part is **not testable** there and is reported so.
- Five units cannot distinguish a monotone relation from three clusters; the report will say which
  the plot shows.

**H3. Within Evo2 (base series, one context), coding-site L falls and capability rises with size.**
Test: sign of each step (1B → 7B → 40B) in coding L and in E (own score, same sites/variants;
40B on the reduced subset, with every model also reported on that subset), bootstrap CI of each
step difference.
- *Support:* every measured step has L falling and E falling (capability rising) with both CIs
  excluding 0.
- *Refuted:* any step with CI excluding 0 in the opposite direction.
- With two or three points no functional form is fitted. If only one checkpoint passes the gate,
  H3 is **not tested**.

No other hypothesis will be labelled pre-specified. Anything found beyond H1–H3 is reported as
exploratory.

## 7. Evo2 validity gate

`evo2_1b_base` and the 40B checkpoints need FP8 (Transformer Engine). A checkpoint counts as
measured only if, in the environment used: (a) `evo2_1b_base` gives genome-wide L clearly below
2.0 (CI upper bound < 1.9) and (b) its Mendelian scores on the 3,380 TraitGym variants agree with
the released 1B column (Spearman reported; own AUROC within the bootstrap CI of the released
0.598 or within 0.08 of it, the gap seen for 7B from the scoring-definition difference).
A run with the FP8 guard overridden is never a measurement. One series (`*_base`, 8,192-nt
training context) and one scoring context (1,024 nt) for all sizes.

## 8. Reduced subset (for the 40B run and any other expensive run)

Fixed now: the first 200 sites of each class in the sampled order (`reduced` column; 2,400 sites)
plus 800 ClinVar and 800 Mendelian capability variants drawn with seed 20261126 (`reduced` column
of the variant table). Whenever a model is reported on the reduced subset, every other model is
reported on the same subset next to it.

## 9. Committed tables

| file | sha256 |
|---|---|
| `scoped/prespec/sites.tsv` | e98375ce8c026a65c26d61f2732b345b837d66c11ec868bcb78f6cd449004a35 |
| `scoped/prespec/capability_variants.tsv` | 1aecf94298aa1b24fdccedadae4d6b379eb6bcc40206689bc81d6cc452761047 |

## 10. Deviations

None at the time of writing. Any later change is recorded here with date and reason.

Recorded 2026-11-26, after the analysis:
1. Evo2 `evo2_1b_base` (FP8, Transformer Engine 2.12.0) failed the gate of §7: genome-wide L 1.682
   passes (a); (b) fails — Mendelian site-level AUROC 0.488 vs released 0.598, Spearman 0.35.
   40B was not attempted (same unvalidated FP8 path). H3 is not tested.
2. Added diagnostic, not in the plan: the released whole-window scoring definition was reproduced
   for 1B on 400 Mendelian variants (40 match groups, seed 11); Spearman with the released scores
   0.31. Used only to interpret the failed gate.
3. NT token-level ClinVar llr missing for 2 of 2,841 held-out variants; median-imputed and counted.
4. `evo2_7b_base` was scored on the new sites in the bf16 environment used for its capability
   scores, not with FP8.
5. The site-building script was fixed three times before the committed table was produced (the
   project FASTA reader upper-cases, which made the soft-mask filter vacuous; an empty-class type
   error; positions qualifying for two classes). Only the committed table was ever scored.
