#!/bin/bash
# Serialized single-GPU queue for v2 bug-fix re-scoring:
#   Bug 1: All 7 NT models scored at matched 5,994-bp context on pre-specified reduced sites (2,400) + 1,000 random sites
#   Bug 4: All 7 NT models re-scored with truly centered f=0 (i%6==3) on ALL held-out ClinVar (2,841) + Mendelian (1,240)
#   Bug 5: Long-context HyenaDNA models (32k, 160k, 450k, 1m) scored at 8,192-bp context with log-space strand averaging
# Zero GPU concurrency: one checkpoint at a time, with GPU-idle check before every run.
set -euo pipefail
cd "$(dirname "$0")"

P="${PYTHON:-python3}"
export PYTHONPATH="${TF4_PYTHONPATH:+$TF4_PYTHONPATH:}$(pwd)"

chk() {
    local n_gpu
    n_gpu=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | sed '/^$/d' | wc -l)
    if [ "$n_gpu" -ne 0 ]; then
        echo "ERROR: GPU busy ($n_gpu processes) before $1"
        exit 3
    fi
}

# Build combined random(1000) + held-out capability site list for HyenaDNA 8kb partA pass
$P - <<'PY'
import pandas as pd
from lib import OUT, HERE, bare
V = pd.read_parquet(OUT / "partA_variants.parquet")
R = V[V.set == "random"][["chrom", "pos", "ref"]].iloc[:1000].copy()
R["chrom"] = bare(R.chrom).to_numpy()
C = pd.read_csv(HERE / "prespec" / "capability_variants.tsv", sep="\t", dtype={"chrom": str})[["chrom", "pos", "ref"]]
S = pd.concat([R, C], ignore_index=True).drop_duplicates(["chrom", "pos"]).reset_index(drop=True)
S.to_csv(HERE / "prespec" / "v2_hyena_partA_sites.tsv", sep="\t", index=False)
print(f"Built v2_hyena_partA_sites.tsv: {len(S)} unique sites")
PY

NT_V2=(v2-50m-multi-species v2-100m-multi-species v2-250m-multi-species v2-500m-multi-species)
NT_V1=(500m-human-ref 500m-1000g 2.5b-multi-species)

echo "================ PHASE 1: NT 6-kb centered (f=0) prespec reduced (2,400 sites) ================"
for m in "${NT_V2[@]}"; do
    tag="nucleotide-transformer-$m"
    [ -f "../results/prespec_scores_reduced_v2/$tag.parquet" ] && { echo "skip prespec $tag"; continue; }
    chk "prespec-$tag"
    echo "== prespec 6kb $tag $(date)"
    $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --amp-bf16 --batch 32 \
        --sites ../prespec/sites.tsv --reduced --outdir prespec_scores_reduced_v2 --tag "$tag"
done
for m in "${NT_V1[@]}"; do
    tag="nucleotide-transformer-$m"
    [ -f "../results/prespec_scores_reduced_v2/$tag.parquet" ] && { echo "skip prespec $tag"; continue; }
    chk "prespec-$tag"
    echo "== prespec 6kb $tag $(date)"
    $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --bf16 --batch 32 \
        --sites ../prespec/sites.tsv --reduced --outdir prespec_scores_reduced_v2 --tag "$tag"
done

echo "================ PHASE 2: NT 6-kb centered (f=0) genome-wide random (1,000 sites) ================"
for m in "${NT_V2[@]}"; do
    tag="nucleotide-transformer-$m"
    [ -f "../results/partA_scores_v2/$tag.parquet" ] && { echo "skip random $tag"; continue; }
    chk "random-$tag"
    echo "== random 6kb $tag $(date)"
    $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --amp-bf16 --batch 32 \
        --random-subset 1000 --outdir partA_scores_v2 --tag "$tag"
done
for m in "${NT_V1[@]}"; do
    tag="nucleotide-transformer-$m"
    [ -f "../results/partA_scores_v2/$tag.parquet" ] && { echo "skip random $tag"; continue; }
    chk "random-$tag"
    echo "== random 6kb $tag $(date)"
    $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --bf16 --batch 32 \
        --random-subset 1000 --outdir partA_scores_v2 --tag "$tag"
done

echo "================ PHASE 3: NT 6-kb centered (f=0) held-out ClinVar + Mendelian ================"
for m in "${NT_V2[@]}"; do
    tag="nucleotide-transformer-$m"
    for st in clinvar mendel; do
        outf="../results/nt_diag_${tag}_ctx5994_f0_ho.parquet"
        [ "$st" = "mendel" ] && outf="../results/nt_tok_mendel_${tag}_ctx5994_f0_ho.parquet"
        [ -f "$outf" ] && { echo "skip $st $tag"; continue; }
        chk "${st}-${tag}"
        echo "== $st 6kb f=0 $tag $(date)"
        $P 39_nt_diag.py --model "InstaDeepAI/$tag" --set "$st" --context 5994 --frames 1 --amp-bf16 --batch 32 --heldout-only --out-tag f0_ho
    done
done
for m in "${NT_V1[@]}"; do
    tag="nucleotide-transformer-$m"
    for st in clinvar mendel; do
        outf="../results/nt_diag_${tag}_ctx5994_f0_ho.parquet"
        [ "$st" = "mendel" ] && outf="../results/nt_tok_mendel_${tag}_ctx5994_f0_ho.parquet"
        [ -f "$outf" ] && { echo "skip $st $tag"; continue; }
        chk "${st}-${tag}"
        echo "== $st 6kb f=0 $tag $(date)"
        $P 39_nt_diag.py --model "InstaDeepAI/$tag" --set "$st" --context 5994 --frames 1 --batch 32 --heldout-only --out-tag f0_ho
    done
done

echo "================ PHASE 4: HyenaDNA long-context (8,192 bp, log-space strands) ================"
mkdir -p ../results/prespec_scores_v2_hyena1k ../results/partA_scores_v2_hyena1k
HYENA_LONG=(small-32k-seqlen medium-160k-seqlen medium-450k-seqlen large-1m-seqlen)
for m in "${HYENA_LONG[@]}"; do
    tag="hyenadna-${m}-hf"
    # Back up 1-kb log-space parquets before writing 8-kb versions into *_v2
    if [ -f "../results/prespec_scores_v2/$tag.parquet" ] && [ ! -f "../results/prespec_scores_v2_hyena1k/$tag.parquet" ]; then
        mv "../results/prespec_scores_v2/$tag.parquet" "../results/prespec_scores_v2_hyena1k/$tag.parquet"
    fi
    if [ -f "../results/partA_scores_v2/$tag.parquet" ] && [ ! -f "../results/partA_scores_v2_hyena1k/$tag.parquet" ]; then
        mv "../results/partA_scores_v2/$tag.parquet" "../results/partA_scores_v2_hyena1k/$tag.parquet"
    fi
    if [ ! -f "../results/prespec_scores_reduced_v2/$tag.parquet" ]; then
        chk "hyena8k-prespec-$tag"
        echo "== hyena8k prespec $tag $(date)"
        $P 11_partA_score.py --family hyena --model "LongSafari/$tag" --context 8192 --batch 32 \
            --sites ../prespec/sites.tsv --reduced --outdir prespec_scores_reduced_v2 --tag "$tag"
    fi
    if [ ! -f "../results/partA_scores_v2/$tag.parquet" ]; then
        chk "hyena8k-partA-$tag"
        echo "== hyena8k partA $tag $(date)"
        $P 11_partA_score.py --family hyena --model "LongSafari/$tag" --context 8192 --batch 32 \
            --sites ../prespec/v2_hyena_partA_sites.tsv --outdir partA_scores_v2 --tag "$tag"
    fi
done

echo "ALL V2 GPU QUEUE DONE $(date)"
