#!/bin/bash
# Serialized single-GPU queue to complete the FULL 24,000 pre-specified functional sites
# and FULL 3,000 genome-wide random sites (+ held-out capability sites for HyenaDNA 8kb)
# for publication verification Checklist Item #3.
# Models already complete at full 24k/3k in *_v2/: gpn-msa-sapiens, evo2-7b-base, hyenadna-tiny-1k-seqlen-hf.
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

has_rows() {
    local f="$1" min_n="$2"
    [ -f "$f" ] || return 1
    $P -c "import pyarrow.parquet as pq, sys; sys.exit(0 if pq.read_metadata('$f').num_rows >= $min_n else 1)"
}

# Build full random(3000) + held-out capability(4081) site list for HyenaDNA 8kb partA pass
$P - <<'PY'
import pandas as pd
from lib import OUT, HERE, bare
V = pd.read_parquet(OUT / "partA_variants.parquet")
R = V[V.set == "random"][["chrom", "pos", "ref"]].copy()
R["chrom"] = bare(R.chrom).to_numpy()
C = pd.read_csv(HERE / "prespec" / "capability_variants.tsv", sep="\t", dtype={"chrom": str})[["chrom", "pos", "ref"]]
S = pd.concat([R, C], ignore_index=True).drop_duplicates(["chrom", "pos"]).reset_index(drop=True)
S.to_csv(HERE / "prespec" / "v2_hyena_partA_full_sites.tsv", sep="\t", index=False)
print(f"Built v2_hyena_partA_full_sites.tsv: {len(S)} unique sites (3000 random + held-out cap)")
PY

NT_V2=(v2-50m-multi-species v2-100m-multi-species v2-250m-multi-species v2-500m-multi-species)
NT_V1=(500m-human-ref 500m-1000g 2.5b-multi-species)
HYENA_LONG=(small-32k-seqlen medium-160k-seqlen medium-450k-seqlen large-1m-seqlen)

echo "================ FULL 24K PHASE 1: NT-v2 (6-kb, f=0, amp-bf16 + SDPA) ================"
for m in "${NT_V2[@]}"; do
    tag="nucleotide-transformer-$m"
    if ! has_rows "../results/prespec_scores_v2/$tag.parquet" 24000; then
        chk "full24k-$tag"
        echo "== FULL 24k prespec 6kb $tag $(date)"
        $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --amp-bf16 --sdpa --batch 64 \
            --sites ../prespec/sites.tsv --outdir prespec_scores_v2 --tag "$tag"
    else
        echo "skip full24k prespec $tag"
    fi
    if ! has_rows "../results/partA_scores_v2/$tag.parquet" 3000; then
        chk "full3k-rand-$tag"
        echo "== FULL 3k random 6kb $tag $(date)"
        $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --amp-bf16 --sdpa --batch 64 \
            --random-subset 3000 --outdir partA_scores_v2 --tag "$tag"
    else
        echo "skip full3k random $tag"
    fi
done

echo "================ FULL 24K PHASE 2: NT-v1 (6-kb, f=0, bf16 + SDPA) ================"
for m in "${NT_V1[@]}"; do
    tag="nucleotide-transformer-$m"
    if ! has_rows "../results/prespec_scores_v2/$tag.parquet" 24000; then
        chk "full24k-$tag"
        echo "== FULL 24k prespec 6kb $tag $(date)"
        $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --bf16 --sdpa --batch 64 \
            --sites ../prespec/sites.tsv --outdir prespec_scores_v2 --tag "$tag"
    else
        echo "skip full24k prespec $tag"
    fi
    if ! has_rows "../results/partA_scores_v2/$tag.parquet" 3000; then
        chk "full3k-rand-$tag"
        echo "== FULL 3k random 6kb $tag $(date)"
        $P 11_partA_score.py --family nt --model "InstaDeepAI/$tag" --context 5994 --frames 1 --bf16 --sdpa --batch 64 \
            --random-subset 3000 --outdir partA_scores_v2 --tag "$tag"
    else
        echo "skip full3k random $tag"
    fi
done

echo "================ FULL 24K PHASE 3: HyenaDNA 8-kb (log-space, fp32, bs=64) ================"
for m in "${HYENA_LONG[@]}"; do
    tag="hyenadna-${m}-hf"
    if ! has_rows "../results/prespec_scores_v2/$tag.parquet" 24000; then
        chk "full24k-$tag"
        echo "== FULL 24k prespec 8kb $tag $(date)"
        $P 11_partA_score.py --family hyena --model "LongSafari/$tag" --context 8192 --batch 64 \
            --sites ../prespec/sites.tsv --outdir prespec_scores_v2 --tag "$tag"
    else
        echo "skip full24k prespec $tag"
    fi
    if ! has_rows "../results/partA_scores_v2/$tag.parquet" 7000; then
        chk "full7k-partA-$tag"
        echo "== FULL 3k random + cap 8kb $tag $(date)"
        $P 11_partA_score.py --family hyena --model "LongSafari/$tag" --context 8192 --batch 64 \
            --sites ../prespec/v2_hyena_partA_full_sites.tsv --outdir partA_scores_v2 --tag "$tag"
    else
        echo "skip full7k partA $tag"
    fi
done

echo "ALL FULL-24K PUBLICATION GPU QUEUE DONE $(date)"
