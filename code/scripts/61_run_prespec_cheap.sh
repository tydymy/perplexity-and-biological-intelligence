#!/bin/bash
# pre-specified sites: NT (7) and HyenaDNA (5) L scoring, then NT token-level ClinVar llr at 6 kb for the six checkpoints lacking it
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
export PYTHONPATH="${TF4_PYTHONPATH:+$TF4_PYTHONPATH:}$(pwd)"
chk() { [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -eq 0 ] && [ "$(free -g | awk '/Mem:/{print $7}')" -ge 40 ] || { echo "GPU busy or low memory before $1"; exit 3; }; }
run() { tag=$(basename "$2"); [ -f ../results/prespec_scores/$tag.parquet ] && { echo "skip $tag"; return; }; chk $tag
  echo "== $tag $(date)"; $P 11_partA_score.py --family "$1" --model "$2" --sites ../prespec/sites.tsv --outdir prespec_scores $3 2>&1 | grep --line-buffered -E "DONE|Error|error|Traceback"; }
for m in tiny-1k-seqlen small-32k-seqlen medium-160k-seqlen medium-450k-seqlen large-1m-seqlen; do run hyena LongSafari/hyenadna-$m-hf; done
for m in v2-50m-multi-species v2-100m-multi-species v2-250m-multi-species 500m-human-ref 500m-1000g v2-500m-multi-species; do run nt InstaDeepAI/nucleotide-transformer-$m; done
run nt InstaDeepAI/nucleotide-transformer-2.5b-multi-species --bf16
echo LDONE $(date)
for m in v2-500m-multi-species v2-250m-multi-species v2-100m-multi-species v2-50m-multi-species 500m-human-ref 500m-1000g; do
  chk clinvar6k-$m; echo "== clinvar6k $m $(date)"; $P 39_nt_diag.py --model InstaDeepAI/nucleotide-transformer-$m --set clinvar --context 5994 --frames 1 --batch 16 2>&1 | grep --line-buffered -E "DONE|Error|Traceback"
done
echo ALLDONE $(date)
