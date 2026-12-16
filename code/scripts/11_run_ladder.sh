#!/bin/bash
# Part A ladder: one checkpoint at a time; refuses to start a model if another process holds the GPU.
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
export PYTHONPATH="${TF4_PYTHONPATH:+$TF4_PYTHONPATH:}$(pwd)"   # transformers 4.44.2 (NT-v2 hub code)
run() {  # family model [extra]
  tag=$(basename "$2")
  [ -f ../results/partA_scores/$tag.parquet ] && { echo "skip $tag"; return; }
  others=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | grep -v "^$$\$" | wc -l)
  if [ "$others" -gt 0 ]; then echo "GPU busy ($others procs), stopping before $tag"; exit 3; fi
  avail=$(free -g | awk '/Mem:/{print $7}')
  if [ "$avail" -lt 40 ]; then echo "only $avail GB available, stopping before $tag"; exit 4; fi
  echo "== $tag $(date)"; $P 11_partA_score.py --family "$1" --model "$2" $3 2>&1 | grep -E "DONE|Error|error|Traceback" 
}
for m in v2-50m-multi-species v2-100m-multi-species v2-250m-multi-species v2-500m-multi-species 500m-human-ref 500m-1000g; do run nt InstaDeepAI/nucleotide-transformer-$m; done
for m in tiny-1k-seqlen small-32k-seqlen medium-160k-seqlen medium-450k-seqlen large-1m-seqlen; do run hyena LongSafari/hyenadna-$m-hf; done
for m in 2.5b-multi-species 2.5b-1000g; do run nt InstaDeepAI/nucleotide-transformer-$m --bf16; done
echo ALLDONE $(date)
