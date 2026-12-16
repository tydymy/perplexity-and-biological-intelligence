#!/bin/bash
# Part A ladder, second half. NT-v1 family all in bf16 (consistent within family; 3x faster).
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
export PYTHONPATH="${TF4_PYTHONPATH:+$TF4_PYTHONPATH:}$(pwd)"
while kill -0 $1 2>/dev/null; do sleep 15; done      # wait for the checkpoint already running
run() {
  tag=$(basename "$2")
  [ -f ../results/partA_scores/$tag.parquet ] && { echo "skip $tag"; return; }
  others=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)
  if [ "$others" -gt 0 ]; then echo "GPU busy ($others procs), stopping before $tag"; exit 3; fi
  avail=$(free -g | awk '/Mem:/{print $7}')
  if [ "$avail" -lt 40 ]; then echo "only $avail GB available, stopping before $tag"; exit 4; fi
  echo "== $tag $(date)"; $P 11_partA_score.py --family "$1" --model "$2" $3 2>&1 | grep -E "DONE|Error|error|Traceback"
}
for m in 500m-human-ref 500m-1000g; do run nt InstaDeepAI/nucleotide-transformer-$m --bf16; done
for m in tiny-1k-seqlen small-32k-seqlen medium-160k-seqlen medium-450k-seqlen large-1m-seqlen; do run hyena LongSafari/hyenadna-$m-hf; done
for m in 2.5b-multi-species 2.5b-1000g; do run nt InstaDeepAI/nucleotide-transformer-$m --bf16; done
echo ALLDONE $(date)
