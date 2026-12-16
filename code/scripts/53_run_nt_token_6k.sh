#!/bin/bash
# item 3: NT ladder, token-level llr, 5,994-bp context, Mendelian and BRCA1. Waits for the Evo2 runner PID ($1).
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
export PYTHONPATH="${TF4_PYTHONPATH:+$TF4_PYTHONPATH:}$(pwd)"
[ -n "$1" ] && while kill -0 $1 2>/dev/null; do sleep 15; done
for m in 2.5b-multi-species v2-500m-multi-species v2-250m-multi-species v2-100m-multi-species v2-50m-multi-species 500m-human-ref 500m-1000g; do
  for s in mendel brca1; do
    [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -gt 0 ] && { echo "GPU busy before $m $s"; exit 3; }
    [ "$(free -g | awk '/Mem:/{print $7}')" -lt 50 ] && { echo "low memory before $m $s"; exit 4; }
    echo "== $m $s $(date)"; $P 39_nt_diag.py --model InstaDeepAI/nucleotide-transformer-$m --set $s --context 5994 --frames 1 --batch 16 2>&1 | grep --line-buffered -E "DONE|Error|Traceback"
  done
done
echo ALLDONE $(date)
