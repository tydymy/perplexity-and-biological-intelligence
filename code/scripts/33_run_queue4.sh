#!/bin/bash
# token-level 6-mer llr on the fixed ClinVar subsample for the rest of the NT ladder (after the 6-kb diagnostic)
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
export PYTHONPATH="${TF4_PYTHONPATH:+$TF4_PYTHONPATH:}$(pwd)"
while kill -0 $1 2>/dev/null; do sleep 10; done
for m in v2-50m-multi-species v2-100m-multi-species v2-250m-multi-species 500m-human-ref 500m-1000g v2-500m-multi-species; do
  [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -gt 0 ] && { echo "GPU busy before $m"; exit 3; }
  echo "== $m $(date)"; $P 39_nt_diag.py --model InstaDeepAI/nucleotide-transformer-$m --context 1002 --frames 6 --batch 128 2>&1 | grep -E "DONE|Error|Traceback|error"
done
echo ALLDONE $(date)
