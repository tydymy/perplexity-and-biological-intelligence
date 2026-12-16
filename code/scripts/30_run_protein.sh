#!/bin/bash
# ESM-2 ladder; starts only after the Part A ladder process has exited and the GPU is idle.
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
while kill -0 $1 2>/dev/null; do sleep 20; done
for m in esm2_t6_8M_UR50D esm2_t12_35M_UR50D esm2_t30_150M_UR50D esm2_t33_650M_UR50D esm2_t36_3B_UR50D; do
  [ -f ../results/protein_scores/$m.npz ] && continue
  others=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)
  if [ "$others" -gt 0 ]; then echo "GPU busy, stopping before $m"; exit 3; fi
  avail=$(free -g | awk '/Mem:/{print $7}'); [ "$avail" -lt 40 ] && { echo "low memory $avail"; exit 4; }
  echo "== $m $(date)"; $P 30_protein_score.py --model facebook/$m 2>&1 | grep -E "DONE|Error|Traceback|error"
done
echo ALLDONE $(date)
