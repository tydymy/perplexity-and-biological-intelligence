#!/bin/bash
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
while kill -0 $1 2>/dev/null; do sleep 15; done
./30_run_protein.sh 1 >> ../logs/protein_ladder.log 2>&1
for m in esm2_t6_8M_UR50D esm2_t12_35M_UR50D esm2_t30_150M_UR50D esm2_t33_650M_UR50D esm2_t36_3B_UR50D; do
  [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -gt 0 ] && { echo "GPU busy before clinvar $m" >> ../logs/protein_ladder.log; break; }
  $P 35_protein_clinvar_score.py --model facebook/$m 2>&1 | grep -E "DONE|Error|Traceback|error" >> ../logs/protein_ladder.log
done
./11_run_ladder2.sh 1 >> ../logs/partA_ladder.log 2>&1
