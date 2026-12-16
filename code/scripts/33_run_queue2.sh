#!/bin/bash
cd "$(dirname "$0")"
P="${PYTHON:-python3}"
gpu_free() { [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -eq 0 ]; }
while kill -0 $1 2>/dev/null; do sleep 15; done
for m in esm2_t6_8M_UR50D esm2_t12_35M_UR50D esm2_t30_150M_UR50D esm2_t33_650M_UR50D esm2_t36_3B_UR50D; do
  gpu_free || { echo "GPU busy before clinvar $m" >> ../logs/protein_ladder.log; exit 3; }
  $P 35_protein_clinvar_score.py --model facebook/$m 2>&1 | grep -E "DONE|Error|Traceback|error" >> ../logs/protein_ladder.log
done
export PYTHONPATH="${TF4_PYTHONPATH:+$TF4_PYTHONPATH:}$(pwd)"
gpu_free && $P 39_nt_diag.py --context 1002 --frames 6 > ../logs/nt_diag_1k.log 2>&1
gpu_free && $P 39_nt_diag.py --context 5994 --frames 1 --batch 16 > ../logs/nt_diag_6k.log 2>&1
unset PYTHONPATH
./11_run_ladder2.sh 1 >> ../logs/partA_ladder.log 2>&1
