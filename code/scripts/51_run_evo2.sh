#!/bin/bash
# evo2_7b on the Part A sites in two passes (interim results after the first); one GPU job at a time
cd "$(dirname "$0")"
P="${EVO2_PYTHON:-python3}"
chk() { [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -eq 0 ] && [ "$(free -g | awk '/Mem:/{print $7}')" -ge 50 ]; }
chk || { echo "GPU busy or low memory"; exit 3; }
$P 50_evo2_score.py --model evo2_7b --ctx 1024 --batch 64 --sets random,clinvar --tag evo2-7b_part1 2>&1 | grep -E "^fwd|^rc|DONE|Traceback|Error|loaded"
chk || { echo "GPU busy or low memory"; exit 3; }
$P 50_evo2_score.py --model evo2_7b --ctx 1024 --batch 64 --sets mendel,brca1 --tag evo2-7b_part2 2>&1 | grep -E "^fwd|^rc|DONE|Traceback|Error|loaded"
echo ALLDONE $(date)
