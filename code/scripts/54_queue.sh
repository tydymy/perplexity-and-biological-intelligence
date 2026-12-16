#!/bin/bash
# after the evo2_7b runner ($1): evo2_1b_base no-FP8 diagnostic, evo2_7b_base, then the NT token-level 6-kb re-scoring
cd "$(dirname "$0")"
P="${EVO2_PYTHON:-python3}"
chk() { [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -eq 0 ] && [ "$(free -g | awk '/Mem:/{print $7}')" -ge 50 ]; }
F='^fwd|^rc|DONE|Traceback|Error|loaded|exit'
while kill -0 $1 2>/dev/null; do sleep 15; done
chk || { echo "GPU busy or low memory (1b)"; exit 3; }
echo "== 1b nofp8 $(date)"; $P 50_evo2_score.py --model evo2_1b_base --allow-no-fp8 --ctx 1024 --batch 64 --tag evo2-1b-base_nofp8 2>&1 | grep --line-buffered -E "$F"
chk || { echo "GPU busy or low memory (7b_base)"; exit 3; }
echo "== 7b_base $(date)"; $P 50_evo2_score.py --model evo2_7b_base --ctx 1024 --batch 64 --tag evo2-7b-base 2>&1 | grep --line-buffered -E "$F"
echo EVO2DONE $(date)
./53_run_nt_token_6k.sh "" 2>&1
