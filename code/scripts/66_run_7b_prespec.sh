#!/bin/bash
# evo2_7b_base on the pre-specified sites (same bf16 environment as its capability scores), then evo2_7b on the reduced subset
cd "$(dirname "$0")"
OLD="${EVO2_PYTHON:-python3}"
chk() { [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -eq 0 ] && [ "$(free -g | awk '/Mem:/{print $7}')" -ge 50 ] || { echo "GPU busy or low memory before $1"; exit 3; }; }
F='^fwd|^rc|DONE|Traceback|Error|loaded|exit'
chk 7b-base; echo "== 7b_base prespec $(date)"; $OLD 50_evo2_score.py --model evo2_7b_base --ctx 1024 --batch 64 --sites ../prespec/sites.tsv --outdir prespec_scores --tag evo2-7b-base 2>&1 | grep --line-buffered -E "$F"
chk 7b; echo "== 7b reduced $(date)"; $OLD 50_evo2_score.py --model evo2_7b --ctx 1024 --batch 64 --sites ../prespec/sites.tsv --reduced --outdir prespec_scores_reduced --tag evo2-7b 2>&1 | grep --line-buffered -E "$F"
echo ALLDONE $(date)
