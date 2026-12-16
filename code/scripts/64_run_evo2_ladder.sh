#!/bin/bash
# after the cheap queue ($1): evo2_1b_base with FP8 (gate sets, then pre-specified sites), then evo2_7b_base on the pre-specified sites
cd "$(dirname "$0")"
TE="${EVO2_TE_ENV:-./evo2_te_env}"; OLD="${EVO2_PYTHON:-python3}"
chk() { [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" -eq 0 ] && [ "$(free -g | awk '/Mem:/{print $7}')" -ge 50 ] || { echo "GPU busy or low memory before $1"; exit 3; }; }
F='^fwd 0|^rc 0|DONE|Traceback|Error|loaded|exit'
[ -n "$1" ] && while kill -0 $1 2>/dev/null; do sleep 15; done
chk 1b-gate; echo "== 1b fp8 partA $(date)"; (. $TE/te_env.sh; $TE/venv/bin/python 50_evo2_score.py --model evo2_1b_base --fp8 --ctx 1024 --batch 64 --tag evo2-1b-base 2>&1 | grep --line-buffered -E "$F")
chk 1b-prespec; echo "== 1b fp8 prespec $(date)"; (. $TE/te_env.sh; $TE/venv/bin/python 50_evo2_score.py --model evo2_1b_base --fp8 --ctx 1024 --batch 64 --sites ../prespec/sites.tsv --outdir prespec_scores --tag evo2-1b-base 2>&1 | grep --line-buffered -E "$F")
chk 7b-prespec; echo "== 7b_base prespec $(date)"; $OLD 50_evo2_score.py --model evo2_7b_base --ctx 1024 --batch 64 --sites ../prespec/sites.tsv --outdir prespec_scores --tag evo2-7b-base 2>&1 | grep --line-buffered -E "$F"
echo ALLDONE $(date)
