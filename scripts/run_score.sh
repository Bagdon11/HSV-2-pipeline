#!/usr/bin/env bash
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
export NVTE_ALLOW_UNSAFE_PICKLE_EXTRA_STATE=1
export PYTHONIOENCODING=utf-8
OUT="/mnt/c/Users/steve/Projects/HSV-2 pipeline/data/processed/evo2_scores.jsonl"
LOG="/mnt/c/Users/steve/Projects/HSV-2 pipeline/data/processed/evo2_scores.log"
/opt/evo2-env/bin/python "/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/evo2_score_regions.py" > "$OUT" 2> "$LOG"
echo "done, $(grep -c region_id "$OUT") regions"