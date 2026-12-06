#!/usr/bin/env bash
# Mutation-sensitivity scan at 7b (cloud; needs 24+ GB VRAM).
# Runs after cloud_score_7b.sh. Output -> data/processed/evo2_mscan_7b.jsonl
set -euo pipefail
exec > >(tee -a /root/cloud_mscan.log) 2>&1
echo "=== 7b mutation scan start $(date) ==="

PROJ=/root/hsv2
ENV_PY=/opt/evo2-env/bin/python
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
export NVTE_ALLOW_UNSAFE_PICKLE_EXTRA_STATE=1
export PYTHONIOENCODING=utf-8
export HSV2_PROJ="$PROJ"
export EVO2_MODEL=evo2_7b

"$ENV_PY" "$PROJ/scripts/evo2_mutation_scan.py" \
  > "$PROJ/data/processed/evo2_mscan_7b.jsonl" \
  2> "$PROJ/data/processed/evo2_mscan_7b.log"

N=$(grep -c '"pos"' "$PROJ/data/processed/evo2_mscan_7b.jsonl" || true)
echo "=== 7b mutation scan done: $N variants $(date) ==="
