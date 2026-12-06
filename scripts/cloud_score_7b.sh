#!/usr/bin/env bash
# Runs ON the cloud instance after cloud_provision.sh.
# Scores all HG52 regions with evo2_7b AND evo2_40b (model-scale sensitivity),
# then packages results for sync back.
set -uo pipefail
exec > >(tee -a /root/cloud_score.log) 2>&1
echo "=== cloud scoring start $(date) ==="

PROJ=/root/hsv2
ENV_PY=/opt/evo2-env/bin/python
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
export NVTE_ALLOW_UNSAFE_PICKLE_EXTRA_STATE=1
export PYTHONIOENCODING=utf-8
export HSV2_PROJ="$PROJ"
mkdir -p "$PROJ/data/processed"

for MODEL in evo2_7b evo2_40b; do
  echo "=== $MODEL start $(date) ==="
  export EVO2_MODEL=$MODEL
  if "$ENV_PY" "$PROJ/scripts/evo2_score_regions.py" \
      > "$PROJ/data/processed/evo2_scores_${MODEL}.jsonl" \
      2> "$PROJ/data/processed/evo2_scores_${MODEL}.log"; then
    N=$(grep -c region_id "$PROJ/data/processed/evo2_scores_${MODEL}.jsonl" || true)
    echo "=== $MODEL done: $N regions $(date) ==="
  else
    echo "=== $MODEL FAILED $(date) — see log; continuing ==="
  fi
done

# Package results only (DB stays on local machine — cloud is stateless)
tar -czf /root/hsv2_cloud_results.tar.gz -C "$PROJ" data/processed
echo "=== packaged /root/hsv2_cloud_results.tar.gz $(date) ==="

# Package for sync-back
tar -czf /root/hsv2_cloud_results.tar.gz -C "$PROJ" data/processed || true
echo "=== packaged /root/hsv2_cloud_results.tar.gz $(date) ==="
