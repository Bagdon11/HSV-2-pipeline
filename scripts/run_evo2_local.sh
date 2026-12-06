#!/usr/bin/env bash
# End-to-end local EVO 2 bring-up: flash-attn build -> import check ->
# evo2_1b_base weights -> real likelihood score on the ICP0 promoter.
# Safe to re-run; each stage skips if already done. Logs to
# scripts/evo2_local.log (Windows fs, survives WSL restarts).
set -uo pipefail

PROJ="/mnt/c/Users/steve/Projects/HSV-2 pipeline"
LOG="$PROJ/scripts/evo2_local.log"
ENV_PY=/opt/evo2-env/bin/python
# flash_attn_2_cuda needs torch's libs on the loader path at import time.
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
# evo2_1b_base checkpoint stores FP8 scaling metadata as pickle; the
# checkpoint is the official Arc Institute HF release (trusted).
export NVTE_ALLOW_UNSAFE_PICKLE_EXTRA_STATE=1

log() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }

echo "=== run started $(date) ===" >> "$LOG"

# --- Stage 1: flash-attn -------------------------------------------------
if /opt/evo2-env/bin/python -c "import flash_attn_2_cuda" 2>/dev/null; then
    log "stage 1: flash-attn already built, skipping"
else
    log "stage 1: building flash-attn (serial; expect hours)"
    bash "$PROJ/scripts/build_flash_attn.sh" >> "$LOG" 2>&1
    if /opt/evo2-env/bin/python -c "import flash_attn_2_cuda" 2>/dev/null; then
        log "stage 1: flash-attn OK"
    else
        log "stage 1: FAILED — see log"
        exit 1
    fi
fi

# --- Stage 2: evo2 import -------------------------------------------------
log "stage 2: evo2 import check"
if ! "$ENV_PY" -c "import evo2" >> "$LOG" 2>&1; then
    log "stage 2: FAILED"
    exit 1
fi
log "stage 2: OK"

# --- Stage 3: weights + smoke score ---------------------------------------
log "stage 3: downloading evo2_1b_base weights (~2.5 GB) and scoring"
"$ENV_PY" - "$PROJ" >> "$LOG" 2>&1 << 'PYEOF'
import sys
from pathlib import Path
from evo2 import Evo2

proj = Path(sys.argv[1])
model = Evo2("evo2_1b_base")
print("model loaded: evo2_1b_base", flush=True)

# Real smoke score: HG52 ICP0 (RL2) promoter, forward strand 1802..2302.
fasta = proj / "data/raw/NC_001798.2.fasta"
seq = "".join(l.strip() for l in fasta.read_text().splitlines()
              if not l.startswith(">")).upper()
promoter = seq[1802:2302]
score = model.score_sequences([promoter])[0]
print(f"SMOKE_SCORE RL2_promoter loglik_per_base = {score:.4f}", flush=True)
PYEOF

if grep -q SMOKE_SCORE "$LOG"; then
    log "stage 3: OK — EVO 2 is live locally"
else
    log "stage 3: FAILED"
    exit 1
fi
log "=== all stages complete $(date) ==="
