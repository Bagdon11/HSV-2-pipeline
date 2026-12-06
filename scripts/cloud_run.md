# Running evo2_7b / evo2_40b on cloud — operator guide

**2026-11-03 lesson:** the first instance (131 GB disk) fit 7b but not 40b
(~80 GB weights). Minimum disk for both models: **250 GB**. If you must
choose one model, 7b is the publication-grade tier; 40b is the sensitivity
check.

The cloud box is a **dumb GPU running our own scripts against our own
database**. Results sync back as JSONL and merge into `db/hsv2.db` with
method tag `evo2_7b` — no fork of the pipeline, ever.

## Prerequisites

- A GPU instance: Ubuntu 24.04, ≥24 GB VRAM (L4 / A10G / A100 / H100),
  ≥100 GB disk, with `ubuntu-drivers` or a preinstalled NVIDIA driver.
  Any provider (Lambda, RunPod, vast.ai, AWS g5/g6) works; spot is fine
  (provisioning is idempotent, scoring is restartable).
- `scp`/`ssh` access (key-based).

## Steps

```bash
# 1. Sync the project up (only what's needed: scripts, src, db, data/raw)
rsync -az --exclude 'data/reference' --exclude 'data/processed' \
  "/mnt/c/Users/steve/Projects/HSV-2 pipeline/" user@HOST:/root/hsv2/

# 2. Provision (one-off, ~30-60 min including two source builds)
ssh user@HOST 'bash /root/hsv2/scripts/cloud_provision.sh'

# 3. Score with evo2_7b (~15-30 min; weights ~15 GB download first time)
ssh user@HOST 'bash /root/hsv2/scripts/cloud_score_7b.sh'

# 4. Pull results back
scp user@HOST:/root/hsv2_7b_results.tar.gz .
tar -xzf hsv2_7b_results.tar.gz -C "/mnt/c/Users/steve/Projects/HSV-2 pipeline/"

# 5. Ingest into the DB (Windows side)
#    python -m hsv2_pipeline.evo2_ingest_7b   (from src/, see below)
```

## Cost reality

~2 h total at $0.60–1.20/h spot ≈ **$1.50–2.50**. The instance can be
terminated after step 4; everything lives in the repo + DB.

## What lands in the DB

`region_scores` rows with `method='evo2_7b'` for metrics `evo2_ll` and
`evo2_ablation`, side-by-side with the local `evo2_1b_base` rows — the
dossier reports both and flags agreement/disagreement.
