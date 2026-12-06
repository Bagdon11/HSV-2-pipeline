# EVO 2 environment

EVO 2's dependency chain (`vortex` → `flash_attn_2_cuda` → CUDA toolchain) is
Linux-only, so on this Windows machine the environment lives in **WSL2
Ubuntu** with the project mounted at
`/mnt/c/Users/steve/Projects/HSV-2 pipeline/`.

## What is provisioned

| Piece | Where | How |
|---|---|---|
| Ubuntu 26.04 WSL distro | `wsl -d Ubuntu` | `scripts/setup_evo2_wsl.sh` + `scripts/build_flash_attn.sh` |
| Python 3.12 (uv-managed) | `/opt/evo2-env` | system Python is 3.14 — too new for the ML stack |
| PyTorch 2.11+cu128 | venv | cu128 wheels required for the RTX 5070 (Blackwell, sm_120) |
| evo2 0.6.0 | venv | PyPI |
| flash-attn | source build (~30-60 min) | `TORCH_CUDA_ARCH_LIST=12.0`; nvcc from the `nvidia-cuda-nvcc-cu12` wheel |

## Hardware limits (measured 2026-11-02)

- GPU: RTX 5070 Laptop, **8 GB VRAM**, driver 610.88 / CUDA 13.3, visible in WSL.
- Fits **evo2_1b_base** (~2.5 GB bf16). Does **not** fit evo2_7b (~15 GB)
  or evo2_40b (~80 GB) — those need a cloud GPU for final scoring runs.
- Windows-native Python (3.14) stays the orchestration layer (SQLite, pipeline
  modules); only model inference runs in WSL.

## Verify

```powershell
wsl -d Ubuntu -- bash -lc "/opt/evo2-env/bin/python -c \"import torch, evo2; print(torch.cuda.is_available())\""
```

Windows side (checks torch/evo2/VRAM and prints guidance):

```powershell
cd src; python -m hsv2_pipeline.evo2_client
```

## Model weights

Downloaded from Hugging Face (`arcinstitute/evo2_1b_base` etc.) on first
`Evo2(...)` load into `~/.cache/huggingface` inside WSL. No auth needed for
the public checkpoints.

## Status: WORKING (2026-11-03)

Verified end-to-end: `Evo2("evo2_1b_base")` loads on the RTX 5070 and
scores sequences (smoke: HG52 RL2 promoter loglik = −1.3666). Runtime
requirements at use time (all exported by scripts/run_evo2_local.sh):

```bash
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
export NVTE_ALLOW_UNSAFE_PICKLE_EXTRA_STATE=1   # trusted HF checkpoint only
```

Additional deps installed after the base env: `transformer-engine[pytorch,core_cu12]`
(built from source, needs CPATH = cuda targets include + cudnn/nccl/nvtx wheel
includes; MAX_JOBS=1) and micromamba `cuda-libraries-dev=12.9` in /opt/cuda.

## Known trap: session-teardown kills the build

WSL2 reaps processes when the last client session exits, and agent/CI-spawned
shells make this worse — repeated flash-attn builds died silently right after
"Building flash-attn" with no error and no OOM evidence, because the owning
session was torn down. **Run `scripts/build_flash_attn.sh` in a persistent
terminal you keep open** (Windows Terminal tab: `wsl -d Ubuntu`), not via
one-shot `wsl -- bash` invocations. Symptoms of this failure mode: log stops
after "Building flash-attn==2.8.3.post2", exit 1 or 15, `dmesg` shows no OOM.

## Cloud fallback for final runs

Any 24 GB+ NVIDIA GPU (L4/A10G/A100) with the same two scripts reproduces
this environment; then set `model_name: evo2_7b` in `config/evo2.yaml` and
re-run `scoring.py` / `design.py` without `--dry-run`. Results overwrite the
`evo2-dryrun` rows only when run under the real model name — dry-run rows are
never silently promoted.
