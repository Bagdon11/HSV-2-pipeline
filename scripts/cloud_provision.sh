#!/usr/bin/env bash
# Runs ON the cloud instance (Ubuntu 24.04, 24+ GB VRAM, fresh boot).
# Sets up the EVO 2 environment from scratch using the project's own scripts,
# then scores all HG52 regions with evo2_7b and packages results.
#
# Everything below is idempotent — safe to re-run after a spot interruption.
set -euo pipefail
exec > >(tee -a /root/cloud_setup.log) 2>&1
echo "=== cloud setup start $(date) ==="

export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq curl git build-essential bzip2 sqlite3

# uv + Python 3.12 + venv (same as local)
export PATH="$HOME/.local/bin:$PATH"
command -v uv >/dev/null || curl -LsSf https://astral.sh/uv/install.sh | sh
uv python install 3.12
ENV_DIR=/opt/evo2-env
[ -d "$ENV_DIR" ] || uv venv --python 3.12 "$ENV_DIR"

# torch cu128 (cloud GPUs like L4/A10G/H100 all supported)
"$ENV_DIR/bin/python" -c "import torch" 2>/dev/null || \
  uv pip install --python "$ENV_DIR/bin/python" torch \
    --index-url https://download.pytorch.org/whl/cu128

# evo2 + deps
"$ENV_DIR/bin/python" -c "import evo2" 2>/dev/null || \
  uv pip install --python "$ENV_DIR/bin/python" evo2

# CUDA toolkit via micromamba (nvcc for source builds)
if [ ! -x /opt/micromamba/micromamba ]; then
  mkdir -p /opt/micromamba
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest \
    | tar -xj -C /opt/micromamba --strip-components=1 bin/micromamba
fi
if [ ! -x /opt/cuda/bin/nvcc ]; then
  /opt/micromamba/micromamba create -y -p /opt/cuda -c nvidia -c conda-forge \
    cuda-nvcc=12.9 cuda-cudart-dev=12.9 cuda-cccl=12.9 cuda-libraries-dev=12.9
fi
export CUDA_HOME=/opt/cuda
export PATH="$CUDA_HOME/bin:$PATH"
NV="$ENV_DIR/lib/python3.12/site-packages/nvidia"
export CPATH="/opt/cuda/targets/x86_64-linux/include:$NV/cudnn/include:$NV/nccl/include:$NV/nvtx/include"

# flash-attn + transformer-engine (source builds; Ubuntu 24.04 has gcc 13,
# glibc 2.39 — NO compat overlay needed here, unlike local Ubuntu 26.04)
export TORCH_CUDA_ARCH_LIST="8.0 9.0 12.0"   # A100/H100 + Blackwell (RTX PRO 6000 / 50xx)
export FLASH_ATTN_CUDA_ARCHS="80;90;120"
export MAX_JOBS="$(nproc)"
export CC=gcc CXX=g++
export LD_LIBRARY_PATH="$ENV_DIR/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"

"$ENV_DIR/bin/python" -c "import flash_attn_2_cuda" 2>/dev/null || \
  uv pip install --python "$ENV_DIR/bin/python" flash-attn --no-build-isolation

"$ENV_DIR/bin/python" -c "import transformer_engine" 2>/dev/null || \
  uv pip install --python "$ENV_DIR/bin/python" "transformer-engine[pytorch,core_cu12]" --no-build-isolation

echo "=== environment ready $(date) ==="
"$ENV_DIR/bin/python" -c "import torch, evo2, flash_attn_2_cuda, transformer_engine; print('all imports OK; gpu:', torch.cuda.get_device_name(0))"
echo "=== cloud setup done $(date) ==="
