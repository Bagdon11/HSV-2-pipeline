#!/usr/bin/env bash
# EVO 2 environment setup for WSL2 (Ubuntu) ??? run inside WSL:
#   wsl -d Ubuntu -u root -- bash "/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/setup_evo2_wsl.sh"
#
# Provisions: uv + Python 3.12 + CUDA-enabled PyTorch (cu128, required for
# RTX 50-series Blackwell) + the evo2 package.
#
# Hardware note: this machine's 8 GB VRAM fits evo2_1b_base only.
# evo2_7b needs ~24 GB ??? use a cloud GPU for final scoring runs.
set -euo pipefail

export PATH="$HOME/.local/bin:$PATH"
ENV_DIR=/opt/evo2-env

echo "== uv + Python 3.12 =="
command -v uv >/dev/null || curl -LsSf https://astral.sh/uv/install.sh | sh
uv python install 3.12

echo "== venv at $ENV_DIR =="
uv venv --python 3.12 "$ENV_DIR"

echo "== PyTorch (cu128 wheels for Blackwell) =="
uv pip install --python "$ENV_DIR/bin/python" torch \
    --index-url https://download.pytorch.org/whl/cu128

echo "== EVO 2 =="
uv pip install --python "$ENV_DIR/bin/python" evo2

echo "== flash-attn (source build; vortex hard-requires flash_attn_2_cuda) =="
# The pip nvcc wheel ships ptxas but no nvcc; use the micromamba CUDA
# toolkit instead, then build with gcc-13 (CUDA 12.8 rejects gcc >= 14).
uv pip install --python "$ENV_DIR/bin/python" ninja packaging wheel
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bash "$SCRIPT_DIR/install_cuda_toolkit.sh"
bash "$SCRIPT_DIR/build_flash_attn.sh"

echo "== smoke test =="
"$ENV_DIR/bin/python" - <<'PY'
import torch
print("torch", torch.__version__, "| cuda:", torch.cuda.is_available(),
      "| gpu:", torch.cuda.get_device_name(0) if torch.cuda.is_available() else "none")
import evo2
print("evo2 import ok")
PY

echo "== done. Activate with: source $ENV_DIR/bin/activate =="
