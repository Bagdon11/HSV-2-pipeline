#!/usr/bin/env bash
# Build flash-attn into /opt/evo2-env (run inside WSL, after setup_evo2_wsl.sh).
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"
ENV_DIR=/opt/evo2-env

echo "== installed nvidia/nvcc bits =="
ls "$ENV_DIR/lib/python3.12/site-packages/" | grep -iE 'nvidia|nvcc|ninja' || true
find "$ENV_DIR" -name nvcc -type f 2>/dev/null | head -3

echo "== flash-attn source build (long: 20-60 min) =="
export CUDA_HOME=/opt/cuda                      # micromamba toolkit (install_cuda_toolkit.sh)
[ -x "$CUDA_HOME/bin/nvcc" ] || { echo "FATAL: run install_cuda_toolkit.sh first"; exit 1; }
export PATH="$CUDA_HOME/bin:$PATH"
# Conda layout: headers/libs live under targets/ and lib/.
export CPATH="/opt/cuda/targets/x86_64-linux/include${CPATH:+:$CPATH}"
export LIBRARY_PATH="/opt/cuda/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"
# torch's libs must be on the loader path or flash_attn_2_cuda fails with
# "libc10.so: cannot open shared object file" at import.
TORCH_LIB="$ENV_DIR/lib/python3.12/site-packages/torch/lib"
export LD_LIBRARY_PATH="$TORCH_LIB:/opt/cuda/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
# glibc 2.43 vs CUDA math headers: shadow <bits/mathcalls.h> with the
# noexcept-free-under-nvcc overlay (make_nvcc_compat.sh).
[ -f /opt/nvcc-compat/bits/mathcalls.h ] || bash "$(dirname "$0")/make_nvcc_compat.sh"
export CPLUS_INCLUDE_PATH="/opt/nvcc-compat${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
# flash-attn 2.8.3 ignores TORCH_CUDA_ARCH_LIST; it reads its own var.
# Default "80;90;100;120" quadruples compile time for zero benefit here.
export FLASH_ATTN_CUDA_ARCHS="120"              # RTX 5070 = Blackwell sm_120 only
# flash-attn's cicc (nvcc frontend) jobs peak at several GB each on the big
# templated kernels; even 16 GB RAM + 16 GB swap OOM'd at MAX_JOBS=3
# (dmesg: "Out of memory: Killed process (cicc)"). Serial is slow but safe.
export MAX_JOBS=1
# Ubuntu 26.04 ships gcc 15, but CUDA 12.8 nvcc requires host gcc < 14.
command -v gcc-13 >/dev/null || apt-get update -qq && apt-get install -y -qq gcc-13 g++-13
export CC=gcc-13 CXX=g++-13 CUDAHOSTCXX=g++-13
uv pip install --python "$ENV_DIR/bin/python" flash-attn --no-build-isolation

echo "== verify =="
"$ENV_DIR/bin/python" -c "import flash_attn_2_cuda; import evo2; print('evo2 import OK')"
