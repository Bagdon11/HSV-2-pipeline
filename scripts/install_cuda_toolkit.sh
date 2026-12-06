#!/usr/bin/env bash
# Install CUDA 12.8 toolkit (nvcc + cudart headers) via micromamba.
# The pip 'nvidia-cuda-nvcc-cu12' wheel ships ptxas but not nvcc; conda-forge
# 'nvidia' channel packages are distro-independent and include the compiler.
set -euo pipefail
export PATH="/root/.local/bin:$PATH"

MM=/opt/micromamba/micromamba
if [ ! -x "$MM" ]; then
    command -v bzip2 >/dev/null || { apt-get update -qq && apt-get install -y -qq bzip2; }
    mkdir -p /opt/micromamba
    curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest \
        | tar -xj -C /opt/micromamba --strip-components=1 bin/micromamba
fi

# 12.9+: 12.8 headers conflict with Ubuntu 26.04's glibc 2.43 (C23 cospi/
# sinpi/rsqrt exception specs in mathcalls.h).
"$MM" create -y -p /opt/cuda -c nvidia -c conda-forge \
    cuda-nvcc=12.9 cuda-cudart-dev=12.9 cuda-cccl=12.9

# Conda layout puts headers under targets/x86_64-linux/include. Rather than
# symlinking (include/ and lib64/ already exist), the build script adds them
# via CPATH / LIBRARY_PATH.
/opt/cuda/bin/nvcc --version | tail -2
ls /opt/cuda/targets/x86_64-linux/include/cuda_runtime.h
echo "CUDA toolkit ready at /opt/cuda"
