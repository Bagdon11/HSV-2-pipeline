#!/usr/bin/env bash
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
/opt/evo2-env/bin/python -c "import torch, evo2, flash_attn_2_cuda, transformer_engine; print('all imports OK; gpu:', torch.cuda.get_device_name(0))"