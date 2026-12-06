#!/usr/bin/env bash
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
/opt/evo2-env/bin/python -c "import transformer_engine.pytorch as tep; print('TE pytorch OK')"
/opt/evo2-env/bin/python -c "from evo2 import Evo2; print('evo2 sees TE')"