#!/usr/bin/env bash
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
/opt/evo2-env/bin/python - << "PYEOF"
from evo2 import Evo2
print("loading evo2_1b_base...", flush=True)
model = Evo2("evo2_1b_base")
print("LOADED", flush=True)
seq = "ACGT" * 250
score = model.score_sequences([seq])[0]
print(f"SMOKE: {score:.4f}", flush=True)
PYEOF