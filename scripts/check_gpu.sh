#!/usr/bin/env bash
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
export NVTE_ALLOW_UNSAFE_PICKLE_EXTRA_STATE=1
/opt/evo2-env/bin/python - << "PYEOF"
from evo2 import Evo2
print("loading evo2_1b_base...", flush=True)
model = Evo2("evo2_1b_base")
print("LOADED", flush=True)
from pathlib import Path
seq = "".join(l.strip() for l in Path("/mnt/c/Users/steve/Projects/HSV-2 pipeline/data/raw/NC_001798.2.fasta").read_text().splitlines() if not l.startswith(">")).upper()
promoter = seq[1802:2302]
score = model.score_sequences([promoter])[0]
print(f"SMOKE_SCORE RL2_promoter = {score}", flush=True)
PYEOF