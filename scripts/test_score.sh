#!/usr/bin/env bash
export LD_LIBRARY_PATH="/opt/evo2-env/lib/python3.12/site-packages/torch/lib:/opt/cuda/lib"
export NVTE_ALLOW_UNSAFE_PICKLE_EXTRA_STATE=1
export PYTHONIOENCODING=utf-8
/opt/evo2-env/bin/python - << "PYEOF"
import time, json, random
from pathlib import Path
from evo2 import Evo2
PROJ = Path("/mnt/c/Users/steve/Projects/HSV-2 pipeline")
genome = "".join(l.strip() for l in (PROJ/"data/raw/NC_001798.2.fasta").read_text().splitlines() if not l.startswith(">")).upper()
model = Evo2("evo2_1b_base")
print("loaded", flush=True)

# time one region LL + one ablation pair
rseq = genome[1802:2302]          # RL2 promoter, 500 bp
ds = genome[2302:2302+2048]       # downstream context
t0=time.time(); ll = model.score_sequences([rseq])[0]; t1=time.time()
print(f"region ll: {ll:.4f} in {t1-t0:.1f}s", flush=True)

t0=time.time()
abl = "".join(random.Random(42).sample(list(rseq), len(rseq)))
w1 = model.score_sequences([rseq + ds])[0]
w2 = model.score_sequences([abl + ds])[0]
t1=time.time()
print(f"ablation delta: {w1-w2:.4f} in {t1-t0:.1f}s", flush=True)
PYEOF