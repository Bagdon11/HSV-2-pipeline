#!/usr/bin/env bash
set -euo pipefail
export PATH="/root/.local/bin:$PATH"
uv pip install --python /opt/evo2-env/bin/python -q pybigwig
/opt/evo2-env/bin/python "/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/score_atrx.py"
