#!/usr/bin/env bash
# Kill the 4-arch build tree, relaunch 120-only, detached.
pkill -f build_flash_attn.sh; pkill -f "ninja -v"; pkill -f "cicc"; sleep 2
pkill -f run_evo2_local.sh; sleep 1
setsid nohup bash "/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/run_evo2_local.sh" >/dev/null 2>&1 &
echo "relaunched: $!"