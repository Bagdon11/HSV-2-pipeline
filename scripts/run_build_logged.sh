#!/usr/bin/env bash
LOG="/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/fa_build.log"
bash "/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/build_flash_attn.sh" > "$LOG" 2>&1
echo "EXIT=$?"
grep -n -iE "error|failed" "$LOG" | head -20
echo "--- tail ---"
tail -25 "$LOG"
