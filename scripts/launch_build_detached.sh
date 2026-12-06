#!/usr/bin/env bash
# Launch the flash-attn build detached from any session, log to Windows fs.
LOG="/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/fa_build.log"
PIDFILE="/tmp/fa_build.pid"
setsid nohup bash "/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/build_flash_attn.sh" > "$LOG" 2>&1 &
echo $! > "$PIDFILE"
echo "launched pid $(cat $PIDFILE), logging to scripts/fa_build.log"
