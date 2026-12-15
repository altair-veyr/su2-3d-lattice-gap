#!/bin/bash
# Workstation (no agent), 14 Dec: give the n = 8 plan real priority. Suspend (SIGSTOP) the RUNNING n = 12 simulations
# (center-twist/hb3d_twist; their state stays in memory, nothing is lost), wait for seed-n8/out/DONE, then resume them (SIGCONT).
# The n12l9 dispatcher itself is already paused by fast_n8.sh and is resumed by it.
# Launch: setsid nohup ./hold_n12.sh > hold_n12.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
HERE=<project root>/seed-n8
log() { echo "$(date '+%F %T') $*"; }
PIDS=$(pgrep -f "center-twist/hb3d_twist" | tr '\n' ' ')
echo "$PIDS" > held_pids.txt
resume() { for p in $PIDS; do kill -CONT "$p" 2>/dev/null; done; log "n = 12 simulations resumed: $PIDS"; }
trap 'resume; exit 1' TERM INT
for p in $PIDS; do kill -STOP "$p"; done
log "suspended $(echo $PIDS | wc -w) n = 12 simulations: $PIDS"
while [ ! -e "$HERE/out/DONE" ]; do sleep 120; done
resume
