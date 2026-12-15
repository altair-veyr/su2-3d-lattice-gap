#!/bin/bash
# workstation chain (no agent): (1) wait until the current twist queue (jobs_prod.txt -> out_prod) writes out_prod/DONE;
# (2) start the n = 8 twist queue (jobs_n8.txt, l_m = 7, 8, 9, G1-G4, ~442 core-h) into the same out_prod (MAXJOBS 24, MAXLOAD 30);
# (3) when that one writes DONE, resume the paused flux dispatcher (SIGCONT to its pid, only if it is still our bkg_queue.sh on jobs_all.txt).
# Launch:  setsid nohup ./chain_n8.sh > chain_n8.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; OUT=$ROOT/center-twist/out_prod; FLUXPID=249928
log() { echo "$(date '+%F %T') $*"; }
log "waiting for $OUT/DONE (current twist queue)"
while [ ! -e "$OUT/DONE" ]; do sleep 300; done
log "twist queue done; starting n = 8 queue"
( cd $ROOT/backgrounds && MAXJOBS=24 MAXLOAD=30 nohup ./bkg_queue.sh $ROOT/center-twist/jobs_n8.txt $OUT > $OUT/dispatcher_n8.log 2>&1 < /dev/null & )
sleep 180
while [ ! -e "$OUT/DONE" ]; do sleep 300; done
log "n = 8 queue done"
if tr '\0' ' ' < /proc/$FLUXPID/cmdline 2>/dev/null | grep -q "bkg_queue.sh.*jobs_all.txt"; then
  kill -CONT $FLUXPID && log "flux dispatcher $FLUXPID resumed"
else
  log "flux dispatcher $FLUXPID not found: nothing resumed"
fi
