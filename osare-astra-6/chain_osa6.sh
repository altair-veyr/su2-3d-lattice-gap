#!/bin/bash
# Workstation chain (no agent): wait until the n = 12, l_m = 9 queue (center-twist/jobs_n12l9.txt -> out_prod) has finished
# (its dispatcher gone AND out_prod/DONE written), then run Astra's OSA6 plan (osare-astra-6/jobs.txt, 416 jobs, ~166 core-h)
# into osare-astra-6/out. MAXJOBS 30, MAXLOAD 30. Launch: setsid nohup ./chain_osa6.sh > chain_osa6.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; CT=$ROOT/center-twist; HERE=$ROOT/osare-astra-6
log() { echo "$(date '+%F %T') $*"; }
log "waiting for the n12l9 queue (dispatcher gone and $CT/out_prod/DONE)"
while pgrep -f "bkg_queue.sh $CT/jobs_n12l9.txt" >/dev/null || [ ! -e "$CT/out_prod/DONE" ]; do sleep 300; done
log "n12l9 finished; starting OSA6 plan"; mkdir -p "$HERE/out"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $HERE/jobs.txt $HERE/out > $HERE/out/dispatcher.log 2>&1 < /dev/null & )
sleep 120; while [ ! -e "$HERE/out/DONE" ]; do sleep 300; done
log "OSA6 plan done"
