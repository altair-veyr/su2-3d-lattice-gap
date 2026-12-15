#!/bin/bash
# Workstation chain (no agent): (1) wait for the current n = 12 full-precision queue (jobs_1212.txt -> out_prod) to write out_prod/DONE;
# (2) run the G3/G4 anomaly check (jobs_anom.txt -> out_anom, ~42 core-h); (3) then n = 12 at l_m = 9, all geometries (jobs_n12l9.txt -> out_prod,
# ~1200 core-h). MAXJOBS 30, MAXLOAD 30. Launch: setsid nohup ./chain_1212b.sh > chain_1212b.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; CT=$ROOT/center-twist
log() { echo "$(date '+%F %T') $*"; }
log "waiting for $CT/out_prod/DONE (n = 12 full precision)"
while [ ! -e "$CT/out_prod/DONE" ]; do sleep 300; done
log "starting anomaly check"; mkdir -p "$CT/out_anom"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $CT/jobs_anom.txt $CT/out_anom > $CT/out_anom/dispatcher.log 2>&1 < /dev/null & )
sleep 120; while [ ! -e "$CT/out_anom/DONE" ]; do sleep 120; done
log "anomaly check done; starting n = 12 l_m = 9"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $CT/jobs_n12l9.txt $CT/out_prod > $CT/out_prod/dispatcher_n12l9.log 2>&1 < /dev/null & )
sleep 180; while [ ! -e "$CT/out_prod/DONE" ]; do sleep 300; done
log "n = 12 l_m = 9 done"
