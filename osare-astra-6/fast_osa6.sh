#!/bin/bash
# Workstation chain (no agent), 14 Dec: run the OSA6 v2 plan NOW, ahead of the rest of the n = 12, l_m = 9 queue.
# Pauses (SIGSTOP) only the n12l9 DISPATCHER (it stops launching new jobs; its running jobs continue), lets the OSA6 queue take the
# freed slots, then resumes the dispatcher (SIGCONT) when osare-astra-6/out/DONE appears. Replaces chain_osa6.sh (killed here).
# Launch: setsid nohup ./fast_osa6.sh DISPATCHER_PID CHAIN_PID > fast_osa6.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; HERE=$ROOT/osare-astra-6; DP=$1; CP=$2
log() { echo "$(date '+%F %T') $*"; }
resume() { kill -CONT "$DP" 2>/dev/null && log "n12l9 dispatcher $DP resumed"; }
trap 'resume; exit 1' TERM INT
[ -n "$CP" ] && kill "$CP" 2>/dev/null && log "old chain_osa6.sh ($CP) stopped"
kill -STOP "$DP" && log "n12l9 dispatcher $DP paused (running jobs continue)"
mkdir -p "$HERE/out"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $HERE/jobs.txt $HERE/out > $HERE/out/dispatcher.log 2>&1 < /dev/null & )
log "OSA6 v2 queue started ($(wc -l < $HERE/jobs.txt) jobs)"
sleep 120; while [ ! -e "$HERE/out/DONE" ]; do sleep 120; done
log "OSA6 v2 done"; resume
