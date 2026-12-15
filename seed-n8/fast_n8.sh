#!/bin/bash
# Workstation chain (no agent), 14 Dec: run the n = 8 plan plan NOW, ahead of the rest of the n = 12, l_m = 9 queue.
# Pauses (SIGSTOP) only the n12l9 DISPATCHER (it stops launching new jobs; its running jobs continue), lets the OSA6 queue take the
# freed slots, then resumes the dispatcher (SIGCONT) when seed-n8/out/DONE appears. (14 Dec, n = 8 along the rays of the v2 plan.)
# Launch: setsid nohup ./fast_n8.sh DISPATCHER_PID CHAIN_PID > fast_n8.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; HERE=$ROOT/seed-n8; DP=$1; CP=$2
log() { echo "$(date '+%F %T') $*"; }
resume() { kill -CONT "$DP" 2>/dev/null && log "n12l9 dispatcher $DP resumed"; }
trap 'resume; exit 1' TERM INT
[ -n "$CP" ] && kill "$CP" 2>/dev/null && log "old chain_osa6.sh ($CP) stopped"
kill -STOP "$DP" && log "n12l9 dispatcher $DP paused (running jobs continue)"
mkdir -p "$HERE/out"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $HERE/jobs_n8.txt $HERE/out > $HERE/out/dispatcher.log 2>&1 < /dev/null & )
log "n = 8 plan queue started ($(wc -l < $HERE/jobs_n8.txt) jobs)"
sleep 120; while [ ! -e "$HERE/out/DONE" ]; do sleep 120; done
log "n = 8 plan done"; resume
