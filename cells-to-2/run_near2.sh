#!/bin/bash
# Workstation chain (no agent): refine [1.986,2.000] with new nodes 19945 (1.9945) and 19990 (1.9990) (jobs_near2.txt, 103 jobs),
# merge both, then collect_near2.py on OUT=cells-to-2/out_near2 (threshold 0.055202157913, tube L=6). Same structure as run_n1810.sh.
# Launch from cells-to-2/ (coordinator only; ~6-8 h on 32 threads):
#   MAXJOBS=32 MAXLOAD=32 setsid nohup ./run_near2.sh > out_near2.chain.log 2>&1 < /dev/null &
# Incremental saving: every job writes its own .ok/.done and jsonl rows; re-launching resumes (finished jobs are skipped).
# Nothing in out/, out_n1810/ or the existing scripts is touched: node 1986 is read from out/1986 by collect_near2.py.
cd "$(dirname "$0")" || exit 1
ROOT=$(cd .. && pwd); HERE=$ROOT/cells-to-2; OUT=$HERE/out_near2; PY=${PY:-$ROOT/.venv/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PY MAXJOBS=${MAXJOBS:-30} MAXLOAD=${MAXLOAD:-30}
log() { echo "$(date '+%F %T') $*"; }
mkdir -p "$OUT/logs"
log "queue start ($(grep -vc '^#' $HERE/jobs_near2.txt) jobs, MAXJOBS=$MAXJOBS)"
( cd $ROOT/backgrounds && ./bkg_queue.sh $HERE/jobs_near2.txt $OUT > $OUT/dispatcher.log 2>&1 < /dev/null )
[ -e "$OUT/DONE" ] || { log "queue did not finish"; exit 2; }
missing=$(for i in 19945 19990; do for n in bridge ray $(seq -f 'c%g' 0 47); do [ -e "$OUT/logs/osa11x_${i}_$n.done" ] || echo "${i}_$n"; done; done
          for i in 19860 19945 19990; do [ -e "$OUT/logs/osa11x_${i}_mid.done" ] || echo "${i}_mid"; done)
[ -z "$missing" ] || { log "jobs without .done: $missing"; exit 3; }
log "merge 19945 and 19990"
nice "$PY" -B "$HERE/run_par_near2.py" "$OUT" 19945 19990 merge > "$OUT/logs/merge_19945.log" 2>&1 &
nice "$PY" -B "$HERE/run_par_near2.py" "$OUT" 19990 20000 merge > "$OUT/logs/merge_19990.log" 2>&1 &
wait
[ -e "$OUT/19945/complete" ] && [ -e "$OUT/19990/complete" ] || { log "merge FAILED"; exit 4; }
log "collect_near2"
( cd $ROOT && nice "$PY" -B "$HERE/collect_near2.py" "$OUT" ) > "$OUT/SUMMARY_near2.txt" 2>&1; rc=$?
log "collect exit $rc: $(tail -1 $OUT/SUMMARY_near2.txt)"
touch "$OUT/CHAIN_DONE"
