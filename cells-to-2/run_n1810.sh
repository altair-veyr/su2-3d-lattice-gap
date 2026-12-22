#!/bin/bash
# Workstation chain (no agent), 17 Dec 2026: recompute node 1810 (jobs_n1810.txt, 51 jobs), merge it, then collect with
# collect_n1810.py on OUT=cells-to-2/out_n1810 (nodes 1827..1986 are symlinks to the certified out/, read-only).
# Launch from cells-to-2/:  setsid nohup ./run_n1810.sh > out_n1810.chain.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=$(cd .. && pwd); HERE=$ROOT/cells-to-2; OUT=$HERE/out_n1810; PY=$ROOT/.venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
log() { echo "$(date '+%F %T') $*"; }
mkdir -p "$OUT"
for i in 1827 1855 1882 1907 1930 1951 1970 1986; do [ -e "$OUT/$i" ] || ln -s "$HERE/out/$i" "$OUT/$i"; done
log "queue start ($(grep -vc '^#' $HERE/jobs_n1810.txt) jobs)"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 ./bkg_queue.sh $HERE/jobs_n1810.txt $OUT > $OUT/dispatcher.log 2>&1 < /dev/null )
[ -e "$OUT/DONE" ] || { log "queue did not finish"; exit 2; }
missing=$(for n in bridge ray mid $(seq -f 'c%g' 0 47); do [ -e "$OUT/logs/osa11n_1810_$n.done" ] || echo "$n"; done)
[ -z "$missing" ] || { log "jobs without .done: $missing"; exit 3; }
log "merge 1810"
nice "$PY" -B "$HERE/run_par_n1810.py" "$OUT" 1810 1827 merge > "$OUT/logs/merge_1810.log" 2>&1 || { log "merge FAILED"; exit 4; }
log "collect_n1810"
( cd $ROOT && nice "$PY" -B "$HERE/collect_n1810.py" "$OUT" ) > "$OUT/SUMMARY_n1810.txt" 2>&1; rc=$?
log "collect exit $rc: $(tail -1 $OUT/SUMMARY_n1810.txt)"
cmp -s "$OUT/1810/mid.json" "$HERE/out/1810/mid.json" && log "mid.json identical to the certified run" || log "mid.json DIFFERS from out/1810/mid.json"
touch "$OUT/CHAIN_DONE"
