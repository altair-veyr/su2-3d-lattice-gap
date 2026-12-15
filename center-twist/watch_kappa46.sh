#!/bin/bash
# workstation watcher (no agent needed): every 15 min, re-analyse out_prod and recompute kappa_eff(4 -> 6) and (3 -> 6 not here).
# Writes partial results each pass; when every tw_n4l*G2 job (4x8x4, mode 1) has its .done marker, writes the final
# files and KAPPA46_DONE, then exits.  Read-only on the job queue.  Launch: nohup ./watch_kappa46.sh > watch_kappa46.log 2>&1 &
cd "$(dirname "$0")" || exit 1
PY=$HOME/workstation-project/.venv/bin/python3
OUT=out_prod; R=kappa46
mkdir -p $R
NEED=$(grep -c '^tw_n4l[0-9]*G2' jobs_prod.txt)
while true; do
  have=$(grep '^tw_n4l[0-9]*G2' jobs_prod.txt | cut -d'|' -f1 | while read n; do [ -e $OUT/logs/$n.done ] && echo x; done | wc -l)
  nice -n 15 $PY twist_analyze.py $OUT > $R/analysis_partial.txt 2>&1
  nice -n 15 $PY kappa_from_mc.py --fine $R/analysis_partial.txt --nfine 6 --coarse $R/analysis_partial.txt --ncoarse 4 \
      --json $R/kappa_4_6_partial.json > $R/kappa_4_6_partial.txt 2>&1
  echo "$(date '+%F %T') n4 G2 done $have / $NEED"
  if [ "$have" -ge "$NEED" ]; then
    cp $R/analysis_partial.txt $R/analysis_final.txt
    cp $R/kappa_4_6_partial.txt $R/kappa_4_6_final.txt; cp $R/kappa_4_6_partial.json $R/kappa_4_6_final.json
    touch $R/KAPPA46_DONE; echo "final written"; exit 0
  fi
  sleep 900
done
