#!/bin/bash
# Reproduces the outputs of coverage-map/ from the data in data/ (laptop, 1 thread, ~1-2 min).  From the project root:  bash coverage-map/run_all.sh
#  SECTIONS 2-3 (default): map2.py (out3_map.txt), kappa, queue progress (prod + n=8).
#  SECTION 1 (10 Dec): set RUN_SECTION1=1 to regenerate its outputs (out_validate_quadrature, out_twist_table, out_window_map, ...) with the CURRENT data/:
#     the numbers then differ from the README section 1 (written on the 10 Dec snapshot); by default those files are left frozen.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=.venv/bin/python; C=coverage-map
# SECTION 3 (11 Dec 10:17 UTC, n = 8 complete): map2.py -> out3_map.txt (out2_map.txt stays frozen at the 07:17 snapshot of Section 2)
nice -n 10 $PY $C/map2.py > $C/out3_map.txt
nice -n 10 $PY center-twist/twist_analyze.py $C/data/out_prod > $C/out3_twist_analyze.txt 2>&1
for p in "4 6" "6 8" "4 8"; do set -- $p; nice -n 10 $PY kappa-coarse/kappa_from_mc.py --fine $C/out3_twist_analyze.txt --nfine $2 --coarse $C/out3_twist_analyze.txt --ncoarse $1 --nmc 4000 > $C/out3_kappa_$1_$2.txt; done
nice -n 10 $PY $C/queue_progress.py data/jobs_prod.txt > $C/out2_queue_progress_prod.txt
nice -n 10 $PY $C/queue_progress.py data/jobs_n8.txt > $C/out2_queue_progress_n8.txt
if [ "${RUN_SECTION1:-0}" = "1" ]; then
  nice -n 10 $PY $C/validate_quadrature.py > $C/out_validate_quadrature.txt
  nice -n 10 $PY $C/twist_table.py > $C/out_twist_table.txt
  nice -n 10 $PY $C/queue_progress.py > $C/out_queue_progress.txt
  nice -n 10 $PY flux-box/analyze_flux.py $C/data/out_flux_long --csv $C/out_flux_energies.csv > $C/out_flux_energies.txt
  nice -n 10 $PY $C/window_map.py > $C/out_window_map.txt
  nice -n 10 $PY $C/cost_estimates.py > $C/out_cost_estimates.txt
fi
# refresh the data (read-only on the workstation):
#   rsync -a --exclude ckpt --exclude logs workstation:center-twist/out_prod/ $C/data/out_prod/ ; date -u > $C/data/SNAPSHOT_TIME.txt
#   scp workstation:center-twist/jobs_n8.txt $C/data/
