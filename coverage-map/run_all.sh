#!/bin/bash
# Reproduces the outputs of coverage-map/ from the data in data/ (laptop, 1 thread, ~1-2 min).  From the project root:  bash coverage-map/run_all.sh
#  SECTIONS 2-4 (default): map2.py (out3_map.txt), kappa, queue progress (prod + n=8), flux analysis (out4_*).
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
# SECTION 5 (12 Dec 08:41 UTC snapshot: n = 12 and double twist): map5.py -> out5_map.txt (out3_map.txt is regenerated on the same data and now also contains n = 12 rows)
nice -n 10 $PY $C/map5.py > $C/out5_map.txt
# SECTION 4 (11 Dec, complete flux queue; data/out_flux, SNAPSHOT_FLUX.txt): needs map2_deltas.json from map2.py above
for n in 4 6; do rm -rf $C/data/out_flux_long_n$n; mkdir -p $C/data/out_flux_long_n$n; done
for f in $C/data/out_flux/fx_4x4x24_* $C/data/out_flux/fx_8x4x24_* $C/data/out_flux/fx_8x8x24_*; do ln -sf ../out_flux/$(basename $f) $C/data/out_flux_long_n4/$(basename $f); done
for f in $C/data/out_flux/fx_6x6x36_* $C/data/out_flux/fx_12x6x36_* $C/data/out_flux/fx_12x12x36_*; do ln -sf ../out_flux/$(basename $f) $C/data/out_flux_long_n6/$(basename $f); done
for n in 4 6; do nice -n 10 $PY flux-box/analyze_flux.py $C/data/out_flux_long_n$n --t $n --csv $C/out4_flux_energies_n$n.csv > $C/out4_flux_energies_n$n.txt; done
nice -n 10 $PY $C/nS_analyze2.py $C/data/out_flux --n 4,6,8 --beta 2.0719,2.2301,2.4216,2.6585,2.96,3.3579,2.8507,3.0798,3.7032,4.1442,4.7283,4.2744,5.3093 --mc 300 --csv $C/out4_nS.csv > $C/out4_nS.txt
nice -n 10 $PY $C/flux_analysis.py > $C/out4_flux_analysis.txt
# SECTION 6 (12 Dec): Astra criterion check (needs out4_flux_energies_n*.txt, out4_nS.csv, map5_deltas.json from the steps above)
nice -n 10 $PY $C/astra_check.py > $C/out6_astra.txt
if [ "${RUN_SECTION1:-0}" = "1" ]; then
  rm -rf $C/data/out_flux_long; mkdir -p $C/data/out_flux_long   # Section 1 used only the 31 long-torus files then available; now all 144 are linked
  for f in $C/data/out_flux/fx_*x24_* $C/data/out_flux/fx_*x36_*; do ln -sf ../out_flux/$(basename $f) $C/data/out_flux_long/$(basename $f); done
  nice -n 10 $PY $C/validate_quadrature.py > $C/out_validate_quadrature.txt
  nice -n 10 $PY $C/twist_table.py > $C/out_twist_table.txt
  nice -n 10 $PY $C/queue_progress.py > $C/out_queue_progress.txt
  nice -n 10 $PY flux-box/analyze_flux.py $C/data/out_flux_long --csv $C/out_flux_energies.csv > $C/out_flux_energies.txt
  nice -n 10 $PY $C/window_map.py > $C/out_window_map.txt
  nice -n 10 $PY $C/cost_estimates.py > $C/out_cost_estimates.txt
fi
# refresh the data (read-only on the workstation):
#   rsync -a --exclude ckpt --exclude logs workstation:<project root>/center-twist/out_prod/ $C/data/out_prod/ ; date -u > $C/data/SNAPSHOT_TIME.txt
#   scp workstation:<project root>/center-twist/jobs_n8.txt $C/data/
# SECTION 8 (17 Dec 2026): n = 12 complete at l_m = 9 (data: center-twist/out_prod_17dic)
nice -n 10 $PY $C/map8.py > $C/out8_map.txt
nice -n 10 $PY $C/astra8.py > $C/out8_astra.txt
nice -n 10 $PY $C/anom8.py > $C/out8_anom.txt
nice -n 10 $PY center-twist/twist_analyze.py $C/data8_out_prod > $C/out8_twist_analyze.txt
