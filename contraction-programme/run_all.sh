#!/bin/bash
# contraction-programme: portatile, <= 3 thread, nice; ogni script < 1 min. Output in out/.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
P=../.venv/bin/python
nice -n 10 $P theorem_A_constant.py > /dev/null
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 nice -n 10 $P jacobian_spectrum.py > /dev/null
nice -n 10 $P slaving.py > /dev/null
nice -n 10 $P improved_action.py > /dev/null
nice -n 10 $P perturbative_line.py > /dev/null
