#!/bin/sh
# Riproduzione (portatile, <= 3 thread, ~1 min in tutto). Output: out_gauss3d.txt, out_step2d.txt
cd "$(dirname "$0")"
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3
../.venv/bin/python -B gauss3d.py > out_gauss3d.txt 2>&1
../.venv/bin/python -B step2d.py > out_step2d.txt 2>&1
