#!/bin/bash
# waits for the cube jobs, then C442 b=0.6667 sectors 2,3 and the final combinations
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while [ ! -f out/A222_b6667_10000_EP10_e3.json ]; do sleep 20; done
for e in 2 3; do NCUT=6 nice -n 10 ../.venv/bin/python -u t4gen.py 4 2 6667/10000 $e 8 12 4 out/C442_b6667_10000_EP8_e$e.json > out/C442_b6667_10000_EP8_e$e.log 2>&1 & done; wait
