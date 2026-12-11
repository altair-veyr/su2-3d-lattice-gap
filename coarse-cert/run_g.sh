#!/bin/bash
# usage: run_g.sh tag L1 L2 beta m EP EL NCUT  -> 4 sectors in parallel (<=4 threads, nice 10) then t4comb3.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"; tag=$1; L1=$2; L2=$3; b=$4; m=$5; EP=$6; EL=$7; NC=$8
for e in 0 1 2 3; do NCUT=$NC nice -n 10 ../.venv/bin/python -u t4gen.py $L1 $L2 $b $e $EP $EL $m out/${tag}_e$e.json > out/${tag}_e$e.log 2>&1 & done; wait
../.venv/bin/python t4comb3.py $tag | tee out/${tag}_c3.txt
