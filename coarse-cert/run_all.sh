#!/bin/bash
# usage: run_all.sh EP EL  ; runs all beta values, 4 sectors in parallel per beta (<=4 threads), nice 10
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"; EP=$1; EL=$2
for b in ${BETAS:-6129/10000 6667/10000 7359/10000 8287/10000 9614/10000 1.1709 1.3315 1.4360 1.5644}; do
  bb=$(python3 -c "from fractions import Fraction as F;print(F('$b'))"); tag=b${b//\//_}_EP$EP
  for e in 0 1 2 3; do nice -n 10 ../.venv/bin/python -u t4sector.py $bb $e $EP $EL out/${tag}_e$e.json > out/${tag}_e$e.log 2>&1 & done; wait
  ../.venv/bin/python t4combine.py $tag | tee out/${tag}_comb.txt
done
