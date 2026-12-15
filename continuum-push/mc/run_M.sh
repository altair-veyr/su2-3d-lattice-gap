#!/bin/bash
# Test numerico della congettura (M): energia di placchetta e_N(beta) su tori N^3, SU(2) Wilson 3D.
# Uso: ./run_M.sh   (3 processi a 1 thread, nice 10; ~12 min). Uscita: raw/eN_<N>_<beta>.txt
cd "$(dirname "$0")"
declare -A NM=( [2]=1000000 [3]=1000000 [4]=1000000 [6]=400000 [8]=100000 [12]=40000 )
declare -A BS=( [2]=2000 [3]=2000 [4]=2000 [6]=1000 [8]=500 [12]=250 )
i=0
for b in 0.5 1.0 1.5 2.0 2.5 3.0 3.5 4.0 5.0 6.5 9.0 14.0; do
 for N in 12 8 6 4 3 2; do
  i=$((i+1))
  echo "su2 3 $N $N $b 1.0 5000 ${NM[$N]} ${BS[$N]} 1 $((20261213+i)) raw/eN_${N}_${b}.txt"
 done
done > tasks_M.txt
nice -n 10 xargs -P 3 -L 1 ./gauge_ti < tasks_M.txt
echo done > raw/DONE
