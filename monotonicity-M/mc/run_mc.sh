#!/bin/bash
# Energia di placchetta ad alta statistica nella finestra t = N/beta in [1,6; 2,5], N = 4, 6, con riferimento
# N_ref = 8 (beta <= 2,5) o 12 (beta >= 2,9) come sostituto di e_inf (t_ref >= 3,2).
# 15 run, 3 processi a 1 thread (nice 10), ~18,5 min ciascuno (tetto 20), ~93 min in tutto. Uscita: raw/e_<N>_<beta>.txt
cd "$(dirname "$0")"
declare -A BS=( [4]=22500 [6]=6750 [8]=2850 [12]=825 )
i=0
for task in "4 2.2" "8 2.2" "6 3.3"  "12 3.3" "4 1.9" "8 1.9"  "6 2.9" "12 2.9" "4 2.5"  "8 2.5" "6 2.5" "6 3.75"  "12 3.75" "4 1.6" "8 1.6"; do
  set -- $task; i=$((i+1))
  echo "$1 $2 20000 2000 ${BS[$1]} $((20261300+i)) raw/e_$1_$2.txt"
done > tasks.txt
nice -n 10 xargs -P 3 -L 1 timeout 1180 ./su2hb < tasks.txt   # tetto rigido 19 min 40 s per run (i bin gia' scritti restano validi)
date > raw/DONE
