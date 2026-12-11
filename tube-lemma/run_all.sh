#!/bin/bash
# Reproduces all the runs (laptop, 4 processes at a time, every process under 10 min (timeout 590 s); whole chain about 1 h).  [numerico]
# From the project root:  bash tube-lemma/run_all.sh        (the second argument of run_tube.py is a nominal time target, the real time is ~4x)
cd "$(dirname "$0")" && gcc -O3 -march=native -o tube_mc tube_mc.c -lm || exit 1
PY=../.venv/bin/python
[ "$1" = "skipA8" ] || $PY run_tube.py A8 150 > out/log_A8.txt 2>&1
$PY run_tube.py B6 50 > out/log_B6.txt 2>&1
$PY run_tube.py B4 40 > out/log_B4.txt 2>&1
$PY run_tube.py C 50  > out/log_C.txt 2>&1
$PY run_tube.py E 140 > out/log_E.txt 2>&1
$PY run_tube.py D 40  > out/log_D.txt 2>&1
$PY run_tube.py A6 40 > out/log_A6.txt 2>&1
$PY run_tube.py F 140 > out/log_F.txt 2>&1
$PY analyze.py > out_analysis.txt
