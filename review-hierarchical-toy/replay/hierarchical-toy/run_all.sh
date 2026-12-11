#!/bin/bash
# portatile, 1 thread, nice. Output in out/.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P=../../../.venv/bin/python
nice -n 10 $P run_line.py > out/line_stdout.txt
nice -n 10 $P run_checks.py > out/checks_stdout.txt
HT_NMAX=250 HT_NG=1000 nice -n 10 $P run_checks.py > /dev/null
HT_NMAX=700 HT_NG=2400 nice -n 10 $P run_checks.py > /dev/null
nice -n 10 $P run_irrelevant.py > /dev/null
