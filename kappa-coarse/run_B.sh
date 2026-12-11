#!/bin/bash
# launch B: n=3 l_m 8 (resume), 9, 10
cd kappa-coarse; PY=.venv/bin/python
nice -n 10 $PY kc_run.py out_prod 3 8,9,10 10 2000 500 plan_nblocks.json
