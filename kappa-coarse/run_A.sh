#!/bin/bash
# launch A: n=2 all l_m, n=3 l_m 4-8 (sweeps from plan_nblocks.json)
cd kappa-coarse; PY=.venv/bin/python
nice -n 10 $PY kc_run.py out_prod 2 4,5,6,7,8,9,10,11,12,14,16,18,20,22,24,26,28,30,32 10 2000 500 plan_nblocks.json
nice -n 10 $PY kc_run.py out_prod 3 4,5,6,7,8 10 2000 500 plan_nblocks.json
