#!/bin/bash
# launch C: n=3 l_m 11,12,13,14,15,16
cd kappa-coarse; PY=.venv/bin/python
nice -n 10 $PY kc_run.py out_prod 3 11,12,13,14,15,16 10 2000 500 plan_nblocks.json
