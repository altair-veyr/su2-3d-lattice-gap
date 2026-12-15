#!/bin/sh
# ROA4: rerun everything from the repository root (about 15 s, 1 thread).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D=review-osare-astra-4
mkdir -p $D/out
nice .venv/bin/python -B osare-astra-4/check.py > $D/out/check_rerun.out
diff osare-astra-4/check.out $D/out/check_rerun.out && echo "check.out: identical"
nice .venv/bin/python -B $D/indep_rational.py > $D/out/indep_rational.out
nice .venv/bin/python -B $D/toy_hyp2.py       > $D/out/toy_hyp2.out
nice .venv/bin/python -B $D/su2_2d_refine.py  > $D/out/su2_2d_refine.out
nice .venv/bin/python -B $D/flux_scaling.py   > $D/out/flux_scaling.out
nice .venv/bin/python -B review-osare-astra-3/indep_flux.py > $D/out/indep_flux_rerun.out
sha256sum osare-astra-4/README.md osare-astra-4/check.py osare-astra-4/check.out > $D/out/inputs.sha256
tail -n 1 $D/out/indep_rational.out
