#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
for pair in 'check_small small' 'check_decay decay' 'cert_gap cert'; do
    read -r script tag <<< "$pair"
    /usr/bin/time -f 'elapsed=%e s maxRSS=%M KiB' timeout 600 nice -n 10 \
        .venv/bin/python -Bu "constrained-hessian/$script.py" \
        > "review-constrained-hessian/output_$tag.txt" 2>&1
done
/usr/bin/time -f 'elapsed=%e s maxRSS=%M KiB' timeout 600 nice -n 10 \
    .venv/bin/python -Bu review-constrained-hessian/verify.py \
    > review-constrained-hessian/output_verify.txt 2>&1
