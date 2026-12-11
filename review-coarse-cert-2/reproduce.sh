#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NCUT=10
review=review-coarse-cert-2
for beta in 6129 6667; do
    /usr/bin/time -f 'elapsed=%e s; peak RSS=%M KiB' timeout 900 nice -n 10 \
        .venv/bin/python -B -u "$review/cube.py" "$beta/10000" "$review/cube_b$beta.json" \
        > "$review/cube_b$beta.txt" 2>&1
done
nice -n 10 .venv/bin/python -B "$review/audit.py" > "$review/audit.txt"
