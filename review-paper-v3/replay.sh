#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset NOPOINTS
for job in n2 ff; do
    if [[ $job == n2 ]]; then args=(32 0.7); else args=(0.5 1.5 8); fi
    nice -n 10 /usr/bin/time -v -o "review-paper-v3/cells_${job}.time" \
        .venv/bin/python -B -u "full-band-corrected/cells_${job}.py" "${args[@]}" \
        > "review-paper-v3/cells_${job}.log"
done
