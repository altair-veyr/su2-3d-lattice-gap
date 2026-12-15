#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out=review-monotonicity-M
for entry in 'ising_twist.py out_ising_twist.txt ising' 'mc/analyze.py mc/out_mc.txt mc'; do
    read -r script reference name <<< "$entry"
    nice -n 10 timeout 240 .venv/bin/python "monotonicity-M/$script" > "$out/reproduced_$name.txt" 2> "$out/stderr_$name.txt"
    if cmp -s "monotonicity-M/$reference" "$out/reproduced_$name.txt"; then
        printf '%s: byte-identical\n' "$name"
    else
        diff -u "monotonicity-M/$reference" "$out/reproduced_$name.txt" || test "$?" -eq 1
    fi
done
nice -n 10 timeout 240 .venv/bin/python "$out/check.py" > "$out/out_checks.txt"
