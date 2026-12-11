#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 NCUT=10
mkdir -p out
beta=${1:-7359/10000}
ep=${2:-8}
el=${3:-14}
tag=b${beta//\//_}_EP${ep}
pids=()
for e in 0 1 2 3; do
    (
        ulimit -v 950000
        /usr/bin/time -f 'elapsed=%e maxrss_kib=%M' -o "out/${tag}_e${e}.time" \
            timeout 840s nice -n 10 ../.venv/bin/python -u ../coarse-cert/t4sector.py \
            "$beta" "$e" "$ep" "$el" "out/${tag}_e${e}.json"
    ) > "out/${tag}_e${e}.log" 2>&1 &
    pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
((failed == 0))
../.venv/bin/python ../coarse-cert/t4combine.py "$tag" > "out/${tag}_comb.txt"
cmp "out/${tag}_comb.txt" "../coarse-cert/out/${tag}_comb.txt"
printf 'cmp: identical\n'
sha256sum "out/${tag}_comb.txt" "../coarse-cert/out/${tag}_comb.txt"
cat "out/${tag}_comb.txt"
