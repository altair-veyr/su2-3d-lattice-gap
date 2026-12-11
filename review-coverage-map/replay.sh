#!/bin/bash
# Run from the repository root, with an isolated copy of the pipeline.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
root=$PWD
replay=$(mktemp -d "$root/review-coverage-map/replay.XXXXXX")
trap 'rm -rf -- "$replay"' EXIT
mkdir "$replay/coverage-map"
cp coverage-map/*.py coverage-map/run_all.sh "$replay/coverage-map/"
ln -s "$root/coverage-map/data" "$replay/coverage-map/data"
for directory in .venv center-twist kappa-coarse lemma-N fixed-box flux-box; do
    ln -s "$root/$directory" "$replay/$directory"
done
(
    cd "$replay"
    timeout 600 bash coverage-map/run_all.sh
)
for output in out_validate_quadrature.txt out_twist_table.txt twist_table.json out_queue_progress.txt out_flux_energies.txt out_flux_energies.csv out_window_map.txt out_cost_estimates.txt; do
    if cmp -s "coverage-map/$output" "$replay/coverage-map/$output"; then
        printf '%s identical\n' "$output"
    else
        diff -u "coverage-map/$output" "$replay/coverage-map/$output" || test "$?" -eq 1
    fi
done
