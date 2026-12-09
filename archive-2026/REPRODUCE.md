# REPRODUCE — how to redo each verification of the paper

Paper: `paper-2026/paper.tex` (Appendix C, "Reproducibility"). All paths are relative to the project root `mass_gap_YM/`
(in the tarball: `mass_gap_YM/`). Commands below were **run on the laptop on 5 Dec 2026** (environment: `ENVIRONMENT.md`);
"outcome" is what was observed, and "byte-identical" means `cmp` against the log stored in the archive. Write outputs to a
scratch directory unless you intend to overwrite the stored logs (the stored logs are what the SHA-256 hashes refer to).

## 0. Setup and integrity

```bash
cd mass_gap_YM
sha256sum -c --quiet archive-2026/MANIFEST.sha256 && echo MANIFEST OK        # all archived files unchanged
python3 -m venv .venv && .venv/bin/pip install numpy==2.5.5 scipy==1.18.1     # only if no .venv is shipped; no other package is needed
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
S=$(mktemp -d)                                                                # scratch output directory
```
Level-1 scripts that use only `fractions`/`decimal` (items 1.3, 1.4, 1.6, 1.7) do not need numpy at all.

## Level 1 — verify the inequalities from the archived data (laptop, 1 thread)

| # | Command | Expected outcome (observed) | Time |
|---|---|---|---|
| 1.1 | `.venv/bin/python -B review-band-grid-2-full/rebuild_all.py --json $S/report.json > $S/rebuild.out` | last line `# soglie passate: ds=3 0.031=16 0.050=23` (cells passing delta_s / 0.031 / 0.050 out of 23); `max|input diff|=2.256e-26`, `max|FF diff|=9.219e-13`, discrepancies 0/23. `rebuild.out` and `report.json` byte-identical to `review-band-grid-2-full/rebuild_all.out`, `report.json` | 98 s |
| 1.2 | `(cd band-grid-2 && ../.venv/bin/python -B ff-opus-replay.py points-final.log cells-final.log > $S/ffreplay.log)` | last line `cells 23, subinterval maps 408, passing (delta_s, 0.031, 0.050): [3, 16, 23]`; byte-identical to `band-grid-2/ff-opus-replay.log` | <1 min |
| 1.3 | `.venv/bin/python -B review-lemmaV-gpt/recompute.py > $S/rec.out` | byte-identical to `review-lemmaV-gpt/recompute.out`; m(S) > 0.544 / 0.227 / 0.019 (constants of Section 4) | seconds |
| 1.4 | `(cd review-sa-bh && ../.venv/bin/python -B bh_constants.py $S/bh.out)` | `FAILED: none` (the last printed line is `weakest proved bound: [1.029185569625102, 1.029185569625103]; m(S) > 1.02918`); `$S/bh.out` byte-identical to `review-sa-bh/bh_constants.out` | seconds |
| 1.5 | `(cd review-sa-bh-gpt && ../.venv/bin/python -B verify.py > $S/gptbh.out)` | ends `Tutti i controlli superati / All checks passed` (2593 bytes). NOTE: the stored `review-sa-bh-gpt/verify.out` is **empty (0 bytes)**; do not compare against it | seconds |
| 1.6 | `(cd complete-theory && ../.venv/bin/python -B lemma_v.py > $S/lv.out); cmp $S/lv.out complete-theory/out/lemma_v.txt` | byte-identical (Lemma V constants) | <1 s |
| 1.7 | `(cd review-lemmaV && ../.venv/bin/python -B rlv_check.py > $S/rlv.out); cmp $S/rlv.out review-lemmaV/out/rlv_check.txt` | byte-identical | <1 s |
| 1.8 | `g++ -std=c++20 -O3 lemma-u1/count_cuts.cpp -o $S/count_cuts && $S/count_cuts > $S/cuts.txt && (cd lemma-u1 && ../.venv/bin/python -B verify_certificate.py < $S/cuts.txt)` | no assertion error; vertex orbits at thresholds 1/20 and 31/1000 printed, e.g. `threshold 1/20, vertex 3 ... 0.001025373 0.003393068 0.007582386` and `threshold 31/1000, vertex 3 ... 0.000495915 0.002083821 0.009265584` (App. A table). SHA-256 of `cuts.txt`: `43e6a0546b12b70a7560bacdde85c897ff8d8df41f9ed0701b7470b5e5bef89f` (`-march=native` is not needed) | 0.3 s + seconds |
| 1.9 | `(cd review-lemma-M && ../.venv/bin/python -B replay.py > $S/rep.out); cmp $S/rep.out review-lemma-M/replay.out` | byte-identical (replay of the Lemma M certificate traces from `lemma-M/out/cert2_*_200.json`) | 46 s |
| 1.10 | `(cd insertion-proof && ../.venv/bin/python -B check_code.py)` | last line `ALL CODE CHECKS PASSED`. The stored `check_code.log` differs from a rerun in the printed sample lines (random samples), not in the verdict | ~2 s |
| 1.11 | `(cd insertion-proof && ../.venv/bin/python -B check_exact.py)` and `check_float.py` | `ALL EXACT CHECKS PASSED` (stored `check_exact.log`: includes a 69 s and a 6 s sub-check). **Not rerun by the archiver** (time), outcome taken from the stored log | minutes |
| 1.12 | `export PATH=$HOME/.elan/bin:$PATH; cd lean-pilot && lake env lean LeanPilot/SpectralV.lean` | no output, exit code 0 (compiles; needs the Mathlib build tree `.lake/`, **not archived**, see `ENVIRONMENT.md`). `lake build` would write into `.lake/` and was not run; per `lean-pilot/README.md` it passes without `sorry` (axioms: `propext`, `Classical.choice`, `Quot.sound`) | 12 s, ~2 GB |

Items not rerun by the archiver (verify from the stored logs or rerun at will): `seed-reimpl/` tests (`tests/test_single.py`
~1 min, `test_pair.py` ~2 min, `test_single_2x2.py` ~1 h, `test_torus44.py` <1 s); `twobytwo.py` ~3.5 min, `fourbyfour.py`
~2 min, `chain.py` (commands in `seed-reimpl/README.md`, lines "Riproduzione"); `lemma-M` pipeline (`tmfloat.py`, `cert_traces.py`
~11 s per beta, 81 betas: commands in `lemma-M/README.md`); `review-opus/*.py` and `review-cff4/*.py`, `review-e10/*.py`
(static/rational audits of the CFF4/E10 kernels, each with a stored `.log`).

## Level 2 — regenerate the data from the kernels (workstation, hours)

These steps ran on the 32-thread workstation; **they are not expected to be reproducible bit for bit on other hardware** (see
`ENVIRONMENT.md`). The archive contains the producer code and the final summary logs but **not** the per-stage logs.

```bash
# cells in [1.50,1.60]: about 66 min with 28 threads; needs the CFF4/E10 kernels of certify-ff/ (README of band-grid/)
cd band-grid && bash run-grid.sh
# cells in [1.60,1.80]: stages support -> purity -> final (README of band-grid-2/; ~13 s per beta for Rayleigh support and for E6 purity, 1 thread)
cd band-grid-2 && bash build-grid.sh support && bash build-grid.sh purity && bash build-grid.sh final
```
`build-grid.sh final` also needs `band-grid-2/lemma-data/` (a copy of `lemma-M/out/cert2_*_200.json`, not archived as a separate
directory: `mkdir band-grid-2/lemma-data && cp lemma-M/out/cert2_*_200.json band-grid-2/lemma-data/`, per `band-grid-2/README.md`), and `su2-traces/electric.so` compiled from `su2-traces/electric.cpp`
(README of `su2-traces/`). Level 2 tests reproducibility under (H2)-(H3) of the paper; it does not test the correctness of the kernels.
The expected final outputs are `band-grid/cells-final.log` and `band-grid-2/cells-final.log` / `points-final.log`; compare with the
SHA-256 values in `MANIFEST.sha256` (the 14 hashes printed in Appendix C of the paper were all checked to match on 5 Dec 2026).

## Checking the paper's own hashes
```bash
sed -n '/^a574692d/,/^1fb1da/p;/^b4bde7f/p' paper-2026/paper.tex | grep -E '^[0-9a-f]{64}' | sha256sum -c      # all OK
```
Note: `paper-2026/paper.tex` and `paper.pdf` hashes in `MANIFEST.sha256` are those of the snapshot of 5 Dec 2026; later edits change them.
