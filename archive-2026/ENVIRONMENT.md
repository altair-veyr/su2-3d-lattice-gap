# ENVIRONMENT — software and hardware actually used on the laptop (read-only queries, 5 Dec 2026)

Everything below was read with read-only commands (`--version`, `pip list`, `numpy.show_config()`, `uname`, `lscpu`, `free`).

| Item | Value |
|---|---|
| OS | Debian GNU/Linux 13 (trixie), kernel 6.12.118+deb13-amd64 (`uname -a`: `#1 SMP PREEMPT_DYNAMIC Debian 6.12.118-1 (2026-11-20) x86_64`) |
| CPU / memory | 13th Gen Intel Core i7-13620H, 16 logical CPUs; 15 GiB RAM |
| Python (project `.venv/`, also the system `python3`) | 3.13.5 (main, Aug 10 2026, GCC 14.2.0) |
| numpy | 2.5.5 (wheel build with GCC 14.2.1, Cython 3.3.1) |
| scipy | 1.18.1 |
| Other Python packages in `.venv/` | none (`pip list`: numpy, scipy, pip 25.1.1). No mpmath, sympy, flint, gmpy2: exact arithmetic uses `fractions`, `decimal` |
| BLAS / LAPACK | scipy-openblas 0.3.34.237.2 (OpenBLAS bundled in the numpy wheel; `USE64BITINT DYNAMIC_ARCH NO_AFFINITY Haswell MAX_THREADS=64`); runtime core selected on this CPU: `Haswell` (`OPENBLAS_VERBOSE=2`). Runs use `OPENBLAS_NUM_THREADS=1` |
| C/C++ compiler | gcc / g++ (Debian 14.2.0-19) 14.2.0; used for `lemma-u1/count_cuts.cpp`, `su2-traces/electric.cpp` (and the other `.cpp` helpers) |
| Lean | Lean 4.36.0 (x86_64-unknown-linux-gnu, commit 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9), Lake 5.0.0 (via elan; `lean-pilot/lean-toolchain` = `leanprover/lean4:v4.36.0`) |
| Mathlib | tag `v4.36.0`, commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842` (from `lean-pilot/lake-manifest.json`, which also pins aesop, batteries, Cli, importGraph, LeanSearchClient, plausible, proofwidgets, Qq). The Mathlib build tree `lean-pilot/.lake/` is 7.4 GB and is **not archived**; a reviewer must run `lake exe cache get` or build Mathlib |
| Locale | `it_IT.UTF-8` on the shell; scripts set `LC_ALL=C` where it matters |
| Thread settings | `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` for every Level-1 command |

Level-1 checks that were rerun on the laptop on 5 Dec 2026 and gave byte-identical logs: `rebuild_all.py` (output and JSON), `ff-opus-replay.py`,
`review-lemmaV-gpt/recompute.py`, `review-sa-bh/bh_constants.py`, `complete-theory/lemma_v.py`, `review-lemmaV/rlv_check.py`,
`review-lemma-M/replay.py` (details in `REPRODUCE.md`).

## What cannot be reconstructed for the workstation computations

The kernels (CFF4, CFB, E10), the Temple/purity/Rayleigh stages and the Lemma M traces were produced on the workstation
(32 threads, ~120 GB), not on this laptop. For those runs:
- **The exact software versions are not recorded in the archive** (Python/numpy/scipy/BLAS/compiler on the workstation were not queried: the host
  was not contacted for this archive). Floating-point sums in BLAS depend on the library build, the selected CPU core and the thread count;
  the READMEs record 1-thread runs but not the library build.
- Several stage logs exist **only on the workstation** (or in the external backup `workstation_backup/`, outside this archive): `band-grid/runs/`,
  `band-grid-2/runs/` (`purity-e6/`, `ray-support/`, `verify/`), most per-run `.log`/`.time` files of `certify-ff/` listed in
  `MANIFEST.md`. They are inputs of the cells but the final cell logs and the point logs are archived.
- Rigorous statements do not depend on these floating-point details **if** the interval/rational layers are correct (that is what the
  Level-1 replays test); the unverified parts are listed in the "Limits" columns of Table 3 of the paper (kernels inherited, not re-implemented).
- Timing/RSS figures in the READMEs are **numerical** measurements and are not certified.

### Update 7 Dec 2026 (workstation contacted, read-only queries)
- **workstation software, queried 7 Dec 2026:** Ubuntu 24.04.5 LTS, Linux 7.0.0-44-generic x86_64, AMD Ryzen AI Max+ 395; gcc 13.3.0;
  Python 3.12.3 in `~/mass_gap_YM/.venv`, numpy 2.5.5, scipy 1.18.1; BLAS/LAPACK scipy-openblas 0.3.34.237.2 (`USE64BITINT DYNAMIC_ARCH
  NO_AFFINITY SkylakeX MAX_THREADS=64`). numpy/scipy were installed in that venv on 26 Nov 2026 and not changed since, so runs after that
  date used these versions (the `certify-ff/` logs are dated 1 Dec); for earlier runs the version is not recorded.
- **workstation-only files retrieved** into the project and now hashed in `MANIFEST.sha256` (1262 files): `band-grid/runs/`,
  `band-grid-2/runs/`, `band-grid-2/lemma-data/`, `band-grid/reference/`, and the per-run `.log`/`.time` files of `certify-ff/`
  (copied without overwriting local files). The two bullets above on missing versions and workstation-only logs are superseded by this update.
- LaTeX build products of `paper-2026/` (`.aux .toc .out .blg .log`) are excluded from the manifest.
