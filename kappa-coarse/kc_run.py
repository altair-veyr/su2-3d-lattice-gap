#!/usr/bin/env python3
"""Driver KC: runs center-twist/run_twist.py (not modified) on tori n x 2n x n, mode 1, for beta(n, l_m) on a grid of l_m,
17 uniform lambda nodes on [-1,1], output in OUTDIR (inside kappa-coarse/). Pool of 4 processes, each under `nice -n 10`.
Usage: kc_run.py OUTDIR n lm1,lm2,... NBLOCKS B [THERM=500] [--sweeps-file f.json]  (nblocks may be per-(n,lm) via json {"n,lm": nblocks})
beta(n, l_m) = same as center-twist/gen_twist_jobs.py (flux-box)."""
import sys, math, json, subprocess, os
import numpy as np
from multiprocessing import Pool
ROOT = "."
RUN = f"{ROOT}/center-twist/run_twist.py"
def beta_of(n, lm):
    A = 1.586 * lm; return (6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
def work(a):
    cmd = ["nice", "-n", "10", sys.executable, RUN] + [str(x) for x in a]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
if __name__ == "__main__":
    out, n = sys.argv[1], int(sys.argv[2]); lms = [float(v) for v in sys.argv[3].split(",")]
    nbl, B = int(sys.argv[4]), int(sys.argv[5]); therm = int(sys.argv[6]) if len(sys.argv) > 6 else 500
    per = json.load(open(sys.argv[7])) if len(sys.argv) > 7 else {}
    os.makedirs(out, exist_ok=True); jobs = []
    for lm in lms:
        b = beta_of(n, lm); nb = int(per.get(f"{n},{lm:g}", nbl))
        for l in np.linspace(-1, 1, 17):
            jobs.append((out, f"{b:.4f}", n, 2 * n, n, 1, f"{l:.6f}", 1, nb, B, therm, 1))
    with Pool(4) as p: p.map(work, jobs, chunksize=1)
