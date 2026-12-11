#!/usr/bin/env python3
"""Driver of tube_mc (nested Monte Carlo of R_D(v)).  [numerico]  Laptop only, 4 processes, each batch well under 10 min.
usage: .venv/bin/python tube-lemma/run_tube.py SET [target_seconds]     SET in A8 A6 B4 B6 C D V E F
Output: tube-lemma/out/<name>_s<seed>.txt (one line per boundary: FA FB x0 fd0 wl).  beta(n, l_m) as in center-twist/gen_twist_jobs.py."""
import math, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); EXE = os.path.join(HERE, "tube_mc"); OUT = os.path.join(HERE, "out")
def beta_of(n, lm):
    A = 1.586 * lm; return (6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
def nint(n, w, var):
    if var == 1 and w >= n: return 3 * n * 2 * n * n
    lo, hi = (0, w) if var == 1 else (1, w - 1); k = hi - lo + 1
    return 2 * n * (2 * w * k + k * k)
SETS = {  # (n, l_m, w, variant, seeds)
 "A8": [(2, 8, 1, 1, 4), (4, 8, 2, 1, 4), (6, 8, 3, 1, 4)],
 "A6": [(2, 6, 1, 1, 4), (4, 6, 2, 1, 4), (6, 6, 3, 1, 4)],
 "B4": [(4, 8, 1, 1, 2), (4, 8, 3, 1, 2), (4, 8, 2, 2, 2), (4, 8, 3, 2, 2), (4, 8, 4, 1, 2), (3, 8, 1, 1, 2), (3, 8, 2, 1, 2), (2, 8, 2, 1, 2)],
 "B6": [(6, 8, 1, 1, 2), (6, 8, 2, 1, 2), (6, 8, 4, 1, 2), (6, 8, 5, 1, 2), (6, 8, 3, 2, 2), (6, 8, 4, 2, 2)],
 "C":  [(2, 10, 1, 1, 2), (4, 10, 2, 1, 2), (6, 10, 3, 1, 2), (8, 8, 4, 1, 2)],
 "D":  [(2, 12, 1, 1, 1), (2, 16, 1, 1, 1), (2, 20, 1, 1, 1), (2, 28, 1, 1, 1)],
 "V":  [(6, 6, 6, 1, 4)],
 "F":  [(8, 8, 4, 2, 4), (4, 10, 2, 2, 2), (6, 10, 3, 2, 2)],   # open half-side tubes: n = 8 at l_m = 8, n = 4, 6 at l_m = 10
 "E":  [(6, 8, 3, 1, 4), (4, 8, 2, 1, 4)],   # extra statistics with longer inner chains (seeds 5-8, nmeas = 2400)
}
name = sys.argv[1]; target = float(sys.argv[2]) if len(sys.argv) > 2 else 150.0
jobs = []
for (n, lm, w, var, ns) in SETS[name]:
    b = beta_of(n, lm); m = 16 if b < 2.3 else (24 if b < 4 else 32); ntherm, nmeas, nsep = 30, 600, 5
    if name == "D": nmeas = 4000
    if name == "E": nmeas = 2400
    tb = 0.25e-6 * (m * (ntherm + nmeas) * nint(n, w, var) + 2 * nsep * 3 * 2 * n ** 3)     # seconds per boundary (measured ~0.2 us per link update)
    nb = max(20, int(target / tb))
    for sd in range(1 + (4 if name == "E" else 0), ns + 1 + (4 if name == "E" else 0)):
        out = os.path.join(OUT, f"n{n}_l{lm}_w{w}_v{var}_s{sd}.txt")
        if os.path.exists(out): os.remove(out)
        jobs.append([EXE, f"{b:.4f}", str(n), str(2 * n), str(n), str(w), str(var), str(nb), str(nsep), "1000", str(m), str(ntherm), str(nmeas), str(sd), out])
run = []; t0 = time.time()
while jobs or run:
    run = [p for p in run if p.poll() is None]
    while jobs and len(run) < 4: run.append(subprocess.Popen(["timeout", "590"] + jobs.pop(0)))
    time.sleep(1)
print(name, "done in", round(time.time() - t0), "s")
