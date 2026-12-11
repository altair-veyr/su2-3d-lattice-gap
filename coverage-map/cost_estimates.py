#!/usr/bin/env python3
"""Cost estimate [S] of extra twist measurements (same recipe as center-twist/gen_twist_jobs.py: N = 0.75 beta^2 n_stack / sigma^2 sweeps over the 17 nodes,
1.0 us per site-sweep with 24 parallel jobs, therm ignored).  G1: n^3 stack n;  G2: (n,2n,n) stack 2n;  G3: (n,2n,n) mode 2 stack n;  G4: (2n,2n,n) stack 2n.
Usage: .venv/bin/python coverage-map/cost_estimates.py > coverage-map/out_cost_estimates.txt"""
import math
def beta_of(n, lm):
    A = 1.586 * lm; return (6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
def cost(n, lm, g, sig):
    b = beta_of(n, lm); dims = {"G1": (n, n, n, n), "G2": (n, 2 * n, n, 2 * n), "G3": (n, 2 * n, n, n), "G4": (2 * n, 2 * n, n, 2 * n)}[g]
    Lx, Ly, Lt, nst = dims; return b, 0.75 * b * b * nst / sig ** 2 * Lx * Ly * Lt * 1e-6 / 3600
print("core-hours per (n, l_m, geometry) at the stated sigma(delta); l_m = 8 is the edge region; workstation 24 parallel jobs -> wall = core-h/24 (32 threads: /30)")
print(f"{'n':>3} {'l_m':>4} {'beta':>6} | {'G1 s=1e-3':>10} {'G2 s=1e-3':>10} {'G1+G2 s=1e-3':>13} {'G1+G2 s=2e-3':>13} | {'G3 s=2e-3':>10} {'G4 s=2e-3':>10}")
for n in (4, 6, 8, 12, 16):
    for lm in (7, 8, 9):
        b, c1 = cost(n, lm, "G1", 1e-3); _, c2 = cost(n, lm, "G2", 1e-3); _, c1b = cost(n, lm, "G1", 2e-3); _, c2b = cost(n, lm, "G2", 2e-3)
        _, c3 = cost(n, lm, "G3", 2e-3); _, c4 = cost(n, lm, "G4", 2e-3)
        print(f"{n:>3} {lm:>4} {b:6.3f} | {c1:10.1f} {c2:10.1f} {c1+c2:13.1f} {c1b+c2b:13.1f} | {c3:10.1f} {c4:10.1f}")
