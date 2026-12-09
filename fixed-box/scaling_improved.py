#!/usr/bin/env python3
"""Threshold sizes with physical scale setting (coordinator, 9 Dec 2026) [numerical + literature fits, see lit-continuum/README.md].
Bare:      ℓ0 = 4n/β.
Glueball:  ℓ_m = L·m/1.586 with a·m = 6.3/β·(1 + 0.9/β) (bare-β fit, lit-continuum l.20)  ->  ℓ_m = 3.972·n/β·(1 + 0.9/β).
String:    ℓ_σ = L√σ/0.3351 with β_I·a√σ = 1.341 − 0.421/β_I, β_I = β·<½trU_p> (Teper eq. 67, valid β ≥ 3; plaquette = p_2n measured).
Crossing β for Δ = level from the Δ tables (linear interpolation).   Usage: scaling_improved.py"""
import csv, numpy as np
def load(fn, nn=None):
    out = {}
    for r in csv.DictReader(open(fn)):
        n = int(r["n"]); b = float(r["beta"])
        if nn and n not in nn: continue
        out.setdefault(n, []).append((b, float(r["Delta"]), float(r["p_2n"])))
    return {n: np.array(sorted(v)) for n, v in out.items()}
A = load("delta-map/out/delta_table.csv", {4, 6}); A.update(load("delta-map/out/delta2/table_8_10.csv")); A.update(load("delta-map/out/delta2/table_12.csv"))
def cross(b, y, T):
    idx = [i for i in range(1, len(b)) if y[i - 1] < T <= y[i]]
    if not idx or y[-1] < T: return None
    i = idx[-1]; return b[i - 1] + (T - y[i - 1]) * (b[i] - b[i - 1]) / (y[i] - y[i - 1])
print("level | n | beta_c | ℓ0 = 4n/β | ℓ_m (glueball) | ℓ_σ (string, β_I) ")
for T in (0.05, 0.1, 0.25, 0.5, 1.0):
    for n in sorted(A):
        b, d, p = A[n].T; c = cross(b, d, T)
        if c is None: continue
        pl = np.interp(c, b, p); bI = c * pl; asig = (1.341 - 0.421 / bI) / bI
        print(f"{T:.2f} | {n:2d} | {c:.3f} | {4*n/c:.2f} | {3.972*n/c*(1+0.9/c):.2f} | {n*asig/0.3351:.2f}")
    print()
