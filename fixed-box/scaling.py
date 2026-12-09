#!/usr/bin/env python3
"""Scaling test at fixed physical size ℓ = 4n/β (coordinator, 9 Dec 2026) [numerical].
Inputs: delta-map/out/delta_table.csv (n = 4, 6, 8 from 0) and delta-map/out/delta2/table_{8_10,12}.csv (n = 8, 10, 12 from B0, Δ(B0)=0 assumed).
(1) ℓ at which Δ reaches levels 0.05, 0.1, 0.25, 0.5 (linear interpolation in β; ±1σ from Δ∓σ).
(2) One-step defect at fixed ℓ: D(n;β) = Δ(2n;2β) − Δ(n;β), pairs 4→8, 6→12 (and 5? no), on common nodes.
Usage: scaling.py"""
import csv, numpy as np
def load(fn, nn=None):
    out = {}
    for r in csv.DictReader(open(fn)):
        n = int(r["n"]); b = float(r["beta"])
        if nn and n not in nn: continue
        out.setdefault(n, []).append((b, float(r["Delta"]), float(r["Delta_err"])))
    return {n: np.array(sorted(v)) for n, v in out.items()}
A = load("delta-map/out/delta_table.csv", {4, 6})
A8old = load("delta-map/out/delta_table.csv", {8})
A.update(load("delta-map/out/delta2/table_8_10.csv")); A.update(load("delta-map/out/delta2/table_12.csv"))
def cross(b, y, T):
    idx = [i for i in range(1, len(b)) if y[i - 1] < T <= y[i]]
    if not idx or y[-1] < T: return None
    i = idx[-1]; return b[i - 1] + (T - y[i - 1]) * (b[i] - b[i - 1]) / (y[i] - y[i - 1])
print("(1) physical size ℓ = 4n/β where Δ reaches a level (1σ range); n = 8, 10, 12 from out_delta2 (integrated from B0)")
print("level | " + " | ".join(f"n={n}" for n in sorted(A)))
for T in (0.05, 0.1, 0.25, 0.5):
    row = []
    for n in sorted(A):
        b, d, e = A[n].T; c = cross(b, d, T); lo = cross(b, d + e, T); hi = cross(b, d - e, T)
        f = lambda v: f"{4*n/v:.2f}" if v else "-"
        row.append(f"{f(c)} [{f(hi)},{f(lo)}]")
    print(f"{T:.2f} | " + " | ".join(row))
print("\n(2) one-step defect at fixed ℓ: D = Δ(2n;2β) − Δ(n;β)  (errors added in quadrature)")
for n, m in ((4, 8), (6, 12)):
    b1, d1, e1 = A[n].T; b2, d2, e2 = A[m].T
    for b in b1:
        if b > 0 and np.any(np.isclose(b2, 2 * b)):
            j = np.where(np.isclose(b2, 2 * b))[0][0]; i = np.where(np.isclose(b1, b))[0][0]
            print(f"{n}->{m}  β={b:.3f} (ℓ={4*n/b:.2f}): Δ({n})={d1[i]:.4f}±{e1[i]:.4f}  Δ({m})={d2[j]:.4f}±{e2[j]:.4f}  D={d2[j]-d1[i]:+.4f}±{np.hypot(e1[i],e2[j]):.4f}")
