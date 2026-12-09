#!/usr/bin/env python3
"""Crossing points of the doubling defect: beta_c(n) where Delta(n;beta) = 1/20, and the physical box size Lambda_c = g^2 L = 4n/beta_c.
[numerical; input delta-map/out/delta_table.csv]. Linear interpolation between grid nodes of Delta and of Delta -+ k sigma.
Also: Delta(n) at equal physical size Lambda = 4n/beta (n = 4 vs 6), interpolated in beta.   Usage: crossings.py [CSV]"""
import csv, sys, numpy as np
fn = sys.argv[1] if len(sys.argv) > 1 else "delta-map/out/delta_table.csv"
R = [r for r in csv.DictReader(open(fn))]
T = 0.05
def cross(b, y):
    """smallest beta after which y stays above T (last upward crossing), linear interpolation; None if never above"""
    idx = [i for i in range(1, len(b)) if y[i - 1] < T <= y[i]]
    if not idx or y[-1] < T: return None
    i = idx[-1]; return b[i - 1] + (T - y[i - 1]) * (b[i] - b[i - 1]) / (y[i] - y[i - 1])
print("n | beta_c (Delta=1/20) | 1-sigma range | 3-sigma range | Lambda_c = 4n/beta_c (1-sigma range)")
D = {}
for n in sorted({int(r["n"]) for r in R}):
    rows = sorted([r for r in R if int(r["n"]) == n], key=lambda r: float(r["beta"]))
    b = np.array([float(r["beta"]) for r in rows]); d = np.array([float(r["Delta"]) for r in rows]); e = np.array([float(r["Delta_err"]) for r in rows])
    D[n] = (b, d, e)
    c = cross(b, d); lo1 = cross(b, d + e); hi1 = cross(b, d - e); lo3 = cross(b, d + 3 * e); hi3 = cross(b, d - 3 * e)
    f = lambda v: f"{v:.3f}" if v else "  -  "
    L = lambda v: f"{4 * n / v:.2f}" if v else " - "
    print(f"{n} | {f(c)} | [{f(lo1)}, {f(hi1)}] | [{f(lo3)}, {f(hi3)}] | {L(c)} ([{L(hi1)}, {L(lo1)}])")
print("\nDelta at equal physical size Lambda = 4n/beta (interpolated; n=4 vs n=6):")
print("Lambda | Delta(4) +- | Delta(6) +-")
for Lam in (8.0, 7.0, 6.5, 6.0, 5.5, 5.0, 4.8):
    out = []
    for n in (4, 6):
        b, d, e = D[n]; bb = 4 * n / Lam
        out.append(f"{np.interp(bb, b, d):.3f} +- {np.interp(bb, b, e):.3f} (beta {bb:.2f})" if bb <= b[-1] else "   n/a   ")
    print(f"{Lam:.1f} | " + " | ".join(out))
