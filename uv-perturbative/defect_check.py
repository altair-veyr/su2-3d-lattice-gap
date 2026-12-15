#!/usr/bin/env python3
"""uv-perturbative / defect_check.py   [N, not reviewed]

One-loop prediction  X(n; beta) = X_inf(t_eff) + O(a^2),  t_eff = n/(beta - kappa_1),  kappa_1 = 0.6334,
tested on the noisier defect data (read-only):
  (a) L and e of osare-astra-6/out.txt (n = 4 vs 6 at the SAME nominal t = 1.6, 2, 2.5);
  (b) the periodic one-step defect Delta = D_2 (rupture/results-summary.txt, montecarlo-flux/delta_new.json).
For (a) the prediction for n = 6 is obtained from the n = 4 data alone, interpolated (linearly) in t_eff.
"""
import json
import math
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
K1 = 0.633383

# ---------------------------------------------------------------- (a) OSA6
rows = []
for line in (ROOT / "osare-astra-6/out.txt").read_text().splitlines():
    p = line.split()
    if len(p) > 10 and p[0] in ("4", "6") and "|" in p:
        try:
            n, b, t, lm, e, se, qe, L, sL, qL = (float(x) for x in p[:10])
        except ValueError:
            continue
        rows.append((int(n), b, t, lm, e, se, L, sL))
print("(a) osare-astra-6: n, beta, t, l_m, e±se, L±sL")
for r in rows:
    print("   %d %.4f %.4f %.3f  e=%+.4f±%.4f  L=%+.4f±%.4f" % r)


def interp_from_n4(col, scol, tq, kappa):
    r4 = sorted([r for r in rows if r[0] == 4], key=lambda r: 4 / (r[1] - kappa))
    x = np.array([4 / (r[1] - kappa) for r in r4])
    y = np.array([r[col] for r in r4])
    s = np.array([r[scol] for r in r4])
    if tq < x.min() or tq > x.max():
        return None
    i = np.searchsorted(x, tq) - 1
    i = min(max(i, 0), len(x) - 2)
    w = (tq - x[i]) / (x[i + 1] - x[i])
    return (1 - w) * y[i] + w * y[i + 1], math.hypot((1 - w) * s[i], w * s[i + 1])


print("\n   fixed nominal t, n = 4 -> 6: observed increment vs predicted (n = 4 curve read at t_eff of the n = 6 point)")
for tt in (1.6, 2.0, 2.5):
    r4 = [r for r in rows if r[0] == 4 and abs(r[2] - tt) < 1e-3][0]
    r6 = [r for r in rows if r[0] == 6 and abs(r[2] - tt) < 1e-3][0]
    for name, col, scol in (("L", 6, 7), ("e", 4, 5)):
        obs = r6[col] - r4[col]
        sobs = math.hypot(r6[scol], r4[scol])
        out = f"   t={tt}: {name}: observed {obs:+.4f}±{sobs:.4f}"
        for kap in (K1, 0.9):
            te6 = 6 / (r6[1] - kap)
            pr = interp_from_n4(col, scol, te6, kap)
            if pr is None:
                out += f" | kappa={kap}: t_eff(6)={te6:.3f} outside n=4 range"
            else:
                out += f" | kappa={kap}: pred {pr[0]-r4[col]:+.4f}±{math.hypot(pr[1], r4[scol]):.4f}"
        print(out)
print("   (L errors ~0.026, e errors ~0.11: at this precision the data cannot test an increment of a few 10^-2.)")

# ---------------------------------------------------------------- (b) periodic D_2
pat = re.compile(r"t=([\d.]+) L=(\d+) beta=(\d+) Delta=([\d.-]+) \+/-([\d.]+) quad=([\d.]+)")
D = []
for t, n, b, d, s, q in pat.findall((ROOT / "rupture/results-summary.txt").read_text()):
    D.append((int(n), float(b), float(d), math.hypot(float(s), float(q)), "rupture"))
for k, v in json.loads((ROOT / "montecarlo-flux/delta_new.json").read_text()).items():
    D.append((v["L"], float(v["beta"]), v["Delta"], v["stat"] * v["infl"], "flux"))
print("\n(b) periodic Delta = D_2(n, beta) (8 log Z_n - log Z_2n), sorted by nominal t")
for r in sorted(D, key=lambda r: (r[0] / r[1], r[0])):
    print("   n=%2d beta=%.0f t=%.4f  Delta=%+.4f±%.4f  (%s)" % (r[0], r[1], r[0] / r[1], r[2], r[3], r[4]))
sel = np.array([(n, b, d, s) for n, b, d, s, _ in D if n >= 3 and d > 3 * s])


def fitD(kappa):
    n, b, d, s = sel.T
    x = n / (b - kappa)
    X = np.vstack([np.ones_like(x), x, x * x]).T
    w = d / s
    c, *_ = np.linalg.lstsq(X * w[:, None], np.log(d) * w, rcond=None)
    return c, float(((((X @ c) - np.log(d)) * w) ** 2).sum())


grid = np.arange(-0.5, 2.0001, 0.005)
ch = np.array([fitD(k)[1] for k in grid])
kb = grid[ch.argmin()]
ok = grid[ch <= ch.min() + 1]
print(f"\n   fit ln Delta = quadratic in n/(beta-kappa), n >= 3, Delta > 3 sigma ({len(sel)} points):"
      f" kappa = {kb:.3f} [{ok.min():.3f},{ok.max():.3f}], chi2_min = {ch.min():.2f}/{len(sel)-4};"
      f" chi2(kappa=0) = {fitD(0)[1]:.2f}; chi2(kappa_1) = {fitD(K1)[1]:.2f}")
print("   t = 1 sequence n = 3, 4, 5 (beta = n): increments +0.51±0.08, +0.64±0.14 (positive, as predicted);")
c, _ = fitD(K1)
for n in (3, 4, 5):
    b = float(n)
    pr = math.exp(c[0] + c[1] * n / (b - K1) + c[2] * (n / (b - K1)) ** 2)
    print(f"     n={n}: fitted (kappa_1) Delta = {pr:.3f}")
print(f"     continuum Delta_inf(t=1) from the kappa_1 fit: {math.exp(c[0]+c[1]+c[2]):.2f}  (extrapolation, [S])")
