#!/usr/bin/env python3
"""uv-perturbative / twist_fit.py   [N, not reviewed]

Question: is the n-dependence of the measured twist weights delta_G (coverage-map, Sections 5 and 7,
read-only from coverage-map/map7_deltas.json) at fixed physical size compatible with the one-loop
prediction  delta(n; beta) = Phi(t_eff) + O(a^2),  t_eff = n/(beta - kappa),  kappa_1 = 0.6334 ?

Fits (weighted least squares on ln delta, sigma_ln = sigma/delta, only points with delta > 3 sigma):
  M1: ln delta = p0 + p1 x + p2 x^2,         x = n/(beta - kappa)             (one-loop form)
  M2: same with x = (n/beta)(1 + kappa/beta)                                  (form of l_m)
  M3: M1 + c/n^2                                                               (tree-level a^2 term)
kappa profiled on a grid; 68% interval from Delta chi^2 = 1 (statistical only).
Then: fixed-t refinement increments eps_j = delta(2n;2beta) - delta(n;beta) predicted from the fit,
directly observed near-equal-t pairs, and the ray sums Sigma_j eps_j that a seed would have to absorb.
"""
import ast
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
D = json.loads((ROOT / "coverage-map/map7_deltas.json").read_text())
K1 = 0.633383  # one-loop, kappa_oneloop.py


def load(group, nmin):
    rows = []
    for k, v in D.items():
        n, b, g = ast.literal_eval(k)
        if g == group and n >= nmin and v["d"] > 3 * v["e"]:
            rows.append((n, b, v["d"], v["e"]))
    return np.array(sorted(rows))


def design(n, b, kappa, form, c2):
    x = n / (b - kappa) if form == "M1" else (n / b) * (1 + kappa / b)
    cols = [np.ones_like(x), x, x * x]
    if c2:
        cols.append(1.0 / n ** 2)
    return np.vstack(cols).T


def fit(rows, kappa, form="M1", c2=False):
    n, b, d, e = rows.T
    y = np.log(d)
    w = d / e
    X = design(n, b, kappa, form, c2)
    coef, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)
    chi2 = float(((((X @ coef) - y) * w) ** 2).sum())
    return coef, chi2


def profile(rows, form="M1", c2=False, grid=np.arange(-0.5, 2.5001, 0.0025)):
    chis = np.array([fit(rows, k, form, c2)[1] for k in grid])
    i = int(chis.argmin())
    ok = grid[chis <= chis[i] + 1.0]
    return grid[i], ok.min(), ok.max(), chis[i], chis


def phi(coef, x, c2=False, n=None):
    v = coef[0] + coef[1] * x + coef[2] * x * x
    if c2 and n is not None:
        v = v + coef[3] / n ** 2
    return math.exp(v)


print("=" * 100)
print("(A) kappa from the n-dependence of delta_G at fixed size (coverage-map/map7_deltas.json) [N]")
print("=" * 100)
best = {}
for group in ("G2", "G1"):
    for nmin in (4, 3):
        rows = load(group, nmin)
        if len(rows) < 6:
            continue
        ns = sorted(set(int(r[0]) for r in rows))
        for form, c2 in (("M1", False), ("M2", False), ("M1", True)):
            k, lo, hi, chi, _ = profile(rows, form, c2)
            npar = 4 + (1 if c2 else 0)
            dof = len(rows) - npar
            chi0 = fit(rows, 0.0, form, c2)[1]
            chi1 = fit(rows, K1, form, c2)[1]
            lab = form + ("+c/n^2" if c2 else "")
            print(f"{group} n>={nmin} {ns} pts={len(rows):2d} {lab:9s}: kappa = {k:6.3f} [{lo:6.3f},{hi:6.3f}]"
                  f"  chi2/dof = {chi:7.2f}/{dof}   chi2(kappa=0) = {chi0:8.1f}   chi2(kappa_1=0.633) = {chi1:7.1f}")
            best[(group, nmin, form, c2)] = k
print("Reading: kappa = 0 (no O(a) shift, i.e. 'flat at fixed nominal t') is excluded by a huge chi^2;")
print("the fitted shift sits between the one-loop 0.633 and the l_m calibration (0.9/beta in M2 form).")

print()
print("=" * 100)
print("(B) direct near-equal-t refinement pairs (no fit) [N]")
print("=" * 100)
rows = load("G2", 2)
allr = []
for k, v in D.items():
    n, b, g = ast.literal_eval(k)
    if g == "G2":
        allr.append((n, b, v["d"], v["e"]))
allr = sorted(allr)


def pick(n, t):
    c = [r for r in allr if r[0] == n]
    return min(c, key=lambda r: abs(r[0] / r[1] - t))


for (n1, n2, t) in ((2, 4, 1.5046), (4, 8, 1.5046), (3, 6, 1.43), (4, 8, 1.69), (6, 12, 1.78)):
    r1, r2 = pick(n1, t), pick(n2, t)
    t1, t2 = r1[0] / r1[1], r2[0] / r2[1]
    print(f" n {n1:2d} (beta {r1[1]:.4f}, t {t1:.4f}): {r1[2]:.5f}±{r1[3]:.5f}   ->   n {n2:2d} (beta {r2[1]:.4f}, t {t2:.4f}):"
          f" {r2[2]:.5f}±{r2[3]:.5f}   increment {r2[2]-r1[2]:+.5f}±{math.hypot(r1[3], r2[3]):.5f}")
print(" (t mismatch within a pair is <= 2.5%; n = 2 is at beta < 1.6, outside any weak-coupling regime)")

print()
print("=" * 100)
print("(C) one-loop prediction vs data for fixed-t doubling increments, and ray sums [N/S]")
print("=" * 100)
rows = load("G2", 4)
for kap_lab, kap in (("one-loop kappa_1", K1), ("fit M1 (n>=4)", best[("G2", 4, "M1", False)])):
    # Phi from the M1 fit at the chosen kappa (for kappa_1: Phi refitted with kappa fixed)
    coef, chi = fit(rows, kap, "M1", False)
    print(f"-- {kap_lab}: kappa = {kap:.3f}, chi2 = {chi:.1f} for {len(rows)} points; ln Phi(x) = "
          f"{coef[0]:.3f} {coef[1]:+.3f} x {coef[2]:+.3f} x^2")
    for t, n0 in ((1.5046, 4), (1.6202, 6), (1.7771, 12), (2.0, 4)):
        b0 = n0 / t
        print(f"   ray t = {t}: seed n0 = {n0}, beta0 = {b0:.4f}, l_m(seed) = {3.972*t*(1+0.9/b0):.2f}")
        n, b = n0, b0
        tot = 0.0
        for j in range(5):
            d0 = phi(coef, n / (b - kap))
            d1 = phi(coef, 2 * n / (2 * b - kap))
            eps = d1 - d0
            tot += eps
            print(f"     j={j}: n {n:3d} -> {2*n:3d}, beta {b:7.3f}: delta {d0:.5f} -> {d1:.5f}, eps_j = {eps:+.5f}, "
                  f"beta_j*eps_j = {b*eps:.4f}")
            n, b = 2 * n, 2 * b
        dinf = phi(coef, t)
        print(f"     continuum delta_inf(t) = Phi(t) = {dinf:.5f};  total drift Sigma eps = {dinf - phi(coef, n0/(b0-kap)):.5f}"
              f";  ratio delta_inf/delta_seed = {dinf/phi(coef, n0/(b0-kap)):.2f}")
print()
print("Linearised one-loop constant: eps_j = C(t) g_j^2, g_j^2 = 4/beta_j, C(t) = (kappa/8) t |Phi'(t)|.")
coef, _ = fit(rows, K1, "M1", False)
for t in (1.5, 1.75, 2.0, 2.25):
    dln = coef[1] + 2 * coef[2] * t
    C = K1 / 8 * t * abs(dln) * phi(coef, t)
    print(f"   t = {t:4.2f}: Phi = {phi(coef, t):.5f}, t|d ln Phi/dt| = {t*abs(dln):6.2f}, C(t) = {C:.5f},"
          f" Sigma_j>=0 eps_j ~ 2 C g_0^2 at n0 = 4: {2*C*4/(4/t):.5f}")
print("Note: for convex decreasing Phi the linearisation at the continuum end point OVERESTIMATES the drift:")
print("      Sigma_j eps_j = Phi(t) - Phi(t_eff,0) <= kappa t |Phi'(t)|/(beta0 - kappa)  (conservative margin formula).")

print()
print("=" * 100)
print("(D) required seed position: rays whose continuum size l_m^inf = 3.972 t is fixed [S]")
print("=" * 100)
print(" l_m^inf | n0 | beta0 on the ray | nominal l_m of the seed (0.9/beta) | seed size with one-loop: 3.972 n0/(beta0-0.633)")
for lminf in (8.0, 9.0):
    t = lminf / 3.972
    for n0 in (4, 6, 8, 12):
        b0 = n0 / t
        print(f"  {lminf:4.1f}   | {n0:2d} | {b0:7.4f} | {3.972*t*(1+0.9/b0):6.2f} | {3.972*n0/(b0-K1):6.2f}")
print(" => to land at l_m^inf = 8 in the continuum along a fixed-t ray, the seed must be certified at a")
print("    nominal l_m of 9.2 (n0 = 12) ... 11.6 (n0 = 4): this is the margin that Sigma_j eps_j costs.")

print()
print("=" * 100)
print("(E) one-loop improved rays beta_j = N_j/t + kappa_1 (t_eff fixed): residual drift under the other fits [S]")
print("=" * 100)
rows = load("G2", 4)
alts = []
for form, c2 in (("M2", False), ("M1", True)):
    k, lo, hi, chi, _ = profile(rows, form, c2)
    coef, _ = fit(rows, k, form, c2)
    alts.append((form + ("+c/n^2" if c2 else ""), form, c2, k, coef))


def model(form, c2, k, coef, n, b):
    x = n / (b - k) if form == "M1" else (n / b) * (1 + k / b)
    v = coef[0] + coef[1] * x + coef[2] * x * x + (coef[3] / n ** 2 if c2 else 0.0)
    return math.exp(v)


for teff, n0 in ((1.9750, 4), (1.9250, 6), (1.9119, 12)):
    print(f" improved ray t_eff = {teff} (one-loop continuum size), seed n0 = {n0}, beta0 = {n0/teff + K1:.4f}")
    for lab, form, c2, k, coef in alts:
        vals = [model(form, c2, k, coef, n0 * 2 ** j, n0 * 2 ** j / teff + K1) for j in range(0, 12)]
        print(f"   {lab:9s} (kappa_fit {k:.3f}): delta(seed) = {vals[0]:.5f}, delta(j=11) = {vals[-1]:.5f},"
              f" ratio = {vals[-1]/vals[0]:.3f}, max one-step increment = {max(np.diff(vals)):+.5f}")
print(" => with the one-loop shift built into the ray, the residual drift is the model-dependent O(1/beta^2, 1/n^2)")
print("    part; compare with the factor 12 (n0 = 4) of the unimproved ray in (C).")
