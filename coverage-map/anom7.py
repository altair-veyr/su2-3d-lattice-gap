#!/usr/bin/env python3
"""SECTION 7 (14 Dec 2026): G3/G4 anomaly check at n = 4, l_m = 10 (beta = 2.2301), 33 lambda nodes, sigma ~ 2-3e-4; G2 = control.  [numerico; non rivisto]
Reads center-twist/out_anom (complete: 99/99 .done markers) with the official twist_analyze.py code (all chains pooled), plus a 17-node subgrid check of the quadrature.
'Anomaly' (inferred, see README Section 7 §2): G3, G4 (flux in the long direction / big torus) are 0 in the string model (<~1e-5) and delta >= 0 [D], but the earlier
measurements (sigma ~ 2e-3, l_m = 8) scatter in sign (G4 = -0.0034 ± 0.0019 at n = 6; G3, G4 = +0.0029, +0.0039 at n = 8) and inflate W_hi by 0.005-0.01.
Usage: .venv/bin/python coverage-map/anom7.py > coverage-map/out7_anom.txt"""
import sys, os, math, glob
import numpy as np
from scipy.stats import truncnorm, norm
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "../center-twist"))
import twist_analyze as TA
D = os.path.join(here, "../center-twist/out_anom")
print("done markers:", len(glob.glob(os.path.join(D, "logs/*.done"))), "of 99")
G = TA.load([D], 0)
def sub17(nodes): return {l: v for l, v in nodes.items() if abs(l * 8 - round(l * 8)) < 1e-6}
names = {(4, 8, 4, 1): "G2 (4x8x4 mode 1, control)", (4, 8, 4, 2): "G3 (4x8x4 mode 2)", (8, 8, 4, 1): "G4 (8x8x4 mode 1)"}
R = {}
print(f"\n(1) delta at beta = 2.2301 (l_m = {TA.ell_m(4, 2.2301):.2f}), n = 4; stat error from blocks (all chains pooled); quad = |Simpson - trapezoid| (33 nodes)")
print(f"{'geometry':<30} {'delta':>11} {'±stat':>9} {'quad':>9} {'z=d/s':>6} | {'17-node subgrid delta':>22} {'±':>8} {'diff/s17':>9} | min blocks")
for key, nodes in sorted(G.items(), key=lambda kv: kv[0][4]):
    beta, Lx, Ly, Lt, mode = key; r = TA.analyse(key, nodes); r17 = TA.analyse(key, sub17(nodes))
    nb = min(len(v) for v in nodes.values())
    err = math.hypot(r["sd"], r["quad"] * math.exp(-r["F"]))
    R[names[(Lx, Ly, Lt, mode)][:2]] = (r["d"], r["sd"], err)
    print(f"{names[(Lx, Ly, Lt, mode)]:<30} {r['d']:11.6f} {r['sd']:9.6f} {r['quad']:9.6f} {r['d']/r['sd']:6.2f} | {r17['d']:22.6f} {r17['sd']:8.6f} {(r17['d']-r['d'])/r17['sd']:9.2f} | {nb}")
print("   (err used below = sqrt(stat^2 + quad^2); the 17-node subgrid differs from the 33-node value by 0.05-1.4 of ITS OWN (larger) sigma: the 17-node subgrid is a subset of the data, not independent; quadrature uncertainty is carried by quad)")
print("\n(2) significance of G3, G4 against 'delta = 0' (model <~ 1e-5) and 95 % upper limits (delta >= 0 [D]: flat prior truncated at 0)")
for g in ("G3", "G4", "G2"):
    d, s, e = R[g]; z = d / e
    ub = truncnorm.ppf(0.95, (0 - d) / e, np.inf, loc=d, scale=e)
    print(f"   {g}: delta = {d:+.6f} ± {e:.6f}  z = {z:+.2f} (two-sided p = {2*norm.sf(abs(z)):.3f});  95 % upper limit (truncated) = {ub:.6f}")
d2 = R["G2"]
for g in ("G3", "G4"):
    ub = truncnorm.ppf(0.95, (0 - R[g][0]) / R[g][2], np.inf, loc=R[g][0], scale=R[g][2])
    print(f"   95 % upper limit {g}/G2 <= {ub/d2[0]:.2f} (G2 central) or <= {ub/(d2[0]-2*d2[2]):.2f} (G2 lowered by 2 sigma)")
print("\n(3) sign scatter of the earlier measurements at l_m = 8 (sigma ~ 2e-3; from out7_map.txt §1) pooled with the new ones: z = delta/err")
prev = {("G3", 4): (-0.00114, 0.00173), ("G4", 4): (-0.00086, 0.00161), ("G3", 6): (0.00190, 0.00190), ("G4", 6): (-0.00337, 0.00193),
        ("G3", 8): (0.00289, 0.00204), ("G4", 8): (0.00394, 0.00242), ("G3", 12): (0.00101, 0.00232)}
z = np.array([v[0] / v[1] for v in prev.values()])
print("   earlier z (n = 4, 6, 8, 12; G3/G4):", ", ".join(f"{k[0]}@n{k[1]}: {v[0]/v[1]:+.2f}" for k, v in prev.items()))
print(f"   chi2 (delta = 0) earlier = {np.sum(z**2):.1f} on {len(z)} dof  (p = {1-__import__('scipy.stats').stats.chi2.cdf(np.sum(z**2), len(z)):.2f});  weighted mean = {np.sum([v[0]/v[1]**2 for v in prev.values()])/np.sum([1/v[1]**2 for v in prev.values()]):+.5f} ± {1/math.sqrt(np.sum([1/v[1]**2 for v in prev.values()])):.5f}")
z2 = np.array([R["G3"][0] / R["G3"][2], R["G4"][0] / R["G4"][2]])
print(f"   new (n = 4, l_m = 10): z = {z2[0]:+.2f}, {z2[1]:+.2f}; chi2 = {np.sum(z2**2):.1f} on 2 dof (p = {1-__import__('scipy.stats').stats.chi2.cdf(np.sum(z2**2), 2):.2f})")
zz = np.concatenate([z, z2]); print(f"   all {len(zz)}: chi2 = {np.sum(zz**2):.1f} on {len(zz)} dof (p = {1-__import__('scipy.stats').stats.chi2.cdf(np.sum(zz**2), len(zz)):.2f})  [different (n, l_m): pooled as a null test only]")
