#!/usr/bin/env python3
"""Validation of the pair/even-part polynomial quadrature (twistlib.py) against the original Simpson estimator on COMPLETE 17-node groups,
and on sub-grids (odd-index nodes only: the 8-node half grid +-0.125,...,+-0.875, which is what the long jobs of the queue have produced so far;
and the same grid when the +-1 nodes and 0 are present). [numerico]
Usage: .venv/bin/python coverage-map/validate_quadrature.py [DIR ...] > coverage-map/out_validate_quadrature.txt"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twistlib as T
here = os.path.dirname(os.path.abspath(__file__))
dirs = sys.argv[1:] or [os.path.join(here, "data/out_prod"), os.path.join(here, "../kappa-coarse/out_prod"), os.path.join(here, "../center-twist/out_sc"), os.path.join(here, "../center-twist/out_pilot2")]
G = T.load(dirs)
print("complete 17-node groups: Simpson (twist_analyze.py) vs even-part spline with all pairs vs half grid (odd multiples of 0.125 only: 8 nodes)")
print(" beta   torus   mode   F_simpson ± stat    | F_spline(all pairs)  |spline-pchip| | F_halfgrid ± stat | (half-simpson)/stat_half")
for key in sorted(G):
    beta, Lx, Ly, Lt, mode = key; nodes = G[key]
    s = T.simpson_full(beta, nodes)
    if s is None: continue
    a = T.delta_from(beta, nodes); b = a
    half = {l: v for l, v in nodes.items() if abs(((l + 1) / 0.125) % 2 - 1) < 1e-6}      # odd multiples of 0.125 in [-1,1]
    c = T.delta_from(beta, half)
    print(f" {beta:.4f} {Lx}x{Ly}x{Lt}  {mode}   {s['F']:.5e} ± {s['sF']:.1e} | {a['F']:.5e}  {a['qF']:.1e} | {c['F']:.5e} ± {c['sF']:.1e} | {(c['F']-s['F'])/c['sF']:+.2f}")

import numpy as np
zs = []
for key in sorted(G):
    beta = key[0]; nodes = G[key]; s = T.simpson_full(beta, nodes)
    if s is None: continue
    half = {l: v for l, v in nodes.items() if abs(((l + 1) / 0.125) % 2 - 1) < 1e-6}
    c = T.delta_from(beta, half); zs.append((c["F"] - s["F"]) / c["sF"])
zs = np.array(zs); print(f"\nhalf grid vs Simpson: {len(zs)} groups, mean z = {zs.mean():+.2f}, rms z = {np.sqrt((zs**2).mean()):.2f} (z in units of the half-grid statistical error; the Simpson reference has its own, smaller, error and shares the same data => rms z < 1 expected)")
