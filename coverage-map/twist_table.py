#!/usr/bin/env python3
"""Table of the single-twist defects delta_k = 1 - Z_k/Z_0 per (n, beta, geometry) from ALL available centre-twist data. [numerico]
Data: coverage-map/data/out_prod (workstation queue snapshot, see data/SNAPSHOT_TIME.txt) + kappa-coarse/out_prod (n = 2, 3, G2 only; complete grids).
Geometry (time = third axis, t = n):  G1 = n x n x n mode 1 | G2 = n x 2n x n mode 1 (flux along the short side, stack 2n) |
G3 = n x 2n x n mode 2 (stack n) | G4 = 2n x 2n x n mode 1.   Quadrature: twistlib.py (even-part spline; works on incomplete node sets).
Scales: l = 4n/beta (lemma scale), l_m = 3.972 n/beta (1+0.9/beta) (calibrated scale of gen_twist_jobs / kappa-coarse).
Output: out_twist_table.txt (human) and twist_table.json (for window_map.py).
Usage: .venv/bin/python coverage-map/twist_table.py"""
import sys, os, json, math
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import twistlib as T
dirs = [os.path.join(here, "data/out_prod"), os.path.join(here, "../kappa-coarse/out_prod")]
G = T.load(dirs)
def geo(Lx, Ly, Lt, mode):
    n = Lt
    return {(n, n, 1): "G1", (n, 2 * n, 1): "G2", (n, 2 * n, 2): "G3", (2 * n, 2 * n, 1): "G4"}.get((Lx, Ly, mode)), n
rows = []
for key in sorted(G, key=lambda k: (k[3], k[0], k[1])):
    beta, Lx, Ly, Lt, mode = key; g, n = geo(Lx, Ly, Lt, mode)
    if g is None: continue
    nodes = G[key]; r = T.delta_from(beta, nodes)
    nb = [v["nb"] for v in nodes.values()]
    row = dict(n=n, beta=beta, ell=T.ell_nominal(n, beta), ell_m=T.ell_m(n, beta), geo=g, nnodes=len(nodes), minblocks=min(nb), B=list(nodes.values())[0]["B"])
    if r is None:
        row.update(delta=None, note="too few +-lam pairs (<4)")
    else:
        row.update(delta=r["delta"], sdelta=r["sdelta"], qdelta=r["qdelta"], npairs=r["npairs"],
                   err=math.hypot(r["sdelta"], r["qdelta"]), note=("minblocks<10: error unreliable" if min(nb) < 10 else ""))
    rows.append(row)
json.dump(rows, open(os.path.join(here, "twist_table.json"), "w"), indent=1)
print("Single-twist defect delta = 1 - Z_k/Z_0 (Simpson-equivalent, even-part spline); err = sqrt(stat^2 + interp^2).  [numerico, non rivisto]")
print("snapshot of the workstation queue:", open(os.path.join(here, "data/SNAPSHOT_TIME.txt")).read().split("\n")[0], "(queue still running; later runs will add nodes/statistics)")
print(f"{'n':>2} {'geo':>3} {'beta':>7} {'l=4n/b':>7} {'l_m':>6}  {'delta':>10} {'±stat':>8} {'±interp':>8} {'nodes':>5} {'minblk':>6}  note")
for r in rows:
    if r["delta"] is None: print(f"{r['n']:>2} {r['geo']:>3} {r['beta']:7.4f} {r['ell']:7.3f} {r['ell_m']:6.2f}  {'--':>10} {'':>8} {'':>8} {r['nnodes']:>5} {r['minblocks']:>6}  {r['note']}"); continue
    print(f"{r['n']:>2} {r['geo']:>3} {r['beta']:7.4f} {r['ell']:7.3f} {r['ell_m']:6.2f}  {r['delta']:10.5f} {r['sdelta']:8.5f} {r['qdelta']:8.5f} {r['nnodes']:>5} {r['minblocks']:>6}  {r['note']}")
# G2/G1 ratio at n = 6 (both measured)
print("\nratio rho = delta_G2 / delta_G1 where both are measured (G1 = n^3, stack n; G2 = (n,2n,n), stack 2n; strong-coupling leading order: 2):")
by = {}
for r in rows:
    if r["delta"] is not None: by[(r["n"], round(r["beta"], 4), r["geo"])] = r
for (n, b, g), r in sorted(by.items()):
    if g == "G1" and (n, b, "G2") in by:
        a, c = by[(n, b, "G1")], by[(n, b, "G2")]
        rho = c["delta"] / a["delta"] if a["delta"] > 0 else float("nan")
        srho = rho * math.hypot(c["err"] / c["delta"], a["err"] / a["delta"]) if a["delta"] > 0 and c["delta"] > 0 else float("nan")
        print(f"  n={n} beta={b:.4f} l_m={a['ell_m']:.1f}: delta_G1={a['delta']:.5f}±{a['err']:.5f}  delta_G2={c['delta']:.5f}±{c['err']:.5f}  rho = {rho:.2f} ± {srho:.2f}")
