#!/usr/bin/env python3
"""Analysis of the centre-twist runs (hb3d_twist / run_twist.py) [numerico].
For every (beta, torus Lx x Ly x Lt, mode) with a uniform symmetric lambda grid on [-1,1] (odd number of nodes):
   F_v = -log(Z_k/Z_0) = beta * int_{-1}^{1} <S_stack>_lambda dlambda      (Simpson; |Simpson - trapezoid| = quadrature estimate),
   errors from the block means (blocks of B sweeps, all chains of a node pooled; nodes independent); S_stack = improved estimator 'si'
   (one link per stack plaquette integrated exactly) when present, else the plain 's',
   delta_k = 1 - e^{-F_v},  tau_int ≈ B Var(block means)/(2 Var(single)),  c_v = beta^2 Var(S_stack)/n_stack (mean over nodes),
   K := sigma_F^2 * (sweeps used), so that sigma_F = sqrt(K / N_sweeps); K/n_stack is the cost constant used by gen_twist_jobs.py.
Then, per (n, beta), the telescope tori (README §1-§3; time = third axis, t = n):
   G1 = n x n x n mode 1 [G1d mode 3], G2 = n x 2n x n mode 1 (flux along the short side), G3 = same torus mode 2, [G2d mode 3],
   G4 = 2n x 2n x n mode 1 [G4d mode 3];  D_S = sum_{k != 0} delta_k (doubles measured, or bounded by subadditivity delta_11 <= delta_10 + delta_01),
   R_S = D_S/(4 - D_S), flux upper bound U = sum_S w_S 2 log(1 + R_S) (w = 4, 2, 1), and the sufficient conditions of README §3:
   D(n^3) <= 0.01497, D(n,2n,n) <= 0.01497, D(2n,2n,n) <= 0.0019, plus Delta0 <= 0.004 (not measured here)  =>  Delta <= 1/20.
Options: --sc  also print the strong-coupling leading order delta_LO = 2 sum_{active stacks} L_j u^{A}, u = I_2(beta)/I_1(beta), A = L_i L_t
(relative corrections O(u^4): bumps and steps of the winding sheet, README "Misura").
Usage: twist_analyze.py DIR [DIR ...] [--sc] [--skip 0]"""
import sys, json, glob, os, math, argparse
from collections import defaultdict
import numpy as np
from scipy.special import iv

def load(dirs, skip):
    G = defaultdict(lambda: defaultdict(list))
    for d in dirs:
        for fn in sorted(glob.glob(os.path.join(d, "*.jsonl"))):
            rows = [json.loads(l) for l in open(fn) if l.strip()][skip:]
            for r in rows:
                key = (round(r["beta"], 4), r["Lx"], r["Ly"], r["Lt"], r["mode"])
                G[key][round(r["lam"], 6)].append(r)
    return G

def simpson_w(n, h):
    w = np.ones(n); w[1:-1:2] = 4; w[2:-1:2] = 2; return w * h / 3

def analyse(key, nodes):
    beta, Lx, Ly, Lt, mode = key
    lams = np.array(sorted(nodes)); n = len(lams)
    if n < 3 or n % 2 == 0 or abs(lams[0] + 1) > 1e-9 or abs(lams[-1] - 1) > 1e-9: return None
    h = lams[1] - lams[0]
    if np.max(np.abs(np.diff(lams) - h)) > 1e-6: return None
    S, E, cv, tau, sweeps, nst = [], [], [], [], 0, None
    for l in lams:
        rs = nodes[l]; B = rs[0]["B"]; nst = rs[0]["nst"]
        k = "si" if all("si" in r for r in rs) else "s"     # improved estimator when available (same expectation)
        s = np.array([r[k] for r in rs]); v1 = np.mean([r[k + "2"] for r in rs]) - np.mean(s) ** 2
        S.append(s.mean()); E.append(s.std(ddof=1) / math.sqrt(len(s)) if len(s) > 1 else float("nan"))
        cv.append(beta ** 2 * v1 / nst); tau.append(B * s.var(ddof=1) / (2 * v1) if v1 > 0 and len(s) > 1 else float("nan"))
        sweeps += len(s) * B
    S, E = np.array(S), np.array(E)
    w = simpson_w(n, h); wt = np.full(n, h); wt[0] = wt[-1] = h / 2
    F = beta * (w @ S); sF = beta * math.sqrt(np.sum((w * E) ** 2)); Ft = beta * (wt @ S)
    return dict(beta=beta, Lx=Lx, Ly=Ly, Lt=Lt, mode=mode, nst=nst, nl=n, F=F, sF=sF, quad=abs(F - Ft),
                d=1 - math.exp(-F), sd=math.exp(-F) * sF, cv=float(np.mean(cv)), tau=float(np.nanmean(tau)), sweeps=sweeps,
                K=sF ** 2 * sweeps, Kn=sF ** 2 * sweeps / nst)

def sc_lo(r):
    u = iv(2, r["beta"]) / iv(1, r["beta"]); t = 0.0
    if r["mode"] & 1: t += 2 * r["Ly"] * u ** (r["Lx"] * r["Lt"])
    if r["mode"] & 2: t += 2 * r["Lx"] * u ** (r["Ly"] * r["Lt"])
    return t, u

def ell_m(n, beta): return 3.972 * n / beta * (1 + 0.9 / beta)

def telescope(res):
    by = defaultdict(dict)
    for r in res:
        Lx, Ly, Lt, m = r["Lx"], r["Ly"], r["Lt"], r["mode"]; n = Lt
        geo = {(n, n, 1): "G1", (n, n, 3): "G1d", (n, 2 * n, 1): "G2", (n, 2 * n, 2): "G3", (n, 2 * n, 3): "G2d",
               (2 * n, 2 * n, 1): "G4", (2 * n, 2 * n, 3): "G4d"}.get((Lx, Ly, m))
        if geo: by[(n, r["beta"])][geo] = r
    out = []
    for (n, beta), g in sorted(by.items()):
        def dd(k): return (g[k]["d"], g[k]["sd"]) if k in g else None
        D, sD, note = {}, {}, []
        if dd("G1"):
            a, sa = dd("G1")
            if dd("G1d"): b, sb = dd("G1d"); D[1], sD[1] = 2 * a + b, math.hypot(2 * sa, sb)
            else: D[1], sD[1] = 4 * a, 4 * sa; note.append("D1 via 4·δ(G1)")
        if dd("G2") and dd("G3"):
            a, sa = dd("G2"); c, sc = dd("G3")
            if dd("G2d"): b, sb = dd("G2d"); D[2], sD[2] = a + c + b, math.sqrt(sa ** 2 + sc ** 2 + sb ** 2)
            else: D[2], sD[2] = 2 * (a + c), 2 * math.hypot(sa, sc); note.append("D2 via 2(δG2+δG3)")
        if dd("G4"):
            a, sa = dd("G4")
            if dd("G4d"): b, sb = dd("G4d"); D[3], sD[3] = 2 * a + b, math.hypot(2 * sa, sb)
            else: D[3], sD[3] = 4 * a, 4 * sa; note.append("D3 via 4·δ(G4)")
        U = sU = None
        if len(D) == 3:
            W = {1: 4, 2: 2, 3: 1}
            U = sum(W[s] * 2 * math.log(4 / (4 - D[s])) for s in D)
            sU = math.sqrt(sum((W[s] * 2 * sD[s] / (4 - D[s])) ** 2 for s in D))
        out.append((n, beta, ell_m(n, beta), D, sD, U, sU, note))
    return out

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("dirs", nargs="+"); ap.add_argument("--sc", action="store_true"); ap.add_argument("--skip", type=int, default=0)
    a = ap.parse_args()
    G = load(a.dirs, a.skip); res = []
    print("per (beta, torus, mode): F_v = -log(Z_k/Z_0) [Simpson], delta = 1 - Z_k/Z_0, stat errors from blocks; quad = |Simpson - trapezoid|")
    print(" beta     torus     mode nst nλ      F_v        ±stat     quad      delta      ±      c_v    tau   sweeps    K/nst" + ("    delta_LO(SC)  u      ratio" if a.sc else ""))
    for key in sorted(G):
        r = analyse(key, G[key])
        if r is None: print(f" {key}: lambda grid not uniform/symmetric/odd, skipped"); continue
        res.append(r)
        line = (f" {r['beta']:.4f}  {r['Lx']:>2}x{r['Ly']:>2}x{r['Lt']:>2}  {r['mode']}  {r['nst']:>3} {r['nl']:>2}  {r['F']:.5e}  {r['sF']:.1e}  {r['quad']:.1e}  "
                f"{r['d']:.5e}  {r['sd']:.1e}  {r['cv']:.3f}  {r['tau']:.2f}  {r['sweeps']:.2e}  {r['Kn']:.3f}")
        if a.sc:
            lo, u = sc_lo(r); line += f"    {lo:.5e}  {u:.4f}  {r['d']/lo:.4f}±{r['sd']/lo:.4f}"
        print(line)
    T = telescope(res)
    if T:
        print("\ntelescope tori (t = n): D_S = sum_k delta_k, sufficient: D1, D2 <= 0.01497, D3 <= 0.0019 (and Delta0 <= 0.004) => Delta <= 1/20")
        print("  n  beta    ℓ_m     D1 (n^3)           D2 (n,2n,n)        D3 (2n,2n,n)        U = flux upper bound   notes")
        for n, beta, lm, D, sD, U, sU, note in T:
            f = lambda s: f"{D[s]:.5f}±{sD[s]:.5f}" if s in D else "      --        "
            print(f"  {n}  {beta:.4f} {lm:5.2f}   {f(1)}   {f(2)}   {f(3)}   " + (f"{U:.5f}±{sU:.5f}" if U is not None else "      --") + "   " + "; ".join(note))

if __name__ == "__main__":
    main()
