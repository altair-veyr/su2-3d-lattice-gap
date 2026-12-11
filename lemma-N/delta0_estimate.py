#!/usr/bin/env python3
"""LN — first numerical estimate of Delta0 = Delta - (twist part) in 3D SU(2)  [N for the data, S for the model-filled pieces].

Identity (center-twist Thm 1, D): Delta = Delta0 + T,  T = sum_S w_S [2 log(1+R_S(n)) - log(1+R_S(2n))].
Data:  Delta(n;beta) = int g, g = 24 n^3 (p_n - p_2n) from delta-map/out/delta_table.csv (n = 4, 6; independent nodes, 1 sigma);
       delta_(1,0) on the (n,2n,n) torus (G2, flux along the short side) at n = 6, beta = 3.3579, 3.7032, 4.1442 (center-twist/out_partial_10dic.txt).
T is NOT measured: only G2 is.  T is filled with the string model of center-twist/string_twist.py (read-only import), calibrated so that the
model delta_G2 equals the measured one (L_eff); the G2 piece of T (= 2 delta_G2 + O(delta^2)) is data, the rest (n^3 and 2n x 2n slices,
long-side flux, R(2t)) is model, with a 50 % systematic.  Delta at off-grid beta: piecewise-quadratic integral of g (trapezoid as check).
Two integration starts: beta0 = 0 (as delta-map) and beta0 = 2.0 with Delta(n;2.0) := 0 [S: strong coupling, finite-size terms ~ u^{4n}, u(2) = 0.43].
Usage: .venv/bin/python lemma-N/delta0_estimate.py > lemma-N/out_delta0_estimate.txt   (< 10 s)"""
import csv, os, importlib.util
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.join(here, "..")
spec = importlib.util.spec_from_file_location("st", os.path.join(root, "center-twist", "string_twist.py"))
st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st)

def table(n):
    R = [r for r in csv.DictReader(open(os.path.join(root, "delta-map/out/delta_table.csv"))) if int(r["n"]) == n]
    b = np.array([float(r["beta"]) for r in R]); g = np.array([float(r["g"]) for r in R]); e = np.array([float(r["g_err"]) for r in R])
    D = np.array([float(r["Delta"]) for r in R]); De = np.array([float(r["Delta_err"]) for r in R]); p = np.array([float(r["p_2n"]) for r in R])
    return b, g, e, D, De, p

def lagr_int(x, nodes, a, b):
    """weights w_i: int_a^b P(s) ds for the quadratic Lagrange interpolant through x[nodes]"""
    w = np.zeros(len(x))
    for i in nodes:
        P = np.poly1d([1.0])
        for j in nodes:
            if j != i: P = P * np.poly1d([1, -x[j]]) / (x[i] - x[j])
        Pi = P.integ(); w[i] += Pi(b) - Pi(a)
    return w

def weights(x, b0, b1, quad=True):
    w = np.zeros(len(x))
    for k in range(len(x) - 1):
        lo, hi = max(x[k], b0), min(x[k + 1], b1)
        if hi <= lo: continue
        if quad:
            nodes = (k, k + 1, k + 2) if (k % 2 == 0 and k + 2 < len(x)) else (k - 1, k, k + 1)   # same panels as delta-map/analyze.py
            w += lagr_int(x, nodes, lo, hi)
        else:
            h = x[k + 1] - x[k]; fa = (lo - x[k]) / h; fb = (hi - x[k]) / h
            w[k] += (hi - lo) * (1 - (fa + fb) / 2); w[k + 1] += (hi - lo) * (fa + fb) / 2
    return w

def Delta_at(n, beta, b0):
    b, g, e, *_ = table(n)
    wq = weights(b, b0, beta, True); wt = weights(b, b0, beta, False)
    return wq @ g, np.sqrt((wq ** 2) @ (e ** 2)), abs(wq @ g - wt @ g)

def Lscale(n, beta):
    b, *_, p = table(n); pl = np.interp(beta, b, p); bI = beta * pl
    return n * (1.341 - 0.421 / bI) / bI

def model(L):
    tot, per = st.delta_parts(L); return per["Lx2L"]["t"]["dk"][(1, 0)], tot["flux"], tot["d0"]

def Leff(dmeas):
    lo, hi = 1.8, 4.5          # delta_G2 decreasing in L
    for _ in range(60):
        mid = (lo + hi) / 2
        if model(mid)[0] > dmeas: lo = mid
        else: hi = mid
    return (lo + hi) / 2

TW = [(3.3579, 9, 4.71561e-04, 2.7e-04), (3.7032, 8, 5.72520e-03, 2.7e-04), (4.1442, 7, 2.75296e-02, 2.8e-04)]

def main():
    print("(0) consistency: re-integrated Delta at grid nodes (beta0 = 0) vs delta-map table, n = 6")
    b, g, e, D, De, p = table(6)
    for bb in (3.25, 3.5, 3.75, 4.0, 4.25):
        v, s, q = Delta_at(6, bb, 0.0); i = np.where(np.isclose(b, bb))[0][0]
        print(f"  beta={bb}: mine {v:+.4f}±{s:.4f} (|quad-trap| {q:.4f})   table {D[i]:+.4f}±{De[i]:.4f}")
    v, s, q = Delta_at(6, 2.0, 0.0); print(f"  null test int_0^2.0 g = {v:+.4f} ± {s:.4f} (should be ~0)")
    v, s, q = Delta_at(4, 2.0, 0.0); print(f"  n=4: null test int_0^2.0 g = {v:+.4f} ± {s:.4f}")

    print("\n(1) n = 6: Delta0 = Delta - T at the three twist points  [N data; S model-filled part of T]")
    print("  beta    ℓ_m  L√σ(scale) L√σ(eff)  δ_G2 meas        δ_G2 model(scale)  T = 2δ_G2 + rest(model)              Δ(β0=0)            Δ(β0=2)            Δ0(β0=0)           Δ0(β0=2)")
    res = []
    for beta, lm, dm, ds in TW:
        Ls = Lscale(6, beta); Le = Leff(dm)
        dG2s, Ts, d0s = model(Ls); dG2e, Te, d0e = model(Le)
        Tlo = model(Leff(dm + ds))[1]; Thi = model(Leff(max(dm - ds, 1e-6)))[1]
        rest = Te - 2 * dm; Tsys = 0.5 * abs(rest); Tst = abs(Thi - Tlo) / 2
        sT = np.hypot(Tsys, Tst)
        D0, s0, q0 = Delta_at(6, beta, 0.0); D2, s2, q2 = Delta_at(6, beta, 2.0)
        sa = np.sqrt(s0 ** 2 + q0 ** 2 + sT ** 2); sb = np.sqrt(s2 ** 2 + q2 ** 2 + sT ** 2)
        print(f"  {beta:.4f}  {lm}   {Ls:.3f}     {Le:.3f}    {dm:.2e}±{ds:.1e}  {dG2s:.2e}           {Te:.4f} = {2*dm:.4f} + {rest:.4f} (±{sT:.4f})   "
              f"{D0:+.4f}±{np.hypot(s0,q0):.4f}   {D2:+.4f}±{np.hypot(s2,q2):.4f}   {D0-Te:+.4f}±{sa:.4f}   {D2-Te:+.4f}±{sb:.4f}")
        res.append((beta, lm, D2 - Te, sb, d0e))
    print("  model Delta0 at L_eff (for comparison): " + ", ".join(f"ℓ={lm}: {d0:.1e}" for _, lm, _, _, d0 in res))
    print("  one-sided 95% upper bounds Delta0 <= value + 1.645 sigma (beta0 = 2): " + ", ".join(f"ℓ={lm}: {v + 1.645*s:.3f}" for _, lm, v, s, _ in res))
    w = np.array([1 / s ** 2 for *_, s, _ in res]); m = sum(wi * v for wi, (_, _, v, _, _) in zip(w, res)) / w.sum()
    print(f"  (naive weighted mean over the three ℓ, ignoring correlations of the g-integral: {m:+.4f} ± {1/np.sqrt(w.sum()):.4f} — NOT a valid bound, the three points share nodes)")

    print("\n(2) What precision Delta(n;beta) has at the n = 4 twist-pilot points (ℓ_m = 9, 8, 7) — forecast for a twist run at n = 4")
    for beta, lm in ((2.4216, 9), (2.6585, 8), (2.9600, 7)):
        D0, s0, q0 = Delta_at(4, beta, 0.0); D2, s2, q2 = Delta_at(4, beta, 2.0)
        T4 = model(Lscale(4, beta))[1]; s4 = np.sqrt(s2 ** 2 + q2 ** 2 + (0.5 * T4) ** 2)
        print(f"  n=4 beta={beta}: Delta(β0=0) = {D0:+.4f}±{np.hypot(s0,q0):.4f};  Delta(β0=2) = {D2:+.4f}±{np.hypot(s2,q2):.4f};  model T at L√σ(scale)={Lscale(4,beta):.2f}: {T4:.4f}"
              f"  -> Delta0 ≈ {D2 - T4:+.4f} ± {s4:.4f} (T entirely model, 50 % syst)")

if __name__ == "__main__":
    main()
