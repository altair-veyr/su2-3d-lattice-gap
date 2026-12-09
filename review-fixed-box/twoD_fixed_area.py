#!/usr/bin/env python3
"""Exact 2D check of the fixed-physical-size limit (referee RFB).  [numerical, double precision; exact formula]
SU(2) Wilson action e^{(beta/2) tr U_p} on the periodic n x n torus (N = n^2 plaquettes).  Character expansion (genus 1):
  Z(N; beta) = sum_{d>=1} lambda_d^N,  lambda_d = 2 I_d(beta)/beta   (d = 2j+1),
so with r_d = I_d(beta)/I_1(beta):  Delta2D(n; beta) = 4 log Z(n^2) - log Z((2n)^2) = 4 log S(N) - log S(4N),  S(N) = sum_d r_d^N
(the extensive part N log lambda_1 cancels exactly).  Physical area: alpha := g^2 A = g^2 n^2 a^2 = 4 n^2 / beta (beta = 4/(g^2 a^2)).
Continuum: r_d^N -> exp(-alpha (d^2-1)/8)  (heat kernel, C2 = j(j+1)), so Delta_inf(alpha) = 4 log S_inf(alpha) - log S_inf(4 alpha).
Output: Delta2D(n; 4n^2/alpha) for n = 2..128 at fixed alpha, error vs Delta_inf, fitted exponent p in |err| ~ C n^-p;
analog of the n = 4 vs 6 comparison of fixed-box/ section 4; and, as a contrast, the wrong scaling beta proportional to n.
Usage: .venv/bin/python review-fixed-box/twoD_fixed_area.py > review-fixed-box/twoD_fixed_area.txt"""
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq

DMAX = 4000
d = np.arange(1, DMAX + 1)

def logS(N, beta):
    r = ive(d, beta) / ive(1, beta)                     # I_d/I_1, scaled Bessel (ratio exact)
    with np.errstate(divide="ignore"):
        lr = np.where(r > 0, np.log(r), -np.inf)
    x = N * lr; m = x.max()
    return m + np.log(np.exp(x - m).sum())

def delta(n, beta):
    N = n * n
    return 4 * logS(N, beta) - logS(4 * N, beta)

def logS_inf(alpha):
    x = -alpha * (d.astype(float) ** 2 - 1) / 8; m = x.max()
    return m + np.log(np.exp(x - m).sum())

def delta_inf(alpha):
    return 4 * logS_inf(alpha) - logS_inf(4 * alpha)

ns = [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128]
print("# 1. Fixed physical area alpha = g^2 A = 4 n^2/beta:  Delta2D(n) and Delta2D(n) - Delta_inf(alpha)")
for alpha in (0.5, 2.0, 5.0, 10.0, 20.0):
    Dinf = delta_inf(alpha)
    print(f"\nalpha = {alpha}:  Delta_inf = {Dinf:.10g}")
    print(" n | beta | Delta2D | Delta2D - Delta_inf | n^2*(Delta2D - Delta_inf)")
    errs = []
    for n in ns:
        b = 4 * n * n / alpha; D = delta(n, b); e = D - Dinf; errs.append(e)
        print(f"{n:3d} | {b:10.3f} | {D:.10g} | {e:+.3e} | {n*n*e:+.5f}")
    e = np.array(errs); nn = np.array(ns, float); ok = np.abs(e) > 1e-13
    p = -np.polyfit(np.log(nn[ok][-6:]), np.log(np.abs(e[ok][-6:])), 1)[0]
    print(f"fitted exponent p (|err| ~ n^-p, last 6 points): {p:.3f}")

print("\n# 2. Analog of fixed-box section 4: alpha_c(n) where Delta2D = 1/20, and Delta at equal alpha for n = 4 vs 6")
f = lambda a, n: delta(n, 4 * n * n / a) - 0.05
ac_inf = brentq(lambda a: delta_inf(a) - 0.05, 0.5, 100)
print(f"continuum alpha_c = {ac_inf:.6f}")
acs = {}
for n in (2, 3, 4, 6, 8, 16, 64):
    acs[n] = brentq(f, 0.5, 100, args=(n,))
    print(f"n = {n:3d}: alpha_c = {acs[n]:.6f}  (rel. diff. {acs[n]/ac_inf-1:+.3e})")
A = (6 * acs[6] - 4 * acs[4]) / 2   # A + B/n fit on n=4,6
A2 = (36 * acs[6] - 16 * acs[4]) / 20  # A + B/n^2 fit on n=4,6
print(f"two-point extrapolation from n=4,6: A+B/n -> {A:.6f};  A+B/n^2 -> {A2:.6f}  (true {ac_inf:.6f})")
print(" alpha | Delta2D(4) | Delta2D(6) | ratio D6/D4 | Delta_inf")
for a in (2.0, 5.0, 10.0, ac_inf, 20.0):
    D4 = delta(4, 64 / a); D6 = delta(6, 144 / a)
    print(f"{a:7.3f} | {D4:.6g} | {D6:.6g} | {D6/D4:.6f} | {delta_inf(a):.6g}")

print("\n# 3. Contrast (wrong scaling): beta = c*n (3D-like), i.e. alpha = 4n/c -> infinity; Delta2D -> 0, no finite-size plateau")
for n in (2, 4, 8, 16, 32):
    print(f"n = {n:3d}, beta = 2n: Delta2D = {delta(n, 2.0*n):.6g}")
