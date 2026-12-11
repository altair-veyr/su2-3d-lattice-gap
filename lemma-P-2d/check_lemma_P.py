#!/usr/bin/env python3
"""Lemma P in 2D SU(2) (Wilson action, torus of A plaquettes): numerical check of every step of lemma-P-2d/README.md and constants.
  delta(A,beta) = 1 - Z[twist]/Z = 2 O/(E+O),  E/O = sum over even/odd n >= 0 of u_n^A,  u_n = I_{n+1}(beta)/I_1(beta) = prod_{k=1..n} R_k,
  R_nu = I_{nu+1}/I_nu,  ell = -log R_1,  m(b) = b*ell(b),  x = A/beta (physical area).
Parts: (1) Riccati bounds (Lemma 1) on a grid [N]; (2) facts F1-F3 on m: exact rational series + Lipschitz bound [cert with hypotheses:
float conversion of an exact Fraction and libm log/sqrt accurate to 1e-12]; (3) leading-term inequality [N]; (4) constants C, rounded up;
(5) the theorem on a grid [N]; (6) sharpness of kappa [N].
Usage (project root): .venv/bin/python lemma-P-2d/check_lemma_P.py > lemma-P-2d/out_check_lemma_P.txt   (about 1 min, 1 thread)"""
import math
from fractions import Fraction
import numpy as np
from scipy.special import ive, logsumexp

SL = 1e-12                                   # slack for float log/sqrt
G = lambda b, a, c: b / (a + np.sqrt(b * b + c * c))

# ---------------- (1) Lemma 1 on a grid ----------------
print("(1) Lemma 1: G[nu+1/2, nu+3/2] <= R_nu <= G[nu+1/2, sqrt((nu+1/2)(nu+3/2))] <= G[nu+1/2, nu+1/2] = exp(-asinh((nu+1/2)/b))   [N]")
bs = np.logspace(-3, 3, 1201); worst = [np.inf, np.inf, np.inf]
for nu in range(0, 61):
    R = ive(nu + 1, bs) / ive(nu, bs)
    lo = G(bs, nu + .5, nu + 1.5); ss = G(bs, nu + .5, math.sqrt((nu + .5) * (nu + 1.5))); up = G(bs, nu + .5, nu + .5)
    worst[0] = min(worst[0], np.min((R - lo) / R)); worst[1] = min(worst[1], np.min((ss - R) / R)); worst[2] = min(worst[2], np.min((up - ss) / R))
    assert np.allclose(up, np.exp(-np.arcsinh((nu + .5) / bs)), rtol=1e-12)
print(f"    nu = 0..60, b in [1e-3, 1e3] (1201 points): min relative gaps (R-lo)/R = {worst[0]:.2e}, (SS-R)/R = {worst[1]:.2e}, (up-SS)/R = {worst[2]:.2e}"
      "  (all must be >= -1e-13; the gaps tend to 0 as b -> 0)")
assert min(worst) > -1e-13
# sign of the Riccati defect Phi(G) = G' - 1 + (2nu+1)G/b + G^2 :  Phi * s (a+s)^2 = s^2(2nu+1-2a) + s(a(2nu+2-a) - c^2) + c^2
mx = 0.0
for nu in (0, 1, 2, 5.5, 17):
    for a, c in ((nu + .5, nu + 1.5), (nu + .5, math.sqrt((nu + .5) * (nu + 1.5))), (nu + .5, nu + .5), (nu + 1, nu + 1), (nu, nu + 2)):
        for b in (0.03, 0.7, 2.0, 9.0, 80.0):
            s = math.sqrt(b * b + c * c); h = 1e-6 * b
            Gp = (G(b + h, a, c) - G(b - h, a, c)) / (2 * h); g = G(b, a, c)
            lhs = (Gp - 1 + (2 * nu + 1) * g / b + g * g) * s * (a + s) ** 2
            rhs = s * s * (2 * nu + 1 - 2 * a) + s * (a * (2 * nu + 2 - a) - c * c) + c * c
            mx = max(mx, abs(lhs - rhs) / (1 + abs(rhs)))
print(f"    algebraic identity for the Riccati defect (finite differences vs closed form): max relative mismatch {mx:.1e}")

# ---------------- (2) facts F1-F3 about m(b) = b * (-log(I2/I1)) ----------------
def R1_enclosure(b: Fraction, K=80):
    """Exact rational enclosure of I2(b)/I1(b) from the power series (all terms positive; geometric tail bound)."""
    h2 = (b / 2) ** 2
    def encl(nu):
        t = (b / 2) ** nu / math.factorial(nu); s = Fraction(0)
        for k in range(K):
            s += t; t = t * h2 / ((k + 1) * (k + 1 + nu))
        q = h2 / ((K + 1) * (K + 1 + nu)); assert q < Fraction(1, 2)
        return s, s + t / (1 - q)          # t is the K-th term; tail <= t/(1-q)
    l1, u1 = encl(1); l2, u2 = encl(2)
    return l2 / u1, u2 / l1
def m_enclosure(b: Fraction):
    lo, up = R1_enclosure(b); bf = float(b)
    return bf * (-math.log(float(up)) - SL) - SL, bf * (-math.log(float(lo)) + SL) + SL
print("\n(2) Facts on m(b) = b*ell(b), ell = -log(I2/I1)   [cert with hypotheses: exact rational series, float log]")
LIP = 1.5       # |m'| <= 1.5 on [1, 15.5]: m' in [ell_lo - 4/(1.5+sqrt(b^2+6.25)), ell_hi - 1.5/(1.5+sqrt(b^2+3.75))] subset [-0.96, 1.44]  [D]
ell_lo = lambda b: math.log((1.5 + math.sqrt(b * b + 3.75)) / b)
ell_hi = lambda b: math.log((1.5 + math.sqrt(b * b + 6.25)) / b)
assert -4 / (1.5 + math.sqrt(1 + 6.25)) > -0.96 and ell_hi(1.0) < 1.44
N = 512; mmax = -1; bmax = None; wid = 0
for i in range(N, int(15.5 * N) + 1):
    lo, up = m_enclosure(Fraction(i, N)); wid = max(wid, up - lo)
    if up > mmax: mmax, bmax = up, i / N
Mbar = mmax + LIP / (2 * N)
print(f"    F1: grid b = i/512 on [1, 15.5]: max of upper enclosures = {mmax:.9f} at b = {bmax:.4f} (max enclosure width {wid:.1e});")
print(f"        + Lipschitz slack 1.5/1024 -> sup over [1,15.5] <= {Mbar:.6f};  (0,1]: m <= log 5 = {math.log(5):.4f};  [15.5,inf): m <= 1.5 + 3.125/15.5 = {1.5 + 3.125 / 15.5:.5f}")
MB = max(Mbar, math.log(5) + 1e-9, 1.5 + 3.125 / 15.5)
print(f"        => sup_b m(b) <= Mbar = {math.ceil(MB * 1e4) / 1e4:.4f} (rounded up);  kappa = 0.88 needs Mbar <= 1.5/0.88 = {1.5 / 0.88:.5f}: {MB <= 1.5 / 0.88}")
assert MB <= 1.5 / 0.88
N2 = 1024; mmin = min(m_enclosure(Fraction(i, N2))[0] for i in range(int(1.6 * N2), int(1.8 * N2) + 2))
print(f"    F2: m >= 1.5 on [1.6, inf):  grid b = i/1024 on [1.6, 1.8]: min lower enclosure {mmin:.6f} - slack {LIP / (2 * N2):.5f} >= 1.5: {mmin - LIP / (2 * N2) >= 1.5};"
      f"  b >= 1.8: m >= m_lo(b) >= 1.5 because m_lo(1.8) = {1.8 * ell_lo(1.8) - 1e-9:.6f} >= 1.5 and y -> phi(y) - 1.5 y is positive then changes sign once")
assert mmin - LIP / (2 * N2) >= 1.5 and 1.8 * ell_lo(1.8) - 1e-9 >= 1.5
# single-crossing structure of phi(y) - 1.5y, phi(y) = log(1.5y + sqrt(1+3.75y^2)): phi' >= 1.5 <=> 3.75/s - 2.25 >= 5.625 y/(s+1); LHS decreasing, RHS increasing
ys = np.linspace(1e-4, 5, 50001); s = np.sqrt(1 + 3.75 * ys ** 2); d = 3.75 / s - 2.25 - 5.625 * ys / (s + 1)
print(f"        check: 3.75/s - 2.25 - 5.625y/(s+1) changes sign exactly once on (0,5]: {int(np.sum(np.diff(np.sign(d)) != 0)) == 1} (at y = {ys[np.argmax(d < 0)]:.4f})")
pieces = ((1e-9, 1.0), (1.0, 1.3), (1.3, 1.5), (1.5, 1.6)); ok = True
for a, b in pieces:      # on [a,b]: m' >= ell_lo(b) - 4/(1.5 + sqrt(a^2+6.25))   (both terms monotone decreasing in b)
    v = ell_lo(b) - SL - 4 / (1.5 + math.sqrt(a * a + 6.25)); ok &= v > 0
    print(f"    F3: m' >= ell_lo({b}) - 4/(1.5+sqrt({a:.1f}^2+6.25)) = {v:.4f} > 0 on ({a:.1f}, {b}]")
assert ok
print("        => m is increasing on (0, 1.6]")

# ---------------- helpers: exact lattice delta in log form ----------------
def logdelta(A, beta, nmax=600):
    n = np.arange(0, nmax); v = ive(n + 1, beta); okm = v > 0
    lw = np.full(nmax, -np.inf); lw[okm] = A * (np.log(v[okm]) - np.log(ive(1, beta)))
    return math.log(2) + logsumexp(lw[1::2]) - logsumexp(lw)
def logdelta_cont(x, nmax=600):
    n = np.arange(0, nmax); lw = -x * n * (n + 2) / 2.0
    return math.log(2) + logsumexp(lw[1::2]) - logsumexp(lw)
logu1 = lambda beta: math.log(ive(2, beta) / ive(1, beta))

# ---------------- (3) leading-term inequality ----------------
print("\n(3) Leading term: u_1(A/x)^A <= u_1(A0/(kappa x))^A0 for all A >= A0 >= 1, x > 0   [N on a grid; D in the README]")
A0s = (1, 2, 3, 4, 7, 16, 64, 256); mult = (1, 1.01, 1.3, 2, 3.7, 4, 10, 64, 1000); xs = np.logspace(-2, 2.7, 236)
for kap in (0.75, 0.88, 0.8828):
    w = -np.inf
    for A0 in A0s:
        for mu in mult:
            A = A0 * mu
            for x in xs:
                w = max(w, A * logu1(A / x) - A0 * logu1(A0 / (kap * x)))
    print(f"    kappa = {kap}: max over grid of log[u_1^A(fine)/u_1^A0(coarse)] = {w:.3e}  (must be <= 0)")
    assert w <= 1e-9

# ---------------- (4) constants ----------------
print("\n(4) Constant C(x1, kappa) = (1+T)(Zc bound), uniform in A >= A0 >= 1 (worst case A0 = 1), rounded up; also for A0 >= 4 and A0 >= 16")
def Cconst(x1, kap, A0=1, nmax=400):
    e = lambda k, xx: math.exp(-A0 * math.asinh((k + .5) * xx / A0))
    T = 0.0; p = 1.0
    for n in range(2, nmax):
        p *= e(n, x1)
        if n % 2 == 1: T += p
    Z = 1.0; p = 1.0
    for n in range(1, nmax):
        p *= e(n, kap * x1); Z += p
    return (1 + T) * Z * (1 + 1e-12) + 1e-12       # terms beyond nmax are < 1e-300
tab = {}
for kap in (0.75, 0.88):
    for x1 in (1, 2, 3, 4, 6):
        tab[(kap, x1)] = [math.ceil(Cconst(x1, kap, A0) * 1e3) / 1e3 for A0 in (1, 4, 16)]
        print(f"    kappa = {kap}, x >= {x1}: C = {tab[(kap, x1)][0]:.3f} (any A0), {tab[(kap, x1)][1]:.3f} (A0 >= 4), {tab[(kap, x1)][2]:.3f} (A0 >= 16)")

# ---------------- (5) the theorem on a grid ----------------
print("\n(5) Theorem: delta(A, A/x) <= C * delta(A0, A0/(kappa x)) for A >= A0, x >= x1   [N on a grid]")
print("    reported: max over the grid of delta_fine/delta_coarse(kappa x)  (empirical best C), for x >= x1 and for all x in [0.01, 500]")
xs = np.logspace(-2, 2.7, 142)
for kap in (0.75, 0.88):
    for A0 in (1, 2, 4, 16, 64):
        best = {x1: -np.inf for x1 in (0, 1, 2, 4)}
        for mu in (1, 1.5, 2, 4, 16, 256, 4096):
            A = A0 * mu
            for x in xs:
                r = logdelta(A, A / x) - logdelta(A0, A0 / (kap * x))
                for x1 in best:
                    if x >= x1: best[x1] = max(best[x1], r)
        for x in xs:                                           # continuum as the fine theory
            r = logdelta_cont(x) - logdelta(A0, A0 / (kap * x))
            for x1 in best:
                if x >= x1: best[x1] = max(best[x1], r)
        idx = (1, 4, 16).index(A0) if A0 in (1, 4, 16) else (0 if A0 < 4 else 2 if A0 >= 16 else 1)
        okk = all(math.exp(best[x1]) <= tab[(kap, x1)][idx] for x1 in (1, 2, 4))
        print(f"    kappa = {kap}, A0 = {A0:3d}: sup ratio = {math.exp(best[0]):.4f} (all x), {math.exp(best[1]):.4f} (x>=1), {math.exp(best[2]):.4f} (x>=2), "
              f"{math.exp(best[4]):.4f} (x>=4);  within the proved C: {okk}")
        assert okk

# ---------------- (6) sharpness ----------------
print("\n(6) Sharpness: kappa* = 1.5 / sup m.  With kappa > kappa* the ratio delta_cont(x)/delta_A0(kappa x) is unbounded as A0 grows (x = A0/(kappa b*))")
from scipy.optimize import minimize_scalar
r = minimize_scalar(lambda b: b * logu1(b), bounds=(1, 10), method="bounded", options={"xatol": 1e-12})
bstar, Mstar = r.x, -r.fun
print(f"    sup m = {Mstar:.6f} at b* = {bstar:.4f} [N];  kappa* = {1.5 / Mstar:.5f};  continuum value m(inf) = 1.5;  m(b) = 1.5 + 0.75/b + O(1/b^2)")
for kap in (0.88, 0.8828, 0.89, 0.90, 0.95, 1.0):
    out = []
    for A0 in (16, 64, 256, 1024):
        x = A0 / (kap * bstar); out.append(f"A0={A0}: {math.exp(min(700, logdelta_cont(x) - logdelta(A0, bstar))):.3e}")
    print(f"    kappa = {kap}: delta_cont(x)/delta_A0(kappa x) at x = A0/(kappa b*):  " + ",  ".join(out))
# ---------------- (7) variant kappa = 1 ----------------
f7 = lambda b: (-b * logu1(b) - 1.5) / b
r7 = minimize_scalar(lambda b: -f7(b), bounds=(1.2, 6), method="bounded", options={"xatol": 1e-10})
print(f"\n(7) Variant kappa = 1 [N]: the continuum leading term exceeds the coarse one by at most exp(c0*A0), c0 = sup_b (m(b)-1.5)/b = {-r7.fun:.5f} at b = {r7.x:.4f}"
      f"  (P with kappa = 1 needs C ~ exp(c0*A0): A0 = 16 -> {math.exp(-r7.fun * 16):.2f}, A0 = 64 -> {math.exp(-r7.fun * 64):.1f})")
print("\nALL CHECKS PASSED")
