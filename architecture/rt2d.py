#!/usr/bin/env python3
"""ARC - exact 2D illustration of question 2 (distance from Wilson after k blocking steps).

2D SU(2) Wilson in axial gauge: plaquette holonomies of disjoint blocks of n plaquettes are
independent with density w_s^{*n} (convolution).  Normalised character coefficients multiply:
c_m(n) = d_m(s)^n, d_m(s) = I_{m+1}(s)/I_1(s).  The renormalised trajectory (RT) of this exact
RG at fixed physical size is the heat kernel p_t, c_m = exp(-t m(m+2)), with t fixed by
<chi_1>:  d_1(s)^n = exp(-3t).  2x2 blocking = n -> 4n (k steps: n = 4^k).

For fixed t (fixed physical block size) and k = 0..K we print
  D_RT  = half-oscillation over theta of ln w_s^{*n} - ln p_t          (distance from the RT)
  D_W   = min_{s'} half-oscillation of ln w_s^{*n} - s' cos(theta)     (distance from the Wilson family)
  D_RT^sf, D_W^sf: same on the small-field set theta <= 2 sqrt(6t)    (typical theta ~ sqrt(6t))
All per plaquette (the 2D analogue of the per-site norms of crossover-rg / rg-trajectories).
Arithmetic: Python Decimal, 80 digits (the alternating character series cancels near theta = pi);
minima on a grid of 400 angles plus golden section in s'.  [N]: no interval enclosure.
"""
from decimal import Decimal as Dm, getcontext
import math

getcontext().prec = 80
PI = Dm("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")


def dcos(x):
    # cos by Taylor series (|x| <= pi), Decimal
    x2 = x * x
    term, s, k = Dm(1), Dm(1), 0
    while True:
        k += 2
        term = -term * x2 / (k * (k - 1))
        if abs(term) < Dm(10) ** -78:
            break
        s += term
    return s


def dexp(x):
    return x.exp()


def bessel_ratios(s, mmax):
    """d_m = I_{m+1}(s)/I_1(s), m = 0..mmax, Miller backward recurrence in Decimal."""
    s = Dm(s)
    M = int(float(s) + 60 * math.sqrt(float(s)) + 2 * mmax + 200)
    Ip1, I = Dm(0), Dm(1) / Dm(10) ** 30
    vals = {}
    for m in range(M, 0, -1):          # I_{m-1} = I_{m+1} + (2m/s) I_m
        Im1 = Ip1 + (2 * m) / s * I
        Ip1, I = I, Im1
        if m - 1 <= mmax + 1:
            vals[m - 1] = I
        # rescale to avoid overflow
        if I > Dm(10) ** 40:
            Ip1 /= Dm(10) ** 40
            I /= Dm(10) ** 40
            vals = {k: v / Dm(10) ** 40 for k, v in vals.items()}
    I1 = vals[1]
    return [vals[m + 1] / I1 for m in range(mmax + 1)]


def solve_s(target_d1, lo=1e-6, hi=1e7):
    """s with I_2(s)/I_1(s) = target (float bisection on a float Bessel ratio via scipy)."""
    from scipy.special import ive
    f = lambda s: ive(2, s) / ive(1, s) - target_d1
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return math.sqrt(lo * hi)


def density(coeffs, cth):
    """sum_m (m+1) c_m U_m(cos th), Chebyshev U recurrence."""
    u0, u1 = Dm(1), 2 * cth
    tot = coeffs[0] * u0 + (2 * coeffs[1] * u1 if len(coeffs) > 1 else 0)
    for m in range(2, len(coeffs)):
        u0, u1 = u1, 2 * cth * u1 - u0
        tot += (m + 1) * coeffs[m] * u1
    return tot


def half_osc(vals):
    return 0.5 * (max(vals) - min(vals))


def wilson_fit(lnf, cs):
    """min over s' of half-oscillation of lnf - s' cos (convex in s')."""
    g = lambda sp: half_osc([a - sp * c for a, c in zip(lnf, cs)])
    a, b = -10.0, 1e4
    # coarse scan then golden section
    grid = [10 ** (x / 20) for x in range(-60, 81)]
    best = min(grid, key=g)
    a, b = best / 1.2, best * 1.2
    phi = (math.sqrt(5) - 1) / 2
    for _ in range(80):
        c1, c2 = b - phi * (b - a), a + phi * (b - a)
        if g(c1) < g(c2):
            b = c2
        else:
            a = c1
    sp = 0.5 * (a + b)
    return g(sp), sp


def run(t, kmax=4, nth=400, mmax=None):
    if mmax is None:
        mmax = int(math.sqrt(200.0 / t)) + 20
    ths = [PI * Dm(i) / Dm(nth) for i in range(1, nth + 1)]
    cths = [dcos(x) for x in ths]
    thf = [float(x) for x in ths]
    sf_lim = min(math.pi, 2 * math.sqrt(6 * t))
    hk = [dexp(-Dm(str(t)) * m * (m + 2)) for m in range(mmax + 1)]
    ln_hk = [float(density(hk, c).ln()) for c in cths]
    rows = []
    for k in range(kmax + 1):
        n = 4 ** k
        s = solve_s(math.exp(-3 * t / n))
        d = bessel_ratios(s, mmax)
        coeffs = [dm ** n for dm in d]
        ln_w = [float(density(coeffs, c).ln()) for c in cths]
        diff = [a - b for a, b in zip(ln_w, ln_hk)]
        sfi = [i for i, x in enumerate(thf) if x <= sf_lim]
        dRT = half_osc(diff)
        dRTsf = half_osc([diff[i] for i in sfi])
        cs = [float(c) for c in cths]
        dW, sp = wilson_fit(ln_w, cs)
        dWsf, spsf = wilson_fit([ln_w[i] for i in sfi], [cs[i] for i in sfi])
        rows.append((k, n, s, dRT, dRTsf, dW, sp, dWsf))
    # distance of the RT itself from the Wilson family (k -> infinity limit of D_W)
    dWinf, spinf = wilson_fit(ln_hk, [float(c) for c in cths])
    sfi = [i for i, x in enumerate(thf) if x <= sf_lim]
    dWinfsf, _ = wilson_fit([ln_hk[i] for i in sfi], [float(cths[i]) for i in sfi])
    return rows, (dWinf, spinf, dWinfsf), sf_lim, mmax


if __name__ == "__main__":
    print(__doc__)
    for t in (0.05, 0.1, 0.25, 0.5, 1.0):
        rows, inf, sfl, mm = run(t)
        print(f"t = {t}   (u ~ g^2 l analogue; small-field theta <= {sfl:.3f}; m <= {mm})")
        print(" k    n        s       D_RT     D_RT^sf    D_W      s'_W     D_W^sf")
        for k, n, s, a, b, c, sp, e in rows:
            print(f" {k} {n:4d} {s:10.3f} {a:9.3e} {b:9.3e} {c:9.4f} {sp:9.3f} {e:9.3e}")
        print(f" RT (heat kernel) vs Wilson family: D_W(inf) = {inf[0]:.4f} (s' = {inf[1]:.3f}),"
              f" small-field {inf[2]:.3e}")
        ratios = [rows[i][3] / rows[i + 1][3] for i in range(len(rows) - 1)]
        print(" D_RT(k)/D_RT(k+1):", " ".join(f"{r:.2f}" for r in ratios))
        print()
