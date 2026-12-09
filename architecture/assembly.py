#!/usr/bin/env python3
"""ARC - arithmetic of the assembly theorem (Teorema di assemblaggio), section 1 of README.

Everything here is elementary arithmetic on the proved Ordinary-seed lemma of paper-ff/
(C = 147/5, thresholds delta_s = -log(97/98), 0.031, 0.050) and on the crude tolerance lemma
(Lemma T of README section 1.4).  Decimal with 60 digits; every lower bound printed is rounded
DOWN (ROUND_FLOOR), every upper bound UP (ROUND_CEILING), to the digits shown.  [D, aritmetica]
"""
from decimal import Decimal as D, getcontext, ROUND_FLOOR, ROUND_CEILING
import math

getcontext().prec = 60
C = D(147) / D(5)
DELTA_S = -(D(97) / D(98)).ln()


def lo(x, q="0.0001"):
    return x.quantize(D(q), rounding=ROUND_FLOOR)


def hi(x, q="0.0001"):
    return x.quantize(D(q), rounding=ROUND_CEILING)


def gap_const(eps0):
    """lattice-gap constant c with m_M > c / n for every square M >= n, given Delta(n) <= eps0."""
    if eps0 <= DELTA_S:
        return (1 / (C * eps0)).ln()
    if eps0 <= D("0.031"):
        return (D(500) / D(147)).ln() / 2
    if eps0 <= D("0.050"):
        return (D(500) / D(147)).ln() / 4
    raise ValueError


print(__doc__)
print("delta_s =", hi(DELTA_S, "0.0000001"))
print()
print("A. Ordinary-seed constant c(eps0): m_M > c/n (lattice units), M >= n")
for e in ("0.0015314718", "0.0081534", "0.0102565", "0.031", "0.050"):
    e = D(e)
    if e > DELTA_S and e < D("0.031"):
        e = D("0.031")
    print(f"  eps0 = {e}:  c >= {lo(gap_const(e))}")
print()
print("B. Physical gap from a Delta certificate on a torus of physical side Lambda = g^2 L")
print("   m/g^2 = beta*m/4 > c/Lambda, because n = L/a and g^2 a = 4/beta.  (Lambda_M = max over beta)")
for e in ("0.0081534", "0.031", "0.050"):
    c = gap_const(D(e))
    row = "  ".join(f"Lam={L}: {lo(c / D(L))}" for L in (3, 5, 10, 20, 40, 80))
    print(f"  eps0 = {e}: {row}")
print()
print("C. Existing seed (Wilson, side 4, fine lattice): Lambda = 16/beta")
for b, e in (("1.50", "0.0015314718"), ("1.50", "0.0081534"), ("1.63", "0.0102565"),
             ("1.76", "0.031"), ("1.76", "0.050"), ("1.80", "0.050")):
    c = gap_const(D(e))
    L = D(16) / D(b)
    print(f"  beta = {b}, Delta(4) <= {e}: Lambda = {hi(L)}, lattice m > {lo(c / 4)}, m/g^2 > {lo(c / L)}")
print("  (beta=1.50 with 0.0015314718 reproduces continuum/ C1: m > 0.7751, m/g^2 > 0.2906)")
print("  cells above 1.76 pass only 0.050: worst case is beta -> 1.76+ with c(0.050):",
      lo(gap_const(D("0.050")) * D("1.76") / 16), "= min over the band of m/g^2")
print()
print("D. Crude tolerance (Lemma T): |Delta_{ref+R}(n) - Delta_ref(n)| <= 16 n^3 (r + 3 p R_inf) + 9*omega")
print("   admissible r (per site, modulo constants) for a given margin, omega = 0, p_LF = 0")
for margin in ("0.0075", "0.0006", "0.00005"):
    m = D(margin)
    row = "  ".join(f"n={n}: {float(hi(m / (16 * n ** 3), '0.0000000001')):.2e}" for n in (2, 3, 4, 8, 16))
    print(f"  margin {margin}: {row}")
print("   measured non-TM remainder at the seed scale (crossover-rg, lower bound): >= 0.6 per site")
print(f"   shortfall at n = 4, margin 0.0075: factor >= {float(D('0.6') / (D('0.0075') / (16 * 64))):.3g}"
      f" (orders of magnitude: {math.log10(0.6 / (0.0075 / 1024)):.2f})")
print()
print("E. Scale bookkeeping: u = g^2 * (lattice spacing) = 4/beta_eff;  one factor-2 step doubles u")
print("   steps between two scales u1 < u2: ceil(log2(u2/u1)); beta range where MEDIO sees Wilson directly")
for u_uv in (0.1, 0.3, 0.7):
    for u_s, lab in ((16 / 6.0, "u_s = 2.67 (seed beta 1.5)"), (4 / 1.8, "u_s = 2.22 (seed beta 1.8)"),
                     (32.0, "u = 32 (SZZ-type BE, variant A)")):
        k = math.ceil(math.log2(u_s / u_uv))
        print(f"   u_UV = {u_uv}: {lab}: {k} steps")
    print(f"   u_UV = {u_uv}: MEDIO must also contain Wilson for beta in (1.80, {4 / u_uv:.1f}]")
print()
print("F. Supercritical ladder vs fixed physical size (side needed at beta, fine lattice units)")
print("   ladder (endpoint-lemma): N_k = 4*2^k at beta = 1.5*(20/19)^k  ->  N ~ 4*(beta/1.5)^13.51")
print("   descending chain: n(beta) = Lambda_M * beta / 4")
for b in (2, 3, 5, 10, 100):
    k = math.ceil(math.log(b / 1.5) / math.log(20 / 19))
    print(f"   beta = {b:>3}: ladder side 4*2^{k} = {4 * 2 ** k:.3g};  chain side (Lambda_M = 10) = {10 * b / 4:.3g}")
