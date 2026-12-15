#!/usr/bin/env python3
"""uv-perturbative / kappa_oneloop.py

(1) One-loop O(a) shift of the lattice coupling in 3D pure SU(N) Wilson theory,
    from G.D. Moore, "O(a) errors in 3-D SU(N) Higgs theories", hep-lat/9709053,
    Eq. (25) (pure gauge: drop the square-bracket [adjoint] and curly-bracket
    {fundamental} terms, as the paper says right after Eq. (30)).
    Lattice action (Moore Eq. (23)): 2/(Z_g g^2 a^4) sum Tr(1-P)  =>  beta_L = 2N/(Z_g g^2 a),
    so beta_L = 2N/(g^2 a) + kappa_1 with kappa_1 = (2N/(g^2 a)) (Z_g^{-1}-1).
    Check: with the fundamental-Higgs bracket and N = 2 one must recover Eq. (80): 0.6674 g^2 a/4.
(2) Comparison with the empirical 1/beta coefficients used in the project
    (glueball a m = 6.3/beta (1+0.9/beta); Teper eq. 67 string fit
    beta_I a sqrt(sigma) = 1.341 - 0.421/beta_I, beta_I = beta <u_p>) and with mean field.
(3) Exact 2D SU(2) check of the mechanism "O(a) = shift of beta":
    torus partition function Z(A) = sum_j (I_{2j+1}(beta)/I_1(beta))^A (bulk removed),
    one-loop shift kappa_2D = 1/2 (Bessel asymptotics), mean field would give 3/2.
All numbers: double precision [N]; the formulas are [D] (2D) or [K] (Moore).
"""
import math
import numpy as np
from scipy.special import ive

SIGMA = 3.175911536   # Moore: Sigma
XI = 0.152859325      # Moore: xi


def bracket_pure(N):
    """Moore Eq. (25) without Higgs brackets: (2pi/(9N))(2N^2-3) + N(37 xi/12 - pi/9)."""
    return 2 * math.pi / (9 * N) * (2 * N * N - 3) + N * (37 * XI / 12 - math.pi / 9)


def bracket_fund():
    return SIGMA / 24 - XI / 6


def kappa1(N, fund=False):
    """beta_L - 2N/(g^2 a) at one loop.  Z_g^{-1}-1 = (g^2 a/(4 pi)) B ;  kappa = 2N B/(4 pi)."""
    B = bracket_pure(N) + (bracket_fund() if fund else 0.0)
    return 2 * N * B / (4 * math.pi)


print("=== (1) Moore hep-lat/9709053 Eq. (25), one-loop O(a) coupling shift ===")
k_h = kappa1(2, fund=True)
print(f"SU(2)+fundamental Higgs: (Z_g^-1 - 1)/(g^2 a/4) = {k_h:.4f}   (paper Eq. (80): 0.6674)")
for N, ref, eq in ((3, 1.3299, 88), (5, 2.454, 94)):
    Badj = bracket_pure(N) + N * (SIGMA / 24 - XI / 6)          # adjoint Higgs: square bracket N[...]
    print(f"SU({N})+adjoint Higgs:     (Z_g^-1 - 1)/(g^2 a/4) = {Badj/math.pi:.4f}   (paper Eq. ({eq}): {ref})")
for N in (2, 3, 4):
    print(f"pure SU({N}): beta_L = {2*N}/(g^2 a) + kappa_1,  kappa_1 = {kappa1(N):.6f}")
K1 = kappa1(2)
print(f"=> SU(2): a g^2 = 4/(beta - {K1:.4f}) + O(beta^-3);  t_eff = n/(beta - kappa_1)")

print("\n=== (2) empirical 1/beta coefficients (asymptotic reading) and mean field ===")
print("glueball fit  a m = 6.3/beta (1 + 0.9/beta)       -> kappa_glue  = 0.900")
k_str = 1.0 - 0.421 / 1.341
print(f"string fit    a sqrt(s) = 1.341/b_I (1-0.314/b_I),  b_I = beta - 1 + O(1/beta) -> kappa_str = {k_str:.3f}")
print("mean field    beta_I = beta <u_p>, 1-<u_p> = (N^2-1)/(d beta) = 1/beta (3D SU(2)) -> kappa_MF = 1.000")
print("Only the one-loop kappa_1 is a derived number; the fitted ones absorb O(1/beta^2) and O(a^2).")

print("\n=== (3) exact 2D SU(2) check: increments under refinement at fixed physical area ===")
# 2D: Z(A, beta) / c_0^A = sum_j r_j^A, r_j = I_{2j+1}/I_1.  'e' of a box A vs doubled 2A:
#   e2(A; beta) = 2 log Z(A) - log Z(2A)   (bulk cancels exactly at equal beta)
# continuum: r_j^A -> exp(-2 j(j+1) s), s = A/beta_eff.  Ray: A -> 4A, beta -> 4beta (a^2 g^2 ~ 1/beta).


def logZ2d(A, beta, jmax=400):
    j = np.arange(jmax)
    with np.errstate(divide="ignore"):
        lr = np.log(ive(2 * j + 1, beta)) - np.log(ive(1, beta))
    x = A * lr
    m = x.max()
    return m + math.log(np.exp(x - m).sum())


def logZcont(s, jmax=4000):
    j = np.arange(jmax)
    x = -2.0 * j * (j + 1) * s
    return math.log(np.exp(x).sum())


def e2(A, beta):
    return 2 * logZ2d(A, beta) - logZ2d(2 * A, beta)


def e2cont(s):
    return 2 * logZcont(s) - logZcont(2 * s)


def de2cont(s, h=1e-6):
    return (e2cont(s * (1 + h)) - e2cont(s * (1 - h))) / (2 * s * h)


print(" tau = A/beta (small box), steps A -> 4A, beta -> 4 beta; eps = e(4A;4b) - e(A;b)")
print(" pred1 = (3/4) kappa tau|e'|/beta (linear, kappa = 1/2);  ratio eps/pred1 ;  ratio with mean-field kappa = 3/2")
for tau in (0.25, 0.5, 1.0):
    ec = e2cont(tau)
    print(f" tau = {tau}:  e_inf = {ec:.6f}")
    A = 8
    while A <= 8 * 4 ** 5:
        b = A / tau
        eps = e2(4 * A, 4 * b) - e2(A, b)
        pred = 0.75 * 0.5 * tau * abs(de2cont(tau)) / b
        dev = e2(A, b) - ec
        dev_shift = e2(A, b) - e2cont(A / (b - 0.5))
        print(f"   A={A:6d} beta={b:10.3f}  e-e_inf={dev:+.3e}  e-e_inf(shifted)={dev_shift:+.3e}"
              f"  eps={eps:+.3e}  eps/pred1={eps/pred:.4f}  eps/pred_MF={eps/(3*pred):.4f}")
        A *= 4
print(" => in 2D the refinement increments are positive, ~1/beta, and the shift beta -> beta - 1/2 removes")
print("    the 1/beta term (residual ~1/beta^2); mean field (kappa = 3/2) overestimates by 3x.")
