"""Independent referee checks for continuum-toy (TOY) and continuum-hplus (HPL).  Run from the project root:
   OMP_NUM_THREADS=1 nice -n 10 .venv/bin/python review-continuum-dic14/toy_hpl_indep.py
TOY: Riccati bound r_n < b_n on a grid; seed bound on the first windows; physical size constant; Villain B(t) minimum,
     constants e^{24/5}>101, e^{44/7}<550, e^4<55, -4log(1-e^{-2pi}) > 4/550; (M_delta) failure B(20)-B(10) > 0.
HPL: continuum X(M) = L^3 B(M) - B(LM) by a closed Bessel-K/Yukawa lattice sum; lattice x_n by the heat-kernel (I_k Bessel)
     representation (method different from the folder's cycle determinant); rate of convergence; counterexample increments.
"""
import numpy as np
from math import asinh, exp, log, pi, sqrt
from scipy.special import ive
from scipy.integrate import quad

print("TOY 1. Riccati: r_n = I_{n+1}/I_n < b_n = exp(-arsinh((n+1/2)/beta))  [N grid]")
worst = -1
for beta in [0.05, 0.3, 1, 2, 5, 16, 20.25, 50, 200]:
    for n in range(1, 8):
        rn = ive(n + 1, beta) / ive(n, beta); bn = exp(-asinh((n + 0.5) / beta))
        worst = max(worst, float(rn - bn))
print("  max (r_n - b_n) over grid = %.3e (<0 expected)" % worst)
print("TOY 2. seed on the first windows (t* = 4, N_k = 8, 9, ...): delta_{N_k^2}(beta) at both window ends, eta = 0.01")
def delta2d(A, beta, numax=60):
    I1 = ive(1, beta)
    return float(np.log(sum((ive(nu, beta) / I1) ** A for nu in range(1, numax))))
for Nk, Nk1 in ((9, 8), (10, 9), (16, 15)):
    bl, br = Nk1 ** 2 / 4, Nk ** 2 / 4
    print("  N_k=%d window (%.2f, %.2f]: delta at right end %.5f, at left end %.5f ; g*N*a = 2N/sqrt(beta) in [%.4f, %.4f) ; 3*sqrt(2) = %.4f"
          % (Nk, bl, br, delta2d(Nk * Nk, br), delta2d(Nk * Nk, bl * 1.000001), 2 * Nk / sqrt(br), 2 * Nk / sqrt(bl), 3 * sqrt(2)))
print("  beta*arsinh(3/(2beta)) at beta = 2: %.4f (>= 6/5)" % (2 * asinh(0.75)))
print("TOY 3. Villain constants")
Theta = lambda y: 1 + 2 * sum(exp(-y * n * n) for n in range(1, 60))
Bt = lambda t: 0.5 * log(t / (2 * pi)) + 3 * log(Theta(t / 2))
ts = np.exp(np.linspace(np.log(0.01), np.log(1000), 20001))
vals = [Bt(t) for t in ts]
i = int(np.argmin(vals))
print("  min_t B(t) = %.5f at t = %.3f (claim: >= 1/20)" % (vals[i], ts[i]))
print("  e^{24/5} = %.3f > 101 ; e^{44/7} = %.3f < 550 ; e^4 = %.3f < 55 ; -4log(1-e^{-2pi}) = %.6f > 4/550 = %.6f"
      % (exp(24 / 5), exp(44 / 7), exp(4), -4 * log(1 - exp(-2 * pi)), 4 / 550))
print("  B(20) - B(10) = %.5f (>0 => delta decreases from beta=N/20 to N/10); bound 1/2 log2 - 3 log Theta(5) = %.5f" % (Bt(20) - Bt(10), 0.5 * log(2) - 3 * log(Theta(5))))

print("\nHPL 1. continuum B(M) = sum_{w != 0} e^{-M r}(1 + M r)/(4 pi r^3), r = |w|  (closed form of the heat-kernel integral)")
def Bcont(M, R=40):
    g = np.arange(-R, R + 1); X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    r = np.sqrt(X * X + Y * Y + Z * Z).ravel(); r = r[r > 0]
    return float(np.sum(np.exp(-M * r) * (1 + M * r) / (4 * pi * r ** 3)))
L = 2
X1 = L ** 3 * Bcont(1.0) - Bcont(L * 1.0)
print("  X(1) = 8B(1) - B(2) = %.10f   (folder: 6.2131575901)" % X1)
eps = 1e-6
print("  X'(1) ~ %.5f (<0 claimed)" % ((L ** 3 * Bcont(1 + eps) - Bcont(L * (1 + eps)) - L ** 3 * Bcont(1 - eps) + Bcont(L * (1 - eps))) / (2 * eps)))
print("HPL 2. lattice x_n = 8 B_n(M) - B_{2n}(2M) via p_u(x) = prod_i e^{-2u} I_{x_i}(2u) [N]")
def Bn(n, M, W=80):
    m2 = (M / n) ** 2
    wv = np.arange(1, W + 1)
    def integrand(logu):
        u = exp(logu)
        f0 = ive(0, 2 * u); S = f0 + 2 * ive(n * wv, 2 * u).sum()   # periodisation factorises over the 3 directions
        return 0.5 * exp(-m2 * u) * n ** 3 * (S ** 3 - f0 ** 3)
    lo, hi = log(1e-3), log(400 * n * n / M ** 2)
    pts = list(np.linspace(lo, hi, 25))
    return sum(quad(integrand, a, b, limit=200, epsabs=1e-13, epsrel=1e-11)[0] for a, b in zip(pts[:-1], pts[1:]))
for n, ref in ((4, 6.72219587), (8, 6.30880218), (16, 6.23543395), (32, 6.21864145)):
    xn = 8 * Bn(n, 1.0) - Bn(2 * n, 2.0)
    print("  n=%3d: x_n = %.8f (folder %.8f) ; n^2 (x_n - X(1)) = %.4f" % (n, xn, ref, n * n * (xn - X1)))
print("HPL 3. counterexample: M_j = 1 + (-1)^j/(j+2); increments X(M_{j+1}) - X(M_j) for j even (continuum part only)")
s = 0
for j in range(0, 40, 2):
    inc = (L ** 3 * Bcont(1 - 1 / (j + 3)) - Bcont(L * (1 - 1 / (j + 3)))) - (L ** 3 * Bcont(1 + 1 / (j + 2)) - Bcont(L * (1 + 1 / (j + 2))))
    s += inc
    if j in (0, 10, 20, 38): print("  j=%2d: increment %.5f, (j+2)*increment = %.4f, partial sum of rises %.4f" % (j, inc, (j + 2) * inc, s))
