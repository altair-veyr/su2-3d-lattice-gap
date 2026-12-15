"""Independent referee checks for osare-astra-5 (OSA5).  Run from the project root:
   OMP_NUM_THREADS=1 nice -n 10 .venv/bin/python review-continuum-dic14/osa5_indep.py
Sections:
 A  rank-two doubling: own exact-rational iteration (dyadic outward rounding), table q(x), threshold x*  [cert]
 B  massive lattice Gaussian on 3D tori: identities D(l;4l,2l)=..., e(2l) <= log W(C), Delta_2l <= log(W(A)^4W(B)^2W(C)) [N]
 C  Lagrange weights / remainder constants of the (K4) interpolation (exact rationals)  [D]
 D  two-section reduction: e = -log H(P2,Q2), e <= 2 log(1+r) <= 2 D_1/2 <= 2 I on random nonnegative PSD kernels [N]
 E  Gaussian (Mehler) kernel: I_J = e exactly (analytic) and on a grid [D]+[N]
 F  Taylor degrees 31/43 for l = beta = 4, 6 ; kappa_4 counterexample slope -24 ; Gaussian (K4) value -42N  [D]/[N]
"""
from fractions import Fraction as Q
from math import factorial, comb, log, exp, sqrt, pi
import numpy as np

print("=" * 78)
print("A. rank-two doubling map, own implementation (rounding up to multiples of 2^-64)")
SC = 2 ** 64
def up(x):  # round a positive Fraction up to a dyadic
    return Q(-((-x.numerator * SC) // x.denominator), SC)
def exp_up(x, K=30):
    # exp(x) <= sum_{k<=K} x^k/k! + x^(K+1)/(K+1)! * exp(x), exp(x) <= 3 for 0<=x<=1
    s = sum(x ** k / factorial(k) for k in range(K + 1))
    return up(s + 3 * x ** (K + 1) / factorial(K + 1))
def W(a):
    assert a >= 1 and (a - 1) ** 2 < 2, a
    return up(1 / (1 - (a - 1) ** 2 / 2))
def step(a):
    wa = W(a); b = up(a * a * wa); wb = W(b); c = up(b * b * wb); wc = W(c)
    return wc, up(wa ** 4 * wb ** 2 * wc)
# invariance of the pair (1.01, 1.022)
a1, d1 = step(Q(101, 100))
print("  step(1.01): exp e <= %.12f (<=1.01: %s), exp Delta <= %.12f (<=1.022: %s)" % (a1, a1 <= Q(101, 100), d1, d1 <= Q(1022, 1000)))
def factor(x, maxk=40):
    a = exp_up(x)
    for k in range(maxk):
        try: a, d = step(a)
        except AssertionError: return None
        if a <= Q(101, 100) and d <= Q(1022, 1000):
            return 2 ** (k + 1)
        if a > 2: return None
    return None
for s in ("0.05", "0.069", "0.075", "0.0758", "0.07583", "0.07584", "0.0759"):
    print("  e(l) <= %-8s -> factor q = %s" % (s, factor(Q(s))))
# threshold x* of the basin (float, bisection on the iteration A -> W(C(A)))
def Wf(a): return 1 / (1 - (a - 1) ** 2 / 2)
def conv(x, it=200):
    a = exp(x)
    for _ in range(it):
        if (a - 1) ** 2 >= 2 or a > 2: return False
        b = a * a * Wf(a); c = b * b * Wf(b)
        if (c - 1) ** 2 >= 2: return False
        a = Wf(c)
        if a < 1.0001: return True
    return False
lo, hi = 0.07, 0.08
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if conv(mid) else (lo, mid)
print("  [N] basin threshold of the rank-two iteration: x* = %.8f (the README's 0.07583 is %.2e below)" % (lo, lo - 0.07583))
print("  interpolated bound 9/8*8*1.01*0.022/7 + 3*0.6/128 =", Q(9, 8) * 8 * Q(101, 100) * Q(22, 1000) / 7 + Q(3, 128) * Q(6, 10),
      "=", float(Q(9, 8) * 8 * Q(101, 100) * Q(22, 1000) / 7 + Q(3, 128) * Q(6, 10)), "; log(1.022) < 0.022:", log(1.022) < 0.022)

print("=" * 78)
print("B. massive lattice Gaussian (RP, positive transfer matrix in every direction): test of the Sec.1 inequalities [N]")
def Fg(a, b, c, m2):
    k = [2 * np.pi * np.arange(n) / n for n in (a, b, c)]
    lam = (4 * np.sin(k[0] / 2) ** 2)[:, None, None] + (4 * np.sin(k[1] / 2) ** 2)[None, :, None] + (4 * np.sin(k[2] / 2) ** 2)[None, None, :]
    return -0.5 * np.log(lam + m2).sum()
def D(s, a, b, m2): return 2 * Fg(s, a, b, m2) - Fg(2 * s, a, b, m2)
worst = []
for m2 in (0.5, 1.0, 2.0, 4.0):
    for l in (1, 2, 3, 4):
        e = D(l, 2 * l, 2 * l, m2)
        lhs = D(l, 4 * l, 2 * l, m2); rhs = 2 * e + D(2 * l, 2 * l, 2 * l, m2) - 2 * D(2 * l, l, 2 * l, m2)
        A = exp(e)
        if (A - 1) ** 2 >= 2 or A > 2: print("  m2=%.2f l=%d e=%.4f outside W domain" % (m2, l, e)); continue
        B = A * A * Wf(A)
        if (B - 1) ** 2 >= 2: print("  m2=%.2f l=%d B outside domain" % (m2, l)); continue
        C = B * B * Wf(B)
        if (C - 1) ** 2 >= 2: print("  m2=%.2f l=%d C outside domain" % (m2, l)); continue
        e2 = D(2 * l, 4 * l, 4 * l, m2)
        Del = 8 * Fg(2 * l, 2 * l, 2 * l, m2) - Fg(4 * l, 4 * l, 4 * l, m2)
        ok = e2 <= log(Wf(C)) + 1e-12 and Del <= 4 * log(Wf(A)) + 2 * log(Wf(B)) + log(Wf(C)) + 1e-12 and D(l, 4 * l, 2 * l, m2) <= log(B) + 1e-12 and D(l, 4 * l, 4 * l, m2) <= log(C) + 1e-12
        print("  m2=%.2f l=%d  e=%.5f  identity err=%.1e  e(2l)=%.3e <= %.3e  Delta(2l)=%.3e <= %.3e  ok=%s"
              % (m2, l, e, abs(lhs - rhs), e2, log(Wf(C)), Del, 4 * log(Wf(A)) + 2 * log(Wf(B)) + log(Wf(C)), ok))
        worst.append(ok)
print("  all inequalities hold:", all(worst))

print("=" * 78)
print("C. interpolation constants (exact) [D]")
ys = [Q(k, 1000) for k in range(1, 1000)]
def L(i, y):  # Lagrange weights on nodes -1,0,1,2
    nodes = [-1, 0, 1, 2]; v = Q(1)
    for j in nodes:
        if j != i: v *= Q(y - j, i - j)
    return v
mpos = max(sum(max(L(i, y), 0) for i in (-1, 0, 1, 2)) for y in ys)
mrem = max((y + 1) * y * (1 - y) * (2 - y) for y in ys)
print("  max positive-weight sum on grid:", mpos, "(<= 9/8)", mpos <= Q(9, 8), "; max node product:", mrem, "(<= 9/16)", mrem <= Q(9, 16))
print("  3*0.6/128 = 0.6*(9/16)/24:", Q(6, 10) * Q(9, 16) / 24 == Q(3, 128) * Q(6, 10))

print("=" * 78)
print("D. two-section reduction on random nonnegative PSD kernels [N]")
rng = np.random.default_rng(20261214)
def section_quantities(A):
    A = (A + A.T) / 2
    t2 = np.trace(A @ A); J = A * A / t2
    mu = J.sum(1)
    e = -log(np.trace(A @ A @ A @ A) / t2 ** 2)
    ev = np.sort(np.linalg.eigvalsh(A))[::-1]
    r = (ev[1:] ** 2).sum() / ev[0] ** 2
    prod = np.outer(mu, mu)
    msk = (J > 0) & (prod > 0)
    I = float((J[msk] * np.log(J[msk] / prod[msk])).sum()) if np.all(prod[J > 0] > 0) else float('inf')
    H = float(np.sqrt(J * prod).sum()); D12 = -2 * log(H)
    # brute-force affinity of P2, Q2 for small size
    return e, log(1 + r), D12, I
viol = 0; ratios = []
for trial in range(400):
    n = int(rng.integers(3, 12))
    x = rng.normal(size=(n, 1)) * rng.uniform(0.3, 3)
    T = np.exp(-(x - x.T) ** 2 / rng.uniform(0.05, 2)) * np.exp(-rng.uniform(0, 1) * (x ** 2 + x.T ** 2))  # PSD, entrywise > 0
    T = T * np.outer(w := rng.uniform(0.5, 1.5, n), w)
    p = int(rng.integers(1, 4))
    A = np.linalg.matrix_power(T, p)
    e, lr, D12, I = section_quantities(A)
    if not (e <= 2 * lr + 1e-12 and lr <= D12 + 1e-12 and D12 <= I + 1e-12): viol += 1
    ratios.append(I / e if (e > 1e-6 and np.isfinite(I)) else np.nan)
ratios = np.array(ratios)
print("  400 kernels: violations of e <= 2log(1+r) <= 2D_1/2 <= 2I :", viol)
print("  ratio I/e: min %.3f  median %.3f  max %.3f" % (np.nanmin(ratios), np.nanmedian(ratios), np.nanmax(ratios)))
# search for the largest e/I on small dense kernels A = T^p, T = G G^T with G >= 0 (PSD, entrywise >= 0)
best = (0, None)
for trial in range(20000):
    n = int(rng.integers(2, 5)); G = rng.exponential(size=(n, n)) ** rng.uniform(0.5, 4)
    A = np.linalg.matrix_power(G @ G.T, int(rng.integers(1, 3)))
    e, lr, D12, I = section_quantities(A)
    if e > 1e-6 and np.isfinite(I) and e / I > best[0]: best = (e / I, (n, e, I))
print("  largest e/I found on 20000 small kernels: %.4f at (n, e, I) = %s  (theorem: e/I <= 2)" % (best[0], best[1]))
# explicit brute-force check of e = -log H(P2,Q2) on one small kernel
A = np.linalg.matrix_power(np.exp(-(np.arange(5)[:, None] - np.arange(5)[None]) ** 2 / 3.0), 2)
J = A * A / np.trace(A @ A)
H = sum(sqrt(J[x, y] * J[x2, y2] * J[x, y2] * J[x2, y]) for x in range(5) for y in range(5) for x2 in range(5) for y2 in range(5))
print("  brute-force H(P2,Q2) = %.15f ; Tr A^4/(Tr A^2)^2 = %.15f" % (H, np.trace(A @ A @ A @ A) / np.trace(A @ A) ** 2))

print("=" * 78)
print("E. Gaussian (oscillator) kernel: I_J = e exactly [D], grid check [N]")
print("  analytic: q = exp(-omega*l); e = log((1+q)/(1-q)); rho = 1/cosh(omega*l/2); I = -1/2 log(1-rho^2) = log((1+q)/(1-q))")
for w_l in (0.5, 1.0, 2.0, 3.0, 4.0):
    q = exp(-w_l); e = log((1 + q) / (1 - q)); rho = 1 / np.cosh(w_l / 2); I = -0.5 * log(1 - rho ** 2)
    r = q / (1 - q)
    print("  omega*l=%.1f  e=%.10f  I=%.10f  2log(1+r)=%.6f" % (w_l, e, I, 2 * log(1 + r)))
# grid: lattice-Gaussian transfer kernel T(x,y) = exp(-(x-y)^2/2 - w0^2 (x^2+y^2)/4) dx
for w0, steps in ((0.8, 2), (0.8, 4), (1.5, 2)):
    xs = np.linspace(-9, 9, 721); h = xs[1] - xs[0]
    T = np.exp(-(xs[:, None] - xs[None]) ** 2 / 2 - w0 ** 2 * (xs[:, None] ** 2 + xs[None] ** 2) / 4) * h
    A = np.linalg.matrix_power(T, steps)          # A = T^{l/2}, l = 2*steps
    e, lr, D12, I = section_quantities(A)
    print("  grid w0=%.1f l=%d: e=%.8f  I=%.8f  I/e=%.6f  log(1+r)=%.6f  D_1/2=%.6f" % (w0, 2 * steps, e, I, I / e, lr, D12))

print("=" * 78)
print("F. small items")
for n, k in ((4, 31), (6, 43)):
    def cost(k): return 24 * n ** 3 * Q((2 * n) ** (k + 1), factorial(k + 1)) / (1 - Q(2 * n, k + 2))
    eps = Q((2 * n) ** (k + 1), factorial(k + 1)) / (1 - Q(2 * n, k + 2))
    print("  l=beta=%d degree %d: N_p*eps = %.6f, -N_p*log(1-eps) = %.6f (<=0.001), degree %d gives %.6f" % (
        n, k, float(cost(k)), -24 * n ** 3 * log(1 - float(eps)), k - 1, float(cost(k - 1))))
# kappa_4 slope for density exp(-y^2/2 - eps y^4)
from scipy.integrate import quad
def k4(eps):
    m = [quad(lambda y: y ** j * exp(-y * y / 2 - eps * y ** 4), -12, 12, epsabs=1e-14, epsrel=1e-13)[0] for j in (0, 2, 4)]
    m2, m4 = m[1] / m[0], m[2] / m[0]
    return m4 - 3 * m2 ** 2
print("  d kappa_4/d eps at 0+ (finite difference, eps=1e-5): %.4f (claim -24)" % ((k4(1e-5) - k4(0)) / 1e-5))
# Gaussian (K4): 8*3*d_n - 3*d_2n with d = 2N(V-1)
for Nc in (1, 3):
    for n in (4, 6):
        V = n ** 3; d1 = 2 * Nc * (V - 1); d2 = 2 * Nc * (8 * V - 1)
        print("  Nc'=%d n=%d: beta^4 Delta^(4) = 8*3*d_n - 3*d_2n = %d (claim -42N = %d)" % (Nc, n, 24 * d1 - 3 * d2, -42 * Nc))
