#!/usr/bin/env python3
"""LP3 - Lemma P for U(1) in 3D (Villain and Wilson): explicit constants and exact small-lattice checks.
Labels in the output: [D] = evaluation of a formula proved in README.md; [N] = numerical (double; truncated height sums).
Usage (project root): .venv/bin/python lemma-P-u1/check_u1.py > lemma-P-u1/out_check_u1.txt     (about 2 min, <= 4 threads)"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import itertools, time
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq, minimize_scalar
T0 = time.time()
fV = lambda beta: (lambda n: np.exp(-np.asarray(n, float) ** 2 / (2 * beta)))          # Villain dual weight
fW = lambda beta: (lambda n: ive(np.abs(np.asarray(n, float)), beta) / ive(0, beta))    # Wilson dual weight I_n/I_0
theta = lambda tau: 1 + 2 * sum(np.exp(-tau * w * w / 2) for w in range(1, 60))        # sum_w exp(-tau w^2/2)

# ---------------- (A) Lemma U thresholds ----------------
print("(A) Lemma U for U(1) 3D, uniform in the lattice spacing. tau = precisions of the two electric fluxes; l = n/beta = g^2 L")
SHAPES = (("n^3", 1.0, 1.0, 8), ("(n,2n,n)", 2.0, 0.5, 4), ("(2n,2n,n)", 1.0, 1.0, 2))   # tau_x/l, tau_y/l, weight
def budget_villain(l): return sum(wt * np.log(theta(a * l) * theta(b * l)) for _, a, b, wt in SHAPES)
def g_wilson(tau, b0):
    A = tau * b0                                                                       # worst case A = tau*b0 (A/tau >= b0)
    def f(psi):                                                                        # log[(M-1)/(cosh psi - 1)], overflow-safe
        x = A * A / tau * (np.cosh(psi / A) - 1)
        return (x + np.log1p(-np.exp(-x)) if x > 30 else np.log(np.expm1(x))) - (psi - np.log(2) + 2 * np.log1p(-np.exp(-psi)))
    r = minimize_scalar(f, bounds=(1e-3, 1.5 * tau + 5), method="bounded"); return float(np.exp(min(r.fun, f(tau))))
def budget_wilson(l, b0):
    s = 0.0
    for _, a, b, wt in SHAPES:
        d = g_wilson(a * l, b0) + g_wilson(b * l, b0)
        if d >= 1: return np.inf
        s += -wt * np.log1p(-d)
    return s
lV = brentq(lambda l: budget_villain(l) - 0.0459, 5, 80)
print(f"  [D] Villain: 1/p0 <= theta(tau_x) theta(tau_y) for every n, beta.  Budget 8log+4log+2log <= 0.0459 for l >= {np.ceil(lV * 100) / 100:.2f}")
for l in (8, 12, 16, 20.7, 26, 40):
    print(f"      l={l:5.1f}: bound on 1-p0: cube {1 - 1 / theta(l) ** 2:.3e}, (n,2n,n) {1 - 1 / (theta(2 * l) * theta(l / 2)):.3e};  budget {budget_villain(l):.3e}")
for b0 in (1.0, 2.0, 4.0, 16.0):
    lW = brentq(lambda l: budget_wilson(l, b0) - 0.0459, 8, 200)
    print(f"  [D] Wilson, beta*n >= {b0:4.1f}: Chernoff bound (complex twist); budget <= 0.0459 for l >= {np.ceil(lW * 100) / 100:.2f}")
print("  [D] Wilson/Villain, Jensen (real spread twist): 1 - Z_phi/Z_0 <= phi^2/(2 tau): only a power law (not used)")

# ---------------- (B) Lemma P constants ----------------
print("\n(B) Lemma P, cube, from ANY coarse lattice n0 (no smallness assumption)")
print("  [D] Villain, kappa = 1/n0:  C(l1) = sup_{l>=l1} g(1+4q)/((1+g)4q), g = theta(l)^2-1, q = exp(-l/2)")
for l1 in (2, 4, 8, 14):
    def ratio(l):                                                                      # stable: g = 2t + t^2, t = theta - 1
        t = 2 * sum(np.exp(-l * w * w / 2) for w in range(1, 60)); q = np.exp(-l / 2); return (2 * t + t * t) * (1 + 4 * q) / ((1 + t) ** 2 * 4 * q)
    C = max(ratio(l) for l in np.linspace(l1, l1 + 60, 6001))
    print(f"      l1 = {l1:2d}: C <= {np.ceil(C * 1e4) / 1e4:.4f}")
print("  [D | Amos] Wilson, beta*n >= b0 on the fine lattice, kappa = rho(b0)/n0, rho = b0*asinh(1/b0) - b0^2(sqrt(1+1/b0^2)-1):")
for b0 in (1.0, 2.0, 4.0, 16.0):
    s = b0 * np.arcsinh(1 / b0); rho = s - b0 * b0 * (np.sqrt(1 + 1 / b0 ** 2) - 1)
    Cs = [(1 + 4 * np.exp(-rho * l1)) / (1 - 2 * np.exp(-s * l1)) for l1 in (4, 8, 14)]
    print(f"      b0 = {b0:4.1f}: rho >= {np.floor(rho * 1e4) / 1e4:.4f};  C(l1=4,8,14) <= " + ", ".join(f"{np.ceil(c * 1e4) / 1e4:.4f}" for c in Cs))
b = np.geomspace(1e-3, 1e4, 200001); mW = -b * np.log(ive(1, b) / ive(0, b))
amos = np.all(ive(1, b) / ive(0, b) >= b / (1 + np.sqrt(1 + b * b)) * (1 - 1e-13))
print(f"  [N] m_W(b) = -b log(I1/I0): sup on grid = {mW.max():.5f} at b = {b[mW.argmax()]:.3f} (limit 1/2 as b -> inf); Amos bound I1/I0 >= b/(1+sqrt(1+b^2)) holds on grid: {amos}")
print(f"      hence Wilson sheet cost n0^2*(-log(I1/I0)) <= {mW.max():.4f}*n0^2/beta0 on the grid: kappa could be raised from 0.5/n0 to {0.5 / mW.max():.3f}/n0 [N]")

print("\n(C) P_UV, Villain, kappa = 1: C = 1/(1-2eps), eps = (1+s)^V - 1 - V s, s = sum_{q!=0} exp(-pi^2 beta0 q^2/6), V = number of cubes")
def eps(V, beta0):
    s = 2 * sum(np.exp(-np.pi ** 2 * beta0 * q * q / 6) for q in range(1, 30)); x = V * np.log1p(s)
    if x > 50: return np.inf
    return np.expm1(x) - V * s if x > 1e-4 else (V * s) ** 2 / 2 * np.exp(V * s)        # second form is an upper bound
for l in (14.0, 26.0):
    for mult, name in ((1, "n0^3"), (4, "(2n0,2n0,n0)")):
        b0 = brentq(lambda bb: np.log(eps(mult * (l * bb) ** 3, bb)) - np.log(0.005 / 1.01), 2, 60)
        print(f"  [D] l = {l:4.1f}, torus {name:13s}: C <= 1.01 as soon as beta0 >= {np.ceil(b0 * 10) / 10:.1f}  (n0 >= {int(np.ceil(l * b0))})")

# ---------------- (D) exact transfer matrix for the dual height model ----------------
def tm_setup(Lx, Ly, H, f):
    m = Lx * Ly - 1; N1 = 2 * H + 1; vals = np.arange(-H, H + 1)
    grids = np.meshgrid(*([vals] * m), indexing="ij"); h = [np.zeros(N1 ** m)] + [g.ravel().astype(float) for g in grids]
    Dm = 2 * H + 3; K = np.zeros((N1 ** m, N1 ** m))
    for d in range(-Dm, Dm + 1):
        F = f(vals[None, :] - vals[:, None] + d); M = np.ones((1, 1))
        for _ in range(m): M = np.kron(M, F)
        K += float(f(d)) * M
    return h, K
def tm_S(Lx, Ly, h, f, wx, wy):
    S = np.ones_like(h[1])
    for x in range(Lx):
        for y in range(Ly):
            i = x * Ly + y
            S = S * f(h[((x + 1) % Lx) * Ly + y] - h[i] + (wx if x == Lx - 1 else 0))
            S = S * f(h[x * Ly + (y + 1) % Ly] - h[i] + (wy if y == Ly - 1 else 0))
    return S
def tm_Z(K, S, Lt):
    if Lt == 2: return float(S @ ((K * K.T) @ S))                                      # Tr (S K)^2 without a matrix product
    A = S[:, None] * K
    if Lt == 3: return float(np.sum((A @ A) * A.T))
    return float(np.trace(np.linalg.matrix_power(A, Lt)))

def sector_table(K, h, f, Lt, W):
    """Z(wx, wy) for |wx|, |wy| <= W on a 2x2 slice, using the symmetries w -> -w and x <-> y."""
    c = {}; Z = np.zeros((2 * W + 1, 2 * W + 1))
    for wx in range(-W, W + 1):
        for wy in range(-W, W + 1):
            k = tuple(sorted((abs(wx), abs(wy))))
            if k not in c: c[k] = tm_Z(K, tm_S(2, 2, h, f, k[0], k[1]), Lt)
            Z[wx + W, wy + W] = c[k]
    return Z

print("\n(D) Exact check on small tori (dual integer heights, transfer matrix, heights truncated at |h| <= H; sum over w_t included)  [N]")
print("  (D1) Villain 2x2xLt: lower bound exp(-A/(2 beta)) <= R(1,0) <= exp(-tau/2) (Gaussian);  M = R/Gauss = monopole factor")
for Lt in (2, 4):
    for beta in (0.2, 0.5, 1.0, 2.0, 3.0):
        f = fV(beta); out = []
        for H in (5, 6):
            h, K = tm_setup(2, 2, H, f); out.append(tm_Z(K, tm_S(2, 2, h, f, 1, 0), Lt) / tm_Z(K, tm_S(2, 2, h, f, 0, 0), Lt))
        tau = 2 * Lt / (2 * beta); lo = np.exp(-2 * Lt / (2 * beta)); up = np.exp(-tau / 2)
        print(f"      Lt={Lt} beta={beta:3.1f}: lower {lo:.4e} <= R = {out[1]:.6e} (H=5: {out[0]:.6e}) <= Gauss {up:.4e}   M = {out[1] / up:.5f}   ok={lo <= out[1] <= up * (1 + 1e-9)}")

print("  (D2) Coulomb-gas check of M = <exp(2 pi i w.D/L)> (dipole moment of the monopole gas), torus 2^3, charges |q| <= 2")
P = [np.zeros((8, 8)) for _ in range(3)]; coords = list(itertools.product((0, 1), repeat=3))
for i, c in enumerate(coords):
    for mu in range(3):
        c2 = list(c); c2[mu] ^= 1; P[mu][i, coords.index(tuple(c2))] = 1
Lap = sum(2 * (np.eye(8) - Pm) for Pm in P); G = np.linalg.pinv(Lap)
Q = np.array(list(itertools.product(range(-2, 3), repeat=8))); Q = Q[Q.sum(1) == 0]; X = np.array(coords)
qGq = np.einsum("ki,ij,kj->k", Q, G, Q); D = Q @ X
for beta in (0.5, 1.0, 2.0):
    Th = sum(np.exp(-wt * wt * 2 / (2 * beta)) * np.cos(np.pi * wt * D[:, 2]) for wt in range(-40, 41))
    Wt = np.exp(-2 * np.pi ** 2 * beta * qGq) * Th
    Mcg = np.sum(Wt * np.cos(np.pi * D[:, 0])) / np.sum(Wt); f = fV(beta); h, K = tm_setup(2, 2, 6, f)
    Mtm = tm_Z(K, tm_S(2, 2, h, f, 1, 0), 2) / tm_Z(K, tm_S(2, 2, h, f, 0, 0), 2) / np.exp(-1 / beta)
    s = 2 * sum(np.exp(-np.pi ** 2 * beta * q * q / 6) for q in range(1, 30))
    print(f"      beta={beta:3.1f}: M (Coulomb gas) = {Mcg:.8f}, M (heights TM) = {Mtm:.8f};  [D] lower bound max(0, 1-2eps) = {max(0.0, 1 - 2 * ((1 + s) ** 8 - 1 - 8 * s)):.6f}")

print("  (D3) Wilson 2x2xLt: flux moment bound  sum_w p_w cosh(w psi) <= exp(beta V (cosh(psi/A)-1)),  and R(1,0) >= (I1/I0)^A")
for Lt in (2, 4):
    for beta in (0.5, 1.0, 2.0):
        f = fW(beta); h, K = tm_setup(2, 2, 4, f); W = 3; Z = sector_table(K, h, f, Lt, W)
        p = Z.sum(1) / Z.sum(); w = np.arange(-W, W + 1); V = 4 * Lt; A = 2 * Lt; ok = True; txt = []
        for psi in (1.0, 2.0, 4.0):
            lhs = np.sum(p * np.cosh(w * psi)); rhs = np.exp(beta * V * (np.cosh(psi / A) - 1)); ok &= lhs <= rhs; txt.append(f"psi={psi:.0f}: {lhs:.4f} <= {rhs:.4f}")
        R = Z[W + 1, W] / Z[W, W]; lo = float(ive(1, beta) / ive(0, beta)) ** A
        print(f"      Lt={Lt} beta={beta:3.1f}: " + "; ".join(txt) + f"; R(1,0) = {R:.4e} >= {lo:.4e}; 1-p0 = {1 - Z[W, W] / Z.sum():.4e}   ok={ok and R >= lo}")

print("  (D4) Size loss from the coarse lattice, Villain: kappa_eff = (Gaussian cost tau/2)/(true cost -log R(1,0)) at coupling beta0 = n0/l0")
f_rows = []
for beta0 in (0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0):
    f = fV(beta0); h, K = tm_setup(2, 2, 6, f); R = tm_Z(K, tm_S(2, 2, h, f, 1, 0), 2) / tm_Z(K, tm_S(2, 2, h, f, 0, 0), 2)
    f_rows.append(f"beta0={beta0:3.1f} (l0={2 / beta0:5.2f}): {(1 / beta0) / -np.log(R):.4f}")
print("      n0 = 2 (cube 2^3; [D] range [1/2, 1]):  " + ";  ".join(f_rows))
t1 = time.time(); f_rows = []
for beta0 in (0.15, 0.2, 0.3):
    f = fV(beta0); h, K = tm_setup(3, 3, 1, f); R = tm_Z(K, tm_S(3, 3, h, f, 1, 0), 3) / tm_Z(K, tm_S(3, 3, h, f, 0, 0), 3)
    f_rows.append(f"beta0={beta0:4.2f} (l0={3 / beta0:5.2f}): R={R:.3e}, kappa_eff={(3 / (2 * beta0)) / -np.log(R):.4f}")
print("      n0 = 3 (cube 3^3, H = 1: valid only for small beta0; [D] range [1/3, 1]):  " + ";  ".join(f_rows) + f"   ({time.time() - t1:.0f} s)")

print("  (D5) Lemma P ratio, Villain: fine = continuum limit at fixed l (Gaussian, p0 = 1/theta(l)^2), coarse = 2^3 at size kappa*l (exact, |w| <= 3)")
def delta2(beta0):
    f = fV(beta0); h, K = tm_setup(2, 2, 6, f); W = 3; Z = sector_table(K, h, f, 2, W); return 1 - Z[W, W] / Z.sum()
ls = (3.0, 6.0, 10.0, 14.0, 20.0, 26.0)
for kappa in (0.5, 0.6, 0.75, 1.0):
    r = [(1 - 1 / theta(l) ** 2) / delta2(2 / (kappa * l)) for l in ls]
    print(f"      kappa = {kappa:4.2f}: delta_fine(l)/delta_coarse(kappa l) at l = {ls}: " + "  ".join(f"{v:.3e}" for v in r))
print(f"\ntotal time {time.time() - T0:.0f} s")
