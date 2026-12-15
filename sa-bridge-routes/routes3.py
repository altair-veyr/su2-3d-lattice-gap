#!/usr/bin/env python3
"""sa-bridge-routes/routes3.py -- SECTION 3 bookkeeping. Standard library only, 1 thread, a few seconds. No certificate.
 K. test bench: 2D SU(2) Wilson on the periodic N x N torus (exactly solvable).  Z = sum_nu lambda_nu^A, A = N^2,
    lambda_nu = e^-beta 2 I_nu(beta)/beta, nu = 1, 2, ...;  P = log lambda_1;  delta(A; beta) = log sum_nu (I_nu/I_1)^A.
    Continuum scaling in 2D: A/beta = tau fixed; refinement (N, beta) -> (L N, L^2 beta).
    Checks: convergence of delta and of D_L = L^2 delta(A) - delta(L^2 A), rate, direction, one-sided increments,
    monotonicity in beta at fixed N.
 L. the margin with the refereed factor (RR1): Delta <= 0.04528 => delta_SA < 1/160; data of coverage-map.
"""
import math, json, os
def log_ratios(x, numax):
    """log(I_nu(x)/I_1(x)) for nu = 1..numax, by backward recurrence of r_k = I_k/I_{k-1} (Miller)."""
    top = numax + 60 + int(7 * math.sqrt(x))   # start where (1 - k/x)^2 products are < 1e-20
    r = 0.0; rs = {}
    for k in range(top, 1, -1):
        r = 1.0 / (2.0 * k / x + r)          # r_k = I_k/I_{k-1}
        rs[k] = r
    out = [0.0]; s = 0.0
    for k in range(2, numax + 1):
        s += math.log(rs[k]); out.append(s)
    return out
def delta2d(A, beta):
    numax = int(math.sqrt(1600.0 * beta / A)) + 12       # terms beyond are < e^-700
    lr = log_ratios(beta, numax)
    return math.log(sum(math.exp(A * v) for v in lr if A * v > -700))
def delta_inf(tau):
    return math.log(sum(math.exp(-tau * (nu * nu - 1) / 2.0) for nu in range(1, 400) if tau * (nu * nu - 1) / 2.0 < 700))

print("== K. 2D SU(2) Wilson torus ==")
L = 3
for tau in (1.0, 2.0, 3.0, 4.0):
    di, diL = delta_inf(tau), delta_inf(L * L * tau)
    xi = L * L * di - diL
    print(f" tau = {tau}:  delta_inf = {di:.6f}   xi = L^2 delta_inf(tau) - delta_inf(L^2 tau) = {xi:.6f}   (L = {L})")
    prev = None
    for j in range(0, 6):
        N = 2 * L ** j; A = N * N; beta = A / tau
        d = delta2d(A, beta); x = L * L * d - delta2d(L * L * A, beta)
        inc = "" if prev is None else f"  x_j - x_(j-1) = {x - prev:+.3e}"
        print(f"   j = {j}  N = {N:5d}  beta = {beta:11.2f}  delta = {d:.6f}  x_j = D_L = {x:.6f}   (x_j - xi) * beta = {(x - xi) * beta:+.4f}{inc}")
        prev = x
print(" monotonicity in beta at fixed N (N = 6, L = 3): D_L(N; beta)")
vals = []
for beta in (2, 4, 8, 12, 18, 27, 36, 54, 80):
    A = 36; vals.append(L * L * delta2d(A, beta) - delta2d(L * L * A, beta))
print("   " + "  ".join(f"{v:.5f}" for v in vals), "  increasing:", all(b > a for a, b in zip(vals, vals[1:])))
print(" shifted label: is there c with x_j(beta_j = A/tau + c) - xi = O(1/beta^2)?  (tau = 2)")
tau = 2.0; xi = L * L * delta_inf(tau) - delta_inf(L * L * tau)
for c in (0.0, 0.5, 0.75, 1.0):
    row = []
    for j in (2, 3, 4, 5):
        N = 2 * L ** j; A = N * N; beta = A / tau + c
        row.append((L * L * delta2d(A, beta) - delta2d(L * L * A, beta) - xi) * beta)
    print(f"   c = {c:4.2f}:  (x_j - xi) * beta = " + "  ".join(f"{v:+.5f}" for v in row))

print("\n== L. margin with the refereed threshold (RR1): W + Delta0 <= 0.04528 ==")
here = os.path.dirname(os.path.abspath(__file__))
D = {eval(k): v for k, v in json.load(open(os.path.join(here, '..', 'coverage-map', 'map5_deltas.json'))).items()}
nl = lambda x: -math.log(1.0 - x)
TH = 0.04528
print(" Delta_hi = W_hi + Delta0 (Delta0 = 8e-4 [S]);  sig = statistical error of W (linear propagation);  z = (TH - Delta_hi)/sig")
print("  n  l_m    t      Delta_hi   sig     Delta_hi+2sig  ratio(2sig)/TH   z")
for n in (4, 6, 8):
    for b in sorted({k[1] for k in D if k[0] == n}):
        lm = 3.972 * n / b * (1 + 0.9 / b)
        if lm < 7.9: continue
        g = {k[2]: D[k] for k in D if k[0] == n and k[1] == b}
        p = lambda x: max(g[x]['d'], 0.0); e = lambda x: g[x]['e']
        Wh = 8 * nl(p('G1')) + 4 * nl((p('G2') + p('G3')) / 2) + 2 * nl(p('G4'))
        sig = math.sqrt((8 * e('G1')) ** 2 + (2 * e('G2')) ** 2 + (2 * e('G3')) ** 2 + (2 * e('G4')) ** 2)
        Dh = Wh + 8e-4
        print(f"  {n}  {lm:5.2f}  {n/b:5.3f}  {Dh:.4f}    {sig:.4f}   {Dh+2*sig:.4f}        {(Dh+2*sig)/TH:5.2f}        {(TH-Dh)/sig:+5.1f}")
