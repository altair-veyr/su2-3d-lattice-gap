"""review-osare-astra/check_M.py -- referee checks for osare-astra §1 (conjecture (M) at the two ends).
Numerical diagnostics in double precision, no certificate. 1 thread, a few minutes.

 A. 2D SU(2) Wilson torus N x N, exact (Z = sum_nu lambda_nu^A, A = N^2), same Bessel recurrence as
    sa-bridge-routes/routes3.py.  D_q = q^2 delta(N^2) - delta((qN)^2).
    A1  beta*D_q'(beta) at large beta  vs  (q^2-1)/2   (2D analogue of q^3-1: codim of the flat connections
        3V-1, half of it per volume, V = N^2; the naive count without zero modes would give 0 for D_q').
    A2  D_q / (q^2 (beta/4)^{N^2}) at small beta  -> 1   (2D analogue of the 3q^3 n^2 (beta/4)^{4n} bookkeeping).
    A3  sign of D_q'(beta) on a grid beta in [0.02, 400], N = 3..8, q = 2, 3   (the 2D (M) claim).
 B. 3D SU(2) Wilson, tiny periodic tori n = 1 (V = 1) and n = 2 (V = 8), Metropolis, many chains:
    beta<A> vs 3V-1 (= 2 and 23; naive Gaussian count 3V = 3 and 24) and beta(<A>_2 - 8<A>_1) vs q^3-1 = 7.
"""
import math, time
import numpy as np

# ---------------- A. 2D exact ----------------
def ratios(x, numax):
    """r_k = I_k(x)/I_{k-1}(x) for k = 2..numax+1 (Miller backward recurrence)."""
    top = numax + 80 + int(8 * math.sqrt(x))
    r = 0.0; rs = {}
    for k in range(top, 1, -1):
        r = 1.0 / (2.0 * k / x + r)
        rs[k] = r
    return rs

def delta_and_deriv(A, beta):
    """delta(A;beta) = log sum_nu (I_nu/I_1)^A and its beta-derivative (exact formula, double)."""
    numax = int(math.sqrt(2000.0 * max(beta, 1.0) / A)) + 15
    rs = ratios(beta, numax + 1)
    lr = [0.0]; dl = [0.0]; s = 0.0
    for nu in range(2, numax + 1):
        s += math.log(rs[nu]); lr.append(s)
        # d/dbeta log(I_nu/I_1) = r_{nu+1} + nu/beta - r_2 - 1/beta
        dl.append(rs[nu + 1] + nu / beta - rs[2] - 1.0 / beta)
    w = [math.exp(A * v) for v in lr]            # w[0] = 1
    tail = math.fsum(w[1:]); Zr = 1.0 + tail
    d = math.log1p(tail)
    dp = math.fsum(A * dl[i] * w[i] for i in range(len(w))) / Zr
    return d, dp

def Dq(N, q, beta):
    d1, p1 = delta_and_deriv(N * N, beta); d2, p2 = delta_and_deriv(q * q * N * N, beta)
    return q * q * d1 - d2, q * q * p1 - p2

print("== A1. 2D: beta*D_q' at large beta vs (q^2-1)/2 ==")
for N in (3, 4, 6):
    for q in (2, 3):
        row = []
        for beta in (1e2, 1e3, 1e4, 1e5):
            row.append(beta * Dq(N, q, beta)[1])
        print(f"  N={N} q={q}: " + "  ".join(f"{v:.5f}" for v in row) + f"   target {(q*q-1)/2:.1f}")
print("== A2. 2D: D_q / (q^2 (beta/4)^(N^2)) at small beta -> 1 ==")
for N in (3, 4):
    for q in (2, 3):
        row = []
        for beta in (0.4, 0.2, 0.1, 0.05):
            row.append(Dq(N, q, beta)[0] / (q * q * (beta / 4) ** (N * N)))
        print(f"  N={N} q={q}: " + "  ".join(f"{v:.6f}" for v in row))
print("== A3. 2D: min over grid of D_q'(beta) (sign) ==")
grid = [0.02 * 1.15 ** k for k in range(0, 72)]
for N in range(3, 9):
    for q in (2, 3):
        vals = [Dq(N, q, b)[1] for b in grid]
        print(f"  N={N} q={q}: beta in [{grid[0]:.2f},{grid[-1]:.0f}] ({len(grid)} pts)  all D_q'>0: {all(v > 0 for v in vals)}"
              f"   min beta*D_q' = {min(b*v for b, v in zip(grid, vals)):.3e}")

# ---------------- B. 3D Monte Carlo on tiny tori ----------------
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([a0*b0 - a1*b1 - a2*b2 - a3*b3,
                     a0*b1 + a1*b0 + a2*b3 - a3*b2,
                     a0*b2 - a1*b3 + a2*b0 + a3*b1,
                     a0*b3 + a1*b2 - a2*b1 + a3*b0], axis=-1)
CONJ = np.array([1.0, -1.0, -1.0, -1.0])

def lattice(n):
    sites = [(x, y, z) for x in range(n) for y in range(n) for z in range(n)]
    sid = {s: i for i, s in enumerate(sites)}
    link = lambda s, mu: 3 * sid[s] + mu
    shift = lambda s, mu: tuple((s[i] + (1 if i == mu else 0)) % n for i in range(3))
    plaqs = []
    for s in sites:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                plaqs.append([(link(s, mu), 0), (link(shift(s, mu), nu), 0), (link(shift(s, nu), mu), 1), (link(s, nu), 1)])
    nl = 3 * len(sites)
    touch = [[p for p, P in enumerate(plaqs) if any(l == k for l, _ in P)] for k in range(nl)]
    return nl, plaqs, touch

def plaq_a(U, P, k=None, Uk=None):
    out = None
    for l, c in P:
        f = Uk if l == k else U[:, l]
        if c: f = f * CONJ
        out = f if out is None else qmul(out, f)
    return 1.0 - out[:, 0]          # a_p = 1 - tr U_p / 2

def run_mc(n, beta, chains, therm, meas, every, rng):
    nl, plaqs, touch = lattice(n)
    U = rng.normal(size=(chains, nl, 4)); U /= np.linalg.norm(U, axis=-1, keepdims=True)   # hot start (Haar)
    eps = 1.2 / math.sqrt(beta)
    acc = 0; tot = 0; samples = []
    for sweep in range(therm + meas):
        for k in range(nl):
            R = np.concatenate([np.ones((chains, 1)), eps * rng.normal(size=(chains, 3))], axis=1)
            R /= np.linalg.norm(R, axis=-1, keepdims=True)
            Uk = qmul(R, U[:, k])
            dA = sum(plaq_a(U, plaqs[p], k, Uk) - plaq_a(U, plaqs[p]) for p in touch[k])
            ok = rng.random(chains) < np.exp(-beta * dA)
            U[ok, k] = Uk[ok]
            acc += ok.sum(); tot += chains
        if sweep >= therm and (sweep - therm) % every == 0:
            A = sum(plaq_a(U, P) for P in plaqs)
            samples.append(beta * A)
    S = np.array(samples)                   # shape (nsamples, chains)
    per_chain = S.mean(axis=0)
    return per_chain.mean(), per_chain.std(ddof=1) / math.sqrt(chains), acc / tot

print("== B. 3D tiny tori, Metropolis (double, statistical errors from chain means) ==")
rng = np.random.default_rng(20261212)
t0 = time.time()
res = {}
for beta in (16.0, 64.0, 256.0):
    for n, chains, therm, meas in ((1, 4000, 1500, 3000), (2, 600, 1000, 2500)):
        m, e, a = run_mc(n, beta, chains, therm, meas, 10, rng)
        res[(n, beta)] = (m, e)
        V = n ** 3
        print(f"  n={n} V={V} beta={beta:6.0f}: beta<A> = {m:.4f} +- {e:.4f}   (3V-1 = {3*V-1}, naive 3V = {3*V})  acc={a:.2f}"
              f"   [{time.time()-t0:.0f}s]", flush=True)
    m1, e1 = res[(1, beta)]; m2, e2 = res[(2, beta)]
    print(f"     beta*(<A>_(2^3) - 8<A>_(1^3)) = {m2 - 8*m1:.3f} +- {math.hypot(e2, 8*e1):.3f}   (claim q^3-1 = 7)", flush=True)
