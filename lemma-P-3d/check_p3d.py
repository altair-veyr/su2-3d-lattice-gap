"""Lemma P for SU(2) 3D at strong coupling: numerical evaluation of the proved bounds, comparison with the
Monte Carlo data of kappa-coarse/, validity zones.  Run from the project root:
  .venv/bin/python lemma-P-3d/check_p3d.py > lemma-P-3d/out_check_p3d.txt        (about 1 min, 1 thread)
"""
import os, sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import ive
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3d_bounds import SU2, log_Lo, log_Up, log_Up_best, log_LO, u_of, ell_m, beta_of, PGRID

HERE = os.path.dirname(os.path.abspath(__file__))
ok = True


def S_of(beta):
    return 3.972 / beta * (1 + 0.9 / beta)


# ---------------------------------------------------------------- 0. elementary facts used in the proofs
print("## 0. Elementary facts (grid checks of inequalities proved in the README)")
bs = np.concatenate([np.logspace(-3, 0, 400), np.linspace(1, 30, 600)])
u = np.array([u_of(SU2, b) for b in bs])
f1 = np.all(u <= bs / 4 * (1 + 1e-13))
f2 = np.all(u >= bs / (4 + bs ** 2 / 5) * (1 - 1e-13))
lc = np.array([SU2.logc0(b) for b in bs])
f3 = np.all(lc <= bs ** 2 / 8 + 1e-13) and np.all(np.diff(lc) >= 0)   # (grid has one repeated node at beta = 1)
n = np.arange(1, 40)
f4 = all(np.all(np.diff(ive(n + 1, b) / ive(1, b)) < 0) for b in [0.1, 1, 5, 30])           # c_n decreasing in n
f5 = all(np.all(ive(n + 1, b2) / ive(1, b2) >= ive(n + 1, b1) / ive(1, b1)) for b1, b2 in [(0.1, 0.2), (1, 1.1), (5, 6)])
print(f"u <= beta/4: {f1};  u >= beta/(4+beta^2/5): {f2};  log c0 <= beta^2/8 and increasing: {f3};  c_n decreasing in n: {f4};  c_n increasing in beta: {f5}")
ok &= f1 and f2 and f3 and f4 and f5

# ---------------------------------------------------------------- 1. bounds vs Monte Carlo
print("\n## 1. Theorems L and U against the Monte Carlo data of kappa-coarse/delta_table.txt (torus n x 2n x n)")
print("# n   beta    ell_m   delta_MC     ±stat     delta_LO     MC/LO    Lo(thm L)   Lo/LO     Up(thm U)   Up/LO   p'opt  inside[Lo,Up]")
rows = []
with open(os.path.join(HERE, "..", "kappa-coarse", "delta_table.txt")) as fh:
    for line in fh:
        w = line.split()
        if len(w) >= 5 and w[0].isdigit():
            rows.append((int(w[0]), float(w[1]), float(w[2]), float(w[3]), float(w[4])))
for (nn, lm, beta, d, sd) in rows:
    lo0 = np.exp(log_LO(SU2, nn, 2 * nn, nn, beta))
    lo = np.exp(log_Lo(SU2, nn, 2 * nn, nn, beta))
    lup, pp = log_Up_best(SU2, nn, 2 * nn, nn, beta)
    up = min(np.exp(lup), 2.0)
    inside = (lo <= d + 3 * sd) and (d - 3 * sd <= up)
    ok &= inside
    print(f"{nn}  {beta:6.4f}  {lm:5.2f}  {d:11.4e}  {sd:8.1e}  {lo0:11.4e}  {d/lo0:7.3f}  {lo:10.3e}  {lo/lo0:8.2e}  {up:10.3e}  {up/lo0:8.2e}  {pp:5.1f}  {inside}")
print("# (Up is capped at the trivial value 2; 'inside' uses 3 sigma.)")

# ---------------------------------------------------------------- 2. window of the two-sided bound
print("\n## 2. Proved window  Lo/LO <= delta/delta_LO <= Up/LO  (delta_LO = 4n u^(n^2)), torus n x 2n x n")
print("# n   beta    Lo/LO      Up/LO     p'opt   delta_LO     Up")
for nn in [2, 3, 4, 6, 8]:
    for beta in [0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0]:
        l0 = log_LO(SU2, nn, 2 * nn, nn, beta)
        lo = log_Lo(SU2, nn, 2 * nn, nn, beta)
        lup, pp = log_Up_best(SU2, nn, 2 * nn, nn, beta)
        print(f"{nn}  {beta:5.2f}  {np.exp(lo-l0):9.3e}  {np.exp(lup-l0):9.3e}  {pp:5.1f}  {np.exp(l0):10.3e}  {np.exp(lup):10.3e}")

# ---------------------------------------------------------------- 3. Lemma P at strong coupling
print("\n## 3. Theorem P-SC: delta_{n'}(ell) <= C delta_n(kappa ell), C = 1, tori n x 2n x n, ell = ell_m")
print("# Envelope Psi_{p'}(beta') (increasing in beta', see README 3): P holds for ALL beta' <= beta1, i.e. ALL ell >= ell1 = n' S(beta1).")


def log_G(nn, beta):  # Lo = 2 Ly u^(n^2) G_n(beta), G decreasing in beta
    return log_Lo(SU2, nn, 2 * nn, nn, beta) - log_LO(SU2, nn, 2 * nn, nn, beta)


def log_Psi(nn, n2, kappa, bp, pp):
    rho = kappa * n2 / nn
    rp, rm = max(1.0, rho), max(1.0, 1.0 / rho)
    lup = log_Up(SU2, n2, 2 * n2, n2, bp, pp, envelope=True)
    return (lup + nn ** 2 * np.log(rp * (1 + bp ** 2 / 20)) - np.log(2.0 * 2 * nn) - nn ** 2 * np.log(u_of(SU2, bp))
            - log_G(nn, bp * rm))


def beta1(nn, n2, kappa, logC=0.0):
    best = (0.0, None)
    for pp in PGRID:
        f = lambda b: log_Psi(nn, n2, kappa, b, pp) - logC
        grid = np.logspace(-4, 0.5, 600)
        vals = np.array([f(b) for b in grid])
        # monotonicity check of the envelope on the grid (finite values only)
        fin = np.isfinite(vals)
        global ok
        ok &= bool(np.all(np.diff(vals[fin]) > -1e-9))
        neg = np.where(vals <= 0)[0]
        if len(neg) == 0:
            continue
        i = neg[-1]
        b1 = grid[i] if (i + 1 >= len(grid) or not np.isfinite(vals[i + 1])) else brentq(f, grid[i], grid[i + 1])
        if b1 > best[0]:
            best = (b1, pp)
    return best


def grid_zone(nn, n2, kappa, logC=0.0):
    """Smallest ell1 such that Up_best(n', beta_{n'}(ell)) <= C Lo(n, beta_n(kappa ell)) on the whole grid ell >= ell1 [N]."""
    ells = np.logspace(0.3, 5, 3000)
    good = np.array([log_Up_best(SU2, n2, 2 * n2, n2, beta_of(n2, l))[0] - logC
                     <= log_Lo(SU2, nn, 2 * nn, nn, beta_of(nn, kappa * l)) for l in ells])
    bad = np.where(~good)[0]
    return ells[0] if len(bad) == 0 else (np.inf if bad[-1] + 1 >= len(ells) else ells[bad[-1] + 1])


print("# n  n'  kappa   beta1(fine)  p'    ell1[D,envelope]  beta_coarse(kappa ell1)  delta_LO(n',beta1)   ell1[N, direct grid]")
for (nn, n2) in [(2, 3), (2, 4), (2, 6), (3, 6), (4, 8), (2, 12)]:
    for kappa in [0.75, 1.0, 2.0, 4.0]:
        b1, pp = beta1(nn, n2, kappa)
        l1 = n2 * S_of(b1)
        bc = beta_of(nn, kappa * l1)
        # direct re-check of the statement at ell1 and on a grid beyond it
        for l in l1 * np.logspace(0, 3, 60):
            lhs = log_Up_best(SU2, n2, 2 * n2, n2, beta_of(n2, l))[0]
            rhs = log_Lo(SU2, nn, 2 * nn, nn, beta_of(nn, kappa * l))
            ok &= bool(lhs <= rhs + 1e-9)
        lg = grid_zone(nn, n2, kappa)
        print(f"{nn}  {n2:2d}  {kappa:4.2f}   {b1:8.4f}   {pp:5.1f}  {l1:12.1f}      {bc:8.4f}            {np.exp(log_LO(SU2, n2, 2*n2, n2, b1)):9.2e}        {lg:10.1f}")

print("\n# Proved kappa interval (C = 1) at a given ell: all kappa in [kappa_min, kappa_max] satisfy Up_best(fine) <= Lo(coarse)")
print("# (Lo(coarse) is not monotone in beta, hence an interval; scan + bisection) [N on the proved formulas]")
print("# n  n'   ell     beta_fine   kappa_min   kappa_max    kappa_LO (leading-order equality)")
for (nn, n2) in [(2, 3), (2, 4), (3, 6)]:
    for l in [100, 200, 500, 1000, 3000, 10000, 100000]:
        bf = beta_of(n2, l)
        lhs = log_Up_best(SU2, n2, 2 * n2, n2, bf)[0]
        g = lambda k: log_Lo(SU2, nn, 2 * nn, nn, beta_of(nn, k * l)) - lhs
        ks = np.logspace(-3, 12, 1500)
        gv = np.array([g(k) for k in ks])
        pos = np.where(gv >= 0)[0]
        if len(pos) == 0:
            kmin = kmax = float("nan")
        else:
            i, j = pos[0], pos[-1]
            kmin = ks[0] if i == 0 else brentq(g, ks[i - 1], ks[i])
            kmax = ks[-1] if j == len(ks) - 1 else brentq(g, ks[j], ks[j + 1])
        h = lambda k: log_LO(SU2, nn, 2 * nn, nn, beta_of(nn, k * l)) - log_LO(SU2, n2, 2 * n2, n2, bf)
        klo = brentq(h, 1e-3, 1e15)
        print(f"{nn}  {n2}  {l:8.0f}   {bf:7.4f}   {kmin:9.4f}  {kmax:12.4g}   {klo:12.4g}")

# ---------------------------------------------------------------- 4. leading-order prediction for kappa_eff vs MC
print("\n## 4. Leading-order kappa_eff(2->3) [S] against the Monte Carlo values of kappa-coarse [N]")
print("# ell   beta_3    kappa_LO(2->3)   kappa_MC(2->3)   (LO is outside its domain here: MC/LO = 1.3-2 for n = 3)")
mc = {4: 1.06, 5: 1.19, 6: 1.40, 7: 1.75, 8: 2.11, 9: 2.46, 10: 2.99}
for l in [4, 5, 6, 7, 8, 9, 10, 12, 16, 30, 100]:
    b3 = beta_of(3, l)
    h = lambda k: log_LO(SU2, 2, 4, 2, beta_of(2, k * l)) - log_LO(SU2, 3, 6, 3, b3)
    try:
        klo = brentq(h, 1e-2, 1e9)
    except ValueError:
        klo = float("nan")
    print(f"{l:5.0f}  {b3:7.4f}   {klo:8.3f}        {mc.get(l, float('nan')):6.2f}")

# ---------------------------------------------------------------- 5. what Theorem U gives directly for Lemma U on coarse lattices
print("\n## 5. Largest beta with Up <= threshold (direct, analytic 'coarse certificate' from Theorem U)")
print("# torus        threshold   beta_max    ell_m(n,beta_max)   4n/beta_max")
for (Lx, Ly, Lt, nn) in [(2, 2, 2, 2), (2, 4, 2, 2), (4, 4, 2, 2), (3, 3, 3, 3), (3, 6, 3, 3), (6, 6, 3, 3), (4, 8, 4, 4)]:
    for thr in [0.0037, 0.00047]:
        f = lambda b: log_Up_best(SU2, Lx, Ly, Lt, b)[0] - np.log(thr)
        grid = np.logspace(-3, 0.3, 400)
        vals = np.array([f(b) for b in grid])
        neg = np.where(vals <= 0)[0]
        bm = grid[neg[-1]] if len(neg) else float("nan")
        print(f"{Lx}x{Ly}x{Lt}   {thr:8.5f}   {bm:7.4f}    {ell_m(nn, bm):9.1f}         {4*nn/bm:7.1f}")

# ---------------------------------------------------------------- 6. scale setting: string units
print("\n## 6. Scale setting [S]: leading-order string tension sigma_LO = -log u(beta); L sqrt(sigma) = n sqrt(-log u);")
print("#    equivalent continuum size ell_sigma = L sqrt(sigma)/0.3349 (continuum sqrt(sigma)/g^2 = 0.3349, via lit-thooft-flux)")
print("# n   beta    ell_m   L*sqrt(sigma_LO)  ell_sigma   delta_MC    delta_LO = 4n exp(-(L sqrt sigma)^2)")
for (nn, lm, beta, d, sd) in rows:
    if nn == 2:
        ls = nn * np.sqrt(-np.log(u_of(SU2, beta)))
        print(f"{nn}  {beta:6.4f}  {lm:5.2f}   {ls:6.3f}          {ls/0.3349:6.2f}    {d:10.3e}   {4*nn*np.exp(-ls**2):10.3e}")
print("# n = 6 (kappa-coarse, out_partial_10dic): ell_m = 7, 8, 9 -> delta = 0.0275, 0.00573, 0.00047")

r2 = [(nn * np.sqrt(-np.log(u_of(SU2, beta))) / 0.3349, d) for (nn, lm, beta, d, sd) in rows if nn == 2]
xs = np.array([a for a, b in r2]); ys = np.log(np.array([b for a, b in r2]))
print("# kappa_eff(2->6) in string units: ell_sigma of the n = 2 lattice with the same delta, divided by ell_m of n = 6 (log-linear interpolation of the n = 2 MC data; last line: LO extrapolation)")
for l6, d6, e6 in [(7, 0.0275, 0.0003), (8, 0.00573, 0.00027)]:
    k = [np.interp(np.log(v), ys[::-1], xs[::-1]) / l6 for v in (d6, d6 + e6, d6 - e6)]
    print(f"#   ell = {l6}: delta_6 = {d6} -> kappa_sigma = {k[0]:.3f}  (range {k[1]:.3f}..{k[2]:.3f} from the n = 6 error)")
ub = brentq(lambda b: 8 * u_of(SU2, b) ** 4 - 0.00047, 0.05, 1.0)
print(f"#   ell = 9: delta_6 = 0.00047 +- 0.00027 -> beta_2 = {ub:.3f} (LO), kappa_sigma = {2*np.sqrt(-np.log(u_of(SU2, ub)))/0.3349/9:.3f}  (unresolved: delta_6 < 2 sigma)")

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
