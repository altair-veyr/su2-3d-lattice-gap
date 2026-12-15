"""OSA6 plan, version 2 (referee proposal, NOT launched).  Run from the project root:
   .venv/bin/python review-continuum-dic14/plan_v2.py   -> writes review-continuum-dic14/jobs_v2.txt, prints costs
Same cost model as osare-astra-6/plan.py (flux-box/nS_jobs.py: 1 us per site-sweep, 2 tau_int = 1.4, interpolated
plaquette variance, 4 chains, 2000 thermalisation sweeps, cubic-spline weights, optimal allocation N ~ sqrt(a)/vol).
Difference: it measures the short-trace L = log Z(n/2) - 1/4 log Z(2n) on the slice (2n)^2 (tori (2n)^2 x n/2 and (2n)^3),
integrand 6 n^3 (P_{n/2} - P_{2n}), instead of e directly (integrand 24 n^3 (P_n - P_{2n}) on (2n)^2 x n and (2n)^3).
Decision rule (OSA6 Sec.2, [D]): e <= 2s <= U(L) = 2 log(1 + cap(L)^2); e < 0.05 at confidence k if U(L + k sigma_L + |quad|) < 0.05."""
import numpy as np
from math import expm1, log1p
from pathlib import Path
from scipy.interpolate import CubicSpline
def cap(L):
    a = expm1(4 * L / 3)
    for _ in range(8): a = min(a, expm1(L + log1p(a ** 4) / 4))
    return a
def U(L): return 2 * log1p(cap(L) ** 2)
def var_pl(b): return np.interp(b, [0, 1, 2, 3, 6, 9], [.25, .228, .19, .136, .030, .02])
def plan(n, end, geoms, pref, target, h=0.125, tag=None, jobs=None):
    x = np.arange(0, end + 1e-9, h); w = CubicSpline(x, np.eye(len(x))).integrate(0, end)[1:]
    # variance of the integral = sum_j sum_geom (pref w_j)^2 v_j 1.4 / (3 vol_g N_gj)  -> optimal N_gj ~ sqrt(a_gj)/vol_g
    a = {g: (pref * w) ** 2 * var_pl(x[1:]) * 1.4 / 3 for g in geoms}
    vol = {g: g[0] * g[1] * g[2] for g in geoms}
    # minimise cost sum vol N subject to sum a/(vol N) = target^2  ->  N = C sqrt(a)/vol, C = sum sqrt(a)/target^2
    C = sum(np.sqrt(a[g]).sum() for g in geoms) / target ** 2
    cost = var = 0.0
    for g in geoms:
        for j, b in enumerate(x[1:]):
            N = C * np.sqrt(a[g][j]) / vol[g]
            B = max(1000, int(np.ceil(N / 400000)) * 1000); blocks = int(np.ceil(N / (4 * B)))
            var += a[g][j] / (vol[g] * 4 * blocks * B)
            cost += vol[g] * 4 * (blocks * B + 2000) * 1e-6 / 3600
            if jobs is not None:
                for c in range(71, 75):
                    jobs.append(f"{tag}_{n}_{j}_{g[2]}_{c}|../flux-box/run_flux.py OUT {b:.4f} {g[0]} {g[1]} {g[2]} {c} {blocks} {B} 2000 1 0")
    return np.sqrt(var), cost
print("Reference: osare-astra-6/plan.py model (direct e, geometries (2n,n,2n) and (2n)^3, target 0.015):")
for n, end in ((4, 2.75), (6, 3.75)):
    s, c = plan(n, end, [(2 * n, n, 2 * n), (2 * n, 2 * n, 2 * n)], 24 * n ** 3, 0.015)
    print(f"  n={n}: sigma_e = {s:.4f}, cost = {c:.1f} core-h")
print("\nL route (geometries (2n,2n,n/2) and (2n)^3, prefactor 6 n^3):")
for target in (0.026, 0.015, 0.010, 0.0075, 0.005):
    row = []
    for n, end in ((4, 2.75), (6, 3.75)):
        s, c = plan(n, end, [(2 * n, 2 * n, n // 2), (2 * n, 2 * n, 2 * n)], 6 * n ** 3, target)
        row.append(f"n={n}: sigma_L={s:.4f} cost={c:6.1f} core-h")
    print(f"  target {target:.4f}: " + " | ".join(row))
print("\nDecision power at l_m = 9 (central L from osare-astra-6/out.txt: n=4 0.090402, n=6 0.073456; |trap-spline| 0.0027, 0.0070):")
for n, L0, q in ((4, 0.090402, 0.002661), (6, 0.073456, 0.007021)):
    for sL in (0.0262 if n == 4 else 0.0277, 0.015, 0.010, 0.0075):
        print(f"  n={n} sigma_L={sL:.4f}: U(L+2s)={U(L0 + 2 * sL):.4f}  U(L+3s)={U(L0 + 3 * sL):.4f}  U(L+3s+|q|)={U(L0 + 3 * sL + q):.4f}")
print("  largest L with U(L) < 0.05:", max(h for h in np.arange(0, 0.3, 1e-4) if U(h) < 0.05))
print("\nAt l_m = 8 (n=4 L=0.1797, n=6 L=0.1328): U(L) central =", round(U(0.179651), 4), round(U(0.132826), 4))
jobs = []
s4, c4 = plan(4, 2.75, [(8, 8, 2), (8, 8, 8)], 6 * 64, 0.0075, tag="osa6v2", jobs=jobs)
s6, c6 = plan(6, 3.75, [(12, 12, 3), (12, 12, 12)], 6 * 216, 0.0075, tag="osa6v2", jobs=jobs)
assert len(set(l.split("|")[0] for l in jobs)) == len(jobs)
Path(__file__).with_name("jobs_v2.txt").write_text("\n".join(jobs) + "\n")
print(f"\njobs_v2.txt: {len(jobs)} jobs, target sigma_L = 0.0075: n=4 {s4:.4f} ({c4:.1f} core-h), n=6 {s6:.4f} ({c6:.1f} core-h), total {c4 + c6:.1f} core-h")
