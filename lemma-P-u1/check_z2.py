#!/usr/bin/env python3
"""LP3 - Z2 gauge theory in 3D: Lemma P fails along the weak-coupling scaling line K = 4n/l (deconfined phase).
Exact twist ratios on 2^3 and 3^3 from the dual Ising model (transfer matrix), plus the Peierls lower bound [D] for every n.
Usage (project root): .venv/bin/python lemma-P-u1/check_z2.py > lemma-P-u1/out_check_z2.txt     (about 10 s, 2 threads)"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import itertools
import numpy as np

def classes(n, K):
    """G_c = sum over closed dual Z2-loops (frustrated plaquettes) in homology class c of exp(-2K|loop|), c in Z2^3 (up to a common factor).
    G_c = (1/8) sum_eps (-1)^(eps.c) Z_Ising(eps), tanh K* = exp(-2K), eps = antiperiodic directions."""
    Ks = np.arctanh(np.exp(-2 * K)); N = n * n; S = 1 - 2 * np.array(list(itertools.product((0, 1), repeat=N)))   # spins +-1
    ham = (S[:, None, :] != S[None, :, :]).sum(2) if N <= 9 else None
    X = np.exp(Ks * (N - 2 * ham)); flip = np.arange(2 ** N)[::-1]                # global flip = reversed index
    Z = {}
    for ex, ey in itertools.product((0, 1), repeat=2):
        E = np.zeros(2 ** N)
        for x in range(n):
            for y in range(n):
                i = x * n + y
                E += Ks * S[:, i] * S[:, ((x + 1) % n) * n + y] * (-1 if (ex and x == n - 1) else 1)
                E += Ks * S[:, i] * S[:, x * n + (y + 1) % n] * (-1 if (ey and y == n - 1) else 1)
        T = np.exp(E / 2)[:, None] * X * np.exp(E / 2)[None, :]; Tn = np.linalg.matrix_power(T, n)
        Z[(ex, ey, 0)] = np.trace(Tn); Z[(ex, ey, 1)] = np.trace(Tn[flip, :])
    return {c: sum((-1) ** (sum(e * ci for e, ci in zip(eps, c))) * z for eps, z in Z.items()) / 8 for c in itertools.product((0, 1), repeat=3)}
def deltas(n, K):
    G = classes(n, K); d1 = 1 - G[(1, 0, 0)] / G[(0, 0, 0)]; d11 = 1 - G[(1, 1, 0)] / G[(0, 0, 0)]
    return d1, d11, (2 * d1 + d11) / 4                                            # single twist, double twist, 1 - p0
def peierls(n, K):
    """[D] lower bound: delta_k >= 1 - (6 n^3/25) x^n/(1-x), x = 5 exp(-2K) < 1 (n >= 3)."""
    x = 5 * np.exp(-2 * K); return 1 - (6 * n ** 3 / 25) * x ** n / (1 - x) if x < 1 else -np.inf

print("(0) validation against center-twist/out_z2_twist_check.txt (brute force / transfer matrix of the gauge theory)")
for n, K, ref in ((2, 0.3, np.exp(17.720336428989594 - 17.752860697279274)), (2, 0.76, np.exp(23.849292576789168 - 25.293386403363620)),
                  (3, 0.4, np.exp(62.5460154314289 - 62.5476513896993))):
    print(f"    n={n} K={K}: Z_10/Z_00 here = {1 - deltas(n, K)[0]:.12f}, reference = {ref:.12f}")
print("\n(1) Z2 gauge 3D on n^3 along K = 4n/l (the SU(2) convention beta = 4n/l restricted to the centre). Exact for n = 2, 3  [N on exact formula];")
print("    Peierls lower bound on the single-twist delta for larger n  [D]. In the deconfined phase delta -> 1 and 1-p0 -> 3/4.")
print("      l     n=2: d1, 1-p0        n=3: d1, 1-p0        d1 lower bound for n = 4, 6, 8, 16")
for l in (4, 6, 8, 10, 14, 20, 30, 40, 60):
    a = deltas(2, 8 / l); b = deltas(3, 12 / l)
    print(f"    {l:4d}   {a[0]:.3e} {a[2]:.3e}   {b[0]:.3e} {b[2]:.3e}   " + "  ".join(f"{max(peierls(n, 4 * n / l), 0):.6f}" for n in (4, 6, 8, 16)))
print("\n(2) Lemma P ratio  (1-p0)_fine(l) / (1-p0)_coarse(kappa l):  fine n = 3 (exact) and the fine limit n -> inf (1-p0 = 3/4, [D] by Peierls); coarse n0 = 2 and 3")
for n0 in (2, 3):
    for kappa in (0.5, 0.75, 1.0):
        row = []
        for l in (8, 14, 20, 30, 40, 60):
            c = deltas(n0, 4 * n0 / (kappa * l))[2]; f3 = deltas(3, 12 / l)[2]
            row.append(f"l={l}: {f3 / c:.2e} | {0.75 / c:.2e}")
        print(f"    n0={n0} kappa={kappa:4.2f}:  (n=3 | n=inf)  " + ";  ".join(row))
print("    the ratio is unbounded in l for every kappa: no (kappa, C) works on a window where C*delta_coarse < 3/4.")
print("\n(3) Same model at fixed K (no rescaling), n = 2 -> 3: below K_c ~ 0.7614 the twist becomes invisible with n, above it becomes fully visible")
for K in (0.3, 0.5, 0.7, 0.8, 1.0, 1.5):
    print(f"    K={K}: 1-p0 (n=2) = {deltas(2, K)[2]:.4e}, (n=3) = {deltas(3, K)[2]:.4e}")
