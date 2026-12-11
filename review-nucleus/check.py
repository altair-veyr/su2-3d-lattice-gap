"""Independent referee checks. Exact rational bounds are explicitly labelled.

Run from the repository root with one thread:

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
timeout 300s nice -n 10 .venv/bin/python nucleus-twist/benchmarks.py > review-nucleus/out_benchmarks.txt 2>&1
timeout 300s nice -n 10 .venv/bin/python review-nucleus/check.py > review-nucleus/out_check.txt 2>&1
"""
from fractions import Fraction as Q
import importlib.util
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.fft import dst
from scipy.optimize import brentq


def neglog_bounds(q, terms=6):
    partial = sum(q**k / k for k in range(1, terms + 1))
    return partial, partial + q**(terms + 1) / ((terms + 1) * (1 - q))


def bessel_bounds(order, beta, terms=50):
    """I_m(beta) is a positive series with term ratio z/((k+1)(k+m+1))."""
    z = (beta / 2)**2
    term = (beta / 2)**order
    for divisor in range(1, order + 1):
        term /= divisor
    partial = term
    for k in range(1, terms):
        term *= z / (k * (k + order))
        partial += term
    ratio = z / (terms * (terms + order))
    assert ratio < 1
    return partial, partial + term * ratio / (1 - ratio)


def character_bounds(area, x, max_order=24):
    """Sum (I_m/I_1)^A, using even orders for the centre-odd characters."""
    beta = area / x
    normalization_lo, normalization_hi = bessel_bounds(1, beta)
    grid = 10**20
    lower, upper = [Q(1)], [Q(1)]
    for order in range(2, max_order + 1):
        lo, hi = bessel_bounds(order, beta)
        lo, hi = lo / normalization_hi, hi / normalization_lo
        lower.append(Q(floor(lo * grid), grid)**area)
        upper.append(Q(ceil(hi * grid), grid)**area)
    # I_{m+1}/I_m <= beta/(2(m+1)) term by term, decreasing in m.
    ratio = (beta / (2 * (max_order + 1)))**area
    assert ratio < 1
    tail = upper[-1] * ratio / (1 - ratio)
    return (2 * sum(lower[1::2]) / (sum(upper) + tail),
            2 * (sum(upper[1::2]) + tail) / sum(lower))


def outward(pair, digits):
    grid = 10**digits
    lo = floor(pair[0] * grid)
    hi = ceil(pair[1] * grid)
    return f"[{lo // grid}.{lo % grid:0{digits}d}, {hi // grid}.{hi % grid:0{digits}d}]"


def delta_quadrature(area, x, nodes):
    # Haar character integral: DST of exp(beta(cos(theta)-1))*sin(theta).
    theta = np.pi * np.arange(1, nodes + 1) / (nodes + 1)
    beta = area / x
    integrand = np.exp(-2 * beta * np.sin(theta / 2)**2) * np.sin(theta)
    coeff = dst(integrand, type=1)[:128] / np.arange(1, 129)
    weights = (np.maximum(coeff, 0) / coeff[0])**area
    return 2 * weights[1::2].sum() / weights.sum()


def continuum(x):
    m = np.arange(1, 129)
    weights = np.exp(-x * (m**2 - 1) / 2)
    return 2 * weights[1::2].sum() / weights.sum()


def gaussian(nodes):
    indices = np.arange(-nodes, nodes + 1)
    squares = indices**2
    u, v = np.meshgrid(squares, squares, indexing="ij")
    neutral, slices = 0.0, ((1, 1, 4), (1, 2, 2), (2, 2, 1))
    for a, b, weight in slices:
        p = 2 * np.pi * np.sqrt(u / a**2 + v / b**2)
        q = np.exp(-p[p > 0])
        neutral += weight * np.sum(2 * np.arctanh(q))

    def sector_log(ell, a, b, time):
        # Factorized theta sums. Excluding e=0 before log1p avoids cancellation.
        return sum(np.log1p(2 * np.exp(-ell * time * aspect * squares[indices > 0] / 2).sum())
                   for aspect in (a / b, b / a))

    def flux(ell, upper):
        return sum(weight * (2 * sector_log(ell, a, b, 1)
                             - (0 if upper else sector_log(ell, a, b, 2)))
                   for a, b, weight in slices)

    return (float(neutral), float(flux(30, False)), brentq(lambda ell: flux(ell, False) - .0459, 20, 25),
            brentq(lambda ell: flux(ell, True) - .0459, 20, 25))


def main():
    q1, q3 = Q("0.00374"), Q("0.00047")
    lo1, hi1 = neglog_bounds(q1)
    lo3, hi3 = neglog_bounds(q3)
    budget = 12 * lo1 + 2 * lo3, 12 * hi1 + 2 * hi3
    assert Q("0.0459") < budget[0] < budget[1] < Q("0.046")
    corrected_lo, corrected_hi = neglog_bounds(Q("0.0037396"))
    corrected = 12 * corrected_lo + 2 * lo3, 12 * corrected_hi + 2 * hi3
    assert corrected[1] < Q("0.0459")
    print("Exact rational twist budget:", outward(budget, 12))
    print("Exact twist budget with first two caps 0.0037396:", outward(corrected, 12))

    x = Q(1, 80)
    exp_lower = 1 - x + x**2 / 2 - x**3 / 6
    q_cap = Q("0.006251")
    assert (1 - 2 * q_cap)**2 < 2 * exp_lower - 1
    print("Exact necessary cap on 1-p0 on the cube:", q_cap, "=", float(q_cap))
    print("Exact SU(2) intervals at x=4.2 (positive Bessel series with tail):")
    bounds = [character_bounds(area, Q(21, 5)) for area in (4, 16, 64)]
    assert bounds[0][0] > bounds[1][1] and bounds[2][0] > bounds[1][1]
    for area, interval in zip((4, 16, 64), bounds):
        print(f"  A={area}: {outward(interval, 12)}")

    print("Independent Haar/DST quadrature (numerical):")
    rows = []
    for nodes in (512, 1024):
        pairs = [(area, x) for area in (1, 2, 4, 9, 16, 64, 256)
                 for x in np.linspace(.5, 10, 39)]
        differences = [delta_quadrature(4 * a, x, nodes) - delta_quadrature(a, x, nodes)
                       for a, x in pairs]
        kappas = [brentq(lambda k: delta_quadrature(a, k * x, nodes) - continuum(x), .3, 3)
                  for a, x in ((16, 2), (16, 4.2), (16, 6), (16, 8), (4, 4.2))]
        rows.append((np.asarray(differences), np.asarray(kappas)))
        print(f"  nodes={nodes}: up/down={sum(d > 0 for d in differences)}/"
              f"{sum(d < 0 for d in differences)}, kappa={np.array(kappas)}")
    print("  refinement max discrepancies (step difference, kappa):",
          *(np.max(np.abs(fine - coarse)) for coarse, fine in zip(*rows)))
    for nodes in (30, 60):
        print(f"Gaussian numerical cut={nodes} (neutral, flux at ell=30, roots exact/upper):",
              gaussian(nodes))

    path = Path(__file__).resolve().parents[1] / "center-twist/z2_twist_check.py"
    spec = importlib.util.spec_from_file_location("z2", path)
    z2 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(z2)
    print("Z2 transfer replay (numerical):")
    for coupling in (.4, .8):
        deltas = []
        twist = frozenset({frozenset({0, 2})})
        for axis in (0, 1, 2):
            z = z2.logZ_torus((3, 3, 3), frozenset(), coupling, axis)
            twisted_z = z2.logZ_torus((3, 3, 3), twist, coupling, axis)
            deltas.append(-np.expm1(twisted_z - z))
        print(f"  K={coupling}: delta={deltas[0]:.10f}, axis spread={max(deltas)-min(deltas):.2e}")


if __name__ == "__main__":
    main()
