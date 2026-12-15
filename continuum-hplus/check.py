"""Numerical checks for H+ (double precision and previously sampled SU(2) data)."""

import ast
import json
import math
import re
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
L = 2


def log_det(n, lattice_mass, method):
    eigenvalues = 4 * np.sin(np.pi * np.arange(n) / n) ** 2
    transverse = lattice_mass**2 + eigenvalues[:, None] + eigenvalues[None, :]
    if method == "cycle":
        omega = 2 * np.arcsinh(np.sqrt(transverse) / 2)
        return float(np.sum(n * omega + 2 * np.log(-np.expm1(-n * omega))))
    return math.fsum(float(np.sum(np.log(transverse + mode))) for mode in eigenvalues)


def defect(n, physical_mass, method="cycle"):
    mass = physical_mass / n
    return (log_det(L * n, mass, method) - L**3 * log_det(n, mass, method)) / 2


def continuum_excess(mass, radius):
    axis = np.arange(-radius, radius + 1, dtype=float)
    norms_sq = axis[:, None, None] ** 2 + axis[None, :, None] ** 2 + axis[None, None, :] ** 2
    norms = np.sqrt(norms_sq[norms_sq > 0])
    terms = (1 + mass * norms) * np.exp(-mass * norms) / norms**3
    return float(np.sum(terms)) / (4 * math.pi)


def gaussian():
    print("[N] Gaussian 3D, t=1, L=2")
    limit = L**3 * continuum_excess(1, 48) - continuum_excess(L, 48)
    limit_small = L**3 * continuum_excess(1, 32) - continuum_excess(L, 32)
    print(f"continuum x(1)={limit:.10f}, image sums R=32 vs 48 differ by {abs(limit-limit_small):.2e}")
    print("  j    N      x(fixed m)   N^2(x-limit)     x(osc m)       inc(osc m)")
    previous = None
    disagreement = 0.0
    for j in range(7):
        n = 2 * L**j
        mass = 1 + (-1)**j / (j + 2)
        fixed = defect(n, 1)
        oscillating = defect(n, mass)
        for value, parameter in [(fixed, 1), (oscillating, mass)]:
            spectral = defect(n, parameter, "direct")
            disagreement = max(disagreement, abs(value - spectral))
        step = "--" if previous is None else f"{oscillating-previous:+.8f}"
        print(f"{j:3} {n:4} {fixed:15.8f} {(n**2)*(fixed-limit):15.8f} {oscillating:15.8f} {step:>15}")
        previous = oscillating
    print(f"largest difference, cycle determinant vs direct 3D spectrum: {disagreement:.2e}")
    assert disagreement < 1e-7


def read_scan():
    pattern = re.compile(r"L=(\d+) beta=(\d+) Delta=([\d.-]+) \+/-([\d.]+) quad=([\d.]+)")
    matches = pattern.findall((ROOT / "rupture/results-summary.txt").read_text())
    return {
        (int(n), int(beta)): tuple(map(float, (delta, stat, quad)))
        for n, beta, delta, stat, quad in matches
    }


def read_mc(stage):
    curve = json.loads((ROOT / f"rupture/{stage}/analysis.json").read_text())["curve"]
    return {(r["L"], r["beta"]): (r["Delta"], r["adjusted_stat"], r["quad"]) for r in curve}


def print_difference(name, first, second):
    value = second[0] - first[0]
    sigma = math.hypot(first[1], second[1])
    quad = first[2] + second[2]
    print(f"{name:33} {value:+.6f} +/- {sigma:.6f} stat, sum quad indicators {quad:.6f}")


def periodic():
    scan = read_scan()
    mc2, mc3 = read_mc("mc2"), read_mc("mc3")
    flux = json.loads((ROOT / "montecarlo-flux/delta_new.json").read_text())
    gauge = {}
    for line in (ROOT / "montecarlo-gauge/delta_prod.txt").read_text().splitlines():
        fields = line.split()
        if fields[:2] == ["su2", "3"]:
            gauge[int(fields[2]), float(fields[3])] = tuple(map(float, fields[4:7]))

    print("\n[N] Periodic SU(2) D_2, paired at exact N/beta, quadrature indicators are not bounds")
    print_difference("t=1    2->4, scan/scan", scan[2, 2], scan[4, 4])
    print_difference("t=1.5  3->6, scan/MC2", scan[3, 2], mc2[6, 4])
    print_difference("t=2    4->8, scan/MC3", scan[4, 2], mc3[8, 4])
    print_difference("t=1    2->4, gauge/scan", gauge[2, 2], scan[4, 4])
    for n, beta, t in [(6, 4, 1.5), (8, 4, 2)]:
        row = flux[f"rep2,{n},{beta}"]
        value, sigma, quad = scan[n // 2, beta // 2]
        print(
            f"t={t:<4} {n//2}->{n}, scan/flux rep2"
            f" {row['Delta']-value:+.6f} +/- {math.hypot(row['stat'], sigma):.6f} stat,"
            f" coarse-only quad indicator {quad:.6f}"
        )


def interpolate(points, t, logarithmic):
    for (left, first), (right, second) in zip(points, points[1:]):
        if left <= t <= right:
            w = (t - left) / (right - left)
            a, b = first["d"], second["d"]
            if logarithmic:
                value = math.exp((1 - w) * math.log(a) + w * math.log(b))
                da, db = (1 - w) * value / a, w * value / b
            else:
                value = (1 - w) * a + w * b
                da, db = 1 - w, w
            return value, math.hypot(da * first["e"], db * second["e"])
    raise ValueError(f"No bracketing data for {t}")


def twists():
    data = json.loads((ROOT / "coverage-map/map5_deltas.json").read_text())
    by_n = {4: [], 8: []}
    for key, row in data.items():
        n, beta, geometry = ast.literal_eval(key)
        if geometry == "G2" and n in by_n:
            by_n[n].append((n / beta, row))
    print("\n[N] G2 twist observable (different from D_2), at bare t=1.6")
    for logarithmic in [False, True]:
        first, second = (interpolate(sorted(by_n[n]), 1.6, logarithmic) for n in (4, 8))
        change, error = second[0] - first[0], math.hypot(first[1], second[1])
        print(
            f"{'log-linear' if logarithmic else 'linear':10}"
            f" G2(4)={first[0]:.6f}, G2(8)={second[0]:.6f},"
            f" increment={change:+.6f} +/- {error:.6f} (input stat+quad in quadrature, independence assumed)"
        )


if __name__ == "__main__":
    gaussian()
    periodic()
    twists()
