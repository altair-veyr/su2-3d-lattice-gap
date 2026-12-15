"""Reproduce the exact rational comparisons and floating-point diagnostics."""

from fractions import Fraction
from math import exp, factorial, log, pi

import numpy as np
from scipy.integrate import quad
from scipy.special import ive, roots_legendre


def exponential_bounds(x, degree):
    partial = sum(x**k / factorial(k) for k in range(degree + 1))
    first_omitted = x ** (degree + 1) / factorial(degree + 1)
    return partial, partial + first_omitted / (1 - x / (degree + 2))


def su2_excess(beta, area, max_order=64):
    orders = np.arange(2, max_order + 1)
    excited = np.sum((ive(orders, beta) / ive(1, beta)) ** area)
    return np.log1p(excited)


def bessel_by_quadrature(order, beta):
    def integrand(angle):
        return exp(-2 * beta * np.sin(angle / 2) ** 2) * np.cos(order * angle)

    return quad(integrand, 0, pi, epsabs=1e-13, epsrel=1e-13)[0] / pi


def spatial_energy(angle):
    sine_squared = np.sin(angle / 2) ** 2
    return 2 * np.arcsinh(np.sqrt(sine_squared[:, None] + sine_squared))


def bulk_determinant_density(degree):
    nodes, weights = roots_legendre(degree)
    return (weights / 2) @ spatial_energy(pi * (nodes + 1) / 2) @ (weights / 2)


def gaussian_excess(side, ratio, density):
    energies = spatial_energy(2 * pi * np.arange(side) / side).ravel()[1:]
    vacuum = side / 2 * (side**2 * density - np.sum(energies))
    thermal = -np.sum(np.log1p(-np.exp(-side * energies)))
    winding = log(ratio / (2 * pi)) / 2
    winding += 3 * log(1 + 2 * np.sum(np.exp(-ratio * np.arange(1, 25) ** 2 / 2)))
    return winding + vacuum + thermal, thermal


def direct_logdet(side):
    axis = 4 * np.sin(pi * np.arange(side) / side) ** 2
    eigenvalues = axis[:, None, None] + axis[None, :, None] + axis[None, None, :]
    return np.log(eigenvalues.ravel()[1:]).sum()


def main():
    assert exponential_bounds(Fraction(24, 5), 10)[0] > 101
    assert exponential_bounds(Fraction(44, 7), 24)[1] < 550
    assert exponential_bounds(Fraction(4), 20)[1] < 55
    assert exponential_bounds(Fraction(7, 10), 4)[0] > 2
    assert Fraction(4, 550) > Fraction(1, 160)
    assert Fraction(28, 550) > Fraction(1, 20)
    print("[D] Rational comparisons passed")
    print("[N] SU(2): N   beta      delta(N^2)       Delta_2       sigma/g^2    abs error vs 3/8")
    for side in (8, 16, 32, 64, 128, 256, 512):
        beta = side**2 / 4
        excess = su2_excess(beta, side**2)
        defect = 4 * excess - su2_excess(beta, (2 * side) ** 2)
        scaled_tension = -beta / 4 * np.log(ive(2, beta) / ive(1, beta))
        abs_error = abs(scaled_tension - 3 / 8)
        print(f"{side:3d} {beta:8.1f} {excess:15.10f} {defect:13.9f} {scaled_tension:13.9f} {abs_error:13.4e}")

    relative_errors = [
        abs(bessel_by_quadrature(order, beta) / ive(order, beta) - 1)
        for beta in (2, 8, 32)
        for order in range(1, 5)
    ]
    print(f"[N] Bessel quadrature maximum relative discrepancy: {max(relative_errors):.3e}")
    density = bulk_determinant_density(256)
    coarse_density = bulk_determinant_density(128)
    print(f"[N] Bulk determinant quadrature difference (128 vs 256): {abs(density-coarse_density):.3e}")
    print("[N] Villain Gaussian part: N     t      delta_G       thermal      |quadrature change|")
    for side in (8, 16, 32, 64, 128):
        for ratio in (1, 4, 10, 20):
            excess, thermal = gaussian_excess(side, ratio, density)
            coarse_excess, _ = gaussian_excess(side, ratio, coarse_density)
            print(f"{side:3d} {ratio:5.1f} {excess:15.10f} {thermal:13.9f} {abs(excess-coarse_excess):.3e}")

    discrepancy = []
    for side in (3, 5, 9):
        energies = spatial_energy(2 * pi * np.arange(side) / side).ravel()[1:]
        reduced = 2 * log(side) + side * energies.sum()
        reduced += 2 * np.log1p(-np.exp(-side * energies)).sum()
        discrepancy.append(abs(direct_logdet(side) - reduced))
    print(f"[N] Direct vs time-reduced log determinant maximum difference: {max(discrepancy):.3e}")
    print(f"[N] Four-mode lower bound (delta limit): {-4 * np.log1p(-exp(-2*pi)):.10f}")


if __name__ == "__main__":
    main()
