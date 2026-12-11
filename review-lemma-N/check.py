#!/usr/bin/env python3
"""Independent referee checks using only the Python standard library."""

from fractions import Fraction
from itertools import product
from math import asinh, exp, fsum, hypot, log1p, pi, sin, sqrt


SLICES = ((1, 1, 4), (1, 2, 2), (2, 2, 1))


def log_lower(x):
    return x - x * x / 2


def constants():
    epsilon = Fraction("0.004")
    sufficient = Fraction("0.00200028")
    necessary = Fraction("0.002005")
    x = epsilon / 14
    assert sufficient <= 7 * (x + x * x / 2)
    assert log_lower(2 * necessary / (1 + necessary**2)) > epsilon
    print("[D] A <= 0.00200028 suffices; N implies A < 0.002005 (rational checks).")

    half_budget = Fraction("0.0459") / 2
    # e^x <= 1/(1-x) for 0 <= x < 1.
    r_upper = half_budget / (1 - half_budget)
    q_upper = r_upper / (1 - r_upper)
    assert 2 * q_upper**2 / (1 - q_upper**2) < Fraction("0.0012")
    print("[D] 2D Delta0 < 0.0012 at weighted U budget 0.0459 (rational check).")


def neutral_trace(x, y, t, mass_factor, cutoff, star, diagonal_modes):
    """Use one-body traces and Bose symmetrization without listing composite states."""
    ks = range(-cutoff, cutoff + 1)
    masses = (4.72, 7.8, 7.8, 6.83) if star else (4.72, 7.8, 7.8)
    glue = fsum(
        exp(-t * hypot(mass_factor * m, 2 * pi * i / x, 2 * pi * j / y))
        for m, i, j in product(masses, ks, ks)
    )

    def axial(length, transverse, time):
        rest = sqrt(length**2 - pi / 3)
        return fsum(exp(-time * hypot(rest, 2 * pi * k / transverse)) for k in ks)

    def one_body(time):
        diagonal = diagonal_modes * exp(-time * sqrt(x*x + y*y - pi / 3))
        return axial(x, y, time), axial(y, x, time), diagonal

    z = one_body(t)
    pairs = fsum((single**2 + doubled) / 2 for single, doubled in zip(z, one_body(2 * t)))
    return glue + pairs + z[0] * z[1] * z[2]


def string_delta(mass_factor=1, cutoff=8, star=False, diagonal_modes=1):
    length = 2.6
    terms = []
    for a, b, weight in SLICES:
        trace = neutral_trace(a * length, b * length, length, mass_factor, cutoff, star, diagonal_modes)
        trace2 = neutral_trace(a * length, b * length, 2 * length, mass_factor, cutoff, star, diagonal_modes)
        terms.append(weight * (2 * log1p(trace) - log1p(trace2)))
    return fsum(terms)


def scalar_delta(n, ml):
    """Use the thermal oscillator trace on each slice, without a 3D determinant."""
    sine_x = [4 * sin(pi * k / n)**2 for k in range(n)]
    sine_2x = [4 * sin(pi * k / (2 * n))**2 for k in range(2 * n)]
    mass_sq = (ml / n)**2
    terms = []
    for a, b, weight in SLICES:
        momenta = product(sine_x if a == 1 else sine_2x, sine_x if b == 1 else sine_2x)
        for sx, sy in momenta:
            energy = 2 * asinh(sqrt(mass_sq + sx + sy) / 2)
            boltzmann = exp(-n * energy)
            terms.append(weight * (log1p(boltzmann) - log1p(-boltzmann)))
    return fsum(terms)


def main():
    constants()
    print("[S] Independent string model at L sqrt(sigma) = 2.6 (double):")
    baseline = string_delta()
    print(f"    Delta0 = {baseline:.12g}; margin = {0.004 / baseline:.6f}")
    print(f"    Cutoff 8 -> 16 shift: {string_delta(cutoff=16) - baseline:+.3g}")
    print(f"    With 0++*: {string_delta(star=True):.12g}")
    print(f"    With a second diagonal mode (illustrative): {string_delta(diagonal_modes=2):.12g}")
    lo, hi = 0.7, 0.8
    for _ in range(40):
        mid = (lo + hi) / 2
        if string_delta(mass_factor=mid, star=True) > 0.004:
            lo = mid
        else:
            hi = mid
    print(f"    Common glueball mass factor with 0++*: {(lo + hi) / 2:.8f}")

    print("[N] Independent Gaussian scalar at bare mL = 6 (oscillator traces):")
    for n in (6, 12):
        print(f"    n = {n}: Delta_phi = {scalar_delta(n, 6):.12g}")

    print("[N+S] Reported n=6 total error estimates / N threshold (ell = 9, 8, 7):")
    print("    " + ", ".join(f"{error / 0.004:.2f}" for error in (0.0167, 0.0223, 0.0696)))


if __name__ == "__main__":
    main()
