#!/usr/bin/env python3
"""Exact rational interval checks, followed by independent numerical scans."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt


def positive_series(first, ratio, terms):
    """Sum indices 0..terms-1, bound the rest by decreasing ratios."""
    partial, term = Q(0), first
    for k in range(terms):
        partial += term
        term *= ratio(k)
    next_ratio = ratio(terms)
    assert 0 <= next_ratio < 1
    return partial, partial + term / (1 - next_ratio)


def exp_bounds(x):
    assert x >= 0
    return positive_series(Q(1), lambda k: x / (k + 1), 22)


@lru_cache(maxsize=256)
def inverse_ratio(b):
    h = b / 2
    i1, i2 = (
        positive_series(h**n / factorial(n), lambda k: h*h / ((k + 1)*(k + n + 1)), 40)
        for n in (1, 2)
    )
    return i1[0] / i2[1], i1[1] / i2[0]


def check_cover(start, end, threshold, upper):
    # ell is positive and decreasing: m([a,b]) lies in [a*ell(b), b*ell(a)].
    # Compare exp(threshold/endpoint) directly with I1/I2.
    pending = [(start, end, 0)]
    accepted = 0
    while pending:
        a, b, depth = pending.pop()
        if upper:
            passed = inverse_ratio(a)[1] <= exp_bounds(threshold / b)[0]
        else:
            passed = inverse_ratio(b)[0] >= exp_bounds(threshold / a)[1]
        if passed:
            accepted += 1
            continue
        assert depth < 22, (a, b)
        mid = (a + b) / 2
        pending.extend(((a, mid, depth + 1), (mid, b, depth + 1)))
    return accepted


def sqrt_lower(x):
    scale = 10**18
    return Q(isqrt(x.numerator * scale**2 // x.denominator), scale)


def check_m():
    upper = Q("1.6992")
    lower = Q("1.69912")
    assert exp_bounds(upper)[0] > 5
    assert Q(3, 2) + Q(25, 8) / 16 < upper
    cells = check_cover(Q(1), Q(16), upper, upper=True)
    b = Q("2.74")
    assert inverse_ratio(b)[0] > exp_bounds(lower/b)[1]
    assert Q("0.88276") < Q(3, 2) / upper <= Q(3, 2) / lower < Q("0.88282")
    print(f"[D] F1 on [1,16]: {cells} covering intervals. Global 1.69912 < sup m <= 1.6992.")
    cells = check_cover(Q("1.6"), Q("1.8"), Q("1.60"), upper=False)
    b = Q("1.8")
    ell_lo_arg = (Q("1.5") + sqrt_lower(b*b + Q("3.75"))) / b
    assert ell_lo_arg > exp_bounds(Q("1.5009") / b)[1]
    print(f"[D] F2 on [1.6,1.8]: {cells} covering intervals, m >= 1.60. b*ell_lo at b=1.8 > 1.5009.")
    ends = list(map(Q, ("0", "1", "1.3", "1.5", "1.6")))
    bounds = ("0.302", "0.127", "0.041", "0.013")
    for a, b, margin in zip(ends, ends[1:], bounds):
        ell_lo_arg = (Q("1.5") + sqrt_lower(b*b + Q("3.75"))) / b
        correction = 4 / (Q("1.5") + sqrt_lower(a*a + Q("6.25")))
        assert ell_lo_arg > exp_bounds(Q(margin) + correction)[1]
    print("[D] F3: four derivative lower bounds:", ", ".join(bounds))
    assert Q("0.89") * lower > Q("1.5")
    assert Q("0.88") * upper < Q("1.5")
    print("[D] 0.88276 < kappa_* < 0.88282, and 0.89 exceeds kappa_*.")


def series_upper(area, x, first, stride):
    """Sum terms through index 16, then bound all later products geometrically."""
    prod, total = Q(1), Q(1)
    for k in range(first, 17):
        z = (Q(k) + Q(1, 2)) * x / area
        factor = (1 / (z + sqrt_lower(1 + z*z)))**area
        prod *= factor
        if (k - first + 1) % stride == 0:
            total += prod
    # True future factors are bounded by the upper enclosure at k=16.
    return total + prod * factor / (1 - factor)


def check_constants():
    targets = {
        Q("0.75"): (("1.537", "1.394", "1.383"), ("1.252", "1.122", "1.109"),
                    ("1.163", "1.048", "1.036"), ("1.120", "1.021", "1.012"),
                    ("1.078", "1.006", "1.002")),
        Q("0.88"): (("1.461", "1.314", "1.303"), ("1.214", "1.086", "1.074"),
                    ("1.138", "1.031", "1.020"), ("1.102", "1.013", "1.006"),
                    ("1.067", "1.004", "1.001")),
    }
    for kappa, rows in targets.items():
        for x, row in zip((1, 2, 3, 4, 6), rows):
            for area, target in zip((1, 4, 16), row):
                fine = series_upper(area, x, first=2, stride=2)
                coarse = series_upper(area, kappa * x, first=1, stride=1)
                assert fine * coarse < Q(target), (kappa, x, area, target)
            print(f"[D] kappa={kappa}, x1={x}, rounded C upper bounds at A0=1,4,16: {' '.join(row)}")


def numerical_scan():
    import numpy as np
    from scipy.special import ive, logsumexp

    def log_delta(area, x, cutoff):
        n = np.arange(cutoff)[:, None]
        if np.isinf(area):
            weights = -n*(n+2)*x/2
        else:
            with np.errstate(divide="ignore"):
                values = np.log(ive(n+1, area/x))
            weights = area * (values - values[0])
        return np.log(2) + logsumexp(weights[1::2], axis=0) - logsumexp(weights, axis=0)

    b = np.unique(np.r_[np.geomspace(1e-4, 1e4, 4001), np.linspace(2.6, 2.9, 3001)])
    m = -b * np.log(ive(2, b) / ive(1, b))
    i = np.argmax(m)
    print(f"[N] m grid peak {m[i]:.9f} at b={b[i]:.5f}, kappa estimate {1.5/m[i]:.8f}")
    b = np.unique(np.r_[b, np.linspace(1.8, 2.2, 4001)])
    c = -np.log(ive(2, b) / ive(1, b)) - 1.5/b
    i = np.argmax(c)
    print(f"[N] kappa=1, c0 grid peak {c[i]:.8f} at b={b[i]:.5f}")
    for area in (32, 128, 512, 2048):
        x = np.array([area / (0.89 * 2.74)])
        ratio = np.exp(log_delta(np.inf, x, 128) - log_delta(area, 0.89*x, 128))[0]
        print(f"[N] kappa=0.89, b_coarse=2.74, A0={area}: continuum ratio {ratio:.7g}")
    x = np.unique(np.r_[np.geomspace(0.003, 650, 631), np.linspace(0.8, 8, 281)])
    areas = (1, 1.125, 1.5, 1.875, 2.125, 2.5, 3, 5, 11, 23, 73, 313)
    multipliers = (1, 1.001, 1.07, 1.4, 2.7, 7, 29, 311, np.inf)
    for kappa in (0.75, 0.88):
        best = (-np.inf,)
        difference = 0.0
        for area in areas:
            coarse = log_delta(area, kappa*x, 192)
            coarse_short = log_delta(area, kappa*x, 128)
            for multiplier in multipliers:
                fine = area * multiplier
                ratios = log_delta(fine, x, 192) - coarse
                ratios_short = log_delta(fine, x, 128) - coarse_short
                i = np.argmax(ratios)
                best = max(best, (ratios[i], area, multiplier, x[i]))
                difference = max(difference, np.max(np.abs(ratios_short - ratios)))
        peak, area, multiplier, location = best
        print(f"[N] kappa={kappa}: {len(areas)*len(multipliers)*len(x)} ratios, "
              f"max={np.exp(peak):.9f} (A0={area}, A/A0={multiplier}, x={location:g}), "
              f"max log-ratio change (128 vs 192 terms)={difference:.2e}")


if __name__ == "__main__":
    check_m()
    check_constants()
    numerical_scan()
    print("ALL CHECKS PASSED")
