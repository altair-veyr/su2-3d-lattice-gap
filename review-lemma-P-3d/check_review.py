"""Reproduce the referee's rational bounds and numerical scale comparison."""
from collections import Counter
from fractions import Fraction as Q
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np
from scipy.special import ive

ROOT = Path(__file__).resolve().parents[1]
SCALE = 10**45
ORDERS = 20
TERMS = 24


def grid(value, scale, upper):
    numerator = value.numerator * scale
    if upper:
        return Q(-(-numerator // value.denominator), scale)
    return Q(numerator // value.denominator, scale)


def root_upper(value, degree):
    # Round up the radicand on the scale SCALE**degree, then take an integer root.
    if degree == 1:
        return value
    scale = SCALE**degree
    target = grid(value, scale, True) * scale
    target = target.numerator
    if degree == 2:
        lower = isqrt(target)
    else:
        lo, hi = 0, 1 << ((target.bit_length() + degree - 1) // degree)
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if mid**degree <= target:
                lo = mid
            else:
                hi = mid - 1
        lower = lo
    return Q(lower + (lower**degree < target), SCALE)


def series(x, order):
    """Bounds on I_order(x) with the leading (x/2)^order / order! stripped."""
    z = x*x/4
    term = total = Q(1)
    for k in range(1, TERMS + 1):
        term *= z / (k * (order + k))
        total += term
    ratio = z / ((TERMS + 1) * (order + TERMS + 1))
    assert ratio < 1
    return total, total + term * ratio / (1 - ratio)


def coefficient(x, order):
    """Bounds on I_order(x)/I_1(x), with order the representation dimension."""
    low, high = series(x, order)
    low1, high1 = series(x, 1)
    leading = (x/2)**(order-1) / factorial(order)
    return (grid(leading * low / high1, SCALE, False),
            grid(leading * high / low1, SCALE, True))


def character_sum(x, power, weight_power, root_degree=1, odd_only=False):
    """Upper bound on a sum of nontrivial characters, including the whole tail."""
    total = Q(0)
    for d in range(2, ORDERS + 1):
        if not odd_only or d % 2 == 0:
            weight = root_upper(Q(d**weight_power), root_degree)
            total += weight * coefficient(x, d)[1]**power
    # All weights are <= d^2. The ratio I_(d+1)/I_d <= x/(2(d+1))
    # follows by comparing their positive series term by term.
    assert weight_power <= 2 * root_degree
    d = ORDERS + 1
    ratio = Q((d+1)**2, d**2) * (x/(2*(d+1)))**power
    assert power >= 1 and ratio < 1
    tail = d**2 * coefficient(x, d)[1]**power / (1 - ratio)
    return grid(total + tail, SCALE, True)


def c0_xi(x, area):
    return series(x, 1)[1], 1 + character_sum(x, area, 0)


def up_envelope(lx, ly, t, beta, pp):
    area = lx * ly
    c0, xi = c0_xi(t * pp * beta, area)
    flux = character_sum(beta, t, 2, pp, odd_only=True)
    total = character_sum(beta, t, pp + 1, pp)
    assert 3 * flux < 1
    cycles = 1 + 3**lx * flux**2 / (1 - 9 * flux**2)
    prefactor = root_upper(c0**area * xi, pp)
    return 2 * ly * prefactor * flux**lx * (1 + total)**(2*area-lx) * cycles


def inverse_g(n, beta):
    area = 2 * n*n
    c0, xi = c0_xi(n * beta, area)
    return c0**area * xi * (1 + character_sum(beta, n, 2))**(2*area)


def report_upper(label, value, limit, digits):
    scale = 10**digits
    upper = int(grid(value, scale, True) * scale)
    margin = int(grid(limit - value, scale, False) * scale)
    assert Q(upper, scale) < limit and margin > 0
    print(f"{label}: <= {upper//scale}.{upper%scale:0{digits}d}; "
          f"margin >= {margin//scale}.{margin%scale:0{digits}d}")


def certificates():
    print("Rational certificates (upper envelope, exact rational tails, outward grid)")
    cases = [(2, 4, 2, Q("0.32"), 3, Q("0.0037")),
             (4, 4, 2, Q("0.46"), 2, Q("0.00047"))]
    for lx, ly, t, beta, pp, limit in cases:
        upper = up_envelope(lx, ly, t, beta, pp)
        report_upper(f"delta on {lx}x{ly}x{t} at beta={beta}, p'={pp}",
                     upper, limit, 10)
    fine_beta = Q("0.418")
    u_lower = coefficient(fine_beta, 2)[0]
    rho = Q(3, 2)
    psi = (up_envelope(3, 6, 3, fine_beta, 1) * inverse_g(2, fine_beta)
           * (rho * (1 + fine_beta**2/20) / u_lower)**4 / 8)
    report_upper("Psi(0.418), 2->3, kappa=1, p'=1", psi, Q(1), 8)
    ell1 = 3 * Q("3.972") * (fine_beta + Q("0.9")) / fine_beta**2
    report_upper("ell_1", ell1, Q(90), 5)


def audit_logs():
    folder = ROOT / "lemma-P-3d"
    z2 = [line.split() for line in (folder / "out_check_z2_exact.txt").read_text().splitlines()
          if line[:1].isdigit()]
    assert len(z2) == 40 and all(row[-2:] == ["True", "ok"] for row in z2)
    useful_z2 = sum(float(row[4]) * float(row[2]) < 1 for row in z2)
    lines = (folder / "out_check_p3d.txt").read_text().split("## 2.")[0].splitlines()
    mc = [line.split() for line in lines if line[:2] in ("2 ", "3 ")]
    assert len(mc) == 32 and all(row[-1] == "True" for row in mc)
    useful_mc = Counter(row[0] for row in mc if float(row[9]) < 1)
    excluded_centers = sum(not float(row[7]) <= float(row[3]) <= float(row[9]) for row in mc)
    print(f"Existing logs [numerical]: Z2 40/40 ({useful_z2}/40 upper p'=1 below 1); "
          f"MC 32/32 overlap at 3 sigma, {excluded_centers} central value outside, "
          f"upper below 1 on {dict(useful_mc)} (by n)")


def string_size(n, beta):
    return n * np.sqrt(-np.log(ive(2, beta) / ive(1, beta))) / 0.3349


def string_scale():
    coarse = np.loadtxt(ROOT / "kappa-coarse/delta_table.txt", skiprows=1)
    coarse = coarse[coarse[:, 0] == 2]
    coarse_size = string_size(2, coarse[:, 2])

    def matched_size(delta, shift=0.0):
        sampled_delta = coarse[:, 3] + shift * coarse[:, 4]
        assert np.all(np.diff(sampled_delta) < 0)
        assert sampled_delta[-1] <= delta <= sampled_delta[0]
        return np.interp(np.log(delta), np.log(sampled_delta[::-1]), coarse_size[::-1])

    data = json.loads((ROOT / "kappa-coarse/kappa_2_6.json").read_text())["pw"]
    print("Numerical ratios using LO string scale (statistical endpoint shifts, no bias bound)")
    for row in data[:2]:
        ell, delta, error = (row[key] for key in ("l", "d", "sd"))
        fine_beta = 1.8 / (np.sqrt(1 + 3.6 * ell / (3.972 * 6)) - 1)
        fine_size = string_size(6, fine_beta)
        matched = matched_size(delta)
        low = matched_size(delta + error, -1)
        high = matched_size(delta - error, 1)
        print(f"ell_m={ell:.5f}: ell_sigma(2)={matched:.5f}, ell_sigma(6)={fine_size:.5f}, "
              f"mixed={matched/ell:.6f}, both converted={matched/fine_size:.6f}, "
              f"endpoint shifts [{low/fine_size:.6f}, {high/fine_size:.6f}]")
    row = data[2]
    coarse_lo_size = np.sqrt(np.log(8 / row["d"])) / 0.3349
    print(f"ell_m={row['l']:.5f}: mixed LO extrapolation={coarse_lo_size/row['l']:.6f}, "
          f"signal/stat={row['d']/row['sd']:.3f}")


if __name__ == "__main__":
    certificates()
    audit_logs()
    string_scale()
