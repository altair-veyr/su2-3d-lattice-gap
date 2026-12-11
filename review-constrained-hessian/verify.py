"""Rational Chebyshev thresholds and numerical reproduction diagnostics."""
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import math
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "constrained-hessian"))
from batch import grid, mats
import numpy as np


def chebyshev(L, q_s, q_m):
    def tail(q, degree, size):
        return 4 * size * q**degree / (degree * (1 - q))

    V = L**3
    return 3 * (
        tail(q_s, (L + 3) // 4, Fraction(21 * V, 8)) / 2
        + tail(q_m, L // 2, Fraction(7 * V, 8))
    )


def decimal_bound(value, rounding):
    with localcontext() as ctx:
        ctx.prec = 8
        ctx.rounding = rounding
        return Decimal(value.numerator) / Decimal(value.denominator)


q_m = Fraction("0.4203")
q_m_lo = Fraction("0.4202")
analytical_c = Fraction("1.237")
assert ((analytical_c * 3 / 2 + 12) / 8)**2 < 3
for label, c, C, q_s_lo, q_s, first in (
    ("proved", analytical_c, Fraction(16), Fraction("0.5647"), Fraction("0.5649"), 146),
    ("conditional on S spectrum", Fraction("1.319"), Fraction("12.014"),
     Fraction("0.5022"), Fraction("0.5023"), 118),
):
    # q <= v iff C(1-v)^2 <= c(1+v)^2, with 0 < v < 1.
    assert C * (1 - q_s)**2 < c * (1 + q_s)**2
    assert C * (1 - q_s_lo)**2 > c * (1 + q_s_lo)**2
    assert 12 * (1 - q_m)**2 < 2 * (1 + q_m)**2
    assert 12 * (1 - q_m_lo)**2 > 2 * (1 + q_m_lo)**2
    target = Fraction(459, 140000)
    assert all(chebyshev(L, q_s_lo, q_m_lo) >= target for L in range(2, first, 2))
    bounds = [chebyshev(L, q_s, q_m) for L in (first, first + 2)]
    assert max(bounds) < target
    # In each parity class modulo 4, both tail terms decrease thereafter.
    assert Fraction(first + 4, first)**3 * max(q_s, q_m**2) < 1
    print(label)
    print(f"  L={first-2}: bound >= "
          f"{decimal_bound(chebyshev(first-2, q_s_lo, q_m_lo), ROUND_FLOOR)}")
    for L, value in zip((first, first + 2), bounds):
        print(f"  L={L}: bound <= {decimal_bound(value, ROUND_CEILING)}")

log = (HERE / "output_small.txt").read_text()
print("numerical [N], max pairwise spread of printed sector differences")
for part in log.split("=== torus ")[1:]:
    rows = re.findall(r"dense-Landau=(\S+) +dense-axial=(\S+) +Bloch=(\S+)", part)
    assert len(rows) == 8
    for i, j in combinations(range(3), 2):
        worst = max(abs(Decimal(row[i]) - Decimal(row[j])) for row in rows)
        print(f"  {part.split()[0]} {('Landau', 'axial', 'Bloch')[i]} / "
              f"{('Landau', 'axial', 'Bloch')[j]}: {worst:.4e}")


def log_integrand(L, chi):
    S, M, _ = mats(grid(L, np.pi * np.array(chi)))
    return -0.5 * np.linalg.slogdet(S)[1] + np.linalg.slogdet(M)[1]


print("numerical [N], paired summation cross-check and stable exact Jacobian")
for L in (8, 16, 32):
    ref = log_integrand(L, (0, 0, 0))
    diffs = []
    error = 0.0
    for chi in ((0, 0, 1), (0, 1, 1), (1, 1, 1)):
        cur = log_integrand(L, chi)
        delta = math.fsum(cur - ref)
        diffs.append(delta)
        error = max(error, abs(delta - (math.fsum(cur) - math.fsum(ref))))
    a, b, c = diffs
    h = L // 2
    t = (-1 / (3 + math.sqrt(8)))**h
    jac = -2 * h*h * math.atanh(t)
    print(f"  L={L}: max sector={max(map(abs, (2*a+b, a+b+c, 3*b))):.8e}, "
          f"sum-method spread per colour={error:.2e}, D1-Jac={a-jac:+.3e}")
