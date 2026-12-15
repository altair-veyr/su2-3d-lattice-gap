"""Recompute RR2 budgets and test the numerical Ising result against quadrature refinement."""
import ast
import io
import json
import math
import runpy
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COEFFICIENT = Fraction("0.1401")
TARGET = Fraction(1, 160)
VOLUME_RATIO = Fraction(12**3, 13**3)
SCALE = 10**14


def purity_bound(x, upward):
    exp_bound = sum(x**k / math.factorial(k) for k in range(1, 9))
    if upward:
        exp_bound += x**9 / (math.factorial(9) * (1 - x / 10))
    v = exp_bound**2 / 2
    assert 0 <= v < 1
    log_bound = v + v**2 / 2 + v**3 / 3
    if upward:
        log_bound += v**4 / (4 * (1 - v))
        return Fraction(math.ceil(SCALE * log_bound), SCALE)
    return Fraction(math.floor(SCALE * log_bound), SCALE)


def dictionary_bound(x, upward):
    total = Fraction(0)
    for j in range(6):
        total += x / 8**(j + 1)
        a = purity_bound(x, upward)
        b = purity_bound(2 * x + a, upward)
        new_x = 4 * a + 2 * b + purity_bound(4 * x + 2 * a + b, upward)
        assert 0 <= new_x <= x
        x = new_x
    return total + x / (7 * 8**6) if upward else total


print("Exact rational comparisons and downward-rounded sufficient budgets")
for label, target, old, safe in (
    ("delta", TARGET, "0.04556", "0.04461"),
    ("X (L=13)", TARGET * VOLUME_RATIO, "0.0365", "0.03508"),
):
    ceiling = target / COEFFICIENT
    assert Fraction(safe) < ceiling < Fraction(old)
    direction = "<" if dictionary_bound(Fraction(old), True) < target else ">"
    if direction == ">":
        assert dictionary_bound(Fraction(old), False) > target
    print(f"{label}: linear threshold {ceiling} = {float(ceiling):.10f} (display only)")
    print(f"  sufficient with 0.1401: {safe}; tight-map series at {old} {direction} target")

low, high = 0, 50000
while high - low > 1:
    mid = (low + high) // 2
    if dictionary_bound(Fraction(mid, 10**6), True) < TARGET:
        low = mid
    else:
        high = mid
assert dictionary_bound(Fraction(high, 10**6), False) > TARGET
print(f"tight-map delta threshold lies in [{low}, {high}] * 10^-6")
assert COEFFICIENT * Fraction("0.04461") < TARGET
assert 14 * sum(Fraction("0.00289")**k / k for k in (1, 2)) + (
    14 * Fraction("0.00289")**3 / (3 * (1 - Fraction("0.00289")))
) + Fraction("0.004") < Fraction("0.04461")

with (ROOT / "coverage-map/map5_deltas.json").open() as source:
    data = {ast.literal_eval(key): value for key, value in json.load(source).items()}

print("\nNumerical sensitivity, Delta0=0.0008 (model), two propagated standard errors")
print("   N   ell_m   W+Delta0    ratio(delta)    ratio(X, 13)")
for n, beta in sorted({(n, beta) for n, beta, _ in data}):
    size = 3.972 * n / beta * (1 + 0.9 / beta)
    if n < 4 or not 8.9 <= size <= 11.1:
        continue
    groups = [data.get((n, beta, f"G{i}")) for i in range(1, 5)]
    if not all(groups):
        continue
    a, b, c, d = (max(0, v["d"]) for v in groups)
    bc = (b + c) / 2
    w = -8 * math.log1p(-a) - 4 * math.log1p(-bc) - 2 * math.log1p(-d)
    sigma = math.hypot(*(v["e"] * p for v, p in zip(
        groups, (8 / (1 - a), 2 / (1 - bc), 2 / (1 - bc), 2 / (1 - d))
    )))
    budget = w + 0.0008 + 2 * sigma
    ratio = budget * float(COEFFICIENT / TARGET)
    print(f"{n:4} {size:7.3f} {budget:10.6f} {ratio:14.5f} {ratio / float(VOLUME_RATIO):15.5f}")

with redirect_stdout(io.StringIO()):
    original = runpy.run_path(str(ROOT / "sa-bridge-routes/routes2.py"))


def refined_pressure(k, steps):
    modulus = 2 * math.sinh(2 * k) / math.cosh(2 * k)**2
    terms = (
        math.log1p((math.sqrt(1 - (modulus * math.sin(math.pi * (i + 0.5) / steps))**2) - 1) / 2)
        for i in range(steps)
    )
    return math.log(2 * math.cosh(2 * k)) + math.fsum(terms) / (2 * steps)


def ising_ratios(pressure):
    results = {}
    for k in (0.2, 0.35, 0.44, 0.6, 1.0):
        p = pressure(k)
        excess = {n: original["logZ"](n, n, k) - n*n*p for n in (2, 3, 4, 6, 8, 9, 12, 16)}
        for n in (2, 3, 4, 6, 8):
            for q in (2, 3, 4, 8):
                if q*n in excess:
                    results[k, n, q] = excess[q*n] / ((2*q - 1) * excess[n])
    assert len(results) == 60
    return results


baseline = ising_ratios(original["pressure"])
refined = ising_ratios(lambda k: refined_pressure(k, 160_000))
worst = max(refined, key=refined.get)
print("\nIsing 2D (double, finite-volume formula unchanged, pressure quadrature refined)")
print(f"max refined = {refined[worst]:.10f} at (K,N,q) = {worst}")
print(f"max ratio shift vs. original = {max(abs(refined[k] - baseline[k]) for k in refined):.3g}")
