"""RR1 independent checks. Run with the project venv from the repository root."""
import ast
import json
import math
from fractions import Fraction as Q
from pathlib import Path

from scipy.stats import chi2, norm

ROOT = Path(__file__).resolve().parents[1]


def upper_decimal(x):
    scale = 10**14
    return Q(math.ceil(x * scale), scale)


def purity_upper(x):
    # Taylor terms of exp(x)-1 through degree 8, followed by a geometric tail.
    assert 0 <= x < 1
    exp_minus_one = sum(x**k / math.factorial(k) for k in range(1, 9))
    exp_minus_one += x**9 / math.factorial(9) / (1 - x / 10)
    v = exp_minus_one**2 / 2
    assert v < 1
    return upper_decimal(v + v**2 / 2 + v**3 / (3 * (1 - v)))


def doubling(x, purity):
    a = purity(x)
    b = purity(2 * x + a)
    c = purity(4 * x + 2 * a + b)
    return 4 * a + 2 * b + c


def sum_upper(x, next_upper):
    total = Q(0)
    for j in range(6):
        total += x / 8**(j + 1)
        new_x = next_upper(x)
        assert 0 <= new_x <= x
        x = new_x
    return total + x / (7 * 8**6)


seed = Q(1, 20)
corrected = sum_upper(seed, lambda x: doubling(x, purity_upper))
assert corrected / seed < Q("0.1401")
assert sum_upper(Q("0.04528"), lambda x: doubling(x, purity_upper)) < Q(1, 160)
assert sum_upper(seed, lambda x: 16 * x**2) / seed < Q("0.1386")
print("Rational upper bounds (proved given the ordinary doubling map)")
for x in (Q(".031"), Q(".05"), Q(".0554")):
    bound = doubling(x, purity_upper)
    print(f"x={float(x):.5f} H(x)<={float(upper_decimal(bound)):.14f}")
print("delta_SA <= 0.1401 Delta for Delta <= 0.05")
print("Delta <= 0.04528 suffices for delta_SA < 1/160")
print("The factor 0.1386 follows if the stronger map 16*x^2 is assumed at 0.05.")

with (ROOT / "coverage-map/map5_deltas.json").open() as source:
    data = {ast.literal_eval(key): value for key, value in json.load(source).items()}

print("\nNumerical sensitivity at all complete points in the target range")
print("n  ell_m     original   corrected H+Jacobian   simultaneous Gaussian")
weights = (8, 2, 2, 2)
for n, beta in sorted({(n, b) for n, b, _ in data}):
    size = 3.972 * n / beta * (1 + 0.9 / beta)
    if n < 4 or not 8.9 <= size <= 11.1:
        continue
    groups = [data.get((n, beta, f"G{i}")) for i in range(1, 5)]
    if not all(groups):
        continue
    means = [max(0, v["d"]) for v in groups]
    errors = [v["e"] for v in groups]

    def twist_bound(values):
        a, b, c, d = values
        return -8 * math.log1p(-a) - 4 * math.log1p(-(b+c)/2) - 2 * math.log1p(-d)

    a, b, c, d = means
    denominators = (1-a, 1-(b+c)/2, 1-(b+c)/2, 1-d)
    linear = math.hypot(*(w * e for w, e in zip(weights, errors)))
    jacobian = math.hypot(*(w * e / p for w, e, p in zip(weights, errors, denominators)))
    # Four one-sided Bonferroni limits at nominal overall 95%, with Gaussian input errors.
    z = norm.isf(0.05 / 4)
    simultaneous = [max(0, v["d"] + z * e) for v, e in zip(groups, errors)]

    def ratio(upper, update):
        if upper > 0.0554:
            return float("nan")
        total = 0.0
        for j in range(12):
            total += upper / 8**(j+1)
            upper = update(upper)
        return 160 * total

    def analytic_map(x):
        return doubling(x, lambda u: -math.log1p(-math.expm1(u)**2/2))

    base = twist_bound(means) + 0.0008
    original = ratio(base + 2 * linear, lambda x: 16*x*x)
    corrected_ratio = ratio(base + 2 * jacobian, analytic_map)
    simultaneous_ratio = ratio(twist_bound(simultaneous) + 0.0008, analytic_map)
    print(f"{n}   {size:5.2f}     {original:.5f}      {corrected_ratio:.5f}                {simultaneous_ratio:.5f}")

print("\nNumerical diagnostics under independent Gaussian errors")
for tags in (("G3", "G4"), ("G3",), ("G4",)):
    points = [v for (n, _, tag), v in data.items() if n >= 4 and tag in tags]
    precision = math.fsum(v["e"]**-2 for v in points)
    mean = math.fsum(v["d"] * v["e"]**-2 for v in points) / precision
    se = precision**-0.5
    statistic = math.fsum((v["d"] / v["e"])**2 for v in points)
    residual = math.fsum(((v["d"] - mean) / v["e"])**2 for v in points)
    print(f"{'/'.join(tags)}: n={len(points)} mean={mean:+.8f} se={se:.8f} "
          f"chi2={statistic:.5f} p0={chi2.sf(statistic, len(points)):.5g} "
          f"p_positive={norm.sf(mean/se):.5g} "
          f"p_residual={chi2.sf(residual, len(points)-1):.5g}")
