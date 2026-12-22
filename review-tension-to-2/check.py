"""Directed rational checks for the spectral criterion and tube induction."""
import re
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GRID = 10**28
QUARTER = Q(1, 4)
N = 50
P = Q("0.026")


def exp_bounds(x):
    if x < 0:
        low, high = exp_bounds(-x)
        return 1 / high, 1 / low
    total = term = Q(1)
    for k in range(1, 81):
        term *= x / k
        total += term
    # From the first omitted term on, successive ratios are at most x/82.
    assert x < 82
    return total, total + term * x / 81 / (1 - x / 82)


def log_unit(x):
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    term = z
    total = Q(0)
    for k in range(40):
        total += 2 * term / (2 * k + 1)
        term *= z*z
    return total, total + 2 * term / (81 * (1 - z*z))


def log_bounds(x):
    assert x > 0
    if x < 1:
        low, high = log_bounds(1/x)
        return -high, -low
    shifts = 0
    while x > 2:
        x /= 2
        shifts += 1
    low, high = log_unit(x)
    two_low, two_high = log_unit(Q(2))
    return low + shifts * two_low, high + shifts * two_high


def grid_bracket(reaches, upper):
    """Bracket the first crossing of a monotone test on the grid."""
    low, high = 0, upper
    assert not reaches(low) and reaches(high)
    while high - low > 1:
        mid = (high + low) // 2
        if reaches(mid):
            high = mid
        else:
            low = mid
    return Q(low, GRID), Q(high, GRID)


def power_bounds(x, exponent):
    assert x > 0
    value = x**exponent.numerator
    m = exponent.denominator
    target = value.numerator * GRID**m
    # Compare z^m to x^numerator using integers only.
    cap = ceil(max(1, x**ceil(exponent))) * GRID
    return grid_bracket(lambda z: z**m * value.denominator >= target, cap)


def exp_d(r):
    return (1 + r)**2 / (1 + r*r)


def inverse_exp_d_upper(target):
    return grid_bracket(lambda z: exp_d(Q(z, GRID)) >= target, GRID//4)[1]


def transverse(r, q):
    numer = power_bounds(1+r, 2*q)[1]
    denom = 1 + power_bounds(r, 2*q)[0]
    return inverse_exp_d_upper(numer/denom)


def lower_radii(seed, stop):
    """Lower bounds for the exact minimal recursion, for rounding diagnostics."""
    def transverse_lower(r, q):
        numer = power_bounds(1+r, 2*q)[0]
        denom = 1 + power_bounds(r, 2*q)[1]
        return grid_bracket(lambda z: exp_d(Q(z, GRID)) >= numer/denom, GRID//4)[0]

    seed_exp = exp_bounds(seed)[0]
    r = {3: grid_bracket(lambda z: exp_d(Q(z, GRID)) >= seed_exp, GRID//4)[0]}
    for n in range(3, stop):
        q = Q(n+1, n)
        v = transverse_lower(transverse_lower(r[n], q), q)
        r[n+1] = power_bounds(v, q)[0]
    return r


def b_upper(r):
    return (1+r)/(1-r) * ((1+r*r)*log_bounds(1+r)[1]/r - r*log_bounds(r)[0])


def ceiling_grid(x):
    return Q(ceil(x*GRID), GRID)


def spectral(seed):
    radii = {3: inverse_exp_d_upper(exp_bounds(seed)[1])}
    for n in range(3, N):
        q = Q(n+1, n)
        u = transverse(radii[n], q)
        v = transverse(u, q)
        radii[n+1] = power_bounds(v, q)[1]
    a = radii[N]
    u = ceiling_grid(a * exp_bounds(ceiling_grid(b_upper(a)/N))[1])
    assert u <= QUARTER
    c = ceiling_grid(b_upper(a) + b_upper(u))
    assert a * exp_bounds(c/N)[1] <= QUARTER
    tail = (-log_bounds(a)[1] - c*N/(N-1))/N
    assert tail > 0
    finite = min((-log_bounds(radii[n])[1]/n, n) for n in range(3, N))
    return radii, finite, tail


def decimal(x, digits, direction):
    scale = 10**digits
    integer = direction(x*scale)
    return f"{integer//scale}.{integer%scale:0{digits}d}"


def tube_checks():
    r = Q("0.0284")
    z = r*r
    assert 1-((1-2*z)/(1+r))**2 < Q("0.06")
    assert 1-2*r-Q("0.06") >= Q("0.883")
    assert 3*r*r/Q("0.883") < Q("0.003")
    assert Q("0.0045") <= Q("0.18")*P
    assert exp_bounds(-6*Q("2.562"))[1] < Q("0.002")*P
    assert (Q("0.72")+Q("0.002"))/2 <= Q("2.01")*Q("0.18")
    assert exp_bounds(-2*Q("2.562"))[1] < Q("0.01")
    assert exp_bounds(-4*Q("2.562"))[1] < Q("0.005")
    assert 192*exp_bounds(-4*Q("2.562"))[1] < Q("0.48")
    assert exp_bounds(Q("0.48"))[1] < Q("1.62")
    assert Q("1.62")*(Q("2.01")*Q("0.18"))**4 < Q("0.028")
    assert Q("0.01")**6 < Q("0.052")*P**4
    assert exp_bounds(-Q("3.843"))[1] < Q("0.83")*P
    assert Q("0.83")**16 < Q("0.052")
    assert Q("0.052")*P**4 < Q("0.001")**2
    assert Q("0.028")*P**4 < Q("0.001")
    assert 1-((1-2*Q("0.001"))/(1+Q("0.001")))**2 < Q("0.01")
    assert 1-2*Q("0.001")-Q("0.01") >= Q("0.9")
    assert (2*Q("0.028")+Q("0.052"))/Q("0.9") < Q("0.18")
    lp = log_bounds(1/P)[0]
    assert lp > Q("3.649658740")
    assert Q("3.649658740")/64 > Q("0.057025")
    assert Q("3.649658740")/36 > Q("0.101379")
    print("Tube inequalities passed; lower log(1/p), /64, /36:",
          *(decimal(lp/k, 12, floor) for k in (1, 64, 36)))


def conditions(radii, mu, length):
    r = [radii[n] for n in (length//2, length, 2*length)]
    bounds = [Q("0.0284"), Q("0.01"), Q("0.005")]
    return r, [mu*length >= Q("2.562"), *(a <= b for a, b in zip(r, bounds))]


def compare_ladders():
    print("Comparison at identical seed ceilings (only outputs read):")
    cache = {}
    for filename in ("ladder.out", "ladder_n1810.out"):
        print(filename)
        blocks = (ROOT / "tension-to-2" / filename).read_text().split("=== seed e(3) <= ")[1:]
        assert len(blocks) == 11
        for block in blocks:
            seed = Q(block.split()[0])
            if seed not in cache:
                radii, (finite, _), tail = spectral(seed)
                cache[seed] = radii, min(finite, tail)
            radii, mu = cache[seed]
            flags = re.findall(r"^TUBE L=\s*[68]: (.*)$", block, re.M)
            assert len(flags) == 2
            for length, line in zip((6, 8), flags):
                _, checks = conditions(radii, mu, length)
                assert checks == [value == "True" for value in re.findall(r"True|False", line)]
            printed = re.search(r"^gap mu >= ([\d.]+)", block, re.M)[1]
            row = re.search(r"^rho_n \(upper\): (.*)$", block, re.M)[1]
            for n, cap in re.findall(r"(\d+):([\d.]+)", row):
                assert radii[int(n)] <= Q(cap), (seed, n, cap)
            assert Q(printed) <= mu
            label = block.splitlines()[0].split("  ", 1)[1]
            print(f"  {label} mu >= {decimal(mu, 12, floor)} (ladder {printed}); "
                  "printed radii enclose our bounds and all eight flags agree")


def main():
    tube_checks()
    paper = (ROOT / "paper-new-2026-v2/paper.tex").read_text()
    rows = re.findall(r"^\$\[([\d.,]+)\]\$ & \$[\d.]+\$ & \$[\d.]+\$ & \$([\d.]+)\$ &", paper, re.M)
    assert len(rows) == 10
    threshold = log_bounds(exp_d(Q("0.0284")))
    print("rho3 seed threshold:",
          decimal(threshold[0], 12, floor), decimal(threshold[1], 12, ceil))
    print("Tubes report mu*L from below, then radii at L/2, L, 2L from above.")
    for cell, seed in [*rows, ("beta=2", "0.055112")]:
        radii, (finite, n), tail = spectral(Q(seed))
        mu = min(finite, tail)
        print(f"{cell} x={seed} mu>={decimal(mu, 12, floor)} "
              f"(finite n={n}: {decimal(finite, 12, floor)}, "
              f"tail: {decimal(tail, 12, floor)})")
        for L in (6, 8):
            r, checks = conditions(radii, mu, L)
            print(f"  L={L} {decimal(mu*L, 12, floor)}",
                  *(decimal(a, 12, ceil) for a in r),
                  " ".join("OK" if ok else "FAIL" for ok in checks))
        print("  radii n=3..50 upper:", *(decimal(r, 18, ceil) for r in radii.values()))
    for seed in ("0.055111183994", "0.055112"):
        r = lower_radii(Q(seed), 12)
        print(f"Exact recursion lower radii 3, 6, 12 for x={seed}:",
              *(decimal(r[n], 12, floor) for n in (3, 6, 12)))
    for seed in ("0.05519", "0.05520", decimal(threshold[0], 12, floor)):
        r, (finite, _), tail = spectral(Q(seed))
        mu = min(finite, tail)
        _, checks = conditions(r, mu, 6)
        print(f"L=6, x={seed}: mu*L >= {decimal(6*mu, 12, floor)}, checks {checks}")
    elementary = log_bounds(1/(Q("12.9")*Q("0.061199")))[0]/18
    print("Sussman-Alpöge Prop. 18.7 conditional exponent >", decimal(elementary, 12, floor))
    bh = elementary + Q("0.835")/18
    print("BH(b) conditional exponent at the uniform ceiling >", decimal(bh, 12, floor))
    compare_ladders()


if __name__ == "__main__":
    main()
