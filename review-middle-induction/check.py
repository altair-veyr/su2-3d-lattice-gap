"""Reproduce the two outputs and audit selected bounds independently."""
import os
import subprocess
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")


def replay(source, reference, output):
    result = subprocess.check_output(
        [sys.executable, "-B", source], cwd=ROOT, env=ENV
    )
    (HERE / output).write_bytes(result)
    if result != (ROOT / reference).read_bytes():
        raise ValueError(f"{output} differs from {reference}")
    print(f"{output}: byte-identical to {reference}")


def exp_bounds(x):
    term = total = Q(1)
    for k in range(1, 150):
        term *= Q(x, k)
        total += term
    tail = term * Q(x, 150) / (1 - Q(x, 151))
    return total, total + tail


def log_unit_bounds(x):
    """Bounds for log(x), for 1 <= x <= 2."""
    z = (x - 1) / (x + 1)
    term = z
    total = Q(0)
    for k in range(48):
        total += 2 * term / (2 * k + 1)
        term *= z * z
    return total, total + 2 * term / (97 * (1 - z * z))


LN2 = log_unit_bounds(Q(2))


def log_bounds(x):
    x = Q(x)
    k = 0
    while x > 2:
        x /= 2
        k += 1
    lo, hi = log_unit_bounds(x)
    return lo + k * LN2[0], hi + k * LN2[1]


LN10 = log_bounds(10)


def log10_bounds(x):
    lo, hi = log_bounds(x)
    return lo / LN10[1], hi / LN10[0]


def scale_bounds(interval, factor):
    return tuple(factor * end for end in interval)


def show(label, interval, digits=6):
    lo, hi = scale_bounds(interval, 10**digits)
    lo = lo.__floor__()
    hi = hi.__ceil__()

    def fixed(n):
        whole, frac = divmod(n, 10**digits)
        return f"{whole}.{frac:0{digits}d}" if digits else str(whole)

    print(f"{label}: [{fixed(lo)}, {fixed(hi)}]")


def margin_check(block, cutoff):
    """Verify the first crossing of the BM(7) margin floor."""
    unit = 2**64
    lo, hi = 0, unit
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if block * mid**10 <= unit**10:
            lo = mid
        else:
            hi = mid
    qlo, qhi = Q(lo, unit), Q(hi, unit)

    def power_bounds(n):
        root = isqrt(n * unit**2)
        return Q(n*n*root, unit), Q(n*n*(root+1), unit)

    stop = 220
    slo, shi = Q(0), Q(0)
    for j in range(stop + 1):
        a, b = power_bounds(j + 1)
        slo += a * qlo**j
        shi += b * qhi**j
    # From the first omitted term onward the term ratio decreases.
    ratio = qhi * Q(stop + 3, stop + 2)**3
    assert ratio < 1
    shi += power_bounds(stop + 2)[1] * qhi**(stop + 1) / (1 - ratio)
    target = Q("0.069") / (8 * block**3 * 48)
    for k in (1, cutoff - 1):
        assert slo * power_bounds(k)[0] * qlo**k > target
    # The function k^(5/2) q^k has concave logarithm on k > 0.
    assert shi * power_bounds(cutoff)[1] * qhi**cutoff < target
    print(f"L={block}: first eligible depth from eta floor = {cutoff}")
    a, b = log10_bounds(block)
    c, d = log10_bounds(2)
    show("log10 small cube side floor", ((cutoff + 1)*a+c, (cutoff + 1)*b+d))


def main():
    replay("middle-gap-map/gapmap.py", "middle-gap-map/gapmap.txt", "gapmap-rerun.txt")
    replay("induction-rule/rule_toys.py", "induction-rule/out_rule_toys.txt",
           "rule-toys-rerun.txt")

    print("\nExact rational enclosures (conditional on the draft floors):")
    baseline = scale_bounds(exp_bounds(24), 48 * 4096**2)
    extended = scale_bounds(baseline, 2)
    show("L floor BM(7)", baseline)
    show("L floor extended", extended)
    show("log10 gamma^-2 floor (counterfactual L=13)",
         scale_bounds(log10_bounds(26), 1602))
    ladder = []
    for label, floor_bound in [("BM(7)", baseline), ("extended floor alone", extended)]:
        lo, hi = floor_bound
        assert lo.__floor__() == hi.__floor__()
        odd = lo.__floor__() + 1
        odd += (odd % 2 == 0)
        print(f"first odd integer above {label}: {odd}")
        g = scale_bounds(log10_bounds(2 * odd), 1602)
        show(f"log10 gamma^-2 floor ({label})", g)
        ladder.append(g)

    g = ladder[0]
    endpoint = log10_bounds(Q("1.81"))
    show("log10 ratio to beta=1.81 (BM(7) D floor)", (g[0]-endpoint[1], g[1]-endpoint[0]))
    alt = Q("2048.9")
    alt_floor = (alt + 2 / LN10[1], alt + 2 / LN10[0])
    show("alt floor: log10 beta", alt_floor)
    show("alt floor: log10 ratio to beta=1.81",
         (alt_floor[0]-endpoint[1], alt_floor[1]-endpoint[0]))

    exp16 = exp_bounds(16)
    for label, factor in [("BM(2)", 9 * 4096), ("BM(3)", 163840)]:
        depth = (factor * exp16[0] / LN10[1], factor * exp16[1] / LN10[0])
        show(f"{label} floor: log10 L^(K-z)", depth)
        show(f"{label} floor: log10 beta", (depth[0] + g[0], depth[1] + g[1]))
    for side in (3, 4):
        show(f"BN(1) sufficient beta ceiling at l={side}", (Q("0.069")/(24*side**3),)*2, 10)
    show("trap slack", (Q("0.05") - Q("0.0271906"),)*2, 7)
    for block, cutoff in [(13, 136), (33, 103), (101, 83), (10001, 53),
                          (21331858733892671083, 34), (42663717467785342165, 34)]:
        margin_check(block, cutoff)


if __name__ == "__main__":
    main()
