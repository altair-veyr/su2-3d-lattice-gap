"""Reproduce the bounds with exact rational arithmetic and explicit series tails."""

from fractions import Fraction


def expm1_bounds(x, terms=12):
    """Bound exp(x)-1 using the positive Taylor series and a geometric tail."""
    assert 0 <= x < 1 and terms >= 1
    term = x
    total = term
    for k in range(2, terms + 1):
        term = term * x / k
        total += term
    tail = term * x / (terms + 1) / (1 - x / (terms + 2))
    return total, total + tail


def log_near_one(x, terms=20):
    """Bound log(x) for 1 <= x <= 2 using the atanh series."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    total = 2 * sum(z**(2*k + 1) / (2*k + 1) for k in range(terms))
    tail = 2 * z**(2*terms + 1) / ((2*terms + 1) * (1 - z*z))
    return total, total + tail


def log_bounds(x):
    assert x >= 1
    scale = 0
    while x > 2:
        x /= 2
        scale += 1
    lo, hi = log_near_one(x)
    log2_lo, log2_hi = log_near_one(Fraction(2))
    return lo + scale * log2_lo, hi + scale * log2_hi


def check_interval(label, bounds, lower, upper):
    lo, hi = bounds
    assert Fraction(lower) < lo <= hi < Fraction(upper), label
    print(f"{label} in [{lower}, {upper}]")


def gap_constants(epsilon):
    lo, hi = expm1_bounds(epsilon)
    purity = log_bounds(1 / hi)[0], log_bounds(1 / lo)[1]
    g_lo, g_hi = lo / (2 - lo*lo), hi / (2 - hi*hi)
    sharp = log_bounds(1 / g_hi)[0], log_bounds(1 / g_lo)[1]
    gain = log_bounds(2 - hi*hi)[0], log_bounds(2 - lo*lo)[1]
    return purity, sharp, gain


def f_upper(x):
    _, u = expm1_bounds(x)
    assert u*u < 2
    return log_bounds(1 / (1 - u*u/2))[1]


def main():
    e = Fraction("0.031")
    for e_text, ranges in (
        ("0.031", (("3.458228", "3.458229"), ("4.150879", "4.150880"),
                   ("0.692651", "0.692652"))),
        ("0.050", (("2.970628", "2.970629"), ("3.662460", "3.662461"),
                   ("0.691831", "0.691832"))),
    ):
        for label, bounds, endpoints in zip(
            ("purity", "gSharp", "gain"), gap_constants(Fraction(e_text)), ranges
        ):
            check_interval(f"{e_text} {label}", bounds, *endpoints)

    check_interval("log(2)", log_bounds(Fraction(2)), "0.693147", "0.693148")
    check_interval("log(1/0.496)", log_bounds(1 / Fraction("0.496")),
                   "0.701179", "0.701180")
    c = Fraction(147, 5)
    column = (
        log_bounds(1 / (c * Fraction("0.010128943967"))),
        log_bounds(Fraction(500, 147)),
        log_bounds(Fraction(500, 147)),
    )
    for k, (bounds, scale, lo, hi) in enumerate(zip(
        column, (4, 8, 16),
        ("0.302840", "0.153021", "0.076510"),
        ("0.302841", "0.153022", "0.076511"),
    ), start=1):
        check_interval(f"ordinary column row {k}", tuple(v / scale for v in bounds), lo, hi)
    check_interval("ordinary 0.031 row times n0", tuple(v / 2 for v in column[1]),
                   "0.612087", "0.612088")

    # Round up between evaluations to keep the rational denominators small.
    a, b, d = map(Fraction, ("0.000496", "0.002082", "0.009224"))
    assert f_upper(e) <= a
    assert f_upper(2*e + a) <= b
    assert f_upper(4*e + 2*a + b) <= d
    assert 4*a + 2*b + d < 16*e*e
    print(f"tight map at 0.031: upper {4*a + 2*b + d} < {16*e*e}")


if __name__ == "__main__":
    main()
