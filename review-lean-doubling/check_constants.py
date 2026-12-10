"""Exact rational enclosures for RLN2, independent of the Lean bounds."""

from fractions import Fraction as Q
from math import floor, ceil

TERMS = 20
GRID = 10**15


def outward(lo, hi):
    return Q(floor(lo * GRID), GRID), Q(ceil(hi * GRID), GRID)


def exp_minus_one(u):
    # After the first omitted term, successive terms have ratio <= u/(TERMS+2).
    assert 0 <= u < 1
    total, term = Q(0), Q(1)
    for k in range(1, TERMS + 1):
        term *= u / k
        total += term
    tail = (term * u / (TERMS + 1)) / (1 - u / (TERMS + 2))
    return outward(total, total + tail)


def log_gt_one(x):
    # log(x) = 2 atanh((x-1)/(x+1)); bound the unused denominators by 2*TERMS+1.
    assert x >= 1
    y = (x - 1) / (x + 1)
    total = sum(2 * y ** (2 * j + 1) / (2 * j + 1) for j in range(TERMS))
    tail = 2 * y ** (2 * TERMS + 1) / ((2 * TERMS + 1) * (1 - y * y))
    return outward(total, total + tail)


def f_bounds(u_lo, u_hi):
    exp_lo = exp_minus_one(u_lo)[0]
    exp_hi = exp_minus_one(u_hi)[1]
    w_lo, w_hi = exp_lo**2 / 2, exp_hi**2 / 2
    assert 0 <= w_lo <= w_hi < 1
    return log_gt_one(1 / (1 - w_lo))[0], log_gt_one(1 / (1 - w_hi))[1]


def h_bounds(e):
    a_lo, a_hi = f_bounds(e, e)
    b_lo, b_hi = f_bounds(2 * e + a_lo, 2 * e + a_hi)
    d_lo, d_hi = f_bounds(4 * e + 2 * a_lo + b_lo, 4 * e + 2 * a_hi + b_hi)
    return 4 * a_lo + 2 * b_lo + d_lo, 4 * a_hi + 2 * b_hi + d_hi


def decimal(scaled_value):
    sign = "-" if scaled_value < 0 else ""
    whole, digits = divmod(abs(scaled_value), GRID)
    return f"{sign}{whole}.{digits:015d}"


def show(label, bounds):
    lo, hi = bounds
    print(f"{label} ∈ [{decimal(floor(lo * GRID))}, {decimal(ceil(hi * GRID))}]")


def main():
    e = Q("0.031")
    h031 = h_bounds(e)
    target = 16 * e**2
    h050 = h_bounds(Q("0.050"))
    improved = log_gt_one(Q(125, 62))
    ordinary = tuple(v / 2 for v in log_gt_one(Q(500, 147)))
    assert h031[1] < target
    assert h050[0] > Q("0.04")
    assert improved[0] > Q("0.701") > ordinary[1] > ordinary[0] > Q("0.612")
    assert improved[0] / 4 > Q("0.175") > ordinary[1] / 4 > ordinary[0] / 4 > Q("0.153")
    show("H(0.031)", h031)
    show("16*0.031^2 - H(0.031)", (target - h031[1], target - h031[0]))
    show("log(125/62)", improved)
    show("log(500/147)/2", ordinary)
    show("Improved at n0=4", tuple(v / 4 for v in improved))
    show("Ordinary at n0=4", tuple(v / 4 for v in ordinary))
    show("H(0.050)", h050)
    show("H(0.050) - 0.04", tuple(v - Q("0.04") for v in h050))


if __name__ == "__main__":
    main()
