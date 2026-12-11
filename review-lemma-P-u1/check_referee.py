#!/usr/bin/env python3
"""Independent rational bounds and direct enumeration of the dual Z2 cycles."""
from fractions import Fraction as F
from itertools import product


def outward(x, places, upper):
    scale = 10**places
    if upper:
        return F(-((-x.numerator * scale) // x.denominator), scale)
    return F((x.numerator * scale) // x.denominator, scale)


def show(label, bound, places=9, upper=True):
    rounded = outward(bound, places, upper)
    # Format the exact scaled integer, without a conversion to binary float.
    digits = str(int(rounded * 10**places)).zfill(places + 1)
    print(f"{label} {'<=' if upper else '>='} {digits[:-places]}.{digits[-places:]}")


def exp_bounds(x):
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1 / hi, 1 / lo
    total = term = F(1)
    k = 0
    while True:
        k += 1
        term *= x / k
        ratio = x / (k + 1)
        if ratio < 1 and term / (1 - ratio) < F(1, 10**42):
            return outward(total, 40, False), outward(total + term / (1 - ratio), 40, True)
        total += term


def cosh_minus_one_bounds(x):
    lo, hi = exp_bounds(x)
    assert x >= 0
    return (lo - 1)**2 / (2 * lo), (hi - 1)**2 / (2 * hi)


def theta_increment(q):
    # From m=2 onward, successive m^2 differ by at least 5.
    return 2 * (q + q**4 / (1 - q**5))


def budget_villain(size):
    a, b, c = [theta_increment(exp_bounds(-tau / 2)[1])
               for tau in (size, 2 * size, size / 2)]
    def log_upper(t):
        return t - t*t / 2 + t**3 / 3
    return 20 * log_upper(a) + 4 * (log_upper(b) + log_upper(c))


def budget_wilson(size, b, trials):
    tails = []
    for tau, trial in zip((size, 2 * size, size / 2), trials):
        s = F(trial)
        alpha = outward(b*b * cosh_minus_one_bounds(s / b)[1], 30, True)
        assert 0 < alpha < s
        tails.append((exp_bounds(alpha * tau)[1] - 1) /
                     cosh_minus_one_bounds(s * tau)[0])
    a, b, c = tails
    def neg_log_upper(d):
        assert 0 <= d < 1
        return d + d*d / (2 * (1 - d))
    return 10 * neg_log_upper(2 * a) + 4 * neg_log_upper(b + c)


def check_u1():
    budget = budget_villain(F("20.74"))
    assert budget < F("0.0459")
    show("Villain U budget at size 20.74", budget)
    for b, size, trials in (
        (1, "22.20", ("0.88130", "0.88137", "0.87368")),
        (2, "21.16", ("0.96238", "0.96242", "0.95601")),
        (4, "20.86", ("0.98983", "0.98987", "0.98386")),
        (16, "20.76", ("0.99932", "0.99935", "0.99348")),
    ):
        budget = budget_wilson(F(size), b, trials)
        assert budget < F("0.0459")
        show(f"Wilson U budget at size {size}, beta*n >= {b}", budget)

    # The ratio increases with q while N=g-4q<1, as shown in the report.
    q = F(3, 8)
    assert (1 + theta_increment(q))**2 - 1 - 4*q < 1
    assert exp_bounds(F(-1))[1] < q
    for size, limit in ((2, "1.146"), (4, "1.086"), (8, "1.018"), (14, "1.001")):
        lo, hi = exp_bounds(F(-size, 2))
        g = (1 + theta_increment(hi))**2 - 1
        bound = g / (1 + g) * (1 + 1 / (4 * lo))
        assert bound < F(limit)
        show(f"Villain P C at size >= {size}", bound)

    s = F("0.98986")
    # Using this trial instead of evaluating asinh(1/4) maximizes nothing.
    rho_lower = s - 16 * cosh_minus_one_bounds(s / 4)[1]
    assert rho_lower > F("0.4974")
    show("Wilson P rho using a rational trial", rho_lower, 10, upper=False)
    for size, limit in ((4, "1.609"), (8, "1.076"), (14, "1.004")):
        e_s = exp_bounds(-s * size)[1]
        e_rho = exp_bounds(-F("0.4974") * size)[1]
        bound = (1 + 4 * e_rho) / (1 - 2 * e_s)
        assert bound < F(limit)
        show(f"Wilson P C at size >= {size}, kappa <= 0.4974/n0", bound)

    pi_lower = F("3.14159")
    # Machin's identity and opposite alternating truncations at 1/5, 1/239.
    def atan_partial(inv, terms):
        return sum(F((-1)**k, (2*k + 1) * inv**(2*k + 1)) for k in range(terms))
    assert 16 * atan_partial(5, 6) - 4 * atan_partial(239, 5) > pi_lower
    for size, multiple, beta in ((14, 1, "11.1"), (14, 4, "12.1"),
                                (26, 1, "12.4"), (26, 4, "13.4")):
        beta = F(beta)
        rate = pi_lower**2 / 6
        assert rate * beta > 3  # beta^3 * exp(-rate * beta) decreases
        q = exp_bounds(-rate * beta)[1]
        # All positive-charge terms, using m^2 >= 1 + 3(m-1).
        vs = outward(multiple * (size * beta)**3 * 2*q / (1 - q**3), 30, True)
        eps = vs**2 / 2 * exp_bounds(vs)[1]
        bound = 1 / (1 - 2*eps)
        assert eps < F(1, 2) and bound < F("1.01")
        show(f"Villain P_UV C at size {size}, V/(size*beta)^3={multiple}, beta >= {float(beta):.1f}", bound)


def cycle_counts_on_two_cube():
    vertices = list(product(range(2), repeat=3))
    edges = []
    adjacency = [[] for _ in vertices]
    seams = [0, 0, 0]
    for u, vertex in enumerate(vertices):
        for axis in range(3):
            neighbor = list(vertex)
            neighbor[axis] ^= 1
            v = vertices.index(tuple(neighbor))
            bit = 1 << len(edges)
            edges.append((u, v))
            adjacency[u].append((v, bit))
            adjacency[v].append((u, bit))
            if vertex[axis] == 1:
                seams[axis] |= bit
    paths = {0: 0}
    tree = 0
    queue = [0]
    for u in queue:
        for v, bit in adjacency[u]:
            if v not in paths:
                paths[v] = paths[u] ^ bit
                tree |= bit
                queue.append(v)
    cycles = [0]
    for i, (u, v) in enumerate(edges):
        bit = 1 << i
        if not (tree & bit):
            generator = paths[u] ^ paths[v] ^ bit
            cycles += [cycle ^ generator for cycle in cycles]
    counts = [[0] * (len(edges) + 1) for _ in range(8)]
    for cycle in cycles:
        cls = sum(((cycle & seam).bit_count() % 2) << axis
                  for axis, seam in enumerate(seams))
        counts[cls][cycle.bit_count()] += 1
    assert len(cycles) == 2**17
    return counts


def check_z2():
    counts = cycle_counts_on_two_cube()
    q_lo, q_hi = exp_bounds(F(-2))  # n=2, size=8, K=1
    def weight(cls, q):
        return sum(count * q**m for m, count in enumerate(counts[cls]))
    num_lo, num_hi = [sum(weight(cls, q) for cls in (1, 2, 3)) for q in (q_lo, q_hi)]
    lo = F(3, 4) - num_hi / (4 * weight(0, q_lo))
    hi = F(3, 4) - num_lo / (4 * weight(0, q_hi))
    assert F("0.7079") < lo < hi < F("0.7081")
    show("Z2 direct cycle sum, n=2, size=8, 1-p0", lo, 12, upper=False)
    show("Z2 direct cycle sum, n=2, size=8, 1-p0", hi, 12)
    # Peierls minimum size in the same data row.
    x = 5 * exp_bounds(F(-4))[1]
    lo = 1 - F(6 * 4**3, 25) * x**4 / (1 - x)
    assert lo > F("0.9988")
    show("Z2 Peierls, n=4, size=8, nonzero twist deficit", lo, 9, upper=False)


if __name__ == "__main__":
    print("Exact rational arithmetic with explicit exponential tails.")
    check_u1()
    check_z2()
