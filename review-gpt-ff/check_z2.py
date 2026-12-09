#!/usr/bin/env python3
"""Independent Z2 surface enumeration and rational checks for FF."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
from math import comb


@cache
def geometry(sides):
    sites = list(product(*(range(n) for n in sides)))
    index = {x: i for i, x in enumerate(sites)}

    def shift(x, axis):
        y = list(x)
        y[axis] = (y[axis] + 1) % sides[axis]
        return tuple(y)

    edges = [
        (index[x], index[shift(x, axis)], axis, x[axis] == sides[axis] - 1)
        for x in sites for axis in range(3)
    ]
    return sites, index, shift, edges


def parity(value):
    return value.bit_count() % 2


@cache
def surface_weights(sides, u):
    sites, _, _, edges = geometry(sides)
    assert len(sites) <= 16
    edge_count = len(edges)
    monomials = [
        u.numerator**degree * u.denominator**(edge_count - degree)
        for degree in range(edge_count + 1)
    ]
    weights = []
    for flux in range(8):
        total = 0
        for field in range(0, 1 << len(sites), 2):
            degree = sum(
                ((field >> tail) ^ (field >> head) ^
                 ((flux >> axis) if seam else 0)) & 1
                for tail, head, axis, seam in edges
            )
            total += monomials[degree]
        weights.append(Q(total, u.denominator**edge_count))
    return tuple(weights)


@cache
def internal_edge_bound(dimension, count):
    if dimension == 0:
        return 0
    half = 1 << (dimension - 1)
    return max(
        internal_edge_bound(dimension - 1, left)
        + internal_edge_bound(dimension - 1, count - left)
        + min(left, count - left)
        for left in range(max(0, count - half), min(half, count) + 1)
    )


def ordinary_large_interval(u):
    # C4 x C4 x C4 is the 6-dimensional hypercube.
    sites, _, _, edges = geometry((4, 4, 4))
    graph = [set() for _ in sites]
    for tail, head, _, _ in edges:
        graph[tail].add(head)
        graph[head].add(tail)

    lower = Q(1)
    for count in range(1, 4):
        for subset in combinations(range(len(sites)), count):
            internal = sum(b in graph[a] for a, b in combinations(subset, 2))
            lower += u**(6 * count - 2 * internal)
    cut_tail = sum(
        comb(64, count) * u**(6 * count - 2 * internal_edge_bound(6, count))
        for count in range(4, 33)
    )
    # Each frustrated direction has 16 disjoint length-4 lines.
    flux_tail = Q(7, 2) * (8*u + 8*u**3)**16
    return lower, lower + cut_tail + flux_tail


def reduced_twists(weights):
    return tuple(
        sum((-1)**parity(flux & twist) * weight
            for flux, weight in enumerate(weights))
        for twist in range(8)
    )


def direct_links(sides, u, columns):
    sites, index, shift, _ = geometry(sides)
    edge_count = 3 * len(sites)
    plaquettes = []
    for x in sites:
        for normal in range(3):
            j, k = [axis for axis in range(3) if axis != normal]
            links = [(x, j), (shift(x, j), k), (shift(x, k), j), (x, k)]
            mask = 0
            for y, axis in links:
                mask ^= 1 << (3 * index[y] + axis)
            twisted = (x[j], x[k]) == columns[normal]
            plaquettes.append((mask, (1 << normal) if twisted else 0))

    # Each reduced plaquette factor is 1 + u times its effective sign.
    factors = [
        (u.denominator - u.numerator)**degree
        * (u.denominator + u.numerator)**(edge_count - degree)
        for degree in range(edge_count + 1)
    ]
    totals = [0] * 8
    for links in range(1 << edge_count):
        signs = [(parity(links & mask), bit) for mask, bit in plaquettes]
        for twist in range(8):
            totals[twist] += factors[
                sum(sign ^ bool(twist & bit) for sign, bit in signs)
            ]
    return tuple(Q(total, (1 << edge_count) * u.denominator**edge_count)
                 for total in totals)


def double(sides, axis):
    return tuple(n * (2 if i == axis else 1) for i, n in enumerate(sides))


def log_bounds(value, decimals=16):
    """Directed decimals via rational division and the positive atanh series."""
    precision = 10**18
    scaled = value.numerator * precision
    lower = scaled // value.denominator
    upper = -(-scaled // value.denominator)
    assert precision <= lower <= upper <= 2 * precision

    def series(endpoint, with_tail):
        t = Q(endpoint - precision, endpoint + precision)
        terms = 20
        total = 2 * sum(t**(2*k + 1) / (2*k + 1) for k in range(terms))
        if with_tail:
            total += 2 * t**(2*terms + 1) / ((2*terms + 1) * (1 - t*t))
        return total

    unit = 10**decimals
    lo = unit * series(lower, False)
    hi = unit * series(upper, True)

    def format_grid(integer):
        return f"{integer // unit}.{integer % unit:0{decimals}d}"

    return format_grid(lo.numerator // lo.denominator), format_grid(
        -(-hi.numerator // hi.denominator)
    )


def verify_ff(u):
    def weights(sides):
        return surface_weights(sides, u)

    def rho(sides, axis):
        w = weights(sides)
        return w[1 << axis] / w[0]

    def defect(sides, axis):
        return weights(sides)[0]**2 / weights(double(sides, axis))[0]

    def quad(exp_defect, weight):
        v = max(Q(0), (1 + weight**2) * exp_defect - 1)
        if v >= 1:
            raise ValueError("outside quadrature domain")
        return 1 / (1 - v**2)

    def grow(weight, exp_defect):
        return min(Q(1), 2 * weight**2 * exp_defect)

    cube = (1, 1, 1)
    bar = (2, 1, 1)
    slab = (2, 2, 1)
    seed = (2, 2, 2)
    x, y, z = (defect(box, i) for i, box in enumerate((cube, bar, slab)))
    r0, r1, r2 = (rho(box, i) for i, box in enumerate((cube, bar, slab)))
    r3, r4 = rho(slab, 0), rho(bar, 0)

    ordinary = sum(weights(seed))
    assert all(0 < part <= ordinary for part in reduced_twists(weights(seed)))
    large_lo, large_hi = ordinary_large_interval(u)
    exact_lo, exact_hi = ordinary**8 / large_hi, ordinary**8 / large_lo
    assert defect((1, 2, 2), 0) == z
    gx, gy = quad(x, r0), quad(y, r1)
    odd_short = grow(r2, gy)
    odd_long = grow(r3, gy)
    cross = quad(y**2 * gy * (1 + r4**2)**2, grow(r1, gx))
    final_weight = grow(odd_short, cross)
    correction = (ordinary / weights(seed)[0])**8

    a = quad(z, r2)
    bridge = z**2 * a * (1 + r3**2)**2
    assert defect((4, 2, 1), 2) <= bridge
    b = quad(bridge, odd_short)
    c = quad(bridge**2 * b * (1 + odd_long**2)**2, final_weight)

    a_wide = quad(x**4 * y**2 * z * (1 + r0**2)**4 * (1 + r1**2)**2, r2)
    b_wide = quad(y**4 * z**2 * a_wide * (1 + r1**2)**4 * (1 + r3**2)**2,
                  odd_short)
    c_wide = quad(z**4 * a_wide**2 * b_wide * (1 + r3**2)**4 * (1 + odd_long**2)**2,
                  final_weight)

    assert defect(seed, 0) <= a
    tight = a**4 * b**2 * c * correction
    wide = a_wide**4 * b_wide**2 * c_wide * correction
    assert 1 <= exact_lo <= exact_hi < tight <= wide
    return (log_bounds(exact_lo)[0], log_bounds(exact_hi)[1]), log_bounds(tight), log_bounds(wide)


def verify_twist_direction():
    u = Q(1, 10)
    sides = (2, 2, 2)

    def odd_probability(weights, axis):
        return sum(weight for flux, weight in enumerate(weights)
                   if flux & (1 << axis)) / sum(weights)

    initial = surface_weights(sides, u)
    q = odd_probability(initial, 0)
    for axis in range(3):
        final = surface_weights(double(sides, axis), u)
        exp_defect = sum(initial)**2 / sum(final)
        q_new = odd_probability(final, 0)
        if axis == 0:
            assert q_new > exp_defect * q**2
            print("u=1/10: violazione magnetica, q_new/(exp(d)*q^2) in",
                  decimal_bounds(q_new / (exp_defect * q**2), places=4))
        else:
            assert q_new <= exp_defect * q**2
            assert 1 - exp_defect * (1 - q)**2 <= q_new
            assert 1 / exp_defect <= (1 - q)**2 + q**2


def decimal_bounds(value, places):
    unit = 10**places
    scaled = value.numerator * unit
    low = scaled // value.denominator
    high = -(-scaled // value.denominator)
    return tuple(f"{x // unit}.{x % unit:0{places}d}" for x in (low, high))


def verify_ordinary_thresholds():
    def exp_upper(x):
        term = total = Q(1)
        for k in range(1, 13):
            term *= x / k
            total += term
        ratio = x / 13
        assert 0 <= ratio < 1
        return total + term * ratio / (1 - ratio)

    def ordinary_quad(s):
        w = (exp_upper(s) - 1)**2 / 2
        upper = w / (1 - w)
        return Q(-(-(upper.numerator * 10**9) // upper.denominator), 10**9)

    for threshold, iterations in ((Q(31, 1000), 1), (Q(1, 20), 2)):
        for vertex, weight in enumerate((4, 2, 1)):
            x, y, z = (threshold / weight if i == vertex else Q(0) for i in range(3))
            for _ in range(iterations):
                assert 4*x + 2*y + z <= threshold
                a = ordinary_quad(4*x + 2*y + z)
                b = ordinary_quad(4*y + 2*z + a)
                c = ordinary_quad(4*z + 2*a + b)
                x, y, z = a, b, c
            assert max(x, y, z) < Q(1, 100)

    x = Q(1, 97)
    delta_upper = x - x*x/2 + x**3/3
    assert Q(147, 5) * delta_upper * exp_upper(Q(11988, 10000)) < 1
    assert exp_upper(Q(1224, 1000)) < Q(500, 147)


def main():
    u = Q(1, 10)
    sides = (1, 2, 2)
    expected = reduced_twists(surface_weights(sides, u))
    for columns in (((0, 0), (0, 0), (0, 0)),
                    ((1, 1), (0, 1), (0, 1))):
        assert direct_links(sides, u, columns) == expected

    # Permute both the shape and the flux character on an anisotropic torus.
    sides = (1, 2, 3)
    for permutation in permutations(range(3)):
        moved = tuple(sides[i] for i in permutation)
        for flux, value in enumerate(surface_weights(sides, u)):
            new_flux = sum(((flux >> i) & 1) << j for j, i in enumerate(permutation))
            assert surface_weights(moved, u)[new_flux] == value

    verify_twist_direction()
    verify_ordinary_thresholds()

    for u in (Q(1, 200), Q(1, 100), Q(1, 40), Q(1, 20)):
        exact, tight, wide = verify_ff(u)
        print(f"u={u}: Delta esatto in {exact}, FF stretta <= {tight[1]}, "
              f"FF originale <= {wide[1]}")


if __name__ == "__main__":
    main()
