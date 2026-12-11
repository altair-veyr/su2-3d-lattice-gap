"""Exact finite checks for the UVT review."""
from fractions import Fraction
from itertools import combinations, product

import numpy as np


SIDE = 3
SITES = list(product(range(SIDE), repeat=3))
INDEX = {x: j for j, x in enumerate(SITES)}
# i sigma_1 and i sigma_2 in real 2x2 blocks for Gaussian integers.
I = np.eye(2, dtype=np.int64)
J = np.array([[0, -1], [1, 0]], dtype=np.int64)
ONE = np.eye(4, dtype=np.int64)
U1 = np.block([[0 * I, -I], [I, 0 * I]])
U2 = np.block([[0 * I, -J], [-J, 0 * I]])
AD = [np.diag(signs) for signs in [(1, 1, 1), (1, -1, -1), (-1, 1, -1)]]


def shift(x, axis):
    return tuple((v + (j == axis)) % SIDE for j, v in enumerate(x))


def link(x, axis, labels):
    return labels[axis] if x[axis] == SIDE - 1 else 0


def check_flat(labels):
    reps = [ONE, U1, U2]
    negative = []
    for x in SITES:
        for i, j in combinations(range(3), 2):
            plaquette = (
                reps[link(x, i, labels)] @ reps[link(shift(x, i), j, labels)]
                @ reps[link(shift(x, j), i, labels)].T @ reps[link(x, j, labels)].T
            )
            on_stack = (
                labels[i] * labels[j] == 2 and x[i] == x[j] == SIDE - 1
            )
            sign = 1 - 2 * on_stack
            assert np.array_equal(plaquette, sign * ONE)
            if on_stack:
                negative.append((x, (i, j)))
    print(f"labels={labels}: negative plaquettes={negative}; signed action=0")


def trace_powers(labels):
    size = 3 * len(SITES)
    adjacency = np.zeros((size, size), dtype=np.int64)
    for x in SITES:
        row = slice(3 * INDEX[x], 3 * INDEX[x] + 3)
        for axis in range(3):
            y = INDEX[shift(x, axis)]
            col = slice(3 * y, 3 * y + 3)
            transport = AD[link(x, axis, labels)]
            adjacency[row, col] += transport
            adjacency[col, row] += transport.T
    power = np.eye(size, dtype=np.int64)
    traces = []
    for _ in range(SIDE + 1):
        traces.append(int(np.trace(power)))
        power = power @ adjacency
    return traces


def main():
    # Up through A^4 each row has absolute sum <= 6^4.
    print("Exact integer/rational checks; torus 3^3")
    for labels in [(0, 0, 0), (1, 2, 0), (1, 1, 2)]:
        check_flat(labels)
    plain = trace_powers((0, 0, 0))
    twisted = trace_powers((1, 2, 0))
    assert plain[:SIDE] == twisted[:SIDE]
    assert plain[SIDE] != twisted[SIDE]
    print(f"Tr A^m, m=0..{SIDE}: plain={plain}; twisted={twisted}")
    print(f"mode threshold = {Fraction('0.0459') / 14}")
    even, odd = (10, 4, 4, 4, 4), (9,)
    q = []
    for t in (1, 2):
        partition = sum(v**t for v in even + odd)
        q.append(Fraction(sum(v**t for v in odd), partition))
    factor = Fraction(sum(even + odd)**2, sum(v**2 for v in even + odd))
    assert q[0] < q[1] == factor * q[0]**2
    print(f"positive commuting transfer example: q(1)={q[0]}, q(2)={q[1]}")
    print(f"purity prefactor={factor}; corrected bound is saturated")


if __name__ == "__main__":
    main()
