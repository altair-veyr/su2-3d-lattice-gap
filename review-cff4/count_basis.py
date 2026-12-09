"""Conteggio esatto con multinsiemi di link e accoppiamento a coppie."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import factorial, prod


def pair_spins(a, b):
    return set(range(abs(a - b), a + b + 1, 2))


vertices = list(range(4))
# Bit basso x, bit alto y. Ogni vertice ha due link uscenti distinti.
edges = [(v, v ^ (1 << axis)) for v in vertices for axis in (0, 1)]
incident = [[e for e, endpoints in enumerate(edges) if v in endpoints] for v in vertices]
seams = ([2, 6], [5, 7])
shell10 = set()
for energy in range(11):
    counts = Counter()
    configs = Counter()
    for multiset in combinations_with_replacement(range(len(edges)), energy):
        spins = Counter(multiset)
        factors = []
        for i, j, k, l in incident:
            factors.append(len(pair_spins(spins[i], spins[j]) & pair_spins(spins[k], spins[l])))
        multiplicity = prod(factors)
        if multiplicity:
            charge = sum((sum(spins[e] for e in seam) % 2) << axis
                         for axis, seam in enumerate(seams))
            counts[charge] += multiplicity
            configs[charge] += 1
            if energy == 10 and charge == 0:
                shell10.add(tuple(sorted(spins.values())))
    print(energy, tuple(counts[i] for i in range(4)), sum(counts.values()), configs[0])


@cache
def bessel(order, beta):
    x = beta / 2
    term = x**order / factorial(order)
    total = term
    for k in range(1, 21):
        term *= x*x / (k * (k + order))
        total += term
    q = x*x / (21 * (21 + order))
    return total, total + term * q / (1 - q)


def outward_upper(value, digits=14):
    scale = 10**digits
    ticks = -(-(value * scale).numerator // (value * scale).denominator)
    return f"{ticks // scale}.{ticks % scale:0{digits}d}"


for beta in (Fraction(7, 4), Fraction(3, 2)):
    lo, hi = bessel(1, beta)
    r1_lo = bessel(2, beta)[0] / hi
    assert beta / 6 <= r1_lo
    ratios_hi = {n: bessel(n + 1, beta)[1] / lo for n in range(1, 11)}
    r1 = ratios_hi[1]
    maximizing = max(shell10, key=lambda spins: prod(ratios_hi[n] for n in spins))
    alpha = max(r1**12, prod(ratios_hi[n] for n in maximizing))
    assert alpha <= r1_lo**10
    print(beta, 'maximizing upper-bound pattern', maximizing, 'r10', outward_upper(r1**10),
          'alpha', outward_upper(alpha))
