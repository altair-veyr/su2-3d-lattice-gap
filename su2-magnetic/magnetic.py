"""Cubic ALT bound on the 4x4 torus, at beta = 3/2."""
import ctypes
import json
import math
import os
import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
os.chdir(ROOT / 'su2-trc4' / 'code')
sys.path[:0] = [os.getcwd(), str(ROOT / 'su2-beta')]

import numpy as np
from certify import I, S, c0, geometric, ratio
from shells import Lattice, singlet

lib = ctypes.CDLL(str(HERE / 'electric4.so'))
array = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
lib.rows4.argtypes = [ctypes.c_int, array, array]
lib.rows4.restype = None

RIG = '--interval' in sys.argv
beta = Fraction(3, 2)
lat = Lattice(4)

def scalar(x):
    return I(x) if RIG else float(x)

def upper(x):
    return Fraction(x.hi, S) if RIG else x

def lower(x):
    return Fraction(x.lo, S) if RIG else x

def weight(n, b):
    v = ratio(n, b)
    return v if RIG else float(Fraction(v.lo + v.hi, 2*S))

def normal(b):
    v = c0(b)
    return v if RIG else float(Fraction(v.lo + v.hi, 2*S))

scale = (normal(3*beta)/normal(beta)**3)**16
rho = [weight(n, 3*beta) for n in range(21)]
electric = [weight(n, beta)**3 for n in range(15)]

@cache
def face(m):
    finite = sum((j+1)**2*r**m for j, r in enumerate(rho))
    omitted = geometric(3*beta, 21, 2, m)
    return finite + (omitted if RIG else float(Fraction(omitted.hi, S)))

@cache
def filtered(m, n):
    if n >= 10:
        return face(m)
    return sum((j+1)*rho[j]**m for j in range(0, 2*n+1, 2))

@cache
def graph(mask):
    regions = sorted(lat.regions(mask), key=int.bit_count, reverse=True)
    owner = {p:i for i,r in enumerate(regions) for p in range(16) if r >> p & 1}
    edges = [(e, owner[p], owner[q]) for e,(p,q) in enumerate(lat.dual)
             if owner[p] != owner[q]]
    return tuple(r.bit_count() for r in regions), edges

def pattern(labels, mask):
    sizes, edges = graph(mask)
    reached = {0}
    tree = []
    # Any tree suffices. Prefer small labels at the boundary of the reached set.
    for _ in sizes[1:]:
        n, child = min((labels[e], b if a in reached else a)
                       for e,a,b in edges if (a in reached) != (b in reached))
        reached.add(child)
        tree.append((sizes[child], n))
    return sizes[0], tuple(sorted(tree))

@cache
def bound(key):
    root, tree = key
    return face(root)*math.prod(filtered(m, n) for m,n in tree)

@cache
def electric_product(spins):
    return math.prod(electric[n] for n in spins)

def remainder(prefix):
    # Tilt by 2 per energy unit, then un-tilt E >= 16. No subtraction
    # of almost equal until after tilting. R is the unsymmetrized row transfer.
    q = 9
    weights = [electric[n]*(n+1)*2**n for n in range(q)]
    arr = np.array([float(upper(v)) for v in weights])
    if RIG:
        arr = np.nextafter(arr, np.inf)
    rows = np.empty((q**4, q**4))
    lib.rows4(q, arr, rows)
    assert np.isfinite(rows).all() and rows.min() >= 0 and rows.max() < 10
    square = rows @ rows
    value = float(np.sum(np.sum(square * square.T, axis=1)))
    assert 1 <= value < 10
    if RIG:
        # Positive products/sums, including the two reductions of length 9^4.
        # 2e-11 covers > 10^5 units of roundoff for the entire evaluation.
        value = I(Fraction(value)) * (1 + Fraction(2, 10**11)) + Fraction(1, 10**40)
    omitted = geometric(beta, 9, 3, 3)
    if RIG:
        tail = 32*omitted*(sum((n+1)**3*electric[n] for n in range(q))+omitted)**31
    else:
        omitted = float(Fraction(omitted.hi, S))
        tail = 32*omitted*(sum((n+1)**3*electric[n] for n in range(q))+omitted)**31
    return (value-prefix)/2**16 + tail

def data(lattice, cutoff):
    """Parity-cycle enumeration, adapted from su2-trc4/code/run_l4.py."""
    increments = [tuple(combinations_with_replacement(range(lattice.links), k))
                  if k <= 3 else None for k in range(cutoff//2+1)]
    for parity in lattice.parity_graphs():
        energy = parity.bit_count()
        if energy > cutoff:
            continue
        center = sum(((parity & seam).bit_count() % 2) << i
                     for i, seam in enumerate(lattice.seams))
        base = lattice.labels(parity)
        for k in range((cutoff-energy)//2+1):
            candidates = increments[k]
            if candidates is None:
                candidates = combinations_with_replacement(range(lattice.links), k)
            for inc in candidates:
                labels = list(base)
                mask = parity
                for link in inc:
                    labels[link] += 2
                    mask |= 1 << link
                dim = 1
                for edges in lattice.vertices:
                    dim *= singlet(*sorted(labels[link] for link in edges))
                    if not dim:
                        break
                if dim:
                    yield center, energy+2*k, labels, mask, dim


def main():
    prefix = scalar(0)
    grouped = Counter()
    dims = Counter()
    for c, E, labels, mask, dim in data(lat, 14):
        spins = tuple(sorted(n for n in labels if n))
        assert max(spins, default=0) < 9
        prefix += dim*math.prod(n+1 for n in spins)*electric_product(spins)*2**E
        if E >= 10:
            grouped[c,E,spins,pattern(labels, mask)] += dim
            dims[c,E] += dim
    result = [[scalar(0) for _ in range(4)] for _ in range(3)]
    sums = [scalar(0) for _ in range(4)]
    for (c,E,spins,key), dim in grouped.items():
        w = dim*electric_product(spins)
        result[(E-10)//2][c] += w*bound(key)*scale
        sums[c] += w
    rem = remainder(prefix)
    assert lower(rem) >= 0 if not RIG else upper(rem) >= 0
    z_finite = sum(r**16 for r in rho)
    z_upper = z_finite + (geometric(3*beta, 21, 0, 16) if RIG else 0)
    p3_tail = rem*scale*z_upper
    p3 = [sum(row[c] for row in result)+p3_tail for c in range(4)]
    if RIG:
        def report(v):
            return list(v.fmt(16))
    else:
        def report(v):
            return float(v)
    print(json.dumps(dict(P3=[report(v) for v in p3], shell=[[report(v) for v in row] for row in result],
                          electric_remainder=report(rem), P3_tail=report(p3_tail),
                          Haar=report(scale*z_upper),
                          shell_ratio=[report(sum(row[c] for row in result)/(sums[c]*scale*z_finite))
                                       for c in range(4)],
                          dimensions={str(k):v for k,v in dims.items()}), indent=2))

if __name__ == '__main__':
    main()
