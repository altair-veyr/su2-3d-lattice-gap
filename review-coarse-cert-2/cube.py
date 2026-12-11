"""Recompute cube traces via mk-test's Hilbert-Schmidt blocks, without t4gen or DGEMM."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'mk-test'))
from slice22 import F, N, Weight, compute
from ivl import I

assert N == 10
beta = Q(sys.argv[1])
output = Path(sys.argv[2])
weight = Weight('wilson', beta)
sectors, diag = compute(weight, EP=6, E1=10, EL=20, sectors=(0, 1, 2, 3))
# Account for the rounded products in slice22's estimate of sup w_N.
face = sum((k + 1)**2 * weight.c[k][1] for k in range(N + 1))
norm = face**F
relative_q2 = max(Q(0), (norm / Q(diag['normW']))**2 - 1)
correction = (1 + Q(diag['eta_hi']))**(2*F)
lo, hi = {}, {}
for e, row in sectors.items():
    lo[e], hi[e] = map(Q, row['S2'])
    hi[e] += correction * Q(row['Q2']) * relative_q2
    print(f'S_{e} = {I(lo[e], hi[e]).fmt(12)}')
odd_lo, odd_hi = lo[1] + lo[3], hi[1] + hi[3]
even_lo, even_hi = lo[0] + lo[2], hi[0] + hi[2]
delta = I(2*odd_lo/(odd_lo + even_hi), 2*odd_hi/(odd_hi + even_lo))
print(f'Cube mode 1 = mode 2: delta {delta.fmt(12)}')
output.write_text(json.dumps({
    'beta': str(beta), 'S2': {e: [str(lo[e]), str(hi[e])] for e in sectors},
}, indent=2) + '\n')
