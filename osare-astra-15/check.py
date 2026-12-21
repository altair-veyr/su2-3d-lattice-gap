"""Exact integer checks. No floating point."""
from fractions import Fraction as Q

V = 8*16*16
A = 16**2
B = 10**28000
def lower(v):
    return 256**2 * 64**(2*v-2) * 3**(3*v)
def upper(v):
    return 100*A**2 * 4**(2*v-2)
cost = lower(V)**2 * upper(2*V)
assert B > 3**10 * cost
# Independent coarser check using powers of two, 3^3 < 32
bits = 2*(16+6*(2*V-2)+5*V) + 7+16+2*(4*V-2)
assert cost < 2**bits and 2**(bits+16)<B
assert 5*B < 10**31447
seed = Q(449,10000)
assert Q(44888407760,10**12)<seed<Q(1,20)
assert 10-64*seed>7>Q(228094,10**7)
assert 4/Q(180,100)==Q(20,9) and 4/Q(176,100)==Q(25,11)
print('[D] V =',V,'A =',A,'cost < 2^',bits)
print('[D] e(8;b) > 10 for b >= 10^28000, 5*10^28000 < 10^31447')
print('[D] given seed and pressure comparison, G >',10-64*seed)
