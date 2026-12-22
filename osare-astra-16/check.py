"""Exact rational checks. Inputs from FB and OSA10 are hypotheses."""
from fractions import Fraction as Q
from math import factorial

def exp_upper(x):
    assert 0 < x < 1
    return sum(x**k/factorial(k) for k in range(7)) + x**7/factorial(7)/(1-x/8)

def up(x):
    d = 10**12
    a = -((-x*d)//1)
    print(f'{a//d}.{a%d:012d}')
    return Q(a,d)

# 4 -> 6
A = exp_upper(Q('.009671'))
for r in map(Q, ['.006','.010','.017']):
    assert A < 2 and A*(1+r*r) <= (1+r)**2
    A = (1+r)**3
assert 4*r**3 <= Q('.0045')**2
print('e6(start) <= 0.0045')

# conditional covariance and tangent parabola
L = 170
assert L**2 >= 162*L + 1296
x = Q('.055111183994')
s = Q('.23476')
h = Q('.000084')
assert x <= s*s and s/L < 2
print('e3(end) <=')
y = up((s+L*h)**2)

def W(a):
    assert 1 <= a < 2
    return 1/(1-(a-1)**2/2)

def step(a):
    for _ in range(2):
        a = a*a*W(a)
    return W(a)

A = exp_upper(y)
for side in (6,12):
    A = step(A)
    print(f'exp(e{side}(end))-1 <=')
    A = 1+up(A-1)
assert A-1 <= Q('.0224')
print('G <= 0.0224, margin >=',Q('.0228094')-Q('.0224'))
# independent coarse check: exp(y) <= 1+y+y^2/(2-y)
a = 1+y+y*y/(2-y)
for _ in range(2):
    for j in range(3):
        z = (a-1)**2
        assert z < 1
        a = (a*a if j < 2 else 1)*2/(2-z)
assert a <= 1+Q('.0224')
print('coarse check OK')
