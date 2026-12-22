"""OSA17. Exact rational checks. Run with assertions enabled."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")
q = 32
d = q - 1
c = Q(7, 4)
lam = Q(1, q**6)
eps = 2*lam
lo, hi = Q(44, 25), Q(9, 5)
budget = Q('0.0228094')


def show(name, x, upper):
    scale = 10**12
    a = -((-x*scale)//1) if upper else (x*scale)//1
    print(f"{name} {'<=' if upper else '>='} {a//scale}.{a%scale:012d}")


def exp_bounds(x, n=24):
    assert 0 <= x < n+2
    partial = sum(x**j/factorial(j) for j in range(n+1))
    return partial, partial + x**(n+1)/factorial(n+1)/(1-x/(n+2))


def ratio(y):
    return (y-1)/(y+d)


def double(r):
    return r*(2+(d-1)*r)/(1+d*r*r)


def M(s):
    return 24*s**3


# Only the starting interval enters the spectral calculation.
a, b = Q('0.3934'), Q('0.4111')
assert a < ratio(exp_bounds(c*lo)[0])
assert ratio(exp_bounds(c*hi)[1]) < b
print("r in", a, b)
D4 = 96*d*b**16 + M(4)*hi*eps
assert D4 < Q('0.0021') < Q('0.009561648992709')
show('Delta(4)', D4, True)


def seed(s):
    return 8*s*d*b**(2*s*s) + M(s)*hi*eps


for s, bound in [(4,'0.000006'), (6,'0.000018'), (8,'0.000042')]:
    assert seed(s) < Q(bound)
    show(f'e({s})', seed(s), True)

x = double(a)**128
loss = 3*M(8)*hi*eps
gain = 32*(2*d*x - (d*x)**2 - d*x*x - 2*d*b**128) - loss
show('perturbation of G (absolute)', loss, True)
show('G(8)', gain, False)
show('margin over budget', gain-budget, False)
assert gain > Q('0.44') > 19*budget

# Independent coarse check. Binomial lower bound, geometric upper bound
# on the starting exponential. Square y directly and use log(1+t)>=t/(1+t).
k = 4096
yl, yu = (1+c*lo/k)**k, (1-c*hi/k)**(-k)
assert yl > Q('21.72') and yu < 24
assert ratio(yu) < Q(42,100)
z = Q(93,100)**128
assert ratio(Q('21.72')**2) > Q(93,100)
coarse = 32*(2*d*z/(1+d*z)-d*z*z-2*d*Q(42,100)**128)-loss
assert coarse > Q('0.17') > budget
show('independent G(8)', coarse, False)

# Convexity, Lipschitz and variance estimates.
K, h = q*c*c/4, Q(1,10000)
err = K*h/2 + (4+h)*eps/h
assert err < Q('0.002')
assert (Q(1,6)*(1+d*Q(1,6))/(1+d*Q(1,6)**2)) < Q(5,6)
assert Q(2,3)*c*Q(5,6)+2*Q('0.002') < 1
assert c*d/(exp_bounds(4*c)[0]+d)+Q('0.002') < Q('0.06')
m = 324
small = 3*K*m/(2*(1-4*m*eps)) + 3*(m*eps)**2/4
large = (c+eps)*Q('0.06')*m*m
assert 4*m*eps < 1 and max(small,large) < 110**2 < 170**2
show('slope error per plaquette [0,4]',err,True)
show('variance [0,4]', small,True)
show('variance [4,infinity)',large,True)
assert lam*q**6 == 1
# Check the plane projection without Fourier analysis at a starting y.
# Count assignments by their actual residue, with integer weights y or 1.
y = 22
assert exp_bounds(c*lo)[1] < y < exp_bounds(c*hi)[0]
counts = [1] + [0]*d
for area in range(1, 257):
    total = sum(counts)
    new = [total+(y-1)*w for w in counts]
    assert q*new[0] == (y+d)**area + d*(y-1)**area
    nonzero = Q(sum(counts[1:]), new[0])
    r = ratio(Q(y))
    assert nonzero == Q(d, y+d)*(1-r**(area-1))/(1+d*r**area)
    counts = new
print('plane recurrence: OK, y=22, A=1..256')
print('OK')
