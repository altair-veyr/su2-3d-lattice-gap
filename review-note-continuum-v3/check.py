"""Exact rational bounds for the two no-go statements in the continuum note."""
from fractions import Fraction as Q
from math import factorial

Q_ORDER = 32
D = Q_ORDER - 1
C = Q(7, 4)
EPS = Q(2, Q_ORDER**6)


def outward(lower, upper, scale=10**30):
    return Q(lower * scale // 1, scale), Q(-(-upper * scale // 1), scale)


def exp_bounds(x):
    terms = [x**j / factorial(j) for j in range(81)]
    partial = sum(terms)
    tail = terms[-1] * x / (81 - x)
    return outward(partial, partial + tail)


def log_bounds(x):
    """For x >= 1, reduce to [1,2], then use the atanh series."""
    def reduced(z):
        t = (z - 1) / (z + 1)
        partial = 2 * sum(t**(2*j + 1) / (2*j + 1) for j in range(24))
        return partial, partial + 2*t**49 / (49*(1-t*t))

    assert x >= 1
    k = 0
    while x > 2:
        x /= 2
        k += 1
    xlo, xhi = outward(x, x)
    lo, hi = reduced(xlo)[0], reduced(xhi)[1]
    lo2, hi2 = reduced(Q(2))
    return outward(lo + k*lo2, hi + k*hi2)


def r_bounds(b):
    return tuple((y-1)/(y+D) for y in exp_bounds(C*b))


def h_bounds(x):
    lo1, hi1 = log_bounds(1+D*x)
    lo2, hi2 = log_bounds(1+D*x*x)
    return 2*lo1-hi2, 2*hi1-lo2


def show(label, interval, places=12):
    scale = 10**places
    lo, hi = outward(*interval, scale)
    def fixed(value):
        digits = int(value * scale)
        integer, fraction = divmod(abs(digits), scale)
        return f"{'-' if digits < 0 else ''}{integer}.{fraction:0{places}d}"
    print(f"{label}: [{fixed(lo)}, {fixed(hi)}]")


a, b = Q('1.76'), Q('1.80')
rlo, rhi = r_bounds(a)[0], r_bounds(b)[1]
r2lo, r2hi = r_bounds(2*a)[0], r_bounds(2*b)[1]
assert Q('.3934') <= rlo <= rhi <= Q('.4111')
assert Q('.936') <= r2lo
show('r(beta)', (rlo, rhi))
show('r(2 beta)', (r2lo, r2hi))
xlo, xhi = rlo**128, rhi**128
ylo, yhi = r2lo**128, r2hi**128
assert xhi < Q('1e-49') and ylo > Q('2e-4')
show('10^50 r(beta)^128', (10**50*xlo, 10**50*xhi))
show('r(2 beta)^128', (ylo, yhi))
e0lo, e0hi = 32*h_bounds(ylo)[0], 32*h_bounds(yhi)[1]
show('32 H at 2 beta', (e0lo, e0hi))

m4, m8 = 24*4**3, 24*8**3
cost = 3*b*m8*EPS
delta4 = 96*D*rhi**16 + b*m4*EPS
e4 = 32*D*rhi**32 + b*m4*EPS
increment = e0lo - 64*D*xhi - cost
assert cost < Q('0.00013')
assert delta4 < Q('.001986') and e4 < Q('5.2e-6')
assert increment > Q('.447477') > 19*Q('.0228094')
show('perturbation of increment, absolute', (0, cost))
show('Delta(4) upper bound', (delta4, delta4))
show('e(4) upper bound', (e4, e4))
show('G(8,beta) lower bound', (increment, increment))

# H is increasing. Both the minimum reference value and maximum cost are
# taken on the entire plateau interval.
plateau = 32*h_bounds(r_bounds(Q(6))[0]**128)[0] - 10**5*m8*EPS
assert plateau > Q('108.601')
show('e(8,b) plateau lower bound', (plateau, plateau))

# Monotonicity of both -log r terms bounds their ratio cell by cell.
ratios = []
for i in range(40):
    left, right = a + Q(i, 1000), a + Q(i+1, 1000)
    num_lo = log_bounds(1/r_bounds(right)[1])[0]
    num_hi = log_bounds(1/r_bounds(left)[0])[1]
    den_lo = log_bounds(1/r_bounds(2*right)[1])[0]
    den_hi = log_bounds(1/r_bounds(2*left)[0])[1]
    ratios.append((num_lo/den_hi, num_hi/den_lo))
ratio = min(lo for lo, _ in ratios), max(hi for _, hi in ratios)
assert 14 < ratio[0] <= ratio[1] < 16
show('plane area scale at 2 beta divided by that at beta', ratio)

h = Q(1, 10000)
k = Q_ORDER*C*C/4
m = 324
slope_error = k*h/2+(4+h)*EPS/h
slope_small = (2*C/3)*Q(5, 6)+2*slope_error
mean_large = C*D/(exp_bounds(4*C)[0]+D)+slope_error
variance_small = 3*k*m/(2*(1-4*m*EPS))+3*(m*EPS)**2/4
variance_large = mean_large*(C+EPS)*m*m
assert slope_error < Q('.002') and slope_small < 1 and mean_large < Q('.06')
assert max(variance_small, variance_large) < 110**2
for label, value in [('secant error per face', slope_error),
                     ("small-b |e'| / M_s", slope_small),
                     ('large-b mean energy per face', mean_large),
                     ('small-b variance', variance_small),
                     ('large-b variance', variance_large)]:
    show(label + ' upper bound', (value, value))

v = 8*16**2
big_b = 10**28000
constant = (256**2 * 64**(2*v-2) * 3**(3*v))**2 * 100*256**2 * 4**(4*v-2)
assert constant < 2**86043 and 3**10 * 2**86043 < big_b
assert 10 - 64*Q('.0449') == Q(4454, 625)
assert Q(4454, 625) > Q('.0228094')
print('OSA15: finite-volume constant comparison and conditional subtraction verified.')
