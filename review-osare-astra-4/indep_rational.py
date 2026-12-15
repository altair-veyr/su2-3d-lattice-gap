"""ROA4 - independent rational checks of OSA4 section 1 and 3 (exact Fractions only).

Written from the statements in osare-astra-4/README.md, not from osare-astra-4/check.py.
Every comparison is exact (Fraction); no floating point enters a verdict.
"""
from fractions import Fraction as Q

ok = True


def check(name, cond):
    global ok
    ok &= bool(cond)
    print(('OK   ' if cond else 'FAIL ') + name)


# ---------- tiny exact polynomial algebra in x ----------
def pmul(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            r[i + j] += u * v
    return r


def padd(a, b):
    n = max(len(a), len(b))
    a = a + [Q(0)] * (n - len(a))
    b = b + [Q(0)] * (n - len(b))
    return [u + v for u, v in zip(a, b)]


def pscale(a, c):
    return [c * u for u in a]


def peq(a, b):
    d = padd(a, pscale(b, Q(-1)))
    return all(c == 0 for c in d)


def lin(c):  # x - c
    return [Q(-c), Q(1)]


nodes = [-1, 0, 1, 2]
L = {}
for i in nodes:
    num, den = [Q(1)], Q(1)
    for k in nodes:
        if k != i:
            num = pmul(num, lin(k))
            den *= (i - k)
    L[i] = pscale(num, 1 / den)

u = pmul([Q(0), Q(1)], [Q(1), Q(-1)])          # x(1-x)
print('== 1. Four-point Lagrange interpolation, nodes -1,0,1,2, x in [0,1] ==')
check('L_-1 + L_2 = -x(1-x)/2', peq(padd(L[-1], L[2]), pscale(u, Q(-1, 2))))
check('L_0 + L_1 = 1 + x(1-x)/2', peq(padd(L[0], L[1]), padd([Q(1)], pscale(u, Q(1, 2)))))
check('L_-1 = -x(1-x)(2-x)/6', peq(L[-1], pscale(pmul(u, [Q(2), Q(-1)]), Q(-1, 6))))
check('L_2  = -x(1-x)(1+x)/6', peq(L[2], pscale(pmul(u, [Q(1), Q(1)]), Q(-1, 6))))
omega = [Q(1)]
for k in nodes:
    omega = pmul(omega, lin(k))
check('omega = (x+1)x(x-1)(x-2) = u(2+u), u=x(1-x)', peq(omega, pmul(u, padd([Q(2)], u))))
# u in [0,1/4] on [0,1]; u(2+u) increasing in u>=0 => max 9/16 at x=1/2, >=0 on [0,1]
check('max omega on [0,1] = (1/4)(2+1/4) = 9/16', Q(1, 4) * (2 + Q(1, 4)) == Q(9, 16))
check('remainder coefficient (9/16)/4! = 3/128', Q(9, 16) / 24 == Q(3, 128))
check('sum of positive weights <= 9/8 (so 5/4 in OSA4 is valid but loose)', 1 + Q(1, 4) / 2 == Q(9, 8))

print('\n== 2. Thresholds of the main theorem ==')
x0 = Q('0.05')
theta = Q('12.9') * x0
check('theta = 12.9*0.05 = 0.645', theta == Q('0.645'))
B = 8 * Q('1.01') * Q('0.01655') * theta ** 4
R = Q(3, 128) * Q('0.6')
U54 = Q(5, 4) * B + R
U98 = Q(9, 8) * B + R
print('B          =', float(B), '(exact', B, ')')
print('5B/4 + R   =', float(U54))
print('9B/8 + R   =', float(U98))
check('5B/4 + 3*0.6/128 < 0.0430 (OSA4 claim)', U54 < Q('0.0430'))
print('   margin to 0.0430 =', float(Q('0.0430') - U54))
check('9B/8 + 3*0.6/128 < 0.0402 (sharpened)', U98 < Q('0.0402'))
for thr, name in ((Q('0.0449'), '0.0449 (flux theorem)'), (Q(1, 20), '1/20 (gap criterion)')):
    budget54 = (thr - Q(5, 4) * B) * Q(128, 3)
    budget98 = (thr - Q(9, 8) * B) * Q(128, 3)
    print('   admissible sup h^4*Delta^(4) for', name, ': with 5/4 ->', float(budget54),
          '; with 9/8 ->', float(budget98))
print('\n== 2b. Seed margin: largest seed e <= x0 for which the conclusion still closes ==')
import math
for cum in (Q('0.6'), Q(0)):
    for mult, mname in ((Q(5, 4), '5/4'), (Q(9, 8), '9/8')):
        for thr, tname in ((Q('0.0449'), '0.0449'), (Q(1, 20), '1/20')):
            Bmax = (thr - Q(3, 128) * cum) / mult
            th4 = Bmax / (8 * Q('1.01') * Q('0.01655'))
            xf = math.floor(th4 ** 0.25 / 12.9 * 1e4) / 1e4      # rounded down to 4 decimals
            xq = Q(str(xf))
            good = mult * 8 * Q('1.01') * Q('0.01655') * (Q('12.9') * xq) ** 4 + Q(3, 128) * cum < thr
            check('cumulant bound %s, weight %s, target %s: seeds e <= %.4f suffice' % (cum, mname, tname, xf), good)
check('(n/(4l))^3 <= 1.01 needs max l / min l <= 1.0033 (1.0033^3 < 1.01)', Q('1.0033') ** 3 < Q('1.01'))

print('\n== 3. Variant with seeds e <= 0.069 (size 16 l) ==')
th2 = Q('12.9') * Q('0.069')
check('12.9*0.069 = 0.8901', th2 == Q('0.8901'))
check('0.8901^16 < 0.645^4', th2 ** 16 < theta ** 4)
B16 = 8 * Q('1.01') * Q('0.01655') * th2 ** 16
check('variant: 5B/4 + 3*0.6/128 < 0.0430 still', Q(5, 4) * B16 + R < Q('0.0430'))
check('0.01655*0.8901^16 < 1/160', Q('0.01655') * th2 ** 16 < Q(1, 160))


# ---------- exp lower bound by Taylor partial sum (all terms positive) ----------
def exp_lower(xq, terms=40):
    s, t = Q(0), Q(1)
    for k in range(terms):
        s += t
        t = t * xq / (k + 1)
    return s


def exp_upper(xq, terms=40):
    # partial sum + geometric bound of the tail (needs terms > xq)
    s, t = Q(0), Q(1)
    for k in range(terms):
        s += t
        t = t * xq / (k + 1)
    return s + t / (1 - xq / (terms + 1))


print('\n== 4. Section 3, partial converse ==')
e52 = exp_lower(Q(5, 2))
check('e^{5/2} > 12.18 (Taylor partial sum, rational)', e52 > Q('12.18'))
check('2*0.30*e^{-5/2} < 0.0493 < 0.05  (OSA4 says < 0.060: true but the 0.05 version applies)',
      Q('0.6') / e52 < Q('0.0493'))
xs = [Q(1, 13)] * 3
ee = (1 + sum(v * v for v in xs)) ** 2 / (1 + sum(v ** 4 for v in xs))
check('three levels 1/13: exp(e) = 7396/7141', ee == Q(7396, 7141))
check('three levels satisfy sum x <= 0.30 and l E = 2 log 13 >= 5 (13^2 > e^5)',
      sum(xs) <= Q('0.30') and Q(169) > exp_upper(Q(5)))
# doublet: 2 log(1+y) - log(1+y^2) -> log 2 as y -> 1 ; at y=1 the ratio is exactly 2
y = Q(1)
check('neutral doublet at l*eps=0: (1+y)^2/(1+y^2) = 2', (1 + y) ** 2 / (1 + y * y) == 2)

print('\n== 5. Section 2 (2D) side conditions ==')
# b <= 2 sqrt((b-1)^2+a^2)  <=>  3b^2 - 8b + 4 + 4a^2 >= 0 ; discriminant 64 - 48(1+a^2) < 0 for a^2 > 1/3
a = Q(3, 2)
check('discriminant 16 - 48 a^2 < 0 at a = 3/2 (so the Riccati subsolution step holds for all b)',
      16 - 48 * a * a < 0)
check('...and already for every a >= 0.58', 16 - 48 * Q('0.58') ** 2 < 0)

print('\n== 6. log cosh spike: 4th derivative of log cosh(k y) at 0 is -2 k^4 ==')
# log cosh y = y^2/2 - y^4/12 + O(y^6): from cosh = 1 + y^2/2 + y^4/24, log(1+w) = w - w^2/2
c2, c4 = Q(1, 2), Q(1, 24) - Q(1, 2) * Q(1, 2) ** 2
check('coefficient of y^4 in log cosh y is -1/12', c4 == Q(-1, 12))
check('so d^4/dy^4 log cosh(ky) at 0 = 24*(-1/12) k^4 = -2k^4', 24 * c4 == -2)

print('\n== 7. Gaussian bench ==')
# F = -(d/2) log beta  =>  F'''' = -(d/2)*(-6/beta^4) = 3d/beta^4.
check('(log b)\'\'\'\' = -6/b^4 => F\'\'\'\' = 3d/b^4', Q(-1, 2) * (-6) == 3)
# Delta = 8F_n - F_2n with d_n = c n^3 - k : 3(8 d_n - d_2n) = -21 k  (volume cancels; sign favourable)
c, k, n = Q(6), Q(6), Q(10)
dn = lambda m: c * m ** 3 - k
check('8*3d_n - 3d_2n = -21k (beta^4 Delta\'\'\'\' of a Gaussian with k zero modes)',
      8 * 3 * dn(n) - 3 * dn(2 * n) == -21 * k)

print('\nALL OK' if ok else '\nSOME CHECK FAILED')
