"""tension-to-2/ladder.py -- routes to a string tension on (1.80, 2] from the certified seed e(3) <= x.

Reuses (exec, unchanged) the exact-rational helpers of osare-astra-14/check.py (up, expU, neglog,
b, radius, power, step), so every number is an outward-rounded rational bound.
Seeds: cells-to-2/out_n1810/SUMMARY_n1810.txt (cell ceilings e(3)<=..., rounded up by collect.py)
       and the node values.  Run from the project root:
  OMP_NUM_THREADS=1 nice .venv/bin/python -B tension-to-2/ladder.py > tension-to-2/ladder.out
Labels: [D] proved given the stated hypotheses; [cert] exact rational arithmetic, outward rounding.
"""
import re, sys, hashlib
from fractions import Fraction as F
from math import isqrt
SRC = 'osare-astra-14/check.py'
txt = open(SRC).read()
exec(txt[:txt.index('def run(')])      # helpers only
print('sha256(%s) = %s' % (SRC, hashlib.sha256(txt.encode()).hexdigest()))

def floorstr(x, d=6):
    n = (x * 10**d) // 1
    return '%d.%0*d' % (n // 10**d, d, n % 10**d)
def ceilstr(x, d=6):
    n = -((-x * 10**d) // 1)
    return '%d.%0*d' % (n // 10**d, d, n % 10**d)

def dfun_up(r):   # d(r)=2log(1+r)-log(1+r^2) <= 2log(1+r) ; rigorous upper bound via b-free formula
    # 2 log(1+r) <= 2 r ; use a tighter upper bound: 2(r - r^2/2 + r^3/3) (alternating series, r<1)
    return up(2 * (r - r*r/2 + r**3/3) - (r*r - r**4/2) + r**4)  # -log(1+r^2) <= -(r^2 - r^4/2)
    # (log(1+x) >= x - x^2/2 for x>=0 ; 2log(1+r) <= 2(r-r^2/2+r^3/3))

def ladder(x, s=3, end=50, nmax=40):
    """returns dict: rho[n] (upper), mu (gap lower bound per unit length), early/tail info"""
    r = radius(expU(F(x)))
    rho = {s: r}
    early = neglog(r)[0] / s
    for n in range(s, nmax):
        r = step(r, n)
        rho[n+1] = r
        if n + 1 <= end:
            early = min(early, neglog(r)[0] / (n + 1))
    # tail (same as check.py run() with end=50)
    r_end = rho[end] if end in rho else None
    rr = radius(expU(F(x)))
    for n in range(s, end):
        rr = step(rr, n)
    u = up(rr * expU(b(rr) / end))
    c = b(rr) + b(u)
    assert rr * expU(c / end) <= F(1, 4)
    g = neglog(rr)[0] - c * end / (end - 1)
    assert g > 0
    mu = min(early, g / end)
    return rho, mu

P_TUBE = F('0.026'); LOGINVP = F('3.649658740')   # log(1/0.026) >= 3.649658740 (paper-new Prop. ind)
# s' = log(1/q)/4, q = 0.00028 : lower bound 2.0454 (log(1/0.00028)=8.18...; checked below)
SPRIME = F('2.04')   # conservative floor, verified below with neglog
lq = neglog(F(28, 100000))[0]          # lower bound of log(1/0.00028) (neglog returns lower bound l)
assert lq / 4 > SPRIME

def routes(x, label):
    rho, mu = ladder(x)
    print('\n=== seed e(3) <= %s  [%s]' % (x, label))
    print('rho_n (upper): ' + ' '.join('%d:%s' % (n, ceilstr(rho[n], 6)) for n in (3, 4, 5, 6, 8, 10, 12, 16, 24)))
    print('gap mu >= %s ; mu*6 = %s, mu*8 = %s' % (floorstr(mu), floorstr(6*mu, 4), floorstr(8*mu, 4)))
    # --- route AL (Theorem AL, criterion at l=4 with x0 = e(4) <= d(rho_4)) ---
    x0 = dfun_up(rho[4])
    th = up(F('12.9') * x0)
    out = 'AL  : e(4) <= d(rho_4) <= %s ; theta=12.9*x0 <= %s' % (ceilstr(x0, 6), ceilstr(th, 6))
    if x0 <= F('0.069') and th < 1:
        lam = neglog(th)[0] if False else None
        # Lambda = log(1/theta): neglog(r) lower-bounds log(1/r)
        lam = neglog(th)[0]
        out += ' ; Lambda >= %s ; sigma_AL = Lambda/32 >= %s' % (floorstr(lam), floorstr(lam/32))
    else:
        out += ' ; FAILS (needs x0 <= 0.069)'
    print(out)
    # --- tube induction (paper-new Prop. ind) for even L >= 2s=6 ---
    for L in (6, 8, 10, 12):
        ok = (mu*L >= F('2.562')) and rho[L//2] <= F('0.0284') and rho[L] <= F('0.01') and rho[2*L] <= F('0.005')
        print('TUBE L=%2d: mu*L=%s>=2.562 %s ; rho_%d=%s<=.0284 %s ; rho_%d=%s<=.01 %s ; rho_%d=%s<=.005 %s  => %s sigma>=%s' % (
            L, floorstr(mu*L, 4), mu*L >= F('2.562'), L//2, ceilstr(rho[L//2], 5), rho[L//2] <= F('0.0284'),
            L, ceilstr(rho[L], 5), rho[L] <= F('0.01'), 2*L, ceilstr(rho[2*L], 6), rho[2*L] <= F('0.005'),
            'OK' if ok else 'NO', floorstr(LOGINVP / (L*L), 6) if ok else '-'))
    # --- flux theorem with seed of size n (OSA4 s.3): Delta(n) <= 7 d(rho_n) <= 0.0449, sigma >= s'/n^2 ---
    for n in (6, 7, 8, 9, 10, 12):
        dn = up(7 * dfun_up(rho[n]))
        ok = dn <= F('0.0449')
        print('FLUX n=%2d: Delta(n) <= 7d(rho_n) <= %s  %s  sigma >= s\'/n^2 = %s' % (
            n, ceilstr(dn, 6), 'OK' if ok else 'no', floorstr(SPRIME / (n*n), 6) if ok else '-'))
    return rho, mu

def bisect(L, lo=F('0.05'), hi=F('0.12'), steps=14):
    """largest seed x for which the TUBE conditions at even L hold (monotone in x)"""
    def good(x):
        rho, mu = ladder(x, nmax=2*L+1)
        return (mu*L >= F('2.562')) and rho[L//2] <= F('0.0284') and rho[L] <= F('0.01') and rho[2*L] <= F('0.005')
    assert good(lo)
    for _ in range(steps):
        m = (lo + hi) / 2
        if good(m): lo = m
        else: hi = m
    return lo

if __name__ == '__main__':
    # seeds: node values and the ten cell ceilings (max of the two edge values), exact from SUMMARY_final2.txt
    summ = open('cells-to-2/out_n1810/SUMMARY_n1810.txt').read()
    cells = []
    for m in re.finditer(r'PASS (\d+) (\d+) edges <= (\d+)e-12 (\d+)e-12 margin', summ):
        a, b_, ea, eb = int(m[1]), int(m[2]), int(m[3]), int(m[4])
        cells.append((a, b_, F(max(ea, eb), 10**12)))
    assert len(cells) == 10
    for a, b_, c in cells:
        routes(c, 'cell [%.3f, %.3f] ceiling' % (a/1000, b_/1000))
    routes(F('0.055111183994'), 'node beta=2 (pointwise)')
    print('\nlargest seed x (3 decimals, bisection, conditions exact-rational) for the TUBE route:')
    for L in (6, 8, 10):
        print('  L=%d: x* >= %s' % (L, ceilstr(bisect(L), 4).replace('1', '1') if False else floorstr(bisect(L), 5)))
