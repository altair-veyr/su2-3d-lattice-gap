"""ROA4 - check of OSA4 section 2 (2D Wilson SU(2), refinement comparison) with Bessel ratios. [N]

R_k(b) = I_{k+1}(b)/I_k(b) from the backward continued fraction R_{k-1} = 1/(2k/b + R_k)
(Bessel recurrence, DLMF 10.29.1), 40-digit decimals, started at K = 3b + 200 with R_K = 0
(independent of osare-astra-4/check.py, which uses scipy ive and a power series).
Checks, for k = 1..KMAX, a = k + 1/2:
  (i)   R_k(b) <= exp(-arsinh(a/b))                     (upper Riccati root)
  (ii)  R_k(b) >= exp(-arsinh(a/(b-1)))  for b > 1      (OSA4 lower bound)
  (iii) R_k(b')^{r^2} <= R_k(b) at b' = r^2 (b-1)       (termwise comparison)
  (iv)  D(r^2 A, b') <= D(A, b), D(A,b) = log sum_{j>=0} u_j(b)^A, u_j = prod_{k<=j} R_k
and, as a control, that the shift b-1 cannot be dropped (b' = r^2 b violates (iv)).
"""
from decimal import Decimal as D, getcontext

getcontext().prec = 40
KMAX = 40
_cache = {}


def ratios(b):
    b = D(b)
    if b in _cache:
        return _cache[b]
    K = int(3 * b) + 200
    R = D(0)
    out = [None] * (KMAX + 1)
    for k in range(K, 0, -1):
        R = 1 / (2 * (k + 1) / b + R)
        if k <= KMAX:
            out[k] = R
    _cache[b] = out
    return out


def asinh(x):
    return (x + (x * x + 1).sqrt()).ln()


def Dfun(A, b):
    R = ratios(b)
    s, logu = D(1), D(0)
    for j in range(1, KMAX + 1):
        logu += R[j].ln()
        s += (A * logu).exp()
    return s.ln()


bs = ['1.05', '1.2', '1.5', '2', '3', '5', '10', '30', '100', '300', '1000']
rs = ['1', '1.1', '1.5', '2', '3', '4', '8']
m1 = m2 = m3 = None
viol = 0
for bstr in bs:
    b = D(bstr)
    R = ratios(b)
    for k in range(1, KMAX + 1):
        a = k + D(1) / 2
        up = (-asinh(a / b)).exp()
        lo = (-asinh(a / (b - 1))).exp()
        g1 = (up - R[k]) / up
        g2 = (R[k] - lo) / R[k]
        m1 = g1 if m1 is None else min(m1, g1)
        m2 = g2 if m2 is None else min(m2, g2)
        viol += (g1 < 0) + (g2 < 0)
    for rstr in rs:
        r2 = D(rstr) ** 2
        bp = r2 * (b - 1)
        Rp = ratios(bp)
        for k in range(1, KMAX + 1):
            g3 = R[k].ln() - r2 * Rp[k].ln()   # >= 0 means R(b')^{r^2} <= R(b)
            m3 = g3 if m3 is None else min(m3, g3)
            viol += g3 < 0
print('(i)   min relative margin of R_k(b) <= exp(-arsinh(a/b))     : %.3e' % m1)
print('(ii)  min relative margin of R_k(b) >= exp(-arsinh(a/(b-1))) : %.3e' % m2)
print('(iii) min of log R_k(b) - r^2 log R_k(r^2(b-1))              : %.3e' % m3)
print('      grid: b in', bs, '; r in', rs, '; k = 1..%d ; violations: %d' % (KMAX, viol))

print('\n(iv) tori: D(r^2 A, r^2(b-1)) <= D(A, b) and control with b\' = r^2 b')
print('   b      A      r   D(A,b)            D(r^2A, r^2(b-1))   D(r^2A, r^2 b)    ok  shift-needed')
viol4 = 0
for bstr in ('2', '4', '16', '64', '256'):
    b = D(bstr)
    for Amul in (1, 4, 16):
        A = int(Amul * b)
        for r in (2, 3):
            base = Dfun(A, b)
            fine = Dfun(r * r * A, r * r * (b - 1))
            ctrl = Dfun(r * r * A, r * r * b)
            ok = fine <= base
            viol4 += not ok
            print('  %4s %6d  %d   %.10e  %.10e   %.10e  %s  %s' % (bstr, A, r, base, fine, ctrl, ok, ctrl > base))
print('   violations of (iv):', viol4)
print('\nTable of OSA4 section 2 recomputed (A = 4b, r = 2):')
for bstr in ('4', '64'):
    b = D(bstr)
    A = int(4 * b)
    print('  b = %s: base %.8f  4b %.8f  4(b-1) %.8f' % (bstr, Dfun(A, b), Dfun(4 * A, 4 * b), Dfun(4 * A, 4 * (b - 1))))
