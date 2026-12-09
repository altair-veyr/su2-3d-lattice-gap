#!/usr/bin/env python3
"""Evaluate exact finite-volume formulas in double precision."""
from functools import cache
from itertools import product
from math import exp, expm1, inf, log, log1p, sqrt
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
BITS = tuple(product((0, 1), repeat=3))
THRESHOLDS = (-log(97/98), .031, .050)


@cache
def sectors(dims, beta):
    order = sorted(range(3), key=dims.__getitem__)
    command = [str(ROOT / 'ising'), *(str(dims[i]) for i in order), repr(beta)]
    values = list(map(float, subprocess.check_output(command).split()[1:]))
    return {f: values[4*f[order[0]] + 2*f[order[1]] + f[order[2]]] for f in BITS}


def b(dims, beta, ff=False):
    weights = sectors(dims, beta)
    return log(weights[(0, 0, 0)] if ff else sum(weights.values()))


def dbl(dims, i):
    return tuple(length * (2 if j == i else 1) for j, length in enumerate(dims))


def d(dims, i, beta, ff=False):
    return 2*b(dims, beta, ff) - b(dbl(dims, i), beta, ff)


def rho(dims, i, beta):
    weights = sectors(dims, beta)
    return weights[tuple(int(j == i) for j in range(3))] / weights[(0, 0, 0)]


def G(s, r):
    if not s < log(2):
        return inf
    v = expm1(s) + r*r*exp(s)
    return -log1p(-max(v, 0.)**2) if v < 1. else inf


def square_bound(r, defect):
    return min(1., 2*r*r*exp(defect)) if defect < 700 else 1.


def ff_pair(n, beta):
    m0, m1, m2, m3 = (n,n,n), (2*n,n,n), (2*n,2*n,n), (2*n,)*3
    x, y, z = (d(m, i, beta, True) for i, m in enumerate((m0,m1,m2)))
    r0, r1, r2, r3, r4 = (rho(m, i, beta) for m, i in
                            ((m0,0), (m1,1), (m2,2), (m2,0), (m1,0)))
    weights = sectors(m3, beta)
    correction = 8*log1p(sum(weights[f] for f in BITS[1:])/weights[BITS[0]])
    L = lambda r: log1p(r*r)
    gx, gy = G(x,r0), G(y,r1)
    rb, rc2 = square_bound(r2,gy), square_bound(r3,gy)
    d242 = G(2*y+gy+2*L(r4), square_bound(r1,gx))
    rc = square_bound(rb,d242)
    out = []
    for tight in (False, True):
        a = G(z if tight else 4*x+2*y+z+4*L(r0)+2*L(r1),r2)
        B1 = (2*z if tight else 4*y+2*z+4*L(r1)) + a + 2*L(r3)
        v = G(B1,rb)
        C1 = (2*B1 if tight else 4*z+2*a+4*L(r3)) + v + 2*L(rc2)
        out.append(4*a+2*v+G(C1,rc)+correction)
    return out


def delta(length, beta):
    return 8*b((length,)*3, beta)-b((2*length,)*3, beta)


def block_upper(length, beta):
    """Upper-bound formula using the periodic dual sector on the large cube."""
    from math import tanh
    u = tanh(beta)
    weights = [0.]*9
    edges = [(i, i^(1 << axis)) for axis in range(3) for i in range(8)
             if not i & (1 << axis)]
    for mask in range(256):
        k = mask.bit_count()
        internal = sum(bool(mask & (1 << i) and mask & (1 << j)) for i, j in edges)
        weights[k] += u**(6*k-2*internal)
    # Restrict to fewer than half minus spins. This counts each global-flip pair once.
    limit = (2*length)**3//2
    distribution = [1.]
    for _ in range(length**3):
        result = [0.] * min(len(distribution)+8, limit)
        for j, value in enumerate(distribution):
            for k, w in enumerate(weights[:len(result)-j]):
                result[j+k] += value*w
        distribution = result
    return 8*b((length,)*3, beta)-log(sum(distribution))


def twist_defect(dims, beta, axes):
    weights = sectors(dims, beta)
    return 2*sum(v for f,v in weights.items() if sum(f[i] for i in axes)%2)/sum(weights.values())


def audit(beta, length):
    m = (length,)*3
    dd = d(m, 2, beta)
    delta_m = twist_defect(m, beta, (0,))
    delta_double = twist_defect(dbl(m, 2), beta, (0,))
    q = delta_m/2
    B = 1 - sqrt(max(0., 2*exp(-dd)-1))
    A = 2*(dd/(2-3*dd))**2 if 0 < dd < .5 else None
    return dd, delta_m, delta_m/B, delta_double/(2*exp(dd)*q*q), (
        delta_double/A if A is not None else None)


def crossing(fn, threshold, lo, hi, tolerance=1e-5):
    assert fn(lo) <= threshold < fn(hi)
    while hi-lo > tolerance:
        mid = (lo+hi)/2
        if fn(mid) <= threshold:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2, fn(lo), fn(hi)


def reject_l2():
    """Check later intervals using monotonicity of the two positive polynomials."""
    for threshold, start in zip(THRESHOLDS, (.12141, .16039, .18090)):
        pending = [(start, .4)]
        accepted = 0
        while pending:
            lo, hi = pending.pop()
            lower = 8*b((2,)*3, lo) - b((4,)*3, hi)
            if lower > threshold + 1e-9:
                accepted += 1
                continue
            if hi-lo < 1e-8:
                raise ValueError((lo, hi, lower))
            mid = (lo+hi)/2
            pending.extend(((mid,hi), (lo,mid)))
        r = rho((2,)*3, 0, .4)
        q = r/(4+r)
        print(threshold, start, accepted, 4*(-log1p(-2*q*(1-q))), flush=True)


def physical():
    """Convert thresholds using Hasenbusch–Pinn, hep-lat/9310013, tables 7 and 9."""
    from math import tanh
    coeff = (-2,-2,-10,-16,-242/3,-150,-734,-4334/3,-32122/5,-10224,
             -106348/3,53076,3491304/7,74013814/15,27330236,160071418)
    mc = (.638353, .657448, .675699, .6931576, .7098453, .7258015, .7410463)
    rows = (
        ('ordinary L2', 2, (.121398,.160376,.180881)),
        ('FF L2', 2, (.079798,.104022,.116305)),
        ('FF tight L2', 2, (.120524,.157097,.175227)),
        ('ordinary L3, pass', 3, (.3457,.3883,.4080)),
        ('ordinary L3, fail', 3, (.383,.426,.446)),
        ('FF L4', 4, (.369147,.395793,.407565)),
        ('FF tight L4', 4, (.421295,.451828,.465100)),
        ('ordinary L4, fail', 4, (.5331,.5603,.5720)),
    )
    for label, length, betas in rows:
        values = []
        for beta in betas:
            u = tanh(beta)
            k = -.5*log(u)
            if k >= .4074:
                sigma = 2*k + sum(a*u**(2*j) for j,a in enumerate(coeff,2))
            else:
                i = min(int((k-.330)/.005), len(mc)-2)
                if i < 0:
                    i = 0
                frac = (k-(.330+.005*i))/.005
                sigma = 2*k*(mc[i]+frac*(mc[i+1]-mc[i]))
            values.append(length*sqrt(sigma))
        print(label, values)
    for threshold in THRESHOLDS:
        t = sqrt(log(2/expm1(threshold/4)))
        print('linear string', threshold, t, t/sqrt(.104))


def main():
    mode = sys.argv[1]
    if mode == 'roots':
        functions = {
            'ordinary L2': lambda beta: delta(2,beta),
            'FF L2': lambda beta: ff_pair(1,beta)[0],
            'FF tight L2': lambda beta: ff_pair(1,beta)[1],
            'FF L4': lambda beta: ff_pair(2,beta)[0],
            'FF tight L4': lambda beta: ff_pair(2,beta)[1],
            '4d L3': lambda beta: 4*d((3,)*3,2,beta),
            '4d L4': lambda beta: 4*d((4,)*3,2,beta),
        }
        for label, fn in functions.items():
            print(label, [crossing(fn,x,.01,.80) for x in THRESHOLDS], flush=True)
    elif mode == 'audit-extra':
        for n in (2,3,4):
            print('rho at beta=.75', n, rho((n,)*3,0,.75))
        for beta in (.4,.6,.7614):
            defect = twist_defect((4,2,2),beta,(0,))
            rhs = exp(delta(2,beta)-4*d((2,)*3,0,beta))*defect**4/8
            print('T3', beta, twist_defect((4,)*3,beta,(0,))/rhs)
    elif mode == 'physical':
        physical()
    elif mode == 'reject-l2':
        reject_l2()
    elif mode == 'rect3':
        for beta in (.383, .426, .446):
            x, y = d((3,3,3), 0, beta), d((6,3,3), 1, beta)
            print(beta, 4*x, 4*x+2*y, flush=True)
    elif mode == 'block':
        for n in (3,4):
            print(n, [crossing(lambda beta: block_upper(n,beta), x,.05,.7)
                      for x in THRESHOLDS], flush=True)
    elif mode == 'grid':
        for beta in (.2, .3, .4, .5, .6, .7, .75, .7614, .78, .9, 1.2):
            print(beta, delta(2,beta), ff_pair(1,beta), ff_pair(2,beta),
                  *[audit(beta,n) for n in (2,3,4)], flush=True)


if __name__ == '__main__':
    main()
