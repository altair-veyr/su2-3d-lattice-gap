"""Recombine the archived spin-network bounds with exact rational arithmetic."""
from fractions import Fraction as Q
from itertools import product
import json
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / 'coarse-cert' / 'out'


def load(name):
    return json.loads((ARCHIVE / f'{name}.json').read_text())


def outward(value, places, upper):
    scale = 10**places
    pieces = (ceil if upper else floor)(value * scale)
    whole, fractional = divmod(abs(pieces), scale)
    return f'{"-" if pieces < 0 else ""}{whole}.{fractional:0{places}d}'


def display(x, places=12):
    return f'[{outward(x[0], places, False)}, {outward(x[1], places, True)}]'


def sum_intervals(terms):
    return tuple(map(sum, zip(*terms)))


def log_interval(value, places=19, terms=8):
    """Use log(x)=2 atanh((x-1)/(x+1)), with a geometric remainder."""
    scale = 10**places
    bounds = []
    for rounding, sign in ((floor, -1), (ceil, 1)):
        x = Q(rounding(value * scale), scale)
        z = (x - 1) / (x + 1)
        partial = 2 * sum(z**(2*k+1) / (2*k+1) for k in range(terms))
        rem = 2 * abs(z)**(2*terms+1) / ((2*terms+1) * (1-z*z))
        bounds.append(partial + sign*rem)
    return tuple(bounds)


def sector(row, weight, lower_only=False):
    m, faces, links, cutoff = (row[k] for k in ('m', 'F', 'E', 'EL'))
    assert row['L1'] * row['L2'] == faces and links == 2*faces
    eta = Q(row['eta'])
    assert 0 < eta < 1
    part = row['res'][weight]
    lo = Q(part['lo']) * (1-eta)**(m*faces)
    if lower_only:
        return lo, None
    a = Q(part['hi'])
    rate = Q(row['c1'])**m
    z = Q(cutoff+1, cutoff+1+2*links) / rate
    assert 1 < z < 1/rate
    # Each vertex has at most min(dim E * dim N, dim W * dim S) channels.
    # Bound by the geometric mean and multiply across vertices: each link
    # occurs twice. An unrestricted link then contributes (1-rate*z)^-2.
    tail = z**(-cutoff-1) / (1-rate*z)**(2*links)
    b = Q(row['normW1'])**(m*faces) * (Q(row['trDQ_enum']) + tail)
    if part.get('exactblock'):
        assert m == 2 and weight == 'untw'
        hi = a+b
    else:
        t = Q(float(b/a)**(1 / (m+1))) if a and b else Q(1)
        assert t > 0
        hi = (1+t)**m * a + (1+1/t)**m * b
    return lo, hi * (1+eta)**(m*faces)


def delta(z2, z4):
    lo = log_interval(z2[0]**2 / z4[1])[0] if z4[1] else Q(0)
    hi = log_interval(z2[1]**2 / z4[0])[1]
    assert hi >= 0
    return max(Q(0), lo), hi


def twist(rows, tag, symmetric):
    untw = [sector(row, 'untw') for row in rows]
    tw = [sector(row, 'tw') for row in rows]
    x, y = sum_intervals(untw[:2]), sum_intervals(untw[2:])
    xp, yp = sum_intervals(tw[:2]), sum_intervals(tw[2:])
    den = sum_intervals((x, y))
    neutral = tuple(t/2 for t in sum_intervals((x, xp)))
    raw = neutral[0]/den[1], neutral[1]/den[0]
    archived = tuple(map(Q, load(f'{tag}_c3')['p0']))
    assert raw == archived
    # Extremes of linear-fractional functions over boxes are at corners.
    candidates = [(a+c)/(2*(a+b)) for a,b,c in product(x,y,xp)]
    p_lo, p_hi = min(candidates), max(candidates)
    tight_neutral = neutral
    if symmetric:
        # Z_mag=Z_el implies X'+Y'=X-Y. Use the same identity for neutral Zhat.
        zmag = sum_intervals((xp, yp))
        zel = (x[0]-y[1], x[1]-y[0])
        assert zmag[0] <= zel[1] and zel[0] <= zmag[1]
        candidates = [1-(3*b+d)/(2*(a+b)) for a,b,d in product(x,y,yp)]
        p_lo, p_hi = max(p_lo, min(candidates)), min(p_hi, max(candidates))
        tight_neutral = (max(neutral[0], x[0]-(y[1]+yp[1])/2),
                         min(neutral[1], x[1]-(y[0]+yp[0])/2))
    return raw, (p_lo, p_hi), neutral, tight_neutral


def mlp(p):
    return max(Q(0), -log_interval(p[1])[1]), -log_interval(p[0])[0]


def weighted(terms, weights):
    return sum_intervals(tuple(w*x for x in bounds) for w,bounds in zip(weights, terms))


def audit(b):
    tags = [f'{t}_b{b}_10000_EP{ep}' for t,ep in
            (('A222',10), ('B242',8), ('C442',8))]
    matrices = [[load(f'{tag}_e{e}') for e in range(4)] for tag in tags]
    for rows, geometry in zip(matrices, ((2,2,2,10,16,10), (2,2,4,8,14,10), (4,2,4,8,12,6))):
        for e,row in enumerate(rows):
            assert Q(row['beta']) == Q(b,10000) and row['e'] == e
            assert tuple(row[k] for k in ('L1','L2','m','EP','EL','N')) == geometry
            assert all(row[k] == rows[0][k] for k in ('eta','c1','normW1'))
    combos = [twist(rows, tag, symmetric=i != 1)
              for i,(rows,tag) in enumerate(zip(matrices,tags))]
    w = [weighted([mlp(c[k]) for c in combos], (8,4,2)) for k in (0,1)]
    f = load(f'F42m2_b{b}_10000_EP8_e0')
    e = load(f'E44_b{b}_10000_EP6_e0')
    for row, geometry in ((f,(4,2,2,8,18,6)), (e,(4,4,4,6,8,6))):
        assert Q(row['beta']) == Q(b,10000) and row['e'] == 0
        assert tuple(row[k] for k in ('L1','L2','m','EP','EL','N')) == geometry
    assert f['res']['untw']['exactblock']
    a0,b0,c0 = (sector(rows[0], 'untw') for rows in matrices)
    d1, d2 = delta(a0,b0), delta(sector(f,'untw'),c0)
    d3 = [delta(combos[2][k], sector(e,'untw',lower_only=True)) for k in (2,3)]
    d = [weighted((d1,d2,t), (4,2,1)) for t in d3]
    print(f'beta={b}/10000; C442 eta <= {outward(Q(matrices[2][0]["eta"]), 12, True)}')
    print(f'  W raw {display(w[0])}; dependent ratios + symmetry {display(w[1])}')
    print(f'  d0 components {display(d1)}, {display(d2)}, {display(d3[0])}')
    print(f'  Delta0 raw {display(d[0])}; symmetry {display(d[1])}')
    print(f'  archived W={load(f"W_{tags[0]}")["W"]}; archived Delta0 upper={load(f"d0_b{b}")["hi"]}')
    assert d[0][1] <= Q(load(f'd0_b{b}')['hi'])
    if b in (6129, 6667):
        fresh = json.loads((HERE / f'cube_b{b}.json').read_text())
        assert Q(fresh['beta']) == Q(b,10000)
        fresh_s0 = tuple(map(Q, fresh['S2']['0']))
        assert max(a0[0], fresh_s0[0]) <= min(a0[1], fresh_s0[1])
        refined = weighted((delta(fresh_s0,b0), d2, d3[0]), (4,2,1))
        print(f'  Delta0 with fresh cube S0 {display(refined)}')
        if b == 6667:
            assert d[0][1] > Q('0.001630') >= refined[1]
    if b == 7359:
        assert w[1][0] >= Q('0.0498')
    else:
        assert w[1][1] <= Q('0.0459') and d[1][1] <= Q('0.004')
    if b == 6129:
        assert w[1][0] >= Q('0.024916') and w[1][1] <= Q('0.025634')
        assert d[0][1] <= Q('0.000664')
        mc_table = HERE.parent / 'kappa-coarse' / 'delta_table.txt'
        mc = next(row for row in map(str.split, mc_table.read_text().splitlines())
                  if row[0] == '2' and Q(row[2]) == Q(b,10000))
        peak = Q(load(f'{tags[1]}_c3')['delta_mag'][1])
        gap = (Q(mc[3])-peak)/Q(mc[4])
        assert 0 < gap < 1
        print(f'  B242 mode 1 MC centre above upper endpoint by <= {outward(gap, 3, True)} statistical sigma')
    if b == 6667:
        assert w[0][1] <= Q('0.0363') and d[0][1] <= Q('0.001631')


if __name__ == '__main__':
    for beta in (6129, 6667, 7359):
        audit(beta)
