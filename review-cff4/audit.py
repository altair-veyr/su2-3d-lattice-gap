"""Sensibilità del bilancio e confronto con dati MC archiviati."""
import ast
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
import json
from math import exp, hypot, sqrt
from pathlib import Path
import runpy
import sys

here = Path(__file__).resolve().parent
author = here / 'certify-ff'
sys.path.insert(0, str(author))
cff4 = runpy.run_path(str(author / 'assemble-cff4.py'))
aggregate = cff4['aggregate']
cff3_file = author / 'assemble-cff3.py'
cff3_source = cff3_file.read_text().replace('(HERE/"assemble.py").read_text()', 'SOURCE')
assembler_source = (author / 'assemble.py').read_text()
I = cff4['I']


def ff_rational(inputs):
    """Independent upper-only evaluation using positive rational series."""
    def up(q):
        return F(-((-q * 10**30).__floor__()), 10**30)

    def e(x):
        x = up(x)
        assert 0 <= x < 1
        term = total = F(1)
        for k in range(1, 25):
            term *= x / k
            total += term
        q = x / 25
        return up(total + term * q / (1 - q))

    def minus_log_1m(x):
        x = up(x)
        assert 0 <= x < 1
        return up(sum(x**k / k for k in range(1, 25)) + x**25 / (25 * (1 - x)))

    def log_1p(x):
        return minus_log_1m(x / (1 + x))

    def G(x, r):
        return minus_log_1m(((1 + r*r)*e(x)-1)**2)

    def charge(r, g):
        return min(F(1), up(2*r*r*e(g)))

    x, y, z, r0, r1, r2, r3, r4, remainder = inputs
    a, gy, gx = G(z, r2), G(y, r1), G(x, r0)
    B = 2*z + a + 2*log_1p(r3*r3)
    rb = charge(r2, gy)
    b = G(B, rb)
    C = 2*B + b + 2*log_1p(charge(r3, gy)**2)
    d = G(2*y + gy + 2*log_1p(r4*r4), charge(r1, gx))
    c = G(C, charge(rb, d))
    return 4*a + 2*b + c + 8*log_1p(remainder)


def run(beta, caps, *, remove=(), zero=(), source=assembler_source):
    for line in remove:
        assert source.count(line) == 1
        source = source.replace(line, '', 1)
    marker = '    print("beta",beta)'
    source = source.replace(marker, """    print('Exact endpoint grid', [(zlo[i].lo,zhi[i].hi,plo[i].lo,phi[i].hi) for i in range(4)])
""" + marker)
    marker = '    vals = (*defects,*weights,R)'
    source = source.replace(marker, marker + "\n    print('Exact FF grid', [v.hi for v in vals])")
    ns = {'__file__': str(cff3_file), 'SOURCE': source}
    exec(compile(cff3_source, str(cff3_file), 'exec'), ns)
    if zero:
        original = ns['aggregate']

        def variant(data, rayleigh_logs, direct_log, added_z, correction):
            ns['BETA'] = beta
            ray = rayleigh_logs[beta]
            if 'rayleigh' in zero:
                ray = []
            if 'manual-rayleigh' in zero:
                ray = ray[1:]
                direct_log = ray[0] if ray else I(0)
            original(data, {beta: ray}, direct_log if 'direct' not in zero else I(0),
                     added_z if 'added' not in zero else I(0),
                     correction if 'mixed' not in zero else I(0))

        ns['aggregate'] = variant
    aggregate.__globals__['CFF3'] = ns
    out = StringIO()
    with redirect_stdout(out):
        endpoints, _ = aggregate(beta, caps)
    lines = out.getvalue().splitlines()
    result = next(x for x in lines if x.startswith(('FF upper ', 'Outside ')))
    grid = ast.literal_eval(next(x.removeprefix('Exact endpoint grid ') for x in lines
                                 if x.startswith('Exact endpoint grid ')))
    ff_grid = ast.literal_eval(next(x.removeprefix('Exact FF grid ') for x in lines
                                    if x.startswith('Exact FF grid ')))
    return result.split(' margins')[0], endpoints, grid, ff_grid


for beta in (F(7, 4), F(3, 2)):
    caps = cff4['read_caps'](author / 'temple-cff4.log')
    plain = caps.copy()
    if beta == F(7, 4):
        caps.update(cff4['read_caps'](author / 'refined-temple-cff4.log'))
    upper_444 = '    if beta == Fraction(3,2):\n        zhi[3] = upper_min(zhi[3], exp_upper(I("0.441969999048109439")))\n'
    charge_444 = '    if beta == Fraction(3,2):\n        delta[3] = [upper_min(delta[3][0],capped(2*charge44(beta,control)/zlo[3]))]*3\n'
    base, before, grid_before, _ = run(beta, {})
    final, after, grid_after, ff_grid = run(beta, caps)
    print(beta, 'base', base, 'CFF4', final, 'r10', run(beta, plain)[0])
    for key in before:
        for (lo, hi), (newlo, newhi) in zip(before[key], after[key]):
            assert F(lo) <= F(newlo) <= F(newhi) <= F(hi)
    for old_grid, new_grid in zip(grid_before, grid_after, strict=True):
        for i in (0, 2):
            assert old_grid[i] <= new_grid[i] <= new_grid[i+1] <= old_grid[i+1]
    print('all intervals contained on the exact integer grid')
    scale = I(1).hi
    bound = ff_rational([F(tick, scale) for tick in ff_grid])
    ticks = -((-bound * 10**9).__floor__())
    independent = f'{ticks // 10**9}.{ticks % 10**9:09d}'
    assert final == 'FF upper ' + independent
    print('independent rational FF upper', independent)
    for m in (0, 1):
        variant = dict(caps)
        variant[beta,m] = I(100)
        print('without Temple', m, run(beta, variant)[0])
    for name in (('direct', 'added', 'mixed') if beta == F(7,4) else ('direct', 'manual-rayleigh', 'rayleigh',)):
        print('without', name, run(beta, caps, zero=(name,))[0])
    if beta == F(3,2):
        print('without direct + all Rayleigh', run(beta, caps, zero=('direct','rayleigh'))[0])
        for name, line in [('Z444 cap', upper_444), ('charge444', charge_444)]:
            print('without', name, run(beta, caps, remove=(line,))[0])
    else:
        print('without direct + inherited Rayleigh',
              run(beta, caps, zero=('direct','rayleigh'))[0])

    project = json.loads((here / 'fluxfree-L4' / 'analysis_out.json').read_text())
    lrs, errors, ds, de = project[str(float(beta))]['raw']

    def average(shape, weights):
        lr, err = lrs[shape], errors[shape]
        values = {k: w * exp(lr[k]) / 8 for k, w in weights.items()}
        return 1/8 + sum(values.values()), sqrt(sum((v * err[k])**2 for k, v in values.items()))

    m422, e422 = average('(4, 2, 2)', {'1':1,'2':2,'3':2,'6':1,'7':1})
    m222, e222 = average('(2, 2, 2)', {'1':3,'3':3,'7':1})
    relative = m422 / m222**2 * exp(-ds[0])
    relative_error = relative * sqrt((e422/m422)**2 + (2*e222/m222)**2 + de[0]**2)
    lo_z, hi_z = map(float, after['(4, 2, 2)'][0])
    lo_p0, hi_p0 = map(float, after['(2, 2, 2)'][1])
    lo_p, hi_p = map(float, after['(4, 2, 2)'][1])
    print('MC m422', m422, e422, 'vs interval', lo_p/hi_z, hi_p/lo_z)
    print('MC P422/P222^2', relative, relative_error,
          'vs interval', lo_p/hi_p0**2, hi_p/lo_p0**2)
    if beta == F(3,2):
        print('MC P422', 1.19452*m422, hypot(1.19452*e422, .00078*m422))
        archive = here / 'mc_422_r.out'
        if archive.is_file():
            line = next(row for row in archive.read_text().splitlines() if row.startswith('ratios '))
            ratios = [tuple(map(float, pair.split('+-'))) for pair in line.split()[1:]]
            value = 1.19452 * sum(estimate for estimate, _ in ratios) / 8
            error = hypot(.00078 * sum(estimate for estimate, _ in ratios) / 8,
                          1.19452 * sum(err for _, err in ratios) / 8)
            print('MC P422 from review-cff2 twists', value, error)

# The positive Taylor terms give a rational strict lower bound on the threshold.
s = sum(F(1, k * 98**k) for k in range(1, 6))
assert s - F('0.008816712') > F('0.001439788')
print('symmetric margin > 0.001439788 by rational comparison')
