"""RV2F arithmetic and table checks. Read only archived inputs."""
import hashlib
import json
import re
import subprocess
from fractions import Fraction as Q
from math import ceil, factorial, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TEX_BLOB = 'ba02f0986d07e524ca4dddd7bcb2281e37c96812'
OLD = ROOT / 'paper-2026/paper.tex'
ARCHIVE = ROOT / 'full-band-corrected/out'


def quantize(x, digits, direction):
    d = 10**digits
    return Q(direction(x*d), d)


def decimal(x, digits, direction):
    n = int(quantize(x, digits, direction)*10**digits)
    a, b = divmod(abs(n), 10**digits)
    return ('-' if n < 0 else '') + f'{a}.{b:0{digits}d}'


def exp_pair(x, terms=20):
    assert 0 <= x <= 1
    s = sum(x**k / factorial(k) for k in range(terms+1))
    tail = x**(terms+1)/factorial(terms+1)/(1-x/(terms+2))
    return s, s+tail


def log_small(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    n = 32
    s = 2*sum(z**(2*k+1)/(2*k+1) for k in range(n))
    return s, s + 2*z**(2*n+1)/((2*n+1)*(1-z*z))


def log_pair(x):
    assert x > 0
    if x < 1:
        lo, hi = log_pair(1/x)
        return -hi, -lo
    k = 0
    while x > 2:
        x /= 2
        k += 1
    lo, hi = log_small(x)
    a, b = log_small(Q(2))
    return lo+k*a, hi+k*b


def f_upper(u, digits=15, method='archive'):
    # u <= 1/4 is checked below, so e^u <= 1/(1-u) <= 4/3.
    assert 0 <= u <= Q(1, 4)
    if method == 'archive':
        et = sum(u**j/factorial(j) for j in range(1, 13))
        et += u**13/factorial(13)/(1-u/13)
        v = et**2/2
        bound = v/(1-v)
    else:
        _, eh = exp_pair(u)
        v = quantize((eh-1)**2/2, 30, ceil)
        bound = log_pair(1/(1-v))[1]
    return quantize(bound, digits, ceil)


def step(z, digits=15, method='archive'):
    a = f_upper(z, digits, method)
    u2 = 2*z+a
    b = f_upper(u2, digits, method)
    u3 = 4*z+2*a+b
    c = f_upper(u3, digits, method)
    return a, b, c, 4*a+2*b+c, u3


def audit_orbits():
    weights = (4, 2, 1)
    for eps, steps, targets in [(Q('.031'), 1, (496, 2084, 9266)),
                                 (Q('.050'), 2, (1026, 3394, 7583))]:
        limits = tuple(Q(t, 10**6) for t in targets)
        after = []
        midway = Q(0)
        for index, weight in enumerate(weights):
            vertex = [Q(0)]*3
            vertex[index] = eps/weight
            for step_index in range(steps):
                x, y, z = vertex
                assert 4*x+2*y+z <= eps
                a = f_upper(4*x+2*y+z,9)
                b = f_upper(4*y+2*z+a,9)
                c = f_upper(4*z+2*a+b,9)
                vertex = (a,b,c)
                if step_index == 0:
                    midway = max(midway,4*a+2*b+c)
            assert all(v <= lim < Q('.01') for v,lim in zip(vertex,limits))
            after.append(vertex)
        if steps == 2:
            assert midway == Q('.044267520')
        print('Appendix A', str(eps), 'maxima',
              *(decimal(max(v[i] for v in after),9,ceil) for i in range(3)),
              'first-step max total',decimal(midway,9,ceil))


def audit_summary(lines, low):
    groups = [(2, '0', '.5'), (2, '.5', '.6'), (2, '.6', '.7'),
              (4, '.5', '1.425'), (4, '1.425', '1.50')]
    for line, (n, start, end) in zip(lines[892:897], groups):
        span, count, threshold, upper, margin, gap = fields(line)
        rows = [r for (s, a, b), r in low.items()
                if s == n and Q(start) <= a and b <= Q(end)]
        assert tuple(map(Q, (start,end))) == interval(span.split()[0].rstrip('$'))
        assert len(rows) == int(count)
        assert all(r[2] == threshold.replace(r'\ds', 'delta_s') for r in rows)
        assert max(r[1] for r in rows) == Q(upper)
        assert min(r[3] for r in rows) == Q(margin)
        assert min(r[4] for r in rows) == Q(gap) or threshold == '0.031'
    print('Table low: all five counts, thresholds, maxima and margins match replays')


def bound_log(label, x, divisor=1):
    lo, hi = log_pair(x)
    print(label, decimal(lo/divisor, 15, floor), decimal(hi/divisor, 15, ceil))


LOW_LOG = re.compile(r'^CELL ([\[(])([\d.]+), ([\d.]+)\] (?:Delta\(4\) <= )?([\d.]+) < (\S+) +margin >= ([\d.]+) +m_M > ([\d.]+)')


def low_records(path, n):
    result = {}
    for line in path.read_text().splitlines():
        if line.startswith('CELL '):
            m = LOW_LOG.match(line)
            assert m, line
            opening, a, b, bound, thr, margin, gap = m.groups()
            result[(n, Q(a), Q(b))] = (opening, Q(bound), thr, Q(margin), Q(gap))
    return result


def fields(line):
    return [s.strip().strip('$') for s in line.removesuffix('\\\\').split('&')]


def interval(s):
    return Q(s[1:-1].split(',')[0]), Q(s[1:-1].split(',')[1])


def main():
    lines = subprocess.check_output(['git', 'cat-file', 'blob', TEX_BLOB],
                                    cwd=ROOT, text=True).splitlines()
    v1 = OLD.read_text().splitlines()
    low = {}
    for n, name, count in [(2, 'n2', 18), (4, 'ff', 40)]:
        file = f'cells_{name}.log'
        original = (ARCHIVE / file).read_text().splitlines()
        replay = (HERE / file).read_text().splitlines()
        stable = lambda rows: [s for s in rows if not s.startswith('# time ')]
        assert stable(original) == stable(replay), name
        recs = low_records(HERE / file, n)
        assert len(recs) == count
        low.update(recs)
        print(f'{name}: all {count} CELL lines, POINT lines and non-timing summaries identical')
    comparison = (ARCHIVE/'comparison.txt').read_text()
    assert len(re.findall(r'^.+ \| \+0\.000e\+00 \| ', comparison, re.M)) == 58
    audit_summary(lines, low)
    audit_orbits()
    ds, _ = log_pair(Q(98,97))
    bound_log('delta_s', Q(98,97))
    for label, eps in [('all', Q('.050')), ('low', Q('.024798784190'))]:
        for digits, method in [(9, 'archive'), (15, 'archive'), (18, 'log-series')]:
            values = step(eps, digits, method)
            print(label, digits, method, 'a b c H max-argument',
                  ' '.join(decimal(x, 18, ceil) for x in values))
    _, _, c, h, _ = step(Q('.024798784190'), 18, 'log-series')
    assert c <= Q('.005695761148') and h <= Q('.009579844755') < ds
    assert step(Q('.05'), 9)[3] <= Q('.044267520')
    for line in (ARCHIVE/'bh_chain_corrected.out').read_text().splitlines():
        if line.startswith('n0=2 '):
            nums = re.findall(r'\d+\.\d+', line)
            a, b, eps, d4, x0, *_ = nums
            _, _, c_exact, h_exact, _ = step(Q(eps), 18, 'log-series')
            assert c_exact < Q(x0) and h_exact < Q(d4), (a, b)
            _, _, crude_c, crude_h, _ = step(Q(eps))
            if Q(x0) < crude_c or Q(d4) < crude_h:
                print(f'BH log [{a},{b}]: nearest-rounded field below its internal majorant',
                      ', '.join(f'{name} -> {decimal(q,12,ceil)}'
                      for name, shown, q in [('e(4)',Q(x0),crude_c),('Delta(4)',Q(d4),crude_h)]
                      if shown < q))
    print('low symmetric margin >=', decimal(ds-Q('.009579844755'), 15, floor))

    for eps in ('.009579844755', '.009670890603', '.010128943967', '.001531471807'):
        bound_log('ordinary ' + eps, 1/(Q(147,5)*Q(eps)), 4)
    bound_log('worst elementary tension',1/(Q('12.9')*Q('.044888407760')),32)
    assert log_pair(1/(Q('12.9')*Q('.044888407760')))[0]/32 > Q('.01707338')
    assert Q('.024798784190') == max(row[1] for (n,_,b),row in low.items()
                                    if n == 2 and b <= Q('.5'))
    for beta, threshold in ((Q('.0263'),Q('.05')),(Q('.0119'),ds)):
        hand = 72*beta**2+Q(3,2)*beta**4
        assert hand < threshold
        print('hand seed',str(beta), decimal(hand,15,ceil))
    for n in (2,4):
        bound_log(f'new row 2 n={n}', Q(125,62), n)
        bound_log(f'row 3 n={n}', Q(500,147), 4*n)

    for i, line in enumerate(lines, 1):
        if line.startswith('$n_0=') and (' & $[' in line or ' & $(' in line):
            seed, span, bound, thr, margin, gap = fields(line)
            n = int(seed[-1])
            opening, v, t, archive_margin, oldgap = low[(n, *interval(span))]
            assert (span[0], Q(bound), thr.replace(r'\ds', 'delta_s')) == (opening, v, t), i
            exact_lower = {'delta_s': ds, '0.031': Q('.031'), '0.050': Q('.050')}[t] - v
            assert Q(margin) == archive_margin, (i, margin, archive_margin)
            if Q(margin) > exact_lower:
                print(f'L{i}: margin {margin} > lower bound from printed ceiling; '
                      f'from printed ceiling alone use {decimal(exact_lower, 12, floor)}')
            gap_lower = (log_pair(1/(Q(147,5)*v))[0]/n if t == 'delta_s'
                         else log_pair(Q(125,62))[0]/n if t == '0.031'
                         else log_pair(Q(500,147))[0]/(4*n))
            assert Q(gap) <= gap_lower, i
            if Q(gap) != oldgap:
                print(f'L{i}: old replay gap {decimal(oldgap,4,floor)}, '
                      f'paper gap {gap}, independently valid')
    print('Appendix C: matched 58 bounds, thresholds and margins, 58 independently verified gaps')

    high = {}
    worst = None
    for folder in ('band-grid','band-grid-2'):
        for line in (ROOT/folder/'cells-final.log').read_text().splitlines():
            if line.startswith('{'):
                d = json.loads(line)
                cell = tuple(map(Q,d['cell']))
                high[cell] = [d['FF_upper']] + [m if p else '--'
                    for m,p in zip(d['margins_lower'], d['passes'])]
                if cell == (Q('1.74'),Q('1.75')):
                    worst = d
    table = [line for line in lines if re.match(r'^\$\[1\..*?\]\$ & 0\.',line)]
    assert len(high) == len(table) == 33
    for line in table:
        span, *data = fields(line)
        assert data == high[interval(span)] and line in v1, line
    print('Appendix B: all 33 complete rows identical to v1 and both JSONL logs')
    assert worst is not None
    a,b = map(Q,worst['cell'])
    j,p = worst['worst_subinterval'],worst['pieces']
    print('worked cell piece:',j,p, ' endpoints:',
          decimal(a+(b-a)*j/p,7,ceil), decimal(a+(b-a)*(j+1)/p,7,ceil))
    for exact, stated in zip(worst['worst_inputs_upper'],
            ['.02679','.02660','.02825','.06726','.002036','.00000859','.01503','.1136','.000560']):
        print('worked cell upper', exact, '<=', stated, Q(exact) <= Q(stated))
    for i, line in enumerate(lines, 1):
        if not (515 <= i <= 519 or 578 <= i <= 583):
            continue
        _, *data = fields(line)
        if i <= 519:
            _, x, theta, lmb, sigma = data
            gap = plus = '0'
        else:
            x, theta, lmb, gap, sigma, plus = data
        exact_theta = Q('12.9')*Q(x)
        lam_lo, _ = log_pair(1/exact_theta)
        for tag, shown, lower in [('Lambda',lmb,lam_lo),('gap',gap,lam_lo/4),
                                   ('sigma',sigma,lam_lo/32),('sigma+',plus,(lam_lo+Q('.835'))/32)]:
            if Q(shown) > lower:
                print(f'L{i}: {tag} {shown} exceeds proof from printed x0; use '
                      + decimal(lower,len(shown.partition('.')[2]),floor))
        if Q(theta) < exact_theta:
            print(f'L{i}: theta {theta} needs {decimal(exact_theta,6,ceil)}')
    for line in lines:
        match = re.match(r'^([0-9a-f]{64})  (\S+)$', line)
        if match:
            digest, name = match.groups()
            path = ROOT/name
            if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
                print('SHA-256 missing or different:',name)


if __name__ == '__main__':
    main()
