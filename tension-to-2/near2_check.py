"""Tension and gap on [1.986, 2] from the near-2 sub-cells (cells-to-2/out_near2/SUMMARY_near2.txt), 22 Dec 2026.
Reuses the exact-rational functions of the referee's independent checker review-tension-to-2/check.py (import, unchanged): spectral(), conditions().
[cert] given the cell certificates and the hypotheses of paper-new-2026-v2, Prop. ind. Run from the project root:
  nice .venv/bin/python -B tension-to-2/near2_check.py > tension-to-2/near2_check.txt"""
import re, sys
from pathlib import Path
from multiprocessing import Pool
from fractions import Fraction as Q
from math import ceil, floor
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'review-tension-to-2'))
import check as R

def one(a):
    label, x = a
    r, (fin, n), tail = R.spectral(x); mu = min(fin, tail)
    return label, x, mu, [(L, *R.conditions(r, mu, L)) for L in (6, 8)]

if __name__ == '__main__':
    s = (ROOT/'cells-to-2/out_near2/SUMMARY_near2.txt').read_text()
    assert 'NEAR2 COVERED' in s
    near = [('[%.4f, %.4f]' % (int(a)/1e4, int(b)/1e4), Q(max(int(p), int(q)), 10**12))
            for a, b, p, q in re.findall(r'PASS (\d+) (\d+) width \S+ edges <= (\d+)e-12 (\d+)e-12', s)]
    assert len(near) == 3
    s = (ROOT/'cells-to-2/out_n1810/SUMMARY_n1810.txt').read_text()
    old = [('[%.3f, %.3f]' % (int(a)/1e3, int(b)/1e3), Q(max(int(p), int(q)), 10**12))
           for a, b, p, q in re.findall(r'PASS (\d+) (\d+) edges <= (\d+)e-12 (\d+)e-12', s)]
    assert len(old) == 10 and old[-1][0] == '[1.986, 2.000]'
    R.tube_checks()
    jobs = old[:-1] + near
    with Pool(4) as p: res = p.map(one, jobs, chunksize=1)
    ok = True
    for label, x, mu, cs in res:
        print(label, 'e(3) <=', R.decimal(x, 12, ceil), ' gap mu >=', R.decimal(mu, 9, floor))
        for L, r, c in cs:
            print('   L=%d mu*L >= %s ; radii <= %s ; %s' % (L, R.decimal(mu*L, 6, floor), ' '.join(R.decimal(v, 9, ceil) for v in r), 'OK' if all(c) else 'FAIL'))
        ok &= all(cs[0][2])
    print('uniform ceiling e(3) on (1.80, 2] <=', R.decimal(max(x for _, x, _, _ in res), 12, ceil))
    print('uniform gap on (1.80, 2] >=', R.decimal(min(m for _, _, m, _ in res), 9, floor))
    print('L=6 tube on all 12 cells of [1.80, 2]:', 'OK, sigma > 0.101379' if ok else 'FAIL')
