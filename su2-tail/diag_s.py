"""Double estimate (not a bound): Z_3 with the 18 s-states added to P.

s = (2 chi_p chi_q - rho)/sqrt(3) for adjacent faces p, q.  Entries that
extended.py can only bound (Cauchy-Schwarz) are set to their midpoint 0.
Used to show that, with the present Z_6 lower bound, a perfect tail cannot
certify beta >= 1.75."""
import sys
from collections import Counter
from itertools import combinations
from math import prod
import numpy as np
sys.path.insert(0, ".")
import certify as t_interval
import double6
from extended import Arithmetic, Spatial, State, roots, small_geometry

lat, chosen, totals, groups_p, minima = small_geometry(12, "loops")


def val(x):
    return x[0] if isinstance(x, tuple) else x


for beta in map(float, sys.argv[1:]):
    ar = Arithmetic(False)
    sp = Spatial(lat, beta, ar)
    r = lambda n: ar.r(n, beta)
    zs = []
    for c in range(4):
        block = [s for s in chosen if s.center == c]
        if not block:
            continue
        W, E = sp.matrix(block)
        D = roots(block, beta, ar)
        H = t_interval.sandwich(W, D)
        if c:
            zs.append(np.sum(np.linalg.eigvalsh(H)**3))
            continue
        pairs = [(p, q) for p, q in combinations(range(9), 2)
                 if (lat.boundaries[p] & lat.boundaries[q]).bit_count() == 1]
        S = []
        for p, q in pairs:
            labels = tuple(a+b for a, b in zip(lat.labels(lat.boundaries[p]), lat.labels(lat.boundaries[q])))
            S.append((State(labels, faces=((p, 1), (q, 1))), State(labels, rectangle=(p, q)), labels))
        k, m = len(block), len(S)
        Wx = np.zeros((k+m, k+m))
        Wx[:k, :k] = W
        for j, (a, b, _) in enumerate(S):
            for i, x in enumerate(block):
                Wx[i, k+j] = Wx[k+j, i] = (2*val(sp.pair(x, a))-val(sp.pair(x, b)))/3**.5
            for jj, (a2, b2, _) in enumerate(S[:j+1]):
                v = (4*val(sp.pair(a, a2))-2*val(sp.pair(a, b2))-2*val(sp.pair(b, a2))+val(sp.pair(b, b2)))/3
                Wx[k+j, k+jj] = Wx[k+jj, k+j] = v
        ds = np.array([np.sqrt(prod(r(n)**cnt for n, cnt in Counter(l).items())) for _, _, l in S])
        Dx = np.concatenate([D, ds])
        Hx = Dx[:, None]*Wx*Dx[None, :]
        z0 = np.sum(np.linalg.eigvalsh(H)**3)
        z1 = np.sum(np.linalg.eigvalsh(Hx)**3)
        zs.append(z1)
        print(f"  neutral: P {z0:.6f}  P+s {z1:.6f}", flush=True)
    large = double6.doubled_lower(beta, ar, 4)
    z = sum(zs)
    print(f"beta={beta}: Z3_est={z:.6f}  logZ6_lo={large:.6f}  Delta_est={8*np.log(z)-large:.5f}", flush=True)
