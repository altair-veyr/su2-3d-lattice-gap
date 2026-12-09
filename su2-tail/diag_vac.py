"""Double diagnostic: per-label vacuum leakage in shells 8 and 10 (not a certificate)."""
import sys
from collections import Counter, defaultdict
from math import prod
sys.path.insert(0, ".")
import extended as X
from extended import Arithmetic, Spatial, State, small_geometry, neutral_shell, support, upper, sqrt

beta = float(sys.argv[1])
ar = Arithmetic(False)
lat, chosen, totals, groups, minima = small_geometry(12, "loops")
sp = Spatial(lat, beta, ar)
r = ar.r(1, beta)
vacuum = State(lat.labels(0))
for energy in (8, 10):
    acc = defaultdict(float)
    cnt = Counter()
    for labels, dim in neutral_shell(lat, tuple(chosen), energy):
        regions = lat.regions(support(labels))
        faces = tuple(m.bit_length()-1 for m in regions if m.bit_count() == 1)
        shared = (lat.boundaries[faces[0]] & lat.boundaries[faces[1]]) if len(faces) == 2 else 0
        allf = max(labels) == 1
        kind = (tuple(sorted(Counter(n for n in labels if n).items())), tuple(sorted(m.bit_count() for m in regions)))
        if (energy == 8 and shared.bit_count() == 1 and labels == tuple(a+b for a, b in zip(
                lat.labels(lat.boundaries[faces[0]]), lat.labels(lat.boundaries[faces[1]])))):
            a = State(labels, faces=tuple((p, 1) for p in faces))
            b = State(labels, rectangle=faces)
            coeff = (2*sp.pair(vacuum, a)-sp.pair(vacuum, b))/3**.5
            kind = ("s-state",)
        else:
            omit = (len(faces) == 2 and not shared and allf and any(
                s.labels == labels and s.faces == tuple((p, 1) for p in faces) for s in chosen))
            coeff = sp.allowed_marginal(vacuum.labels, labels, 1.0, omit)
        d = prod(ar.r(n, beta)**k for n, k in Counter(labels).items())
        acc[kind] += dim*d*coeff**2
        cnt[kind] += dim
    tot = sum(acc.values())
    print("E", energy, "total", tot)
    for k, v in sorted(acc.items(), key=lambda kv: -kv[1])[:8]:
        print("   ", k, cnt[k], f"{v:.3e}", f"{v/tot:.2f}")
