"""Double diagnostic: where Tr|H~|^3 exceeds Tr|H|^3 (not part of any certificate)."""
import sys
import numpy as np
sys.path.insert(0, ".")
import certify as t_interval
from extended import Arithmetic, Spatial, roots, small_geometry
from tail import buffered_blocks, entry_matrix

beta = float(sys.argv[1]) if len(sys.argv) > 1 else 1.5
ar = Arithmetic(False)
lat, chosen, totals, groups_p, minima = small_geometry(14, "loops")
blocks, extra = buffered_blocks(lat, chosen, {0: (8,), 1: (7,), 2: (7,), 3: (6,)})
sp = Spatial(lat, beta, ar)
for c in range(3):
    block, add = blocks[c]
    st = block+add
    Wabs, W = entry_matrix(sp, st, ar)
    D = roots(st, beta, ar)
    H = t_interval.sandwich(Wabs, D)
    k = len(block)
    h, x, cc = H[:k, :k], H[:k, k:], H[k:, k:]
    t0 = np.trace(h@h@h)
    t1 = 3*np.trace(h@x@x.T)
    t2 = 3*np.trace(cc@x.T@x)
    t3 = np.trace(cc@cc@cc)
    vac = 3*h[0, 0]*np.sum(x[0]**2)
    print(c, "TrH3", t0, "3HXX", t1, "vac part", vac, "3CXX", t2, "C3", t3)
    print("  diag C1 max", np.max(np.diag(cc)), "offdiag C1 rowsum max", np.max(cc.sum(1)-np.diag(cc)))
    # entries: vacuum to shell
    print("  x[0] top", np.sort(x[0])[-5:], "sum sq", np.sum(x[0]**2))
