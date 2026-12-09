"""Double diagnostic: 'oracle' Delta(3) with a perfect Z_3 tail.

Z_3 is estimated by the compression to P + shells with unknown (Cauchy-Schwarz)
entries replaced by 0; this is a Rayleigh-Ritz-type estimate, not a bound.
Z_6 is the certified-method lower bound of double6.py (K=4)."""
import sys
import numpy as np
sys.path.insert(0, ".")
import certify as t_interval
import double6
from extended import Arithmetic, Spatial, roots, small_geometry
from tail import buffered_blocks

shells = {0: (8, 10), 1: (7, 9), 2: (7, 9), 3: (6, 8)}
lat, chosen, totals, groups_p, minima = small_geometry(12, "loops")
blocks, extra = buffered_blocks(lat, chosen, shells)
for beta in map(float, sys.argv[1:]):
    ar = Arithmetic(False)
    sp = Spatial(lat, beta, ar)
    tot_p = tot = 0.
    for c in range(4):
        block, add = blocks[c]
        st = block+add
        W, E = sp.matrix(st)
        D = roots(st, beta, ar)
        H = t_interval.sandwich(W, D)
        k = len(block)
        ev = np.linalg.eigvalsh(H)
        tot += np.sum(ev**3)
        if k:
            tot_p += np.sum(np.linalg.eigvalsh(H[:k, :k])**3)
    large = double6.doubled_lower(beta, ar, 4)
    print(f"beta={beta}: Z3(P)~{tot_p:.6f} Z3(P+shells)~{tot:.6f} logZ6_lo={large:.6f} "
          f"Delta_oracle(P)={8*np.log(tot_p)-large:.5f} Delta_oracle(P+shells)={8*np.log(tot)-large:.5f}",
          flush=True)
