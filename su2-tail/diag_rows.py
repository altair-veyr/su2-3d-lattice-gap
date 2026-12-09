"""Double diagnostic: pieces of the neutral leak bound (not a certificate)."""
import sys
import numpy as np
sys.path.insert(0, ".")
import tail
import extended as ext
from extended import Arithmetic, small_geometry
tail.use_exact()
src = tail.neutral_rows.__code__
beta = float(sys.argv[1])
ar = Arithmetic(False)
lat, chosen, *_ = small_geometry(12, "loops")
ext.VAC_SHELLS = (8, 10)
# re-run the body with prints
import certify as t_interval
from extended import Spatial, roots, abs_matrix, complement_shell
spatial = Spatial(lat, beta, ar); second = Spatial(lat, 2*beta, ar)
eps = ar.eta(beta); r = ar.r(1, beta)
scale = (ar.c0(2*beta)/ar.c0(beta)**2*(1+eps)**2/(1-ar.eta(2*beta)))**lat.area
block = [s for s in chosen if s.center == 0]
W, E = spatial.matrix(block); M2, E2 = second.matrix(block)
D = roots(block, beta, ar); H = t_interval.sandwich(W, D); Hh = np.abs(H)+t_interval.sandwich(E, D)
V = np.abs(t_interval.sandwich(M2*scale - W @ W, D))
u = ext.vacuum_shell_bound(spatial, chosen, beta, r, ar, V[0, 0])
print("H00", Hh[0,0], "u", u, "r^12 Var", r**12*V[0,0], "Var", V[0,0])
shell = complement_shell(lat, tuple(chosen), 0, 8)
mag = np.array([[tail.magnitude(spatial, a, b) for b in shell] for a in block[1:]])
X1 = D[1:, None]*mag*roots(shell, beta, ar)[None, :]
Y = X1 @ X1.T + r**10*V[1:, 1:]
yd = np.diag(Y)
cross = sum(Hh[0, i+1]*np.sqrt(u*yd[i]) for i in range(len(yd)))
print("H00*u", Hh[0,0]*u, "2cross", 2*cross, "rest", np.sum(Hh[1:,1:]*Y),
      "rest X1 part", np.sum(Hh[1:,1:]*(X1@X1.T)), "rest V part", r**10*np.sum(Hh[1:,1:]*V[1:,1:]))
