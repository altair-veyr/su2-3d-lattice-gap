"""Double diagnostic: inflation of Tr H^3 from |H| and Cauchy-Schwarz radii."""
import sys
import numpy as np
sys.path.insert(0, ".")
import certify as t_interval
from extended import Arithmetic, Spatial, roots, small_geometry

lat, chosen, *_ = small_geometry(12, "loops")
for beta in map(float, sys.argv[1:]):
    ar = Arithmetic(False)
    sp = Spatial(lat, beta, ar)
    for c in range(3):
        block = [s for s in chosen if s.center == c]
        W, E = sp.matrix(block)
        D = roots(block, beta, ar)
        H0 = t_interval.sandwich(W, D)
        R = t_interval.sandwich(E, D)
        A = np.abs(H0)+R
        old = np.trace(A@A@A)
        exact0 = np.trace(H0@H0@H0)
        absonly = np.trace(np.abs(H0)@np.abs(H0)@np.abs(H0))
        H2 = H0@H0
        exp = exact0 + 3*np.sum(np.abs(H2)*R) + 3*np.sum(np.abs(H0)*(R@R)) + np.trace(R@R@R)
        rho = np.linalg.norm(R, 2)
        ev = np.clip(np.linalg.eigvalsh(H0), 0, None)
        weyl = np.sum((ev+rho)**3)
        print(f"beta={beta} c={c} n={len(block)} TrH0^3={exact0:.7f} Tr|H0|^3={absonly:.7f} "
              f"Tr(|H0|+R)^3={old:.7f} expansion={exp:.7f} weyl={weyl:.7f} negmass={np.sum(np.abs(H0)-H0)/2:.2e}")
