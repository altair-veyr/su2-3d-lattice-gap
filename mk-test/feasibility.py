"""[stima] Feasibility numbers for the fine side (Wilson, slice transfer matrix) vs the coarse side.
Float only (scipy), no rigour: they explain why the Hoelder tail |W|^2 Tr(D_Q^2) of the slice
method explodes with beta.  sup w = w(1); on an LxL slice |W| = (sup w)^(L^2).
"""
from scipy.special import iv
import math

print(f"{'side':8s} {'beta':>5s} {'c_1':>7s} {'c_1^2':>7s} {'sup w':>8s} {'|W|^2 (2x2)':>12s} {'|W|^2 (4x4)':>12s} {'c_1^20':>9s}")
for beta in (1.5, 1.75, 2.0, 2.5, 3.0):
    for side in ('fine', 'coarse'):
        if side == 'fine':
            c = [iv(n + 1, beta) / iv(1, beta) for n in range(40)]
        else:
            B = 2 * beta
            c = [(iv(n + 1, B) / iv(1, B)) ** 3 for n in range(40)]
        supw = sum((n + 1) ** 2 * c[n] for n in range(40))
        print(f"{side:8s} {beta:5.2f} {c[1]:7.4f} {c[1]**2:7.4f} {supw:8.3f} {supw**8:12.4g} {supw**32:12.4g} {c[1]**20:9.2e}")
