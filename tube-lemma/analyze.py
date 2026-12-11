#!/usr/bin/env python3
"""Analysis of tube_mc outputs.  [numerico]   usage: .venv/bin/python tube-lemma/analyze.py > tube-lemma/out_analysis.txt
Per configuration (n, l_m, tube): F_hat = (FA+FB)/2 per boundary (unbiased estimate of F_D(v) = -log R_D(v), noise variance s_noise^2 = Var(FA-FB)/4);
 J = mean F_hat = E_0[F_D] (Jensen functional, unbiased);  sd_int = sqrt(Var(F_hat) - s_noise^2) (intrinsic spread of F_D over boundaries);
 ER = E_0[exp(-F_hat)] * exp(-s_noise^2/2) (Gaussian noise correction) to be compared with r = 1 - delta;
 q10,q50,q90: quantiles of F_hat (noisy);  P(F>eps): fraction of boundaries with F_hat > eps (noisy: only meaningful when sd_int >~ s_noise);
 P(R>1): fraction with F_hat < 0;  corr(F,wl): correlation of F_hat with sum_y 1/2 tr W_y (holonomy around the block perimeter; it is a function
 of the boundary v only for the "open" tubes; for the "closed" ones the perimeter links are interior).   Errors: standard error over boundaries (boundaries 5 sweeps apart, treated as independent)."""
import glob, os, re, collections, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REF = {(2, 8): 0.14093, (3, 8): 0.02089, (4, 8): 0.00738, (6, 8): 0.00577, (2, 6): 0.29157, (6, 6): 0.10259, (2, 10): 0.07977, (2, 12): 0.04943,
       (2, 16): 0.02356, (2, 20): 0.01341, (2, 28): 0.00578}   # delta from coverage-map/out_twist_table.txt (G2) [N]
grp = collections.defaultdict(list)
for f in sorted(glob.glob(os.path.join(HERE, "out", "n*_s*.txt"))):
    m = re.match(r"n(\d+)_l(\d+)_w(\d+)_v(\d+)_s(\d+)\.txt", os.path.basename(f))
    try: a = np.loadtxt(f, ndmin=2)
    except Exception: continue
    if a.size: grp[tuple(int(x) for x in m.groups()[:4])].append(a)
def beta_of(n, lm):
    A = 1.586 * lm; return (6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
print("n  l_m  beta   tube         Nb    J=E0[F_D]  ±      sd_tot  s_noise sd_int   q10     q50     q90    P(R>1) P(F>.0033) P(F>.1) P(F>.5)   ER(corr) ±      r_ref    F_ref    E0[x0]  E0[fd0]  corr(F,wl)")
for key in sorted(grp, key=lambda k: (k[1], k[0], k[3], k[2])):
    n, lm, w, var = key; a = np.vstack(grp[key]); N = len(a); F = 0.5 * (a[:, 0] + a[:, 1])
    vn = np.var(a[:, 0] - a[:, 1], ddof=1) / 4; vt = np.var(F, ddof=1); si = math.sqrt(max(vt - vn, 0.0))
    R = np.exp(-F) * math.exp(-vn / 2); q = np.quantile(F, [0.1, 0.5, 0.9])
    tube = "FULL" if (var == 1 and w >= n) else f"{'closed' if var == 1 else 'open'} w={w}"
    d = REF.get((n, lm)); rr = f"{1 - d:.5f}  {-math.log(1 - d):.5f}" if d is not None else "   --       --  "
    print(f"{n}  {lm:3d}  {beta_of(n, lm):.4f} {tube:11s} {N:5d}  {F.mean():9.5f} {F.std(ddof=1) / N ** .5:.5f}  {vt ** .5:.4f}  {vn ** .5:.4f}  {si:.4f}  {q[0]:7.4f} {q[1]:7.4f} {q[2]:7.4f}  {np.mean(F < 0):.3f}   {np.mean(F > 0.0033):.3f}     {np.mean(F > 0.1):.3f}   {np.mean(F > 0.5):.3f}   "
          f"{R.mean():.5f} {R.std(ddof=1) / N ** .5:.5f}  {rr}  {a[:, 2].mean():7.3f} {a[:, 3].mean():7.3f}  {np.corrcoef(F, a[:, 4])[0, 1] if a[:, 4].std() > 0 else float('nan'):6.3f}")
