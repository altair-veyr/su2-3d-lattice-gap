#!/usr/bin/env python3
"""Job file for n_S(tau) by thermodynamic integration (plaquette-only runs, k=0).  [numerico]
  ln(1+n_S(tau)) = ln Z(S x tau) - (tau/T) ln Z(S x T) + O(e^{-T E_1}),   Z(S x tau) = Tr e^{-tau H_S} on the torus S x tau (periodic),
  d/dbeta ln Z(Lx,Ly,Lz) = 3 Lx Ly Lz p  (3 V plaquettes, p = <1/2 tr U_p> averaged over all plaquettes)
  => d/dbeta ln(1+n_S) = 3 |S| tau (p_{S x tau} - p_{S x T}),  |S| = Lx Ly   (ln Z = 0 at beta = 0 with Haar measure).
Usage: nS_jobs.py OUTDIR JOBFILE [--n 4,6,8] [--lm 8,9,10,11] [--h 0.25] [--sigma 0.03] [--chains 4] [--T 2.0] [--tau 0.5] [--bmax X]
OUTDIR must be absolute (bkg_queue.sh convention: lines NAME|script args).  Slices S = n x n, 2n x n, 2n x 2n; tau = 0.5 n, T = 2 n (lattice units;
n even needed for tau = n/2).  Nodes: beta = 0 (no run), 0.5, 1.0, then step h up to the largest requested beta (grid up to +h; Simpson-friendly even count).
Sweeps per node are chosen so that the Simpson error of ln(1+n_S) at beta_max is about --sigma: var = sum_j W_j^2 * 3|S|tau v(1+tau/T) * 2 tau_int / sweeps."""
import os, sys, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("jobfile")
ap.add_argument("--n", default="4,6,8"); ap.add_argument("--lm", default="8,9,10,11"); ap.add_argument("--h", type=float, default=0.25)
ap.add_argument("--sigma", type=float, default=0.03); ap.add_argument("--chains", type=int, default=4); ap.add_argument("--T", type=float, default=2.0); ap.add_argument("--tau", type=float, default=0.5)
ap.add_argument("--therm", type=int, default=1000); ap.add_argument("--B", type=int, default=0); ap.add_argument("--bmax", type=float, default=0.0)
a = ap.parse_args()
C_SITE = 1.0e-6   # s per site-sweep, HB + 1 OR + plaquette on the workstation-like node incl. 24-job slowdown (laptop small tori: ~0.5-0.8e-6; see README)
TAU2 = 1.4
def beta_of(n, lm):  # l_m = L m / 1.586, a m = 6.3/beta (1 + 0.9/beta), L = n a  ->  1.586 lm beta^2 - 6.3 n beta - 5.67 n = 0
    A = 1.586 * lm; return (6.3 * n + np.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
def var_pl(b): return np.interp(b, [0, 1, 2, 3, 6, 9], [.25, .228, .19, .136, .030, .02])
def simpson_w(x):
    w = np.zeros(len(x))
    for k in range(0, len(x) - 2, 2):
        h0, h1 = x[k+1] - x[k], x[k+2] - x[k+1]; H = h0 + h1
        w[k] += H / 6 * (2 - h1 / h0); w[k+1] += H / 6 * H * H / (h0 * h1); w[k+2] += H / 6 * (2 - h0 / h1)
    return w
jobs = []; tot = 0.0; lines = []
for n in [int(s) for s in a.n.split(",")]:
    tau = int(round(a.tau * n)); T = int(round(a.T * n)); assert tau >= 1 and T > tau
    bt = [beta_of(n, float(l)) for l in a.lm.split(",")]; bmax = a.bmax or max(bt)
    x = [0.0, 0.5, 1.0]
    while x[-1] < bmax - 1e-9: x.append(round(x[-1] + a.h, 4))
    if (len(x) % 2 == 0): x.append(round(x[-1] + a.h, 4))
    x = np.array(x); w = simpson_w(x)
    for (Lx, Ly) in ((n, n), (2 * n, n), (2 * n, 2 * n)):
        S = Lx * Ly; v = var_pl(x)
        # variance of integral per sweep (equal sweeps at all nodes): sum_j W_j^2 3 S tau v_j (1 + tau/T) 2 tau_int  [nodes j>=1]
        c = np.sum(w[1:] ** 2 * 3 * S * tau * v[1:] * (1 + tau / T) * TAU2)
        sw = int(np.ceil(c / a.sigma ** 2)); sw = max(sw, 4 * 2000)   # sweeps per node (all chains together)
        B = a.B or 200 * 2 ** max(0, int(np.ceil(np.log2(max(sw, 1) / (a.chains * 200 * 40)))))
        nbl = max(10, int(np.ceil(sw / (a.chains * B))))
        for b in x[1:]:
            for Lz in (tau, T):
                for ch in range(1, a.chains + 1):
                    cost = Lx * Ly * Lz * nbl * B * C_SITE / 3600; tot += cost
                    lines.append((cost, f"nSn{n}S{Lx}x{Ly}z{Lz}b{b:.4f}c{ch}|{HERE}/run_flux.py {a.out} {b:.4f} {Lx} {Ly} {Lz} {ch} {nbl} {B} {a.therm} 1 0 0 0.5"))
        print(f"n={n} S={Lx}x{Ly} tau={tau} T={T}: {len(x)-1} nodes up to beta={x[-1]}, {nbl*B*a.chains} sweeps/node (B={B}), target sigma(ln(1+n_S)) ~ {a.sigma}; target betas "
              + ", ".join(f"{b:.3f}" for b in bt))
lines.sort(key=lambda t: -t[0])
open(a.jobfile, "w").write("# nS jobs: NAME|script args (nS_jobs.py)\n" + "\n".join(l for _, l in lines) + "\n")
print(f"{len(lines)} jobs, ~{tot:.1f} core-hours")
