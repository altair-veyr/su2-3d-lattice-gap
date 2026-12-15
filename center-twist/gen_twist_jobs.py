#!/usr/bin/env python3
"""Job file (backgrounds/bkg_queue.sh format  NAME|script args,  OUT -> OUTDIR) for the centre-twist measurement + budget. [stima]
Usage:
  gen_twist_jobs.py JOBFILE [--set prod|pilot|sc] [--root <project root>/] [--n 4,6,8] [--lm 6,7,8,9,10,11] [--near 7,8,9]
                    [--sig 1e-3] [--sig-near 3e-4] [--sig-aux 2e-3] [--nlam 17] [--kc 0.75] [--csite 1e-6] [--budget 900] [--doubles]
prod: for every n and ℓ_m, beta from flux-box/gen_flux_jobs.py (ℓ_m = L m/1.586, a m = 6.3/β (1 + 0.9/β)), tori with time = third axis, t = n:
      G1 = n,n,n mode 1 | G2 = n,2n,n mode 1 (flux along the short side, stack 2n) | G3 = n,2n,n mode 2 (stack n) | G4 = 2n,2n,n mode 1 (stack 2n)
      [--doubles: also G1d, G2d (mode 3)].  nlam uniform nodes on [-1,1] (Simpson), one chain per node.
      Target sigma(delta): sig-near on G1, G2 for n in {4,6} and ℓ_m in --near; sig on G1, G2 otherwise; sig-aux on G3, G4 (small in the model).
      Sweeps per torus: N = kc beta^2 n_stack / sigma^2 (pilot: K/n_stack = sigma_F^2 * sweeps ≈ 0.57-0.75 beta^2 with the improved estimator,
      twist_analyze.py), split over the nodes in proportion to the Simpson weights; cost = (N + nlam*therm) * volume * csite
      (csite = 1.0 µs/site-sweep: 0.48 measured on the laptop, 1 thread, x2 for 24 parallel jobs).  Groups are taken in priority order (n=4,6 near > n=4,6 rest > n=8 near > n=8 rest) until --budget.
pilot / sc: the local runs of README "Misura" (pilot: n = 4 at ℓ_m = 7, 8, 9 and n = 6 at ℓ_m = 8; sc: strong-coupling check on 2x3x2).
Paths: the script path in the job lines is ROOT/center-twist/run_twist.py (ROOT = workstation project root by default)."""
import argparse, math
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("jobfile"); ap.add_argument("--set", default="prod"); ap.add_argument("--root", default="<project root>/")
ap.add_argument("--n", default="4,6,8"); ap.add_argument("--lm", default="6,7,8,9,10,11"); ap.add_argument("--near", default="7,8,9")
ap.add_argument("--sig", type=float, default=1e-3); ap.add_argument("--sig-near", type=float, default=3e-4); ap.add_argument("--nlam", type=int, default=17)
ap.add_argument("--kc", type=float, default=0.75, help="K/n_stack = kc*beta^2 (pilot, improved estimator)"); ap.add_argument("--csite", type=float, default=1.0e-6)
ap.add_argument("--sig-aux", type=float, default=2e-3)
ap.add_argument("--budget", type=float, default=900.0); ap.add_argument("--doubles", action="store_true"); ap.add_argument("--therm", type=int, default=1000)
a = ap.parse_args()
RUN = f"{a.root}/center-twist/run_twist.py"
def beta_of(n, lm):  # = flux-box/gen_flux_jobs.py
    A = 1.586 * lm; return (6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
lams = np.linspace(-1, 1, a.nlam)
W = np.ones(a.nlam); W[1:-1:2] = 4; W[2:-1:2] = 2           # Simpson weights
def job(tag, beta, Lx, Ly, Lt, mode, lam, nbl, B, therm, chain=1):
    return f"{tag}l{lam:+.3f}|{RUN} OUT {beta:.4f} {Lx} {Ly} {Lt} {mode} {lam:.6f} {chain} {nbl} {B} {therm} 1"

lines = []
if a.set == "sc":     # strong coupling: torus 2x3x2, modes 1, 2 at beta = 0.75, 1, 1.5, 2 and mode 3 at 1.5; 9 nodes, 30 blocks x 8000 sweeps
    for beta, mode in [(b, m) for b in (0.75, 1.0, 1.5, 2.0) for m in (1, 2)] + [(1.5, 3)]:
        for l in np.linspace(-1, 1, 9): lines.append(job(f"sc_b{beta}_m{mode}", beta, 2, 3, 2, mode, l, 30, 8000, 2000))
elif a.set == "pilot":  # n = 4: G1-G4 at ℓ_m = 8, G1-G2 at ℓ_m = 7, 9; n = 6: G1 at ℓ_m = 8; 16 blocks x 1000 sweeps per node
    for n, lm, geos in ((4, 7, "12"), (4, 8, "1234"), (4, 9, "12"), (6, 8, "1")):
        b = beta_of(n, lm)
        G = {"1": (n, n, n, 1), "2": (n, 2 * n, n, 1), "3": (n, 2 * n, n, 2), "4": (2 * n, 2 * n, n, 1)}
        for gch in geos:
            Lx, Ly, Lt, mode = G[gch]
            for l in lams: lines.append(job(f"pi_n{n}l{lm}G{gch}", b, Lx, Ly, Lt, mode, l, 16, 1000, 500))
else:
    groups = []
    near_set = {int(v) for v in a.near.split(",")}
    for n in (int(v) for v in a.n.split(",")):
        for lm in (int(v) for v in a.lm.split(",")):
            near = lm in near_set
            pr = (0 if near else 1) + (2 if n >= 8 else 0)
            b = beta_of(n, lm); geo = {"G1": (n, n, n, 1), "G2": (n, 2 * n, n, 1), "G3": (n, 2 * n, n, 2), "G4": (2 * n, 2 * n, n, 1)}
            if a.doubles: geo.update({"G1d": (n, n, n, 3), "G2d": (n, 2 * n, n, 3)})
            jl, cost, sigs = [], 0.0, {}
            for gname, (Lx, Ly, Lt, mode) in geo.items():
                nst = (Ly if mode & 1 else 0) + (Lx if mode & 2 else 0)
                if gname in ("G3", "G4"): sig = a.sig_aux
                else: sig = a.sig_near if (near and n <= 6) else a.sig
                sigs[gname] = sig
                N = a.kc * b * b * nst / sig ** 2          # total measurement sweeps over the lambda nodes
                therm = a.therm * (2 if n >= 8 else 1)
                for i, l in enumerate(lams):               # sweeps per node proportional to the Simpson weight
                    per = N * W[i] / W.sum()
                    B = max(100, int(10 ** math.floor(math.log10(max(per / 20, 1)))))   # >= 20 blocks per node ...
                    B = min(B, max(100, int(10 ** math.floor(math.log10(300 / (Lx * Ly * Lt * a.csite))))))  # ... and <= ~5 min per block
                    nbl = max(20, int(math.ceil(per / B)))
                    c = (nbl * B + therm) * Lx * Ly * Lt * a.csite / 3600; cost += c
                    jl.append((c, job(f"tw_n{n}l{lm}{gname}", b, Lx, Ly, Lt, mode, l, nbl, B, therm)))
            groups.append((pr, n, lm, b, cost, jl, sigs))
    groups.sort(key=lambda g: (g[0], g[1], abs(g[2] - 8)))
    tot = 0.0; kept = []
    print(f"K/n_stack = {a.kc} beta^2 (pilot), csite = {a.csite:.2e} s/site-sweep, nlam = {a.nlam}; sigma(delta): G1,G2 near (n<=6) {a.sig_near:g}, "
          f"G1,G2 otherwise {a.sig:g}, G3,G4 {a.sig_aux:g}; budget {a.budget:g} core-h")
    print(" prio  n  ℓ_m   beta     core-h   cumulative  kept")
    for pr, n, lm, b, cost, jl, sigs in groups:
        keep = tot + cost <= a.budget
        if keep: tot += cost; kept += jl
        print(f"  {pr}   {n:>2} {lm:>3}  {b:7.4f}  {cost:8.1f}   {tot:9.1f}    {'yes' if keep else 'no'}")
    kept.sort(key=lambda t: -t[0]); lines = [l for _, l in kept]
    print(f"{len(lines)} jobs, ~{tot:.0f} core-hours, ~{tot/24:.1f} h wall with 24 jobs (longest job ~{kept[0][0] if kept else 0:.1f} h)")
open(a.jobfile, "w").write(f"# centre-twist jobs ({a.set}): NAME|script args  (gen_twist_jobs.py)\n" + "\n".join(lines) + "\n")
print(f"wrote {len(lines)} jobs to {a.jobfile}")
