#!/usr/bin/env python3
"""[coverage-map copy of flux-box/nS_analyze.py: ONLY change = square LxL slices are analysed both as n x n (n = L) and as 2n x 2n (n = L/2)]
n_S(tau) by thermodynamic integration from the plaquette means of the tori S x tau and S x T (any fx_*.jsonl, also k>0 files).  [numerico]
  L(beta) = ln(1+n_S(tau)) = int_0^beta 3 |S| tau (p_{S x tau} - p_{S x T}) db'   (+ O(e^{-T E1}) neglected, declared),  n_S = e^L - 1.
Usage: nS_analyze.py OUTDIR [--tau-ratio 0.5] [--T-ratio 2.0] [--beta 2.66,3.1] [--n 4,6,8] [--mc 400] [--csv FILE]
For each slice S=(Lx,Ly) (n = min(Lx,Ly)) it uses the tori with Lt = tau-ratio*n and T-ratio*n.  Errors of p: max over block merging x1,x2,x4
(chains pooled, as delta-map/analyze.py).  g(beta) = dL/dbeta at the nodes (g(0) = 0 exact);  L at the nodes by quadratic-Lagrange (Simpson)
integration; L at arbitrary beta by integrating a cubic spline of g (errors: Monte Carlo over g_i ~ N(g_i, e_i^2), nodes independent).
'Simpson-spline' = max difference between the two integrations at the nodes (discretisation indicator).  Check n_S(tau) <= 1: L + 2 sigma <= ln 2."""
import sys, glob, json, argparse, collections, numpy as np
from scipy.interpolate import CubicSpline
ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--tau-ratio", type=float, default=0.5); ap.add_argument("--T-ratio", type=float, default=2.0)
ap.add_argument("--beta", default=""); ap.add_argument("--n", default=""); ap.add_argument("--mc", type=int, default=400); ap.add_argument("--csv", default="")
a = ap.parse_args()
D = collections.defaultdict(lambda: collections.defaultdict(list))   # (Lx,Ly,Lt,beta) -> seed -> [(blk,p)]
for f in glob.glob(a.out.rstrip("/") + "/fx_*.jsonl"):
    for l in open(f):
        try: r = json.loads(l)
        except Exception: continue
        D[(r["Lx"], r["Ly"], r["Lt"], round(r["beta"], 4))][r["seed"]].append((r["blk"], r["p"]))
def stat(key):
    ch = D.get(key)
    if not ch: return None
    chains = []
    for sd, v in ch.items(): v.sort(); chains.append(np.array([t[1] for t in v]))
    allp = np.concatenate(chains)
    if len(allp) < 4: return None
    errs = []
    for m in (1, 2, 4):
        bl = np.concatenate([c[: len(c) // m * m].reshape(-1, m).mean(1) for c in chains if len(c) >= m])
        if len(bl) >= 4: errs.append(bl.std(ddof=1) / np.sqrt(len(bl)))
    return allp.mean(), max(errs)
def weights(x):   # quadratic Lagrange cumulative weights, as delta-map/analyze.py
    n = len(x); W = np.zeros((n, n)); iv = np.zeros((n - 1, n))
    for k in range(n - 1):
        t = (k, k + 1, k + 2) if (k % 2 == 0 and k + 2 < n) else (k - 1, k, k + 1) if k >= 1 else (0, 1, min(2, n - 1))
        if len(set(t)) < 3: t = (k, k + 1)
        for i, ti in enumerate(t):
            P = np.poly1d([1.0])
            for j, tj in enumerate(t):
                if j != i: P = P * np.poly1d([1, -x[tj]]) / (x[ti] - x[tj])
            Pi = P.integ(); iv[k, ti] += Pi(x[k + 1]) - Pi(x[k])
    for j in range(1, n): W[j] = iv[:j].sum(0)
    return W
slices = sorted({(k[0], k[1]) for k in D}); rows = []; rng = np.random.default_rng(1)
targets = [float(s) for s in a.beta.split(",") if s]
print(f"{'S':>7} {'tau':>3} {'T':>3} {'beta':>7} {'L=ln(1+nS)':>11} {'+-':>7} {'n_S':>8} {'L+2s<=ln2':>10}  method")
for (Lx, Ly, n) in [(x, y, min(x, y)) for (x, y) in slices] + [(x, y, x // 2) for (x, y) in slices if x == y]:   # coverage-map patch: square slices also as 2n x 2n (n = L/2)
    if a.n and n not in [int(s) for s in a.n.split(",")]: continue
    tau = int(round(a.tau_ratio * n)); T = int(round(a.T_ratio * n)); S = Lx * Ly
    bs = sorted({k[3] for k in D if k[:3] == (Lx, Ly, tau)} & {k[3] for k in D if k[:3] == (Lx, Ly, T)})
    st = [(b, stat((Lx, Ly, tau, b)), stat((Lx, Ly, T, b))) for b in bs]; st = [s for s in st if s[1] and s[2]]
    if len(st) < 3: print(f"{Lx}x{Ly}: not enough nodes ({len(st)}) for tau={tau}, T={T}"); continue
    x = np.array([0.0] + [s[0] for s in st]); g = np.zeros(len(x)); e = np.zeros(len(x)); c = 3 * S * tau
    for i, (b, s1, s2) in enumerate(st, 1): g[i] = c * (s1[0] - s2[0]); e[i] = c * np.hypot(s1[1], s2[1])
    W = weights(x); Ls = W @ g; es = np.sqrt((W ** 2) @ (e ** 2))
    cs = CubicSpline(x, g); sp = cs.antiderivative()
    draws = np.array([CubicSpline(x, g + rng.normal(size=len(x)) * e).antiderivative() for _ in range(a.mc)], dtype=object)
    def L_spline(b): v = np.array([d(b) for d in draws]); return float(sp(b)), float(v.std(ddof=1))
    pts = [(b, Ls[i], es[i], "Simpson (node)") for i, b in enumerate(x) if i > 0 and (not targets)] if not targets else []
    for tb in targets:
        if x[0] <= tb <= x[-1]: v, s = L_spline(tb); pts.append((tb, v, s, "spline integral"))
        else: print(f"{Lx}x{Ly}: beta={tb} outside the nodes [{x[0]}, {x[-1]}]")
    diff = max(abs(sp(b) - Ls[i]) for i, b in enumerate(x))
    for b, L, s, m in pts:
        nS = np.expm1(L); print(f"{Lx:>3}x{Ly:<3} {tau:>3} {T:>3} {b:>7.3f} {L:>11.4f} {s:>7.4f} {nS:>8.4f} {'yes' if L + 2 * s <= np.log(2) else 'NO':>10}  {m}")
        rows.append((Lx, Ly, tau, T, b, L, s, nS, int(L + 2 * s <= np.log(2))))
    print(f"      [{Lx}x{Ly}] max|Simpson-spline| at nodes = {diff:.4f};  nodes {len(x)-1}, beta in [{x[1]}, {x[-1]}]; ln(1+n_S) is at most ~ the value at beta0=1 for the strong-coupling null: L(1.0) = {Ls[list(x).index(1.0)] if 1.0 in x else float('nan'):.4f} +- {es[list(x).index(1.0)] if 1.0 in x else float('nan'):.4f}")
if a.csv and rows: open(a.csv, "w").write("Lx,Ly,tau,T,beta,L,err,n_S,pass2sigma\n" + "\n".join(",".join(f"{v:.8g}" for v in r) for r in rows) + "\n")
