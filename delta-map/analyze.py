#!/usr/bin/env python3
"""Delta-map analysis: reads OUTDIR/*.jsonl (also partial data) and writes the table Delta(n;beta) +- error.  [numerico]
Delta(n;beta) = 8 log Z_n - log Z_2n = int_0^beta 24 n^3 (p_n - p_2n) db'  (Delta(0)=0; p = <1/2 tr U_p>).
Usage: analyze.py OUTDIR [--n 4,6,8] [--sigma 3] [--thr 0.05] [--beta0 0] [--csv FILE]
Errors: per (beta,N) mean over block means of all chains; error = max over block-merging factors 1,2,4 (autocorrelation-safe);
independent nodes -> variance of the integral = sum W^2 err^2 (W = quadratic/Simpson weights, exact Lagrange on non-uniform grids).
--beta0 B0: assume Delta(B0)=0 (strong-coupling: finite-size terms are O(beta^(n^2)), NOT used by default) and integrate from B0;
the null test int_0^B0 g (value +- error) is always printed."""
import sys, glob, json, argparse, collections, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--n", default="4,6,8"); ap.add_argument("--sigma", type=float, default=3.0)
ap.add_argument("--thr", type=float, default=0.05); ap.add_argument("--beta0", type=float, default=0.0); ap.add_argument("--csv", default="")
a = ap.parse_args()
D = collections.defaultdict(lambda: collections.defaultdict(list))   # (N,beta) -> seed -> [(blk,B,p,p2)]
for f in glob.glob(a.out.rstrip("/") + "/*.jsonl"):
    for l in open(f):
        try: r = json.loads(l)
        except Exception: continue
        D[(r["N"], round(r["beta"], 4))][r["seed"]].append((r["blk"], r["B"], r["p"], r["p2"]))
def stat(N, b):
    ch = D.get((N, b));
    if not ch: return None
    best = 0; tot = 0; chains = []
    for sd, v in ch.items():
        v.sort(); p = np.array([t[2] for t in v]); chains.append((p, v[0][1]))
    allp = np.concatenate([c[0] for c in chains]); Bs = chains[0][1]; nb = len(allp)
    if nb < 4: return None
    mean = allp.mean(); errs = []
    for m in (1, 2, 4):
        bl = np.concatenate([c[0][: len(c[0]) // m * m].reshape(-1, m).mean(1) for c in chains])
        if len(bl) >= 4: errs.append(bl.std(ddof=1) / np.sqrt(len(bl)))
    err = max(errs)
    cm = np.array([c[0].mean() for c in chains]); ce = np.array([c[0].std(ddof=1) / np.sqrt(len(c[0])) if len(c[0]) > 1 else np.nan for c in chains])
    chi2 = np.nansum(((cm - mean) / ce) ** 2) / max(1, len(chains) - 1) if len(chains) > 1 else np.nan
    var_sw = np.mean([t[3] for v in ch.values() for t in v]) - mean ** 2
    tau = Bs * allp.var(ddof=1) / var_sw / 2 if var_sw > 0 else np.nan
    return dict(p=mean, err=err, nblk=nb, nch=len(chains), sweeps=nb * Bs, chi2=chi2, tau=tau)
def weights(x):
    """W[j,k]: Delta(x_j)=sum_k W[j,k] g_k; quadratic Lagrange through the panel (even k: k,k+1,k+2; odd: k-1,k,k+1)."""
    n = len(x); W = np.zeros((n, n)); Wt = np.zeros((n, n))
    iv = np.zeros((n - 1, n))
    for k in range(n - 1):
        t = (k, k + 1, k + 2) if (k % 2 == 0 and k + 2 < n) else (k - 1, k, k + 1) if k >= 1 else (0, 1, min(2, n - 1))
        if len(set(t)) < 3: t = (k, k + 1)
        for i, ti in enumerate(t):
            P = np.poly1d([1.0])
            for j, tj in enumerate(t):
                if j != i: P = P * np.poly1d([1, -x[tj]]) / (x[ti] - x[tj])
            Pi = P.integ(); iv[k, ti] += Pi(x[k + 1]) - Pi(x[k])
        Wt[k + 1:, k] += (x[k + 1] - x[k]) / 2; Wt[k + 1:, k + 1] += (x[k + 1] - x[k]) / 2
    for j in range(1, n): W[j] = iv[:j].sum(0)
    return W, Wt
rows = []; rep = []
for n in [int(s) for s in a.n.split(",")]:
    bs = sorted({b for (N, b) in D if N == n} & {b for (N, b) in D if N == 2 * n})
    st = {b: (stat(n, b), stat(2 * n, b)) for b in bs}; bs = [b for b in bs if st[b][0] and st[b][1]]
    if len(bs) < 3: rep.append(f"n={n}: not enough nodes ({len(bs)})"); continue
    x = np.array([0.0] + bs); g = np.zeros(len(x)); e = np.zeros(len(x)); k24 = 24 * n ** 3
    for i, b in enumerate(bs, 1):
        s1, s2 = st[b]; g[i] = k24 * (s1["p"] - s2["p"]); e[i] = k24 * np.hypot(s1["err"], s2["err"])
    W, Wt = weights(x); dl = W @ g; dt = Wt @ g; de = np.sqrt((W ** 2) @ (e ** 2))
    i0 = int(np.searchsorted(x, a.beta0 - 1e-9)); null = ""
    if a.beta0 > 0 and i0 < len(x) and abs(x[i0] - a.beta0) < 1e-6:
        gn = dl[i0]; en = de[i0]; null = f"null test int_0^{a.beta0} g = {gn:.4f} +- {en:.4f} ({gn/en:.1f} sigma)"
        W0, _ = weights(x[i0:]); dl2 = np.r_[np.zeros(i0), W0 @ g[i0:]]; de2 = np.r_[np.zeros(i0), np.sqrt((W0 ** 2) @ (e[i0:] ** 2))]
        dt = np.r_[np.zeros(i0), weights(x[i0:])[1] @ g[i0:]]; dl, de = dl2, de2
    thr, S = a.thr, a.sigma
    for i, b in enumerate(x):
        s1, s2 = st[b] if b > 0 else (dict(p=0, err=0, sweeps=0, tau=np.nan, chi2=np.nan),) * 2
        rows.append((n, b, s1["p"], s2["p"], g[i], e[i], dl[i], de[i], dt[i], s1["sweeps"], s2["sweeps"], s1["tau"], max(s1["chi2"] if s1["chi2"] == s1["chi2"] else 0, s2["chi2"] if s2["chi2"] == s2["chi2"] else 0)))
    lo = [b for b, d_, s_ in zip(x, dl, de) if d_ + S * s_ < thr]; hi = [b for b, d_, s_ in zip(x, dl, de) if d_ - S * s_ > thr]
    def runs(L):
        out = []; 
        for b in L:
            if out and b in x and x[list(x).index(out[-1][1]) + 1 if list(x).index(out[-1][1]) + 1 < len(x) else -1] == b: out[-1][1] = b
            else: out.append([b, b])
        return ", ".join(f"[{u},{v}]" for u, v in out) or "none"
    rep.append(f"n={n}: nodes {len(bs)}, beta max {x[-1]}; Delta < {thr} at {S:.0f} sigma (Delta+{S:.0f}sigma<{thr}): {runs(lo)};  Delta > {thr} at {S:.0f} sigma: {runs(hi)}; "
               f"max |Simpson-trapezoid| = {np.max(np.abs(dl - dt)):.4f}. {null}")
    if n == 4:
        sel = [(b, d_, s_) for b, d_, s_ in zip(x, dl, de) if 1.5 - 1e-6 <= b <= 1.8 + 1e-6]
        if sel: rep.append("CHECK n=4, beta in [1.5,1.8] (certificate: Delta<1/20): " + "; ".join(f"{b}: {d_:.4f}+-{s_:.4f}" for b, d_, s_ in sel) + "  -> " + ("OK" if all(d_ + S * s_ < thr for _, d_, s_ in sel) else "NOT confirmed at this precision"))
print(f"{'n':>2} {'beta':>6} {'p_n':>10} {'p_2n':>10} {'g=dDelta/db':>12} {'+-':>8} {'Delta':>9} {'+-':>8} {'Delta_trap':>10} {'sweeps_n':>10} {'sweeps_2n':>10} {'tau':>5} {'chi2':>5}")
for r in rows: print(f"{r[0]:>2} {r[1]:>6.3f} {r[2]:>10.6f} {r[3]:>10.6f} {r[4]:>12.4f} {r[5]:>8.4f} {r[6]:>9.4f} {r[7]:>8.4f} {r[8]:>10.4f} {r[9]:>10.3g} {r[10]:>10.3g} {r[11]:>5.2f} {r[12]:>5.2f}")
print(); print("\n".join(rep))
if a.csv:
    open(a.csv, "w").write("n,beta,p_n,p_2n,g,g_err,Delta,Delta_err,Delta_trap,sweeps_n,sweeps_2n,tau,chi2\n" + "\n".join(",".join(f"{v:.8g}" for v in r) for r in rows) + "\n")
