#!/usr/bin/env python3
"""kappa_eff from the output of center-twist/twist_analyze.py (format of out_partial_10dic.txt).  [numerico]
For a coarse torus n0 x 2n0 x n0 (mode 1) and a fine torus n x 2n x n (mode 1): for every fine l_m with measured delta_fine > 0, find l' with
delta_coarse(l') = delta_fine(l_m) (C = 1) and kappa_eff = l'/l_m.  l_m = 3.972 n/beta (1 + 0.9/beta) (same as twist_analyze.ell_m = flux-box).
Two interpolations of log(delta_coarse) in l_m:  'pw' = piecewise linear through the measured points (only points with delta > 2 sigma),
'sm' = weighted cubic fit of log delta (weights delta/sigma) over the same points.  Errors: Monte Carlo (--nmc, default 2000) resampling
delta_coarse and delta_fine from Gaussians (delta > 0 enforced by rejection), median and 16-84% interval; if delta_fine is below the smallest
coarse delta measured, l' is outside the data: reported as a LOWER bound kappa > l_max/l_m ('>' in the table); if above the largest, upper bound ('<').
Usage: kappa_from_mc.py --fine FINE.txt --nfine 6 --coarse COARSE.txt --ncoarse 2 [--coarse2 more.txt] [--nmc 2000] [--json out.json]
The fine/coarse text files are twist_analyze.py outputs (several allowed, concatenate).  Only lines 'beta LxxLyxLt mode nst nl F ±F quad delta ± ...' with
Ly = 2 Lx = 2 Lt, mode 1 are used.  Example (n = 4 -> 6, when the n = 4 data arrive):
   twist_analyze.py center-twist/out_prod > out_n46.txt;  kappa_from_mc.py --fine out_n46.txt --nfine 6 --coarse out_n46.txt --ncoarse 4"""
import re, sys, json, argparse, math
import numpy as np
LINE = re.compile(r"^\s*([\d.]+)\s+(\d+)x\s*(\d+)x\s*(\d+)\s+(\d)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)")
def ell_m(n, beta): return 3.972 * n / beta * (1 + 0.9 / beta)
def parse(files, n):
    pts = {}
    for fn in files:
        for l in open(fn):
            m = LINE.match(l)
            if not m: continue
            beta = float(m.group(1)); Lx, Ly, Lt, mode = (int(m.group(i)) for i in (2, 3, 4, 5))
            if (Lx, Ly, Lt, mode) != (n, 2 * n, n, 1): continue
            d, sd = float(m.group(11)), float(m.group(12))
            pts[round(beta, 4)] = (ell_m(n, beta), beta, d, sd)
    return sorted(pts.values())
def curve(l, d, sd, kind):
    l, d, sd = map(np.asarray, (l, d, sd))
    ok = d > 2 * sd; l, d, sd = l[ok], d[ok], sd[ok]
    if len(l) < 2: return None
    y = np.log(d)
    if kind == "pw": return lambda L: np.interp(L, l, y)
    p = np.polyfit(l, y, min(3, len(l) - 1), w=d / sd); return lambda L: np.polyval(p, L)
def invert(f, lo, hi, y):  # monotone decreasing assumed on [lo, hi]; returns l' or nan/-inf/+inf flags
    g = np.linspace(lo, hi, 4001); v = f(g)
    if y > v.max(): return -np.inf
    if y < v.min(): return np.inf
    i = np.nonzero(v >= y)[0][-1]                     # last grid point still above y
    if i + 1 >= len(g): return g[-1]
    return g[i] + (v[i] - y) / (v[i] - v[i + 1]) * (g[i + 1] - g[i])
def kappas(fine, coarse, kind, nmc, rng):
    lc, dc, sc = (np.array([p[i] for p in coarse]) for i in (0, 2, 3)); out = []
    base = curve(lc, dc, sc, kind)
    if base is None: return out
    for (lf, bf, df, sf) in fine:
        if df <= 2 * sf: out.append((lf, df, sf, None)); continue
        ks, nlo, nhi = [], 0, 0
        for _ in range(nmc):
            dcs = np.maximum(dc + sc * rng.standard_normal(len(dc)), 1e-12); dfs = df + sf * rng.standard_normal()
            if dfs <= 0: continue
            c = curve(lc, dcs, sc, kind)
            if c is None: continue
            ok = dcs > 2 * sc; r = invert(c, lc[ok].min(), lc[ok].max(), math.log(dfs))
            if r == np.inf: nlo += 1
            elif r == -np.inf: nhi += 1
            else: ks.append(r / lf)
        tot = len(ks) + nlo + nhi
        if tot == 0: out.append((lf, df, sf, None)); continue
        if len(ks) < 0.7 * tot:
            kind_ = "lower bound kappa >" if nlo >= nhi else "upper bound kappa <"
            lmax = lc[dc > 2 * sc].max() if nlo >= nhi else lc[dc > 2 * sc].min()
            out.append((lf, df, sf, (kind_, lmax / lf)))
        else:
            q = np.percentile(ks, [16, 50, 84]); out.append((lf, df, sf, ("val", q[1], q[1] - q[0], q[2] - q[1])))
    return out
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--fine", nargs="+", required=True); ap.add_argument("--nfine", type=int, required=True)
    ap.add_argument("--coarse", nargs="+", required=True); ap.add_argument("--ncoarse", type=int, required=True)
    ap.add_argument("--nmc", type=int, default=2000); ap.add_argument("--json"); a = ap.parse_args()
    fine, coarse = parse(a.fine, a.nfine), parse(a.coarse, a.ncoarse); rng = np.random.default_rng(1); res = {}
    print(f"kappa_eff({a.ncoarse} -> {a.nfine}): {len(fine)} fine points, {len(coarse)} coarse points (C = 1)")
    for kind in ("pw", "sm"):
        print(f" interpolation {kind}:  l_fine   delta_fine ± err    kappa_eff")
        res[kind] = []
        for lf, df, sf, k in kappas(fine, coarse, kind, a.nmc, rng):
            if k is None: s = "n/a (delta_fine < 2 sigma or no coarse curve)"
            elif k[0] == "val": s = f"{k[1]:.3f} -{k[2]:.3f} +{k[3]:.3f}"
            else: s = f"{k[0]} {k[1]:.3f}"
            print(f"   {lf:7.3f}   {df:.3e} ± {sf:.1e}    {s}"); res[kind].append(dict(l=lf, d=df, sd=sf, k=k))
    if a.json: json.dump(res, open(a.json, "w"), default=float, indent=1)
