#!/usr/bin/env python3
"""Shared loader / quadrature for the centre-twist data (center-twist/out_prod format). [numerico]
F_v = -log(Z_k/Z_0) = beta * int_{-1}^{1} <S_stack>_lam dlam.  Works with ANY subset of the 17 uniform nodes: the integral only needs
the EVEN part S_e(lam) = (S(lam)+S(-lam))/2 (the odd part integrates to 0; S itself is ~ +-8.9, S_e ~ 1e-2): we interpolate S_e on the available +-lam pairs
(mirrored even cubic not-a-knot spline, extrapolated to +-1 if the end nodes are missing) and integrate it exactly.  Statistical error: linear propagation
(nodes independent).  Interpolation-model error: |spline - pchip|.  Validated against Simpson on complete groups (validate_quadrature.py), also on the 8-node
half grid (the one the long jobs have produced so far).  Unpaired nodes (lam without -lam) are not used."""
import glob, json, os, re, math
from collections import defaultdict
import numpy as np

def load(dirs, skip=0):
    """-> {(beta,Lx,Ly,Lt,mode): {lam: dict(s=mean, e=err, v1=var1, nb=nblocks, B=block, nst=nst, sweeps=...)}}; partial last line tolerated"""
    G = defaultdict(dict)
    for d in dirs:
        for fn in sorted(glob.glob(os.path.join(d, "*.jsonl"))):
            rows = []
            for l in open(fn):
                try: rows.append(json.loads(l))
                except Exception: pass
            rows = rows[skip:]
            if not rows: continue
            r0 = rows[0]; k = "si" if all("si" in r for r in rows) else "s"
            s = np.array([r[k] for r in rows]); B = r0["B"]
            v1 = np.mean([r[k + "2"] for r in rows]) - s.mean() ** 2
            key = (round(r0["beta"], 4), r0["Lx"], r0["Ly"], r0["Lt"], r0["mode"])
            lam = round(r0["lam"], 6)
            e = s.std(ddof=1) / math.sqrt(len(s)) if len(s) > 1 else float("nan")
            G[key][lam] = dict(s=s.mean(), e=e, v1=v1, nb=len(s), B=B, nst=r0["nst"], sweeps=len(s) * B, tau=(B * s.var(ddof=1) / (2 * v1) if len(s) > 1 and v1 > 0 else float("nan")))
    return G

def _even_int(x, y, kind="cubic"):
    """int_{-1}^{1} of the even interpolant through (x_i>=0, y_i) (mirrored), extrapolated to +-1 if x_max<1 (cubic: not-a-knot spline; pchip: shape preserving)"""
    from scipy.interpolate import CubicSpline, PchipInterpolator
    x = np.asarray(x, float); y = np.asarray(y, float)
    if x[0] > 1e-9: X = np.concatenate([-x[::-1], x]); Y = np.concatenate([y[::-1], y])
    else: X = np.concatenate([-x[:0:-1], x]); Y = np.concatenate([y[:0:-1], y])
    f = CubicSpline(X, Y, bc_type="not-a-knot", extrapolate=True) if kind == "cubic" else PchipInterpolator(X, Y, extrapolate=True)
    return float(f.integrate(-1, 1))

def _weights(x, kind="cubic"):
    m = len(x); return np.array([_even_int(x, np.eye(m)[i], kind) for i in range(m)])   # linear in y

def integral(nodes, dmax=None):
    """nodes: {lam: rec}. Returns dict(I, sI, quad, npairs) with I = int_{-1}^{1} S dlam, sI stat error, quad = |cubic spline - pchip| (interpolation-model error)."""
    x, y, e = [], [], []
    z = nodes.get(0.0)
    if z is not None: x.append(0.0); y.append(z["s"]); e.append(z["e"])
    for l in sorted(nodes):
        if l > 1e-9 and -l in nodes:
            a, b = nodes[l], nodes[-l]; x.append(l); y.append(0.5 * (a["s"] + b["s"])); e.append(0.5 * math.hypot(a["e"], b["e"]))
    x, y, e = map(np.array, (x, y, e)); m = len(x)
    if m < 4 or not np.all(np.isfinite(e)): return None
    w = _weights(x, "cubic"); I = float(w @ y); sI = float(np.sqrt(np.sum((w * e) ** 2)))
    I2 = _even_int(x, y, "pchip")
    return dict(I=I, sI=sI, quad=abs(I - I2), npairs=m, d=3)

def delta_from(beta, nodes, dmax=4):
    r = integral(nodes, dmax)
    if r is None: return None
    F = beta * r["I"]; sF = beta * r["sI"]; qF = beta * r["quad"]
    nb = sum(v["nb"] for v in nodes.values())
    return dict(F=F, sF=sF, qF=qF, delta=-math.expm1(-F), sdelta=math.exp(-F) * sF, qdelta=math.exp(-F) * qF, npairs=r["npairs"], d=r["d"],
                nnodes=len(nodes), sweeps=sum(v["sweeps"] for v in nodes.values()))

def simpson_full(beta, nodes):
    """the original twist_analyze.py estimator (needs the full uniform 17-node grid); for validation"""
    lams = sorted(nodes); n = len(lams)
    if n != 17: return None
    h = lams[1] - lams[0]; w = np.ones(n); w[1:-1:2] = 4; w[2:-1:2] = 2; w = w * h / 3
    S = np.array([nodes[l]["s"] for l in lams]); E = np.array([nodes[l]["e"] for l in lams])
    F = beta * (w @ S); sF = beta * math.sqrt(np.sum((w * E) ** 2))
    return dict(F=F, sF=sF, delta=-math.expm1(-F), sdelta=math.exp(-F) * sF)

def ell_nominal(n, beta): return 4.0 * n / beta                       # lemma scale  l = 4n/beta
def ell_m(n, beta): return 3.972 * n / beta * (1 + 0.9 / beta)         # calibrated (gen_twist_jobs / kappa-coarse): l_m
