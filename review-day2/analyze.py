#!/usr/bin/env python3
"""Analisi finale: dai file raw/ (flux4) ai rapporti di twist, difetti ordinari e proiettati, maggioranti.
Errori: bootstrap parametrico gaussiano (indipendenza fra nodi/tori), 2000 campioni. Tutto [N] (Monte Carlo)."""
import sys, os, json, math, itertools, numpy as np
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "fluxfree")); sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "review-fluxfree"))
from fluxfree_numbers import G, L2, ff_bound
from ff_tight import ff_tight
from ana import logr, dbridge
from runner import fname
USE_HI = True
DIRFOR = {}   # beta -> directory sostitutiva (riesecuzione indipendente)
if os.environ.get('RERUN508'): DIRFOR[1.508] = 'raw_508'
BETAS = [1.0, 1.5, 1.508, 1.55, 1.6, 1.75, 1.8, 1.9, 2.0, 2.1, 2.2]
NODES = 8
TORI = {(2,2,2): [1,3,7], (4,2,2): [1,2,3,6,7], (4,4,2): [1,4,3,5,7], (4,4,4): [1,3,7]}

def Fq(s):
    v = math.expm1(s)
    return math.inf if v*v >= 2 else -math.log1p(-v*v/2)

def ord_bound(x, y, z):
    a = Fq(4*x+2*y+z); b = Fq(4*y+2*z+a); c = Fq(4*z+2*a+b)
    return 4*a+2*b+c

def rz_all(N, lr):
    """lr: dict mask -> logr. restituisce dict z -> r_z usando la simmetria di permutazione."""
    perms = [p for p in itertools.permutations(range(3)) if all(N[p[c]] == N[c] for c in range(3))]
    out = {(0,0,0): 1.0}
    for z in itertools.product((0,1), repeat=3):
        if z == (0,0,0): continue
        for p in perms:
            zz = [0]*3
            for c in range(3): zz[p[c]] = z[c]
            mk = sum(zz[c] << c for c in range(3))
            if mk in lr: out[z] = math.exp(lr[mk]); break
        else: raise KeyError((N, z))
    return out

def mrho(rz):
    S = sum(rz.values())
    m = S/8
    rho = [sum((-1)**z[i]*v for z, v in rz.items())/S for i in range(3)]
    return m, rho

def derived(lrs, ds, ds4=None):
    """lrs[N][mask]=logr ; ds=(d1,d2,d3) ordinari a n=2. Restituisce dict di grandezze."""
    info = {N: mrho(rz_all(N, lrs[N])) for N in TORI}
    lm = {N: math.log(info[N][0]) for N in TORI}
    x, y, z = ds
    xh = x + 2*lm[(2,2,2)] - lm[(4,2,2)]
    yh = y + 2*lm[(4,2,2)] - lm[(4,4,2)]
    zh = z + 2*lm[(4,4,2)] - lm[(4,4,4)]
    cl = lambda v: min(1.0, max(0.0, v))
    r0 = cl(info[(2,2,2)][1][0]); r1 = cl(info[(4,2,2)][1][1]); r2 = cl(info[(4,4,2)][1][2])
    r3 = cl(info[(4,4,2)][1][0]); r4 = cl(info[(4,2,2)][1][0])
    R2 = 1/info[(4,4,4)][0] - 1
    seed = (xh, yh, zh, r0, r1, r2, r3, r4, max(R2, 0.0))
    return dict(x=x, y=y, z=z, Dord=4*x+2*y+z, xh=xh, yh=yh, zh=zh, Dhat=4*xh+2*yh+zh,
                r0=r0, r1=r1, r2=r2, r3=r3, r4=r4, R2=R2, m222=info[(2,2,2)][0],
                ordB=ord_bound(x, y, z), ffB=ff_bound(*seed), ffT=ff_tight(*seed))

def collect(beta, base2=2, nodes=NODES):
    lrs = {}; lre = {}; chis = []
    for N, masks in TORI.items():
        lrs[N] = {}; lre[N] = {}
        for m in masks:
            base = dict(mode="T", N=list(N), beta=beta, arg=m)
            if N == (4,4,4) and USE_HI and os.path.exists(fname(dict(base, dir="raw_hi", par=float((np.polynomial.legendre.leggauss(nodes)[0][-1]+1)/2), start="hot"))):
                base["dir"] = "raw_hi"
            if beta in DIRFOR: base["dir"] = DIRFOR[beta]
            v, e, c = logr(base, nodes, beta)
            lrs[N][m] = v; lre[N][m] = e; chis.append(c)
    ds = []; de = []
    for arg, N in enumerate(((4,2,2), (4,4,2), (4,4,4))):
        bb = dict(mode="B", N=list(N), beta=beta, arg=arg)
        if beta in DIRFOR: bb["dir"] = DIRFOR[beta]
        v, e, c = dbridge(bb, nodes, beta)
        ds.append(v); de.append(e); chis.append(c)
    print('   max |chi| cold-hot (nodi):', round(max(chis),2))
    return lrs, lre, ds, de

def boot(beta, ns=2000, seed=1):
    lrs, lre, ds, de = collect(beta)
    c0 = derived(lrs, ds)
    rng = np.random.default_rng(seed); samples = []
    for _ in range(ns):
        l2 = {N: {m: lrs[N][m] + lre[N][m]*rng.standard_normal() for m in lrs[N]} for N in lrs}
        d2 = [ds[i] + de[i]*rng.standard_normal() for i in range(3)]
        samples.append(derived(l2, d2))
    return c0, samples, (lrs, lre, ds, de)

def q(vals, p):
    v = np.array([x for x in vals if np.isfinite(x)]); 
    return (float(np.percentile(v, p)) if len(v) else math.inf), len(vals)-len(v)

if __name__ == "__main__":
    res = {}
    betas = [float(b) for b in sys.argv[1:]] or BETAS
    for beta in betas:
        c0, S, raw = boot(beta)
        res[beta] = dict(central=c0, raw=[{str(N): v for N, v in raw[0].items()}, {str(N): v for N, v in raw[1].items()}, raw[2], raw[3]])
        print(f"== beta={beta}")
        for k in ("x","y","z","Dord","xh","yh","zh","Dhat","r0","r1","r2","r3","r4","R2","ordB","ffB","ffT"):
            vals = [s[k] for s in S]
            lo, ninf = q(vals, 16); hi, _ = q(vals, 84); h97, _ = q(vals, 97.5)
            print(f"   {k:5s} centrale {c0[k]:.6g}   [16%,84%] = [{lo:.4g}, {hi:.4g}]  97.5%={h97:.4g}   (inf: {ninf})")
        print("   errori d (n=2):", raw[3])
    json.dump(res, open("analysis_out.json", "w"), default=float, indent=1)
