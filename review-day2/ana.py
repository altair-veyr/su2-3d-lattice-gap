"""Analisi: integrazione Gauss-Legendre dei nodi, errori per blocking, repliche cold/hot combinate."""
import numpy as np, math
from runner import fname
def sem(x, minb=32):
    x = np.asarray(x); best = x.std(ddof=1)/np.sqrt(len(x))
    while len(x)//2 >= minb:
        n = len(x)//2; x = 0.5*(x[:2*n:2]+x[1:2*n:2]); best = max(best, x.std(ddof=1)/np.sqrt(len(x)))
    return best
def node_val(j, col, skip=0.1):
    gs = []; es = []
    for st in ("cold", "hot"):
        jj = dict(j, start=st)
        d = np.loadtxt(fname(jj), comments="#")
        d = d[int(len(d)*skip):, col]
        gs.append(d.mean()); es.append(sem(d))
    gs = np.array(gs); es = np.array(es); w = 1/es**2
    g = (gs*w).sum()/w.sum(); e = 1/np.sqrt(w.sum())
    chi = (gs[0]-gs[1])/np.hypot(*es)
    return g, e, chi
def integrate(base, nodes, col):
    x, w = np.polynomial.legendre.leggauss(nodes); lam = (x+1)/2; w = w/2
    tot = 0; var = 0; chis = []
    for l, wi in zip(lam, w):
        g, e, c = node_val(dict(base, par=float(l)), col)
        tot += wi*g; var += (wi*e)**2; chis.append(abs(c))
    return tot, math.sqrt(var), max(chis)
def logr(base, nodes, beta, col=1):
    t, e, c = integrate(base, nodes, col)
    return -2*beta*t, 2*beta*e, c
def dbridge(base, nodes, beta, col=1):
    t, e, c = integrate(base, nodes, col)
    return -beta*t, beta*e, c
