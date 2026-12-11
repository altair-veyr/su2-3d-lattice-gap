"""Controlli: famiglia Villain, linea NON appaiata, ordine della mappa, beta0 grande, taglia reticolare fissa.
(sensibilita' a NMAX/NG: lanciare con HT_NMAX/HT_NG, vedi run_all.sh)"""
import numpy as np
from hier import *
from scipy.optimize import brentq
L=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s); L.append(s)
def villain_c(beta): return np.exp(-n_arr*(n_arr+2)/(2.0*beta))
def sigma_gen(cfun,b):
    c=cfun(b)
    for k in range(60):
        if c[1]<1e-60: break
        c=step(c)
    return -(np.log(c[1])+4.0/3*np.log(2))/4.0**k
def line(cfun,b0,J,m0,A=1,matched=True):
    s0=sigma_gen(cfun,b0); bs=[b0]
    for j in range(1,J+1):
        if matched:
            g=lambda lb: np.log(sigma_gen(cfun,np.exp(lb)))-np.log(s0/4.0**j)
            bs.append(float(np.exp(brentq(g,np.log(0.3),np.log(5000),xtol=1e-13))))
        else: bs.append(b0*2.0**j)
    cs=[flow(cfun(b),m0+j)[-1] for j,b in enumerate(bs)]
    F=np.array([Fclos_stable(c,A) for c in cs]); return bs,F,cs
def rep(F):
    d=np.diff(F); P("   F=",['%.8g'%x for x in F]); P("   dF=",['%.3e'%x for x in d]," ratios",['%.2f'%(d[i]/d[i+1]) for i in range(len(d)-1)])
P(f"# NMAX={NMAX} NG={NG}")
P("### (a) famiglie iniziali: Wilson vs Villain (beta0=4,m0=2,A=1,J=6)")
for name,cf in [("Wilson",wilson_c),("Villain",villain_c)]:
    P(name); bs,F,cs=line(cf,4.0,6,2); rep(F)
P("### (b) linea NON appaiata beta_j=4*2^j (Wilson, m0=2, A=1): il modo rilevante non e' compensato")
bs,F,cs=line(wilson_c,4.0,6,2,matched=False); rep(F)
P("### (c) beta0 grande (Wilson, m0=2, A=1, J=5)")
for b0 in [10.0,20.0]:
    P(f"beta0={b0}"); bs,F,cs=line(wilson_c,b0,5,2); P("   betas",['%.4g'%b for b in bs]); rep(F)
P("### (d) taglia reticolare fissa (NON fisica): F_m(beta), A=1; F cresce con beta a m fisso")
for m in [1,2,3,4,5]:
    P(f"m={m}",['beta=%g:F=%.4g'%(b,Fclos_stable(flow(wilson_c(b),m)[-1],1)) for b in [2,4,8,16,32,64,128,256]])
P("### (e) ordine della mappa R sul cono normalizzato (c_0=1, 0<=c<=1): c<=c' => R(c)<=R(c')?")
rng=np.random.default_rng(1); viol=0; tot=0; worst=0
for t in range(300):
    K=12
    base=np.zeros(NMAX+1); base[0]=1
    x=rng.random(K)**rng.integers(1,6)
    y=np.minimum(1.0,x+rng.random(K)*rng.random()*0.5)
    c1=base.copy(); c2=base.copy(); c1[1:K+1]=x; c2[1:K+1]=y
    r1=step(c1); r2=step(c2); dd=(r1-r2)[:2*K+2].max()
    tot+=1
    if dd>1e-14: viol+=1; worst=max(worst,dd)
P(f"violazioni {viol}/{tot} (c<=c' con supporto n<=12; R(c)_n>R(c')_n), peggior eccesso {worst:.3g}")
open('out/checks_NMAX%d_NG%d.txt'%(NMAX,NG),'w').write("\n".join(L)+"\n")
