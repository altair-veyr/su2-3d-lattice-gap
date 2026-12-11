"""coarse-cert: one sector e of the 2x2-slice transfer matrix, for Z_0 = Tr T^4 and the twisted Z_k = Tr T'^4
(torus 2 x 4 x 2; slice = (x,t) 2x2 torus, 'time' = y of length 4; the mode-1 twist stack = plaquette (x,t)=(1,1)
at every y = ONE spatial plaquette of the slice with weight w(-U) (character coefficients times (-1)^n)).
Uses read-only: mk-test/slice22.py (Weight) and seed-reimpl (lattice, spinnet, amplitudes, su2exact, ivl, bessel).
Output JSON: rigorous enclosures of Tr(B^4), B = D^{1/2} W_N D^{1/2} restricted to P (E<=EP) for untwisted/twisted,
plus Tr(D_Q^4) enumerated part. Hypothesis (declared): numpy float64 matmul with standard error gamma_n (no Strassen).
usage: t4sector.py beta(p/q) sector EP EL out.json
"""
import sys, os, json, time, math
from fractions import Fraction
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
sys.path.insert(0,os.path.join(ROOT,'mk-test')); sys.path.insert(0,os.path.join(ROOT,'seed-reimpl'))
import slice22 as S22
from slice22 import Weight, T, N, F, I, isum, frac_lo, frac_hi, up, dn, sq
from spinnet import enumerate_states, enumerate_labels, vertex_options
from amplitudes import single, Multiplier, product
from su2exact import sd_interval, adm

def main():
    beta=Fraction(sys.argv[1]); e=int(sys.argv[2]); EP=int(sys.argv[3]); EL=int(sys.argv[4]); outp=sys.argv[5]
    t0=time.time()
    wt=Weight('wilson',beta)
    r=[wt.I(n) for n in range(2*N+30)]
    a=[(k+1)*r[k] for k in range(N+1)]
    W1=Multiplier(a,'W_N')
    sup_wN=up(math.fsum((k+1)*a[k].hi for k in range(N+1)))
    normW=I(sup_wN)**F
    memo={}
    def E(psi):
        if psi not in memo: memo[psi]=single(T,psi,W1)
        return memo[psi]
    def entry(s,t):
        u=[];w=[]
        for J,xs,kap in product(T,s,t):
            ev,od=E((J,xs)); k=I(*sd_interval(kap))
            u.append(k*(ev+od)); w.append(k*(ev-od))
        return isum(u),isum(w)
    def dval(lab):
        v=I(1.0)
        for n in lab: v=v*r[n]
        return v
    st=enumerate_states(T,EP,sector=e); n=len(st)
    d=[dval(s[0]) for s in st]
    Mu=[[None]*n for _ in range(n)]; Mw=[[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(i,n):
            
            x,y=entry(st[i],st[j]); Mu[i][j]=Mu[j][i]=x; Mw[i][j]=Mw[j][i]=y
        if i%20==0: print(f'row {i}/{n} {time.time()-t0:.0f}s',flush=True)
    res={}
    u=2.0**-53; gam=(n*u)/(1-n*u)
    for name,M in (('untw',Mu),('tw',Mw)):
        B0=np.zeros((n,n)); R=np.zeros((n,n))
        for i in range(n):
            for j in range(n):
                b=(d[i]*d[j]).sqrt()*M[i][j]
                m=0.5*(b.lo+b.hi); B0[i,j]=m; R[i,j]=up(max(b.hi-m,m-b.lo))
        B0=0.5*(B0+B0.T); R=np.maximum(R,R.T)   # symmetric by construction up to rounding; radii cover it
        asym=float(np.abs(B0-0.5*(B0+B0.T)).max())
        fB=math.sqrt(math.fsum((B0*B0).ravel().tolist())*(1+1e-12)); fR=math.sqrt(math.fsum((R*R).ravel().tolist())*(1+1e-12))
        S=B0@B0
        fS=math.sqrt(math.fsum((S*S).ravel().tolist()))
        errS=gam*fB*fB*(1+1e-9)
        t4=fS*fS
        t4_hi=(fS+errS)**2
        t4_lo=max(0.0,(fS-errS))**2
        pert=(fB+fR)**4-fB**4
        res[name]=dict(Tr4_lo=dn(dn(t4_lo)-pert*(1+1e-9)), Tr4_hi=up(up(t4_hi)+pert*(1+1e-9)),Tr4_mid=t4,fB=fB,fR=fR,n=n,
                       Tr2=float(np.trace(B0@B0)),lam_max=float(np.linalg.eigvalsh(B0)[-1]))
        print(name,res[name],flush=True)
    # Tr(D_Q^4) enumerated part for this sector, EP < E <= EL
    tr=[]
    for lab in enumerate_labels(T,EL,Emin=EP+2):
        if T.sector(lab)!=e: continue
        mult=1
        for v_ in range(T.V): mult*=len(vertex_options(*(lab[l] for l in T.legs[v_])))
        w=I(float(mult))
        for q in lab: w=w*(r[q]**4)
        tr.append(w)
    trDQ4=isum(tr).hi
    c1=I(frac_lo(Fraction(wt.rho[0])),frac_hi(Fraction(wt.rho[1])))
    json.dump(dict(beta=str(beta),e=e,EP=EP,EL=EL,N=N,eta=float(frac_hi(wt.eta)),normW=normW.hi,c1=c1.hi,c1lo=c1.lo,
                   trDQ4_enum=trDQ4,n=n,res=res,time=time.time()-t0),open(outp,'w'),indent=1)
    print('done',time.time()-t0)
main()
