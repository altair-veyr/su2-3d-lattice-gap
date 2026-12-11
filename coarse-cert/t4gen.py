"""coarse-cert section 3: generalisation of t4sector.py to an L1 x L2 slice and to Tr T^m (m = 2 or 4), with the
perturbation arithmetic corrected (review-coarse-cert/audit.py): all final error terms in exact rationals,
Tr B^4 = |B^2|_F^2 with |B^2 - fl(B0 B0)|_F <= gamma_n b^2 + 2 b r + r^2 (b >= |B0|_F, r >= |R|_F), m = 2: |B|_F^2 in [(fB-r)^2,(fB+r)^2].
For one sector e it stores, for the untwisted slice operator T and the operator T' with ONE twisted face (weight w(-U)),
rigorous enclosures of Tr_P(B^m) (P = states with E <= EP) and the enumerated part of Tr D_Q^m.
usage: t4gen.py L1 L2 beta(p/q or decimal) sector EP EL m out.json     (env NCUT = character cutoff, default 10)
Hypotheses: float64 round-to-nearest (+,-,*,/,sqrt), math.fsum correctly rounded, numpy matmul with componentwise error gamma_n|B0||B0| (no Strassen)."""
import sys, os, json, time, math
from fractions import Fraction
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
sys.path.insert(0,os.path.join(ROOT,'mk-test')); sys.path.insert(0,os.path.join(ROOT,'seed-reimpl'))
import slice22 as S22
from slice22 import Weight, N, I, isum, frac_lo, frac_hi, up, dn
from lattice import Torus
from spinnet import enumerate_states, enumerate_labels, vertex_options
from amplitudes import single, Multiplier, product
from su2exact import sd_interval
Fr=Fraction
def main():
    L1,L2=int(sys.argv[1]),int(sys.argv[2]); beta=Fr(sys.argv[3]); e=int(sys.argv[4]); EP=int(sys.argv[5]); EL=int(sys.argv[6]); m=int(sys.argv[7]); outp=sys.argv[8]
    T=Torus(L1,L2); F=T.F
    t0=time.time()
    wt=Weight('wilson',beta)
    r=[wt.I(n) for n in range(2*N+EL+6)]
    a=[(k+1)*r[k] for k in range(N+1)]
    W1=Multiplier(a,'W_N')
    supint=isum([(k+1)*a[k] for k in range(N+1)])          # sup w_N = w_N(1) <= this (interval)
    normW1=Fr(supint.hi)*(1+Fr(1,10**12))                    # per-face sup (rational, inflated)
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
    u=Fr(1,2**53); gam=Fr(n)*u/(1-Fr(n)*u)
    for name,M in (('untw',Mu),('tw',Mw)):
        B0=np.zeros((n,n)); R=np.zeros((n,n))
        for i in range(n):
            for j in range(n):
                b=(d[i]*d[j]).sqrt()*M[i][j]
                mm=0.5*(b.lo+b.hi); B0[i,j]=mm; R[i,j]=up(up(max(b.hi-mm,mm-b.lo))*(1+4e-16))
        assert (B0==B0.T).all() and (R==R.T).all()
        infl=Fr(1,10**12)
        fB=Fr(math.sqrt(math.fsum((B0*B0).ravel().tolist())))*(1+infl)
        fR=Fr(math.sqrt(math.fsum((R*R).ravel().tolist())))*(1+infl)
        if m==2:
            lo=max(Fr(0),fB-fR)**2; hi=(fB+fR)**2
            # fB above is inflated; lower uses deflated
            fBl=Fr(math.sqrt(math.fsum((B0*B0).ravel().tolist())))*(1-infl)
            lo=max(Fr(0),fBl-fR)**2
            mid=float(Fr(math.fsum((B0*B0).ravel().tolist())))
        else:
            S=B0@B0
            sS=Fr(math.sqrt(math.fsum((S*S).ravel().tolist())))
            sSh,sSl=sS*(1+infl),sS*(1-infl)
            err=gam*fB*fB+2*fB*fR+fR*fR
            lo=max(Fr(0),sSl-err)**2; hi=(sSh+err)**2
            mid=float(sS**2)
        res[name]=dict(lo=str(lo),hi=str(hi),mid=mid,fB=float(fB),fR=float(fR),n=n)
        print(name,float(lo),float(hi),flush=True)
    tr=[]
    for lab in enumerate_labels(T,EL,Emin=EP+2):
        if T.sector(lab)!=e: continue
        mult=1
        for v_ in range(T.V): mult*=len(vertex_options(*(lab[l] for l in T.legs[v_])))
        w=I(float(mult))
        for q in lab: w=w*(r[q]**m)
        tr.append(w)
    trDQ=isum(tr).hi
    c1=I(frac_lo(Fr(wt.rho[0])),frac_hi(Fr(wt.rho[1])))
    json.dump(dict(L1=L1,L2=L2,beta=str(beta),e=e,EP=EP,EL=EL,m=m,N=N,eta=str(Fr(frac_hi(wt.eta))),normW1=str(normW1),F=F,E=T.E,
                   c1=str(Fr(c1.hi)),trDQ_enum=str(Fr(trDQ)*(1+Fr(1,10**12))),n=n,res=res,time=time.time()-t0),open(outp,'w'),indent=1)
    print('done',time.time()-t0)
main()
