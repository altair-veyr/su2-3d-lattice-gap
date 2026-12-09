import sys, itertools, random, numpy as np
sys.dont_write_bytecode=True
from tw_check import *
from tw_run import pos_for
# verifica della (1.1): Zhat[f] = 1/2 sum_m (-1)^{f_i m} Tr(P_e T_m^n),  e_k=f_j (autovalore (-1)^{f_j} di S_k), e_j=f_k
for gname,N,beta,i in (("Q8",(1,1,2),0.9,2),("Q8",(1,1,3),1.5,2),("2T",(1,1,2),1.5,2)):
    G=make_group(gname); T=Torus(N); pos=pos_for(T,i,random.Random(3)); zs=list(itertools.product((0,1),repeat=3))
    Zb={z:brute(T,G,beta,z,pos) for z in zs}
    _,Tm,(pk_,pj_)=trace_formula(T,G,beta,(0,0,0),pos,i,want_T=True)
    n=Tm[0].shape[0]; ni=N[i]; j,k=[a for a in range(3) if a!=i]
    Sk=np.zeros((n,n)); Sk[np.arange(n),pk_]=1.0   # (S f)(U)=f(SU)
    Sj=np.zeros((n,n)); Sj[np.arange(n),pj_]=1.0
    I=np.eye(n); err=0; errc=0
    for f in zs:
        Zhat=sum((-1)**(sum(a*b for a,b in zip(f,z)))*Zb[z] for z in zs)/8
        Pe=(I+(-1)**f[j]*Sk)@(I+(-1)**f[k]*Sj)/4
        rhs=0.5*sum((-1)**(f[i]*m)*np.trace(Pe@np.linalg.matrix_power(Tm[m],ni)) for m in (0,1))
        err=max(err,abs(rhs/Zhat-1))
    comm=max(np.abs(Sk@Tm[m]-Tm[m]@Sk).max()/np.abs(Tm[m]).max() for m in (0,1))
    comm=max(comm,max(np.abs(Sj@Tm[m]-Tm[m]@Sj).max()/np.abs(Tm[m]).max() for m in (0,1)))
    ev=[np.linalg.eigvalsh((Tm[m]+Tm[m].T)/2) for m in (0,1)]
    print(gname,N,beta,"(1.1): max rel err =",f"{err:.2e}","  [S,T]/|T| =",f"{comm:.2e}","  min eig T0,T1 / max =",ev[0].min()/ev[0].max(),ev[1].min()/ev[1].max(), "simm T:",np.abs(Tm[0]-Tm[0].T).max())
