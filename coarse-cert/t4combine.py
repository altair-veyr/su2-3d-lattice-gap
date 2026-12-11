"""Combine the four sector files into rigorous enclosures of Z_0 = Tr T^4, Z_k = Tr T'^4 and delta = 1 - Z_k/Z_0 (exact rational arithmetic).
 T_N >= 0 (w_N >= w_min - tau > 0).  Pinching: for any t>0, T <= (1+t) PTP + (1+1/t) QTQ, hence (trace monotone on 0<=X<=Y)
   Tr T_N^4 <= (1+t)^4 Tr (PTP)^4 + (1+1/t)^4 Tr (QTQ)^4,  Tr (QTQ)^4 <= |W_N|^4 Tr D_Q^4  (T_Q <= |W| D_Q).
 Lower: Cauchy interlacing, Tr T_N^4 >= Tr (PTP)^4.   Truncation: (1-eta)^F W_N <= W <= (1+eta)^F W_N (multiplication operators) => factor (1+-eta)^{4F}.
 Tail of Tr D_Q^4 beyond EL: sum_{E>EL} mult prod r^4 <= z^-(EL+1) (1-c1^4 z)^{-16}  (mult <= prod (n_l+1), r_n <= c1^n, 8 links).
usage: t4combine.py tag  (reads out/<tag>_e{0..3}.json)"""
import sys, json
from fractions import Fraction as Fr
tag=sys.argv[1]
S=[json.load(open(f'out/{tag}_e{e}.json')) for e in range(4)]
F=4
eta=Fr(S[0]['eta']); normW=Fr(S[0]['normW']); c1=Fr(S[0]['c1']); EL=S[0]['EL']
c14=c1**4
def tail():
    best=None
    for k in range(101,100000):
        z=Fr(k,100); q=c14*z
        if q>=Fr(9,10): break
        val=z**(-(EL+1))*(1-q)**(-16)
        if best is None or val<best[0]: best=(val,z)
    return best[0]
TL=tail()
trQ=sum(Fr(s['trDQ4_enum']) for s in S)+TL
cm=(1-eta)**(4*F); cp=(1+eta)**(4*F)
def Zbounds(name):
    lo=sum(Fr(s['res'][name]['Tr4_lo']) for s in S)*cm
    hi0=sum(Fr(s['res'][name]['Tr4_hi']) for s in S)
    best=None
    for k in range(0,600):
        t=Fr(1,10**9)*Fr(int(1000*(10**(k/60.0))),1000)   # geometric grid 1e-9 .. 1e1
        v=((1+t)**4*hi0+(1+1/t)**4*normW**4*trQ)*cp
        if best is None or v<best[0]: best=(v,t)
    return lo,best[0],best[1]
Z0=Zbounds('untw'); Zk=Zbounds('tw')
dl=1-Zk[1]/Z0[0]; du=1-Zk[0]/Z0[1]
def dec(q,up_,d=9):
    from math import floor,ceil
    x=q*10**d; return (ceil(x) if up_ else floor(x))/Fr(10**d)
beta=Fr(S[0]['beta'])
print(f"beta={float(beta):.4f} EP={S[0]['EP']} n={[s['n'] for s in S]} eta={float(eta):.2e} |W|^4={float(normW**4):.3g} TrDQ4<={float(trQ):.3e} (tail {float(TL):.2e})")
print(f"  Z0 in [{float(Z0[0]):.12f},{float(Z0[1]):.12f}]  Zk in [{float(Zk[0]):.12f},{float(Zk[1]):.12f}]  t*={float(Z0[2]):.1e}")
print(f"  DELTA in [{float(dec(dl,False,9)):.9f}, {float(dec(du,True,9)):.9f}]")
json.dump(dict(beta=str(beta),EP=S[0]['EP'],Z0=[str(Z0[0]),str(Z0[1])],Zk=[str(Zk[0]),str(Zk[1])],delta=[str(dec(dl,False,9)),str(dec(du,True,9))]),open(f'out/{tag}_delta.json','w'))
