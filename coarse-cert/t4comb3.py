"""Combine the four sector files of one torus (written by t4gen.py) into rigorous enclosures of
 Z_0 = sum_e S_e,  Z_mag = sum_e S'_e (one twisted face of the slice),  Z_el = S_0+S_1-S_2-S_3 (electric twist along the slice axis 2,
 eigenvalue (-1)^{c2}, c2 = e>>1),  Z_both = S'_0+S'_1-S'_2-S'_3, and  p0 = (1/4) sum_k Z_k/Z_0 = (S_0+S_1+S'_0+S'_1)/(2 Z_0),
 for the torus (slice L1 x L2) x (time length m).  Per-sector bounds: lower Tr(PTP)^m (interlacing); upper (1+t)^m Tr(PTP)^m + (1+1/t)^m |W|^m Tr D_Q^m
 (pinching), |W| = (sup w_N)^F, times (1+-eta)^{mF}; Chernoff tail z^-(EL+1) (1-c1^m z)^{-2E}.  Exact rationals.
usage: t4comb3.py tag"""
import sys, json, math
from fractions import Fraction as Fr
tag=sys.argv[1]
S=[json.load(open(f'out/{tag}_e{e}.json')) for e in range(4)]
m=S[0]['m']; F=S[0]['F']; E=S[0]['E']; EL=S[0]['EL']
eta=Fr(S[0]['eta']); normW=Fr(S[0]['normW1'])**F; c1=Fr(S[0]['c1'])
cm=(1-eta)**(m*F); cp=(1+eta)**(m*F)
mm=EL+1; z=Fr(mm,mm+2*E)/c1**m
assert z>1 and c1**m*z<1
TL=z**(-mm)*(1-c1**m*z)**(-2*E)
def sector(e,name):
    s=S[e]; lo0=Fr(s['res'][name]['lo']); hi0=Fr(s['res'][name]['hi'])
    B=normW**m*(Fr(s['trDQ_enum'])+TL)
    if hi0>0 and B>0:
        t=Fr(float(B/hi0)**(1.0/(m+1)))
    else: t=Fr(1)
    if t<=0: t=Fr(1,10**9)
    hi=((1+t)**m*hi0+(1+1/t)**m*B)*cp
    return lo0*cm, hi
Sb={(e,n):sector(e,n) for e in range(4) for n in ('untw','tw')}
def comb(items):
    lo=sum(c*(Sb[k][0] if c>0 else 0) for k,c in items)+sum(c*(Sb[k][1] if c<0 else 0) for k,c in items)
    hi=sum(c*(Sb[k][1] if c>0 else 0) for k,c in items)+sum(c*(Sb[k][0] if c<0 else 0) for k,c in items)
    return lo,hi
Z0=comb([((e,'untw'),1) for e in range(4)])
Zmag=comb([((e,'tw'),1) for e in range(4)])
Zel=comb([((0,'untw'),1),((1,'untw'),1),((2,'untw'),-1),((3,'untw'),-1)])
Zboth=comb([((0,'tw'),1),((1,'tw'),1),((2,'tw'),-1),((3,'tw'),-1)])
num=comb([((0,'untw'),1),((1,'untw'),1),((0,'tw'),1),((1,'tw'),1)])
def dl(Zk): return 1-Zk[1]/Z0[0], 1-Zk[0]/Z0[1]
def dec(q,up_,d=9):
    x=q*10**d; return (math.ceil(x) if up_ else math.floor(x))/Fr(10**d)
out={'tag':tag,'beta':S[0]['beta'],'L1':S[0]['L1'],'L2':S[0]['L2'],'m':m,'EP':S[0]['EP'],'n':[s['n'] for s in S]}
for nm,Zk in (('mag',Zmag),('el',Zel),('both',Zboth)):
    a,b=dl(Zk); out['delta_'+nm]=[str(dec(a,False)),str(dec(b,True))]
p0lo=num[0]/(2*Z0[1]); p0hi=num[1]/(2*Z0[0])
out['p0']=[str(p0lo),str(p0hi)]
out['p0_float']=[float(p0lo),float(p0hi)]
out['mlogp0_hi']=-math.log(float(p0lo))*(1+1e-12)+1e-15       # upper bound of -log p0  (float log, inflated)
out['mlogp0_lo']=-math.log(float(p0hi))*(1-1e-12)-1e-15
out['Z0']=[float(Z0[0]),float(Z0[1])]
beta=Fr(S[0]['beta'])
print(f"{tag}: beta={float(beta):.4f} slice {S[0]['L1']}x{S[0]['L2']} m={m} EP={S[0]['EP']} n={out['n']}  Z0 in [{float(Z0[0]):.9f},{float(Z0[1]):.9f}]")
for nm in ('mag','el','both'): print(f"  delta_{nm} in [{float(Fr(out['delta_'+nm][0])):.9f}, {float(Fr(out['delta_'+nm][1])):.9f}]")
print(f"  p0 in [{float(p0lo):.12f},{float(p0hi):.12f}]   -log p0 in [{out['mlogp0_lo']:.6e}, {out['mlogp0_hi']:.6e}]")
json.dump(out,open(f'out/{tag}_c3.json','w'),indent=1)
