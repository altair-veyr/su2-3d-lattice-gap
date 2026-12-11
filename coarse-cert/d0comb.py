"""Neutral part Delta0 at n = 2:  Delta0 = 4 d0(2x2) + 2 d0(2x4) + 1 d0(4x4),  d0_S = 2 log Z^_S(2) - log Z^_S(4),  Z^_S(t) = Tr(P_0 T_S^t),
P_0 = projector on the centre-neutral sector e = 0 of the slice S (both centre charges 0), T_S the UNtwisted transfer matrix of slice S.
Z^_S(m) = S_0 (sector-0 trace, m = 2 or 4) of the S x time-m torus slice.  Sources (rigorous enclosures from t4gen.py sector files):
  2x2: Z^(2) = S_0[A222, m=2], Z^(4) = S_0[B242, m=4];  2x4 (= 4x2 slice): Z^(2) = S_0[D42m2], Z^(4) = S_0[C442, m=4];
  4x4: Z^(2) = Tr(P_0 T_{4x4}^2) = (1/4) sum_k Z_k(4,4,2) = (S_0+S_1+S'_0+S'_1)[C442, m=4]/2 (same torus sliced along the 4-axis);
       Z^(4) >= P-block lower bound on the 4x4 slice (E4x4 file), no upper bound (d0 >= 0 used as lower bound).
Bounds: d0 in [2 log Z2^- - log Z4^+ , 2 log Z2^+ - log Z4^-] (clamped at 0), float logs inflated 1e-12.
usage: d0comb.py label cube2 cube4 s24m2 s24m4 [c442tag-for-4x4 [file4x4]]   (tags without _e#.json)"""
import sys, json, math
from fractions import Fraction as Fr
def load(tag,e): return json.load(open(f'out/{tag}_e{e}.json'))
def tail_(S):
    m=S['m']; E=S['E']; EL=S['EL']; c1=Fr(S['c1']); mm=EL+1; z=Fr(mm,mm+2*E)/c1**m
    assert z>1 and c1**m*z<1
    return z**(-mm)*(1-c1**m*z)**(-2*E)
def sector(S,name):
    m=S['m']; F=S['F']; eta=Fr(S['eta']); normW=Fr(S['normW1'])**F
    cm=(1-eta)**(m*F); cp=(1+eta)**(m*F)
    lo0=Fr(S['res'][name]['lo']); hi0=Fr(S['res'][name]['hi'])
    if S['res'][name].get('exactblock'):
        return lo0*cm, (hi0+normW**m*(Fr(S['trDQ_enum'])+tail_(S)))*cp
    B=normW**m*(Fr(S['trDQ_enum'])+tail_(S))
    t=Fr(float(B/hi0)**(1.0/(m+1))) if (hi0>0 and B>0) else Fr(1)
    if t<=0: t=Fr(1,10**9)
    return lo0*cm, ((1+t)**m*hi0+(1+1/t)**m*B)*cp
def lg(x,up_): 
    v=math.log(float(x)); return v+ (1e-12*abs(v)+1e-15 if up_ else -(1e-12*abs(v)+1e-15))
def dzero(z2,z4):
    lo=2*lg(z2[0],False)-lg(z4[1],True) if z4[1] is not None else 0.0
    hi=2*lg(z2[1],True)-lg(z4[0],False)
    return max(0.0,lo),max(0.0,hi)
args=sys.argv[1:]
cube2,cube4,s24m2,s24m4=args[1:5]
r={}
r['2x2']=dzero(sector(load(cube2,0),'untw'),sector(load(cube4,0),'untw'))
r['2x4']=dzero(sector(load(s24m2,0),'untw'),sector(load(s24m4,0),'untw'))
if len(args)>=6:
    c=args[5]
    s=[sector(load(c,e),n) for e,n in ((0,'untw'),(1,'untw'),(0,'tw'),(1,'tw'))]
    z2=(sum(x[0] for x in s)/2,sum(x[1] for x in s)/2)
    if len(args)>=7:
        f=json.load(open(args[6])); S4=f
        z4=(sector(S4,'untw')[0],None)
    else: z4=(Fr(0),None) ; z4=(None,None)
    if z4[0] is None:
        r['4x4']=(0.0,None)
    else:
        r['4x4']=dzero(z2,z4)
w={'2x2':4,'2x4':2,'4x4':1}
for k,v in r.items(): print(f"  d0[{k}] in [{v[0]:.4e}, {('%.4e'%v[1]) if v[1] is not None else 'n/d'}]")
lo=sum(w[k]*v[0] for k,v in r.items())
hi=sum(w[k]*v[1] for k,v in r.items()) if all(v[1] is not None for v in r.values()) else None
print(f"  Delta0 in [{lo:.4e}, {('%.4e'%hi) if hi is not None else 'n/d (4x4 missing)'}]  threshold 0.004 -> {'N CERTIFIED' if hi is not None and hi<=0.004 else 'not certified'}")
json.dump(dict(r=r,lo=lo,hi=hi),open('out/d0_'+args[0]+'.json','w'))
# [N] midpoint estimate (P-block values, no tail): d0 ~ 2 log Z2 - log Z4
def mid(tag,e,name='untw'): return load(tag,e)['res'][name]['mid']
est={}
est['2x2']=2*math.log(mid(cube2,0))-math.log(mid(cube4,0))
est['2x4']=2*math.log(mid(s24m2,0))-math.log(mid(s24m4,0))
if len(args)>=7:
    z2=(mid(args[5],0)+mid(args[5],1)+mid(args[5],0,'tw')+mid(args[5],1,'tw'))/2
    est['4x4']=2*math.log(z2)-math.log(json.load(open(args[6]))['res']['untw']['mid'])
tot=sum(w[k]*v for k,v in est.items())
print('  [N] midpoint estimate: '+', '.join(f"{k}: {v:.3e}" for k,v in est.items())+f"  Delta0 ~ {tot:.3e}")
