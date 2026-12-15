"""OSA2 [N] deterministic diagnostics, no interval claims."""
import csv,json,math as m
from pathlib import Path
src=Path(__file__).resolve().parents[1]/'coverage-map'
tw=json.loads((src/'map5_deltas.json').read_text())
with (src/'out4_nS.csv').open() as f:
    rows={(int(r['Lx']),int(r['Ly']),int(r['tau']),float(r['beta'])):
          (float(r['L']),float(r['err'])) for r in csv.DictReader(f)}
w=(8,4,2)
def cap(l):
    a=m.expm1(4*l/3)
    for _ in range(5):
        a=min(a,m.exp(l)*(1+a**4)**.25-1)
    return a
def W(y): return -2*m.log1p(-y/2)
def check():
    for x in ([1,.03,.02],[1,.06,.025,.02,.01],[1,.4,.3,.2]):
        l=m.log(sum(x))-.25*m.log(sum(v**4 for v in x))
        assert cap(l)+1e-14>=sum(x)-1
        d=-m.log(sum((v*v/sum(u*u for u in x))**2 for v in x))
        assert abs(d-(2*m.log(sum(v*v for v in x))-m.log(sum(v**4 for v in x))))<1e-13
check()
print('[N] l_m n Y se Wcentral | z A1 A2 A3 Wupper g_required (mean_upper margin)_g=10,12')
for ell,bs in [(8,[2.6585,3.7032,4.7283]),(9,[2.4216,3.3579,4.2744])]:
    for n,b in zip((4,6,8),bs):
        co=(4,1,1,2,2,1) if ell==8 else (8,2,2,2)
        data=[tw[str((n,b,g))] for g in ('G1','G2','G3','G4','G1d','G2d')[:len(co)]]
        y=sum(c*r['d'] for c,r in zip(co,data))
        e=m.hypot(*(c*r['e'] for c,r in zip(co,data)))
        ls=[rows[i*n,j*n,n//2,b] for i,j in [(1,1),(2,1),(2,2)]]
        for z in (0,2):
            a=[cap(l+z*s) for l,s in ls]
            u=W(y+z*e)
            def bound(g):return u+sum(c*m.log1p(v*m.exp(-g/2)) for c,v in zip(w,a))
            lo,hi=0,100
            for _ in range(60):
                mid=(lo+hi)/2
                if bound(mid)<.05:hi=mid
                else:lo=mid
            if u<.05:
                assert abs(bound(hi)-.05)<1e-14
                assert hi<=2*m.log(sum(c*v for c,v in zip(w,a))/(.05-u))+1e-12
            print(ell,n,*(f'{v:.7f}' for v in (y,e,W(y))), '|',z,*(f'{v:.7f}' for v in (*a,u,hi if u<.05 else m.inf,*[v for g in (10,12) for v in (bound(g)/7,(.05-bound(g))/7)])))
print('[N] b T omega digits_per_decade')
for b in (1,3,6,8):
    for t in (9,18):
        h=2/m.pi*m.asin((b/t)**3)
        assert abs(h-2/m.pi*m.atan(b**3/m.sqrt(t**6-b**6)))<1e-15
        print(b,t,h,1/h)
