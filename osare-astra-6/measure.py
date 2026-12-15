"""Numerical, unreviewed. From repository root. No simulations."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import quad
from math import exp, expm1, log1p, floor, ceil
import json,csv,sys
here=Path(__file__).resolve().parent
src=here.parent/'coverage-map'
raw=src/'data/out_flux'
tw=json.loads((src/'map7_deltas.json').read_text())
cache=here/'plaquettes.json'
saved=json.loads(cache.read_text()) if cache.exists() else {}
def stats(folder,geom):
    d={}
    for path in sorted(folder.glob('fx_'+geom+'_b*.jsonl')):
        rows=[json.loads(line) for line in path.open()]
        r=rows[0]
        assert len(set(q['blk'] for q in rows))==len(rows)
        d.setdefault(r['beta'],[]).append(np.array([q['p'] for q in rows]))
    ans={}
    for b,c in d.items():
        assert len(c)==4 and len(set(map(len,c)))==1
        err=[]
        for m in (1,2,4):
            z=np.array(c)[:,:len(c[0])//m*m].reshape(-1,m).mean(1)
            err.append(z.std(ddof=1)/np.sqrt(len(z)))
        ans[b]=np.mean(c),max(err)
    if folder==raw:
        if not ans: return {float(b):v for b,v in saved[geom].items()}
        assert len(ans)=={8:10,12:14}[int(geom.split('x')[0])]
        saved[geom]={str(b):v for b,v in ans.items()}
    return ans
def integrate(a,c,k):
    x=np.array([0.]+sorted(set(a)&set(c)))
    g=np.array([0.]+[k*(a[b][0]-c[b][0]) for b in x[1:]])
    se=np.array([0.]+[k*np.hypot(a[b][1],c[b][1]) for b in x[1:]])
    spline=CubicSpline(x,np.eye(len(x)))
    def at(b):
        assert x[0]<b<=x[-1]
        w=spline.integrate(0,b)
        assert abs(w@g-quad(CubicSpline(x,g),0,b,points=x[x<b])[0])<1e-10
        trap=np.trapezoid(np.interp(np.r_[x[x<b],b],x,g),np.r_[x[x<b],b])
        return w@g,np.linalg.norm(w*se),trap-w@g
    return at
def cap(L):
    a=expm1(4*L/3)
    for _ in range(8):
        a=min(a,expm1(L+log1p(a**4)/4))
    return a
def up(x):return ceil(x*1e6)/1e6
def down(x):return floor(x*1e6)/1e6
for n,bs in [(4,[2.6585,2.4216,2.2301,2.0719]),(6,[3.7032,3.3579,3.0798,2.8507])]:
    m=2*n
    cube=stats(raw,f'{m}x{m}x{m}')
    half=integrate(stats(raw,f'{m}x{m}x{n//2}'),cube,6*n**3)
    direct=integrate(stats(Path(sys.argv[1]) if len(sys.argv)>1 else raw,f'{m}x{n}x{m}'),
                     stats(Path(sys.argv[1]),f'{m}x{m}x{m}') if len(sys.argv)>1 else cube,24*n**3)
    fits={float(r['beta']):r for r in csv.DictReader((src/f'out4_flux_energies_n{n}.csv').open()) if int(r['Lx'])==int(r['Ly'])==m}
    print('N: n beta t lm e se trap-e L se trap-L | S: 2s(L),2s(+2), g_req(+2,.05), 2s(+2,g=8), margins(.05,.0758,.075)')
    for b in bs+[n/t for t in (1.6,2,2.5)]:
        e,de,dt=direct(b)
        L,dL,dl=half(b)
        a=cap(L+2*dL)
        u=2*log1p(a*exp(-4))
        print(n,*[f'{v:.6f}' for v in (b,n/b,3.972*n/b*(1+.9/b),e,de,dt,L,dL,dl)],'|',up(2*log1p(cap(L)**2)) if L>=0 else 'NA',up(2*log1p(a*a)),up(max(0,2*np.log(a/expm1(.025)))) if a*a>expm1(.025) else 0,up(u),*[down(x-u) for x in (.05,.0758,.075)])
    print('N/S: beta G dG G4 err | single neutral, equivalent multiplicity cap, s ceiling(G-2err, L+2err, G4+2err), 2s ceiling, margins')
    for b in bs[:2]:
        f=fits[b]
        g,dg=[n*float(f[k]) for k in ('E_G','err_G')]
        t=tw[str((n,b,'G4'))]
        L,dL,_=half(b)
        a=cap(L+2*dL)
        s=log1p(a*exp(-g/2+dg))-log1p(-t['d']-2*t['e'])
        print(b,g,dg,t['d'],t['e'],'|',exp(-g),up(a*exp(g/2)),up(s),up(2*s),*[down(x-2*s) for x in (.05,.0758,.075)])
    print('S: beta s0 s_highmass s_lowmass e_model, 2s(+2L+abs(trap-L))')
    for b in bs[:2]:
        f=fits[b]
        def band(z):
            j=np.arange(-n,n)
            p2=(2*np.sin(np.pi*j/m))**2
            levels=[]
            for name in ('G','Fx','Fy'):
                mass=float(f['E_'+name])+z*float(f['err_'+name])
                mom=p2[:,None]+p2 if name=='G' else p2
                levels.extend((n*np.sqrt(mass**2+mom)).ravel())
            q=np.exp(-np.array(levels))
            s=log1p(sum(q))
            return s,2*s-log1p(q@q)
        L,dL,dl=half(b)
        print(b,band(0)[0],band(1)[0],band(-1)[0],band(0)[1],up(2*log1p(cap(L+2*dL+abs(dl))**2)))
if len(sys.argv)==1: cache.write_text(json.dumps(saved,indent=2)+'\n')
from fractions import Fraction as F
assert F('1.22')**3>F('1.79')
assert F('1.158')**4>F('1.79')*(1+F('.22')**4)
assert 2*F('.158')**2<F('.05')
x=F('4.8432')
import math
assert 1536*x**27/math.factorial(27)/(1-x/28)<F('1e-6')
for r in csv.DictReader((src/'out4_nS.csv').open()):
    if r["Lx"]==r["Ly"] and (r["Lx"],r["tau"]) in [('8','2'),('12','3')] and r['beta'] in ['2.6585','2.4216','3.7032','3.3579']:
        m=int(r['Lx'])
        check=integrate(stats(raw,f'{m}x{m}x{m//4}'),stats(raw,f'{m}x{m}x{m}'),6*(m//2)**3)
        assert abs(check(float(r['beta']))[0]-float(r['L']))<1e-6
