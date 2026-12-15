"""Generate only. Variance and cost assumptions from flux-box/nS_jobs.py."""
import numpy as np
from pathlib import Path
from scipy.interpolate import CubicSpline
jobs=[]
for n,end in [(4,2.75),(6,3.75)]:
    x=np.arange(0,end+.01,.125)
    w=CubicSpline(x,np.eye(len(x))).integrate(0,end)[1:]
    v=np.interp(x[1:],[0,1,2,3,6,9],[.25,.228,.19,.136,.030,.02])
    # var contribution a/N, optimize for fixed cost N*volume
    V=4*n**3
    a=(6*V*w)**2*v*1.4/3
    C=2*np.sqrt(a).sum()/.015**2
    cost=var=0
    sizes=[]
    for j,b in enumerate(x[1:]):
        for y in [n,2*n]:
            vol=V*y//n
            N=C*np.sqrt(a[j])/vol
            B=max(1000,int(np.ceil(N/400000))*1000)
            blocks=int(np.ceil(N/(4*B)))
            sizes.append(4*blocks*B)
            var+=a[j]/(vol*4*blocks*B)
            cost+=vol*4*(blocks*B+2000)*1e-6/3600
            for c in range(61,65):
                jobs.append(f'osa6_{n}_{j}_{y}_{c}|../flux-box/run_flux.py OUT {b:.4f} {2*n} {y} {2*n} {c} {blocks} {B} 2000 1 0')
    print(n,len(w),min(sizes),max(sizes),np.sqrt(var),cost)
assert len(set(l.split('|')[0] for l in jobs))==len(jobs)
Path(__file__).with_name('jobs.txt').write_text('\n'.join(jobs)+'\n')
