"""Wilson action cumulants. Run from repository root."""
import numpy as np
from scipy.special import ive
from math import comb, factorial
rng = np.random.default_rng(513)
def bessel(n,b,k):
    # jets for beta -> beta*(1+t), common exponential frozen at t=0
    j=np.arange(1,k+1)
    a=np.array([sum(comb(r,i)*ive(j-r+2*i,b) for i in range(r+1))
                *(b/2)**r/factorial(r) for r in range(5)],dtype=np.longdouble)
    a/=a[0,0].copy()
    for r in range(1,5): a[r]-=a[r-1]
    # factor out linear exponential of dominant term
    u=-a[1,0]
    def mul(x,y):
        return np.array([sum(x[i]*y[r-i] for i in range(r+1)) for r in range(5)])
    a=mul(a,[u**i/factorial(i) for i in range(5)])
    p=np.zeros_like(a); p[0]=1
    for _ in range(n*n): p=mul(p,a)
    z=p.sum(axis=1); z/=z[0].copy()
    return 24*(z[4]-z[1]*z[3]-z[2]**2/2+z[1]**2*z[2]-z[1]**4/4)
def prod(a,b):
    w,x,y,z=a.T; r,s,t,u=b.T
    return np.stack((w*r-x*s-y*t-z*u,w*s+x*r+y*u-z*t,
                     w*t+y*r+z*s-x*u,w*u+z*r+x*t-y*s),axis=1)
def dag(a): return a*[1,-1,-1,-1]
def heat(k):
    w=np.empty(len(k)); i=np.arange(len(k))
    while i.size:
        v=rng.gamma(1.5,size=len(i))/k[i]
        w[i]=1-v
        i=i[rng.random(len(i))**2>1-v/2]
    x=rng.normal(size=(len(k),3))
    return np.column_stack((w,x*np.sqrt((1-w*w)/(x*x).sum(1))[:,None]))
def run(n,b):
    V=n**3
    sites=np.arange(V).reshape((n,)*3)
    plus,minus=[np.array([np.roll(sites,s,d).ravel() for d in range(3)]) for s in (-1,1)]
    U=np.zeros((3,V,4)); U[:,:,0]=1
    groups=[]
    for d in range(3):
        for parity in range(2):
            i=np.flatnonzero(np.indices(sites.shape).sum(0)%2==parity)
            paths=[]
            for e in range(3):
                if e==d: continue
                j=minus[e,i]
                paths.extend([(e,i,d,plus[e,i],plus[d,i],False),(e,j,d,j,plus[d,j],True)])
            groups.append((d,i,paths))
    samples=[]
    for sweep in range(12400):
        for d,i,paths in groups:
            h=0
            for e,j,mu,l,r,back in paths:
                a,c=U[e,j],U[e,r]
                h+=prod(prod(dag(a) if back else a,U[mu,l]),c if back else dag(c))
            norm=np.linalg.norm(h,axis=1)
            U[d,i]=prod(heat(b*norm),h/norm[:,None])
        if sweep>=400:
            s=sum((prod(U[d],U[e,plus[d]])*prod(U[e],U[d,plus[e]])).sum()
                  for d in range(3) for e in range(d))
            samples.append(b*(3*V-s))
    assert np.max(abs((U*U).sum(2)-1))<1e-12
    x=np.array(samples)
    def stat(y):
        t=y-y.mean(); v=(t*t).mean()
        return np.array([y.mean(),v,(t**4).mean()-3*v*v])/V
    for B in (60,30):
        blocks=x.reshape(B,-1)
        jk=np.array([stat(np.delete(blocks,i,0)) for i in range(B)])
        print('MC n beta block mean/V var/V k4/V SE',n,b,len(x)//B,
              B*stat(x)-(B-1)*jk.mean(0),jk.std(0)*np.sqrt(B-1),flush=True)
if __name__=='__main__':
    for n in (4,6):
        print('n beta SU2-2D(k=16,32) U1-free3D SU2-free3D',n,n,
              *(bessel(n,n,k) for k in (16,32)),6*(n**3-1),18*(n**3-1),flush=True)
        run(n,n)
