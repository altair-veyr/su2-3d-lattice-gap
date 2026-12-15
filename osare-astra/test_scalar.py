"""Periodic real Gaussian scalar in 3D. t = mass times starting side."""
import numpy as np
from scipy.integrate import quad

def thermal(a,b,n,m,entropy=False):
    x=np.sin(np.pi*np.arange(a)/a)**2
    y=np.sin(np.pi*np.arange(b)/b)**2
    z=2*n*np.arcsinh(np.sqrt(x[:,None]+y[None,:]+m*m/4))
    r=np.exp(-z)
    g=-np.log1p(-r)
    return (g+z*r/(1-r) if entropy else g).sum()

def defect(n,m):
    def d(a,b):
        return 2*thermal(a,b,n,m)-thermal(a,b,2*n,m)
    return 4*d(n,n)+2*d(2*n,n)+d(2*n,2*n)

def determinant(n,m):
    x=4*np.sin(np.pi*np.arange(n)/n)**2
    return -0.5*sum(np.log(x[:,None]+x[None,:]+v+m*m).sum() for v in x)

def integral(t,k):
    j=np.arange(-k,k+1,dtype=float)**2
    def integrand(u):
        z=np.sqrt((t*u)**2+4*np.pi**2*(j[:,None]+j[None,:]))
        r=np.exp(-z)
        return 24*(-np.log1p(-r)+z*r/(1-r)).sum()/u**4
    return quad(integrand,1,2,epsabs=1e-14,epsrel=2e-14)

for t in (2,6,8):
    target,err=integral(t,12)
    print('t',t,'integral %.12g quad_est %.2g change_6_12 %.2g'%(target,err,abs(target-integral(t,6)[0])))
    for n in (8,16,32,64,128):
        m=t/n
        d=defect(n,m)
        h=3/(4*n)*sum((1 if i in (n,2*n) else 2)*(2*n/i)**4*thermal(i,i,i,m,True) for i in range(n,2*n+1))
        print('%3d D %.12g D-I %+.4g trapezoid-D %+.4g'%(n,d,d-target,h-d))
        if n==8:
            print('det check %.3g'%abs(8*determinant(n,m)-determinant(2*n,m)-d))
