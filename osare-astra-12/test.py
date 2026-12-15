"""Small deterministic diagnostics, all outputs numerical."""
from math import comb, log, lcm, factorial
import numpy as np
from scipy.special import ive

def defect(u,L,b):
    p=4*np.sin(np.pi*np.arange(L)/L)**2
    w=2*np.arcsinh(np.sqrt(p[:,None]+p[None,:]+b**-2)/2)
    x=np.exp(-u*w)
    return np.sum(np.log1p(x)-np.log1p(-x))

def fisher(N,b):
    p=4*np.sin(np.pi*np.arange(2*N)/(2*N))**2
    lam=(p[:,None,None]+p[None,:,None]+p[None,None,:])
    # periodic and antiperiodic halves
    a,c=[np.sort(lam[i::2].ravel()) for i in (0,1)]
    f=lambda x: .5*np.log1p(3*b*b*x/(1+b*b*x))
    d=f(c)-f(a)
    return sum(d),sum(abs(d)),sum(abs(np.add.reduceat(d,np.arange(0,len(d),N*N))))

print('[N] n beta e_start D_start D_mid D_end rate1 rate2 G sorted block residual')
for n in (4,6,8,12,24):
    b=n/7
    a,m,z=[defect(n*r,4*n,b*r) for r in (1,2**.5,2)]
    g,c,h=fisher(2*n,b)
    print(n,*('%.10g'%v for v in (b,defect(n,2*n,b),a,m,z,2*log(m/a,2),2*log(z/m,2),g,c,h,g-z+defect(2*n,4*n,b))))

# Exact exponential generating coefficients in x=b/2
K=384
scale=lcm(*range(1,2+K//12))
def product(a,b):
    r=[0]*(K+1)
    for i,x in enumerate(a):
        if not x: continue
        w=1
        for j in range(K-i+1):
            r[i+j]+=w*x*b[j]
            w=w*(i+j+1)//(j+1)
    return r
def torus(A):
    total=[0]*(K+1)
    for d in range(1,2+K//A):
        a=[0]*(K+1)
        for k in range(d-1,K+1,2):
            j=(k-d+1)//2
            a[k]=comb(k,j)*d//(j+d)
        # a = d I_d(2x)/x
        r=[1]+[0]*K
        power=A
        while power:
            if power%2:r=product(r,a)
            power//=2
            if power:a=product(a,a)
        for k,v in enumerate(r):
            total[k]+=v*(scale//d)**A
    return product(total,[(2*A)**k for k in range(K+1)])
A=12
a=torus(A)
p=product(a,a)
q=torus(2*A)
print('[N] b logratio(K) Bessel difference mean_q std_q')
def direct(A,b):
    return np.log1p(sum((ive(np.arange(2,81),b)/ive(1,b))**A))
for b in (2,3,4):
    x=b/2
    def terms(v):
        return np.array([s*int(2*x)**k/(factorial(k)*2**k*scale**(2*A)) for k,s in enumerate(v)])
    w=terms(q)
    r=log(sum(terms(p))/sum(w))
    k=np.arange(K+1)
    mu=w@k/sum(w)
    print(b,r,2*direct(A,b)-direct(2*A,b),r-2*direct(A,b)+direct(2*A,b),mu,(w@(k-mu)**2/sum(w))**.5)
print('[N] k log h_k')
for k in (0,12,80,120,160,180,200,220,240,300,384):print(k,log(p[k]/q[k]))
print('[D] first k with h_k > 1.02 (integer comparison)',next(i for i in range(K+1) if 50*p[i]>51*q[i]))
def twice(v):return [z<<i for i,z in enumerate(v)]
num=product(twice(p),q)
den=product(twice(q),p)
print('[D] first mixed ratio > 1.022',next(i for i in range(K+1) if 500*num[i]>511*den[i]))
for b in (2,):
    w=np.array([v/(factorial(k)*scale**(4*A)) for k,v in enumerate(den)])
    print('[N] mixed G, mean',log(sum(u/(factorial(k)*scale**(4*A)) for k,u in enumerate(num))/sum(w)),w@np.arange(K+1)/sum(w))
for k in (228,250,270,288,320,350,384):print('[N]',k,log(num[k]/den[k]))
# Exact prefix comparisons at x=1 with geometric remainder.
def check(cap):
    diff=0
    for i,(u,v) in enumerate(zip(num,den)):
        diff=i*diff+cap*v-10**6*u
        if diff<0:return False
    return diff*(K+1-288)>=10**6*num[K]*288
lo,hi=10**6,1022000
assert check(hi)
while hi-lo>1:
    mid=(hi+lo)//2
    if check(mid):hi=mid
    else:lo=mid
print('[D] prefix + tail cap / 1e6',hi)
print('[D] first mixed ratio > 1.023',next(i for i in range(K+1) if 1000*num[i]>1023*den[i]))
assert 1000*num[270]>1024*den[270]
z=np.exp(.05)
for _ in range(2):
    z=z*z/(1-(z-1)**2/2)
for n in (4,6,8,12,24):
    j=np.arange(n,2*n+1)
    H=(n/j)**2*(.20+(log(z)-.20)*(2-j/n))
    D=np.array([defect(i,4*n,i/7) for i in j])
    print('[N] barrier n, max signed violation',n,max(np.diff(D-H)+(D-H)[:-1]/j[:-1]))
    print("[N] max signed violation, 3/j",max(np.diff(D-H)+3*(D-H)[:-1]/j[:-1]))
