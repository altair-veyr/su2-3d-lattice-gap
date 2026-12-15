"""Exact outward iteration and independent numerical Bessel check."""
from fractions import Fraction as Q
from math import factorial as fac, comb
def upper(x):
    return Q(-(-x.numerator*10**15//x.denominator),10**15)
def exp_up(x):
    assert 0<=x<=1
    return upper(sum(x**k/fac(k) for k in range(19))+2*x**19/fac(19))
def W(a):
    assert a>=1 and (a-1)**2<2
    return upper(2/(2-(a-1)**2))
def step(a):
    b=upper(a*a*W(a))
    c=upper(b*b*W(b))
    return W(c),upper(W(a)**4*W(b)**2*W(c))
assert step(Q('1.01'))[0]<=Q('1.01') and step(Q('1.01'))[1]<=Q('1.022')
for s in ('0.05','0.069','0.075','0.0758','0.07583'):
    a=exp_up(Q(s))
    for k in range(15):
        a,d=step(a)
        if d<=1+Q('0.022') and a<=1+Q('0.01'):
            print('[D]',s,'factor',2**(k+1),'exp(Delta), exp(e) upper',d,a)
            break
    else: raise AssertionError
print('[D] interpolated upper',Q(9,8)*Q('0.022')*Q('1.01')*Q(8,7)+Q(3,128)*Q('0.6'))
# exact arithmetic at finite truncation: power series of 2 I_j(beta)/beta
def mul(x,y):
    return [sum(x[i]*y[k-i] for i in range(k+1)) for k in range(5)]
def direct(n,J,K):
    z=[0]*5
    for j in range(1,J+1):
        a=[sum(Q(n,2)**(j+2*i-1)*comb(j+2*i-1,k)/(fac(i)*fac(i+j))
               for i in range(K)) for k in range(5)]
        p=[1,0,0,0,0]
        for _ in range(n*n): p=mul(p,a)
        z=[x+y for x,y in zip(z,p)]
    # Z' = F' Z
    f=[]
    for r in range(4):
        f.append(((r+1)*z[r+1]-sum(f[i]*z[r-i] for i in range(r)))/z[0])
    return float(6*f[3])
for n in (4,6):
    print('[N] independent',n,direct(n,12,24),direct(n,20,36))
for n in (4,6):
    k=2*n
    while True:
        tail=Q((2*n)**(k+1),fac(k+1))/(1-Q(2*n,k+2))
        if 24*n**3*tail<=Q(1,1000): break
        k+=1
    print('[D] n=beta, degree, log cost upper',n,k,upper(24*n**3*tail))
