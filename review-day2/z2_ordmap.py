import sys; sys.dont_write_bytecode=True
from scan import *
def Fq(s):
    v=expm1(s); return inf if v*v>=2 else -log1p(-v*v/2)
def ordmap(n,beta):
    m0,m1,m2=(n,n,n),(2*n,n,n),(2*n,2*n,n)
    x,y,z=(d(m,i,beta,False) for i,m in enumerate((m0,m1,m2)))
    a=Fq(4*x+2*y+z); b_=Fq(4*y+2*z+a); c=Fq(4*z+2*a+b_)
    return 4*a+2*b_+c
def root(fn,t,lo=.05,hi=.8):
    for _ in range(40):
        mid=(lo+hi)/2
        if fn(mid)<=t: lo=mid
        else: hi=mid
    return lo
for t in (.031,.05):
    print(t,"L=2 ord-map(n=1):",root(lambda b:ordmap(1,b),t),"exact Delta(2):",root(lambda b:delta(2,b),t),
          "| L=4 ord-map(n=2):",root(lambda b:ordmap(2,b),t),"FF orig:",root(lambda b:ff_pair(2,b)[0],t),"FF tight:",root(lambda b:ff_pair(2,b)[1],t),flush=True)
