"""Small tests. No Wilson 3D data."""
from fractions import Fraction as Q
from math import factorial, fsum, log1p
from decimal import Decimal as D, localcontext
from scipy.special import ive

print('[D] rational checks')
B=8*Q('0.01655')*Q('0.645')**4*Q('1.01')
U=Q(5,4)*B+Q(3,128)*Q('0.6')
assert U<Q('0.0449')
print('node, interpolated',B,U)
assert 2*Q(3,10)/10 < Q('0.069')
assert sum(Q(5,2)**i / factorial(i) for i in range(6))>10
print('[D] spike: F=log cosh(k*(b-mid)), fourth derivative of -F at midpoint')
for k in (1,4,16):
    # At midpoint fourth derivative of -F is 2*k**4.
    print('k, fourth derivative',k,2*k**4)

# Direct series independent of scaled Bessel evaluation
def series(j,b):
    term=D(1)
    for i in range(1,j+1):
        term*=b/(2*i)
    s=term
    k=0
    while True:
        k+=1
        term*=b*b/(4*k*(j+k))
        if term < s*D('1e-49'):
            return s
        s+=term

def delta(n,b):
    a=ive(1,b)
    return log1p(fsum((ive(j,b)/a)**(n*n) for j in range(2,25)))

print('[N] SU2 2D: n beta coarse fine(4b) fine(4b-4) abs discrepancy max')
with localcontext() as ctx:
    ctx.prec=55
    for n in (4,8,16,32):
        b=n*n//4
        vals=[]
        err=0
        for m,c in ((n,b),(2*n,4*b),(2*n,4*b-4)):
            v=delta(m,c)
            vals.append(v)
            a=series(1,D(c))
            ref=sum((series(j,D(c))/a)**(m*m) for j in range(1,13)).ln()
            err=max(err,abs(v-float(ref)))
        print(n,b,*('%.12g'%v for v in vals),'%.3g'%err)
        assert vals[1]>vals[0]>vals[2]

print('[N] cubic interpolation SU2 2D, b=sqrt(beta), n=2*(k+2), h=1')
for k in (4,8,16,32):
    n=2*(k+2)
    f=lambda x: delta(n,x*x)
    y=[f(k+j) for j in (-1,0,1,2)]
    p=(-y[0]+9*y[1]+9*y[2]-y[3])/16
    err=abs(f(k+.5)-p)
    print(k,'midpoint, abs error, k^4 error','%.10g %.4g %.4g'%(f(k+.5),err,k**4*err))

print('[D] single square: r_half=3/10, g=5, e upper < 0.06')
# Independent direct test of the thermal bound with a finite spectrum
# x_j=exp(-l E_j/2). Three equal levels, two charged.
x=[Q(1,13)]*3
assert sum(v*v for v in x)==Q(3,169)
print('[D] three-level excited spectrum: exp(e) =',
      (1+sum(v*v for v in x))**2/(1+sum(v**4 for v in x)))

assert Q('0.8901')**16 < Q('0.645')**4
assert Q('0.01655')*Q('0.8901')**16 < Q(1,160)
print('[N] independent interpolation, max absolute discrepancy in midpoint residual')
with localcontext() as ctx:
    ctx.prec=55
    discrepancies=[]
    for k in (4,8,16,32):
        n=2*(k+2)
        def residual(f):
            return f(k+.5)+(f(k-1)-9*f(k)-9*f(k+1)+f(k+2))/16
        def ref_delta(x):
            b=D(x)**2
            a=series(1,b)
            return sum((series(j,b)/a)**(n*n) for j in range(1,13)).ln()
        discrepancies.append(abs(float(residual(ref_delta))-residual(lambda x:delta(n,x*x))))
    print('%.4g'%max(discrepancies))
