#!/usr/bin/env python3
"""Independent re-derivation checks for note v3 (RNC3B).
Python 3 standard library only; fractions/decimal. Run: python3 out/check.py > out/check.txt
"""
from fractions import Fraction as Fr
from decimal import Decimal as D, getcontext
import math
getcontext().prec = 80
out=[]
def P(*a): out.append(" ".join(str(x) for x in a))

P("== basic constants ==")
P("log(500/147)/4 =", math.log(500/147)/4, "> 0.306")
P("0.05-0.0271906 =", 0.05-0.0271906)
P("19*0.0228094 =", 19*0.0228094)
P("4454/625 =", Fr(4454,625), float(Fr(4454,625)))
P("log(1/(103.2/160))/32 =", math.log(1/(103.2/160))/32)
P("log(1/(12.9*0.05))/2 =", math.log(1/(12.9*0.05))/2)
P("log10 31447.35 - log10 2 =", 31447.35-math.log10(2))
P("log10 31447.35 - log10 1.81 =", 31447.35-math.log10(1.81))
P("log10 2049.77 - log10 2 =", 2049.77-math.log10(2))
P("log10 2049.77 - log10 1.81 =", 2049.77-math.log10(1.81))
P("log10(3^10)+86043*log10(2) =", 10*math.log10(3)+86043*math.log10(2), "< 28000")

P("\n== prop:nogo17 plane model (q=32,d=31,c=7/4,lambda=2^-30,eps=2lambda) ==")
q=32; d=31; c=D(7)/4; lam=D(1)/D(q**6); eps=2*lam
def r(b):
    e=(c*b).exp(); return (e-1)/(e+d)
def H(x): return 2*(1+d*x).ln()-(1+d*x*x).ln()
def e0(s,b): return 4*s*H(r(b)**(2*s*s))
def D0(s,b):
    rr=r(b)
    return 24*s*(1+d*rr**(s*s)).ln()-6*s*(1+d*rr**(4*s*s)).ln()
P("eps =", eps, float(eps))
P("K=qc^2/4 =", D(q)*c*c/4)
for b in ['1.76','1.80']:
    bd=D(b)
    P(f"beta={b}: r={r(bd):.12f} r(2b)={r(2*bd):.12f}")
    P(f"  e0(4;b)={e0(4,bd):.6e} Delta0(4;b)={D0(4,bd):.6e}")
    P(f"  e0(8;b)={e0(8,bd):.6e} e0(8;2b)={e0(8,2*bd):.6e} diff={e0(8,2*bd)-e0(8,bd):.6e}")
    P(f"  r(b)^128={r(bd)**128:.6e}  r(2b)^128={r(2*bd)**128:.10f}")
    P(f"  32H(r(2b)^128)={32*H(r(2*bd)**128):.8f}")
    P(f"  p(b)={float(d*(1-r(bd))/q):.6f} < 5/6={float(D(5)/6):.6f}")
P("M_8 = 24*8^3 =", 24*8**3)
P("3*1.80*M_8*eps =", 3*D('1.80')*24*8**3*eps, "< 1.3e-4")
P("2*beta*M_8*eps =", 2*D('1.80')*24*8**3*eps)
P("G lower 0.44939-0.0001236 =", 0.44939-0.0001236, "; stated 0.447477 > 19*0.0228094:", 0.447477>19*0.0228094)
P("area ratio beta=1.76:", float((-(r(2*D('1.76'))).ln())**-1/(-(r(D('1.76'))).ln())**-1))
P("area ratio beta=1.80:", float((-(r(2*D('1.80'))).ln())**-1/(-(r(D('1.80'))).ln())**-1))
P("variance bound =", float(3*(D(q)*c*c/4)*324/(2*(1-4*324*eps))+D(3)/D(4)*(324*eps)**2), "< 12100")
P("slope error =", float((D(q)*c*c/4)*D('1e-4')/2+(4+D('1e-4'))*eps/D('1e-4')))
P("b>=4 bound =", float(c*d/((4*c).exp()+d)+D('0.002')), "< 0.06")
P("0.06*(c+eps)*324^2 =", float(D('0.06')*(c+eps)*324**2), "< 12100")
P("q^{6-6v} lambda^{1-3v}=q^{12v}:",
  all(Fr(1,q**(6*v-6))*Fr(1,q**6)**(1-3*v)==q**(12*v) for v in range(1,10)))
P("32 log 32 =", 32*math.log(32), "> 108.6")
P("lambda*1.8 =", 2**-30*1.8)

P("\n== prop:nogo15 constants ==")
P("window t in [20/9,25/11) =", 20/9, 25/11)
P("10-64*0.0449 =", 10-64*0.0449, "=4454/625 =", 4454/625)
P("10-56*0.0449 =", 10-56*0.0449)

with open('out/check.txt','w') as f: f.write("\n".join(out)+"\n")
print("\n".join(out))
