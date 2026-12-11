# Rigorous (exact rational, outward-rounded) majorant of delta_1 on the 2x4x2 torus, mode 1, via the centre-sector cycle expansion.
#   Z_0 = sum_{A cycle} Z_A, Z_k = sum (-1)^{|A cap S|} Z_A, Z_A = int prod_{p in A} sinh(b cos) prod_{p notin A} cosh(b cos)  (A ranges over Z2 2-cycles)
#   |Z_A|/Z_empty <= tanh(b)^{|A|}.   delta = 2 sum_{A odd} Z_A / sum_A Z_A.
#   (H)  Z_A >= 0 for every cycle A  ==>  delta <= 2 O/(1+O),  O = sum_{A odd} x^{|A|}, x = tanh(b) rounded up.
#   (noH) only |Z_A|<=x^|A| Z_empty: delta <= 2 O/(1-E-O), E = sum_{A even, A!=0} x^|A|, valid if E+O<1.
import json
from fractions import Fraction as F
cnt={tuple(map(int,k.split(","))):v for k,v in json.load(open("cycle_counts.json")).items()}
def exp_iv(z):          # z>=0 rational: rigorous [lo,hi] for e^z
    s=F(0);t=F(1);N=int(4*z)+30
    for k in range(N): s+=t; t=t*z/(k+1)
    return s, s+2*t       # tail < 2*t since z/(N+1) < 1/2
def tanh_up(b):
    lo,hi=exp_iv(2*b); return (hi-1)/(hi+1)     # monotone in e^{2b}
def bessI(n,b):          # approx (float-ish, only for the informational LO column)
    s=0.0;t=(b/2)**n
    import math; t/=math.factorial(n)
    for k in range(40): s+=t; t*=(b/2)**2/((k+1)*(k+1+n))
    return s
MC={0.6129:4.2091e-3,0.6667:5.7879e-3,0.7359:8.4081e-3,0.8287:1.3411e-2,0.9614:2.3598e-2}
rows=[]
for bs in ["0.05","0.1","0.15","0.2","0.25","0.3","0.35","0.4","0.45","0.5","0.6129","0.6667","0.7359","0.8287","0.9614"]:
    b=F(bs); x=tanh_up(b)
    O=F(0);E=F(0)
    for (sz,p1,p2),v in cnt.items():
        if sz==0: continue
        if p1==1: O+=v*x**sz
        else: E+=v*x**sz
    dH=2*O/(1+O)
    dN=2*O/(1-E-O) if E+O<1 else None
    bf=float(b); lo=8*(bessI(2,bf)/bessI(1,bf))**4
    rows.append((bs,float(dH),float(dN) if dN is not None else None,lo))
    print(f"beta={bs:7s} tanh<={float(x):.5f}  delta<=  H: {float(dH):.4g}   noH: {('%.4g'%float(dN)) if dN is not None else 'n/a':8s}  LO(planes)={lo:.4g}  MC={MC.get(float(bs),'')}")
json.dump(rows,open("bound_rows.json","w"))
