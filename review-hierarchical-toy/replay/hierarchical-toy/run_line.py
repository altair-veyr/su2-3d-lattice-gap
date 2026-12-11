"""Linea di fisica costante sigma_lat(beta_j)=sigma_0/4^j, scatola m_j=m0+j livelli (taglia fisica fissa 2^m0 /sqrt(sigma_0)... ).
Output: out/line.txt"""
import sys, numpy as np
from hier import *
from scipy.optimize import brentq
J=7
def beta_for(sig):
    f=lambda lb: np.log(sigma(np.exp(lb))[0])-np.log(sig)
    return float(np.exp(brentq(f, np.log(0.3), np.log(3000), xtol=1e-12)))
lines=[]
def P(*a):
    s=" ".join(str(x) for x in a); print(s); lines.append(s)
for b0 in [1.5, 2.0, 3.0, 4.0, 6.0]:
    s0=sigma(b0)[0]
    betas=[b0]+[beta_for(s0/4.0**j) for j in range(1,J+1)]
    P(f"## beta0={b0}  sigma0={s0:.6g}  betas={['%.4g'%b for b in betas]}")
    P("# ratio beta_{j+1}/beta_j:", ['%.4f'%(betas[j+1]/betas[j]) for j in range(J)])
    for m0 in [0,1,2,3]:
        cs=[flow(wilson_c(bj), m0+j)[-1] for j,bj in enumerate(betas)]
        for A in [1,2,4]:
            F=[Fclos_stable(c,A) for c in cs]
            dF=[F[j+1]-F[j] for j in range(J)]
            P(f"m0={m0} A={A} l*sqrt(sigma)=%.4g"%(2**m0*np.sqrt(s0)), "F_j=",['%.6g'%x for x in F])
            P("      dF_j=",['%.3e'%x for x in dF])
        dc=[np.max(np.abs(cs[j+1][:12]-cs[j][:12])) for j in range(J)]
        P(f"m0={m0} max_n<12 |c_(j+1)-c_j| =",['%.3e'%x for x in dc], " c1_j=",['%.5g'%c[1] for c in cs])
open('out/line.txt','w').write("\n".join(lines)+"\n")
