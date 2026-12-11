"""Test quantitativo della spiegazione del 16: famiglia f_lambda(U) = exp(beta cos psi + lambda*beta*(1-cos psi)^2).
Il termine quartico di log f e' beta*psi^4*(1/24 + lambda/4): deviazione irrilevante standardizzata O(1/beta),
nulla a lambda* = -1/6. Previsione: Delta F_j ~ A(lambda) 16^{-j} + B(lambda) 32^{-j}, con A(lambda) proporzionale a
(lambda + 1/6); a lambda = -1/6 il rapporto passa da 16 a 32 (come Villain).
Linea di fisica costante propria di ogni famiglia; chiusura A = 1 (come hierarchical-toy)."""
import numpy as np, time
from common import *
lines=[]
def P(x): print(x, flush=True); lines.append(x)
def fam(lam):
    return lambda b, nmax=NMAX: c_from_logf(lambda p: b*(np.cos(p)-1.0) + lam*b*(1.0-np.cos(p))**2, nmax)
P("# controllo quadratura: lambda=0 contro wilson_c (ive), max |c_n - c_n^W| a beta=4, 300: %.1e %.1e" % (
    np.max(np.abs(fam(0.0)(4.0)-wilson_c(4.0))), np.max(np.abs(fam(0.0)(300.0)-wilson_c(300.0)))))
J = 6
sig_ref = sigma_family(wilson_c, 4.0)   # stessa taglia fisica per tutte le famiglie: sigma_0 = sigma_W(beta=4)
P(f"# sigma_0 comune = sigma_Wilson(4) = {sig_ref:.6g}; beta_0(lambda) scelto con sigma(beta_0) = sigma_0")
res = {}
for lam in [-1/3, -1/4, -1/6, -1/12, 0.0, 1/6]:
    t0=time.time()
    cf = fam(lam)
    beta0 = beta_for_sigma(cf, sig_ref, lo=1.0, hi=20.0)
    betas, s0 = line_of_physics(cf, beta0, J)
    for m0 in [1, 2]:
        F = [Fclos_stable(flow(cf(b), m0+j)[-1], 1) for j,b in enumerate(betas)]
        dF = [F[j+1]-F[j] for j in range(J)]
        res[(lam,m0)] = dF
        P(f"lambda={lam:+.4f} m0={m0} sigma0={s0:.5g} betas={['%.4g'%b for b in betas]}")
        P("   F_j   = " + " ".join('%.10f'%x for x in F))
        P("   dF_j  = " + " ".join('%+.3e'%x for x in dF))
        P("   rapp. = " + " ".join('%.2f'%(dF[j]/dF[j+1]) for j in range(J-1)))
        P("   16^j dF_j = " + " ".join('%+.4e'%(dF[j]*16**j) for j in range(J)))
    P(f"   ({time.time()-t0:.0f} s)")
P("# A(lambda)/(lambda+1/6) stimato da 16^j dF_j - (correzione 32^-j eliminata con Richardson su j=4,5):")
for m0 in [1,2]:
    for lam in [-1/3, -1/4, -1/12, 0.0, 1/6]:
        d = res[(lam,m0)]
        a4, a5 = d[4]*16**4, d[5]*16**5          # a_j = A + B 2^-j  => A = 2 a5 - a4
        A = 2*a5 - a4
        P(f"m0={m0} lambda={lam:+.4f}  A ~ {A:+.4e}   A/(lambda+1/6) = {A/(lam+1/6):+.4e}")
open('out/improved_action.txt','w').write("\n".join(lines)+"\n")
