"""La linea di fisica serve davvero solo al primo ordine? Confronto, per Wilson (A=1, beta0=4):
 (a) linea sigma-appaiata (come hierarchical-toy);
 (b) linea "perturbativa" beta_{j+1} = 2 beta_j + c0, con c0 = limite (Richardson) di beta_{j+1} - 2 beta_j sulla linea (a)
     (in 3D l'analogo sarebbe uno spostamento costante calcolabile in perturbazione);
 (c) linea ingenua beta_j = beta0 2^j (c0 = 0).
Previsione (README §1.5): (a) 16^-j; (b) il residuo beta_{j+1}-2beta_j-c0 = O(1/beta_j) da' dF_j = O(beta_j^-2) ~ 4^-j;
(c) errore O(1/beta_j) ~ 2^-j."""
import numpy as np
from common import *
lines=[]
def P(x): print(x); lines.append(x)
J=7; b0=4.0
betas,_ = line_of_physics(wilson_c, b0, J)
P("# linea sigma: beta_{j+1}-2beta_j = " + " ".join('%.6f'%(betas[j+1]-2*betas[j]) for j in range(J)))
d = [betas[j+1]-2*betas[j] for j in range(J)]
c0 = 2*d[J-1]-d[J-2]   # Richardson: d_j ~ c0 - K 2^-j
lines_def = {"sigma": betas,
             "perturbativa(c0=%.5f)"%c0: [2**j*(b0+c0)-c0 for j in range(J+1)],
             "ingenua": [b0*2**j for j in range(J+1)]}
for name, bl in lines_def.items():
    for m0 in [1,2]:
        F=[Fclos_stable(flow(wilson_c(b), m0+j)[-1],1) for j,b in enumerate(bl)]
        dF=[F[j+1]-F[j] for j in range(J)]
        P(f"{name} m0={m0}: dF_j = " + " ".join('%+.3e'%x for x in dF))
        P("      rapporti = " + " ".join('%.2f'%(dF[j]/dF[j+1]) for j in range(J-1)))
open('out/perturbative_line.txt','w').write("\n".join(lines)+"\n")
# Controllo della previsione analitica per il nucleo del calore: f_t^2 = f_{t/2} * (psi/sin psi) (Poisson, a meno di e^{-pi^2/t})
# => passo beta -> beta/2 - 1/12 => beta_{j+1} - 2 beta_j -> 1/6 per Villain; per Wilson la costante e' diversa (trascinamento
# O(1) dal contenuto irrilevante O(1/beta) dell'azione di Wilson).
bV,_ = line_of_physics(villain_c, 4.0, J)
P("# Villain: beta_{j+1}-2beta_j = " + " ".join('%.6f'%(bV[j+1]-2*bV[j]) for j in range(J)) + "   (previsione 1/6 = 0.166667)")
open('out/perturbative_line.txt','w').write("\n".join(lines)+"\n")
