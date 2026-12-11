"""Perche' la differenza c1^W - c1^V cala di 4 per livello (e non di 8).
Wilson e Villain con la stessa sigma_lat. Si scrive la differenza delle due traiettorie in L_n = -log c_n come
   dL_n ~ ds*C_n + da*C_n^2 + db*C_n^3 + ...,  C_n = n(n+2)/4  (Casimir),
fit ai minimi quadrati sui n con s*C_n <= 6 (bulk gaussiano). Previsioni (README §1.3):
   da (quartico, non standardizzato) x 1/2 per livello;  ds (modo rilevante, trascinato da da) x 1/4;
   standardizzati: ds/s e da/s^2 entrambi x 1/8.
Inoltre il rapporto (ds/s)/(da/s^2) e' fissato dall'autofunzione 1/8 di T: psi_4 = |u|^4 - (40/7)|u|^2  =>  -20/7 = -2.857
(qui s = coefficiente di C_n = t = 2/beta_eff, |u|^2 = t k^2/2, k^2 = 4C+1)."""
import numpy as np
from common import *
lines=[]
def P(x): print(x); lines.append(x)
Cn = n_arr*(n_arr+2)/4.0
for bW in [800.0, 3200.0]:
    s = sigma_family(wilson_c, bW)
    bV = beta_for_sigma(villain_c, s, lo=bW*0.5, hi=bW*2)
    cW = flow(wilson_c(bW), 7); cV = flow(villain_c(bV), 7)
    P(f"## beta_W={bW}  beta_V={bV:.8g}")
    P("# k  s_k(fit V)   ds          da          ds/s        da/s^2     (ds/s)/(da/s^2) | rapporti ds, da, ds/s, da/s^2")
    prev=None
    for k in range(8):
        LW = -np.log(cW[k]); LV = -np.log(cV[k])
        s_k = np.polyfit(Cn[1:6], LV[1:6], 1)[0]
        nmax = int(np.max(np.nonzero(s_k*Cn <= 6.0)[0]))
        X = np.vstack([Cn[1:nmax+1]**p for p in range(1,5)]).T
        coef,*_ = np.linalg.lstsq(X, (LW-LV)[1:nmax+1], rcond=None)
        ds, da = coef[0], coef[1]
        row = (ds, da, ds/s_k, da/s_k**2)
        r = "" if prev is None else " | " + " ".join(f"{prev[i]/row[i]:6.2f}" for i in range(4))
        P(f"{k}  {s_k:.4e}  {ds:+.3e}  {da:+.3e}  {ds/s_k:+.3e}  {da/s_k**2:+.3e}  {(ds/s_k)/(da/s_k**2):+.4f}{r}")
        prev=row
P("# previsione (Teorema A, autofunzione): (ds/s)/(da/s^2) -> -20/7 = %.4f per t -> 0" % (-20/7))
open('out/slaving.txt','w').write("\n".join(lines)+"\n")
