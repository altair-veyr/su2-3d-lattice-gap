"""Verifica dell'autovalore irrilevante: Wilson vs Villain con lo stesso sigma_lat (modo rilevante compensato),
differenza di c_1 lungo i livelli, a debole accoppiamento. Atteso (teoria cumulanti, p=4): rapporto 8 per livello."""
import numpy as np
from hier import *
from scipy.optimize import brentq
def villain_c(b): return np.exp(-n_arr*(n_arr+2)/(2.0*b))
def sig(cf,b):
    c=cf(b)
    for k in range(60):
        if c[1]<1e-60: break
        c=step(c)
    return -(np.log(c[1])+4.0/3*np.log(2))/4.0**k
out=[]
for bW in [200.0, 800.0, 3200.0]:
    s=sig(wilson_c,bW)
    bV=float(np.exp(brentq(lambda lb: np.log(sig(villain_c,np.exp(lb)))-np.log(s),np.log(bW*0.5),np.log(bW*2),xtol=1e-14)))
    cW=flow(wilson_c(bW),8); cV=flow(villain_c(bV),8)
    d=[(cW[k][1]-cV[k][1]) for k in range(9)]
    line=f"betaW={bW} betaV={bV:.8g}  c1^W-c1^V per livello: "+" ".join('%.3e'%x for x in d)
    line2="   rapporti d_k/d_(k+1): "+" ".join('%.2f'%(d[k]/d[k+1]) for k in range(8) if d[k+1]!=0)
    print(line); print(line2); out+= [line,line2]
open('out/irrelevant.txt','w').write("\n".join(out)+"\n")
