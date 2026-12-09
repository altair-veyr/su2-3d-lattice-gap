import numpy as np, math, sys, os
from numpy.polynomial import legendre as Lg
sys.dont_write_bytecode=True
from ana import node_val
nodes,w=Lg.leggauss(8); lam=(nodes+1)/2
def prof(base):
    g=[];e=[]
    for l in lam:
        v,s,c=node_val(dict(base,par=float(l)),1); g.append(v); e.append(s)
    return np.array(g),np.array(e)
# integrando f(lam); coefficienti di Legendre (su x in [-1,1]) tramite interpolazione esatta di grado 7
def coeffs(g):
    V=Lg.legvander(nodes,7); return np.linalg.solve(V,g)
for beta in (1.6,2.0):
  print("beta",beta)
  for mode,N,arg,fac in (("T",(2,2,2),7,2),("T",(4,2,2),1,2),("T",(4,4,2),7,2),("T",(4,4,4),7,2),("B",(4,2,2),0,1),("B",(4,4,2),1,1),("B",(4,4,4),2,1)):
    base=dict(mode=mode,N=list(N),beta=beta,arg=arg)
    if N==(4,4,4) and mode=="T": base["dir"]="raw_hi"
    try:
        g,e=prof(base)
    except Exception as ex:
        print(mode,N,arg,"manca",ex); continue
    c=coeffs(g); I=beta*fac*c[0]/1  # integrale su lam in [0,1] = c0 (media su x)
    # errore di troncamento stimato ~ ultimo coefficiente * norma; statistico del coefficiente 7:
    c7err=np.sqrt(((Lg.legvander(nodes,7)[:,7]*0)**2).sum())
    print(mode,N,arg,"I=",round(beta*fac*c[0],5),"|c_k|*beta*fac:",np.round(np.abs(c)*beta*fac,5).tolist(), "err nodi max",round(float(e.max())*beta*fac,5))
