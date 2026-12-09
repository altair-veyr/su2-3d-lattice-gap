import json, ast, math, sys, numpy as np
sys.dont_write_bytecode=True
from analyze import derived
P=json.load(open('analysis_out.json'))
def load(beta):
    raw=P[str(beta)]['raw']
    logs,errs=({ast.literal_eval(t):{int(m):v for m,v in row.items()} for t,row in e.items()} for e in raw[:2])
    return logs,errs,raw[2],raw[3]
def p975(beta,off=(),ns=20000,seed=408,key='ffT'):
    logs,errs,br,bre=load(beta); rng=np.random.default_rng(seed); out=[]
    for _ in range(ns):
        ls={t:{m:v+(0 if t in off else errs[t][m]*rng.standard_normal()) for m,v in row.items()} for t,row in logs.items()}
        ds=[br[i]+(0 if ('B',i) in off else bre[i]*rng.standard_normal()) for i in range(3)]
        # nota: stesso ordine di estrazioni per riproducibilita' relativa
        out.append(derived(ls,ds)[key])
    out=sorted(out); return out[math.ceil(.975*ns)-1], float(np.median(out))
if __name__=="__main__":
    for beta in (2.0,2.1):
        print("beta",beta)
        print(" tutto           ",p975(beta))
        print(" nessun rumore   ",p975(beta,off=tuple(list(load(beta)[0].keys())+[('B',0),('B',1),('B',2)]),ns=10))
        for name,off in (("no ponti",(('B',0),('B',1),('B',2))),("no 2^3",((2,2,2),)),("no (4,2,2)",((4,2,2),)),("no (4,4,2)",((4,4,2),)),("no 4^3",((4,4,4),))):
            print(" ",name,p975(beta,off=off))
