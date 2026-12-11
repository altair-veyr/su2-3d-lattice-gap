"""Recompute the enumerated part of Tr D_Q^m with a larger EL for an existing t4gen sector file (matrix part untouched). usage: fix_tail.py file.json newEL"""
import sys, os, json, math
from fractions import Fraction as Fr
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
sys.path.insert(0,os.path.join(ROOT,'mk-test')); sys.path.insert(0,os.path.join(ROOT,'seed-reimpl'))
f=sys.argv[1]; EL=int(sys.argv[2]); S=json.load(open(f))
os.environ['NCUT']=str(S['N'])
from slice22 import Weight, I, isum, frac_lo, frac_hi
from lattice import Torus
from spinnet import enumerate_labels, vertex_options
T=Torus(S['L1'],S['L2']); wt=Weight('wilson',Fr(S['beta'])); m=S['m']; e=S['e']; EP=S['EP']
r=[wt.I(n) for n in range(EL+10)]
tr=[]
for lab in enumerate_labels(T,EL,Emin=EP+2):
    if T.sector(lab)!=e: continue
    mult=1
    for v_ in range(T.V): mult*=len(vertex_options(*(lab[l] for l in T.legs[v_])))
    w=I(float(mult))
    for q in lab: w=w*(r[q]**m)
    tr.append(w)
S['trDQ_enum']=str(Fr(isum(tr).hi)*(1+Fr(1,10**12))); S['EL']=EL
json.dump(S,open(f,'w'),indent=1); print(f,'EL',EL,'trDQ',float(Fr(S['trDQ_enum'])))
