"""Refine the completed fourth-moment scan with the buffered cubic moment.

For C>=0, Tr C^4 <= (Tr C^3)^(4/3). Reuses the measured P-row bounds,
recomputes only Q1 and the electric moment t=3. No interval claims.
"""
import json,time,math
import run_l4 as R
import numpy as np
old={};sectors={};empty=None
for line in open('run-double.log'):
 if line.startswith('{"sector"'):
  s=json.loads(line);sectors[s['sector']]=s
 elif line.startswith('sector 3 empty_P C4 '):empty=float(line.split()[-1])
 elif line.startswith('{"beta"'):
  v=json.loads(line);old[v['beta']]=(v,sectors,empty);sectors={};empty=None
assert len(old)==3,'Wait for the base scan to finish'
lat,chosen,totals=R.geometry()
q1=[R.X.complement_shell(lat,tuple(chosen),c,8) for c in range(4)]
_,groups=R.shell_counts(lat,14,chosen+sum(q1,[]))
for beta,(base,rows,empty) in old.items():
 t=time.monotonic();ar=R.X.Arithmetic(False);r=ar.r(1,beta)
 spatial=R.X.Spatial(lat,beta,ar);second=R.X.Spatial(lat,2*beta,ar)
 for sp in (spatial,second):
  pairs=[]
  for q in q1:
   pairs.extend(((a,b) for i,a in enumerate(q) for b in q[:i+1]) if sp is spatial else ((s,s) for s in q))
  R.prefill(sp,pairs)
 prefix3=sum(dim*math.prod((n+1)*ar.r(n,beta)**3 for n in spins) for (_,spins,_),dim in totals.items())
 rem3=max(0.,R.electric(beta,3)-prefix3)
 third=R.X.Spatial(lat,3*beta,ar)
 factor=((1+ar.eta(beta))**3*ar.c0(3*beta)/ar.c0(beta)**3/(1-ar.eta(3*beta)))**16
 rem=rem3*factor*sum(third.powers(16))
 parts=[0.]*4
 for (c,spins,sizes),dim in groups.items():
  parts[c]+=dim*math.prod(ar.r(n,beta)**3 for n in spins)*math.prod(third.face_max(m) for m in sizes)
 parts=[factor*x+rem for x in parts]
 scale=(ar.c0(2*beta)/ar.c0(beta)**2*(1+ar.eta(beta))**2/(1-ar.eta(2*beta)))**16
 correction=0.
 for c,q in enumerate(q1):
  Wa,_=R.T.entry_matrix(spatial,q,ar);d=R.X.roots(q,beta,ar);h=R.X.t_interval.sandwich(Wa,d)
  zd=np.array([r**10*x*x*R.diag_upper(second,s)*scale for s,x in zip(q,d)])
  rt=np.sqrt(np.maximum(0.,zd));Y=rt[:,None]*rt[None,:]
  c3=float(np.trace(h@h@h))+3*float(np.sum(h*Y.T))+3*parts[c]**(1/3)*float(np.trace(Y))+parts[c]
  c4old=empty if c==3 else rows[c]['C4'];c4=min(c4old,c3**(4/3))
  if c==3:corr=c4
  else:
   row=rows[c];root=c4**.25
   corr=4*row['trH2Y']+2*row['trY2_bound']+4*root*row['trHY']+4*root**2*row['trY']+c4
  correction+=corr
  print(json.dumps({'beta':beta,'sector':c,'Q2_C3':parts[c],'C3':c3,'old_C4':c4old,'refined_C4':c4,'correction':corr}),flush=True)
 small=math.log(base['finite']+correction)-64*math.log1p(-ar.eta(beta))
 print(json.dumps({'beta':beta,'delta4_refined_hi_double':8*small-base['large_lo'],'delta4_direct_hi_double':base['delta4_hi_double'],'finite':base['finite'],'correction':correction,'large_lo':base['large_lo'],'electric3_remainder':rem3,'Q2_C3_shared_remainder':rem,'seconds':time.monotonic()-t}),flush=True)
