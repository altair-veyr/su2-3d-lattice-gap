"""Exploratory double L=4 fourth-moment strand bound. No interval certificate."""
import sys,time,json,ctypes,math
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
sys.path[:0]=['.','..','../../su2-beta']
import numpy as np
import extended as X
import tail as T
import strands4 as S
from strand_states import state_loops
from shells import Lattice,singlet,shell_counts
from feasibility import candidates  # performs the small independent geometry audit
import double8

@cache
def data(self,cut):
 rows=[]
 for p in self.parity_graphs():
  e=p.bit_count()
  if e>cut:continue
  c=sum(((p&m).bit_count()%2)<<i for i,m in enumerate(self.seams))
  base=self.labels(p)
  for k in range((cut-e)//2+1):
   for inc in combinations_with_replacement(range(self.links),k):
    labels=list(base);mask=p
    for link in inc:labels[link]+=2;mask|=1<<link
    dim=1
    for edges in self.vertices:
     dim*=singlet(*sorted(labels[link] for link in edges))
     if not dim:break
    if dim:rows.append((c,e+2*k,tuple(labels),mask,dim))
 return rows
Lattice.shell_data=data

@cache
def geometry(cut=14):
 lat=Lattice(4);chosen=list(X.basis(lat))
 for p in lat.parity_graphs():
  e=p.bit_count()
  if e not in (6,8) or not X.simple_cycle(lat,p):continue
  c=sum(((p&m).bit_count()%2)<<i for i,m in enumerate(lat.seams))
  if c==0 and e==8:chosen.append(X.State(lat.labels(p),rectangle=X.disk_interior(lat,p)))
  elif c in (1,2) and e==6:chosen.append(X.State(lat.labels(p),center=c,loop=p))
 data(lat,cut)
 _,totals=shell_counts(lat,cut,())
 return lat,chosen,totals

ENG={}
init=X.Spatial.__init__
def patched(self,*args,**kw):
 init(self,*args,**kw)
 if self.lat.side!=4:return
 eng=ENG.setdefault(self.beta,S.Engine(self.r[:self.ar.N+1]));self.engine=eng
 original=self.pair
 def pair(a,b,unknown=True):
  la,lb=state_loops(self.lat,a),state_loops(self.lat,b)
  if la is None or lb is None:return original(a,b,unknown)
  return eng.loops(tuple(la+lb))[0]
 self.pair=pair
X.Spatial.__init__=patched
T.EXACT=True

lib=ctypes.CDLL(str(Path('electric4.so').resolve()))
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.rows4.argtypes=[ctypes.c_int,arr,arr];lib.rows4.restype=None

def electric(beta,power=2):
 import trace as tr
 q=np.ascontiguousarray([(n+1)*X.Arithmetic(False).r(n,beta)**power for n in range(9)])
 rows=np.empty((9**4,9**4));t=time.monotonic()
 lib.rows4(9,q,rows)
 # Tr R^4 = ||R^2||_F^2 after symmetrizing the positive row transfer.
 # R_ij = horizontal(i,j)*vertical(j); similarity by sqrt(vertical).
 vertical=np.array([math.prod(q[(i//9**k)%9] for k in range(4)) for i in range(9**4)])
 root=np.sqrt(vertical)
 rows*=root[:,None]/root[None,:]
 symerr=float(np.max(np.abs(rows-rows.T)))
 square=rows@rows
 value=float(np.sum(square*square))
 beyond=32*tr.geometric_term(beta,9,3,power)*(np.sum(np.arange(1,10)**2*q)+tr.geometric_term(beta,9,3,power))**31
 print(json.dumps({'electric_seconds':time.monotonic()-t,'power':power,'electric':value,'spin_tail':beyond,'symmetry_error':symerr}),flush=True)
 return value*(1+2e-12)+beyond

_WORKER=None
def work(key):return key,_WORKER.evaluate(tuple((n,S.cycle_from_mask(m)) for n,m in key))
def prefill(spatial,pairs):
 import multiprocessing as mp
 global _WORKER
 keys=set()
 for a,b in pairs:
  la,lb=state_loops(spatial.lat,a),state_loops(spatial.lat,b)
  if la is not None and lb is not None:keys.add(S.canonical(tuple(la+lb)))
 keys=[k for k in keys if k not in spatial.engine.memo];_WORKER=spatial.engine
 print('prefill_keys',spatial.beta,len(keys),flush=True)
 with mp.get_context('fork').Pool(12) as pool:
  for key,val in pool.imap_unordered(work,keys,chunksize=2):spatial.engine.memo[key]=val

def diag_upper(spatial,s):
 v=spatial.pair(s,s)
 return abs(v[0])+v[1] if isinstance(v,tuple) else v

def fourth(H,Y,c4):
 trY=float(np.trace(Y));hy=float(np.sum(H*Y.T));h2y=float(np.sum((H@H)*Y.T))
 y2=min(trY**2,float(np.sum(Y*Y.T)))
 root=max(0,c4)**.25
 finite=float(np.trace(H@H@H@H))
 corr=4*h2y+2*y2+4*root*hy+4*root**2*trY+c4
 return finite,corr,{'trY':trY,'trHY':hy,'trH2Y':h2y,'trY2_bound':y2,'C4':c4}

# Cache doubled-slice combinatorics across beta values.
double8.geometry=cache(double8.geometry)
for name in ('counts_faces','counts_disk'):
 fn=getattr(double8,name);memo={}
 def wrapped(a,b,_fn=fn,_memo=memo):
  key=(id(a),id(b))
  if key not in _memo:_memo[key]=_fn(a,b)
  return _memo[key]
 # orbit_reps rebuilt per beta; retain reps for stable ids below.
 setattr(double8,name,wrapped)
# Cache orbit reps by stable block list identity; geometry is cached.
oldreps=double8.orbit_reps;repcache={}
def reps(states,disk):
 key=(id(states),disk)
 if key not in repcache:repcache[key]=oldreps(states,disk)
 return repcache[key]
double8.orbit_reps=reps

def run(beta):
 t=time.monotonic();ar=X.Arithmetic(False);r=ar.r(1,beta)
 lat,chosen,totals=geometry();q1=[X.complement_shell(lat,tuple(chosen),c,8) for c in range(4)]
 _,groups=shell_counts(lat,14,chosen+sum(q1,[]))
 print('geometry',Counter(s.center for s in chosen),[len(s) for s in q1],len(lat.shell_data(14)),flush=True)
 spatial=X.Spatial(lat,beta,ar);second=X.Spatial(lat,2*beta,ar)
 for sp in (spatial,second):
  pairs=[]
  for c in range(4):
   p=[s for s in chosen if s.center==c];ss=p+q1[c]
   if sp is spatial:pairs.extend((a,b) for i,a in enumerate(ss) for b in ss[:i+1])
   else:
    pairs.extend((a,b) for i,a in enumerate(p) for b in p[:i+1]);pairs.extend((s,s) for s in q1[c])
  prefill(sp,pairs)
 # Use the t=2 electric tail and ratio monotonicity to avoid cancellation at t=4.
 w2=lambda spins:math.prod((n+1)*ar.r(n,beta)**2 for n in spins)
 prefix2=sum(dim*w2(spins) for (_,spins,_),dim in totals.items())
 remainder2=max(0.,electric(beta)-prefix2)
 remainder4=r**32*remainder2 # energies >14 are even, hence >=16
 fourthsp=X.Spatial(lat,4*beta,ar)
 factor=((1+ar.eta(beta))**4*ar.c0(4*beta)/ar.c0(beta)**4/(1-ar.eta(4*beta)))**16
 rem=factor*remainder4*sum(fourthsp.powers(16))
 part=[0.]*4
 for (c,spins,sizes),dim in groups.items():
  part[c]+=dim*math.prod(ar.r(n,beta)**4 for n in spins)*math.prod(fourthsp.face_max(m) for m in sizes)
 part=[factor*x+rem for x in part]
 print('tail4',part,'shared_remainder',rem,flush=True)
 scale=(ar.c0(2*beta)/ar.c0(beta)**2*(1+ar.eta(beta))**2/(1-ar.eta(2*beta)))**16
 finite=correction=0.
 for c in range(4):
  p=[s for s in chosen if s.center==c];q=q1[c]
  # Buffered C=QBQ, Q1 at E=8, Q2 starts at E=10 in all four sectors.
  Wa,_=T.entry_matrix(spatial,q,ar);d=X.roots(q,beta,ar);h=X.t_interval.sandwich(Wa,d)
  zd=np.array([r**10*x*x*diag_upper(second,s)*scale for s,x in zip(q,d)])
  yy=np.sqrt(np.maximum(0,zd));Y=yy[:,None]*yy[None,:]
  cf,cc,cp=fourth(h,Y,part[c]);c4=cf+cc
  if not p:
   correction+=c4;print('sector',c,'empty_P','C4',c4,flush=True);continue
  W,E=spatial.matrix(p);M2,E2=second.matrix(p);d=X.roots(p,beta,ar)
  H=X.t_interval.sandwich(np.abs(W)+E,d)
  radius=E2*scale+np.abs(W)@E+E@np.abs(W)+E@E
  V=X.t_interval.sandwich(np.abs(M2*scale-W@W)+radius,d)
  mag=np.array([[T.magnitude(spatial,a,b) for b in q] for a in p])
  X1=d[:,None]*mag*X.roots(q,beta,ar)[None,:]
  Y=X1@X1.T+r**10*V
  # Vacuum: inherited explicit shells E=8,10, valid on the 4x4 lattice too.
  if c==0:
   X.VAC_SHELLS=(8,10)
   u=X.vacuum_shell_bound(spatial,chosen,beta,r,ar,V[0,0])
   Y[0,0]=min(Y[0,0],u)
  diag=np.maximum(0,np.diag(Y));Y=np.minimum(Y,np.sqrt(diag[:,None]*diag[None,:]))
  f,co,pieces=fourth(H,Y,c4);finite+=f;correction+=co
  print(json.dumps({'sector':c,'finite':f,'correction':co,'C4_parts':cp,**pieces}),flush=True)
 tlarge=time.monotonic();large=double8.doubled_lower(beta,ar,4,verbose=True)
 print('large_seconds',time.monotonic()-tlarge,flush=True)
 small=math.log(finite+correction)-64*math.log1p(-ar.eta(beta))
 delta=8*small-large
 print(json.dumps({'beta':beta,'delta4_hi_double':delta,'finite':finite,'correction':correction,'small_hi':small,'large_lo':large,'seconds':time.monotonic()-t}),flush=True)

if __name__=='__main__':
 for b in sys.argv[1:]:run(float(b))
