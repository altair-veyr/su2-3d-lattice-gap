"""Independent sanity checks; run on the workstation with one BLAS/OpenMP thread."""
import itertools,json
import run_l4 as R
import numpy as np
# Exact block identity, and the inequality used twice in the buffered tail.
rng=np.random.default_rng(2711);maxerr=0.;minmargin=float('inf')
for k in range(40):
 A=rng.normal(size=(9,9));B=A@A.T/20
 H=B[:5,:5];X=B[:5,5:];C=B[5:,5:];Y=X@X.T
 direct=np.trace(np.linalg.matrix_power(B,4))
 c4=np.trace(np.linalg.matrix_power(C,4))
 c3=np.trace(C@C@C)
 assert c4<=c3**(4/3)+1e-12
 c3_bound=np.trace(np.abs(H)@np.abs(H)@np.abs(H))+3*np.sum(np.abs(H)*np.abs(Y).T)+3*c3**(1/3)*np.trace(Y)+c3
 assert np.trace(B@B@B)<=c3_bound+1e-12
 expanded=np.trace(np.linalg.matrix_power(H,4))+4*np.trace(H@H@Y)+2*np.trace(Y@Y)+4*np.trace(H@X@C@X.T)+4*np.trace(X@C@C@X.T)+c4
 finite,corr,_=R.fourth(np.abs(H),np.abs(Y),c4)
 assert finite+corr>=direct-1e-12
 maxerr=max(maxerr,abs(direct-expanded));minmargin=min(minmargin,finite+corr-direct)
print(json.dumps({'block_identity_max_error':maxerr,'fourth_bound_min_margin':minmargin,'cubic_and_Schatten_checks':40}),flush=True)
# q=2 row matrix versus direct sum over every horizontal assignment.
q=np.array([1.,.2]);rows=np.empty((16,16));R.lib.rows4(2,q,rows)
ref=np.zeros_like(rows)
def sing(a,b,c,d):return R.singlet(*sorted((a,b,c,d)))
for i in range(16):
 u=[i>>z&1 for z in range(4)]
 for j in range(16):
  v=[j>>z&1 for z in range(4)]
  for a in itertools.product(range(2),repeat=4):
   ref[i,j]+=np.prod([sing(u[z],v[z],a[z],a[(z+1)%4])*q[a[(z+1)%4]]*q[v[z]] for z in range(4)])
err=float(np.max(np.abs(rows-ref)));assert err<1e-14
print(json.dumps({'electric_q2_all_entries_max_error':err}),flush=True)
# Formula/strand comparison using a fresh unpatched Spatial reference.
lat=R.Lattice(4);ar=R.X.Arithmetic(False)
refsp=R.X.Spatial.__new__(R.X.Spatial);R.init(refsp,lat,1.5,ar)
sp=R.X.Spatial(lat,1.5,ar);states=list(R.X.basis(lat))
# Includes vacuum, fundamental/spin-1 plaquettes, adjacent rectangles and winds.
selected=states[:10]+states[-20:];exact=bounded=0;worst=0.
for i,a in enumerate(selected):
 for b in selected[:i+1]:
  if a.center!=b.center:continue
  ref=refsp.pair(a,b);v=sp.pair(a,b)
  if isinstance(ref,tuple):
   assert abs(v)<=abs(ref[0])+ref[1]+1e-10;bounded+=1
  else:
   d=abs(v-ref);assert d<1e-10,(a,b,v,ref);worst=max(worst,d);exact+=1
print(json.dumps({'strand_known_pairs':exact,'strand_CS_pairs':bounded,'strand_known_max_error':worst,'canonical_keys':len(sp.engine.memo)}),flush=True)
