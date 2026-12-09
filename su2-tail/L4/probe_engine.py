import sys,time,json,multiprocessing as mp
sys.path[:0]=['.', '..', '../../su2-beta']
import strands4 as S
from extended import Arithmetic,basis,State,simple_cycle,disk_interior
from shells import Lattice
lat=Lattice(4); chosen=list(basis(lat))
for p in lat.parity_graphs():
 e=p.bit_count()
 if e not in (6,8) or not simple_cycle(lat,p):continue
 c=sum(((p&m).bit_count()%2)<<i for i,m in enumerate(lat.seams))
 if c==0 and e==8:chosen.append(State(lat.labels(p),rectangle=disk_interior(lat,p)))
 elif c in (1,2) and e==6:chosen.append(State(lat.labels(p),center=c,loop=p))
from strand_states import state_loops
keys=set()
t=time.monotonic()
for i,a in enumerate(chosen):
 for b in chosen[:i+1]:
  if a.center==b.center: keys.add(S.canonical(tuple(state_loops(lat,a)+state_loops(lat,b))))
print(json.dumps({'P_pairs_canonical':len(keys),'canonical_seconds':time.monotonic()-t}),flush=True)
keys=sorted(keys,key=lambda k:(-sum(m.bit_count() for _,m in k),k))
def work(k):
 eng=S.Engine([Arithmetic(False).r(n,2.) for n in range(29)])
 t=time.monotonic();v=eng.loops(k)
 return {'links':sum(m.bit_count() for _,m in k),'seconds':time.monotonic()-t,'value':v}
t=time.monotonic()
with mp.get_context('fork').Pool(12) as pool:
 for result in pool.imap_unordered(work,keys[:24],chunksize=1):print(json.dumps(result),flush=True)
print(json.dumps({'sample_wall_seconds':time.monotonic()-t}),flush=True)
