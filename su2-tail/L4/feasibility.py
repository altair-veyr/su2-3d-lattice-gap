"""Bounded L=4 geometry/cost probe; run only on the workstation. No Delta evaluation."""
import sys, time, json, math
from collections import Counter
from itertools import combinations_with_replacement
sys.path.insert(0, '../')
sys.path.insert(0, '../../su2-beta')
from shells import Lattice, singlet
from extended import basis, State, simple_cycle, disk_interior
lat = Lattice(4)
t0 = time.monotonic()
parities = lat.parity_graphs()
hist = Counter(p.bit_count() for p in parities)
candidates = {cut: sum(n*math.comb(32+(cut-e)//2,(cut-e)//2) for e,n in hist.items() if e<=cut) for cut in (8,10,12,14)}
print(json.dumps({'parity_count':len(parities), 'parity_histogram':dict(sorted(hist.items())), 'candidate_counts':candidates}), flush=True)
# Exhaust only E <= 8; no cached full list, no all-increment materialization.
counts = Counter(); valid_rows = Counter(); chosen = list(basis(lat))
# L=4 charged deformed winds first occur at E=6, unlike E=5 for L=3.
for p in parities:
    e = p.bit_count()
    if e not in (6,8) or not simple_cycle(lat,p): continue
    c = sum(((p&m).bit_count()%2)<<i for i,m in enumerate(lat.seams))
    if c==0 and e==8:
        chosen.append(State(lat.labels(p), rectangle=disk_interior(lat,p)))
    elif c in (1,2) and e==6:
        chosen.append(State(lat.labels(p),center=c,loop=p))
selected = Counter(s.labels for s in chosen)
t1 = time.monotonic(); attempted=0
for p in parities:
    e = p.bit_count()
    if e>8: continue
    c = sum(((p&m).bit_count()%2)<<i for i,m in enumerate(lat.seams))
    base = lat.labels(p)
    for k in range((8-e)//2+1):
        for inc in combinations_with_replacement(range(32),k):
            attempted += 1
            labels = list(base)
            for link in inc: labels[link] += 2
            dim = 1
            for edges in lat.vertices:
                dim *= singlet(*sorted(labels[link] for link in edges))
                if not dim: break
            if dim:
                counts[e+2*k,c] += dim-selected[tuple(labels)]
                valid_rows[e+2*k,c] += 1
elapsed=time.monotonic()-t1
print(json.dumps({'P_dimensions':dict(Counter(s.center for s in chosen)), 'shell_complement_dimensions':{str(k):v for k,v in sorted(counts.items())}, 'valid_label_rows':{str(k):v for k,v in sorted(valid_rows.items())}, 'enumerated_candidates':attempted,'enumeration_seconds':elapsed, 'candidate_seconds':elapsed/attempted,'linear_extrapolation_seconds':{cut:n*elapsed/attempted for cut,n in candidates.items()},'total_seconds':time.monotonic()-t0}),flush=True)
