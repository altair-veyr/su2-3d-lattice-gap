"""Compare the target subprocess to independently assembled exact expressions."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
from math import prod
from pathlib import Path
from random import Random
import subprocess
import sys

import numpy as np

from exact_audit import Radicals, adm, mul, sign, six, value
from global_audit import Geometry, cases, formula, psi, su2


def character_sum(g, labels, xs, coefficients, face):
    references = (Radicals(), Radicals())
    supported = [k for k,c in enumerate(coefficients) if c]
    for ks in product(supported, repeat=g.size):
        s,d = formula(g,labels,xs,ks)
        references[ks[face]%2].add(s*prod(coefficients[k] for k in ks), d)
    return references


@lru_cache(maxsize=4096)
def nine(a,b,c,d,e,f,g,h,i):
    # DLMF 34.6.2 in row-major notation.
    total = Radicals()
    for x in range(min(a+i,d+h,b+f)+1):
        total.add(*mul((sign(x)*(x+1),1),six(a,d,g,h,i,x),
                       six(b,e,h,d,x,f),six(c,f,i,x,a,b)))
    terms = [(c,d) for d,c in total.terms.items() if c]
    assert len(terms) <= 1
    return terms[0] if terms else (0,1)


@lru_cache(maxsize=4096)
def vertex_product(a,b,J,y,z,x):
    dimensions = (y+1)*(z+1)
    return mul((1,Q((x+1)*dimensions*prod(j+1 for j in J))),
               nine(a[0],a[1],y,b[0],b[1],z,J[0],J[1],x),
               nine(a[2],a[3],y,b[2],b[3],z,J[2],J[3],x))


def exact_product(g, left, right):
    a,ys = left
    b,zs = right
    for J in product(*(range(abs(s-t),s+t+1,2) for s,t in zip(a,b))):
        for xs in product(*g.channels(J)):
            local = [vertex_product(tuple(a[l] for l in legs),tuple(b[l] for l in legs),
                                    tuple(J[l] for l in legs),y,z,x)
                     for legs,y,z,x in zip(g.legs,ys,zs,xs)]
            coefficient = mul((1,prod(Q((s+1)*(t+1),j+1) for s,t,j in zip(a,b,J))),*local)
            if coefficient[0]:
                yield (J,xs), coefficient


def fixtures():
    requests = []
    rng = Random(5821)
    for dims in ((1,1),(2,1),(2,2)):
        g = Geometry(*dims)
        fundamental = list(product(range(2),repeat=g.size))
        small = cases(g,2,fundamental,3)
        states = sorted({(labels,xs) for labels,xs,_ in small})
        for labels,xs in rng.sample(states,min(18,len(states))):
            coefficients = [Q(3,8),Q(-5,8),Q(1,8)]
            for face in {0,g.size-1}:
                requests.append(("single",dims,(labels,xs,coefficients,face)))
        for cutoff in (20,24):
            coefficients = [Q(0)]*(cutoff+1)
            for k,c in ((0,3),(1,-1),(2,2),(cutoff-1,4),(cutoff,-3)):
                coefficients[k] = Q(c,8)
            large_ks = tuple(cutoff - (f%2) for f in range(g.size))
            near_boundary = tuple(sum(t[0] for t in its)%2+2 for its in g.incidents(large_ks))
            high_states = [((0,)*len(g.edges),(0,)*g.size),
                           (near_boundary,tuple(min(opts) for opts in g.channels(near_boundary)))]
            spike = tuple(2*cutoff if l%2 == 0 else 0 for l in range(len(g.edges)))
            high_states.append((spike,tuple(min(opts) for opts in g.channels(spike))))
            for labels,xs in high_states:
                for face in {0,g.size-1}:
                    requests.append(("single",dims,(labels,xs,coefficients,face)))
        states = [(labels,xs) for labels,xs in states if 0 < sum(labels) and max(labels)<=2]
        for _ in range(8):
            left,right = [rng.choice(states) for _ in range(2)]
            requests.append(("product",dims,(left,right)))
    return requests


def main():
    requests = fixtures()
    result = subprocess.run([sys.executable,"-B",str(Path(__file__).with_name("seed_probe.py"))],
                            input=json.dumps(requests,default=str),text=True,
                            stdout=subprocess.PIPE,check=True)
    observed = json.loads(result.stdout)
    assert len(observed) == len(requests)
    samples = {}
    rng = np.random.default_rng(763)
    for (mode,dims,payload),actual in zip(requests,observed):
        g = Geometry(*dims)
        counts = samples.setdefault(dims,dict(single=0,large=0,components=0,nonzero=0,
                                             odd=0,width=Q(0),products=0,terms=0,error=0.0))
        if mode == "single":
            labels,xs,coefficients,face = payload
            counts["single"] += 1
            counts["large"] += len(coefficients)>3
            counts["odd"] += sum(labels)%2
            expected = character_sum(g,labels,xs,coefficients,face)
            for rad,(left,right) in zip(expected,actual,strict=True):
                lo,hi = rad.bounds()
                assert Q(left) <= lo <= hi <= Q(right), (dims,payload,(lo,hi),(left,right))
                counts["components"] += 1
                counts["nonzero"] += not rad.zero()
                counts["width"] = max(counts["width"],Q(right)-Q(left))
        else:
            left,right = payload
            expected = dict(exact_product(g,left,right))
            terms = {(tuple(J),tuple(xs)):(Q(s),Q(d)) for J,xs,s,d in actual}
            assert len(terms)==len(actual) and terms.keys()==expected.keys()
            v = rng.normal(size=(8,len(g.edges),4))
            v /= np.linalg.norm(v,axis=-1,keepdims=True)
            config = su2(v[...,0]+1j*v[...,1],v[...,2]+1j*v[...,3])
            target = psi(g,*left,config)*psi(g,*right,config)
            recon = np.zeros_like(target)
            for key, pair in terms.items():
                reference = expected[key]
                check = Radicals()
                check.add(*pair)
                check.add(-reference[0],reference[1])
                assert check.zero(), (dims,left,right,key)
                recon += value(pair)*psi(g,*key,config)
            error = float(np.max(np.abs(target-recon)))
            assert error < 2e-12
            counts["products"] += 1
            counts["terms"] += len(terms)
            counts["error"] = max(counts["error"],error)
    for dims, counts in samples.items():
        counts["width"] = f'{float(counts["width"]):.6e}'
        counts["error"] = f'{counts["error"]:.6e}'
        print(f"{dims}: {counts}; discrepancies=0")


if __name__ == "__main__":
    main()
