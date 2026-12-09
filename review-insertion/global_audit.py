"""SU(2) cubature from polynomial moments and direct integrand evaluation."""
from functools import lru_cache
from itertools import product
from math import comb, prod, sqrt
from random import Random

import numpy as np
from numpy.polynomial.legendre import leggauss

from exact_audit import adm, cg, mags, mul, sign, value, vertex_formula


class Geometry:
    def __init__(self, width, height):
        self.size = width*height

        def site(x, y):
            return x % width + width*(y % height)

        self.legs, self.corners, self.faces = [], [], []
        self.edges = [None]*(2*self.size)
        for y in range(height):
            for x in range(width):
                p, east, north = site(x,y), site(x+1,y), site(x,y+1)
                west, south = site(x-1,y), site(x,y-1)
                self.edges[2*p:2*p+2] = [(p,east), (p,north)]
                self.legs.append((2*p,2*p+1,2*west,2*south+1))
                self.corners.append((p,west,site(x-1,y-1),south))
                self.faces.append(((2*p,1),(2*east+1,1),(2*north,-1),(2*p+1,-1)))

    def channels(self, labels):
        return [tuple(x for x in range(sum(labels[l] for l in legs[:2])+1)
                      if adm(*(labels[l] for l in legs[:2]), x)
                      and adm(*(labels[l] for l in legs[2:]), x))
                for legs in self.legs]

    def incidents(self, ks):
        occurrences = [[] for _ in self.edges]
        for face, boundary in enumerate(self.faces):
            for i, (edge, direction) in enumerate(boundary):
                start, end = 4*face+i, 4*face+(i+1)%4
                occurrences[edge].append((ks[face], direction, start, end))
        return occurrences


def formula(g, labels, xs, ks):
    return mul((1, prod(n+1 for n in labels)),
               *(vertex_formula(*(labels[i] for i in legs), x,
                                *(ks[i] for i in corners))
                 for legs,x,corners in zip(g.legs,xs,g.corners)))


def su2(z, w):
    result = np.empty(z.shape+(2,2), dtype=complex)
    result[...,0,0], result[...,0,1] = z, w
    result[...,1,0], result[...,1,1] = -w.conj(), z.conj()
    return result


def adjoint(u):
    return u.swapaxes(-1,-2).conj()


def rep(n, u):
    result = np.zeros(u.shape[:-2]+(n+1,n+1), complex)
    a,b,c,d = u[...,0,0],u[...,0,1],u[...,1,0],u[...,1,1]
    for j in range(n+1):
        for r in range(n-j+1):
            for s in range(j+1):
                i = r+s
                result[...,i,j] += (comb(n-j,r)*comb(j,s) *
                    sqrt(comb(n,j)/comb(n,i))*a**(n-j-r)*c**r*b**(j-s)*d**s)
    return result


@lru_cache(maxsize=256)
def iota(e,n,w,s,x):
    out = np.zeros((e+1,n+1,w+1,s+1))
    for i,j,k,l in np.ndindex(out.shape):
        p,q,r,t = e-2*i,n-2*j,w-2*k,s-2*l
        mu = -p-q
        if mu == -r-t and mu in mags(x):
            out[i,j,k,l] = (sign(i+j+(x-mu)//2) *
                           value(mul(cg(e,n,x,-p,-q),cg(w,s,x,r,t))) / sqrt(x+1))
    return out


def network_tensors(g, labels, xs, offset=0):
    args = []
    for (e,n,w,s), x in zip(g.legs,xs):
        args.extend([iota(labels[e],labels[n],labels[w],labels[s],x),
                     [offset+2*e,offset+2*n,offset+2*w+1,offset+2*s+1]])
    return args


def psi(g, labels, xs, config):
    args = [item for l,n in enumerate(labels)
            for item in (rep(n,config[:,l]), [0,1+2*l,2+2*l])]
    return sqrt(prod(n+1 for n in labels))*np.einsum(
        *args,*network_tensors(g,labels,xs,offset=1),[0],optimize=("greedy",2_000_000))


def q8_points(g):
    vectors = np.concatenate((np.eye(4), -np.eye(4)))
    nodes = su2(vectors[:,0]+1j*vectors[:,1],vectors[:,2]+1j*vectors[:,3])
    components, tree = list(range(g.size)), []
    for l,(source,target) in enumerate(g.edges):
        a,b = components[source],components[target]
        if a != b:
            tree.append(l)
            components = [a if c == b else c for c in components]
    free = [l for l in range(len(g.edges)) if l not in tree]
    grid = np.indices((8,)*len(free)).reshape(len(free),-1).T
    config = np.broadcast_to(np.eye(2),(len(grid),len(g.edges),2,2)).astype(complex)
    config[:,free] = nodes[grid]
    return config


def q8_integral(g, labels, xs, ks, config):
    assert all(n+sum(t[0] for t in terms) <= 3
               for n,terms in zip(labels,g.incidents(ks)))
    total = 0j
    for i in range(0,len(config),2048):
        batch = config[i:i+2048]
        result = psi(g,labels,xs,batch)
        for k,boundary in zip(ks,g.faces):
            if k:
                hol = np.broadcast_to(np.eye(2),(len(batch),2,2))
                for l,direction in boundary:
                    hol = hol @ (batch[:,l] if direction == 1 else adjoint(batch[:,l]))
                result *= np.trace(rep(k,hol),axis1=-2,axis2=-1)
        total += result.sum()
    return total/len(config)


@lru_cache(maxsize=64)
def moment(n, first, second):
    degree = n+first+second
    order = degree//2+1
    t, weights = leggauss(order)
    angles = np.exp(2j*np.pi*np.arange(degree+1)/(degree+1))
    z = np.sqrt((1+t[:,None,None])/2)*angles[None,:,None]
    w = np.sqrt((1-t[:,None,None])/2)*angles[None,None,:]
    u = su2(*np.broadcast_arrays(z,w)).reshape(-1,2,2)
    weights = np.repeat(weights/2/(degree+1)**2,(degree+1)**2)
    return np.einsum('t,tij,tab,tcd->ijabcd',weights,rep(n,u),rep(first,u),
                     rep(second,adjoint(u)),optimize='greedy')


def cubature(g, labels, xs, ks):
    args = network_tensors(g,labels,xs)
    offset = 2*len(g.edges)
    for l,terms in enumerate(g.incidents(ks)):
        (k,forward,a,b),(q,backward,c,d) = sorted(terms,key=lambda t:-t[1])
        assert (forward,backward) == (1,-1)
        # Repeated corner IDs describe distinct slots connected by a trace.
        args.extend([moment(labels[l],k,q),[2*l,2*l+1,offset+a,offset+b,offset+c,offset+d]])
    return sqrt(prod(n+1 for n in labels))*np.einsum(*args,[],optimize=("greedy",2_000_000))


def cases(g, cap, pool, allowed):
    rng = Random(8801+g.size+cap)
    # Include the parity boundary of each face assignment, then insert even increments
    # to probe other admissible intertwiner channels and parity failures.
    tests = set()
    for ks in pool:
        incidents = g.incidents(ks)
        parity = tuple(sum(t[0] for t in terms)%2 for terms in incidents)
        candidates = [parity, (0,)*len(g.edges)]
        for _ in range(25):
            candidates.append(tuple(rng.choice((p,min(p+2,cap),rng.randrange(cap+1)))
                                    for p in parity))
        for labels in candidates:
            if all(n+sum(t[0] for t in terms) <= allowed
                   for n,terms in zip(labels,incidents)):
                channels = list(product(*g.channels(labels)))
                for xs in rng.sample(channels,min(4,len(channels))):
                    tests.add((labels,xs,ks))
    return sorted(tests)


def main():
    for dims in ((1,1),(2,1),(2,2)):
        g = Geometry(*dims)
        config = q8_points(g)
        fundamental = list(product(range(2),repeat=g.size))
        qcases = cases(g,2,fundamental,3)
        rng = Random(137)
        if g.size == 4:
            higher = []
            # Sparse plaquette insertions exercise degrees above the Q8 design.
            for f in range(g.size):
                for k in (2,4):
                    ks = tuple(k if i == f else 0 for i in range(g.size))
                    labels = tuple(abs(terms[0][0]-terms[1][0]) for terms in g.incidents(ks))
                    higher.extend((labels,xs,ks) for xs in product(*g.channels(labels)))
                    higher.append(((0,)*len(g.edges),(0,)*g.size,ks))
        else:
            higher = cases(g,4,[tuple(rng.randrange(1,5) for _ in range(g.size))
                                for _ in range(14)],12)
        for method,samples in (("Q8",qcases),("Hopf",higher)):
            errors, nonzero, odd, mixed = [], 0, 0, 0
            for labels,xs,ks in samples:
                result = (q8_integral(g,labels,xs,ks,config) if method == "Q8"
                          else cubature(g,labels,xs,ks))
                expected = value(formula(g,labels,xs,ks))
                errors.append(abs(result-expected))
                nonzero += expected != 0
                odd += sum(labels)%2
                mixed += bool(expected and any(xs))
            maximum = max(errors)
            assert maximum < 2e-12
            print(f"{dims}: {method:4} cases={len(samples):3} nonzero={nonzero:3} "
                  f"odd_total={odd:3} nonzero_with_x>0={mixed:3} "
                  f"max_abs_error={maximum:.6e}", flush=True)


if __name__ == "__main__":
    main()
