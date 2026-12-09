"""Independent exact Wigner, vertex, and formula checks, in doubled labels."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial as fac, isqrt, prod, sqrt
from random import Random


def sign(n):
    return 1 if n % 2 == 0 else -1


def mags(n):
    return range(-n, n + 1, 2)


def adm(a, b, c):
    return abs(a - b) <= c <= a + b and (a + b + c) % 2 == 0


def tri(a, b, c):
    s = (a + b + c) // 2
    return Q(fac(s-a)*fac(s-b)*fac(s-c), fac(s+1))


ZERO = (Q(0), Q(1))


def mul(*pairs):
    return prod(p[0] for p in pairs), prod(p[1] for p in pairs)


def value(pair):
    return float(pair[0]) * sqrt(float(pair[1]))


def rational_sqrt(q):
    a, b = isqrt(q.numerator), isqrt(q.denominator)
    if a*a == q.numerator and b*b == q.denominator:
        return Q(a, b)
    return None


class Radicals:
    """Q-linear combination of distinct square classes, stored without factoring."""
    def __init__(self):
        self.terms = {}

    def add(self, coefficient, radicand):
        if not coefficient or not radicand:
            return
        for base in self.terms:
            scale = rational_sqrt(Q(radicand, base))
            if scale is not None:
                self.terms[base] += coefficient * scale
                return
        self.terms[radicand] = coefficient

    def zero(self):
        return not any(self.terms.values())

    def bounds(self):
        lo = hi = Q(0)
        scale = 1 << 200
        for rad, coefficient in self.terms.items():
            root = rational_sqrt(Q(rad))
            if root is not None:
                lo += coefficient*root
                hi += coefficient*root
                continue
            root_floor = isqrt((rad.numerator << 400) // rad.denominator)
            a, b = coefficient*Q(root_floor, scale), coefficient*Q(root_floor+1, scale)
            lo += min(a, b)
            hi += max(a, b)
        return lo, hi


@lru_cache(maxsize=40000)
def three(a, b, c, u, v, w):
    if (u+v+w or not adm(a,b,c) or u not in mags(a) or
            v not in mags(b) or w not in mags(c)):
        return ZERO
    A, B, C = (a+b-c)//2, (a-u)//2, (b+v)//2
    D, E = (c-b+u)//2, (c-a-v)//2
    total = sum((Q(sign(z), prod(map(fac, (z,A-z,B-z,C-z,D+z,E+z))))
                 for z in range(max(0,-D,-E), min(A,B,C)+1)), Q(0))
    rad = tri(a,b,c) * prod(fac((j+m)//2)*fac((j-m)//2)
                             for j,m in ((a,u),(b,v),(c,w)))
    return sign((a-b-w)//2)*total, rad


def cg(a, b, c, u, v):
    m = u+v
    return mul((sign((a-b+m)//2), c+1), three(a,b,c,u,v,-m))


@lru_cache(maxsize=30000)
def six(a, b, c, d, e, f):
    triangles = ((a,b,c), (a,e,f), (d,b,f), (d,e,c))
    if not all(adm(*t) for t in triangles):
        return ZERO
    lower = [sum(t)//2 for t in triangles]
    upper = [(a+b+d+e)//2, (a+c+d+f)//2, (b+c+e+f)//2]
    total = sum((Q(sign(z)*fac(z+1), prod(fac(z-t) for t in lower) *
                   prod(fac(t-z) for t in upper))
                 for z in range(max(lower), min(upper)+1)), Q(0))
    return total, prod(tri(*t) for t in triangles)


def y(n, k, q, i, j, m):
    return mul((sign((q-m)//2), 1), three(n,k,q,i,j,-m))


def vertex(e, n, w, s, x, a, b, c, d):
    result = Radicals()
    for beta, delta in product(mags(b), mags(d)):
        mu = beta-delta
        if mu not in mags(x):
            continue
        left, right = Radicals(), Radicals()
        for alpha in mags(a):
            p, q = delta-alpha, alpha-beta
            left.add(*mul((sign((e-p+n-q)//2), 1), cg(e,n,x,-p,-q),
                          y(e,a,d,p,alpha,delta), y(n,b,a,q,beta,alpha)))
        for gamma in mags(c):
            p, q = gamma-beta, delta-gamma
            right.add(*mul(cg(w,s,x,p,q), y(w,b,c,p,beta,gamma),
                           y(s,c,d,q,gamma,delta)))
        for (u,l), (v,r) in product(left.terms.items(), right.terms.items()):
            result.add(l*r*sign((x-mu)//2), Q(u*v, x+1))
    return result


def vertex_formula(e, n, w, s, x, a, b, c, d):
    return mul((sign((w+s+x)//2), x+1), six(e,n,x,b,d,a), six(w,s,x,d,b,c))


def random_vertex(rng, maximum):
    while True:
        a,b,c,d = [rng.randrange(maximum+1) for _ in range(4)]
        e,n,w,s = [rng.choice(range(abs(i-j), min(i+j,maximum)+1, 2))
                   for i,j in ((a,d),(a,b),(b,c),(c,d))]
        channels = [x for x in range(maximum+1) if adm(e,n,x) and adm(w,s,x)]
        if channels:
            return e,n,w,s,rng.choice(channels),a,b,c,d


def main():
    rng = Random(39571)
    cases = []
    for _ in range(240):
        while True:
            sample = random_vertex(rng, 24)
            if max(sample) >= 20:
                break
        cases.append(sample)
    cases += [(1,1,1,3,2,2,1,2,1), (0,0,0,0,0,24,24,24,24)]
    nonzero = opposite = external_invalid = 0
    maxima = tuple(map(max, zip(*cases)))
    for sample in cases:
        exact = vertex(*sample)
        formula = vertex_formula(*sample)
        exact.add(-formula[0], formula[1])
        assert exact.zero(), (sample, exact.terms)
        nonzero += bool(formula[0])
        opposite += bool(formula[0]) and sum(sample[:4]) % 4 == 2
        external_invalid += not adm(sample[4], sample[6], sample[8])
    print(f"seed=39571; {len(cases)} exact vertices; discrepancies=0; "
          f"nonzero={nonzero}; opposite local code phase={opposite}; "
          f"inadmissible external triangle={external_invalid}")
    print(f"coordinate maxima (E,N,W,S,x,NE,NW,SW,SE)={maxima}")


if __name__ == "__main__":
    main()
