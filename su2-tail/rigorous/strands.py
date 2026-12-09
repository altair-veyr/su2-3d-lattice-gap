"""Exact magnetic entries for products of lattice loops on the 3x3 torus.

A *strand* is a closed lattice loop (cyclic list of directed links) with a
doubled spin n.  For a multiset S of strands the 2D integral

    E(S) = int prod_s chi_{n_s}(hol_s) * W_sp dU,   W_sp = prod_p sum_{n<=N} d_n r_n chi_n(U_p)

is computed exactly: faces off the union graph G are merged into regions R
(spin n_R), each contributing d_n^{chi(R)} r_n^{|R|} prod_c chi_n(boundary c)
(lattice 2D gluing), and the remaining integral over the links of G is a
closed tensor network of Haar projectors.  Every state of P in su2-beta
(vacuum, plaquettes, plaquette products, disk boundaries, windings, simple
loops) is a product of strands, so <a|W|b> = E(S_a + S_b).

Floating point (RIGOROUS VERSION): Clebsch-Gordan coefficients are sqrt of exact
rationals, rounded once to binary64.  Every tensor is carried as a pair
(mid, rad) with |exact - mid| <= rad entrywise; every tensordot/trace/outer
product propagates rad by the a-priori bound of the README (Higham gamma_n for
the contraction, first-order-free propagation of the input radii) and inflates
the computed radius by a factor covering its own roundings.  There is no fixed
GAMMA.  The omitted-spin tail is evaluated in exact Fractions.
"""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import factorial, isqrt, prod, sqrt

import numpy as np

S_SCALE = 10**48   # scale of su2-traces/certify.py intervals

SIDE = 3
AREA = SIDE*SIDE
LINKS = 2*AREA
# Directions at a vertex, counter-clockwise: E, N, W, S.
TINY = 1e-22   # heuristic cutoff only; the omitted tail is bounded exactly below
U = 2.0**-53   # unit roundoff of binary64, round to nearest
FLOOR = 1e-300  # covers underflow of each product/sum (|err| <= 2^-1075 each)


def xy(v):
    return v % SIDE, v // SIDE


def vid(x, y):
    return (y % SIDE)*SIDE + x % SIDE


def step(v, d):
    """Directed edge leaving vertex v in direction d: (link, sign, end vertex)."""
    x, y = xy(v)
    if d == 0:
        return 2*v, +1, vid(x+1, y)
    if d == 1:
        return 2*v+1, +1, vid(x, y+1)
    if d == 2:
        w = vid(x-1, y)
        return 2*w, -1, w
    w = vid(x, y-1)
    return 2*w+1, -1, w


def link_ends(e):
    v = e // 2
    x, y = xy(v)
    return (v, vid(x+1, y)) if e % 2 == 0 else (v, vid(x, y+1))


def link_dir(e, sign):
    """Direction index of directed link at its start vertex."""
    return (0 if e % 2 == 0 else 1) if sign > 0 else (2 if e % 2 == 0 else 3)


def left_face(e, sign):
    v = e // 2
    x, y = xy(v)
    if e % 2 == 0:
        return v if sign > 0 else vid(x, y-1)
    return vid(x-1, y) if sign > 0 else v


def face_cycle(p):
    """Counter-clockwise boundary of face p (face on the left)."""
    x, y = xy(p)
    return ((2*p, +1), (2*vid(x+1, y)+1, +1), (2*vid(x, y+1), -1), (2*p+1, -1))


def cycle_from_mask(mask):
    """Ordered directed links of a simple closed loop given as a link mask."""
    edges = [e for e in range(LINKS) if mask >> e & 1]
    start = edges[0]
    a, b = link_ends(start)
    out = [(start, +1)]
    v, prev = b, start
    while v != a:
        nxt = [e for e in edges if e != prev and v in link_ends(e)]
        assert len(nxt) == 1, "not a simple cycle"
        e = nxt[0]
        s, t = link_ends(e)
        if s == v:
            out.append((e, +1))
            v = t
        else:
            out.append((e, -1))
            v = s
        prev = e
    assert len(out) == len(edges)
    return tuple(out)


def faces_of(mask_faces):
    return [p for p in range(AREA) if mask_faces >> p & 1]


def regions(gmask):
    roots = list(range(AREA))

    def root(a):
        while roots[a] != a:
            a = roots[a]
        return a

    for e in range(LINKS):
        if not gmask >> e & 1:
            p = left_face(e, +1)
            q = left_face(e, -1)
            roots[root(p)] = root(q)
    out = defaultdict(int)
    for p in range(AREA):
        out[root(p)] |= 1 << p
    return sorted(out.values())


def euler(region, gmask):
    faces = faces_of(region)
    inner_links = sum(1 for e in range(LINKS) if not gmask >> e & 1
                      and region >> left_face(e, +1) & 1 and region >> left_face(e, -1) & 1)
    inner_vertices = 0
    for v in range(AREA):
        touches = any(gmask >> step(v, d)[0] & 1 for d in range(4))
        x, y = xy(v)
        around = (v, vid(x-1, y), vid(x, y-1), vid(x-1, y-1))
        if not touches and all(region >> f & 1 for f in around):
            inner_vertices += 1
    return len(faces) - inner_links + inner_vertices


def boundary_cycles(gmask):
    """Cycles of directed G-links, each with its left face; region on the left."""
    directed = {(e, s) for e in range(LINKS) if gmask >> e & 1 for s in (+1, -1)}
    cycles = []
    while directed:
        first = min(directed)
        cyc = []
        cur = first
        while True:
            directed.discard(cur)
            cyc.append(cur)
            e, s = cur
            a, b = link_ends(e)
            v = b if s > 0 else a
            back = (link_dir(e, s) + 2) % 4
            for k in (1, 2, 3, 4):
                d = (back - k) % 4
                f, t, _ = step(v, d)
                if gmask >> f & 1:
                    nxt = (f, t)
                    break
            if nxt == first:
                break
            cur = nxt
        cycles.append((left_face(*first), tuple(cyc)))
    return cycles


# ---------------------------------------------------------------- SU(2) data

@cache
def cg_exact(a1, m1, a2, m2, A, M):
    """<j1 m1 j2 m2 | J M> as (sign, square) with doubled arguments."""
    if m1 + m2 != M or abs(m1) > a1 or abs(m2) > a2 or abs(M) > A:
        return 0, Fraction(0)
    if (a1 + m1) % 2 or (a2 + m2) % 2 or (A + M) % 2 or (a1 + a2 + A) % 2:
        return 0, Fraction(0)
    if A > a1 + a2 or A < abs(a1 - a2):
        return 0, Fraction(0)
    f = factorial
    h = lambda x: x // 2
    pre = Fraction((A+1)*f(h(A+a1-a2))*f(h(A-a1+a2))*f(h(a1+a2-A)), f(h(a1+a2+A)+1))
    pre *= f(h(A+M))*f(h(A-M))*f(h(a1-m1))*f(h(a1+m1))*f(h(a2-m2))*f(h(a2+m2))
    total = Fraction(0)
    for k in range(0, h(a1+a2-A)+1):
        args = (k, h(a1+a2-A)-k, h(a1-m1)-k, h(a2+m2)-k, h(A-a2+m1)+k, h(A-a1-m2)+k)
        if min(args) < 0:
            continue
        total += Fraction((-1)**k, prod(f(x) for x in args))
    if total == 0:
        return 0, Fraction(0)
    return (1 if total > 0 else -1), pre*total*total


def cg(a1, m1, a2, m2, A, M):
    s, q = cg_exact(a1, m1, a2, m2, A, M)
    return s*sqrt(q) if s else 0.0


def ms(a):
    return list(range(a, -a-1, -2))     # m = a, a-2, ..., -a  (index i <-> m)


@cache
def invariants(spins):
    """Orthonormal real basis of Inv(V_{a1} x ... x V_{ak}), shape (d1,...,dk,K)."""
    spins = tuple(spins)
    k = len(spins)
    if k == 0:
        return np.ones((1,))
    # NOTE: entry = product of (k-1) floats c = s*sqrt(float(q)); float(q) is
    # correctly rounded (rel u), sqrt adds u (+u/2 from the input), each product u:
    # relative error <= (k-1)*1.5u + (k-1)*u < 3*k*u.  See inv_rad.
    # Sequential coupling: states as dict (m-tuple) -> coefficient, per path.
    paths = [((spins[0],), {(m,): 1.0 for m in ms(spins[0])})]
    # paths: list of (intermediate spins, vector over m-tuples coupled to (J=last, M=sum))
    # Represent vector as dict keyed by (m-tuple) with total J fixed; store per M.
    current = []
    for m in ms(spins[0]):
        current.append(((spins[0],), m, {(m,): 1.0}))
    # current: list of (path, M, dict) for each basis vector |J M> of coupled space
    for a in spins[1:]:
        nxt = defaultdict(dict)
        for path, M1, vec in current:
            J1 = path[-1]
            for J in range(abs(J1-a), J1+a+1, 2):
                for m2 in ms(a):
                    M = M1 + m2
                    if abs(M) > J:
                        continue
                    c = cg(J1, M1, a, m2, J, M)
                    if c == 0:
                        continue
                    key = (path+(J,), M)
                    acc = nxt[key]
                    for mt, val in vec.items():
                        # Each entry is a single product of k-1 coefficients:
                        # no sum ever merges two terms (checked here).
                        assert mt+(m2,) not in acc
                        acc[mt+(m2,)] = c*val
        current = [(p, M, v) for (p, M), v in nxt.items()]
    basis = [v for p, M, v in current if p[-1] == 0 and M == 0]
    dims = [a+1 for a in spins]
    out = np.zeros(dims+[max(len(basis), 1)])
    if not basis:
        return out[..., :0]
    for i, vec in enumerate(basis):
        for mt, val in vec.items():
            idx = tuple((a - m)//2 for a, m in zip(spins, mt))
            out[idx+(i,)] = val
    return out


@cache
def conj_matrix(a):
    """C with conj(D(U)) = C D(U) C^-1 (doubled spin a), and C^-1."""
    d = a+1
    C = np.zeros((d, d))
    for i, m in enumerate(ms(a)):
        j = ms(a).index(-m)
        C[i, j] = (-1)**((a-m)//2)
    return C, C.T.copy()


# --------------------------------------------------------------- contraction
#
# Rigorous midpoint-radius contraction.  A tensor is (m, r, labels): the exact
# tensor T satisfies |T - m| <= r entrywise, m, r binary64 arrays, r >= 0.
#
# tensordot of (a, ra) with (b, rb) over n summed index values:
#   |fl(a.b) - A.B| <= gamma_n |a||b|  +  |a| rb  +  ra |b|  +  ra rb
#                    =  |a| (rb + g|b|) + ra (|b| + rb)          (g = gamma_n)
# (Higham 3.5: any evaluation order, with or without FMA, of a sum of n products;
# gamma_n = n u/(1 - n u) <= 1.02 n u for n u < 0.01).  The right side is computed
# in binary64 from non-negative data only (two tensordots, 2 adds, 1 mul by g),
# hence has relative error <= gamma_{n+4}; we multiply by 1 + 2(n+5)u and add
# FLOOR*(n+8) for underflow, which dominates that error.  Trace and outer product
# are handled in the same way (n = dim, resp. n = 1).

def _inflate(r, n):
    return r*(1.0 + 2.0*(n+5)*U) + FLOOR*(n+8)


def _pair_tensordot(a, ra, b, rb, ia, ib, n):
    assert n*U < 0.005
    g = 1.02*n*U
    m = np.tensordot(a, b, axes=(ia, ib))
    rbp = rb + g*np.abs(b)
    rad = np.tensordot(np.abs(a), rbp, axes=(ia, ib)) + np.tensordot(ra, np.abs(b)+rb, axes=(ia, ib))
    return m, _inflate(rad, n)


def contract(tensors):
    """Greedy pairwise contraction of a closed network.

    tensors = [(mid, rad, labels)].  Returns (float value, float radius)."""
    ts = [(np.asarray(t), np.asarray(r), list(l)) for t, r, l in tensors]

    def selftrace(t, r, l):
        while True:
            seen = {}
            pair = None
            for i, x in enumerate(l):
                if x in seen:
                    pair = (seen[x], i)
                    break
                seen[x] = i
            if pair is None:
                return t, r, l
            i, j = pair
            n = t.shape[i]
            g = 1.02*n*U
            rad = np.trace(r, axis1=i, axis2=j) + g*np.trace(np.abs(t), axis1=i, axis2=j)
            t = np.trace(t, axis1=i, axis2=j)
            r = _inflate(rad, n)
            l = [x for k, x in enumerate(l) if k not in pair]
    ts = [selftrace(*x) for x in ts]
    while len(ts) > 1:
        best = None
        for i in range(len(ts)):
            li = set(ts[i][2])
            for j in range(i+1, len(ts)):
                common = li & set(ts[j][2])
                if not common:
                    continue
                size = (ts[i][0].size*ts[j][0].size) // max(1, prod(
                    ts[i][0].shape[ts[i][2].index(c)] for c in common)**2)
                if best is None or size < best[0]:
                    best = (size, i, j, common)
        if best is None:
            # Disconnected pieces: outer product, one rounding per entry.
            (a, ra, la), (b, rb, lb) = ts[0], ts[1]
            m = np.multiply.outer(a, b)
            rad = (np.multiply.outer(np.abs(a), rb + U*np.abs(b))
                   + np.multiply.outer(ra, np.abs(b) + rb))
            ts = [(m, _inflate(rad, 1), la+lb)] + ts[2:]
            continue
        _, i, j, common = best
        (a, ra, la), (b, rb, lb) = ts[i], ts[j]
        common = list(common)
        ia = [la.index(c) for c in common]
        ib = [lb.index(c) for c in common]
        n = prod(a.shape[k] for k in ia)
        t, r = _pair_tensordot(a, ra, b, rb, ia, ib, n)
        l = [x for k, x in enumerate(la) if k not in ia] + [x for k, x in enumerate(lb) if k not in ib]
        t, r, l = selftrace(t, r, l)
        ts = [x for k, x in enumerate(ts) if k not in (i, j)] + [(t, r, l)]
    t, r, l = ts[0]
    assert not l, l
    return float(t), float(r)


def inv_rad(inv, k):
    """Radius of the float invariant tensor: relative 3 k u, we take 8 k u."""
    return np.abs(inv)*(8.0*max(k, 1)*U) + FLOOR


def network_value(passages_by_link, strands):
    """Integral over G-links of prod_s tr(prod D^{n_s}(U^{+-1})) for given strands.

    strands: list of (spin, tuple of (link, sign)). Returns (value, radius):
    |exact - value| <= radius (binary64 data, rigorous propagation above)."""
    label = [0]

    def new():
        label[0] += 1
        return label[0]

    rows, cols = {}, {}
    tensors = []
    for si, (n, cyc) in enumerate(strands):
        L = len(cyc)
        J = [new() for _ in range(L)]        # J[i] joins passage i-1 -> i
        for i, (e, s) in enumerate(cyc):
            entry, exit_ = J[i], J[(i+1) % L]
            key = (si, i)
            if s > 0:
                rows[key], cols[key] = entry, exit_
            else:
                C, Ci = conj_matrix(n)          # entries 0, +-1: exact
                r_, c_ = new(), new()
                rows[key], cols[key] = r_, c_
                tensors.append((Ci, np.zeros_like(Ci), [c_, entry]))
                tensors.append((C, np.zeros_like(C), [exit_, r_]))
    if not strands:
        return 1.0, 0.0
    for e, plist in passages_by_link.items():
        spins = tuple(strands[si][0] for si, i in plist)
        inv = invariants(spins)
        if inv.shape[-1] == 0:
            return 0.0, 0.0
        k = new()
        rl = [rows[p] for p in plist] + [k]
        cl = [cols[p] for p in plist] + [k]
        rad = inv_rad(inv, len(spins))
        tensors.append((inv, rad, rl))
        tensors.append((inv, rad, cl))
    return contract(tensors)


def symmetries():
    out = []
    for k in range(4):
        for flip in (False, True):
            for tx in range(SIDE):
                for ty in range(SIDE):
                    out.append((k, flip, tx, ty))
    return out


def map_vertex(g, v):
    k, flip, tx, ty = g
    x, y = xy(v)
    if flip:
        x = -x
    for _ in range(k):
        x, y = -y, x
    return vid(x+tx, y+ty)


def map_dir(g, d):
    k, flip, _, _ = g
    if flip:
        d = {0: 2, 2: 0, 1: 1, 3: 3}[d]
    return (d+k) % 4


@cache
def link_maps():
    maps = []
    for g in symmetries():
        perm = [0]*LINKS
        for e in range(LINKS):
            v = e // 2
            d = 0 if e % 2 == 0 else 1
            perm[e] = step(map_vertex(g, v), map_dir(g, d))[0]
        assert sorted(perm) == list(range(LINKS))
        maps.append(perm)
    return maps


def map_mask(perm, mask):
    out = 0
    while mask:
        low = mask & -mask
        out |= 1 << perm[low.bit_length()-1]
        mask ^= low
    return out


def canonical(items):
    """items: tuple of (spin, mask) for simple loops; minimum over the 72 symmetries."""
    return min(tuple(sorted((n, map_mask(perm, m)) for n, m in items)) for perm in link_maps())


class Engine:
    """E(S) for strand multisets with Bessel ratios r[n] (doubled spin n <= N).

    With `interval` = (I, r_intervals) the result is an Interval enclosure."""

    def __init__(self, r, interval=None):
        self.r = [float(x) for x in r]
        self.N = len(self.r)-1
        self.interval = interval
        self.memo = {}
        if interval is not None:
            # rational upper bounds of the Bessel-ratio intervals, grid 2^-64
            self.ru = [Fraction(-((-x.hi*2**64)//S_SCALE), 2**64) for x in interval[1]]

    @cache
    def geometry(self, gmask):
        regs = regions(gmask)
        cyc = boundary_cycles(gmask)
        reg_of_face = {p: i for i, m in enumerate(regs) for p in range(AREA) if m >> p & 1}
        rcycles = [(reg_of_face[f], c) for f, c in cyc]
        chis = [euler(m, gmask) for m in regs]
        return regs, rcycles, chis

    def loops(self, items):
        """items: iterable of (doubled spin, link mask of a simple loop)."""
        key = canonical(tuple((n, m) for n, m in items if n))
        if key not in self.memo:
            self.memo[key] = self.evaluate(tuple((n, cycle_from_mask(m)) for n, m in key))
        return self.memo[key]

    def weight(self, chis, sizes, assign):
        if self.interval is None:
            w = 1.0
            for k, n in assign.items():
                w *= (n+1)**chis[k]*self.r[n]**sizes[k]
            return w
        I, riv = self.interval
        w = I(1)
        for k, n in assign.items():
            w = w*I(Fraction(n+1)**chis[k])*riv[n]**sizes[k]
        return w

    def evaluate(self, strands):
        """strands: tuple of (doubled spin, cycle). Returns (value, error) or an Interval."""
        strands = tuple(s for s in strands if s[0] > 0)
        gmask = 0
        for n, cyc in strands:
            for e, s in cyc:
                gmask |= 1 << e
        regs, rcycles, chis = self.geometry(gmask)
        sizes = [m.bit_count() for m in regs]
        R = len(regs)
        crossing = defaultdict(list)
        for si, (n, cyc) in enumerate(strands):
            for i, (e, s) in enumerate(cyc):
                crossing[e].append(("s", si))
        for ri, (reg, cyc) in enumerate(rcycles):
            for e, s in cyc:
                crossing[e].append(("r", reg))
        # Per-region spin cutoff; omitted terms bounded with
        # |network| <= prod of dimensions of all strands and boundary cycles.
        ncyc = [sum(1 for reg, _ in rcycles if reg == k) for k in range(R)]
        sdim = prod(n+1 for n, _ in strands)
        rup = [x*(1+1e-12) for x in self.r]

        def term(k, n):          # heuristic (float): only used to choose the cutoff
            return (n+1)**(chis[k]+ncyc[k])*rup[n]**sizes[k]

        fullf = [sum(term(k, n) for n in range(self.N+1)) for k in range(R)]
        cut = []
        for k in range(R):
            m = self.N
            while m > 0 and sum(term(k, n) for n in range(m, self.N+1)) < TINY*fullf[k]:
                m -= 1
            cut.append(m)
        # Omitted tail, exact rational arithmetic with rational upper bounds ru >= r:
        #   sum over assignments with some region above its cut
        #   <= sdim * sum_k rest_k prod_{q != k} full_q.
        if self.interval is None:
            omitted = 0.0
            for k in range(R):
                rest = sum(term(k, n) for n in range(cut[k]+1, self.N+1))
                omitted += rest*prod(fullf[q] for q in range(R) if q != k)
            omitted *= sdim*(1+1e-6)
        else:
            ru = self.ru

            def termx(k, n):
                return Fraction(n+1)**(chis[k]+ncyc[k])*ru[n]**sizes[k]

            fullx = [sum(termx(k, n) for n in range(self.N+1)) for k in range(R)]
            omitted = Fraction(0)
            for k in range(R):
                rest = sum(termx(k, n) for n in range(cut[k]+1, self.N+1))
                omitted += rest*prod(fullx[q] for q in range(R) if q != k)
            omitted *= sdim

        def compatible(assign, e):
            spins = [strands[x][0] if t == "s" else assign[x] for t, x in crossing[e]]
            spins = [a for a in spins if a]
            if sum(spins) % 2:
                return False
            return 2*max(spins, default=0) <= sum(spins)

        links_by_last = defaultdict(list)
        for e, lst in crossing.items():
            regs_here = [x for t, x in lst if t == "r"]
            last = max(regs_here) if regs_here else -1
            links_by_last[last].append(e)
        zero = (0.0, 0.0) if self.interval is None else self.interval[0](0)
        if any(not compatible({}, e) for e in links_by_last[-1]):
            return zero
        acc = {"val": 0.0 if self.interval is None else self.interval[0](0),
               "err": 0.0 if self.interval is None else Fraction(0)}

        def rec(i, assign):
            if i == R:
                w = self.weight(chis, sizes, assign)
                st = list(strands) + [(assign[reg], cyc) for reg, cyc in rcycles if assign[reg]]
                passages = defaultdict(list)
                for si, (n, cyc) in enumerate(st):
                    for pos, (e, s) in enumerate(cyc):
                        passages[e].append((si, pos))
                val, rad = network_value(passages, st)
                if self.interval is None:
                    acc["val"] += w*val
                    acc["err"] += abs(w)*rad
                else:
                    I = self.interval[0]
                    acc["val"] += w*I(Fraction(val))
                    # exact rational: upper(|w|) * rad (rad is a binary64 number)
                    acc["err"] += Fraction(w.abs_upper().hi, S_SCALE)*Fraction(rad)
                return
            for n in range(cut[i]+1):
                assign[i] = n
                if all(compatible(assign, e) for e in links_by_last[i]):
                    rec(i+1, assign)
            del assign[i]

        rec(0, {})
        err = acc["err"] + omitted
        if self.interval is None:
            return acc["val"], err
        I = self.interval[0]
        e = I(Fraction(err)).upper()
        return acc["val"] + type(e)(-e.hi, e.hi)
