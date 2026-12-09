"""Larger Rayleigh test space for the doubled slice 8x8 (lower bound on Z_6).

Blocks (translation/rotation orbits lumped, one coefficient per block):
  vac; products of k edge-disjoint fundamental plaquettes (k <= K);
  one spin-1 plaquette; a spin-1 plaquette with a fundamental one;
  fundamental boundary loops of disks with 2, 3 (L and I) and 4 (2x2) faces.
Products of edge-disjoint plaquette characters and disk loops are spin
networks with distinct link labels, hence orthonormal. Entries with a
disk use the disk/punctured-torus formula; the disk-disk block is dropped,
which lowers the quotient because B restricted to it is positive.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import time

import numpy as np

import extended as X
from shells import Lattice

SIDE = 8
AREA = SIDE*SIDE
DISK_FACES = ["d2", "dI", "dL", "dO"]
SPIN1_SHARED = True


def face(x, y):
    return (y % SIDE)*SIDE + (x % SIDE)


def translate(mask, dx, dy):
    out = 0
    for p in range(AREA):
        if mask >> p & 1:
            out |= 1 << face(p % SIDE + dx, p//SIDE + dy)
    return out


def disks():
    shapes = {
        "d2": [[(0, 0), (1, 0)], [(0, 0), (0, 1)]],
        "dI": [[(0, 0), (1, 0), (2, 0)], [(0, 0), (0, 1), (0, 2)]],
        "dL": [[(0, 0), (1, 0), (0, 1)], [(0, 0), (1, 0), (1, 1)],
               [(1, 0), (0, 1), (1, 1)], [(0, 0), (0, 1), (1, 1)]],
        "dO": [[(0, 0), (1, 0), (0, 1), (1, 1)]],
    }
    out = {}
    for name, cells in shapes.items():
        masks = set()
        for shape in cells:
            for x in range(SIDE):
                for y in range(SIDE):
                    masks.add(sum(1 << face(x+a, y+b) for a, b in shape))
        out[name] = sorted(masks)
    return out


def geometry(K):
    lat = Lattice(SIDE)
    bnd = lat.boundaries
    blocks = {"vac": [(0, 0)]}
    blocks["f1"] = [(1 << p, 0) for p in range(AREA)]
    blocks["f2"] = [(0, 1 << p) for p in range(AREA)]
    disjoint = [[q for q in range(AREA) if not bnd[p] & bnd[q]] for p in range(AREA)]
    current = [(p,) for p in range(AREA)]
    for k in range(2, K+1):
        nxt = []
        for c in current:
            for q in disjoint[c[-1]]:
                if q > c[-1] and all(not bnd[q] & bnd[p] for p in c):
                    nxt.append(c+(q,))
        current = nxt
        blocks[f"f{k}x1"] = [(sum(1 << p for p in c), 0) for c in current]
    blocks["f12"] = [(1 << p, 1 << q) for p in range(AREA) for q in disjoint[p]]
    dsk = disks()
    for name, masks in dsk.items():
        blocks[name] = [("disk", m, 0, 0) for m in masks]
    for name in DISK_FACES:
        out = []
        for m in dsk[name]:
            edges = 0
            for p in range(AREA):
                if m >> p & 1:
                    edges ^= bnd[p]
            for q in range(AREA):
                if not m >> q & 1 and not bnd[q] & edges:
                    out.append(("disk", m, 1 << q, 0))
        blocks[name+"+f1"] = out
    if SPIN1_SHARED:
        # Adjacent fundamental pair with spin 1 on the shared link:
        # s = (2 chi_p chi_q - rho)/sqrt(3), rho the rectangle loop.
        blocks["s"] = [("s", m, 0, 0) for m in dsk["d2"]]
    # Link labels must be distinct (orthonormality).
    seen = set()
    for name, states in blocks.items():
        for s in states:
            seen_key = labels_of(lat, s)
            assert seen_key not in seen, name
            seen.add(seen_key)
    return lat, blocks


def labels_of(lat, s):
    if s[0] == "s":
        p, q = [f for f in range(AREA) if s[1] >> f & 1]
        b = lat.boundaries
        return ("S", b[p] ^ b[q], b[p] & b[q])
    if s[0] == "disk":
        m = s[1]
        edges = 0
        for p in range(AREA):
            if m >> p & 1:
                edges ^= lat.boundaries[p]
        for p in range(AREA):
            if s[2] >> p & 1:
                edges |= lat.boundaries[p]
        return ("L", edges, 0)
    a1, a2 = s
    e1 = e2 = 0
    for p in range(AREA):
        if a1 >> p & 1:
            e1 |= lat.boundaries[p]
        if a2 >> p & 1:
            e2 |= lat.boundaries[p]
    return ("L", e1, e2)


def perimeter(lat, s):
    if s[0] == "s":
        return 6, 1
    if s[0] == "disk":
        return labels_of(lat, s)[1].bit_count(), 0  # spin-1/2 only
    return 4*s[0].bit_count(), 4*s[1].bit_count()


def orbit_reps(states, is_disk):
    """Translation orbit representatives with orbit sizes."""
    index = {s: i for i, s in enumerate(states)}
    done = np.zeros(len(states), bool)
    reps = []
    for i, s in enumerate(states):
        if done[i]:
            continue
        orbit = set()
        for dx in range(SIDE):
            for dy in range(SIDE):
                if is_disk:
                    t = (s[0], translate(s[1], dx, dy), translate(s[2], dx, dy), 0)
                else:
                    t = (translate(s[0], dx, dy), translate(s[1], dx, dy))
                orbit.add(index[t])
        for j in orbit:
            done[j] = True
        reps.append((s, len(orbit)))
    return reps


def pc(x):
    return np.bitwise_count(x).astype(np.int64)


def counts_faces(reps, cols):
    """Counter over (c1, c11, c2, c12, c22) for faces x faces."""
    B1 = np.array([c[0] for c in cols], dtype=np.uint64)
    B2 = np.array([c[1] for c in cols], dtype=np.uint64)
    total = Counter()
    for (a1, a2), w in reps:
        A1, A2 = np.uint64(a1), np.uint64(a2)
        c1 = pc(A1 & ~B1 & ~B2) + pc(B1 & ~A1 & ~A2)
        c11 = pc(A1 & B1)
        c2 = pc(A2 & ~B1 & ~B2) + pc(B2 & ~A1 & ~A2)
        c12 = pc(A1 & B2) + pc(A2 & B1)
        c22 = pc(A2 & B2)
        code = (((c1*64 + c11)*64 + c2)*64 + c12)*64 + c22
        u, n = np.unique(code, return_counts=True)
        for key, m in zip(u.tolist(), n.tolist()):
            total[key] += w*m
    out = Counter()
    for key, m in total.items():
        c22 = key % 64; key //= 64
        c12 = key % 64; key //= 64
        c2 = key % 64; key //= 64
        c11 = key % 64; key //= 64
        c1 = key
        out[(c1, c11, c2, c12, c22)] += m
    return out


def five(A1, A2, B1, B2, M):
    c1 = pc(A1 & ~B1 & ~B2 & M) + pc(B1 & ~A1 & ~A2 & M)
    c11 = pc(A1 & B1 & M)
    c2 = pc(A2 & ~B1 & ~B2 & M) + pc(B2 & ~A1 & ~A2 & M)
    c12 = pc(A1 & B2 & M) + pc(A2 & B1 & M)
    c22 = pc(A2 & B2 & M)
    return (((c1*64 + c11)*64 + c2)*64 + c12)*64 + c22


def unfive(key):
    out = []
    for _ in range(5):
        out.append(key % 64); key //= 64
    return tuple(reversed(out))


def counts_disk(disk_reps, cols):
    """Counter over (k, inner five, outer five) for disk(+faces) x faces."""
    B1 = np.array([c[0] for c in cols], dtype=np.uint64)
    B2 = np.array([c[1] for c in cols], dtype=np.uint64)
    total = Counter()
    for (_, R, a1, a2), w in disk_reps:
        Rm, A1, A2 = np.uint64(R), np.uint64(a1), np.uint64(a2)
        code = five(A1, A2, B1, B2, Rm)*(1 << 30) + five(A1, A2, B1, B2, ~Rm)
        u, n = np.unique(code, return_counts=True)
        for key, m in zip(u.tolist(), n.tolist()):
            total[(R.bit_count(), key)] += w*m
    out = Counter()
    for (k, key), m in total.items():
        out[(k, unfive(key >> 30), unfive(key & ((1 << 30)-1)))] += m
    return out


def marks(c1=0, c11=0, c2=0, c12=0, c22=0):
    return tuple(sorted([(1,)]*c1 + [(1, 1)]*c11 + [(2,)]*c2 + [(1, 2)]*c12 + [(2, 2)]*c22))


def doubled_lower(beta, ar, K=3, drop=(), verbose=False):
    lat, blocks = geometry(K)
    blocks = {k: v for k, v in blocks.items() if k not in drop}
    names = list(blocks)
    disk = {n: blocks[n][0][0] in ("disk", "s") for n in names}
    spatial = X.Spatial(lat, beta, ar)
    r1, r2 = ar.r(1, beta), ar.r(2, beta)
    roots = []
    for n in names:
        e1, e2 = perimeter(lat, blocks[n][0])
        roots.append(X.sqrt(r1**e1 * r2**e2))
    dim = len(names)
    dtype = object if ar.rigorous else float
    mat = np.full((dim, dim), ar.I(0), dtype=dtype)
    reps = {n: orbit_reps(blocks[n], disk[n]) for n in names}
    t0 = time.time()
    for i, a in enumerate(names):
        for j, b in enumerate(names[:i+1]):
            if disk[a] and disk[b]:
                continue
            moment = ar.I(0)
            if not disk[a] and not disk[b]:
                cnt = counts_faces(reps[a], blocks[b])
                for key, m in cnt.items():
                    moment += m*sum(spatial.region(AREA, marks(*key)))
            else:
                dname, fname = (a, b) if disk[a] else (b, a)
                cnt = counts_disk(reps[dname], blocks[fname])
                for (k, inner, outer), m in cnt.items():
                    moment += m*spatial.disk_entry((k, marks(*inner)),
                                                   (AREA-k, marks(*outer)), 1)
                if dname == "s":
                    prods = [((R, 0), w) for (_, R, _, _), w in reps[dname]]
                    twice = ar.I(0)
                    for key, m in counts_faces(prods, blocks[fname]).items():
                        twice += m*sum(spatial.region(AREA, marks(*key)))
                    moment = (2*twice - moment)/X.sqrt(ar.I(3))
            mat[i, j] = mat[j, i] = roots[i]*moment*roots[j]
    norms = np.array([len(blocks[n]) for n in names])
    numeric = np.array([[float(X.endpoint(v, "lo")) for v in line] for line in mat])
    rootnorm = np.sqrt(norms)
    vector = np.linalg.eigh(numeric/rootnorm[:, None]/rootnorm)[1][:, -1]/rootnorm
    scale = 10**12
    q = [Fraction(round(float(x/vector[0])*scale), scale) for x in vector]
    v = np.array([ar.I(x) for x in q], dtype=dtype)
    denom = sum(int(n)*x*x for n, x in zip(norms, v))
    ray = (v @ mat @ v)/denom
    if verbose:
        print("blocks", {n: len(blocks[n]) for n in names}, "time %.1f" % (time.time()-t0))
        print("coeffs", {n: float(x) for n, x in zip(names, q)})
    return 8*X.logs(ray/(1+ar.eta(beta))**AREA)


def main():
    p = ArgumentParser()
    p.add_argument("--beta", nargs="+", default=["1.25", "1.5"])
    p.add_argument("--K", type=int, default=3)
    p.add_argument("--interval", action="store_true")
    p.add_argument("--drop", nargs="*", default=[])
    p.add_argument("--old", action="store_true")
    p.add_argument("--no-s", action="store_true")
    a = p.parse_args()
    global SPIN1_SHARED
    SPIN1_SHARED = not a.no_s
    for value in a.beta:
        ar = X.Arithmetic(a.interval)
        beta = Fraction(value) if a.interval else float(value)
        res = doubled_lower(beta, ar, a.K, tuple(a.drop), verbose=True)
        out = " ".join(res.fmt()) if a.interval else f"{res:.13g}"
        line = f"beta={value} K={a.K} drop={a.drop} large_lo {out}"
        if a.old:
            old = X.doubled_lower(beta, ar)
            line += " old " + (" ".join(old.fmt()) if a.interval else f"{old:.13g}")
        print(line, flush=True)


if __name__ == "__main__":
    main()
