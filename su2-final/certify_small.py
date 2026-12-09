"""Outward-rounded Wilson trace bound on the 4x4 slice."""
from fractions import Fraction
from functools import cache
import json
import math
import multiprocessing as mp
import types

import numpy as np
import budget as control

ROOT, HERE = control.ROOT, control.HERE
X, R = control.X, control.R
X.Spatial.__init__ = R.init  # use the original interval-capable initializer
from certify import I, S, Interval, geometric

BETA = Fraction(3, 2)
AR = X.Arithmetic(True)
ETA = AR.eta(BETA)
RATIO = AR.r(1, BETA)
WORKERS = 5
strand_file = ROOT / "su2-tail/rigorous/strands.py"
source = strand_file.read_text()
assert source.count("SIDE = 3\n") == 1
strand = types.ModuleType("strand4_interval")
exec(compile(source.replace("SIDE = 3\n", "SIDE = 4\n"), str(strand_file), "exec"),
     strand.__dict__)


def hi(x):
    """Convert the upper endpoint to binary64 outwards."""
    return max(0., np.nextafter(float(Fraction(x.hi, S)), np.inf))


def high(x):
    """Positive floating-point arithmetic with at most 10^5 roundings per term."""
    assert np.all(np.isfinite(x)) and np.all(np.asarray(x) >= 0)
    return np.nextafter(x * (1 + 2e-11) + 1e-285, np.inf)


def enclosure(x):
    return I(Fraction(float(x)))


def make_engine(beta):
    ratios = [AR.r(n, beta) for n in range(AR.N+1)]
    return strand.Engine([float(Fraction(a.lo, S)) for a in ratios], (I, ratios))


ENGINE = make_engine(BETA)


def work(key):
    return key, ENGINE.evaluate(tuple((n, strand.cycle_from_mask(m)) for n, m in key))


@cache
def canonical_key(items):
    return strand.canonical(items)


def loops(state, lat):
    return tuple(R.state_loops(lat, state))


def pair(spatial, a, b, engine=ENGINE):
    if a.abstract or b.abstract:
        return spatial.unknown_bound(a, b)
    items = tuple(sorted(loops(a, spatial.lat)+loops(b, spatial.lat)))
    key = canonical_key(items)
    if key not in engine.memo:
        engine.memo[key] = engine.evaluate(tuple((n, strand.cycle_from_mask(m)) for n, m in key))
    return engine.memo[key]


def prefill(lat, blocks):
    keys = set()
    for states in blocks:
        explicit = [s for s in states if not s.abstract]
        for i, a in enumerate(explicit):
            for b in explicit[:i+1]:
                items = tuple(sorted(loops(a, lat)+loops(b, lat)))
                keys.add(canonical_key(items))
    print("strand keys", len(keys), flush=True)
    with mp.get_context("fork").Pool(WORKERS) as pool:
        for k, (key, value) in enumerate(pool.imap_unordered(work, keys, chunksize=2), 1):
            ENGINE.memo[key] = value
            if k % 200 == 0:
                print("strand progress", k, flush=True)


def abs_lower(a):
    return max(I(0).lo, a.lo, -a.hi)


def norm_square(spatial, source, target):
    norm2 = 1
    for spin, links in control.loops_for(spatial.lat, source):
        norm2 *= 1 + min(spin, min(target.labels[i] for i in links))
    return I(norm2).sqrt()


def amplitude(spatial, a, b):
    return spatial.allowed_marginal(a.labels, b.labels, norm_square(spatial, a, b),
                                    omit_constant=True).upper()


def crossing_cycle(a, b):
    first, second = map(strand.cycle_from_mask, (a, b))
    def starts(cycle):
        return [strand.link_ends(e)[s == -1] for e, s in cycle]
    f, s = starts(first), starts(second)
    joint, = set(f) & set(s)
    i, j = f.index(joint), s.index(joint)
    return first[i:]+first[:i]+second[j:]+second[:j]


@cache
def recoupled(key):
    source = tuple((n, m) for n, m in key if n != 99)
    a, b = (m for n, m in key if n == 99)
    prod = ENGINE.loops(source+((1, a), (1, b)))
    if a & b:
        return 2*prod-ENGINE.loops(source+((1, a ^ b),))
    strands = tuple((n, strand.cycle_from_mask(m)) for n, m in source)
    return 2*ENGINE.evaluate(strands+((1, crossing_cycle(a, b)),))-prod


def recoupling(spatial, source, target):
    lat = spatial.lat
    a, b = (lat.boundaries[m.bit_length()-1] for m in lat.regions(X.support(target.labels))
            if m.bit_count() == 1)
    key = canonical_key(tuple(sorted(loops(source, lat)+((99, a), (99, b)))))
    return recoupled(key)/I(3).sqrt()


def square_matrix(spatial, states, roots):
    n = len(states)
    bounds = np.empty((n, n))
    lower2 = [I(0) for _ in states]
    for i, a in enumerate(states):
        for j, b in enumerate(states[:i+1]):
            v = pair(spatial, a, b)
            bounds[i, j] = bounds[j, i] = hi(v.abs_upper()*roots[i]*roots[j])
            vl = Interval(abs_lower(v), abs_lower(v))**2
            lower2[i] += vl
            if i != j:
                lower2[j] += vl
    return bounds, lower2


def state_moment(lat, state):
    """MB at 2 beta, converted to the squared finite multiplier."""
    regions = sorted(lat.regions(X.support(state.labels)), key=int.bit_count, reverse=True)
    m = regions[0].bit_count()
    power = 0 if not any(state.labels) else 2
    rho = [AR.r(j, 2*BETA) for j in range(21)]
    bounds = (sum((j+1)**power*r**m for j, r in enumerate(rho))
              + geometric(2*BETA, 21, power, m))
    owner = {p: i for i, region in enumerate(regions) for p in range(16) if region >> p & 1}
    reached = {0}
    while len(reached) < len(regions):
        n, child = min((state.labels[e], v if u in reached else u)
                       for e, (p, q) in enumerate(lat.dual)
                       for u, v in [(owner[p], owner[q])]
                       if (u in reached) != (v in reached))
        reached.add(child)
        size = regions[child].bit_count()
        bounds *= sum((j+1)*rho[j]**size for j in range(0, 2*n+1, 2))
    return bounds*(AR.c0(2*BETA)/AR.c0(BETA)**2*(1+ETA)**2)**16


def dominant(state):
    return sum(state.labels) in (0, 4) and (not any(state.labels) or len(state.faces) == 1)


def eighth_columns(spatial, p, q, rp, rq, center):
    x = np.zeros((len(p), len(q)))
    known2 = [I(0) for _ in p]
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            if center == 0 and dominant(a):
                v = recoupling(spatial, a, b)
            else:
                v = pair(spatial, a, b)
            upper = v.abs_upper()
            if b.abstract:
                upper = min(upper, amplitude(spatial, a, b), key=lambda x: x.hi)
            x[i, j] = hi(rp[i]*rq[j]*upper)
            known2[i] += Interval(abs_lower(v), abs_lower(v))**2
    return x, known2


@cache
def weight(spins):
    return math.prod(AR.r(n, BETA) for n in spins)


def vacuum_amplitude(spatial, target, vac):
    loops = control.ys.disjoint_loops(spatial.lat, target.labels)
    if loops is not None:
        return ENGINE.loops(loops).abs_upper()
    return spatial.allowed_marginal(vac.labels, target.labels, I(1)).upper()


def shell_bounds(spatial, lat, p, rp, cap, center):
    by_energy = {e: [] for e in (10, 12, 14)}
    for c, e, labels, _, mult in lat.shell_data(14):
        if c == center and e in by_energy:
            by_energy[e].append((labels, weight(tuple(sorted(n for n in labels if n))), mult))
    shell = {}
    for e, events in by_energy.items():
        ceiling = [RATIO**e * x for x in cap]
        arr = [I(0) if e == 10 or center == 0 and dominant(a) else b
               for a, b in zip(p, ceiling)]
        for labels, d, mult in events:
            target = X.State(labels, center=center, abstract=1)
            for i, source in enumerate(p):
                if arr[i].hi >= ceiling[i].hi:
                    continue
                amp = (vacuum_amplitude(spatial, target, source) if not any(source.labels)
                       else amplitude(spatial, source, target))
                arr[i] += mult*d*(amp*rp[i])**2
        shell[e] = np.array([min(hi(a), hi(b)) for a, b in zip(arr, ceiling)])
        print("shell", center, e, shell[e][0], max(shell[e]), flush=True)
    return shell


def sqrt_outer(a, b):
    return np.outer(np.sqrt(a), np.sqrt(b))


def y_bound(x, cap, shell):
    y8 = high(x @ x.T)
    cap_num = np.array([hi(v) for v in cap])
    tail = high(hi(RATIO**16) * cap_num)
    diag = np.diag(y8) + tail
    part = sqrt_outer(tail, tail)
    weighted = hi(RATIO**16)*tail
    for e, b in shell.items():
        diag += hi(1-RATIO**(16-e))*b
        part += sqrt_outer(b, b)
        weighted += hi(RATIO**e)*b
    diag12 = np.diag(y8) + hi(RATIO**12)*cap_num + hi(1-RATIO**2)*shell[10]
    diag = np.minimum(high(diag), high(diag12))
    part = np.minimum(high(part), high(sqrt_outer(high(weighted), cap_num)))
    part = np.minimum(part, part.T)
    return np.minimum(high(y8+part), high(sqrt_outer(diag, diag)))


def c_bounds(spatial, q, rq, p3):
    h, _ = square_matrix(spatial, q, rq)
    second = X.Spatial(spatial.lat, 2*BETA, AR)
    engine = make_engine(2*BETA)
    scale = (AR.c0(2*BETA)/AR.c0(BETA)**2*(1+ETA)**2/(1-AR.eta(2*BETA)))**16
    squares = []
    for a, r in zip(q, rq):
        bound = state_moment(spatial.lat, a)
        if not a.abstract:
            bound = min(bound, pair(second, a, a, engine)*scale, key=lambda x: x.hi)
        squares.append(hi(RATIO**10*r**2*bound))
    rt = high(np.sqrt(squares))
    # Rational root via an upward-rounded binary64 starting guess, then exact check.
    leverage = np.nextafter(hi(p3)**(1/3), np.inf)
    while Fraction(float(leverage))**3 < Fraction(p3.hi, S):
        leverage = np.nextafter(leverage, np.inf)
    h2 = high(h @ h)
    hs = high(np.sum(h2*h2))
    t = high(np.sum(rt*rt))
    hr = high(rt @ h @ rt)
    h2r = high(rt @ h2 @ rt)
    c4 = high(hs+4*h2r+2*t*t+4*leverage*hr+4*leverage**2*t+leverage*hi(p3))
    rho = np.nextafter(c4**.25, np.inf)
    while Fraction(float(rho))**4 < Fraction(float(c4)):
        rho = np.nextafter(rho, np.inf)
    return rho, c4


def main():
    X.check_ratio_powers(BETA, AR)
    lat, chosen, _ = R.geometry(14)
    spatial = X.Spatial(lat, BETA, AR)
    p = [[s for s in chosen if s.center == c] for c in range(4)]
    q = [X.complement_shell(lat, tuple(chosen), c, 8) for c in range(4)]
    prefill(lat, p+q)
    mb = json.loads((ROOT / "su2-magnetic/interval.log").read_text())["P3"]
    total = I(0)
    for c in range(4):
        rp, rq = X.roots(p[c], BETA, AR), X.roots(q[c], BETA, AR)
        p3 = I(Fraction(mb[c][1]))*(1+ETA)**48
        rho, c4 = c_bounds(spatial, q[c], rq, p3)
        if not p[c]:
            total += enclosure(c4)
            print("sector", c, [c4], flush=True)
            continue
        h, known2 = square_matrix(spatial, p[c], rp)
        x, extra2 = eighth_columns(spatial, p[c], q[c], rp, rq, c)
        cap = [(root**2*(state_moment(lat, a)-k-l)).upper()
               for a, root, k, l in zip(p[c], rp, known2, extra2)]
        assert all(t.hi >= 0 for t in cap)
        print("caps", c, hi(cap[0]), flush=True)
        shell = shell_bounds(spatial, lat, p[c], rp, cap, c)
        y = y_bound(x, cap, shell)
        h2 = high(h @ h)
        finite = high(np.sum(h2*h2))
        h2y = high(np.sum(h2*y))
        y2 = high(np.sum(y*y))
        hy = high(np.sum(h*y))
        t = high(np.trace(y))
        xc2 = min(high(rho*rho*t), high(math.sqrt(c4)*math.sqrt(y2)))
        hxc = min(high(rho*hy), high(math.sqrt(h2y)*math.sqrt(xc2)))
        pieces = [finite, 4*h2y, 2*y2, 4*hxc, 4*xc2, c4]
        total += sum(enclosure(z) for z in pieces)
        print("sector", c, pieces, flush=True)
    log_z0 = (total/(1-ETA)**64).log()
    print(json.dumps({"trace_upper": total.fmt(18), "log_Z0_upper": log_z0.fmt(18)}), flush=True)


if __name__ == "__main__":
    main()
