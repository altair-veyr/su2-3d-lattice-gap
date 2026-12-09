"""Strand form of the su2-beta states and an exact replacement of Spatial.pair."""
import sys
from fractions import Fraction
sys.path.insert(0, ".")
import certify as t_interval
import extended as ext
import strands as S


def state_loops(lat, st):
    """(doubled spin, mask) of the simple loops whose product is the state, or None."""
    if st.abstract:
        return None
    out = []
    for p, n in st.faces:
        out.append((n, lat.boundaries[p]))
    if st.rectangle:
        m = 0
        for p in st.rectangle:
            m ^= lat.boundaries[p]
        out.append((1, m))
    for axis, row, n in st.winds:
        out.append((n, lat.winds[axis][row]))
    if st.loop:
        out.append((1, st.loop))
    return out


ENGINES = {}


def install(spatial):
    """Make spatial.pair exact for every pair of strand states (3x3 torus only)."""
    if spatial.lat.side != 3:
        return spatial
    ar = spatial.ar
    r = spatial.r[:ar.N+1]
    key = (ar.rigorous, spatial.beta)
    if key not in ENGINES:
        if ar.rigorous:
            floats = [float(Fraction(x.lo, t_interval.S)) for x in r]
            ENGINES[key] = S.Engine(floats, interval=(t_interval.I, r))
        else:
            ENGINES[key] = S.Engine(r)
    eng = ENGINES[key]
    original = spatial.pair
    lat = spatial.lat

    def pair(a, b, unknown=True):
        la, lb = state_loops(lat, a), state_loops(lat, b)
        if la is None or lb is None:
            return original(a, b, unknown)
        val = eng.loops(tuple(la+lb))
        if ar.rigorous:
            return val
        return val[0]
    spatial.pair = pair
    spatial.engine = eng
    return spatial


_WORKER = None


def _work(key):
    return key, _WORKER.evaluate(tuple((n, S.cycle_from_mask(m)) for n, m in key))


def prefill(spatial, pairs, processes=12):
    """Evaluate the canonical keys of all strand pairs in parallel (fork)."""
    import multiprocessing as mp
    global _WORKER
    eng = getattr(spatial, "engine", None)
    if eng is None:
        return
    lat = spatial.lat
    keys = set()
    for a, b in pairs:
        la, lb = state_loops(lat, a), state_loops(lat, b)
        if la is None or lb is None:
            continue
        keys.add(S.canonical(tuple((n, m) for n, m in la+lb if n)))
    keys = [k for k in keys if k not in eng.memo]
    if not keys:
        return
    _WORKER = eng
    keys.sort(key=lambda k: -sum(m.bit_count() for _, m in k))
    with mp.get_context("fork").Pool(processes) as pool:
        for key, val in pool.imap_unordered(_work, keys, chunksize=4):
            eng.memo[key] = val
