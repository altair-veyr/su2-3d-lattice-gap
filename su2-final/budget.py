"""Refine the vacuum loss on the L=4 dump (binary64)."""
import math
from functools import cache
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "su2-yshell"))
import yshell as ys

R, X = ys.R, ys.X


@cache
def loops_for(lat, state):
    return tuple((spin, tuple(i for i in range(lat.links) if mask >> i & 1))
                 for spin, mask in R.state_loops(lat, state))


def filtered_magnitude(spatial, source, target):
    # Each source character uses a link set disjoint from those of the other characters.
    norm2 = 1
    for spin, links in loops_for(spatial.lat, source):
        norm2 *= 1 + min(spin, min(target.labels[i] for i in links))
    return spatial.allowed_marginal(source.labels, target.labels, math.sqrt(norm2),
                                    omit_constant=True)


def vacuum_columns(spatial, p, q, dp, roots, x1):
    """Use exact recoupling for the dominant source rows and each Q8 column."""
    engine = spatial.engine
    strand = R.S
    lat = spatial.lat
    for k, target in enumerate(q):
        faces = [m.bit_length()-1 for m in lat.regions(X.support(target.labels))
                 if m.bit_count() == 1]
        a, b = (lat.boundaries[f] for f in faces)
        shared = a & b
        if shared:
            assert shared.bit_count() == 1
            loop = a ^ b
        else:
            first, second = map(strand.cycle_from_mask, (a, b))
            ends = lambda cyc: [strand.link_ends(e)[sign == -1] for e, sign in cyc]
            joint, = set(ends(first)) & set(ends(second))
            i, j = ends(first).index(joint), ends(second).index(joint)
            crossing = first[i:] + first[:i] + second[j:] + second[:j]
        for i, source in enumerate(p):
            if not (i == 0 or (len(source.faces) == 1 and sum(source.labels) == 4)):
                continue
            loops = tuple(R.state_loops(lat, source))
            prod, ep = engine.loops(loops + ((1, a), (1, b)))
            if shared:
                val, ev = engine.loops(loops + ((1, loop),))
                mid, rad = 2*prod-val, 2*ep+ev
            else:
                strands = tuple((n, strand.cycle_from_mask(m)) for n, m in loops)
                val, ev = engine.evaluate(strands + ((1, crossing),))
                mid, rad = 2*val-prod, 2*ev+ep
            x1[i, k] = min(x1[i, k], math.sqrt(dp[i]/3)*roots[k]*(abs(mid)+rad))


def bound(c, spatial, p, q, dp, x1, cap, shell, r, H):
    if c == 0:
        vacuum_columns(spatial, p, q, dp, X.roots(q, 1.5, spatial.ar), x1)
    eighth = x1 @ x1.T
    y8 = np.diag(eighth)
    # Common unweighted budget plus explicit ceilings on weighted shell norms.
    tail = r**16 * cap
    diagonal = y8 + tail
    parts = np.zeros_like(eighth)
    for e in (10, 12, 14):
        diagonal += (1-r**(16-e))*shell[e]
        parts += np.sqrt(np.outer(shell[e], shell[e]))
    diagonal = np.minimum(diagonal, y8 + r**12*cap + (1-r*r)*shell[10])
    parts += np.sqrt(np.outer(tail, tail))
    weights = sum(r**e * shell[e] for e in (10, 12, 14)) + r**16*tail
    parts = np.minimum(parts, np.sqrt(np.outer(weights, cap)))
    parts = np.minimum(parts, np.sqrt(np.outer(cap, weights)))
    Y = np.minimum(eighth+parts, np.sqrt(np.outer(diagonal, diagonal)))
    print("Q8", c, y8[0], 4*np.sum((H@H)*eighth), "diagonal", diagonal[0], flush=True)
    return Y


def main():
    path = Path(ys.__file__)
    source = path.read_text()
    source = source.replace('((8, 10, 12, 14) if c == 0 else (10,))', '(8, 10, 12, 14)')
    source = source.replace('if e != 10:', 'if e == 8:')
    source = source.replace('r**10 * cap[i]', 'r**e * cap[i]')
    source = source.replace('values if energy != 10 else np.minimum(values, r**10 * cap)', 'values if energy == 8 else np.minimum(values, r**energy * cap)')
    if "--filter" in sys.argv:
        source = source.replace('R.T.magnitude(spatial, a, target)',
                                'filtered_magnitude(spatial, a, target)')
        after_amplitudes = """if c == 0:
            for k, target in enumerate(q):
                root = X.roots([target], beta, ar)[0]
                for i, a in enumerate(p):
                    level = math.sqrt(dp[i])*root*filtered_magnitude(spatial, a, target)
                    x1[i, k] = min(x1[i, k], level)"""
        source = source.replace('q1 = x1 @ x1.T', after_amplitudes + '\n        q1 = x1 @ x1.T')
    if "--dominant" in sys.argv:
        fast = '''if energy >= 12:
                for i, a in enumerate(p):
                    if c or (i != 0 and not (len(a.faces) == 1 and sum(a.labels) == 4)):
                        values[i] = r**energy*cap[i]'''
        source = source.replace('values = np.zeros(n)', 'values = np.zeros(n)\n            ' + fast)
    old = 'Y = np.minimum.reduce([old, q1 + tail_pair, np.sqrt(np.outer(diagonal, diagonal))])'
    assert source.count(old) == 1
    source = source.replace(old, '''baseline = np.minimum(q1 + tail_pair, np.sqrt(np.outer(diagonal, diagonal)))
        Y = np.minimum(baseline, bound(c, spatial, p, q, dp, x1, cap, shell, r, H))''')
    exec(compile(source, str(path), 'exec'), dict(__file__=str(path), __name__='__main__', bound=bound,
                                                filtered_magnitude=filtered_magnitude))


if __name__ == "__main__":
    main()
