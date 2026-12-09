"""Reconstruct HG2 point and cell bounds using only archived data and an FF referee."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise
from math import isqrt
from pathlib import Path
import json
import runpy

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "band-grid-2"
V = (8, 16, 32, 64)
AXES = ((0, 0), (1, 1), (2, 2), (2, 0), (1, 0))
PLACES = 32


def floor(x, places=PLACES):
    return Q(x * 10**places // 1, 10**places)


def ceil(x, places=PLACES):
    return -floor(-x, places)


def fmt(x, places=12, lower=False):
    n = int((floor if lower else ceil)(x, places) * 10**places)
    return f"{'-' if n < 0 else ''}{abs(n)//10**places}.{abs(n)%10**places:0{places}d}"


def log_unit(x):
    # x in [1,2], with an atanh series of nonnegative terms.
    u = (x - 1) / (x + 1)
    n = 30
    value = 2 * sum(u**(2*k+1) / (2*k+1) for k in range(n))
    tail = 2 * u**(2*n+1) / ((2*n+1) * (1-u*u))
    return floor(value), ceil(value + tail)


LOG2 = log_unit(Q(2))


@cache
def log_bounds(x):
    assert x > 0
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    while x < 1:
        x *= 2
        k -= 1
    if k < 0:
        log2_lo, log2_hi = reversed(LOG2)
    else:
        log2_lo, log2_hi = LOG2
    lo = log_unit(floor(x))[0]
    hi = log_unit(ceil(x))[1]
    return lo + k*log2_lo, hi + k*log2_hi


@cache
def exp_bounds(x):
    if x < 0:
        lo, hi = exp_bounds(-x)
        return floor(1 / hi), ceil(1 / lo)
    k = 1
    while x / k > Q(1, 8):
        k *= 2
    lo, hi = (Q(1), Q(1))
    for argument, upper in ((floor(x/k), False), (ceil(x/k), True)):
        term = value = Q(1)
        for j in range(1, 23):
            term *= argument / j
            value += term
        if upper:
            ratio = argument / 23
            hi = ceil(value + term * ratio / (1-ratio))
        else:
            lo = floor(value)
    while k > 1:
        lo, hi = floor(lo*lo), ceil(hi*hi)
        k //= 2
    return lo, hi


@cache
def log_c0(beta):
    # c0 = sum (beta^2/4)^k / [k! (k+1)!].
    t = beta*beta/4
    term = value = Q(1)
    for k in range(1, 25):
        term *= t / (k*(k+1))
        value += term
    ratio = t / (25*26)
    return log_bounds(value)[0], log_bounds(value + term*ratio/(1-ratio))[1]


def rows(name, key):
    records = {}
    for line in (DATA / name).read_text().splitlines():
        row = json.loads(line)
        index = key(row)
        assert index not in records
        records[index] = row
    return records


def traces(row):
    return [tuple(map(Q, block["P"])) for block in row["traces"]], [
        [tuple(map(Q, pair)) for pair in block["Z"]] for block in row["traces"]
    ]


def raw_log(bounds, beta, volume):
    return tuple(log_bounds(value)[side] + 3*volume*log_c0(beta)[side]
                 for side, value in enumerate(bounds))


def series(records):
    """Key a family of log traces by its observable, then by beta."""
    out = defaultdict(dict)
    for beta, row in records.items():
        p, z = traces(row)
        for i, volume in enumerate(V):
            out["p", i][beta] = raw_log(p[i], beta, volume)
            for mask, bounds in enumerate(z[i]):
                out["z", i, mask][beta] = raw_log(bounds, beta, volume)
        for j, (i, _) in enumerate(AXES):
            upper = Q(row["r_upper"][j]) * p[i][1]
            out["q", j][beta] = raw_log((upper, upper), beta, V[i])
        odd = Q(row["odd_422_upper"])
        out["odd",][beta] = raw_log((odd, odd), beta, V[1])
    return out


def interpolate(a, b, x, left, right):
    return ((b-x)*left + (x-a)*right) / (b-a)


def roof(samples, a, b, volume, charged=False):
    left, right = samples[a][1], samples[b][1]
    pad = Q(0)
    if charged:
        shift = max(0, right-left+volume*(b-a))
        pad = shift*(b-a)**2/(8*a*a*log_bounds(b/a)[0])
    return lambda x: interpolate(a, b, x, left, right) + pad


def lower_support(samples, anchor, y, forward, volume):
    if forward:
        slope = max([-3*volume] + [(y-hi)/(anchor-x)
                    for x, (_, hi) in samples.items() if x < anchor])
    else:
        slope = min([3*volume] + [(hi-y)/(x-anchor)
                    for x, (_, hi) in samples.items() if x > anchor])
    return lambda x: y + (x-anchor)*slope


def floors(samples, a, b, volume):
    return [lower_support(samples, a, samples[a][0], True, volume),
            lower_support(samples, b, samples[b][0], False, volume)]


def intersect(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    assert lo <= hi
    return lo, hi


def lemma_traces(beta):
    path = ROOT / "lemma-M/out" / f"cert2_{int(200*beta)}_200.json"
    assert (200*beta).denominator == 1
    # The source intervals are binary64 values serialized by json.dump.
    row = json.loads(path.read_text())
    assert Q(row["beta"]) == beta
    eta = Q(row["eta_hi"])
    assert 0 <= eta < 1
    sectors = {}
    for m in range(2):
        for e in range(4):
            value = row["sectors"][f"{e},{m}"]
            sectors[e, m] = (Q(value["lo"])*(1-eta)**16, Q(value["hi"])*(1+eta)**16)
        sectors[0, m] = intersect(sectors[0, m], tuple(map(Q, row[f"Y4_{m}"])))
    twists = []
    for mask in range(8):
        time, axis1, axis2 = (mask >> bit & 1 for bit in range(3))
        positive, negative = [], []
        for e in range(4):
            group = negative if (axis1*(e//2)+axis2*(e%2)) % 2 else positive
            group.append(sectors[e, time])
        bounds = tuple(sum(p[side] for p in positive)-sum(n[1-side] for n in negative)
                       for side in range(2))
        if mask < 2:
            bounds = intersect(bounds, tuple(map(Q, row["FG"[mask]])))
        twists.append(bounds)
    p = tuple((sectors[0, 0][side]+sectors[0, 1][side])/2 for side in range(2))
    q1 = (sectors[2, 0][1]+sectors[2, 1][1])/2
    q2 = (sectors[1, 0][1]+sectors[1, 1][1])/2
    q4 = (sectors[0, 0][1]-sectors[0, 1][0])/2
    return p, twists, q1, 2*q2*q2, q4


def enclosing(grid, start, end):
    return next((a, b) for a, b in pairwise(grid) if a <= start <= end <= b)


def read_support():
    ray = {}
    for line in (DATA / "ray-support.log").read_text().splitlines():
        beta, value = map(Q, line.split())
        assert beta not in ray
        ray[beta] = value
    mixed = defaultdict(dict)
    for line in (DATA / "purity-e6-mixed.log").read_text().splitlines():
        if ":mixed " not in line:
            continue
        label, beta, m, value = line.split()
        assert label.endswith(":mixed") and m not in mixed[Q(beta)]
        mixed[Q(beta)][m] = Q(value)
    assert all(set(parts) == {"0", "1"} for parts in mixed.values())
    return ray, {beta: sum(parts.values())/2 for beta, parts in mixed.items()}


def build_point(beta, base, raw, grid, ray, mixed):
    a, b = enclosing(grid, beta, beta)

    def estimate(key, volume, charged=False):
        samples = raw[key]
        lo_shift, hi_shift = (3*volume*x for x in log_c0(beta))
        hi = roof(samples, a, b, volume, charged)(beta)
        upper = exp_bounds(hi-lo_shift)[1]
        if charged:
            return upper
        lo = max(line(beta) for line in floors(samples, a, b, volume))
        return exp_bounds(lo-hi_shift)[0], upper

    if beta in base:
        p, z = traces(base[beta])
        odd = Q(base[beta]["odd_422_upper"])
        q = [Q(cap)*p[i][1] for cap, (i, _) in zip(base[beta]["r_upper"], AXES)]
        mixed = max(mixed, Q(base[beta].get("projection_mixed_lower", "0")))
    else:
        p = [estimate(("p", i), volume) for i, volume in enumerate(V)]
        z = [[estimate(("z", i, mask), volume) for mask in range(8)]
             for i, volume in enumerate(V)]
        q = [estimate(("q", j), V[i], True) for j, (i, _) in enumerate(AXES)]
        odd = estimate(("odd",), V[1], True)

    lp, lz, q1, q2, q4 = lemma_traces(beta)
    p[1] = intersect(p[1], lp)
    z[1] = list(map(intersect, z[1], lz))
    odd = min(odd, (lz[0][1]-lz[1][0])/2)
    q[1], q[2], q[4] = min(q[1], q1), min(q[2], q2), min(q[4], q4)
    if beta in ray:
        p[3] = intersect(p[3], (ray[beta]-3*odd**4, p[3][1]))
    positive = max(Q(0), p[3][0]-q[2]**2)
    p442_lo = Q(isqrt(int(positive*10**(2*PLACES))), 10**PLACES)
    p[2] = intersect(p[2], (p442_lo, p[1][1]**2+q[1]**2-mixed))
    p[3] = intersect(p[3], (p[3][0], p[2][1]**2+q[2]**2))
    r = [min(1, max(0, upper/p[i][0])) for upper, (i, _) in zip(q, AXES)]
    if beta in base:
        r = list(map(min, r, map(Q, base[beta]["r_upper"])))
    return {
        "traces": [{"P": (floor(pp[0], 15), ceil(pp[1], 15)),
                    "Z": [(floor(lo, 15), ceil(hi, 15)) for lo, hi in zz]}
                   for pp, zz in zip(p, z)],
        "r_upper": [ceil(x, 15) for x in r],
        "odd_422_upper": ceil(odd, 15),
        "mixed_lower": floor(mixed, 15),
    }


def ray_floors(raw, grid, rays):
    p444 = raw["p", 3]
    anchors = {beta: bounds[0] for beta, bounds in p444.items()}
    for beta, ordinary in rays.items():
        a, b = enclosing(grid, beta, beta)
        odd = roof(raw["odd",], a, b, V[1], True)(beta)
        shift_lo, shift_hi = (3*V[3]*x for x in log_c0(beta))
        p = ordinary - 3*exp_bounds(4*odd-shift_lo)[1]
        if p > 0:
            anchor = log_bounds(p)[0]+shift_lo
            anchors[beta] = max(anchors.get(beta, anchor), anchor)
    return anchors


def inputs_for_cell(cell, raw, grid, points, anchors):
    start, end = cell
    a, b = enclosing(grid, start, end)
    assert Q("1.455") <= a < b <= Q("1.840")
    p = [roof(raw["p", i], a, b, volume) for i, volume in enumerate(V)]
    p_lower = [floors(raw["p", i], a, b, volume) for i, volume in enumerate(V)]
    z = [[roof(raw["z", i, mask], a, b, volume) for mask in range(8)]
         for i, volume in enumerate(V)]
    z_lower = [[floors(raw["z", i, mask], a, b, volume) for mask in range(8)]
               for i, volume in enumerate(V)]
    q = [roof(raw["q", j], a, b, V[i], True) for j, (i, _) in enumerate(AXES)]
    odd = roof(raw["odd",], a, b, V[1], True)
    rho = exp_bounds(raw["z", 1, 1][b][0]-raw["z", 1, 0][b][1])[0]
    deficit = (1-rho)/2
    assert deficit > 0
    odd_shift = log_bounds(deficit)[1]

    breaks = {start+(end-start)*Q(i, 16) for i in range(17)}
    breaks.update(beta for beta in anchors if start < beta < end)
    for left, right in pairwise(sorted(breaks)):
        l = max(beta for beta in anchors if beta <= left)
        r = min(beta for beta in anchors if beta >= right)
        p4_lower = p_lower[3] + [
            lower_support(raw["p", 3], l, anchors[l], True, V[3]),
            lower_support(raw["p", 3], r, anchors[r], False, V[3]),
        ]

        def difference(upper, lower):
            # Each lower line can be used on the whole segment.
            return min(max(upper(t)-line(t) for t in (left, right)) for line in lower)

        defects = [difference(lambda t: 2*p[i](t), lower)
                   for i, lower in enumerate((*p_lower[1:3], p4_lower))]
        weights = []
        for j, (i, axis) in enumerate(AXES):
            bit = 1 << axis
            worst_log = max(difference(z[i][m], z_lower[i][m ^ bit])
                            for m in range(8) if not m & bit)
            ratio = exp_bounds(-worst_log)[0]
            direct = (1-ratio)/(1+ratio)
            charged = exp_bounds(difference(q[j], p_lower[i]))[1]
            weights.append(min(Q(1), charged, max(Q(0), direct)))
        weights[4] = min(weights[4], points[b]["r_upper"][4])
        z0 = z[3][0]
        relative = sum(exp_bounds(-difference(z0, lines))[0] for lines in z_lower[3][1:])
        structural = 3*exp_bounds(min(
            difference(lambda t: 4*odd(t), p4_lower),
            difference(lambda t: 4*(z[1][0](t)+odd_shift), p4_lower),
        ))[1]
        ret = min(structural, max(Q(0), min(
            8/(1+relative)-1, exp_bounds(difference(z0, p4_lower))[1]-1,
        )))
        yield (left, right), (*defects, *weights, ret)


def main():
    base = rows("base-with-left.log", lambda row: Q(row["beta"]))
    archive = rows("points-final.log", lambda row: Q(row["beta"]))
    cells = rows("cells-final.log", lambda row: tuple(map(Q, row["cell"])))
    ray, mixed = read_support()
    raw = series(base)
    grid = sorted(base)
    points = {}
    deviation = Q(0)
    reconstructed = 0
    for beta, archived in archive.items():
        if not Q("1.60") <= beta <= Q("1.80"):
            assert archived == base[beta]
            points[beta] = base[beta]
            continue
        reconstructed += 1
        rebuilt = build_point(beta, base, raw, grid, ray, mixed.get(beta, Q(0)))
        points[beta] = rebuilt
        p, z = traces(rebuilt)
        p_ref, z_ref = traces(archived)
        rebuilt_values = [*p, *(x for group in z for x in group),
                          rebuilt["r_upper"], [rebuilt["odd_422_upper"], rebuilt["mixed_lower"]]]
        ref_values = [*p_ref, *(x for group in z_ref for x in group),
                      list(map(Q, archived["r_upper"])),
                      [Q(archived[k]) for k in ("odd_422_upper", "mixed_lower")]]
        deviation = max(deviation, *(abs(x-y) for a, b in zip(rebuilt_values, ref_values, strict=True)
                                     for x, y in zip(a, b, strict=True)))
    assert deviation <= Q("0.000000000000003")
    print(f"points_reconstructed={reconstructed} exterior_points_reused={len(points)-reconstructed} "
          f"point_endpoint_max_abs_diff<={fmt(deviation, 15)}")
    raw_final = series(points)
    final_grid = sorted(points)
    anchors = ray_floors(raw_final, final_grid, ray)
    opus = runpy.run_path(str(ROOT / "review-opus/ff_map_check.py"))
    for left, right, threshold in (
        ("1.62", "1.63", log_bounds(Q(98, 97))[0]),
        ("1.74", "1.75", Q(".031")),
        ("1.79", "1.795", Q(".050")),
    ):
        cell = Q(left), Q(right)
        rebuilt = {segment: tuple(ceil(x, 18) for x in values)
                   for segment, values in inputs_for_cell(cell, raw_final, final_grid, points, anchors)}
        ref = {tuple(map(Q, s["beta"])): tuple(map(Q, s["inputs"]))
               for s in cells[cell]["subintervals"]}
        assert list(rebuilt) == list(ref)
        error = max(abs(x-y) for segment in rebuilt
                    for x, y in zip(rebuilt[segment], ref[segment], strict=True))
        assert error <= Q("1e-15")
        caps = {segment: opus["ff"](*values)["total"] for segment, values in rebuilt.items()}
        worst = max(caps, key=caps.get)
        top = caps[worst]
        assert top < threshold
        assert Q(fmt(top)) == Q(cells[cell]["FF_upper"])
        print(f"cell=[{left},{right}] pieces={len(rebuilt)} FF_upper={fmt(top)} "
              f"margin_lower={fmt(threshold-top, lower=True)} input_max_abs_diff<={fmt(error, 15)}")
        print("worst_piece=" + ",".join(map(str, worst)))
        print("inputs_upper=" + " ".join(fmt(x, 18) for x in rebuilt[worst]))


if __name__ == "__main__":
    main()
