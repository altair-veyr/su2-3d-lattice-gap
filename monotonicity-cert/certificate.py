"""Exact arithmetic checks for the strong-coupling bound and MC comparison."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from math import comb, isqrt
from operator import xor
from pathlib import Path
import re


def geometry(side):
    """Keep positive-oriented links distinct even for side two."""
    def advance(vertex, axis):
        return tuple((x + (i == axis)) % side for i, x in enumerate(vertex))

    faces = {}
    for vertex in product(range(side), repeat=3):
        for i, j in combinations(range(3), 2):
            faces[vertex, i, j] = (
                ((vertex, i), 1), ((advance(vertex, i), j), 1),
                ((advance(vertex, j), i), -1), ((vertex, j), -1),
            )
    return faces


def sweep_surfaces(side):
    faces = geometry(side)
    surfaces = set()
    for axis in range(3):
        i, j = (a for a in range(3) if a != axis)
        # Perpendicular faces generate the swept unit-square tubes.
        if side == 4:
            for (vertex, a, b), boundary in faces.items():
                if vertex[axis] or (a, b) != (i, j):
                    continue
                surfaces.add(frozenset(
                    (tuple(t if k == axis else y for k, y in enumerate(x)),
                     min(axis, direction), max(axis, direction))
                    for ((x, direction), _) in boundary for t in range(side)
                ))
        # Planes are indexed by their perpendicular coordinate.
        for offset in range(side):
            surfaces.add(frozenset(
                (x, a, b) for x, a, b in faces
                if x[axis] == offset and (a, b) == (i, j)
            ))
    return surfaces


def parity_surfaces(faces, size):
    """Enumerate connected parity-even sets with a prescribed size."""
    links = {face: {link for link, _ in boundary} for face, boundary in faces.items()}
    cofaces = defaultdict(set)
    for face, boundary in links.items():
        for link in boundary:
            cofaces[link].add(face)

    def visit(selected, odd, root):
        if not odd:
            if len(selected) == size:
                yield frozenset(selected)
            return
        if len(selected) == size:
            return
        link = min(odd)
        for face in cofaces[link]:
            if face > root and face not in selected:
                yield from visit(selected | {face}, odd ^ links[face], root)

    return {surface for root in faces for surface in visit({root}, links[root], root)}


def brute_parity_surfaces(faces, size):
    """Check all subsets directly with an incidence bitmask on the 2^3 torus."""
    links = sorted({link for boundary in faces.values() for link, _ in boundary})
    bits = {link: 1 << i for i, link in enumerate(links)}
    masks = {face: sum(bits[link] for link, _ in boundary) for face, boundary in faces.items()}
    return {frozenset(group) for group in combinations(faces, size)
            if reduce(xor, (masks[face] for face in group), 0) == 0}


def orientable_surface_weight(faces, surface):
    """Haar fundamental weight for an orientable surface with single vertex fans."""
    incidence = defaultdict(list)
    for face in surface:
        boundary = faces[face]
        for link, sign in boundary:
            incidence[link].append((face, sign))
    assert all(len(items) == 2 for items in incidence.values())
    adjacent = defaultdict(list)
    for (a, sa), (b, sb) in incidence.values():
        adjacent[a].append((b, -sa * sb))
        adjacent[b].append((a, -sa * sb))
    first = min(surface)
    orientations = {first: 1}
    pending = [first]
    while pending:
        a = pending.pop()
        for b, relation in adjacent[a]:
            sign = relation * orientations[a]
            if b in orientations:
                assert orientations[b] == sign
            else:
                pending.append(b)
                orientations[b] = sign
    assert len(orientations) == len(surface)
    # A matrix-index cycle is a connected component of corner identifications.
    # Label a corner by (face, outgoing slot); glue endpoints of shared links.
    parent = {(face, slot): (face, slot) for face in surface for slot in range(4)}

    def find(corner):
        while parent[corner] != corner:
            corner = parent[corner]
        return corner

    slots = {(face, link): slot for face in surface
             for slot, (link, _) in enumerate(faces[face])}
    for link, ((a, sa), (b, sb)) in incidence.items():
        ia, ib = slots[a, link], slots[b, link]
        for endpoint in (0, 1):
            ca = (a, (ia + (endpoint == (sa == 1))) % 4)
            cb = (b, (ib + (endpoint == (sb == 1))) % 4)
            parent[find(ca)] = find(cb)
    cycles = len({find(corner) for corner in parent})
    return Q(2) ** (cycles - len(incidence) - len(surface))


def radius_bound():
    radius, step, tree_cap = Q(1, 41), Q(1, 125), Q(49, 1000)
    c0_error = radius**2 / (8 * (1 - radius))
    activity = (radius + radius**2 / (2 * (1 - radius)) + c0_error) / (1 - c0_error)
    t = activity / (1 - step)**13
    assert t * (1 + tree_cap)**12 <= tree_cap
    small_trees = sum(Q(comb(12 * k, k - 1), k) * t**k for k in (1, 2, 3))
    assert (1 - step) * (tree_cap - small_trees) <= step
    return radius, step


def derivative_tail(side, degree, endpoint, radius, step):
    """Bound the derivative tail divided by beta**(degree-1)."""
    magnitude = 6 * side**3 * step / (1 - step)
    ratio_squared = (endpoint / radius)**2
    return magnitude / radius**degree * (
        degree * ratio_squared / (1 - ratio_squared)
        + 2 * ratio_squared / (1 - ratio_squared)**2
    )


def main():
    radius, step = radius_bound()
    print(f"[cert] complex radius {radius}; log-ratio disk radius {step}")
    for side in (2, 4):
        faces = geometry(side)
        surfaces = sweep_surfaces(side)
        degree = side**2
        expected = 6 if side == 2 else 60
        assert len(surfaces) == expected
        if side == 2:
            assert parity_surfaces(faces, degree) == brute_parity_surfaces(faces, degree) == surfaces
        weights = Counter(orientable_surface_weight(faces, surface) for surface in surfaces)
        assert weights == {Q(1, 4**degree): expected}
        leading = sum(q * n for q, n in weights.items())
        print(f"[cert] N={side}: {expected} surfaces; [beta^{degree}] delta = {leading}")
        if side == 2:
            print("[cert] N=2: brute subset parity cross-check for degrees four and six")
            # At order six the cube terms have equal density in both volumes.
            for volume_side in (2, 4):
                geometry_at_size = geometry(volume_side)
                cubes = parity_surfaces(geometry_at_size, 6)
                if volume_side == 2:
                    assert cubes == brute_parity_surfaces(geometry_at_size, 6)
                cube_weights = Counter(
                    orientable_surface_weight(geometry_at_size, cube) for cube in cubes
                )
                assert cube_weights == {Q(1, 1024): volume_side**3}
            sixth = -leading / 6
            endpoint = Q(1, 5000)
            error = endpoint**2 * (
                6 * abs(sixth) + derivative_tail(side, 6, endpoint, radius, step)
            )
            print(f"[cert] N=2: 8 and 64 cube weights cancel by density; [beta^6] delta = {sixth}")
        else:
            endpoint = Q(1, 10**19)
            error = derivative_tail(side, degree, endpoint, radius, step)
        assert error <= degree * leading / 2
        lower = degree * leading / 2
        upper = degree * leading * Q(3, 2)
        print(f"[cert] 0 < beta <= {endpoint}: delta'/beta^{degree-1} in [{lower}, {upper}]")

    path = Path(__file__).resolve().parents[1] / "continuum-push/mc/out_M.txt"
    print("[N] beta; e12-e2 and e12-e4 (central values and block-error estimates, both in 1e-6)")
    for line in path.read_text().split("== Differenze")[0].splitlines():
        fields = re.findall(r"(0\.\d+)\(\s*(\d+)e-6\)", line)
        if len(fields) != 6:
            continue
        estimates = [(Q(mean), int(sigma)) for mean, sigma in fields]
        e12, s12 = estimates[-1]
        columns = []
        for i in (0, 2):
            mean, sigma = estimates[i]
            vari = sigma**2 + s12**2
            # Integer ceiling of the quadrature error from rounded MC inputs.
            ceiling = 1 + isqrt(vari - 1)
            difference = (e12 - mean) * 10**6
            assert difference.denominator == 1
            columns.append(f"{int(difference):+d} +/- {ceiling}")
        print(line.split()[0], *columns, sep="; ")


if __name__ == "__main__":
    main()
