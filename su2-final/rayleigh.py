"""Lower Rayleigh quotient with a positive disk completion and an extra orbit sum."""
from pathlib import Path
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent.parent
code = root / 'su2-trc4' / 'code'
sys.path[:0] = [str(code), str(root / 'su2-beta')]
import double8 as trial

EXTRA = "--extra" in sys.argv
if EXTRA:
    sys.argv.remove("--extra")


def extend(lat, blocks, names, disk, roots, mat, v, denom, ar, r1, r2):
    """Add the sum of d2 plus two edge-disjoint external plaquettes."""
    area = trial.AREA
    all_faces = (1 << area)-1
    blocked = [sum(1 << g for g, other in enumerate(lat.boundaries) if boundary & other)
               for boundary in lat.boundaries]

    def independent(allowed, size):
        if size == 1:
            return allowed.bit_count()
        count = 0
        while allowed:
            low = allowed & -allowed
            allowed ^= low
            count += independent(allowed & ~blocked[low.bit_length()-1], size-1)
        return count

    def domino_blocks():
        for _, mask, _, _ in blocks["d2"]:
            p, q = (i for i in range(area) if mask >> i & 1)
            yield mask, blocked[p] | blocked[q]

    domino = list(domino_blocks())
    groups = []

    def add(count, coefficient, weight, forbidden, marks, inside_moment):
        coeff = ar.I(trial.Fraction(coefficient))
        moment = inside_moment * (2*r1)**marks
        groups.append((count*coeff*coeff, coeff*count*r1**weight*moment, forbidden))

    add(sum(independent(all_faces & ~blocked_mask, 2) for _, blocked_mask in domino),
        "0.000066", 7, 2, 2, 2*r1**2)
    if EXTRA:
        # Coincident exterior marks have a one-plaquette moment at least
        # as large as the product of the two separate one-mark moments.
        assert float(trial.X.endpoint(1+3*r2-4*r1*r1, "lo")) >= 0
        assert float(trial.X.endpoint(1-3*r2, "lo")) >= 0
        add(sum(independent(all_faces & ~blocked_mask, 3) for _, blocked_mask in domino),
            "0.0000054", 9, 2, 3, 2*r1**2)
        add(sum(not second & blocked_mask
                for i, (_, blocked_mask) in enumerate(domino) for second, _ in domino[:i]),
            "0.000094", 6, 4, 0, (2*r1**2)**2)
        add(independent(all_faces, 5), "0.0000038", 10, 0, 5, ar.I(1))
    else:
        groups = [(norm, amp, forbidden+2) for norm, amp, forbidden in groups]
    denom += sum(norm for norm, _, _ in groups)
    face_ids = [i for i, name in enumerate(names) if not disk[name]]
    disk_ids = [i for i, name in enumerate(names) if disk[name]]
    fdiag = sum(v[i]*mat[i, j]*v[j] for i in face_ids for j in face_ids)
    mixed = sum(v[i]*mat[i, j]*v[j] for i in disk_ids for j in face_ids)
    full_faces = ar.I(0)
    for j in face_ids:
        assert float(trial.X.endpoint(v[j], "lo")) >= 0
        f, s = (x.bit_count() for x in blocks[names[j]][0])
        for _, weighted, forbidden in groups:
            ways = len(blocks[names[j]]) * trial.Fraction(area-forbidden*(f+s), area)
            full_faces += (weighted * v[j] * roots[j] * ar.I(ways)
                           * (2*r1)**f * (3*r2)**s)
    mixed += full_faces
    assert float(trial.X.endpoint(mixed, "lo")) >= 0
    # The full face trial vector controls the whole disk block, including cross terms.
    return (fdiag+2*mixed+mixed*mixed/fdiag)/denom


path = code / 'double8.py'
source = path.read_text()
old = '    ray = (v @ mat @ v)/denom'
assert source.count(old) == 1
source = source.replace(old, '    ray = extend(lat, blocks, names, disk, roots, mat, v, denom, ar, r1, r2)')
exec(compile(source, str(path), 'exec'),
     dict(__file__=str(path), __name__='__main__', extend=extend))
