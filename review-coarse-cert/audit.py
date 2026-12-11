"""Re-enclose the traces from archived diagnostics, then check the published delta bounds."""
import itertools
import json
import math
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / "mk-test"), str(ROOT / "seed-reimpl")]

from ivl import frac_hi
from slice22 import F, N, T, Weight
from su2exact import sqrt_interval

U = Fr(1, 2**53)
HALF_SUBNORMAL = Fr(1, 2**1075)
INFLATION = Fr(1 + 1e-12)  # Exact value of the binary64 multiplier in t4sector.


def invert_round(lo, hi, count=1):
    """Enclose the sum before rounding count nonnegative summands."""
    slack = count * HALF_SUBNORMAL
    return max(Fr(0), (lo - slack) / (1 + U)), (hi + slack) / (1 - U)


def roots(lo, hi):
    return Fr(sqrt_interval(lo)[0]), Fr(sqrt_interval(hi)[1])


def norm_from_saved_sqrt(lo, hi, n, inflation=None):
    """Undo sqrt, optional multiplication, fsum, and the n² rounded squares."""
    lo, hi = invert_round(lo, hi)
    lo, hi = lo**2, hi**2
    if inflation is not None:
        lo, hi = invert_round(lo, hi)
        lo, hi = lo / inflation, hi / inflation
    lo, hi = invert_round(lo, hi)  # Correctly rounded fsum.
    return roots(*invert_round(lo, hi, n * n))


def trace_four(row):
    """Use ||B²||_F² = Tr(B⁴) and bound B² - S by expansion at B0."""
    n = row["n"]
    b = Fr(row["fB"])
    r = Fr(row["fR"])
    _, b_hi = norm_from_saved_sqrt(b, b, n, INFLATION)
    _, r_hi = norm_from_saved_sqrt(r, r, n, INFLATION)
    t4 = Fr(row["Tr4_mid"])
    s_lo, s_hi = norm_from_saved_sqrt(*roots(*invert_round(t4, t4)), n)
    gamma = n * U / (1 - n * U)
    err = gamma * b_hi**2 + 2 * b_hi * r_hi + r_hi**2
    return max(Fr(0), s_lo - err)**2, (s_hi + err)**2


def show(q, places, upper):
    factor = 10**places
    integer = (math.ceil if upper else math.floor)(q * factor)
    whole, fractional = divmod(abs(integer), factor)
    sign = "-" if integer < 0 else ""
    return f"{sign}{whole}.{fractional:0{places}d}"


def shown_interval(lo, hi, places=9):
    return f"[{show(lo, places, False)}, {show(hi, places, True)}]"


def load(path):
    # JSON's shortest decimals must round-trip to the original binary64 values.
    return json.loads(path.read_text())


def mc_rows():
    rows = (ROOT / "kappa-coarse/delta_table.txt").read_text().splitlines()[1:]
    return {Fr(b): (Fr(mc), Fr(sigma), Fr(quad))
            for n, _, b, mc, sigma, quad, *_ in map(str.split, rows) if n == "2"}


def audit(tag, directory, mc):
    archive = ROOT / "coarse-cert/out"
    sectors = [load(directory / f"{tag}_e{e}.json") for e in range(4)]
    published = load(archive / f"{tag}_delta.json")
    beta = Fr(sectors[0]["beta"])
    ep, el = (sectors[0][key] for key in ("EP", "EL"))
    assert [s["e"] for s in sectors] == list(range(4))
    assert all(Fr(s["beta"]) == beta and (s["EP"], s["EL"], s["N"]) == (ep, el, N)
               for s in sectors)
    assert Fr(published["beta"]) == beta and ep == published["EP"] and N == 10
    wt = Weight("wilson", beta)
    assert 0 < wt.tau < wt.wmin
    eta = Fr(frac_hi(wt.eta))
    assert eta <= Fr("1.1e-7")
    norm_w = Fr(frac_hi(sum((k + 1)**2 * wt.c[k][1] for k in range(N + 1))**F))
    c14 = Fr(frac_hi(wt.rho[1]))**4
    m = el + 1
    z = Fr(m, m + 2 * T.E) / c14
    assert z > 1 and c14 * z < 1
    tail = z**(-m) * (1 - c14 * z)**(-2 * T.E)
    b = norm_w**4 * (sum(Fr(s["trDQ4_enum"]) for s in sectors) + tail)
    bounds = []
    cancellation = 0
    for name in ("untw", "tw"):
        rows = [s["res"][name] for s in sectors]
        lo, a = map(sum, zip(*(trace_four(row) for row in rows)))
        for row in rows:
            f, r = row["fB"], row["fR"]
            naive = ((f + r)**4 - f**4) * (1 + 1e-9)
            # Diagnostic: compare the code's subtraction with the exact polynomial
            # even for its own binary64 inputs.
            cancellation += Fr(naive) < (Fr(f) + Fr(r))**4 - Fr(f)**4
        # The float only proposes a witness. Any positive rational t is valid.
        t = Fr(float(b / a)**0.2)
        assert t > 0
        hi = (1 + t)**4 * a + (1 + 1/t)**4 * b
        bounds.append((lo * (1 - eta)**(4 * F), hi * (1 + eta)**(4 * F)))

    (z0lo, z0hi), (zklo, zkhi) = bounds
    assert z0lo > 0 and zklo > 0
    lo, hi = 1 - zkhi / z0lo, 1 - zklo / z0hi
    short_lo, short_hi = map(Fr, published["delta"])
    comb = (archive / f"{tag}_comb.txt").read_text()
    printed_delta = re.search(r"DELTA in \[([^,]+),\s*([^\]]+)\]", comb)
    assert printed_delta and tuple(map(Fr, printed_delta.groups())) == (short_lo, short_hi)
    assert short_lo <= lo <= hi <= short_hi, (tag, shown_interval(lo, hi, 15))
    print(f"{tag} (EL={el}): delta {shown_interval(lo, hi)}; "
          f"published covers re-enclosure; cancellation {cancellation}/8")
    print(f"  normalized Z0 {shown_interval(z0lo, z0hi, 12)}; "
          f"Zk {shown_interval(zklo, zkhi, 12)}")
    if beta <= Fr(3, 10):
        wlo, whi = wt.rho
        leading_lo, leading_hi = 8 * wlo**4, 8 * whi**4
        assert lo <= leading_lo <= leading_hi <= hi
        assert hi < Fr("0.0031982334")
        print(f"  8r1^4 {shown_interval(leading_lo, leading_hi, 12)} inside; "
              "below RLP3 bound 0.0031982334")
    if beta in mc:
        value, sigma, quad = mc[beta]
        gap = max(lo - value, value - hi, Fr(0))
        assert gap <= sigma
        print(f"  MC centre {'outside' if gap else 'inside'}; "
              f"distance <= {show(gap / sigma, 3, True)} sigma; quad {float(quad):.1e}")


def count_leading_sheets():
    """Enumerate mod-2 closed plaquette sets hitting the mode-1 stack oddly."""
    dims = (2, 4, 2)
    sites = list(itertools.product(*(range(d) for d in dims)))
    link = {(s, i): 3 * n + i for n, s in enumerate(sites) for i in range(3)}

    def shifted(s, i):
        p = list(s)
        p[i] = (p[i] + 1) % dims[i]
        return tuple(p)

    faces = []
    for s in sites:
        for i, j in itertools.combinations(range(3), 2):
            boundary = ((s, i), (shifted(s, i), j), (shifted(s, j), i), (s, j))
            mask = sum(1 << link[edge] for edge in boundary)
            twist = (i, j) == (0, 2) and s[0] == s[2] == 1
            faces.append((mask | (int(twist) << len(link)), s, (i, j)))

    odd_closed = []
    for size in range(1, 5):
        sheets = []
        for candidate in itertools.combinations(faces, size):
            mask = 0
            for face, _, _ in candidate:
                mask ^= face
            if mask == 1 << len(link):
                sheets.append(candidate)
        odd_closed.append(len(sheets))
    assert odd_closed == [0, 0, 0, 4]
    assert all({plane for _, _, plane in sheet} == {(0, 2)}
               and len({s[1] for _, s, _ in sheet}) == 1 for sheet in sheets)
    print(f"Independent count of odd closed plaquette sets (sizes 1–4): {odd_closed}")


def main():
    mc = mc_rows()
    count_leading_sheets()
    print("Conditional on the interval-library and componentwise DGEMM hypotheses.")
    archive = ROOT / "coarse-cert/out"
    for tag in (
        "b0.2_EP6", "b0.3_EP6", "b6129_10000_EP8", "b6667_10000_EP8",
        "b7359_10000_EP8", "b8287_10000_EP8", "b9614_10000_EP8", "b1.1709_EP10",
        "b1.3315_EP10", "b1.4360_EP10", "b1.5644_EP10",
    ):
        audit(tag, archive, mc)
    print("Fresh run:")
    audit("b7359_10000_EP8", HERE / "out", mc)


if __name__ == "__main__":
    main()
