"""Buffered tail for the SU(2) seed at L = 3 (filone T4).

The compression P of su2-beta/extended.py is enlarged by whole energy shells
of its complement, P~ = P + S, with S = the shells E in SHELLS[center].  The
entries of B on S are bounded entrywise (exact formulas where extended.py has
them, Haar Cauchy-Schwarz `unknown_bound` otherwise).  The remainder Q2 starts
at energy E2 = max(SHELLS)+2 (sector-wise) and enters only through

    Tr B^3 = Tr H~^3 + 3 Tr H~ X2 X2* + 3 Tr C2 X2* X2 + Tr C2^3,
    X2 X2* <= r^E2 D^1/2 Y D^1/2,  Y = P~ W Q2 W P~,
    Tr C2 X2* X2 <= (Tr C2^3)^(1/3) Tr X2 X2*        (Hoelder 3, 3/2),
    Tr C2^3 <= ALT moment over Q2 only.

No ||C|| and no Tr C^2 are used: the square-root of the t = 2 moment, which
pays (int W^2)^(1/2) without electric decay beyond E^2, disappears.
"""

from argparse import ArgumentParser
from fractions import Fraction
import sys
import time

import numpy as np

sys.path.insert(0, ".")
import certify as t_interval  # noqa: E402
import extended as ext  # noqa: E402
from extended import (Arithmetic, Spatial, State, roots, abs_matrix, upper,  # noqa: E402
                      lower, logs, sqrt, endpoint, moment_tail, small_geometry,
                      complement_shell)
from shells import shell_counts  # noqa: E402

SHELLS = {0: (8, 10), 1: (7, 9), 2: (7, 9), 3: (6, 8)}
EXACT = False
CHARGED_ROWS = (7,)


def use_exact():
    """Every Spatial built from now on evaluates strand pairs exactly."""
    global EXACT
    import strand_states
    EXACT = True
    init = ext.Spatial.__init__

    def patched(self, *args, **kwargs):
        init(self, *args, **kwargs)
        strand_states.install(self)
    ext.Spatial.__init__ = patched


def fmin(*xs):
    return min(xs, key=lambda x: endpoint(x, "hi"))


def buffered_blocks(lat, chosen, shells):
    blocks, extra = [], []
    for center in range(4):
        block = [s for s in chosen if s.center == center]
        add = []
        for e in shells[center]:
            add += complement_shell(lat, tuple(chosen), center, e)
        blocks.append((block, add))
        extra += add
    return blocks, extra


def entry_matrix(spatial, states, ar):
    """Entrywise bound |W_ab| (double: value + radius, interval: upper)."""
    W, E = spatial.matrix(states)
    if ar.rigorous:
        return abs_matrix(W, ar), W
    return np.abs(W) + E, W


def scan(beta, rigorous, cutoff, shells, timing=False):
    ar = Arithmetic(rigorous)
    if rigorous:
        ext.check_ratio_powers(beta, ar)
    lat, chosen, totals, groups_p, minima = small_geometry(cutoff, "loops")
    blocks, extra = buffered_blocks(lat, chosen, shells)
    _, groups = shell_counts(lat, cutoff, chosen+extra)
    eps = ar.eta(beta)
    r = ar.r(1, beta)
    spatial = Spatial(lat, beta, ar)
    second = Spatial(lat, 2*beta, ar)
    scale = (ar.c0(2*beta)/ar.c0(beta)**2*(1+eps)**2/(1-ar.eta(2*beta)))**lat.area
    c3, rem3 = moment_tail(lat, beta, ar, totals, groups, 3)
    tr_hi = ar.I(0)
    out = {}
    correction = ar.I(0)
    for center in range(4):
        block, add = blocks[center]
        states = block+add
        t0 = time.time()
        Wabs, Wsigned = entry_matrix(spatial, states, ar)
        D = roots(states, beta, ar)
        Habs = t_interval.sandwich(Wabs, D)
        tr3 = t_interval.trace_power(Habs, 3)
        tr_hi += tr3
        # Y on the P block: V_P = P W^2 P - (P W P)^2 bounds P W Q2 W P.
        k = len(block)
        e2 = max(shells[center])+2
        dstar = r**e2
        ydiag = []
        if k:
            M2, E2 = second.matrix(block)
            W2 = M2*scale
            Wp = Wsigned[:k, :k]
            V = W2 - Wp @ Wp
            if rigorous:
                Vabs = abs_matrix(V, ar)
            else:
                Ep = Wabs[:k, :k] - np.abs(Wp)
                Vabs = np.abs(V) + E2*scale + np.abs(Wp) @ Ep + Ep @ np.abs(Wp) + Ep @ Ep
            Yp = t_interval.sandwich(Vabs, D[:k])
            ydiag += [Yp[i, i] for i in range(k)]
        for s in add:
            w2 = second.pair(s, s)
            w2 = upper(w2) if rigorous else (w2[1] if isinstance(w2, tuple) else w2)
            d = roots([s], beta, ar)[0]
            ydiag.append(d*d*w2*scale)
        ydiag = np.array(ydiag, dtype=object if rigorous else float)
        root = np.array([sqrt(y) for y in ydiag], dtype=ydiag.dtype)
        # Tr(H~ Y): exact Loewner form on P x P, Cauchy-Schwarz elsewhere.
        mixed = root[:, None]*root[None, :]
        if k:
            mixed[:k, :k] = Yp
        trHY = np.sum(Habs*mixed)
        trY = sum(ydiag)
        leak_h = dstar*trHY
        leak = dstar*trY
        cube = c3[center]+rem3
        cube_root = cube_upper_root(cube) if rigorous else cube**(1/3)
        corr = 3*leak_h + 3*cube_root*leak + cube
        correction += corr
        out[f"dim_{center}"] = len(states)
        out[f"trH3_{center}"] = tr3
        out[f"leak_h_{center}"] = leak_h
        out[f"leak_{center}"] = leak
        out[f"C3_{center}"] = cube
        out[f"corr_{center}"] = corr
        if timing:
            print(f"  center {center}: {len(states)} states, {time.time()-t0:.1f}s", flush=True)
    zhi = upper((tr_hi+correction)/(1-eps)**27)
    large = __import__("double6").doubled_lower(beta, ar, 4)
    delta_hi = upper(8*logs(zhi)-large)
    out.update(delta_hi=delta_hi, finite_hi=tr_hi, correction=correction,
               small_hi=logs(zhi), large_lo=lower(large))
    if rigorous:
        for key, threshold in [("symmetric", -(ar.I(Fraction(97, 98)).log())),
                               ("asym_031", ar.I(Fraction(31, 1000))),
                               ("asym_050", ar.I(Fraction(1, 20)))]:
            out["margin_"+key] = threshold-delta_hi
    return out


def cube_upper_root(x):
    # Rational upper bound of x^(1/3) checked by cubing.
    hi = Fraction(x.hi, t_interval.S)
    guess = Fraction(float(hi)**(1/3)).limit_denominator(10**15)*Fraction(1000001, 1000000)
    assert guess**3 >= hi
    return t_interval.I(guess)


def validate_options(args, shells, rows):
    """Reject option sets for which the remainder energies e2 = max(shells)+2 are unsound.

    For each centre every non-empty complement shell with energy <= max(list)
    must be in the list (no holes), lists must be non-empty and duplicate free,
    and the rows lists obey the same rule (centre 0: --rows, centres 1,2: --charged-rows)."""
    lat, chosen, *_ = small_geometry(args.cutoff, "loops")

    def check(name, energies, center):
        assert energies, f"{name}: empty list"
        assert len(set(energies)) == len(energies), f"{name}: duplicates {energies}"
        for e in range(1, max(energies)):
            if e not in energies and complement_shell(lat, tuple(chosen), center, e):
                raise SystemExit(f"{name}: hole, non-empty shell E={e} missing (centre {center})")
        for e in energies:
            if not complement_shell(lat, tuple(chosen), center, e):
                print(f"warning: {name}: shell E={e} empty at centre {center}", flush=True)

    assert len(shells) == 4, "--shells needs 4 slash-separated lists"
    for c in range(4):
        check(f"shells[{c}]", shells[c], c)
    if rows:
        check("rows", rows, 0)
    ch = tuple(int(x) for x in args.charged_rows.split(",") if x)
    check("charged-rows", ch, 1)
    check("charged-rows", ch, 2)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--beta", nargs="+", default=["1.5", "1.6", "1.75", "2"])
    parser.add_argument("--interval", action="store_true")
    parser.add_argument("--cutoff", type=int, default=14)
    parser.add_argument("--shells", default="8,10/7,9/7,9/6,8")
    parser.add_argument("--mode", choices=["buffer", "hybrid"], default="hybrid")
    parser.add_argument("--rows", default="8")
    parser.add_argument("--exact", action="store_true", help="strand engine for strand pairs")
    parser.add_argument("--charged-rows", default="7")
    parser.add_argument("--processes", type=int, choices=range(1, 17), default=8)
    args = parser.parse_args()
    global PROCESSES
    PROCESSES = args.processes
    shells = {c: tuple(int(x) for x in part.split(",") if x)
              for c, part in enumerate(args.shells.split("/"))}
    rows = tuple(int(x) for x in args.rows.split(",") if x)
    validate_options(args, shells, rows)
    if args.interval:
        t_interval.check_electric_kernel()
    if args.exact:
        use_exact()
    global CHARGED_ROWS
    CHARGED_ROWS = tuple(int(x) for x in args.charged_rows.split(","))
    print("shells", shells, "cutoff", args.cutoff, flush=True)
    for value in args.beta:
        beta = Fraction(value) if args.interval else float(value)
        t = time.time()
        res = (hybrid(beta, args.interval, args.cutoff, shells, row_shells=rows) if args.mode == "hybrid"
               else scan(beta, args.interval, args.cutoff, shells, timing=True))
        print(f"beta={value}, arithmetic={'interval' if args.interval else 'double'}, "
              f"{time.time()-t:.0f}s", flush=True)
        for key, v in res.items():
            if isinstance(v, int):
                print(key, v)
            else:
                print(key, ' '.join(v.fmt()) if args.interval else f"{v:.10g}", flush=True)
        if args.interval:
            hi = Fraction(res["delta_hi"].hi, t_interval.S)
            up7 = -((-hi*10**7)//1)
            print(f"RIGOROUS delta_hi <= {float(up7/10**7):.7f} (upper bound rounded UP to 7 places; "
                  f"exact interval upper above)", flush=True)



# ---------------------------------------------------------------------------
# Hybrid: X and H from su2-beta (vacuum shells 8, 10), C = QBQ split as
# Q = Q1 (explicit shells) + Q2 (E >= E2), no ||C|| and no Tr C^2.
# ---------------------------------------------------------------------------

def c_cube(lat, chosen, center, shells, spatial, second, scale, beta, ar, c3, rem3):
    """Upper bound of Tr C^3 for C = Q B Q in one centre sector."""
    q1 = []
    for e in shells:
        q1 += complement_shell(lat, tuple(chosen), center, e)
    e2 = max(shells)+2
    dstar = ar.r(1, beta)**e2
    tail3 = c3[center]+rem3
    if not q1:
        return tail3, dict(c11=ar.I(0), c12=ar.I(0), c22=tail3)
    Wabs, _ = entry_matrix(spatial, q1, ar)
    D = roots(q1, beta, ar)
    C11 = t_interval.sandwich(Wabs, D)
    zdiag = []
    for s, d in zip(q1, D):
        w2 = second.pair(s, s)
        w2 = upper(w2) if ar.rigorous else (w2[1] if isinstance(w2, tuple) else w2)
        zdiag.append(dstar*d*d*w2*scale)
    zdiag = np.array(zdiag, dtype=object if ar.rigorous else float)
    root = np.array([sqrt(z) for z in zdiag], dtype=zdiag.dtype)
    c11 = t_interval.trace_power(C11, 3)
    mixed = np.sum(C11*(root[:, None]*root[None, :]))
    tr12 = sum(zdiag)
    root3 = cube_upper_root(tail3) if ar.rigorous else tail3**(1/3)
    total = c11 + 3*mixed + 3*root3*tr12 + tail3
    return total, dict(c11=c11, c12=3*mixed+3*root3*tr12, c22=tail3)


def prefill_all(beta, ar, shells, row_shells):
    """Parallel evaluation of all strand pairs that the bound will request."""
    import strand_states
    lat, chosen, *_ = small_geometry(12, "loops")
    for b in (beta, 2*beta):
        spatial = Spatial(lat, b, ar)
        pairs = []
        for c in range(4):
            block = [s for s in chosen if s.center == c]
            extra = []
            for e in set(shells[c]) | set(row_shells if c == 0 else CHARGED_ROWS if c < 3 else ()):
                extra += complement_shell(lat, tuple(chosen), c, e)
            if b == beta:
                states = block+extra
                pairs += [(x, y) for i, x in enumerate(states) for y in states[:i+1]]
            else:
                pairs += [(x, y) for i, x in enumerate(block) for y in block[:i+1]]
                pairs += [(x, x) for x in extra]
        strand_states.prefill(spatial, pairs, PROCESSES)


PROCESSES = 12


def hybrid(beta, rigorous, cutoff, shells, vac_shells=(8, 10), row_shells=(8,)):
    ext.VAC_SHELLS = tuple(vac_shells)
    ext.LARGE_K = 4
    ar = Arithmetic(rigorous)
    if EXACT:
        t0 = time.time()
        prefill_all(beta, ar, shells, row_shells)
        print(f"  prefill {time.time()-t0:.0f}s", flush=True)
    base = ext.scan(beta, rigorous, 12, "loops", True)
    lat, chosen, totals, _, _ = small_geometry(cutoff, "loops")
    q1 = []
    for c in range(4):
        for e in shells[c]:
            q1 += complement_shell(lat, tuple(chosen), c, e)
    _, groups = shell_counts(lat, cutoff, chosen+q1)
    c3, rem3 = moment_tail(lat, beta, ar, totals, groups, 3)
    spatial = Spatial(lat, beta, ar)
    second = Spatial(lat, 2*beta, ar)
    eps = ar.eta(beta)
    scale = (ar.c0(2*beta)/ar.c0(beta)**2*(1+eps)**2/(1-ar.eta(2*beta)))**lat.area
    correction = ar.I(0)
    out = {}
    for c in range(4):
        cube, parts = c_cube(lat, chosen, c, shells[c], spatial, second, scale, beta, ar, c3, rem3)
        root3 = cube_upper_root(cube) if rigorous else cube**(1/3)
        leak0 = base.get(f"leak_{c}", ar.I(0))
        leak1 = base.get(f"leak_h_{c}", ar.I(0))
        l0 = l1 = None
        if c == 0 and row_shells:
            l0, l1 = neutral_rows(beta, ar, lat, chosen, row_shells)
        elif c in (1, 2):
            l0, l1 = charged_rows(beta, ar, lat, chosen, c, CHARGED_ROWS)
        if l0 is not None:
            out[f"leak_{c}_rows"], out[f"leak_h_{c}_rows"] = l0, l1
            out[f"leak_{c}_old"], out[f"leak_h_{c}_old"] = leak0, leak1
            leak0, leak1 = fmin(leak0, l0), fmin(leak1, l1)
        corr = 3*leak1 + 3*root3*leak0 + cube
        correction += corr
        out[f"C3_{c}"] = cube
        for k, v in parts.items():
            out[f"{k}_{c}"] = v
        out[f"corr_{c}"] = corr
    tr_hi = base["finite_hi"]
    zhi = upper((tr_hi+correction)/(1-eps)**27)
    large = base["large_lo"]
    delta_hi = upper(8*logs(zhi)-large)
    out.update(delta_hi=delta_hi, delta_hi_old=base["delta_hi"], delta_lo=base["delta_lo"],
               finite_hi=tr_hi, correction=correction, correction_old=base["correction"],
               small_hi=logs(zhi), large_lo=large)
    if rigorous:
        for key, threshold in [("symmetric", -(ar.I(Fraction(97, 98)).log())),
                               ("asym_031", ar.I(Fraction(31, 1000))),
                               ("asym_050", ar.I(Fraction(1, 20)))]:
            out["margin_"+key] = threshold-delta_hi
    return out



def magnitude(spatial, a, b):
    """|W_ab|: exact (strand engine) when both are strand states, else Cauchy-Schwarz."""
    if EXACT and not a.abstract and not b.abstract:
        v = spatial.pair(a, b)
        return v.abs_upper() if spatial.ar.rigorous else abs(v)
    return upper(spatial.allowed_marginal(a.labels, b.labels, spatial.product_norm(a, b),
                                          omit_constant=True))


def charged_rows(beta, ar, lat, chosen, center, row_shells):
    """Tr X X* and Tr H X X* with explicit shells for a charged sector."""
    rigorous = ar.rigorous
    spatial = Spatial(lat, beta, ar)
    second = Spatial(lat, 2*beta, ar)
    eps = ar.eta(beta)
    r = ar.r(1, beta)
    scale = (ar.c0(2*beta)/ar.c0(beta)**2*(1+eps)**2/(1-ar.eta(2*beta)))**lat.area
    block = [s for s in chosen if s.center == center]
    W, E = spatial.matrix(block)
    M2, E2 = second.matrix(block)
    D = roots(block, beta, ar)
    H = t_interval.sandwich(W, D)
    H_hi = abs_matrix(H, ar) + t_interval.sandwich(E, D) if not rigorous else abs_matrix(H, ar)
    V = t_interval.sandwich(M2*scale - W @ W, D)
    if not rigorous:
        radius = E2*scale + np.abs(W)@E + E@np.abs(W) + E@E
        V_abs = np.abs(V) + t_interval.sandwich(radius, D)
    else:
        V_abs = abs_matrix(V, ar)
    shell = []
    for e in row_shells:
        shell += complement_shell(lat, tuple(chosen), center, e)
    mag = np.array([[magnitude(spatial, a, b) for b in shell] for a in block],
                   dtype=object if rigorous else float)
    X1 = D[:, None]*mag*roots(shell, beta, ar)[None, :]
    Y = X1 @ X1.T + V_abs*ar.r(1, beta)**(max(row_shells)+2)
    return upper(t_interval.trace(Y)), upper(np.sum(H_hi*Y))


def neutral_rows(beta, ar, lat, chosen, row_shells):
    """Leak of the neutral sector with explicit shells also for non-vacuum rows.

    Y = X X* is positive.  Y_00 <= u (su2-beta vacuum shells), Y_rest <=
    X1 X1* + r^E2 (D^1/2 V D^1/2)_rest (Loewner on the principal block), and
    |Y_a0| <= sqrt(u Y_aa).  X1 are the Cauchy-Schwarz entries to the shells."""
    rigorous = ar.rigorous
    spatial = Spatial(lat, beta, ar)
    second = Spatial(lat, 2*beta, ar)
    eps = ar.eta(beta)
    r = ar.r(1, beta)
    scale = (ar.c0(2*beta)/ar.c0(beta)**2*(1+eps)**2/(1-ar.eta(2*beta)))**lat.area
    block = [s for s in chosen if s.center == 0]
    W, E = spatial.matrix(block)
    M2, E2 = second.matrix(block)
    D = roots(block, beta, ar)
    H = t_interval.sandwich(W, D)
    H_hi = abs_matrix(H, ar) + t_interval.sandwich(E, D) if not rigorous else abs_matrix(H, ar)
    V = t_interval.sandwich(M2*scale - W @ W, D)
    if not rigorous:
        radius = E2*scale + np.abs(W)@E + E@np.abs(W) + E@E
        V_abs = np.abs(V) + t_interval.sandwich(radius, D)
    else:
        V_abs = abs_matrix(V, ar)
    u = ext.vacuum_shell_bound(spatial, chosen, beta, r, ar, V_abs[0, 0])
    shell = []
    for e in row_shells:
        shell += complement_shell(lat, tuple(chosen), 0, e)
    rest = block[1:]
    mag = np.array([[magnitude(spatial, a, b) for b in shell] for a in rest],
                   dtype=object if rigorous else float)
    X1 = D[1:, None]*mag*roots(shell, beta, ar)[None, :]
    e2 = max(row_shells)+2
    Yrest = X1 @ X1.T + V_abs[1:, 1:]*r**e2
    ydiag = np.array([Yrest[i, i] for i in range(len(rest))], dtype=Yrest.dtype)
    leak0 = upper(u + sum(ydiag))
    cross = sum(H_hi[0, i+1]*sqrt(u*ydiag[i]) for i in range(len(rest)))
    leak1 = upper(H_hi[0, 0]*u + 2*cross + np.sum(H_hi[1:, 1:]*Yrest))
    return leak0, leak1


if __name__ == "__main__":
    main()
