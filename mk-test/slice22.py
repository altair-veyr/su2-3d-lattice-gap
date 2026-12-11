"""mk-test: rigorous sector traces S2(e) = Tr(P_e T^2) on the 2x2 slice for a GENERAL plaquette
weight with nonnegative character coefficients, hence rigorous enclosures of
    u_{2^3}(w; z) = (1 - Z[z]/Z)/2 = Tr(P_odd T^2)/Tr(T^2)
on the periodic 2x2x2 torus (electric twist w.r.t. the time axis; P_odd = odd winding parity
across cut 1, i.e. sectors e in {1, 3}).

Adapted from seed-reimpl/twobytwo.py (read-only import of its modules: lattice, spinnet,
amplitudes, su2exact, ivl, bessel; amplitudes.single/product are used only for GLOBAL integrals
on the full periodic 2x2 torus, as validated in review-insertion/).

Weights (c_0 = 1, w = sum_n (n+1) c_n chi_n, n = 2j):
  wilson B : c_n = r_n(B) = I_{n+1}(B)/I_1(B)                 (w = e^{B tr U/2}/c0(B))
  coarse b : c_n = r_n(2b)^3                                   (w = (f_b^2/int f_b^2)^{*3})
Inequalities (all proved in README section 3, or in seed-reimpl README 2.3-2.4):
  * c_n <= c_1^n for n >= 1 (checked explicitly for small n, then I_{n+1}/I_n <= (B/2)/(n+1)).
  * (1-eta) w_N <= w <= (1+eta) w_N pointwise, eta = tau/(w_min - tau), tau >= sup|w - w_N|;
    coarse: w_min >= min g = e^{-2b}/c0(2b) since w = g*(g*g) and int g*g = 1.
  * S2(T_N) = block(P x P) + 2 (P x Q) + (Q x Q),
      (P x Q) <= alpha sum_{s in P} d_s (<s|W_N^2|s> - sum_{t in P} <s|W_N|t>^2),
      (Q x Q) = Tr(D_Q W D_Q W) <= Tr(D_Q^2 W^2) = sum_{s in Q} d_s^2 <s|W_N^2|s>   (Cauchy-Schwarz HS)
              <= sum_{s in Q1} d_s^2 <s|W_N^2|s>  [exact diagonal, EP < E <= E1]
                 + |W_N|^2 [ sum_{E1 < E <= EL} mult * prod c^2  +  Chernoff tail E > EL ].
  * S2(T) in [(1-eta)^{2F} S2(T_N)_lo, (1+eta)^{2F} S2(T_N)_hi], F = 4.
  mixed (alpha in [0,1], kind coarse): c_n -> alpha c_n (n >= 1), the curve c(alpha) = alpha c^U;
    the rate c_n <= rho^n uses rho = c_1 of the unmixed weight; w_min >= (1-alpha) + alpha min g.
usage: slice22.py OUT.json kind beta [EP=8] [E1=8] [EL=24]   (env ALPHA=p/q for the mixed weight)
"""
import sys, os, json, time, math
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.join(os.path.dirname(HERE), 'seed-reimpl')
sys.path.insert(0, SEED)
from lattice import Torus                                     # noqa: E402
from spinnet import enumerate_states, enumerate_labels, vertex_options   # noqa: E402
from amplitudes import single, Multiplier, product           # noqa: E402
from bessel import r_ratio, wilson_min, c0                   # noqa: E402
from su2exact import sd_interval, adm                        # noqa: E402
from ivl import I, isum, frac_hi, frac_lo, up, dn            # noqa: E402

N = int(os.environ.get('NCUT', 10))
T = Torus(2, 2)
F = T.F


def log(*a):
    print(*a, flush=True)


def sq(x):
    if x.lo >= 0:
        return x * x
    if x.hi <= 0:
        return (-x) * (-x)
    m = max(-x.lo, x.hi)
    return I(0.0, (I(m) * I(m)).hi)


class Weight:
    """Exact rational enclosures of the character coefficients c_n and the constants."""

    def __init__(self, kind, beta, nmax=80, alpha=Fraction(1)):
        self.kind, self.beta = kind, Fraction(beta)
        self.alpha = Fraction(alpha)
        assert kind in ('wilson', 'coarse') and 0 <= self.alpha <= 1
        assert kind == 'coarse' or self.alpha == 1
        B = self.beta if kind == 'wilson' else 2 * self.beta
        self.B = B
        p = 1 if kind == 'wilson' else 3
        self.p = p
        self.c = [tuple(x ** p for x in r_ratio(n, B)) for n in range(nmax + 1)]   # (lo, hi)
        # rate rho with c_n <= rho^n (n >= 1): rho = c_1 of the unmixed weight (alpha c_n <= c_n)
        self.rho = self.c[1]
        a_ = self.alpha
        self.c = [self.c[0]] + [(a_ * lo, a_ * hi) for lo, hi in self.c[1:]]
        # --- c_n <= c_1^n: r_n <= r_1^n explicitly up to n0, then ratio bound (B/2)/(n+1) <= r_1
        r1lo = r_ratio(1, B)[0]
        n0 = 1
        while Fraction(B, 2) / (n0 + 2) > r1lo:
            n0 += 1
        for n in range(2, n0 + 1):
            assert r_ratio(n, B)[1] <= r1lo ** n, ('r_n <= r_1^n fails', n)
        self.n0 = n0
        # --- tau >= sum_{n>N} (n+1)^2 c_n  (|chi_n| <= n+1)
        M = nmax - 2
        tot = sum((n + 1) ** 2 * self.c[n][1] for n in range(N + 1, M + 1))
        q = (Fraction(B, 2) / (M + 2)) ** p * Fraction((M + 3) ** 2, (M + 2) ** 2)
        assert q < Fraction(1, 2)
        self.tau = tot + (M + 2) ** 2 * self.c[M + 1][1] / (1 - q)
        # --- w_min (mixed weight (1-alpha) + alpha w^U >= (1-alpha) + alpha min g)
        self.wmin = (1 - a_) + a_ * wilson_min(B)   # wilson: exact min; coarse: min of the factor g
        self.eta = self.tau / (self.wmin - self.tau)
        assert 0 < self.eta < Fraction(1, 1000)

    def I(self, n):
        lo, hi = self.c[n]
        return I(frac_lo(Fraction(lo)), frac_hi(Fraction(hi)))


def compute(wt, EP=8, E1=8, EL=24, sectors=(0, 1, 2, 3), cache=None):
    t0 = time.time()
    r = [wt.I(n) for n in range(2 * N + 30)]
    c1 = I(frac_lo(Fraction(wt.rho[0])), frac_hi(Fraction(wt.rho[1])))   # rate: c_n <= c1^n
    a = [(k + 1) * r[k] for k in range(N + 1)]
    cc = [isum([a[k] * a[l] for k in range(N + 1) for l in range(N + 1) if adm(k, l, n)])
          for n in range(2 * N + 1)]
    W1 = Multiplier(a, 'W_N')
    W2 = Multiplier(cc, 'W_N^2')
    eta_hi = frac_hi(wt.eta)
    sup_wN = up(math.fsum((k + 1) * a[k].hi for k in range(N + 1)))
    normW = I(sup_wN) ** F
    log(f'weight {wt.kind} beta={wt.beta} alpha={wt.alpha} (B={wt.B}, power {wt.p}) N={N} rate c1 in {c1.fmt(9)} '
        f'eta<= {eta_hi:.3e} sup|W_N|<= {normW.hi:.6g} n0={wt.n0} EP={EP} E1={E1} EL={EL}')
    memo1, memo2 = {}, {}

    def E(psi, Fm, memo):
        if psi not in memo:
            memo[psi] = single(T, psi, Fm)
        return memo[psi]

    def entry(s, t, Fm, memo):
        acc0 = []
        for J, xs, kap in product(T, s, t):
            ev, od = E((J, xs), Fm, memo)
            acc0.append(I(*sd_interval(kap)) * (ev + od))
        return isum(acc0)

    def dval(lab):
        v = I(1.0)
        for n in lab:
            v = v * r[n]
        return v

    # Chernoff parameter: minimize Gz^E z^-(EL+1), Gz = (1 - c1^2 z)^-2, over a rational grid
    c1sq = (c1 * c1).hi
    best = None
    for k in range(101, 2000):
        z = Fraction(k, 100)
        qz = float(z) * c1sq
        if qz >= 0.999:
            break
        val = T.E * (-2 * math.log1p(-qz)) - (EL + 1) * math.log(float(z))
        if best is None or val < best[0]:
            best = (val, z)
    z = best[1]
    out = {}
    for e in sectors:
        st = enumerate_states(T, EP, sector=e)
        n = len(st)
        d = [dval(s[0]) for s in st]
        M = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                M[i][j] = M[j][i] = entry(st[i], st[j], W1, memo1)
        diag2 = [entry(s, s, W2, memo2) for s in st]
        # alpha: max d outside the block (E >= EP+2); E >= EP+4 bounded by c1^(EP+4)
        cand = [c1 ** (EP + 4)]
        for lab in enumerate_labels(T, EP + 2, Emin=EP + 2):
            if T.sector(lab) == e:
                cand.append(dval(lab))
        alpha = I(max(x.lo for x in cand), max(x.hi for x in cand))
        # Q1: exact diagonal of W_N^2 for EP < E <= E1
        q1 = []
        if E1 > EP:
            for s in enumerate_states(T, E1, sector=e, Emin=EP + 2):
                dd = dval(s[0])
                q1.append(dd * dd * entry(s, s, W2, memo2))
        Q1 = isum(q1)
        # Q2: Hoelder for E1 < E <= EL, Chernoff beyond EL
        trD2 = []
        for lab in enumerate_labels(T, EL, Emin=E1 + 2):
            if T.sector(lab) != e:
                continue
            mult = 1
            for v_ in range(T.V):
                mult *= len(vertex_options(*(lab[l] for l in T.legs[v_])))
            w = I(float(mult))
            for q in lab:
                w = w * r[q] * r[q]
            trD2.append(w)
        qz = c1 * c1 * I(z)
        assert qz.hi < 1
        Gz = 1 / ((1 - qz) * (1 - qz))
        chern = Gz ** T.E * I(Fraction(1, z ** (EL + 1)) if True else 0)
        trDQ2 = isum(trD2) + I(0.0, chern.hi)
        Q2 = normW * normW * trDQ2
        block = isum(d[i] * d[j] * sq(M[i][j]) for i in range(n) for j in range(n))
        rows = [isum(sq(M[i][j]) for j in range(n)) for i in range(n)]
        mid = isum(d[i] * I(0.0, max(0.0, (diag2[i] - rows[i]).hi)) for i in range(n))
        PQ = 2 * alpha * mid
        S2N = I(block.lo, (block + PQ + I(0.0, Q1.hi) + I(0.0, Q2.hi)).hi)
        cN, cm = I(1.0) + I(0.0, eta_hi), I(1.0) - I(0.0, eta_hi)
        S2 = I(dn(S2N.lo * (cm ** (2 * F)).lo), up(S2N.hi * (cN ** (2 * F)).hi))
        out[e] = dict(n=n, S2=[S2.lo, S2.hi], block=[block.lo, block.hi], PQ=PQ.hi, Q1=Q1.hi,
                      Q2=Q2.hi, alpha=alpha.hi, trDQ2=trDQ2.hi, z=str(z), chern=chern.hi)
        log(f' sector {e}: {n} states  S2 in {S2.fmt(12)}  block {block.mid():.12f}  PQ {PQ.hi:.2e}  '
            f'Q1 {Q1.hi:.2e}  Q2 {Q2.hi:.2e} (alpha {alpha.hi:.2e}, Chernoff z={float(z)} {chern.hi:.1e})'
            f'  [{time.time() - t0:.0f}s]')
    return out, dict(eta_hi=eta_hi, normW=normW.hi)


def u_bounds(S):
    """u = (S1 + S3)/(S0 + S1 + S2 + S3) with outward rounding in exact rationals."""
    Q = Fraction
    lo = {e: Q(S[e]['S2'][0]) for e in S}
    hi = {e: Q(S[e]['S2'][1]) for e in S}
    Olo, Ohi = lo[1] + lo[3], hi[1] + hi[3]
    Elo, Ehi = lo[0] + lo[2], hi[0] + hi[2]
    ulo = Olo / (Olo + Ehi)
    uhi = Ohi / (Ohi + Elo)
    return frac_lo(ulo), frac_hi(uhi)


def main():
    outp, kind, beta = sys.argv[1], sys.argv[2], Fraction(sys.argv[3])
    EP = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    E1 = int(sys.argv[5]) if len(sys.argv) > 5 else EP
    EL = int(sys.argv[6]) if len(sys.argv) > 6 else 24
    t0 = time.time()
    wt = Weight(kind, beta, alpha=Fraction(os.environ.get('ALPHA', '1')))
    S, info = compute(wt, EP, E1, EL)
    ulo, uhi = u_bounds(S)
    log(f'u_2^3({kind}, beta={beta}) in [{ulo:.9f}, {uhi:.9f}]   ({time.time() - t0:.0f}s)')
    rec = dict(kind=kind, beta=str(beta), alpha=str(wt.alpha), N=N, EP=EP, E1=E1, EL=EL, info=info,
               sectors={str(e): v for e, v in S.items()}, u=[ulo, uhi], time_s=time.time() - t0)
    with open(outp, 'w') as fh:
        json.dump(rec, fh, indent=1)


if __name__ == '__main__':
    main()
