#!/usr/bin/env python3
"""sa-bridge-routes/routes2.py -- SECTION 2 bookkeeping [N]/[S]; reads only ../coverage-map/map5_deltas.json. 1 thread, < 1 s.
 G. the G3/G4 offset by l_m bin, by n, by geometry; effect on the budget of W
 H. P3-delta in measured variables: budget on W for delta_SA-bound < 1/160, given Delta0
 I. area-growth constant (3q^2-3q+1) and the majorant/tail constants of Lemma R1.b
"""
import json, math, os
here = os.path.dirname(os.path.abspath(__file__))
D = {eval(k): v for k, v in json.load(open(os.path.join(here, '..', 'coverage-map', 'map5_deltas.json'))).items()}
nl = lambda x: -math.log(1.0 - x)
lm = lambda n, b: 3.972 * n / b * (1 + 0.9 / b)
def wmean(keys):
    w = sum(1 / D[k]['e'] ** 2 for k in keys)
    m = sum(D[k]['d'] / D[k]['e'] ** 2 for k in keys) / w
    chi2 = sum(((D[k]['d'] - m) / D[k]['e']) ** 2 for k in keys)
    return m, 1 / math.sqrt(w), chi2, len(keys)
print("== G. offset of G3, G4 ==")
allk = [k for k in D if k[2] in ('G3', 'G4') and k[0] >= 4]
def show(name, keys):
    if keys:
        m, e, c, n = wmean(keys); print(f" {name:28s} n_pts = {n:2d}  mean = {m:+.5f} +- {e:.5f}  ({m/e:+.1f} sigma)  chi2 about the mean = {c:5.1f}")
show("all", allk)
for g in ('G3', 'G4'): show(g, [k for k in allk if k[2] == g])
for n in (4, 6, 8): show(f"n = {n}", [k for k in allk if k[0] == n])
for lo, hi in ((5.5, 7.5), (7.5, 8.5), (8.5, 11.5)):
    show(f"l_m in ({lo}, {hi})", [k for k in allk if lo < lm(k[0], k[1]) < hi])
show("l_m >= 9 only", [k for k in allk if lm(k[0], k[1]) > 8.5])
m, e, _, _ = wmean(allk)
for name, x in (("mean", m), ("mean + 2 sigma", m + 2 * e), ("mean + 3 sigma", m + 3 * e)):
    floor = 4 * nl(x / 2) + 2 * nl(x)       # G3 enters 4 nl((d2+d3)/2), G4 enters 2 nl(d4) (D3 <= 4 d4)
    print(f" if G3 = G4 = {x:.5f} ({name}) at every size: floor of W = {floor:.5f} = {100*floor/0.04556:.0f} % of the budget 0.04556")

print("\n== H. P3-delta in measured variables ==")
def dsa(x):
    s, d = 0.0, x
    for j in range(60): s += d / 8 ** (j + 1); d = min(16 * d * d, d)
    return s
lo, hi = 0.0, 0.05
for _ in range(80):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if dsa(mid) < 1 / 160 else (lo, mid)
print(f" Delta* (delta_SA-bound = 1/160) = {lo:.6f}")
for d0 in (0.004, 0.0008):
    print(f"  with Delta0 <= {d0}:  W <= {lo - d0:.5f}")
print(" simplest sufficient form in twist variables (all D_i <= 4 delta_max): 14 nl(delta_max) <= W-budget:")
for d0 in (0.004, 0.0008):
    wb = lo - d0; print(f"  Delta0 <= {d0}: delta_max <= {1 - math.exp(-wb/14):.5f}")

print("\n== I. constants of Lemma A / R1.b ==")
for L in (3, 13):
    print(f" L = {L}: 3L^2-3L+1 = {3*L*L-3*L+1};  (L-1)^3 = {(L-1)**3};  L^3-(3L^2-3L+1) = {L**3-(3*L*L-3*L+1)} (= (L-1)^3)")
    B = 1.0
    for S in (1, 2, 3, 5):
        print(f"   tail after S = {S}:  2 * sum_(s>S) 3 L^(1-s) / (L-1)^3 * B = {2*3*L**(1-S)/((L-1)**4):.3e} * B")

print("\n== J. sanity check of the area-growth argument (Lemma A) in its 2D form, on the 2D Ising torus [N, double] ==")
print(" 2D analogue proved by the same steps: delta(qN,qN) <= (2q-1) delta(N,N);  also D_q >= 0 and delta >= 0")
def logZ(m, n, K):                      # periodic m x n Ising torus: Kaufman's exact formula (validated below by enumeration)
    c = math.cosh(2 * K) / math.tanh(2 * K)
    def gam(l):
        if l % (2 * n) == 0: return 2 * K + math.log(math.tanh(K))      # gamma_0 (sign matters below T_c)
        return math.acosh(c - math.cos(math.pi * l / n))
    p1 = p2 = p3 = p4 = 1.0
    for k in range(1, n + 1):
        go, ge = gam(2 * k - 1), gam(2 * k)
        p1 *= 2 * math.cosh(m * go / 2); p2 *= 2 * math.sinh(m * go / 2)
        p3 *= 2 * math.cosh(m * ge / 2); p4 *= 2 * math.sinh(m * ge / 2)
    return 0.5 * m * n * math.log(2 * math.sinh(2 * K)) + math.log(0.5 * (p1 + p2 + p3 + p4))
def logZ_enum(m, n, K):
    tot = 0.0
    for s in range(2 ** (m * n)):
        sp = [1 - 2 * ((s >> i) & 1) for i in range(m * n)]
        E = sum(sp[i * n + j] * (sp[i * n + (j + 1) % n] + sp[((i + 1) % m) * n + j]) for i in range(m) for j in range(n))
        tot += math.exp(K * E)
    return math.log(tot)
for (m, n, K) in ((2, 2, 0.3), (2, 3, 0.7), (3, 3, 0.44), (3, 4, 0.2), (4, 4, 0.6)):
    print(f" validation {m}x{n}, K = {K}: Kaufman - enumeration = {logZ(m, n, K) - logZ_enum(m, n, K):+.2e}")
def pressure(K, M=20000):               # Onsager, midpoint rule
    k = 2 * math.sinh(2 * K) / math.cosh(2 * K) ** 2
    s = sum(math.log(0.5 * (1 + math.sqrt(max(1 - (k * math.sin(math.pi * (i + 0.5) / M)) ** 2, 0.0)))) for i in range(M))
    return math.log(2 * math.cosh(2 * K)) + s / (2 * M)
worst = 0.0; mind = 1e9
for K in (0.2, 0.35, 0.44, 0.6, 1.0):
    P = pressure(K)
    d = {N: logZ(N, N, K) - N * N * P for N in (2, 3, 4, 6, 8, 9, 12, 16)}
    mind = min(mind, min(d.values()))
    for N, q in ((2, 2), (2, 3), (2, 4), (2, 8), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (4, 4), (6, 2), (8, 2)):
        worst = max(worst, d[q * N] / ((2 * q - 1) * d[N]))
    print(f" K = {K:4.2f}: " + "  ".join(f"d({N})={d[N]:.5f}" for N in sorted(d)))
print(f" least delta = {mind:.2e} (must be >= 0);  largest delta(qN,qN) / ((2q-1) delta(N,N)) over 5 couplings x 12 pairs = {worst:.4f}  (must be <= 1)")
