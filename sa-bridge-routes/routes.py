#!/usr/bin/env python3
"""sa-bridge-routes/routes.py -- numerical [N]/[S] bookkeeping for the routes opened by the SA bridge.
Reads ONLY ../coverage-map/map5_deltas.json (twist deficits delta = 1 - Z_k/Z_0, Monte Carlo, statistical errors).
Nothing here is a certificate.  Single thread, < 1 s.
Sections:
 A. dictionary identity  delta_SA(n) = sum_j 8^-(j+1) Delta(2^j n)  and the worst-case factor delta_SA/Delta under
    the doubling map Delta(2n) <= 16 Delta(n)^2  [D, given the reviewed doubling lemma]
 B. MC table in SA variables (t = n/beta): W, Delta_hi, bound on delta_SA, margins vs 1/160 and 0.008625;
    bound on e (third torus only), margin vs 0.069
 C. string-model location of the BI edge [S]
 D. SA "one cutoff decides": sites per side forced by the margin lower bound of BM(7), as a function of L
 E. what a rate C a^p would need
"""
import json, math, os
here = os.path.dirname(os.path.abspath(__file__))
D = {eval(k): v for k, v in json.load(open(os.path.join(here, '..', 'coverage-map', 'map5_deltas.json'))).items()}
nl = lambda x: -math.log(1.0 - x)

print("== A. delta_SA versus Delta ==")
def dsa_from_Delta(x, steps=60):
    s, d = 0.0, x
    for j in range(steps):
        s += d / 8 ** (j + 1)
        d = min(16 * d * d, d)       # doubling map (valid for Delta < 1/16; used only below 0.0554)
    return s
for x in (0.05, 0.0459 + 0.004, 0.041, 0.033, 0.02, 0.01):
    print(f"Delta = {x:.4f}  ->  delta_SA <= {dsa_from_Delta(x):.6f}   ratio {dsa_from_Delta(x)/x:.4f}   (Delta/8 = {x/8:.6f})")
# largest Delta with delta_SA bound below the two thresholds
def solve(th):
    lo, hi = 0.0, 0.0554
    for _ in range(80):
        mid = (lo + hi) / 2
        if dsa_from_Delta(mid) < th: lo = mid
        else: hi = mid
    return lo
print(f"delta_SA-bound < 1/160    iff Delta < {solve(1/160):.5f}")
print(f"delta_SA-bound < 0.008625 iff Delta < {solve(0.008625):.5f}  (capped at 0.0554 = range of the doubling lemma)")

print("\n== B. MC data in SA variables ==")
print("W_hi = 8 nl(d1+) + 4 nl((d2+ + d3+)/2) + 2 nl(d4+)  (subadditive upper form, d+ = max(d,0));  W_c: same, untruncated")
print("sig(W): linear propagation of the statistical errors.  Delta0 [S] = 8e-4 assumed for l_m >= 8 (coverage-map Sec. 4: 7.8e-4 n=4, 3.4e-4 n=6 at l_m = 8)")
print("e_tw = 2 nl(d4+) (twist part of the bound e <= 2(-log p0_3) + d0_3);  e_tw2 = same at d4+ + 2 sigma")
hdr = "  n   beta     t=n/b  l=4t   l_m   l_m,inf |  W_c     W_hi   sig   | D_hi+2s  dSA<=    /(1/160) /0.008625 | e_tw    e_tw2s  0.069/e_tw2s"
print(hdr)
rows = []
for n in (4, 6, 8, 12):
    for b in sorted({k[1] for k in D if k[0] == n}):
        g = {k[2]: D[k] for k in D if k[0] == n and k[1] == b}
        if not all(x in g for x in ('G1', 'G2')): continue
        t = n / b; lm = 3.972 * t * (1 + 0.9 / b); lminf = 3.972 * t
        d = lambda x: g[x]['d'] if x in g else 0.0
        e_ = lambda x: g[x]['e'] if x in g else 0.0
        p = lambda x: max(d(x), 0.0)
        full = all(x in g for x in ('G3', 'G4'))
        Wc = 8 * nl(d('G1')) + 4 * nl((d('G2') + d('G3')) / 2) + 2 * nl(d('G4'))
        Wh = 8 * nl(p('G1')) + 4 * nl((p('G2') + p('G3')) / 2) + 2 * nl(p('G4'))
        sig = math.sqrt((8 * e_('G1')) ** 2 + (2 * e_('G2')) ** 2 + (2 * e_('G3')) ** 2 + (2 * e_('G4')) ** 2)
        Dh2 = Wh + 2 * sig + 8e-4
        if lm >= 7.9 and Dh2 < 0.0554:
            ds = dsa_from_Delta(Dh2); s1 = f"{ds:.5f}  {ds*160:6.2f}  {ds/0.008625:6.2f}"
        else:
            s1 = "   (Delta bound above the lemma range)" if lm >= 7.9 else "   (l_m < 8: N not below threshold)   "
            s1 = f"{s1:25.25s}"
        if full:
            et = 2 * nl(p('G4')); et2 = 2 * nl(p('G4') + 2 * e_('G4')); s2 = f"{et:.4f}  {et2:.4f}  {0.069/et2:5.1f}"
        else:
            s2 = "G3,G4 not measured"
        print(f" {n:2d}  {b:6.4f}  {t:5.3f}  {4*t:5.2f}  {lm:5.2f}  {lminf:5.2f}  | {Wc:7.4f} {Wh:7.4f} {sig:6.4f} | {Dh2:7.4f}  {s1} | {s2}" + ("" if full else "  [G3=G4=0 assumed in W]"))

print("\n== C. BI edge in the string/glueball model [S] ==")
print("r(l) = thermal sum over the cross-section (2l,2l) at time l;  e <= 0.069 as soon as r <= 0.035102 (SA Remark C-361-18)")
def r_model(lm):
    x = 0.3351 * lm                              # sqrt(sigma) * l
    glue = math.exp(-4.72 * x) + 2 * math.exp(-7.8 * x)   # 0++ and the 2+- doublet
    arg = 1 - math.pi / (12 * x * x)             # Nambu-Goto ground state of a torelon of length 2l
    tor = 2 * math.exp(-2 * x * x * math.sqrt(arg)) if arg > 0 else float('inf')
    return glue + tor
for lm in (3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0):
    print(f" l_m(l) = {lm:4.1f}   r = {r_model(lm):.3e}   2 log(1+r) = {2*math.log1p(r_model(lm)):.3e}")
lo, hi = 3.0, 8.0
for _ in range(60):
    mid = (lo + hi) / 2
    if r_model(mid) > 0.035102: lo = mid
    else: hi = mid
print(f" model edge of BI: l_m(l) = {hi:.2f}  (box l x 2l x 2l; t = l_m/3.972 = {hi/3.972:.2f}, ell_0/b = 2t = {2*hi/3.972:.2f})")

print("\n== D. 'One cutoff decides' (SA BM(1),(7)): sites forced by the margin alone ==")
print("eta >= 48 varsigma(L) L^6 k^(5/2) L^(-k/10), varsigma = sum_j (1+j)^(5/2) L^(-j/10);  need eta <= y0 = L^3 * 0.069/8;  side >= L^k")
for L in (13, 33, 101, 10**4 + 1, 10**9 + 1, 21331858733892671083):
    q = L ** -0.1
    vs = sum((1 + j) ** 2.5 * q ** j for j in range(200000 if L < 100 else 5000))
    k = 1
    while math.log(48 * vs) + 3 * math.log(L) + 2.5 * math.log(k) - 0.1 * k * math.log(L) > math.log(0.069 / 8): k += 1
    print(f" L = {L:<22d} varsigma = {vs:10.3e}   least k = {k:4d}   log10(side) >= {k*math.log10(L):8.1f}")

print("\n== E. what a rate C a^p would need (tail <= margin 0.01, a = 1/n in units of the box) ==")
for p in (0.1, 0.5, 1.0, 2.0):
    for C in (1.0, 100.0):
        print(f" p = {p:3.1f}  C = {C:5.0f}:  n >= {(C/0.01)**(1/p):.2e}")
print("\n scale correction seen in the data: l_m/l = 0.993 (1 + 0.9/beta); at fixed t the finite-cutoff box is LARGER in l_m:")
for n in (4, 8, 26, 100, 338):
    t = 2.52; b = n / t
    print(f"  t = {t}, n = {n:3d}, beta = {b:7.2f}:  l_m = {3.972*t*(1+0.9/b):6.2f}   (limit {3.972*t:.2f}),  excess {100*0.9/b:5.1f} %")

print("\n== F. consistency of the noisy geometries G3, G4 with zero ==")
zs = [(k, D[k]['d'] / D[k]['e']) for k in D if k[2] in ('G3', 'G4') and k[0] >= 4]
z = [v for _, v in zs]
m = sum(z) / len(z); chi2 = sum(v * v for v in z)
wm = sum(D[k]['d'] / D[k]['e'] ** 2 for k, _ in zs) / sum(1 / D[k]['e'] ** 2 for k, _ in zs)
we = 1 / math.sqrt(sum(1 / D[k]['e'] ** 2 for k, _ in zs))
print(f" {len(z)} points (n = 4, 6, 8; l_m = 6..11): mean z = {m:+.2f} (expected 0 +- {1/math.sqrt(len(z)):.2f} if delta = 0), chi2 = {chi2:.1f}")
print(f" weighted mean delta(G3,G4) = {wm:+.5f} +- {we:.5f}")
