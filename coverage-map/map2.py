#!/usr/bin/env python3
"""SECTION 2 (11 Dec 2026): coverage map with ALL four geometries measured at n = 4, 6 (queue finished), n = 8 partial.  [numerico; non rivisto]
Per (n, beta, geometry): delta = 1 - Z_k/Z_0 with the OFFICIAL Simpson quadrature of center-twist/twist_analyze.py where the 17 nodes are complete
(twistlib.simpson_full is the same formula; err = sqrt(stat^2 + |Simpson - trapezoid|^2)); incomplete groups (n = 8 G1, G3, G4) use the even-part spline of twistlib
and are FLAGGED 'P' (provisional).  No double twists (mode 3) are measured, so D is bracketed by subadditivity [D, vortex-bounds]:
   3a <= D1 <= 4a,  2max(b,c)+min(b,c) <= D2 <= 2(b+c),  3d <= D3 <= 4d      (a = delta_G1, b = delta_G2, c = delta_G3, d = delta_G4)
   W_hi = 8nl(D1_hi/4)+4nl(D2_hi/4)+2nl(D3_hi/4),  W_lo likewise with the lower D's,  nl(x) = -log(1-x).   W_hi <= 0.0459 is the sufficient (budget) statement.
MC: delta ~ N(delta, err) TRUNCATED at 0 (flat prior on delta >= 0, positivity Z_k <= Z_0 [D]) -> median, 16-84 % and P(W <= 0.0459) of W (the truncation makes the noise on G3, G4 an upward bias: conservative for W_hi).
Edge: smallest l_m (resp. l = 4n/beta) with W <= 0.0459: log-linear interpolation of ln W between the two bracketing beta's (MC over both points), PCHIP in ln W as systematic.
Usage: .venv/bin/python coverage-map/map2.py > coverage-map/out3_map.txt   (out2_map.txt = frozen 11 Dec 07:17 UTC snapshot, n = 8 incomplete)"""
import sys, os, math, json
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import truncnorm
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import twistlib as T
WTHR = 0.0459
G = T.load([os.path.join(here, "data/out_prod"), os.path.join(here, "../kappa-coarse/out_prod")])
GEO = lambda n: {(n, n, 1): "G1", (n, 2 * n, 1): "G2", (n, 2 * n, 2): "G3", (2 * n, 2 * n, 1): "G4"}
V = {}
for key, nodes in G.items():
    beta, Lx, Ly, Lt, mode = key; n = Lt; g = GEO(n).get((Lx, Ly, mode))
    if g is None: continue
    nb = min(v["nb"] for v in nodes.values())
    s = T.simpson_full(beta, nodes)
    if s is not None:
        lams = sorted(nodes); h = lams[1] - lams[0]; wt = np.full(17, h); wt[0] = wt[-1] = h / 2
        Ft = beta * float(wt @ np.array([nodes[l]["s"] for l in lams])); q = abs(Ft - s["F"]) * math.exp(-s["F"])
        e = math.hypot(s["sdelta"], q); V[(n, round(beta, 4), g)] = dict(d=s["delta"], e=e, s=s["sdelta"], P=False, nodes=17, nb=nb)
    else:
        r = T.delta_from(beta, nodes)
        if r is None: continue
        V[(n, round(beta, 4), g)] = dict(d=r["delta"], e=math.hypot(r["sdelta"], r["qdelta"]), s=r["sdelta"], P=True, nodes=len(nodes), nb=nb)
def nl(x): return -np.log1p(-np.minimum(x, 0.999))
def Wparts(a, b, c, d):
    hi = 8 * nl(a) + 4 * nl((b + c) / 2) + 2 * nl(d)
    lo = 8 * nl(0.75 * a) + 4 * nl((2 * np.maximum(b, c) + np.minimum(b, c)) / 4) + 2 * nl(0.75 * d)
    return hi, lo
rng = np.random.default_rng(11)
def sample(n, beta, g, N):
    v = V.get((n, beta, g))
    if v is None: return None
    return truncnorm.rvs((0 - v["d"]) / v["e"], np.inf, loc=v["d"], scale=v["e"], size=N, random_state=rng)
betas = sorted({(k[0], k[1]) for k in V}, key=lambda t: (t[0], -t[1]))
def lm(n, b): return T.ell_m(n, b)
print(f"SECTION 2 map  [numerico, non rivisto]; snapshot {open(os.path.join(here, 'data/SNAPSHOT_TIME.txt')).read().split(chr(10))[0]}")
print("official Simpson on complete 17-node groups; P = provisional (incomplete nodes, spline). delta = 1 - Z_k/Z_0 (± sqrt(stat^2+quad^2)); negative values are noise (delta >= 0 [D]).\n")
print("(1) deltas")
print(f"{'n':>2} {'l_m':>5} {'l':>6} {'beta':>7} | " + " ".join(f"{g:>20}" for g in ("G1 (n^3)", "G2 (n,2n,n)", "G3 (n,2n,n) m2", "G4 (2n,2n,n)")) + "  minblk")
Wt = {}
for n, b in betas:
    cells = []; mb = []
    for g in ("G1", "G2", "G3", "G4"):
        v = V.get((n, b, g))
        cells.append(f"{'--':>20}" if v is None else f"{v['d']:9.5f}±{v['e']:.5f}{'P' if v['P'] else ' '}"); 
        if v: mb.append(v["nb"])
    print(f"{n:>2} {lm(n, b):5.2f} {4*n/b:6.3f} {b:7.4f} | " + " ".join(f"{c:>20}" for c in cells) + f"  {min(mb) if mb else ''}")
print("\n(2) rho = delta_G2/delta_G1 (G1 measured):")
for n, b in betas:
    a, c = V.get((n, b, "G1")), V.get((n, b, "G2"))
    if a and c and a["d"] > 3 * a["e"]:
        r = c["d"] / a["d"]; sr = r * math.hypot(c["e"] / c["d"], a["e"] / a["d"]); print(f"  n={n} l_m={lm(n, b):5.2f} beta={b:.4f}: rho = {r:.2f} ± {sr:.2f}{'  (P)' if a['P'] or c['P'] else ''}")
print("\n(3) budget W (D upper / lower), all geometries measured where available (missing G3, G4 -> 0, flagged)")
print(f"{'n':>2} {'l_m':>5} {'l':>6} | {'W_hi central':>13} {'W_hi med [16,84]':>24} {'P(W_hi<=thr)':>12} | {'W_lo med [16,84]':>24} {'P(W_lo<=thr)':>12} | flags")
NMC = 6000; SAM = {}
for n, b in betas:
    if (n, b, "G2") not in V or (n, b, "G1") not in V: continue
    s = {g: sample(n, b, g, NMC) for g in ("G1", "G2", "G3", "G4")}
    miss = [g for g in ("G3", "G4") if s[g] is None]
    for g in miss: s[g] = np.zeros(NMC)
    hi, lo = Wparts(s["G1"], s["G2"], s["G3"], s["G4"])
    cen = [V[(n, b, g)]["d"] if (n, b, g) in V else 0.0 for g in ("G1", "G2", "G3", "G4")]
    chi = float(8 * nl(cen[0]) + 4 * nl((cen[1] + cen[2]) / 2) + 2 * nl(cen[3]))
    SAM[(n, b)] = (hi, lo, chi)
    ph = np.percentile(hi, [16, 50, 84]); pl = np.percentile(lo, [16, 50, 84])
    fl = ("missing " + ",".join(miss) + "; " if miss else "") + ("P: " + ",".join(g for g in ("G1", "G2", "G3", "G4") if (n, b, g) in V and V[(n, b, g)]["P"]) if any(V.get((n, b, g), {}).get("P") for g in ("G1", "G2", "G3", "G4")) else "")
    print(f"{n:>2} {lm(n, b):5.2f} {4*n/b:6.3f} | {chi:13.4f} {ph[1]:8.4f} [{ph[0]:.4f},{ph[2]:.4f}] {np.mean(hi<=WTHR):12.2f} | {pl[1]:8.4f} [{pl[0]:.4f},{pl[2]:.4f}] {np.mean(lo<=WTHR):12.2f} | {fl}")
# ------------------------------------------------ edges
def edge(n, which, scale, exclude_partial=True):
    pts = []
    for (nn, b), (hi, lo, chi) in sorted(SAM.items(), key=lambda t: lm(t[0][0], t[0][1])):
        if nn != n: continue
        if exclude_partial and any(V.get((n, b, g), {}).get("P") for g in ("G1", "G2", "G3", "G4")): continue
        x = lm(n, b) if scale == "lm" else 4 * n / b
        pts.append((x, hi if which == "hi" else lo))
    pts.sort()
    med = [np.median(p[1]) for p in pts]; br = None
    for i in range(len(pts) - 1):
        if med[i] > WTHR >= med[i + 1]: br = i
    if br is None: return None
    (x0, a), (x1, c) = pts[br], pts[br + 1]
    ok = (a > WTHR) & (c < WTHR) & (c > 0)
    f = np.log(a[ok] / WTHR) / np.log(a[ok] / c[ok]); e = x0 + f * (x1 - x0)
    # pchip systematic on ln median W
    xs = np.array([p[0] for p in pts]); ys = np.log(np.maximum(med, 1e-9))
    g = np.linspace(x0, x1, 4001); pc = PchipInterpolator(xs, ys)(g) - math.log(WTHR); k = np.where(pc <= 0)[0]
    return dict(med=float(np.median(e)), lo=float(np.percentile(e, 16)), hi=float(np.percentile(e, 84)), pchip=float(g[k[0]]) if len(k) else float("nan"), br=(x0, x1))
print("\n(4) U edge = smallest l with W <= 0.0459 (complete groups only): median [16,84 % MC], pchip systematic")
EDG = {}
for n in (4, 6, 8):
    for which in ("hi", "lo"):
        r1, r2 = edge(n, which, "lm"), edge(n, which, "l")
        EDG[(n, which)] = (r1, r2)
        print(f"  n={n} W_{which}: l_m = {r1['med']:.3f} [{r1['lo']:.3f},{r1['hi']:.3f}] (pchip {r1['pchip']:.3f}), bracket {r1['br'][0]:.2f}..{r1['br'][1]:.2f};  l = 4n/beta = {r2['med']:.3f} [{r2['lo']:.3f},{r2['hi']:.3f}] (pchip {r2['pchip']:.3f})")
# n = 8 provisional: use every group (G2 complete, G1/G4 partial, G3 missing -> 0)
print("\n(5) n = 8 (all four geometries; 'P' marks any incomplete group):")
for n, b in betas:
    if n == 8 and (n, b) in SAM:
        hi, lo, chi = SAM[(n, b)]; ph = np.percentile(hi, [16, 50, 84])
        print(f"  l_m={lm(n, b):.2f} l={4*n/b:.3f}: W_hi = {ph[1]:.4f} [{ph[0]:.4f},{ph[2]:.4f}] ; delta_G2 = {V[(n, b, 'G2')]['d']:.5f} ± {V[(n, b, 'G2')]['e']:.5f}")
e8 = edge(8, "hi", "lm", exclude_partial=False); e8l = edge(8, "hi", "l", exclude_partial=False)
if e8: print(f"  n=8 edge (W_hi, see the table above): l_m = {e8['med']:.3f} [{e8['lo']:.3f},{e8['hi']:.3f}] (pchip {e8['pchip']:.3f}), l = {e8l['med']:.3f} [{e8l['lo']:.3f},{e8l['hi']:.3f}]; bracket {e8['br']}")
# G2-only edges (cent/opt rho scenario) for n = 2,3,4,6,8 with updated rho
def rho_scen(n, rho):
    th = None
    lo_, hi_ = 1e-6, 0.5
    for _ in range(80):
        m = 0.5 * (lo_ + hi_); w = 8 * nl(m / rho) + 4 * nl(m / 2)
        if w > WTHR: hi_ = m
        else: lo_ = m
    return lo_
def g2_edge(n, th, scale, nmc=4000):
    pts = sorted([(lm(n, b) if scale == "lm" else 4 * n / b, V[(n, b, "G2")]["d"], V[(n, b, "G2")]["e"]) for (nn, b, g) in V if nn == n and g == "G2" and not V[(nn, b, g)]["P"] and V[(nn, b, g)]["d"] > 0])
    br = None
    for i in range(len(pts) - 1):
        if pts[i][1] > th >= pts[i + 1][1]: br = i
    if br is None: return None
    (x0, d0, e0), (x1, d1, e1) = pts[br], pts[br + 1]; v = []
    for _ in range(nmc):
        a, c = rng.normal(d0, e0), rng.normal(d1, e1)
        if a > th > c > 0: v.append(x0 + (x1 - x0) * (math.log(a) - math.log(th)) / (math.log(a) - math.log(c)))
    return float(np.median(v)), float(np.percentile(v, 16)), float(np.percentile(v, 84))
print("\n(6) G2-only edges with G1 through rho (G3 = G4 = 0), updated rho range 1.65-2.0 (measured n = 4, 6 at l_m = 8; n = 2 certified rho ~ 2.0):  W = 8nl(delta/rho)+4nl(delta/2)")
print(f"{'n':>2} | {'rho':>4} {'thr delta_G2':>12} | {'l_m':>22} | {'l':>22}")
for n in (2, 3, 4, 6, 8):
    for rho in (1.65, 1.8, 2.0):
        th = rho_scen(n, rho); a, c = g2_edge(n, th, "lm"), g2_edge(n, th, "l")
        print(f"{n:>2} | {rho:4.2f} {th:12.5f} | " + (f"{a[0]:7.3f} [{a[1]:.3f},{a[2]:.3f}]" if a else f"{'--':>22}") + " | " + (f"{c[0]:7.3f} [{c[1]:.3f},{c[2]:.3f}]" if c else f"{'--':>22}"))
# ------------------------------------------------ certified n = 2 comparison
print("\n(7) comparison with coarse-cert/ SECTION 3 (certified, n = 2): W in [0.0245, 0.0256] at beta = 0.6129; W in [0.0498, 0.0559] at beta = 0.7359")
for bb, rng_cert in ((0.6129, "[0.0245, 0.0256]"), (0.6667, "(not certified; est. 0.035)"), (0.7359, "[0.0498, 0.0559]")):
    d = V[(2, bb, "G2")]
    row = []
    for rho in (1.65, 1.8, 2.0):
        w = 8 * nl(d["d"] / rho) + 4 * nl(d["d"] / 2); we = (8 / rho + 2) * d["e"]; row.append(f"rho={rho}: {w:.4f}±{we:.4f}")
    print(f"  beta={bb}: delta_G2 = {d['d']:.5f} ± {d['e']:.5f}; scenario G3=G4=0: " + "; ".join(row) + f"   certified {rng_cert}")
print("  certified cube/G2 ratio: delta_cube [0.002078,0.002108]/delta_G2 [0.004154,0.004171] = %.2f at beta = 0.6129; [0.004140,0.004413]/[0.008407,0.008505] = %.2f at 0.7359" % (0.002093 / 0.0041625, 0.0042765 / 0.008456))
# ------------------------------------------------ N update: measured two-torelon part
print("\n(8) N: multi-torelon part of Delta0 from MEASURED twists:  Delta0_multi ~ 2*sum_S w_S * 1.5 * sum_e r_e^2 <= 3 sum_S w_S R_S^2,  R = D/(4-D), D = D_hi per torus, w = (4,2,1)  [S, lemma-N 1.5 factor]")
print(f"{'n':>2} {'l_m':>5} {'l':>6} | {'Delta0_multi (measured twists)':>30} | model value at the same L sqrt(sigma)")
import importlib.util
spec = importlib.util.spec_from_file_location("nm", os.path.join(here, "../lemma-N/neutral_model.py")); nm = importlib.util.module_from_spec(spec); spec.loader.exec_module(nm)
for n, b in betas:
    if n not in (4, 6) or (n, b) not in SAM: continue
    s = {g: sample(n, b, g, NMC) for g in ("G1", "G2", "G3", "G4")}
    D1, D2, D3 = 4 * s["G1"], 2 * (s["G2"] + s["G3"]), 4 * s["G4"]
    R = lambda D: D / (4 - D)
    mu = 3 * (4 * R(D1) ** 2 + 2 * R(D2) ** 2 + R(D3) ** 2); p = np.percentile(mu, [16, 50, 84])
    Lsig = 0.3351 * lm(n, b)
    print(f"{n:>2} {lm(n, b):5.2f} {4*n/b:6.3f} | {p[1]:.2e} [{p[0]:.1e},{p[2]:.1e}] (truncated posterior: upper) | {nm.Delta0(Lsig, glue=False):.2e}")
print("   (glueball part and the gf scaling of coverage-map section 0: unchanged, no new flux/energy data in this snapshot)")
json.dump({f"{k[0]}_{k[1]}_{k[2]}": v for k, v in V.items()}, open(os.path.join(here, "map2_deltas.json"), "w"), indent=1)

# ------------------------------------------------ combined N edge: model glueball part (gf from measured E_G) + MEASURED multi-torelon part
print("\n(9) N edge, combined: Delta0 = Delta0_glue(model, glueball masses x gf) + Delta0_multi(measured twists, item 8, log-linear interpolation in l_m):  Delta0 = 0.004")
def multi_curve(n):
    pts = []
    for (nn, b), (hi, lo, chi) in sorted(SAM.items(), key=lambda t: lm(t[0][0], t[0][1])):
        if nn != n or b not in [bb for (n2, bb) in SAM if n2 == n]: continue
        s = {g: sample(n, b, g, NMC) for g in ("G1", "G2", "G3", "G4")}
        D1, D2, D3 = 4 * s["G1"], 2 * (s["G2"] + s["G3"]), 4 * s["G4"]; R = lambda D: D / (4 - D)
        pts.append((lm(n, b), float(np.median(3 * (4 * R(D1) ** 2 + 2 * R(D2) ** 2 + R(D3) ** 2)))))
    return [p for p in pts if p[0] <= 9.1]
for n, gfs in ((4, (0.81, 0.83, 0.92)), (6, (0.97, 1.0))):
    pts = multi_curve(n); xs = np.array([p[0] for p in pts]); ys = np.log([p[1] for p in pts])
    out = []
    for gf in gfs:
        root = None
        for x in np.arange(6.5, 9.0, 0.005):
            glue = nm.Delta0(0.3351 * x, gf=gf, star=True, multi=False)
            mu = math.exp(np.interp(x, xs, ys))
            if glue + mu <= 0.004: root = x; break
        out.append(f"gf={gf}: l_m = {root:.2f}")
    print(f"  n={n}: " + "; ".join(out) + f"   (multi part alone reaches 0.004 at l_m = {next(x for x in np.arange(6.5, 9.0, 0.005) if math.exp(np.interp(x, xs, ys)) <= 0.004):.2f})")
