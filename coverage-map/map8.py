#!/usr/bin/env python3
"""SECTION 8 (17 Dec 2026): copy of map5.py on the COMPLETE n = 12 data (center-twist/out_prod of 14 Dec 08:10, beta = 6.0803 = jobs_n12l9 EXCLUDED as partial): n = 12 at l_m = 8 (G1, G2, G3) and the DOUBLE twist (mode 3: G1d = (n,n,n) mode 3, G2d = (n,2n,n) mode 3) at l_m = 8 for n = 4, 6, 8.  [numerico; non rivisto]
All groups used here have the complete 17-node grid: official Simpson (= twistlib.simpson_full = twist_analyze.py), err = sqrt(stat^2 + |Simpson - trapezoid|^2).
With the double twists measured the budget is   D1 = 2a + a_d (exact, symmetric torus),  D2 = b + c + b_d (exact),  D3 in [3d, 4d] (G4d not measured; upper bound 4d used)
  W = 8nl(D1/4) + 4nl(D2/4) + 2nl(D3/4),  nl(x) = -log(1-x);   a = delta_G1, b = delta_G2, c = delta_G3, d = delta_G4, a_d = delta_G1d, b_d = delta_G2d.
MC: delta ~ N(delta, err) truncated at 0 (delta >= 0 [D]).  Usage: .venv/bin/python coverage-map/map8.py > coverage-map/out8_map.txt"""
import sys, os, math, json
import numpy as np
from scipy.stats import truncnorm
from scipy.interpolate import PchipInterpolator
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import twistlib as T
WTHR = 0.0459; NMC = 8000; rng = np.random.default_rng(5)
import glob, shutil
SRC = os.path.join(here, "../center-twist/out_prod_17dic"); FD = os.path.join(here, "data8_out_prod")   # filtered view: symlinks, excluding jobs_n12l9 (beta = 6.0803, queue still running)
os.makedirs(FD, exist_ok=True)
for fn in glob.glob(os.path.join(FD, "*.jsonl")): os.remove(fn)
for fn in sorted(glob.glob(os.path.join(SRC, "*.jsonl"))):
    os.symlink(os.path.abspath(fn), os.path.join(FD, os.path.basename(fn)))
def load_pooled(dirs, skip=0):
    """like twistlib.load but POOLS all chain files (c1, c2, ...) of the same (beta, torus, mode, lambda) node, as twist_analyze.py does
    (twistlib.load keeps only the last file per node: fine for n <= 8 single-chain data, wrong for the multi-chain n = 12 jobs)"""
    from collections import defaultdict
    R = defaultdict(list)
    for d in dirs:
        for fn in sorted(glob.glob(os.path.join(d, "*.jsonl"))):
            rows = []
            for l in open(fn):
                try: rows.append(json.loads(l))
                except Exception: pass
            rows = rows[skip:]
            if rows: R[(round(rows[0]["beta"], 4), rows[0]["Lx"], rows[0]["Ly"], rows[0]["Lt"], rows[0]["mode"], round(rows[0]["lam"], 6))].extend(rows)
    G = defaultdict(dict)
    for (b, Lx, Ly, Lt, m, lam), rows in R.items():
        r0 = rows[0]; k = "si" if all("si" in r for r in rows) else "s"
        s = np.array([r[k] for r in rows]); B = r0["B"]
        v1 = np.mean([r[k + "2"] for r in rows]) - s.mean() ** 2
        e = s.std(ddof=1) / math.sqrt(len(s)) if len(s) > 1 else float("nan")
        G[(b, Lx, Ly, Lt, m)][lam] = dict(s=s.mean(), e=e, v1=v1, nb=len(s), B=B, nst=r0["nst"], sweeps=len(s) * B, tau=(B * s.var(ddof=1) / (2 * v1) if len(s) > 1 and v1 > 0 else float("nan")))
    return G
G = load_pooled([FD, os.path.join(here, "../kappa-coarse/out_prod")])
def geo(n, Lx, Ly, mode): return {(n, n, 1): "G1", (n, 2 * n, 1): "G2", (n, 2 * n, 2): "G3", (2 * n, 2 * n, 1): "G4", (n, n, 3): "G1d", (n, 2 * n, 3): "G2d"}.get((Lx, Ly, mode))
V = {}
for key, nodes in G.items():
    beta, Lx, Ly, Lt, mode = key; n = Lt; g = geo(n, Lx, Ly, mode)
    if g is None or len(nodes) != 17: continue
    s = T.simpson_full(beta, nodes); lams = sorted(nodes); h = lams[1] - lams[0]; wt = np.full(17, h); wt[0] = wt[-1] = h / 2
    Ft = beta * float(wt @ np.array([nodes[l]["s"] for l in lams])); q = abs(Ft - s["F"]) * math.exp(-s["F"])
    V[(n, round(beta, 4), g)] = dict(d=s["delta"], e=math.hypot(s["sdelta"], q), nb=min(v["nb"] for v in nodes.values()))
lm = T.ell_m
def nl(x): return -np.log1p(-np.minimum(x, 0.999))
def sample(n, b, g, N=NMC):
    v = V.get((n, b, g))
    if v is None: return None
    return truncnorm.rvs((0 - v["d"]) / v["e"], np.inf, loc=v["d"], scale=v["e"], size=N, random_state=rng)
B8 = {2: 1.5644, 3: 2.1215, 4: 2.6585, 6: 3.7032, 8: 4.7283, 12: 6.7525}
B9 = {4: 2.4216, 6: 3.3579, 8: 4.2744, 12: 6.0803}
print(f"SECTION 8 map  [numerico, non rivisto]; snapshot {'copia out_prod_17dic (17 dic 2026, coda n12l9 FINISHED 01:29)'}\n")
print("(1) delta at l_m = 8 (official Simpson, 17 nodes)   [l_m(n=12, beta=6.7525) = %.3f]" % lm(12, 6.7525))
print(f"{'n':>2} {'beta':>7} {'l=4n/b':>7} | {'G1':>16} {'G2':>16} {'G3':>16} {'G4':>16} | {'G1d':>16} {'G2d':>16}   min blocks")
for n, b in B8.items():
    cells = []
    for g in ("G1", "G2", "G3", "G4", "G1d", "G2d"):
        v = V.get((n, b, g)); cells.append(f"{'--':>16}" if v is None else f"{v['d']:8.5f}±{v['e']:.5f}")
    nbs = [V[(n, b, g)]["nb"] for g in ("G1", "G2", "G3", "G4", "G1d", "G2d") if (n, b, g) in V]
    print(f"{n:>2} {b:7.4f} {4*n/b:7.3f} | " + " ".join(cells) + f"   {min(nbs) if nbs else ''}")
# n = 2, 3 G2 at l_m = 8 from kappa-coarse (same quadrature)
for n in (2, 3):
    pass
# ------------------------------------------------ kappa at l_m = 8
def curve(n, geo_="G2", xs="lm"):
    pts = sorted([(lm(n, k[1]) if xs == "lm" else 4 * n / k[1], v["d"], v["e"]) for k, v in V.items() if k[0] == n and k[2] == geo_ and v["d"] > 2 * v["e"]])
    return pts
def kappa(nc, nf, geo_="G2", xs="lm", bf=None):
    """fine point (nf, beta = B8[nf]); coarse curve interpolated in ln delta over the coarse points with delta > 2 sigma; kappa = x'/x_fine"""
    vf = V[(nf, B8[nf], geo_)]; pts = curve(nc, geo_, xs)
    xf = lm(nf, B8[nf]) if xs == "lm" else 4 * nf / B8[nf]
    out = []
    for _ in range(NMC // 4):
        df = rng.normal(vf["d"], vf["e"])
        if df <= 0: continue
        d = np.array([rng.normal(p[1], p[2]) for p in pts]); x = np.array([p[0] for p in pts])
        if np.any(d <= 0): continue
        y = np.log(d); o = np.argsort(x); x, y = x[o], y[o]
        if not (y.min() <= math.log(df) <= y.max()): out.append(np.nan); continue
        out.append(np.interp(math.log(df), y[::-1], x[::-1]) / xf)       # y decreasing in x
    out = np.array(out); ok = ~np.isnan(out)
    if ok.mean() < 0.6: return None, ok.mean(), (min(p[0] for p in pts), max(p[0] for p in pts))
    return (float(np.median(out[ok])), float(np.percentile(out[ok], 16)), float(np.percentile(out[ok], 84))), ok.mean(), (min(p[0] for p in pts), max(p[0] for p in pts))
print("\n(2) kappa_eff = x'/x_fine with delta_coarse(x') = delta_fine (C = 1), at the fine point l_m = 8 (G2); coarse curve = measured points with delta > 2σ (log-linear); '--' = delta_fine outside the coarse data range (only a bound)")
print(f"{'pair':>8} | {'kappa (l_m scale)':>26} {'kappa (l = 4n/beta scale)':>28} | delta_fine/delta_coarse at l_m = 8")
for nc, nf in ((4, 6), (6, 8), (4, 8), (8, 12), (6, 12), (4, 12), (3, 12), (3, 8)):
    if (nf, B8[nf], "G2") not in V and nf in (2, 3): continue
    a = kappa(nc, nf, "G2", "lm") if (nc, B8[nc], "G2") in V or nc in (3,) else (None, 0, None)
    b = kappa(nc, nf, "G2", "l") if (nc, B8[nc], "G2") in V or nc in (3,) else (None, 0, None)
    f = lambda r: f"{r[0][0]:.3f} [{r[0][1]:.3f},{r[0][2]:.3f}]" if r[0] else f"-- (in range {r[2][0]:.2f}..{r[2][1]:.2f})"
    rat = V[(nf, B8[nf], "G2")]["d"] / V[(nc, B8[nc], "G2")]["d"] if (nc, B8[nc], "G2") in V else float("nan")
    print(f"{nc:>3}->{nf:<3} | {f(a):>26} {f(b):>28} | {rat:.3f}")
# ------------------------------------------------ slope for the ln-delta -> l_m shift (n = 8: l_m = 7 -> 8)
d7, d8 = V[(8, 5.3093, "G2")]["d"], V[(8, 4.7283, "G2")]["d"]; slope = math.log(d7 / d8)
print(f"\n   slope d ln(delta_G2)/d l_m (n = 8, 7 -> 8) = {slope:.2f}; equivalent l_m shift of a relative change r in delta: -ln(1+r)/slope; e.g. delta_12/delta_8 -> shift = {-math.log(V[(12, 6.7525, 'G2')]['d'] / d8) / slope:+.3f} in l_m")
# ------------------------------------------------ double twist
print("\n(3) double twist at l_m = 8: delta_11 versus single twists (subadditivity delta_11 <= delta_10 + delta_01, delta_11 >= max)")
print(f"{'n':>2} | {'a_d/a (G1d/G1)':>16} {'expected <= 2':>14} | {'b_d vs (b+c)':>22} {'b_d/b':>14}")
Q = {}
for n in (4, 6, 8):
    b_ = B8[n]; a, ad, bb, c, bd = (V[(n, b_, g)] for g in ("G1", "G1d", "G2", "G3", "G2d"))
    ra = ad["d"] / a["d"]; sra = ra * math.hypot(ad["e"] / ad["d"], a["e"] / a["d"])
    rb = bd["d"] / bb["d"]; srb = rb * math.hypot(bd["e"] / bd["d"], bb["e"] / bb["d"])
    Q[n] = (ra, sra, rb, srb)
    print(f"{n:>2} | {ra:7.2f} ± {sra:.2f} {'':>14} | {bd['d']:.5f} vs {bb['d'] + c['d']:.5f}±{math.hypot(bb['e'], c['e']):.5f} {rb:8.2f} ± {srb:.2f}")
print("   (a_d/a = delta_11/delta_10 on the symmetric torus G1: independent sheets give 2(1 - delta/2); b_d/b: includes the unmeasured c in b + c.)")
def Wsets(n, b_):
    s = {g: sample(n, b_, g) for g in ("G1", "G2", "G3", "G4", "G1d", "G2d")}
    old_hi = 8 * nl(s["G1"]) + 4 * nl((s["G2"] + s["G3"]) / 2) + 2 * nl(s["G4"])                      # subadditive upper (Sections 2-3)
    old_lo = 8 * nl(0.75 * s["G1"]) + 4 * nl((2 * np.maximum(s["G2"], s["G3"]) + np.minimum(s["G2"], s["G3"])) / 4) + 2 * nl(0.75 * s["G4"])
    D1 = 2 * s["G1"] + s["G1d"]; D2 = s["G2"] + s["G3"] + s["G2d"]
    new_hi = 8 * nl(D1 / 4) + 4 * nl(D2 / 4) + 2 * nl(s["G4"]); new_lo = 8 * nl(D1 / 4) + 4 * nl(D2 / 4) + 2 * nl(0.75 * s["G4"])   # D3 in [3d, 4d]
    return old_hi, old_lo, new_hi, new_lo, D1, D2, s
print("\n(4) W at l_m = 8 with the double twist MEASURED (D1, D2 exact; D3 = 4d upper / 3d lower, G4d not measured) vs the subadditive bracket of Sections 2-3")
print(f"{'n':>2} | {'W old hi (4a,2(b+c),4d)':>28} | {'W new hi (meas. mode 3)':>28} {'P(<=thr)':>8} | {'W new lo (D3=3d)':>22} | {'D1_old/D1_meas':>14}")
RES = {}
for n in (4, 6, 8):
    oh, ol, nh, nlo, D1, D2, s = Wsets(n, B8[n]); pc = lambda x: np.percentile(x, [16, 50, 84])
    p1, p2, p3 = pc(oh), pc(nh), pc(nlo)
    RES[n] = (nh, p2)
    print(f"{n:>2} | {p1[1]:8.4f} [{p1[0]:.4f},{p1[2]:.4f}] | {p2[1]:8.4f} [{p2[0]:.4f},{p2[2]:.4f}] {np.mean(nh <= WTHR):8.2f} | {p3[1]:8.4f} [{p3[0]:.4f},{p3[2]:.4f}] | {np.median(4 * s['G1'] / D1):6.2f}, {np.median(2 * (s['G2'] + s['G3']) / D2):5.2f}")
# central unclipped
print("   central values (untruncated):")
for n in (4, 6, 8):
    b_ = B8[n]; v = {g: V[(n, b_, g)]["d"] for g in ("G1", "G2", "G3", "G4", "G1d", "G2d")}
    D1 = 2 * v["G1"] + v["G1d"]; D2 = v["G2"] + v["G3"] + v["G2d"]
    print(f"   n={n}: D1 = {D1:.5f} (old 4a = {4*v['G1']:.5f}), D2 = {D2:.5f} (old 2(b+c) = {2*(v['G2']+v['G3']):.5f}); W_new(D3 = 4d) = {float(8*nl(D1/4)+4*nl(D2/4)+2*nl(v['G4'])):.4f}, parts 8nl(D1/4) = {float(8*nl(D1/4)):.4f}, 4nl(D2/4) = {float(4*nl(D2/4)):.4f}, 2nl(d) = {float(2*nl(v['G4'])):.4f}")
# ------------------------------------------------ n = 12 estimate
print("\n(5) W at n = 12, l_m = 8: G1, G2 measured; G1d, G2d, G3, G4 NOT measured -> scenarios  [S]")
a12, b12 = V[(12, 6.7525, "G1")], V[(12, 6.7525, "G2")]
print(f"   measured: delta_G1 = {a12['d']:.5f} ± {a12['e']:.5f}, delta_G2 = {b12['d']:.5f} ± {b12['e']:.5f}  (G1/G2 ratio rho = {b12['d']/a12['d']:.2f})")
s12 = {g: sample(12, 6.7525, g) for g in ("G1", "G2")}
def scen(name, qa, qb, rc, rd):
    """qa = delta_G1d/delta_G1, qb = delta_G2d/delta_G2 (arrays or floats), rc = delta_G3/delta_G2, rd = delta_G4/delta_G2"""
    D1 = (2 + qa) * s12["G1"]; D2 = (1 + qb + rc) * s12["G2"]
    W = 8 * nl(D1 / 4) + 4 * nl(D2 / 4) + 2 * nl(rd * s12["G2"]); p = np.percentile(W, [16, 50, 84])
    print(f"   {name:<62} W = {p[1]:.4f} [{p[0]:.4f},{p[2]:.4f}]  P(W <= 0.0459) = {np.mean(W <= WTHR):.2f}")
    return p
q8 = Q[8]; q46 = (np.mean([Q[4][0], Q[6][0], Q[8][0]]), np.mean([Q[4][2], Q[6][2], Q[8][2]]))
c8 = (V[(8, 4.7283, "G3")]["d"] / V[(8, 4.7283, "G2")]["d"], V[(8, 4.7283, "G4")]["d"] / V[(8, 4.7283, "G2")]["d"])
res12 = {}
res12["S0"] = scen("S0: q = n=8 ratios (a_d/a, b_d/b), G3 = G4 = 0 (string model)", q8[0], q8[2], 0.0, 0.0)
res12["S1"] = scen("S1: q = mean n = 4, 6, 8 ratios, G3 = G4 = 0", q46[0], q46[1], 0.0, 0.0)
res12["S2"] = scen(f"S2: q = n=8 ratios, G3/G2 = {c8[0]:.2f}, G4/G2 = {c8[1]:.2f} (n = 8 measured, noisy)", q8[0], q8[2], max(c8[0], 0), max(c8[1], 0))
s12["G3"] = sample(12, 6.7525, "G3")
v3 = V[(12, 6.7525, "G3")]; print(f"   NEW: delta_G3(n = 12) = {v3['d']:.5f} ± {v3['e']:.5f} (measured, mode 2 on 12x24x12); G3/G2 = {v3['d']/b12['d']:.2f}")
def scen3(name, qa, qb, rd):
    D1 = (2 + qa) * s12["G1"]; D2 = s12["G2"] * (1 + qb) + s12["G3"]
    W = 8 * nl(D1 / 4) + 4 * nl(D2 / 4) + 2 * nl(rd * s12["G2"]); p = np.percentile(W, [16, 50, 84])
    print(f"   {name:<62} W = {p[1]:.4f} [{p[0]:.4f},{p[2]:.4f}]  P(W <= 0.0459) = {np.mean(W <= WTHR):.2f}")
    return p
res12["S4"] = scen3("S4: q = n=8 ratios, G3 MEASURED, G4 = 0", q8[0], q8[2], 0.0)
res12["S5"] = scen3("S5: q = mean n = 4, 6, 8, G3 MEASURED, G4 = 0", q46[0], q46[1], 0.0)
res12["S6"] = scen3("S6: q = 2 (full subadditive), G3 MEASURED, G4/G2 = 0.5", 2.0, 2.0, 0.5)
res12["S3"] = scen("S3: pessimistic: q = 2 (full subadditive), G3/G2 = G4/G2 = 0.5", 2.0, 2.0, 0.5, 0.5)
# ------------------------------------------------ edges with mode 3 applied through ratios at l_m = 8
print("\n(6) U edge (W <= 0.0459) with the double-twist ratios of l_m = 8 applied at all l_m (assumes q = delta_11/delta_10 independent of l_m near the edge); bracket of l_m = integer points; MC median [16,84]")
def Wcurve(n, mode3):
    pts = []
    for (nn, b), _ in sorted({((k[0], k[1]), 0) for k in V if k[0] == n and k[2] == "G2"}.__iter__() if False else []): pass
    return pts
def edge(n, scale="lm", variant="meas3"):
    bs = sorted({k[1] for k in V if k[0] == n and k[2] in ("G1", "G2")}, key=lambda b: lm(n, b))
    pts = []
    for b in bs:
        if not all((n, b, g) in V for g in ("G1", "G2")): continue
        s = {g: sample(n, b, g) for g in ("G1", "G2", "G3", "G4")}
        for g in ("G3", "G4"):
            if s[g] is None: s[g] = np.zeros(NMC)
        qa = Q[n][0] if n in Q else 2.0; qb = Q[n][2] if n in Q else 2.0
        if variant == "meas3":
            D1 = (2 + qa) * s["G1"]; D2 = s["G2"] * (1 + qb) + s["G3"]
        else: D1 = 4 * s["G1"]; D2 = 2 * (s["G2"] + s["G3"])
        W = 8 * nl(D1 / 4) + 4 * nl(D2 / 4) + 2 * nl(s["G4"])
        pts.append((lm(n, b) if scale == "lm" else 4 * n / b, W))
    pts.sort(key=lambda p: p[0]); med = [np.median(p[1]) for p in pts]
    for i in range(len(pts) - 1):
        if med[i] > WTHR >= med[i + 1]:
            (x0, a), (x1, c) = pts[i], pts[i + 1]; ok = (a > WTHR) & (c < WTHR) & (c > 0)
            f = np.log(a[ok] / WTHR) / np.log(a[ok] / c[ok]); e = x0 + f * (x1 - x0)
            return float(np.median(e)), float(np.percentile(e, 16)), float(np.percentile(e, 84))
    return None
EDG = {}
print(f"{'n':>2} | {'W_hi subadditive l_m':>24} {'l':>22} | {'W with measured mode 3: l_m':>30} {'l':>22}")
for n in (4, 6, 8):
    r = [edge(n, sc, v) for v in ("sub", "meas3") for sc in ("lm", "l")]
    EDG[n] = r
    f = lambda x: f"{x[0]:.3f} [{x[1]:.3f},{x[2]:.3f}]"
    print(f"{n:>2} | {f(r[0]):>24} {f(r[1]):>22} | {f(r[2]):>30} {f(r[3]):>22}")
# n = 12 edge estimate from the single point l_m = 8 and the n = 8 slope of ln W
print("\n   n = 12: only l_m = 8 measured -> edge estimated by extrapolation with the n = 8 slope d ln W/d l_m (7 -> 8, measured-mode-3 W) [S]")
s8_7 = {g: sample(8, 5.3093, g) for g in ("G1", "G2", "G3", "G4")}; s8_8 = {g: sample(8, 4.7283, g) for g in ("G1", "G2", "G3", "G4")}
def Wm(s, n):
    qa, qb = Q[8][0], Q[8][2]
    return 8 * nl((2 + qa) * s["G1"] / 4) + 4 * nl((s["G2"] * (1 + qb) + s["G3"]) / 4) + 2 * nl(s["G4"])
sl = np.log(np.median(Wm(s8_7, 8)) / np.median(Wm(s8_8, 8))); print(f"   slope = {sl:.2f} per unit l_m")
for name, p in res12.items():
    for sc_, (lo, med, hi) in (("l_m", (p[0], p[1], p[2])),):
        print(f"   {name}: edge l_m = 8 + ln(W/0.0459)/slope = {8 + math.log(med / WTHR) / sl:.2f} [{8 + math.log(lo / WTHR) / sl:.2f}, {8 + math.log(hi / WTHR) / sl:.2f}]")
def beta_of(n, lmv):
    A = 1.586 * lmv; return (6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
print("   nominal l = 4n/beta at those l_m (n = 12): " + ", ".join(f"l_m = {x:.2f} -> l = {4*12/beta_of(12, x):.2f}" for x in (7.7, 7.8, 7.9, 8.0)))
print("\n   kappa(8->12) and kappa(6->12) from the slope (delta_12 is below the measured n = 8 and n = 6 curves, so a direct inversion is out of range): kappa = 1 + shift/8, shift = ln(delta_coarse/delta_12)/slope_coarse")
for nc, (p7, p8) in ((8, ("5.3093", "4.7283")), (6, ("4.1442", "3.7032"))):
    sl_c = math.log(V[(nc, float(p7), "G2")]["d"] / V[(nc, float(p8), "G2")]["d"]); dc = V[(nc, float(p8), "G2")]; d12 = V[(12, 6.7525, "G2")]
    r = d12["d"] / dc["d"]; sr = r * math.hypot(d12["e"] / d12["d"], dc["e"] / dc["d"]); sh = -math.log(r) / sl_c; ssh = (sr / r) / sl_c
    print(f"   {nc}->12: delta ratio {r:.2f} ± {sr:.2f}; slope {sl_c:.2f}; shift {sh:+.2f} ± {ssh:.2f} l_m; kappa = {1 + sh/8:.3f} ± {ssh/8:.3f}")
json.dump({str(k): v for k, v in V.items()}, open(os.path.join(here, "map8_deltas.json"), "w"), indent=1)

# ================================================= SECTION 8 additions: l_m = 9 (n = 4, 6, 8, 12), trend with n, W at l_m = 9
print("\n\n######## SECTION 8: l_m = 9 ########")
print("(7) delta at l_m = 9 (official Simpson, 17 nodes, all chains pooled); n = 12: beta = 6.0803 (complete)")
print(f"{'n':>2} {'beta':>7} {'l_m':>5} | {'G1':>16} {'G2':>16} {'G3':>16} {'G4':>16}   min blocks")
for n, b in B9.items():
    cells = [f"{V[(n,b,g)]['d']:8.5f}±{V[(n,b,g)]['e']:.5f}" if (n, b, g) in V else f"{'--':>16}" for g in ("G1", "G2", "G3", "G4")]
    print(f"{n:>2} {b:7.4f} {lm(n,b):5.2f} | " + " ".join(cells) + f"   {min(V[(n,b,g)]['nb'] for g in ('G1','G2','G3','G4') if (n,b,g) in V)}")
def wmean(vals):
    d = np.array([x[0] for x in vals]); e = np.array([x[1] for x in vals]); w = 1 / e**2; m = (w * d).sum() / w.sum(); s = 1 / math.sqrt(w.sum())
    return m, s, float((((d - m) / e) ** 2).sum()), len(vals) - 1
from scipy.stats import chi2 as _chi2
print("\n(8) trend with n (constant-in-n fits; error = stat + |Simpson - trapezoid|)")
for lmv, BB, ns_list in ((8, B8, ((4, 6, 8, 12), (6, 8, 12), (8, 12))), (9, B9, ((4, 6, 8, 12), (6, 8, 12), (8, 12)))):
    for g in ("G1", "G2"):
        for ns in ns_list:
            vals = [(V[(n, BB[n], g)]["d"], V[(n, BB[n], g)]["e"]) for n in ns if (n, BB[n], g) in V]
            m, s, c2, dof = wmean(vals); print(f"   l_m = {lmv} {g}: constant fit over n = {ns}: mean = {m:.5f} ± {s:.5f}, chi2 = {c2:.1f}/{dof} (p = {1-_chi2.cdf(c2, dof):.3f})")
        # linear in 1/n^2 (weighted LSQ)
        ns = [n for n in (4, 6, 8, 12) if (n, BB[n], g) in V]; x = np.array([1 / n**2 for n in ns]); y = np.array([V[(n, BB[n], g)]["d"] for n in ns]); e = np.array([V[(n, BB[n], g)]["e"] for n in ns])
        A = np.vstack([np.ones_like(x), x]).T / e[:, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (y / e)
        print(f"   l_m = {lmv} {g}: linear in 1/n^2: delta(inf) = {p[0]:.5f} ± {math.sqrt(cov[0,0]):.5f}, slope = {p[1]:.4f} ± {math.sqrt(cov[1,1]):.4f}  (chi2 = {(((y - A.T.T @ p * 0) ).size and float((((A @ p) - y / e) ** 2).sum())):.1f}/{len(ns)-2})")
print("   ratio delta(l_m = 9)/delta(l_m = 8), G2 (same n):  " + ";  ".join(f"n={n}: {V[(n,B9[n],'G2')]['d']/V[(n,B8[n],'G2')]['d']:.3f} ± {abs(V[(n,B9[n],'G2')]['d']/V[(n,B8[n],'G2')]['d'])*math.hypot(V[(n,B9[n],'G2')]['e']/V[(n,B9[n],'G2')]['d'], V[(n,B8[n],'G2')]['e']/V[(n,B8[n],'G2')]['d']):.3f}" for n in (4, 6, 8, 12)))
print("   ratio G2(n = 12)/G2(n = 4) at l_m = 8: %.2f ± %.2f ; at l_m = 9: %.2f ± %.2f" % tuple(x for l_, BB in ((8, B8), (9, B9)) for x in (V[(12, BB[12], 'G2')]['d'] / V[(4, BB[4], 'G2')]['d'], abs(V[(12, BB[12], 'G2')]['d'] / V[(4, BB[4], 'G2')]['d']) * math.hypot(V[(12, BB[12], 'G2')]['e'] / V[(12, BB[12], 'G2')]['d'], V[(4, BB[4], 'G2')]['e'] / V[(4, BB[4], 'G2')]['d']))))
print("   n-dependence of G2 predicted by the string-model scaling is nil at fixed l_m (flat); the data at l_m = 8 (n = 4..12) are flat, at l_m = 9 only n = 4 -> 6 is resolved (0.00174 vs 0.00047): see README")
# W at l_m = 9
print("\n(9) W at l_m = 9, delta >= 0 truncated MC; D1, D2 with q = delta_11/delta_10 ratios measured at l_m = 8 (n = 4, 6, 8) and the n = 8 ratios for n = 12 [S]; 'sub' = fully subadditive (q = 2). G3, G4 as measured at l_m = 9.")
for n in (4, 6, 8, 12):
    b = B9[n]; s = {g: sample(n, b, g) for g in ("G1", "G2", "G3", "G4")}
    for lab, qa, qb in (("q measured l_m=8", (Q[n][0] if n in Q else Q[8][0]), (Q[n][2] if n in Q else Q[8][2])), ("sub (q=2)", 2.0, 2.0)):
        D1 = (2 + qa) * s["G1"]; D2 = s["G2"] * (1 + qb) + s["G3"]
        W = 8 * nl(D1 / 4) + 4 * nl(D2 / 4) + 2 * nl(s["G4"]); p = np.percentile(W, [16, 50, 84, 97.7])
        print(f"   n = {n:>2} {lab:<18} W = {p[1]:.4f} [{p[0]:.4f},{p[2]:.4f}]  97.7 % = {p[3]:.4f};  P(W <= 0.0459) = {np.mean(W <= WTHR):.3f}")
print("   (the truncation at 0 sets a noise floor: at n = 12, sigma(delta) ~ 1e-3 gives W ~ 0.02-0.03 even for delta = 0; W(l_m = 9) therefore cannot pin the edge from below)")
print("   n = 12 edge: l_m = 8 scenario estimates (7.66-8.05, above) are unchanged; the l_m = 9 data only bracket it from above: P(W(9) <= 0.0459) as printed.  No new l_m between 8 and 9 is measured.")
json.dump({str(k): v for k, v in V.items()}, open(os.path.join(here, "map8_deltas.json"), "w"), indent=1)
