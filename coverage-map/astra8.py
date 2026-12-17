#!/usr/bin/env python3
"""SECTION 7 (14 Dec 2026): copy of astra_check.py reading map8_deltas.json (complete n = 12 data) + n = 12 section at the end. Original header: SECTION 6 (12 Dec 2026): check of the Astra criterion (osare-astra-2/README.md §3, P3) with the measured flux energies, twists and half-time traces.  [numerico + modello; non rivisto]
Criterion (as read in osare-astra-2 §3):  A_i from l_i = L_i (measured, = log Z(n/2) - 1/4 log Z(2n) = the integrated L of nS_analyze2): A <- e^{4 l/3} - 1, five times A <- min(A, e^l (1+A^4)^(1/4) - 1);
  U(g) = -2 log(1 - Y/2) + sum_i w_i log(1 + A_i e^{-g/2}),  w = (8,4,2),  Y = sum_i w_i y_i (y_i = 1 - p_{0,i}) = 4a + 2e + b + c + f + 2d  (mode 3 measured, l_m = 8)  or  8a + 2b + 2c + 2d  (subadditive, no mode 3, l_m = 9);
  P3 holds if U(g) <= 0.05 with g a COMMON lower bound of n E_j over the neutral excited levels of the three slices.  (a, b, c, d, e, f = delta of G1, G2, G3, G4, G1d, G2d.)
Neutral first excited level: E1^0 = min(E_G(0++, measured), 2 E_Fx, 2 E_Fy (two torelons of the same flux = zero total flux, measured torelon energies), model: 0++* = 6.83 gf, 2+- = 7.8 gf, x+y+diag triple); n E1^0 per slice, g = min over slices.
Usage: .venv/bin/python coverage-map/astra8.py > coverage-map/out8_astra.txt"""
import os, re, sys, json, math, csv
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import twistlib as T
W = (8, 4, 2); BETAS = [2.0719, 2.2301, 2.4216, 2.6585, 2.96, 3.3579, 2.8507, 3.0798, 3.7032, 4.1442, 4.7283, 5.3093, 4.2744]
snap = lambda b: min(BETAS, key=lambda x: abs(x - b))
def beta_of(n, lm):
    A = 1.586 * lm; return round((6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A), 4)
asig = lambda n, lm: 0.3351 * lm / n
# ---------------- energies
RE = re.compile(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(G|Fx|Fy)\s+(\S+)\s+(\S+)(?:\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(.*))?$")
EN = {}
for n in (4, 6):
    for line in open(os.path.join(here, f"out4_flux_energies_n{n}.txt")):
        m = RE.match(line)
        if m and m[6] != "-" and m[8] is not None:
            EN.setdefault((int(m[1]), int(m[2]), snap(float(m[4]))), {})[m[5]] = (float(m[7]), float(m[8]), (m[12] or "").strip().startswith("ok"))
def E10(n, lm, Lx, Ly):
    b = beta_of(n, lm); d = EN.get((Lx, Ly, b), {}); a = asig(n, lm)
    cands = []; flags = []
    if "G" in d: cands.append(("0++", d["G"][0], d["G"][1])); flags.append(not d["G"][2])
    for cl, L in (("Fx", Lx), ("Fy", Ly)):
        if cl in d and d[cl][0] > 0 and 0.5 < d[cl][0] / (a * math.sqrt(max((L * a) ** 2 - math.pi / 3, 1e-9))) < 1.5: cands.append((f"2E_{cl}", 2 * d[cl][0], 2 * d[cl][1])); flags.append(not d[cl][2])
    if not cands: return None
    e = min(cands, key=lambda c: c[1])
    # model neutrals above (0++*, 2+-): scaled with gf of the same slice
    gf = d["G"][0] / (4.72 * a) if "G" in d else 1.0
    mod = min(6.83 * gf, 7.8 * gf) * a
    return dict(E=min(e[1], mod), err=e[2], which=e[0] if e[1] <= mod else "model 0++*", nE=n * min(e[1], mod), enE=n * e[2], unverified=any(flags[:1]) if e[0] == "0++" else (e[0] != "0++" and any(flags)), gf=gf, cands=cands)
SL = lambda n: ((n, n), (2 * n, n), (2 * n, 2 * n))
print("(1) n E_1^0 per slice (lattice energies x n; first NEUTRAL excited level = min(0++ measured, 2 x torelon measured; 0++*, 2+- from the model above them)).  '*' = 2-point effective mass (an upper limit of E_0: NOT a valid lower bound)")
print(f"{'n':>2} {'l_m':>4} | " + " | ".join(f"{'slice '+str(a)+'x'+str(b)+' (n E_1^0, level)':>34}" for a, b in ((1, 1), (2, 1), (2, 2))) + " |   g = min over slices")
G = {}
for n in (4, 6):
    for lm in (8, 9, 10, 11):
        cells = []; vals = []
        for (Lx, Ly) in SL(n):
            r = E10(n, lm, Lx, Ly)
            if r is None: cells.append(f"{'n/a':>34}"); continue
            cells.append(f"{r['nE']:7.2f} ± {r['enE']:.2f} {r['which']:<7}{'*' if r['unverified'] else ' '}" .rjust(34)); vals.append((r["nE"], r["enE"], r["unverified"]))
        g = min(vals) if len(vals) == 3 else None
        G[(n, lm)] = g
        print(f"{n:>2} {lm:>4} | " + " | ".join(cells) + " | " + (f"{g[0]:6.2f} ± {g[1]:.2f}{' *' if g[2] else ''}" if g else "incomplete"))
# model-only estimate n = 8 (no spectra): gf = sf = 1
print("   n = 8: no spectrum jobs. Model-only [S] (gf = sf = 1): n E_G = %.1f, 2 n E_F(n x n) = %.1f at l_m = 9 (a sqrt(sigma) = %.3f)" % (8 * 4.72 * asig(8, 9), 2 * 8 * asig(8, 9) * math.sqrt(max((8 * asig(8, 9)) ** 2 - math.pi / 3, 1e-9)), asig(8, 9)))
# ---------------- Astra criterion
nS = list(csv.DictReader(open(os.path.join(here, "out4_nS.csv"))))
def Lmeas(n, Lx, Ly, beta):
    r = [x for x in nS if int(x["Lx"]) == Lx and int(x["Ly"]) == Ly and int(x["tau"]) == n // 2 and abs(float(x["beta"]) - beta) < 6e-3]
    return (float(r[0]["L"]), float(r[0]["err"])) if r else None
V = {}
for k, v in json.load(open(os.path.join(here, "map8_deltas.json"))).items():
    n, b, g = k.strip("()").replace("'", "").split(", "); V[(int(n), round(float(b), 4), g)] = v
def Aof(l):
    A = math.exp(4 * l / 3) - 1
    for _ in range(5): A = min(A, math.exp(l) * (1 + A ** 4) ** 0.25 - 1)
    return A
def Uof(Y, Ls, g):
    As = [Aof(l) for l in Ls]; return -2 * math.log(1 - Y / 2) + sum(w * math.log(1 + A * math.exp(-g / 2)) for w, A in zip(W, As))
def gstar(Y, Ls, target=0.05):
    if -2 * math.log(1 - Y / 2) >= target: return float("inf")
    lo, hi = 0.0, 80.0
    for _ in range(80):
        m = 0.5 * (lo + hi)
        if Uof(Y, Ls, m) > target: lo = m
        else: hi = m
    return hi
def Ycalc(n, lm):
    b = beta_of(n, lm); v = lambda g: V.get((n, b, g))
    a, bb, c, d = (v(x) for x in ("G1", "G2", "G3", "G4"))
    if not all((a, bb, c, d)): return None
    e, f = v("G1d"), v("G2d")
    if e and f:   # mode 3 measured
        Y = 4 * a["d"] + 2 * e["d"] + bb["d"] + c["d"] + f["d"] + 2 * d["d"]; s = math.sqrt((4 * a["e"]) ** 2 + (2 * e["e"]) ** 2 + bb["e"] ** 2 + c["e"] ** 2 + f["e"] ** 2 + (2 * d["e"]) ** 2); mode = "mode 3 measured"
    else:
        Y = 8 * a["d"] + 2 * bb["d"] + 2 * c["d"] + 2 * d["d"]; s = math.sqrt((8 * a["e"]) ** 2 + (2 * bb["e"]) ** 2 + (2 * c["e"]) ** 2 + (2 * d["e"]) ** 2); mode = "subadditive (no mode 3)"
    return Y, s, mode
print("\n(2) Astra criterion P3 with OUR data: Y (twists), L_i (half-time traces n_S), g_* (U(g_*) = 0.05) at the centre and at +2 (Y and all L_i raised by 2 published errors), against g = min_S n E_1^0")
print(f"{'n':>2} {'l_m':>4} | {'Y ± s':>16} {'mode':<24} | {'L_i (n x n, 2n x n, 2n x 2n)':<34} | {'g_*':>6} {'g_* +2':>7} | {'Astra table g_*, +2':>20} | {'g measured':>14} | {'U(g) centre':>11} {'U(g-2s) at +2':>14} | P3 ?")
ASTRA = {(4, 8): (12.64, float("inf")), (6, 8): (9.52, 11.09), (8, 8): (15.04, float("inf")), (4, 9): (7.73, 9.19), (6, 9): (7.53, 9.55), (8, 9): (6.96, 10.13)}
for lm in (8, 9, 10, 11):
    for n in (4, 6, 8):
        if Ycalc(n, lm) is None: continue
        Y, sY, mode = Ycalc(n, lm); b = beta_of(n, lm)
        Ls = [Lmeas(n, Lx, Ly, b) for (Lx, Ly) in SL(n)]
        if None in Ls: print(f"{n:>2} {lm:>4} | n_S missing"); continue
        l0 = [x[0] for x in Ls]; l2 = [x[0] + 2 * x[1] for x in Ls]
        gs0 = gstar(Y, l0); gs2 = gstar(Y + 2 * sY, l2)
        g = G.get((n, lm)); at = ASTRA.get((n, lm))
        if g:
            U0 = Uof(Y, l0, g[0]); U2 = Uof(Y + 2 * sY, l2, g[0] - 2 * g[1]); ok = ("YES" if U2 <= 0.05 else ("centre only" if U0 <= 0.05 else "NO")) + (" (unverified fit)" if g[2] else "")
            gcell = f"{g[0]:6.2f} ± {g[1]:.2f}"
        else:
            U0 = U2 = float("nan"); ok = "g not measured (n = 8)"; gcell = "n/a"
        print(f"{n:>2} {lm:>4} | {Y:7.4f} ± {sY:.4f} {mode:<24} | " + ", ".join(f"{x[0]:.3f}±{x[1]:.3f}" for x in Ls).ljust(34) + f" | {gs0:6.2f} {gs2:7.2f} | " + (f"{at[0]:6.2f}, {at[1]:6.2f}" if at else "").rjust(20) + f" | {gcell:>14} | {U0:11.4f} {U2:14.4f} | {ok}")
print("\n   thresholds: g_*(+2) at l_m = 9 are 9.19 / 9.55 / 10.13 for n = 4 / 6 / 8 (Astra); 'next lemma' n E_1^0 >= 11.")
print("   margin of each slice at l_m = 9 against 9.19 / 9.55 / 11 (n = 4, 6):")
for n, thr in ((4, 9.19), (6, 9.55)):
    for (Lx, Ly) in SL(n):
        r = E10(n, 9, Lx, Ly)
        if r: print(f"     n={n} slice {Lx}x{Ly}: n E_1^0 = {r['nE']:.2f} ± {r['enE']:.2f} ({r['which']}{', 2-point fit' if r['unverified'] else ''}): margin to {thr}: {r['nE']-thr:+.2f}; to 11: {r['nE']-11:+.2f}")


# ------------------------------------------------ SECTION 8: n = 12, l_m = 9 (complete single-twist groups G1-G4; NO mode 3, NO spectrum, NO half-time trace at n = 12)  [N/S]
from scipy.stats import truncnorm
rng = np.random.default_rng(8)
print("\n(3) n = 12, l_m = 9 (beta = %.4f): twist term from the COMPLETE single-twist data (17 nodes, all chains pooled); gap term and L_i NOT measured at n = 12 -> proxies [S]" % beta_of(12, 9))
b12 = beta_of(12, 9); v = {g: V[(12, b12, g)] for g in ("G1", "G2", "G3", "G4")}
for g, x in v.items(): print(f"   delta_{g} = {x['d']:+.5f} ± {x['e']:.5f}   (min blocks {x['nb']})")
Y = 8 * v["G1"]["d"] + 2 * v["G2"]["d"] + 2 * v["G3"]["d"] + 2 * v["G4"]["d"]
sY = math.sqrt((8 * v["G1"]["e"]) ** 2 + (2 * v["G2"]["e"]) ** 2 + (2 * v["G3"]["e"]) ** 2 + (2 * v["G4"]["e"]) ** 2)
tw = lambda y: -2 * math.log(1 - y / 2)
# truncated (delta >= 0 [D]) Monte Carlo of Y
def tr(x, N=200000): return truncnorm.rvs((0 - x["d"]) / x["e"], np.inf, loc=x["d"], scale=x["e"], size=N, random_state=rng)
Ymc = 8 * tr(v["G1"]) + 2 * tr(v["G2"]) + 2 * tr(v["G3"]) + 2 * tr(v["G4"]); q = np.percentile(Ymc, [50, 84, 97.7, 99.9])
print(f"   subadditive Y = 8a+2b+2c+2d (untruncated central) = {Y:+.4f} ± {sY:.4f};  +2 sigma = {Y+2*sY:.4f} (twist term {tw(max(Y+2*sY,0)):.4f} of the budget 0.05)")
print(f"   with delta >= 0 [D] (truncated normals): median Y = {q[0]:.4f}, 84% = {q[1]:.4f}, 97.7% = {q[2]:.4f}, 99.9% = {q[3]:.4f}   [twist term alone: {tw(q[2]):.4f} at 97.7%]")
print("   (the same Y at l_m = 8 gave 0.033 ± 0.010 with G4 = 0 assumed, i.e. +2 sigma 0.053 > 0.05: at l_m = 9 the twist budget is no longer the bottleneck, but the error of Y (dominated by G3, G4: 2-3e-3 each, weight 2, and 8 x G1) is 0.012, larger than at l_m = 8 because G4 is now measured and noisy)")
# proxies for L_i: n = 8 and n = 6 at l_m = 9 measured n_S
for lab, n_p in (("n = 8", 8), ("n = 6", 6)):
    Ls = [Lmeas(n_p, Lx, Ly, beta_of(n_p, 9)) for (Lx, Ly) in SL(n_p)]
    if not all(Ls): print(f"   proxy L_i {lab}: not available"); continue
    l0 = [x[0] for x in Ls]; l2 = [x[0] + 2 * x[1] for x in Ls]
    print(f"   proxy L_i ({lab}, l_m = 9) = " + ", ".join("%.3f±%.3f" % x for x in Ls) + f":  g_*(Y centre = max(Y,0)) = {gstar(max(Y,0.0), l0):.2f};  g_*(+2: Y + 2 sY, L + 2 err) = {gstar(Y + 2 * sY, l2):.2f};  g_*(+2, Y at 97.7 % truncated = {q[2]:.4f}) = {gstar(q[2] + 0.0, l2):.2f}")
print("   Astra thresholds (+2) for comparison: 9.19 / 9.55 / 10.13 (n = 4, 6, 8, l_m = 9); next lemma 11.  n E_1^0 measured: n = 4: 12.35 ± 0.07, n = 6: 14.29 ± 0.06 (l_m = 9, Section 6); n = 12: NOT measured (model [S] 14.2).")
print("   => n = 12, l_m = 9: the twist part of P3 is satisfied numerically at +2 sigma (twist term <= %.3f <= 0.05) but g (neutral gap) and L_i are not measured at n = 12: P3 is NOT verifiable at n = 12; it is a prediction with n = 6/8 proxies." % tw(max(Y + 2 * sY, 0)))
