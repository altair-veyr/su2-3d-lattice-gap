#!/usr/bin/env python3
"""SECTION 7 (14 Dec 2026): copy of astra_check.py reading map7_deltas.json (complete n = 12 data) + n = 12 section at the end. Original header: SECTION 6 (12 Dec 2026): check of the Astra criterion (osare-astra-2/README.md §3, P3) with the measured flux energies, twists and half-time traces.  [numerico + modello; non rivisto]
Criterion (as read in osare-astra-2 §3):  A_i from l_i = L_i (measured, = log Z(n/2) - 1/4 log Z(2n) = the integrated L of nS_analyze2): A <- e^{4 l/3} - 1, five times A <- min(A, e^l (1+A^4)^(1/4) - 1);
  U(g) = -2 log(1 - Y/2) + sum_i w_i log(1 + A_i e^{-g/2}),  w = (8,4,2),  Y = sum_i w_i y_i (y_i = 1 - p_{0,i}) = 4a + 2e + b + c + f + 2d  (mode 3 measured, l_m = 8)  or  8a + 2b + 2c + 2d  (subadditive, no mode 3, l_m = 9);
  P3 holds if U(g) <= 0.05 with g a COMMON lower bound of n E_j over the neutral excited levels of the three slices.  (a, b, c, d, e, f = delta of G1, G2, G3, G4, G1d, G2d.)
Neutral first excited level: E1^0 = min(E_G(0++, measured), 2 E_Fx, 2 E_Fy (two torelons of the same flux = zero total flux, measured torelon energies), model: 0++* = 6.83 gf, 2+- = 7.8 gf, x+y+diag triple); n E1^0 per slice, g = min over slices.
Usage: .venv/bin/python coverage-map/astra7.py > coverage-map/out7_astra.txt"""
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
for k, v in json.load(open(os.path.join(here, "map7_deltas.json"))).items():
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

# ------------------------------------------------ SECTION 7: n = 12 (no spectrum, no half-time traces, no complete l_m = 9 twist group)  [S]
print("\n(3) n = 12 [S]: NOT evaluable at l_m = 9 (no complete twist group at beta = 6.0803: jobs_n12l9 running; no spectrum or n_S at n = 12). What the complete l_m = 8 data give:")
b12 = 6.7525; a, bb, c = (V[(12, b12, x)] for x in ("G1", "G2", "G3"))
print(f"   n = 12, l_m = 8: G1 = {a['d']:.5f} ± {a['e']:.5f}, G2 = {bb['d']:.5f} ± {bb['e']:.5f}, G3 = {c['d']:.5f} ± {c['e']:.5f}; G4, G1d, G2d NOT measured")
L8 = [Lmeas(8, Lx, Ly, 4.7283) for (Lx, Ly) in SL(8)]; print("   proxy L_i (n = 8, beta = 4.7283, l_m = 8, measured n_S): " + ", ".join("%.3f±%.3f" % x for x in L8 if x))
for name, dfrac in (("G4 = 0 (string model)", 0.0), ("G4 = 0.5 G2 (pessimistic)", 0.5), ("G4 = G2 (very pessimistic)", 1.0)):
    Y = 8 * a["d"] + 2 * bb["d"] + 2 * c["d"] + 2 * dfrac * bb["d"]; sY = math.sqrt((8 * a["e"]) ** 2 + (2 * bb["e"]) ** 2 + (2 * c["e"]) ** 2 + (2 * dfrac * bb["e"]) ** 2)
    tw = lambda y: -2 * math.log(1 - y / 2)
    line = f"   subadditive Y = 8a+2b+2c+2d, {name}: Y = {Y:.4f} ± {sY:.4f}; twist term -2log(1-Y/2) = {tw(Y):.4f} (+2s: {tw(Y+2*sY):.4f}; budget 0.05)"
    if all(L8) and tw(Y + 2 * sY) < 0.05:
        l0 = [x[0] for x in L8]; l2 = [x[0] + 2 * x[1] for x in L8]
        line += f"; g_* = {gstar(Y, l0):.2f}, g_*(+2) = {gstar(Y + 2 * sY, l2):.2f} with n = 8 L_i as proxy [S]"
    print(line)
print(f"   model n E_1^0 (0++ = 4.72 sqrt(sigma), gf = 1) = {4.72*0.3351*8:.2f} at l_m = 8 and {4.72*0.3351*9:.2f} at l_m = 9 for ANY n (a sqrt(sigma) = 0.3351 l_m/n) [S]; no n = 12 spectrum job exists (jobs_flux.txt has n = 4, 6 only)")
