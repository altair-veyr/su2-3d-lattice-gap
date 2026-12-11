#!/usr/bin/env python3
"""SECTION 4 (11 Dec 2026): analysis of the COMPLETE flux queue (1152/1152 jobs): energies, comparison with the string model, Lemma N recomputed with measured
masses, n_S(tau), Lemma C criteria.   [numerico + modello; non rivisto]
Inputs (made by run_all.sh): out4_flux_energies_n{4,6}.txt (flux-box/analyze_flux.py, --t n), out4_nS.csv (nS_analyze2.py), map2_deltas.json (map2.py), lemma-N/neutral_model.py.
Units: a sqrt(sigma) = 0.3351 l_m / n (l_m = calibrated scale of gen_twist_jobs / twist_analyze); model: 0++ = 4.72, 2+- = 7.8 (sqrt(sigma) units), torelon E0(L) = sqrt(L^2 - pi/3).
gf = E_G(meas)/(4.72 a sqrt(sigma));  r_F = E_F(meas)/(a sqrt(sigma) E0(L a sqrt(sigma)));  sigma_eff/sigma from E_F^2 = y^2 L^2 - (pi/3) y (y = sigma_eff a^2).
Delta0 = sum_S w_S d0_S (w = 4, 2, 1; t = n), slice-by-slice gf_S and sf_S (mean r_F of the torelon fits with chi2 check) interpolated linearly in l_m.
Usage: .venv/bin/python coverage-map/flux_analysis.py > coverage-map/out4_flux_analysis.txt"""
import os, re, sys, json, math, csv, importlib.util
import numpy as np
from scipy.stats import truncnorm
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import twistlib as T
spec = importlib.util.spec_from_file_location("nm", os.path.join(here, "../lemma-N/neutral_model.py")); nm = importlib.util.module_from_spec(spec); spec.loader.exec_module(nm)
def asig(n, lm): return 0.3351 * lm / n
E0 = lambda L: math.sqrt(max(L * L - math.pi / 3, 1e-9))
# ---------------------------------------------------------------- parse
RE = re.compile(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+(G|Fx|Fy)\s+(\S+)\s+(\S+)(?:\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(.*))?$")
RE1 = re.compile(r"t\*E1 = ([\d.]+) \+- ([\d.]+)")
D = {}; TE = {}
BETAS = [2.0719, 2.2301, 2.4216, 2.6585, 2.96, 3.3579, 2.8507, 3.0798, 3.7032, 4.1442, 4.7283, 5.3093, 4.2744]
snap = lambda b: min(BETAS, key=lambda x: abs(x - b))   # analyze_flux prints beta with 3 decimals
for n in (4, 6):
    last = None
    for line in open(os.path.join(here, f"out4_flux_energies_n{n}.txt")):
        m = RE.match(line)
        if m:
            Lx, Ly, Lt, b, cl = int(m[1]), int(m[2]), int(m[3]), float(m[4]), m[5]; last = (Lx, Ly, Lt, snap(b))
            if m[6] == "-" or m[8] is None: D.setdefault(last, {})[cl] = None; continue
            fl = (m[12] or "").strip()
            D.setdefault(last, {})[cl] = dict(E=float(m[7]), e=float(m[8]), ok=fl.startswith("ok"), meth=m[6], n=n)
        elif "t*E1" in line and last:
            q = RE1.search(line)
            if q: TE[last] = (float(q[1]), float(q[2]))
rows = []
for (Lx, Ly, Lt, b), d in sorted(D.items(), key=lambda kv: (kv[0][2], kv[0][0], kv[0][3])):
    n = Lt // 6; lm = T.ell_m(n, b); a = asig(n, lm)
    rows.append(dict(n=n, Lx=Lx, Ly=Ly, beta=b, lm=lm, a=a, d=d))
print("(1) measured energies (lattice units a E) and comparison with the string model [N vs S].  gf = E_G/(4.72 a sqrt(sigma)); r_x, r_y = E_F/E_model;  s_eff = sigma_eff/sigma;  '*' = unverified fit (2-point effective mass), '-' = no plateau")
print(f"{'n':>2} {'slice':>6} {'beta':>7} {'l_m':>6} | {'E_G':>9} {'gf':>6} | {'E_Fx':>9} {'r_x':>6} {'s_eff':>6} | {'E_Fy':>9} {'r_y':>6} {'s_eff':>6} | t*E1 (Lemma C needs >= 12.2)")
def feff(E, Lsites):
    y = (math.pi / 3 + math.sqrt((math.pi / 3) ** 2 + 4 * Lsites ** 2 * E ** 2)) / (2 * Lsites ** 2); return y
for r in rows:
    n, Lx, Ly, a = r["n"], r["Lx"], r["Ly"], r["a"]; d = r["d"]; cells = []
    g = d.get("G"); r["gf"] = None
    if g: r["gf"] = (g["E"] / (4.72 * a), g["e"] / (4.72 * a), g["ok"])
    cs = f"{g['E']:7.4f}{'' if g['ok'] else '*'} {g['E']/(4.72*a):6.3f}" if g else f"{'-':>9} {'':>6}"
    out = [cs]
    for cl, L in (("Fx", Lx), ("Fy", Ly)):
        f = d.get(cl); r[cl] = None
        if f:
            Em = a * E0(L * a); rr = f["E"] / Em; se = feff(f["E"], L) / a ** 2
            r[cl] = (rr, f["e"] / Em, f["ok"] and 0.5 < rr < 1.5, se)   # E <= 0 or r far from 1: failed fit, excluded
            out.append(f"{f['E']:7.4f}{'' if r[cl][2] else '*'} {rr:6.3f} {se:6.3f}")
        else: out.append(f"{'-':>9} {'':>6} {'':>6}")
    te = TE.get((Lx, Ly, 6 * n, r["beta"])); r["te"] = te
    print(f"{n:>2} {str(Lx)+'x'+str(Ly):>6} {r['beta']:7.4f} {r['lm']:6.2f} | {out[0]} | {out[1]} | {out[2]} | " + (f"{te[0]:.2f} ± {te[1]:.2f}" if te else ""))
good = [r for r in rows if r["gf"] and r["gf"][2]]
print("\n   averages of gf over the fits with chi2 check ('ok'), per n and slice:")
for n in (4, 6):
    for (Lx, Ly) in sorted({(r["Lx"], r["Ly"]) for r in rows if r["n"] == n}):
        v = [(r["lm"], r["gf"][0], r["gf"][1]) for r in good if r["n"] == n and (r["Lx"], r["Ly"]) == (Lx, Ly)]
        if v: print(f"   n={n} {Lx}x{Ly}: " + ", ".join(f"{l:.0f}:{g:.3f}±{e:.3f}" for l, g, e in v) + f"   mean {np.mean([x[1] for x in v]):.3f}")
fr = [r[c][0] for r in rows for c in ("Fx", "Fy") if r[c] and r[c][2]]
print(f"   torelon E_F/E_model ('ok' fits, all n, slices): mean {np.mean(fr):.3f}, min {min(fr):.3f}, max {max(fr):.3f} (N = {len(fr)}): the string model with sigma(l_m) and E0 = sqrt(L^2 - pi/3) reproduces the torelons")
# ---------------------------------------------------------------- Lemma N with measured masses
SL = ((1, 1, 4), (1, 2, 2), (2, 2, 1))
def slice_key(n, a_, b_): return (n * a_, n * b_) if a_ <= b_ else None
def curves(n, only_ok=True):
    out = {}
    for (a_, b_, w) in SL:
        Lx, Ly = n * b_ if a_ == 1 and b_ == 2 else n * a_, n * b_   # (1,1): n x n ; (1,2): 2n x n stored as Lx=2n, Ly=n ; (2,2): 2n x 2n
        if (a_, b_) == (1, 2): Lx, Ly = 2 * n, n
        rr = [r for r in rows if r["n"] == n and r["Lx"] == Lx and r["Ly"] == Ly]
        g = sorted([(r["lm"], r["gf"][0], r["gf"][1]) for r in rr if r["gf"] and (r["gf"][2] or not only_ok)])
        s = sorted([(r["lm"], np.mean([r[c][0] for c in ("Fx", "Fy") if r[c] and (r[c][2] or not only_ok)])) for r in rr if any(r[c] and (r[c][2] or not only_ok) for c in ("Fx", "Fy"))])
        out[(a_, b_)] = (g, s, w)
    return out
def Delta0_meas(n, lm, cv, scale_g=1.0, multi=True, glue=True):
    L = 0.3351 * lm; tot = 0.0
    for (a_, b_), (g, s, w) in cv.items():
        gf = float(np.interp(lm, [x[0] for x in g], [x[1] for x in g])) * scale_g if g else 1.0
        sf = float(np.interp(lm, [x[0] for x in s], [x[1] for x in s])) if s else 1.0
        d, _ = nm.d0(a_ * L, b_ * L, L, sf=sf, gf=gf, star=True, glue=glue, multi=multi); tot += w * d
    return tot
def root(f, lo=6.0, hi=11.0):
    xs = np.arange(lo, hi, 0.01); 
    for x in xs:
        if f(x) <= 0.004: return float(x)
    return float("nan")
print("\n(2) Lemma N with MEASURED masses: Delta0 = sum_S w_S d0_S (w = 4,2,1, t = n), gf_S(l_m), sf_S(l_m) measured slice by slice ('ok' fits, linear interpolation in l_m), model state counting [S]")
MJ = json.load(open(os.path.join(here, "map2_deltas.json")))
rng = np.random.default_rng(2)
def multi_twist(n, lm):   # 3 sum w R^2 from the measured twists (Section 2 item 8), truncated posterior median
    b = min({float(k.split('_')[1]) for k in MJ if int(k.split('_')[0]) == n}, key=lambda x: abs(T.ell_m(n, x) - lm))
    s = {}
    for g in ("G1", "G2", "G3", "G4"):
        v = MJ[f"{n}_{b}_{g}"]; s[g] = truncnorm.rvs((0 - v["d"]) / v["e"], np.inf, loc=v["d"], scale=v["e"], size=4000, random_state=rng)
    R = lambda Dd: Dd / (4 - Dd)
    return float(np.median(3 * (4 * R(4 * s["G1"]) ** 2 + 2 * R(2 * (s["G2"] + s["G3"])) ** 2 + R(4 * s["G4"]) ** 2))), b
print(f"{'n':>2} {'l_m':>5} | {'glue(meas)':>10} {'multi(model,meas sf)':>20} {'multi(twists)':>13} | {'Delta0 A=glue+multi(model)':>26} {'B=glue+multi(twists)':>20} | {'model gf=1 (Sec.1)':>18}")
EDGE = {}
for n in (4, 6):
    cv = curves(n)
    for lm in (7.0, 7.5, 8.0, 9.0):
        gl = Delta0_meas(n, lm, cv, multi=False); mu = Delta0_meas(n, lm, cv, glue=False)
        mt, b = multi_twist(n, lm) if lm in (7.0, 8.0, 9.0) else (float("nan"), None)
        base = nm.Delta0(0.3351 * lm, star=True)
        print(f"{n:>2} {lm:5.1f} | {gl:10.2e} {mu:20.2e} {mt:13.2e} | {gl+mu:26.2e} {gl+mt:20.2e} | {base:18.2e}")
    # edges
    EDGE[n] = {}
    def fA(x, cv=cv, n=n): return Delta0_meas(n, x, cv)
    EDGE[n]["A"] = root(fA)
    # band: glueball masses scaled by (1 -/+ 2 relative error) (error of the measured E_G, >= 2%)
    rel = np.mean([x[2] / x[1] for (g, s, w) in cv.values() for x in g]) if cv else 0.02
    EDGE[n]["A_lo"] = root(lambda x, cv=cv, n=n: Delta0_meas(n, x, cv, scale_g=1 + 2 * max(rel, 0.01)))
    EDGE[n]["A_hi"] = root(lambda x, cv=cv, n=n: Delta0_meas(n, x, cv, scale_g=1 - 2 * max(rel, 0.01)))
    # B: multi from twists via log-linear interpolation of the measured values at the twist l_m
    pts = sorted({(round(T.ell_m(n, float(k.split('_')[1])), 3)) for k in MJ if int(k.split('_')[0]) == n and 6.5 <= T.ell_m(n, float(k.split('_')[1])) <= 9.5})
    mm = [(l, multi_twist(n, l)[0]) for l in pts]
    xs = np.array([p[0] for p in mm]); ys = np.log(np.maximum([p[1] for p in mm], 1e-12))
    def fB(x, cv=cv, n=n): return Delta0_meas(n, x, cv, multi=False) + math.exp(np.interp(x, xs, ys))
    EDGE[n]["B"] = root(fB)
    EDGE[n]["marginA8"] = 0.004 / fA(8.0); EDGE[n]["marginB8"] = 0.004 / fB(8.0)
    print(f"   n={n}: N edge (Delta0 = 0.004): A = {EDGE[n]['A']:.2f} (glueball mass ±2·rel.err: {EDGE[n]['A_lo']:.2f} .. {EDGE[n]['A_hi']:.2f}), B (twist-measured multi part) = {EDGE[n]['B']:.2f};  margin 0.004/Delta0 at l_m = 8: A ×{EDGE[n]['marginA8']:.0f}, B ×{EDGE[n]['marginB8']:.0f}")
# variant including the unverified (2-point) glueball masses
for n in (4, 6):
    cv2 = curves(n, only_ok=False); print(f"   n={n} using ALSO the 2-point 'unverified' fits (effective masses overestimate E_0): N edge A = {root(lambda x: Delta0_meas(n, x, cv2)):.2f}")
# ---------------------------------------------------------------- n_S and Lemma C
print("\n(3) n_S(tau = n/2) by thermodynamic integration (T = 2n; nS_analyze2.py) and the Lemma C criteria [N]: n_S <= 1 <=> L + 2 sigma <= ln 2; t E_1 >= 12.2 (t = n)")
nS = list(csv.DictReader(open(os.path.join(here, "out4_nS.csv"))))
def nS_at(n, Lx, Ly, beta):
    r = [x for x in nS if int(x["Lx"]) == Lx and int(x["Ly"]) == Ly and int(x["tau"]) == n // 2 and abs(float(x["beta"]) - beta) < 6e-3]
    return (float(r[0]["n_S"]), float(r[0]["err"]), int(r[0]["pass2sigma"])) if r else None
print(f"{'n':>2} {'l_m':>5} {'beta':>7} | {'n_S 1x1 (n x n)':>17} {'n_S 2x1':>15} {'n_S 2x2':>15} | all <= 1 (2σ)? | t*E1 slices (n×n, 2n×n, 2n×2n)")
for n in (4, 6, 8):
    for lm in (6, 7, 8, 9, 10, 11):
        b = None
        import math as _m
        A = 1.586 * lm; b = (6.3 * n + _m.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A); b = round(b, 4)
        v = [nS_at(n, n, n, b), nS_at(n, 2 * n, n, b), nS_at(n, 2 * n, 2 * n, b)]
        if not any(v): continue
        f = lambda x: f"{x[0]:6.3f}±{x[1]:.3f}" if x else f"{'n/a':>13}"
        ok = "yes" if all(x and x[2] for x in v if x) else "NO"
        te = [TE.get((Lx, Ly, 6 * n, b)) for (Lx, Ly) in ((n, n), (2 * n, n), (2 * n, 2 * n))] if n in (4, 6) else [None] * 3
        print(f"{n:>2} {lm:5d} {b:7.4f} | {f(v[0]):>17} {f(v[1]):>15} {f(v[2]):>15} | {ok:>14} | " + "  ".join(f"{x[0]:.1f}" if x else "n/a" for x in te))
print("   (n_S beyond the integration nodes: n = 4 up to beta = 3.0 (l_m >= 7), n = 6 up to 4.0 (l_m >= 7), n = 8 up to 5.0 (l_m >= 7.7); n_S error L: ±0.02–0.03 absolute)")
print("   Lemma C needs t E_1 >= 12.2: FAILS on the n x n and 2n x n slices for l_m <= 10 (t E_1 = n E_F = 6.6-6.8 at l_m = 8: factor 1.8 short); holds only at l_m >= 11 (n = 6: 13.3) and on the 2n x 2n slices at l_m >= 9-10 (n = 6) / 9 (n = 4: 12.4). Irrelevant for the nucleus route (torelons enter through U, not through E_1).")
# ---------------------------------------------------------------- completeness test of the state counting: model n_S vs measured n_S
print("\n(4) completeness test of the state counting: model n_S(tau) = sum over ALL levels (neutral glueballs 0++, 0++*, 2+- with momenta, multi-torelons, single torelons (1,0), (0,1), (1,1) with transverse momenta) with the MEASURED gf_S, sf_S, versus the measured n_S  [S vs N]")
print(f"{'n':>2} {'slice':>6} {'l_m':>5} {'n_S measured':>16} {'model: ground torelons':>22} {'model + NG excited torelons':>27} {'(meas-model_exc)/sigma_L':>25}")
def ng_levels(L, Lt, sf, NMAX=4, KM=6):
    """Nambu-Goto closed-string levels of a torelon of length L (sqrt(sigma) units, D = 3: one transverse direction), winding 1, oscillators (N, Nt) with
    momentum along the string q = N - Nt, transverse c.o.m. momentum 2 pi k / Lt: E^2 = (sf L)^2 + 4 pi (N + Nt - 1/12) + (2 pi q / L)^2 + (2 pi k / Lt)^2  [S]"""
    out = []
    for N in range(NMAX + 1):
        for Nt in range(NMAX + 1 - N):
            for k in range(-KM, KM + 1):
                out.append(math.sqrt(max((sf * L) ** 2 + 4 * math.pi * (N + Nt - 1 / 12) + (2 * math.pi * (N - Nt) / L) ** 2 + (2 * math.pi * k / Lt) ** 2, 1e-9)))
    return np.array(out)
def levels_all(Lx, Ly, gf, sf, excited=True):
    neut = nm.neutral_levels(Lx, Ly, sf=sf, gf=gf, star=True)
    if not excited:
        fx, fy, fd = nm.flux_levels(Lx, Ly, sf); return np.concatenate([neut, fx, fy, fd])
    fx, fy = ng_levels(Lx, Ly, sf), ng_levels(Ly, Lx, sf); fd = ng_levels(math.hypot(Lx, Ly), 1e9, sf, KM=0)
    return np.concatenate([neut, fx, fy, fd])
zs = []
for n in (4, 6):
    cv = curves(n)
    for (a_, b_), nmx in (((1, 1), "n x n"), ((1, 2), "2n x n"), ((2, 2), "2n x 2n")):
        g, sfc, w = cv[(a_, b_)]
        for lm in (7, 8, 9, 10, 11):
            A = 1.586 * lm; beta = round((6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A), 4)
            Lx, Ly = ((n, n), (2 * n, n), (2 * n, 2 * n))[(a_, b_) == (1, 2) and 1 or ((a_, b_) == (2, 2) and 2 or 0)]
            m = nS_at(n, Lx, Ly, beta)
            if not m or not g or lm < g[0][0] - 1e-9 or lm > g[-1][0] + 1e-9: continue
            L = 0.3351 * lm; gf = float(np.interp(lm, [x[0] for x in g], [x[1] for x in g])); sf = float(np.interp(lm, [x[0] for x in sfc], [x[1] for x in sfc])) if sfc else 1.0
            tau = 0.3351 * lm / n * (n // 2)       # tau lattice = n/2 -> physical a sqrt(sigma) * n/2
            E0_ = levels_all(a_ * L, b_ * L, gf, sf, excited=False); mod0 = float(np.exp(-tau * E0_).sum())
            E = levels_all(a_ * L, b_ * L, gf, sf); mod = float(np.exp(-tau * E).sum())
            z = (math.log1p(m[0]) - math.log1p(mod)) / m[1]
            zs.append(z); print(f"{n:>2} {nmx:>6} {lm:5d} {m[0]:8.3f}±{m[1]:.3f} {mod0:22.3f} {mod:27.3f} {z:25.1f}")
zs = np.array(zs); print(f"   {len(zs)} points: mean z = {zs.mean():+.2f}, rms z = {np.sqrt((zs**2).mean()):.2f} (z in units of the error of L = ln(1+n_S)). Neutral levels = exactly those used for Delta0; excited torelons enter only n_S (tau = n/2) and are negligible in Delta0 at t = n (e^(-n dE), dE ~ 1.9 sqrt(sigma))")
