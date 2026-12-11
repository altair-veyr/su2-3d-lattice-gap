#!/usr/bin/env python3
"""Coverage map of the nucleus: for each n the window of l where U (twist budget W <= 0.0459) and N (neutral part Delta0 <= 0.004) hold. [numerico + modello]
Inputs: twist_table.json (twist_table.py), out_flux_energies.csv (glueball energies, flux-box/analyze_flux.py), lemma-N/neutral_model.py (string model, [S]).
U:  W = sum_i w_i [-log(1-d_i)], w = (8,4,2), d_i = D_i/4 = (1/4) sum_{k!=0} delta_k on the tori G1 (n^3), G2 (n,2n,n), G4 (2n,2n,n)  (nucleus-twist §0-§1).
    Subadditivity delta_11 <= delta_10 + delta_01 (vortex-bounds): D1 <= 4 delta_G1, D2 <= 2 (delta_G2 + delta_G3), D3 <= 4 delta_G4;  delta_11 >= max => D2 >= 2 delta_G2.
    Only G2 is measured for every n; G1 only at n = 6; G3, G4 nowhere (queue not yet there).  Scenarios for the missing pieces (rho = delta_G2/delta_G1, r3 = delta_G3/delta_G2, r4 = delta_G4/delta_G2):
      nec   : W >= 4(-log(1 - delta_G2/2)) only (G2 alone: NECESSARY condition; U cannot hold below this edge)           [from D2 >= 2 delta_G2]
      opt   : rho = 2.2, r3 = r4 = 0       cent: rho = 1.8, r3 = r4 = 0       pess: rho = 1.5, r3 = r4 = 1 (G3, G4 as large as G2: very pessimistic)
      (rho = 1.55 +- 0.04 and 2.2 +- 0.3 measured at n = 6, l_m = 7, 8; strong-coupling LO = 2; string model 1.76.)
N:  Delta0 from the string model (lemma-N, [S]) with the glueball masses scaled by gf = E_G(measured)/(4.72 sqrt(sigma) a), a sqrt(sigma) = 0.3351 l_m / n.
Edges: smallest l with U (resp. N); both are LOWER edges (delta and Delta0 fall with l at fixed n; no upper edge found); window = [max edge, Lambda).
Usage: .venv/bin/python coverage-map/window_map.py > coverage-map/out_window_map.txt"""
import sys, os, json, math, csv, importlib.util
import numpy as np
from scipy.interpolate import PchipInterpolator
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import twistlib as T
WTHR = 0.0459; DTHR = 0.004
rows = [r for r in json.load(open(os.path.join(here, "twist_table.json"))) if r.get("delta") is not None]

def beta_of(n, lm):   # = gen_twist_jobs.py / flux-box (l_m scale -> beta)
    A = 1.586 * lm; return (6.3 * n + math.sqrt((6.3 * n) ** 2 + 4 * A * 5.67 * n)) / (2 * A)
def ell_of_ellm(n, lm): return 4 * n / beta_of(n, lm)
def ellm_of_ell(n, l):   # invert l_m(l) at fixed n: l = 4n/beta
    b = 4 * n / l; return T.ell_m(n, b)

def nl(x): return -math.log1p(-x)
def W_scen(dG2, sc):
    rho, r3, r4 = sc
    if rho is None: return 4 * nl(dG2 / 2)                         # necessary: G2 only
    return 8 * nl(dG2 / rho) + 4 * nl(min((dG2 + r3 * dG2) / 2, 0.999)) + 2 * nl(min(r4 * dG2, 0.999))
SC = {"nec": (None, 0, 0), "opt": (2.2, 0, 0), "cent": (1.8, 0, 0), "pess": (1.5, 1, 1)}
def dth(sc):   # delta_G2 at which W = WTHR
    lo, hi = 1e-6, 0.5
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if W_scen(mid, sc) > WTHR: hi = mid
        else: lo = mid
    return lo
DT = {k: dth(v) for k, v in SC.items()}

def curve(n, geo="G2", axis="ell"):
    pts = sorted([(r[axis if axis == "ell" else "ell_m"], r["delta"], r["err"]) for r in rows if r["n"] == n and r["geo"] == geo and r["minblocks"] >= 1])
    return pts
def edge(pts, th, nmc=4000, seed=1):
    """smallest l where delta(l) = th by log-linear interpolation between the bracketing measured points (delta decreasing with l); MC over the two points; pchip systematic"""
    p = [(x, d, e) for x, d, e in pts if d > 0]
    br = None
    for i in range(len(p) - 1):
        if p[i][1] > th >= p[i + 1][1]: br = i
    extrap = False
    if br is None:
        # threshold slightly beyond the last measured point (delta_last > th, small step): extrapolate the last segment (flagged)
        if len(p) >= 2 and p[-1][1] > th > 0.5 * p[-1][1] and p[-1][1] < p[-2][1]: br = len(p) - 2; extrap = True
        else: return None
    (x0, d0, e0), (x1, d1, e1) = p[br], p[br + 1]
    def lin(d0, d1): return x0 + (x1 - x0) * (math.log(d0) - math.log(th)) / (math.log(d0) - math.log(d1))
    c = lin(d0, d1); rng = np.random.default_rng(seed); v = []
    for _ in range(nmc):
        a, b = rng.normal(d0, e0), rng.normal(d1, e1)
        if (a > th > b > 0) or (extrap and a > b > 0): v.append(lin(a, b))
    v = np.array(v); lo, md, hi = np.percentile(v, [16, 50, 84]) if len(v) > 50 else (float("nan"),) * 3
    xs = np.array([q[0] for q in p]); ys = np.log([q[1] for q in p]); sel = np.argsort(xs)
    try:
        f = PchipInterpolator(xs[sel], ys[sel]); lo_x, hi_x = x0, x1
        grid = np.linspace(lo_x, hi_x, 4001); vals = f(grid) - math.log(th); k = np.where(vals <= 0)[0]
        pc = grid[k[0]] if len(k) else float("nan")
    except Exception: pc = float("nan")
    return dict(edge=c, lo=lo, hi=hi, pchip=pc, bracket=(x0, x1), nbr=len(v) / nmc, extrap=extrap)

def edges_for(n):
    out = {}
    for sc, th in DT.items():
        for ax in ("ell", "ell_m"):
            out[(sc, ax)] = edge(curve(n, "G2", ax), th)
    return out

# ---------------------------------------------------------------- N: model with glueball scale gf
spec = importlib.util.spec_from_file_location("nm", os.path.join(here, "../lemma-N/neutral_model.py")); nm = importlib.util.module_from_spec(spec); spec.loader.exec_module(nm)
def ellN(gf):   # model l = L sqrt(sigma)/0.3351 where Delta0 = DTHR  (with 0++*)
    Lc = nm.bisect(lambda L: nm.Delta0(L, gf=gf, star=True) - DTHR, 1.0, 6.0); return Lc / 0.3351
GF = [1.0, 0.95, 0.9, 0.85, 0.8, 0.75, 0.7]
EN = {g: ellN(g) for g in GF}
flux = []
for line in open(os.path.join(here, "out_flux_energies.txt")):
    p = line.split()
    if len(p) >= 9 and p[0].isdigit() and p[4] == "G" and p[6] not in ("-",):
        try: Lx, Ly, Lt, b, E, eE = int(p[0]), int(p[1]), int(p[2]), float(p[3]), float(p[6]), float(p[7])
        except ValueError: continue
        n = Lt // 6; lm = T.ell_m(n, b); asig = 0.3351 * lm / n
        flux.append(dict(n=n, S=f"{Lx}x{Ly}", beta=b, lm=lm, E=E, eE=eE, gf=E / (4.72 * asig), egf=eE / (4.72 * asig), fl=" ".join(p[9:])))
def gf_n(n):
    v = [f["gf"] for f in flux if f["n"] == n]; return (min(v), max(v)) if v else None

# ---------------------------------------------------------------- report
print(f"Coverage map  [numerico + modello, non rivisto];  U threshold W <= {WTHR} (budget 0.045904 rounded down), N threshold Delta0 <= {DTHR}")
print("twist data snapshot:", open(os.path.join(here, "data/SNAPSHOT_TIME.txt")).read().split("\n")[0])
print("\n(1) delta_G2 threshold at which W = 0.0459, per scenario:  " + ",  ".join(f"{k}: {v:.5f}" for k, v in DT.items()))
print("    scenarios: nec = G2 only (lower bound of W), opt rho=2.2, cent rho=1.8, pess rho=1.5 & delta_G3 = delta_G4 = delta_G2;  G3 = r3, G4 = r4 times delta_G2")
print("\n(2) U edges (smallest l with W <= 0.0459), by interpolation of ln delta_G2(l) between the bracketing measured points; ±: 16-84% of MC over the two points;  pchip: alternative interpolation")
print(f"{'n':>2} | {'scale':>5} | " + " | ".join(f"{s:>26}" for s in SC))
U = {}
for n in (2, 3, 4, 6):
    E = edges_for(n); U[n] = E
    for ax in ("ell", "ell_m"):
        cells = []
        for s in SC:
            e = E[(s, ax)]
            cells.append(f"{'--':>26}" if e is None else f"{e['edge']:7.3f} [{e['lo']:6.3f},{e['hi']:6.3f}] " + (" extrap" if e['extrap'] else f"pc{e['pchip']:6.3f}"))
        print(f"{n:>2} | {'l' if ax=='ell' else 'l_m':>5} | " + " | ".join(cells))
print("   bracketing points used (l_m, delta):")
for n in (2, 3, 4, 6):
    e = U[n][("cent", "ell_m")]
    if e: print(f"   n={n}: l_m in [{e['bracket'][0]:.2f}, {e['bracket'][1]:.2f}]" + ("  (EXTRAPOLATED beyond the last measured point; the next point, l_m = 9, is not yet usable)" if e['extrap'] else ""))
print("\n(3) n = 6, direct W with the measured G1 (G3 = G4 = 0) and with G3 = G4 = G2 (pess):")
by = {(r["n"], round(r["beta"], 4), r["geo"]): r for r in rows}
print(f"{'beta':>7} {'l':>6} {'l_m':>5} | {'d_G1':>8} {'d_G2':>8} | {'W(G3=G4=0)':>14} {'W(G3=G4=G2)':>14} | W <= 0.0459 ?")
for (n, b, g), r in sorted(by.items()):
    if n == 6 and g == "G1" and (n, b, "G2") in by:
        a, c = r, by[(n, b, "G2")]
        w0 = 8 * nl(a["delta"]) + 4 * nl(c["delta"] / 2) if a["delta"] > 0 else float("nan")
        # error: propagate
        rng = np.random.default_rng(3); ws = []; wp = []
        for _ in range(4000):
            x1 = rng.normal(a["delta"], a["err"]); x2 = rng.normal(c["delta"], c["err"])
            if 0 < x1 < 0.5 and 0 < x2 < 0.5: ws.append(8 * nl(x1) + 4 * nl(x2 / 2)); wp.append(8 * nl(x1) + 4 * nl(x2) + 2 * nl(x2))
        ws, wp = np.array(ws), np.array(wp)
        flag = "yes" if np.percentile(wp, 84) <= WTHR else ("yes (G3=G4=0 only)" if np.percentile(ws, 84) <= WTHR else "no")
        print(f"{b:7.4f} {a['ell']:6.3f} {a['ell_m']:5.2f} | {a['delta']:8.5f} {c['delta']:8.5f} | {np.median(ws):7.4f}±{ws.std():.4f} {np.median(wp):7.4f}±{wp.std():.4f} | {flag}")
# direct n = 6 edge from the measured W (G1 and G2 measured, G3 = G4 = 0): log-linear in W between l_m = 7 and 8
_pts = []
for (n, b, g), r in sorted(by.items()):
    if n == 6 and g == "G1" and (n, b, "G2") in by and r["delta"] > 0:
        _pts.append((r["ell_m"], r["ell"], r, by[(n, b, "G2")]))
_pts.sort()
if len(_pts) >= 2:
    rng = np.random.default_rng(5); out = []
    (m0, l0, a0, c0), (m1, l1, a1, c1) = _pts[0], _pts[1]       # l_m = 7, 8
    for _ in range(4000):
        w = []
        for a, c in ((a0, c0), (a1, c1)):
            x1, x2 = rng.normal(a["delta"], a["err"]), rng.normal(c["delta"], c["err"])
            w.append(8 * nl(x1) + 4 * nl(x2 / 2) if 0 < x1 < 0.5 and 0 < x2 < 0.5 else float("nan"))
        if w[0] > WTHR > w[1] > 0:
            f = (math.log(w[0]) - math.log(WTHR)) / (math.log(w[0]) - math.log(w[1])); out.append((m0 + f * (m1 - m0), l0 + f * (l1 - l0)))
    out = np.array(out); q = np.percentile(out, [16, 50, 84], axis=0)
    print(f"   direct n = 6 edge (measured G1 and G2, G3 = G4 = 0): l_m = {q[1][0]:.2f} [{q[0][0]:.2f}, {q[2][0]:.2f}],  l = {q[1][1]:.2f} [{q[0][1]:.2f}, {q[2][1]:.2f}]   (log-linear in W between l_m = 7 and 8)")
print("\n(4) glueball energies (flux-box data, analyze_flux.py, plateau fits as declared there) vs the string model m0++ = 4.72 sqrt(sigma):  gf = E_G / (4.72 a sqrt(sigma)), a sqrt(sigma) = 0.3351 l_m/n")
print(f"{'n':>2} {'slice':>6} {'beta':>7} {'l_m':>6} {'E_G':>8} {'±':>7} {'gf':>6} {'±':>6}  fit flag")
for f in flux: print(f"{f['n']:>2} {f['S']:>6} {f['beta']:7.4f} {f['lm']:6.2f} {f['E']:8.4f} {f['eE']:7.4f} {f['gf']:6.3f} {f['egf']:6.3f}  {f['fl'][:40]}")
print("   (n = 4 only 8x8 = 2n x 2n at l_m = 10, 11, 'unverified' 2-point masses at l_m = 11; the n x n and 2n x n slices at n = 4 are NOT in the data (jobs paused); n = 2, 3: no flux data. README flux-box: 4x4x24, beta = 2.659 (l_m = 8): E_0++ = 2.90 ± 0.06 'unverified' -> gf = %.2f)" % (2.90 / (4.72 * 0.3351 * 8 / 4)))
print("\n(5) N edge from the string model with scaled glueball masses (flux part unchanged), Delta0 = 0.004 at l_N(gf) [model l = L sqrt(sigma)/0.3351 ~ l_m]:")
print("   gf:   " + "  ".join(f"{g:5.2f}" for g in GF)); print("   l_N:  " + "  ".join(f"{EN[g]:5.2f}" for g in GF))
print("   sensitivity check in the model at l_N(gf=1): Delta0 = %.2e at L sqrt(sigma) = 2.6" % nm.Delta0(2.6, star=True))
def ellN_interp(gf): xs = sorted(GF); return float(np.interp(gf, xs, [EN[g] for g in xs]))
print("\n(6) Coverage map: lower edge of the window per n  (l_m scale / lemma scale l = 4n/beta; N from gf of the nearest measured n)")
print(f"{'n':>2} | {'U edge (cent) l_m':>17} {'range nec..pess':>17} | {'gf used':>9} {'N edge l_m':>11} {'range':>13} | {'edge l_m':>8} {'edge l':>7} {'limited by':>10}")
res = {}
for n in (2, 3, 4, 6):
    ec, en, ep = U[n][("cent", "ell_m")], U[n][("nec", "ell_m")], U[n][("pess", "ell_m")]
    g = gf_n(n)
    if g is None: g = (0.8, 1.0); note = "(no measurement: gf in [0.8,1.0] assumed)"
    else: note = ""
    nlo, nhi = ellN_interp(g[1]), ellN_interp(g[0])        # best gf -> smallest edge
    nc = ellN_interp(0.5 * (g[0] + g[1]))
    uc = ec["edge"] if ec else float("nan")
    ed = max(uc, nc); lim = "U" if uc >= nc else "N"
    res[n] = dict(U=uc, Nc=nc, edge=ed, lim=lim)
    ur = f"{en['edge']:.2f}..{ep['edge']:.2f}" if en and ep else "--"
    print(f"{n:>2} | {uc:17.2f} {ur:>17} | {g[0]:4.2f}-{g[1]:4.2f} {nc:11.2f} {nlo:5.2f}..{nhi:5.2f} | {ed:8.2f} {ell_of_ellm(n, ed):7.2f} {lim:>10} {note}")
print("\n(7) trend: U edge (cent) in l_m: " + ", ".join(f"n={n}: {res[n]['U']:.2f}" for n in res) + ";  string-model continuum value of the sufficient condition: L sqrt(sigma) = 2.65 -> l = %.2f" % (2.65 / 0.3351))
print("   nominal l = 4n/beta at the l_m edge: " + ", ".join(f"n={n}: {ell_of_ellm(n, res[n]['edge']):.2f}" for n in res))
print("   asymptotic ratio l_m/l at beta = infinity: 3.972/4 = 0.993 (continuum limit: l = l_m/0.993);  l at the edge for larger n if the l_m edge stays at 8.0:")
for n in (8, 12, 16, 24, 32, 64): print(f"      n = {n:>2}: beta = {beta_of(n, 8.0):6.2f}, l = {ell_of_ellm(n, 8.0):.2f}")

print("\n(8) measured map: W(cent) / W(nec) at the measured G2 points  (G1 and G3,G4 by scenario) and the N model edge; 'U' = W_cent+1sigma <= 0.0459, '?' = within 1 sigma, '.' = fails")
print(f"{'n':>2} {'l_m':>6} {'l':>6} {'beta':>7} {'delta_G2':>9} {'W_nec':>7} {'W_cent':>7} {'W_pess':>7}  U(cent)  N(model gf=1 / gf-n)")
for n in (2, 3, 4, 6):
    g = gf_n(n); gfm = 0.5 * (g[0] + g[1]) if g else 0.9
    for r in sorted([r for r in rows if r["n"] == n and r["geo"] == "G2" and 5.5 <= r["ell_m"] <= 12.5 and r["delta"] > -1], key=lambda r: r["ell_m"]):
        d = max(r["delta"], 1e-9); dd = r["err"]
        wc, wn, wp = (W_scen(d, SC[k]) for k in ("cent", "nec", "pess")); wc_hi = W_scen(d + dd, SC["cent"])
        u = "U" if wc_hi <= WTHR else ("?" if wc <= WTHR else ".")
        nn = ("N" if r["ell_m"] >= EN[1.0] else ".") + "/" + ("N" if r["ell_m"] >= ellN_interp(gfm) else ".")
        print(f"{n:>2} {r['ell_m']:6.2f} {r['ell']:6.2f} {r['beta']:7.4f} {r['delta']:9.5f} {wn:7.4f} {wc:7.4f} {wp:7.4f}    {u}        {nn}")
