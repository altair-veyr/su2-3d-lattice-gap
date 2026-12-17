#!/usr/bin/env python3
"""SECTION 8 (17 Dec 2026): G3/G4 'anomaly' (see Section 7 §2) with the complete n = 12 data.  Reads map8_deltas.json (run map8.py first).  [numerico; non rivisto]
Anomaly hypothesis (Section 7): G3, G4 have a TRUE positive value of order 0.002-0.004 at sigma ~ 2e-3 (n = 6, 8, l_m = 8-9); null: delta = 0 (string model <~ 1e-5), scatter = noise.
Usage: .venv/bin/python coverage-map/anom8.py > coverage-map/out8_anom.txt"""
import os, sys, json, math
import numpy as np
from scipy.stats import truncnorm, norm, chi2
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import twistlib as T
V = {}
for k, v in json.load(open(os.path.join(here, "map8_deltas.json"))).items():
    n, b, g = eval(k); V[(n, b, g)] = v
rows = [(g, n, round(T.ell_m(n, b), 1), v["d"], v["e"]) for (n, b, g), v in V.items() if g in ("G3", "G4") and n >= 4]
def wm(r):
    d = np.array([x[3] for x in r]); e = np.array([x[4] for x in r]); w = 1 / e**2; m = (w * d).sum() / w.sum(); s = 1 / math.sqrt(w.sum()); c = (((d - m) / e) ** 2).sum()
    return m, s, c, len(r) - 1, ((d / e) ** 2).sum(), len(r)
def ul(d, e, p=0.95): return float(truncnorm.ppf(p, (0 - d) / e, np.inf, loc=d, scale=e))
print("(1) G3, G4 at n = 12 (sigma ~ 2.3-2.5e-3, 95 % upper limits with delta >= 0 [D])")
for g, n, l, d, e in sorted(r for r in rows if r[1] == 12): print(f"   {g} n = 12, l_m = {l}: delta = {d:+.5f} ± {e:.5f} (z = {d/e:+.2f}); 95 % UL = {ul(d, e):.5f}")
r12 = [x for x in rows if x[1] == 12]; m, s, c, dof, c0, N = wm(r12)
print(f"   n = 12 all three values: weighted mean = {m:+.5f} ± {s:.5f}; chi2 vs 0 = {c0:.1f}/{N} (p = {1-chi2.cdf(c0, N):.2f}); 95 % UL on the common value = {ul(m, s):.5f}")
print("   'anomalous' level seen at n = 6, 8 (0.003-0.004): UL at n = 12 is ~ 0.0045-0.005, i.e. it does NOT exclude it (the data have no power at that level); vs 0: all |z| <= 0.7")
print("\n(2) pooled G3 + G4 by n (all l_m in 8-9, the range of the earlier 'anomalous' values) and by l_m 6-11; null delta = 0")
for lab, sel in (("l_m 8-9", lambda x: x[2] in (8.0, 9.0)), ("l_m 10-11", lambda x: x[2] in (10.0, 11.0)), ("l_m 8-11 (where the model gives delta ~ 0)", lambda x: x[2] >= 8.0), ("l_m 6-11", lambda x: True)):
    print(f"   -- {lab}")
    for n in (4, 6, 8, 12):
        r = [x for x in rows if x[1] == n and sel(x)]
        if r: m, s, c, dof, c0, N = wm(r); print(f"   n = {n:>2}: {N} values, weighted mean = {m:+.5f} ± {s:.5f} (z = {m/s:+.2f}); chi2 vs 0 = {c0:.1f}/{N} (p = {1-chi2.cdf(c0, N):.2f})")
    r = [x for x in rows if sel(x)]
    if not r: continue
    m, s, c, dof, c0, N = wm(r); print(f"   all n: {N} values, weighted mean = {m:+.5f} ± {s:.5f} (z = {m/s:+.2f}); chi2 vs 0 = {c0:.1f}/{N} (p = {1-chi2.cdf(c0, N):.2f})")
    r = [x for x in rows if sel(x) and x[1] >= 6]
    if len(r) < 2: continue
    m, s, c, dof, c0, N = wm(r); print(f"   n >= 6: {N} values, weighted mean = {m:+.5f} ± {s:.5f} (z = {m/s:+.2f}); chi2 vs 0 = {c0:.1f}/{N} (p = {1-chi2.cdf(c0, N):.2f}); vs 0.003: z = {(m-0.003)/s:+.2f}")
print("\n(3) n = 4, l_m = 10, sigma = 2.2e-4 (Section 7, out7_anom.txt, not rerun): G3 = -0.00035 ± 0.00022, G4 = -0.00002 ± 0.00023; 95 % UL 2.6e-4 and 4.4e-4.")
print("    Tension test: if G3/G4 were a constant ~0.003 at n >= 6 the weighted mean of (2) would sit near it; it is compared with 0 and 0.003 above. The n = 4 limit does not apply to n >= 6 (different n, l_m).")
print("\n(4) largest single deviations (look-elsewhere: %d G3/G4 values; expected max |z| ~ 2.3-2.6):" % len(rows))
for g, n, l, d, e in sorted(rows, key=lambda x: -abs(x[3] / x[4]))[:5]: print(f"   {g} n = {n}, l_m = {l}: {d:+.5f} ± {e:.5f}, z = {d/e:+.2f} (one-sided p = {norm.sf(d/e):.4f}; x{len(rows)} = {min(1, len(rows)*norm.sf(abs(d/e))):.2f} after Bonferroni on |z|... two-sided {min(1,len(rows)*2*norm.sf(abs(d/e))):.2f})")
zs = np.array([x[3] / x[4] for x in rows]); print(f"   all {len(zs)} values: chi2 vs 0 = {np.sum(zs**2):.1f}/{len(zs)} (p = {1-chi2.cdf(np.sum(zs**2), len(zs)):.3f}); mean z = {zs.mean():+.2f} (expected 0 ± {1/math.sqrt(len(zs)):.2f})")
r = [x for x in rows if x[2] >= 8.0]; m, s, c, dof, c0, N = wm(r); f = math.sqrt(c0 / N)
print(f"\n(5) l_m >= 8 ({N} values): chi2 vs 0 = {c0:.1f}/{N}; if the errors were underestimated by a common factor f, f = sqrt(chi2/N) = {f:.2f} would give chi2/N = 1 (weighted mean then {m:+.5f} ± {f*s:.5f}, z = {m/(f*s):+.2f}). A constant true delta = 0.003 is excluded (z = {(m-0.003)/s:+.1f}); an error underestimate of ~1.3x or a heterogeneous small positive delta (~1e-3) are not distinguishable with these data.")
