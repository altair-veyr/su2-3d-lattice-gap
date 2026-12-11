#!/usr/bin/env python3
"""NUC benchmarks for the twist core [N on exact formulas / model estimate; nothing here is a proof].
(1) SU(2) in 2D (exact character expansion): delta(A,beta)=1-Z[twist]/Z at fixed physical area x=A/beta, vs lattice size A.
(2) U(1) in 3D, Gaussian (Villain without monopoles): electric-flux/twist part and neutral part of Delta on the telescope tori.
(3) SU(2) 3D string model (read-only reuse of center-twist/string_twist.py): margin on D_S vs box size; seed estimate.
Usage (project root): .venv/bin/python nucleus-twist/benchmarks.py > nucleus-twist/out_benchmarks.txt   (< 1 min, 1 thread)"""
import os, importlib.util
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq

# ---------- (1) 2D SU(2) ----------
def delta2d(A, beta, nmax=400):
    n = np.arange(0, nmax)
    v = ive(n + 1, beta); ok = v > 0                           # u_n = I_{n+1}/I_1, n = 2j (underflowed terms dropped: < 1e-300)
    w = np.zeros(nmax); w[ok] = np.exp(A * (np.log(v[ok]) - np.log(ive(1, beta))))
    return 2 * w[1::2].sum() / w.sum()
def delta2d_cont(x, nmax=400):
    n = np.arange(0, nmax); w = np.exp(-x * n * (n + 2) / 2.0)   # u_n^A -> exp(-x n(n+2)/2), x = A/beta
    return 2 * w[1::2].sum() / w.sum()
print("(1) SU(2) 2D torus, twist ratio delta = 1 - Z[tw]/Z at fixed physical area x = A/beta  [N on exact formula]")
print("    x      A=4        A=16       A=64       A=256      A=1024     continuum   (delta_cont-delta_A)*A/delta_cont at A=64,256,1024")
for x in (1.0, 2.0, 3.0, 4.2, 6.0, 8.0):
    row = [delta2d(A, A / x) for A in (4, 16, 64, 256, 1024)]; c = delta2d_cont(x)
    print(f"  {x:4.1f}  " + "  ".join(f"{v:.3e}" for v in row) + f"  {c:.3e}   " +
          "  ".join(f"{(c - v) * A / c:6.3f}" for v, A in zip(row[2:], (64, 256, 1024))))
pairs = [(x, A) for x in np.linspace(0.5, 10, 39) for A in (1, 2, 4, 9, 16, 64, 256)]
up = sum(delta2d(4 * A, 4 * A / x) > delta2d(A, A / x) for x, A in pairs)
print(f"    scaling step A -> 4A, beta -> 4beta at fixed x: delta increases in {up} of {len(pairs)} cases, decreases in {len(pairs) - up}"
      "  (no monotonicity in either direction; for A >= 16 and all x tested it increases: "
      f"{all(delta2d(4 * A, 4 * A / x) > delta2d(A, A / x) for x, A in pairs if A >= 16)})")
print("    size-loss factor kappa(A0,x): delta_cont(x) = delta_{A0}(kappa x)  (fine box of size x is as twist-blind as the coarse one of size kappa x)")
for A0 in (1, 4, 16, 64):
    out = []
    for x in (2.0, 4.2, 6.0, 8.0):
        c = delta2d_cont(x)
        k = brentq(lambda k: np.log(delta2d(A0, A0 / (k * x))) - np.log(c), 0.05, 1e7)
        out.append(f"x={x}: {k:.4f}")
    print(f"    A0={A0:3d}: " + ", ".join(out))
x0 = brentq(lambda x: delta2d_cont(x) - 0.0037, 1, 10)
print(f"    continuum: delta <= 0.0037 for x >= {x0:.3f}; sup over A>=1 of delta(A, A/x) at that x: {max(delta2d(A, A / x0) for A in range(1, 3000)):.6f}")

# ---------- (2) U(1) 3D Gaussian ----------
print("\n(2) U(1) 3D, Gaussian continuum/Villain-without-monopoles; l = g^2 L (charge-1 flux quantum), slices (L,L),(L,2L),(2L,2L), t = L, weights 4,2,1")
def R_u1(l, ax, ay, tt, emax=40):
    e = np.arange(-emax, emax + 1); EX, EY = np.meshgrid(e, e, indexing="ij")
    w = np.exp(-tt * l * 0.5 * (EX ** 2 * ax / ay + EY ** 2 * ay / ax)); return w.sum() - 1.0
def d0_photon(ax, ay, mmax=60):
    m = np.arange(-mmax, mmax + 1); MX, MY = np.meshgrid(m, m, indexing="ij")
    p = 2 * np.pi * np.sqrt((MX / ax) ** 2 + (MY / ay) ** 2); p = p[p > 0]
    return np.sum(np.log1p(np.exp(-p)) - np.log1p(-np.exp(-p)))   # 2 log Z0(t) - log Z0(2t), t = 1 (scale invariant)
SL = ((1, 1, 4), (1, 2, 2), (2, 2, 1))
D0 = sum(w * d0_photon(a, b) for a, b, w in SL)
print("    neutral (photon) part, independent of l and of the lattice spacing: " +
      ", ".join(f"d0({a}L x {b}L) = {d0_photon(a, b):.5f}" for a, b, w in SL) + f";  Delta0 = {D0:.4f}  (>> 1/20 at every size)")
print("      l     pi-twist delta on L^3   1-p0 (L^3)   flux part of Delta")
for l in (2, 4, 8, 12, 16, 20, 30, 40):
    fl = sum(w * (2 * np.log1p(R_u1(l, a, b, 1)) - np.log1p(R_u1(l, a, b, 2))) for a, b, w in SL)
    e = np.arange(-40, 41); th = np.exp(-l * 0.5 * e ** 2)
    dpi = 1 - (th * (-1.0) ** e).sum() / th.sum()
    R = R_u1(l, 1, 1, 1)
    print(f"    {l:4d}   {dpi:.3e}               {R / (1 + R):.3e}    {fl:.3e}")
print("    (twist part -> 0 exponentially in l although the theory has no gap and only a logarithmic potential; (A) fails through Delta0)")

# ---------- (3) SU(2) 3D string model: margin ----------
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("st", os.path.join(here, "..", "center-twist", "string_twist.py"))
st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st)
print("\n(3) SU(2) 3D, string model of center-twist/ [estimate]: twist budget vs box size. Sufficient [D]: D_S <= 0.01497 (first two tori), Delta0 <= 0.004")
print("    L√σ    l=g²L   D(n^3)     D(n,2n,n)  Delta0     Delta      margin factor 0.01497/max(D)   flux-energy rescaling still allowed (sigma_eff/sigma)")
for L in (2.6, 2.65, 2.8, 3.0, 3.2, 3.4, 3.6, 4.0):
    tot, per = st.delta_parts(L); D1 = per["LxL"]["t"]["D"]; D2 = per["Lx2L"]["t"]["D"]
    def ok(sf):
        t2, p2 = st.delta_parts(L, sf=sf); return max(p2["LxL"]["t"]["D"], p2["Lx2L"]["t"]["D"]) - 0.01497
    sfmin = brentq(ok, 0.2, 1.5) if ok(0.2) > 0 else 0.2
    print(f"    {L:.2f}   {L / st.SQ:5.2f}   {D1:.3e}  {D2:.3e}  {tot['d0']:.2e}   {tot['d']:.3e}  {0.01497 / max(D1, D2):8.2f}                     {sfmin:.3f}")
from scipy.special import iv
print("    seed (lattice, strong-coupling leading order delta_LO = 2 L_j u^(L_i L_t), u = I2/I1; center-twist §5 finds MC/LO = 1.26 at beta=2.0 on 2x3x2):")
for b in (1.5, 1.8, 2.2, 2.7):
    u = iv(2, b) / iv(1, b); print(f"      n=4, beta={b}: l = {16 / b:5.2f}, u = {u:.4f}, single-twist delta_LO = {8 * u ** 16:.2e}, ratio to 0.0037: {8 * u ** 16 / 0.0037:.1e}")
