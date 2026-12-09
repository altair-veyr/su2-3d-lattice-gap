#!/usr/bin/env python3
"""Parameter-free effective-string model of the doubling defect Δ (coordinator, 9 Dec 2026) [estimate; inputs from literature].
Exact telescope (RP): Δ = 4 d(L×L; t=L) + 2 d(L×2L; t=L) + d(2L×2L; t=L),  d = 2 log(1+a) − log(1+b),  a = Σ_j e^{−t(E_j−E_0)}, b = Σ_j e^{−2t(E_j−E_0)}.
Model spectrum of each periodic slice Lx×Ly (units √σ = 1):
  flux states (Z2 electric flux e ≠ 0, winding length ℓ_e = Lx, Ly or √(Lx²+Ly²)): Nambu–Goto ground state E0(ℓ) = √(ℓ² − π/3), times
  transverse momentum p = 2πk/ℓ_⊥ (k ∈ Z, ℓ_⊥ = the other side; for the diagonal flux only k = 0): E = √(E0² + p²);
  zero-flux glueballs: m0++ = 4.72, m2+ = 7.8 (×2 for ±) with momenta p = 2π(kx/Lx, ky/Ly): E = √(m² + p²)   [literature: Athenodorou–Teper].
No fitted parameter.  Compared with measured Δ (delta-map) at physical size L√σ from the string-tension scale (Teper eq. 67, β_I = β·plaq).
Usage: string_model.py"""
import csv, numpy as np
M0, M2 = 4.72, 7.8
def E0(l): return np.sqrt(np.maximum(l * l - np.pi / 3, 1e-9))
def levels(Lx, Ly, kmax=6):
    E = []
    for lw, lp in ((Lx, Ly), (Ly, Lx)):
        for k in range(-kmax, kmax + 1): E.append(np.sqrt(E0(lw) ** 2 + (2 * np.pi * k / lp) ** 2))
    E.append(E0(np.hypot(Lx, Ly)))
    for m, mult in ((M0, 1), (M2, 2)):
        for kx in range(-kmax, kmax + 1):
            for ky in range(-kmax, kmax + 1):
                E += [np.sqrt(m * m + (2 * np.pi * kx / Lx) ** 2 + (2 * np.pi * ky / Ly) ** 2)] * mult
    return np.array(E)
def d(Lx, Ly, t):
    E = levels(Lx, Ly); a = np.exp(-t * E).sum(); b = np.exp(-2 * t * E).sum()
    return 2 * np.log1p(a) - np.log1p(b)
def delta(L): return 4 * d(L, L, L) + 2 * d(L, 2 * L, L) + d(2 * L, 2 * L, L)
if __name__ == "__main__":
    print("(1) model Δ(L√σ):")
    for L in np.arange(1.8, 3.21, 0.1): print(f"  L√σ={L:.2f}  Δ_model={delta(L):.4f}")
    Ls = np.linspace(1.5, 4, 2501); D = np.array([delta(L) for L in Ls])
    for T in (0.05, 0.1, 0.25, 0.5):
        i = np.where(D < T)[0][0]; print(f"  model: Δ = {T} at L√σ = {Ls[i]:.3f}  (ℓ_σ = {Ls[i]/0.3351:.2f})")
    print("\n(2) data vs model at the measured nodes (L√σ via Teper eq.67 with β_I = β·p_2n); only 0.01 < Δ < 1.5 shown")
    rows = []
    for fn, nn in (("delta-map/out/delta_table.csv", {4, 6}), ("delta-map/out/delta2/table_8_10.csv", None), ("delta-map/out/delta2/table_12.csv", None)):
        for r in csv.DictReader(open(fn)):
            n, b = int(r["n"]), float(r["beta"])
            if (nn and n not in nn) or b == 0: continue
            dd, ee, pl = float(r["Delta"]), float(r["Delta_err"]), float(r["p_2n"])
            bI = b * pl; Ls_ = n * (1.341 - 0.421 / bI) / bI
            if 0.01 < dd < 1.5 and dd > 2 * ee: rows.append((n, b, Ls_, dd, ee, delta(Ls_)))
    for n, b, L, dd, ee, dm in rows: print(f"  n={n:2d} β={b:.3f} L√σ={L:.3f}  Δ={dd:.4f}±{ee:.4f}  model={dm:.4f}  ratio={dd/dm:.2f}")
