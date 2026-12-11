#!/usr/bin/env python3
"""Centre-twist reading of the parameter-free string model of fixed-box/string_model.py [estimate; literature inputs; not a proof].

For each slice S of the telescope (L x L, L x 2L, 2L x 2L; time t = L and 2t; weights 4, 2, 1) the model spectrum is split into the
electric-flux sectors e in Z2^2 (flux winding along x -> e = (1,0), along y -> (0,1), diagonal -> (1,1); vacuum and glueballs -> e = 0).
Sector weights p_e(t) = Zhat[e]/Z, twist ratios r_k = sum_e (-1)^{k.e} p_e, delta_k = 1 - r_k = 2 sum_{e: k.e = 1} p_e,
D_S = sum_{k != 0} delta_k = 4 (1 - p_0), R_S = (1 - p_0)/p_0 = D_S/(4 - D_S).
Exact identity (README §1): d_S = d0_S + 2 log(1 + R_S(t)) - log(1 + R_S(2t)), d0_S = zero-flux (glueball) part.
Prints: (1) the decomposition vs L sqrt(sigma); (2) the twist numbers at the model threshold; (3) sufficient twist budgets for
Delta <= 1/20 and the converse bounds; (4) how much the flux energy / neutral gap may be lowered keeping Delta <= 1/20 at L sqrt(sigma) = 2.6.
Units sqrt(sigma) = 1.  Usage: .venv/bin/python center-twist/string_twist.py   (< 10 s)"""
import importlib.util, os
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("sm", os.path.join(here, "..", "fixed-box", "string_model.py"))
sm = importlib.util.module_from_spec(spec); spec.loader.exec_module(sm)   # read-only reuse: E0, M0, M2, delta
M0, M2, E0 = sm.M0, sm.M2, sm.E0
SQ = 0.3351  # sqrt(sigma)/g^2 [literature, via fixed-box]
SL = {"LxL": (1, 1, 4), "Lx2L": (1, 2, 2), "2Lx2L": (2, 2, 1)}

def sectors(Lx, Ly, sf=1.0, gf=1.0, two=False, kmax=6):
    """Model levels per sector; sf rescales the flux energies (sigma_eff/sigma), gf the glueball masses; two: add 2-string e=0 states."""
    S = {(0, 0): [0.0], (1, 0): [], (0, 1): [], (1, 1): []}
    for k in range(-kmax, kmax + 1):
        S[(1, 0)].append(np.sqrt((sf * E0(Lx)) ** 2 + (2 * np.pi * k / Ly) ** 2))
        S[(0, 1)].append(np.sqrt((sf * E0(Ly)) ** 2 + (2 * np.pi * k / Lx) ** 2))
    S[(1, 1)].append(sf * E0(np.hypot(Lx, Ly)))
    for m, mult in ((gf * M0, 1), (gf * M2, 2)):
        for kx in range(-kmax, kmax + 1):
            for ky in range(-kmax, kmax + 1):
                S[(0, 0)] += [np.sqrt(m * m + (2 * np.pi * kx / Lx) ** 2 + (2 * np.pi * ky / Ly) ** 2)] * mult
    if two:
        S[(0, 0)] += [2 * sf * E0(Lx), 2 * sf * E0(Ly)]
    return {e: np.array(v) for e, v in S.items()}

def slice_pieces(Lx, Ly, t, **kw):
    S = sectors(Lx, Ly, **kw); out = {}
    for tt in (t, 2 * t):
        Zh = {e: np.exp(-tt * v).sum() for e, v in S.items()}; Z = sum(Zh.values())
        p = {e: Zh[e] / Z for e in Zh}
        dk = {k: 2 * sum(p[e] for e in p if (k[0] * e[0] + k[1] * e[1]) % 2) for k in ((1, 0), (0, 1), (1, 1))}
        out[tt] = dict(Z=Z, Z0=Zh[(0, 0)], p0=p[(0, 0)], dk=dk, D=sum(dk.values()), R=(1 - p[(0, 0)]) / p[(0, 0)])
    d = 2 * np.log(out[t]["Z"]) - np.log(out[2 * t]["Z"])
    d0 = 2 * np.log(out[t]["Z0"]) - np.log(out[2 * t]["Z0"])
    fl = 2 * np.log1p(out[t]["R"]) - np.log1p(out[2 * t]["R"])
    return dict(d=d, d0=d0, flux=fl, ub=d0 + 2 * np.log1p(out[t]["R"]), t=out[t], t2=out[2 * t])

def delta_parts(L, **kw):
    tot = dict(d=0.0, d0=0.0, flux=0.0, ub=0.0); per = {}
    for name, (a, b, w) in SL.items():
        P = slice_pieces(a * L, b * L, L, **kw); per[name] = P
        for key in tot: tot[key] += w * P[key]
    return tot, per

def B(x): return 1 - np.sqrt(max(0.0, 2 * np.exp(-x) - 1))

def main():
    print("(1) Decomposition Delta = Delta0 + flux part (model, units sqrt(sigma)); 'check' = fixed-box/string_model.delta")
    print("  L√σ   ℓ=g²L   Delta      check      Delta0     flux part  flux share  upper bound Delta0+14-weighted 2log(1+R(t))")
    for L in (2.0, 2.2, 2.3, 2.4, 2.5, 2.6, 2.62, 2.7, 2.8, 3.0, 3.3):
        tot, _ = delta_parts(L)
        print(f"  {L:.2f}  {L/SQ:5.2f}  {tot['d']:.3e}  {sm.delta(L):.3e}  {tot['d0']:.3e}  {tot['flux']:.3e}  {tot['flux']/tot['d']:.4f}      {tot['ub']:.3e}")
    for two in (False, True):
        tot, _ = delta_parts(2.6, two=two)
        print(f"  L√σ=2.6, two-string e=0 states {'included' if two else 'excluded'}: Delta0 = {tot['d0']:.3e}, Delta = {tot['d']:.4e}")
    print("\n(2) Twist numbers per telescope torus at L√σ = 2.6 (≈ model threshold 2.62): delta_k = 1 - Z_k/Z_0 (twist in the (i,t) planes)")
    print("  slice  w  torus(t)        delta_(1,0)  delta_(0,1)  delta_(1,1)  D_S       R_S(t)     R_S(2t)    d0_S       d_S       w*d_S")
    tot, per = delta_parts(2.6)
    for name, (a, b, w) in SL.items():
        P = per[name]; q = P["t"]
        print(f"  {name:6s} {w}  ({a}L,{b}L,L)      {q['dk'][(1,0)]:.3e}    {q['dk'][(0,1)]:.3e}    {q['dk'][(1,1)]:.3e}    {q['D']:.3e}  {q['R']:.3e}  "
              f"{P['t2']['R']:.3e}  {P['d0']:.3e}  {P['d']:.3e}  {w*P['d']:.3e}")
    print(f"  total Delta = {tot['d']:.4e}; vortex free energies F_v = -log r_k ≈ delta_k at this size")
    print("\n(3) What (A) needs, in twist language [D for the implications; model values = estimate]")
    eps = 1 / 20
    for eta0 in (0.001, 0.005, 0.01):
        rem = eps - eta0
        Dmax = 4 * (1 - np.exp(-rem / 14))      # equal budget: sum_S w_S 2 log(4/(4-D)) <= rem with D_S <= Dmax
        print(f"  Delta0 <= {eta0}: sufficient D_S = sum_k delta_k <= {Dmax:.5f} on the three tori (n^3, (n,2n,n), (2n,2n,n)); "
              f"with delta_(1,1) <= delta_(1,0)+delta_(0,1): single twists delta <= {Dmax/4:.5f}")
    # optimal unequal allocation given model ratios: scale model D_S by a common factor
    Dm = {nm: per[nm]["t"]["D"] for nm in SL}
    print("  model D_S at L√σ=2.6: " + ", ".join(f"{nm}: {Dm[nm]:.4f}" for nm in SL) + f";  model Delta0 = {tot['d0']:.2e}")
    print("  converse (Delta <= 1/20 ⇒ ...): d_S <= 1/(20 w_S) ⇒ every delta_k(S) <= B(d_S):  " +
          ", ".join(f"{nm}: B={B(eps/w):.5f}" for nm, (a, b, w) in SL.items()))
    print("    and Delta0 <= Delta + sum_S w_S [-log(1 - e^{d_S} R_S^2)], R_S <= 3B/(4-3B):  Delta0 <= " +
          f"{eps + sum(w * -np.log(1 - np.exp(eps / w) * (3 * B(eps / w) / (4 - 3 * B(eps / w))) ** 2) for (a, b, w) in SL.values()):.5f}")
    print("\n(4) Robustness at L√σ = 2.6: Delta as the flux energies (sigma_eff) or the neutral gap (glueball masses) are scaled down")
    for sf in (1.0, 0.95, 0.9, 0.85, 0.8):
        tot, _ = delta_parts(2.6, sf=sf)
        Ls = np.linspace(2.0, 4.0, 2001); th = next(L for L in Ls if delta_parts(L, sf=sf)[0]["d"] < eps)
        print(f"  sigma_eff/sigma = {sf:.2f}: Delta(2.6) = {tot['d']:.4f}, threshold Delta = 1/20 at L√σ = {th:.3f}")
    for gfac in (1.0, 0.8, 0.7, 0.6, 0.5, 0.4):
        tot, _ = delta_parts(2.6, gf=gfac)
        print(f"  glueball masses x {gfac:.1f} (m0++ = {gfac*M0:.2f}√σ): Delta0(2.6) = {tot['d0']:.2e}, Delta = {tot['d']:.4f}")

if __name__ == "__main__":
    main()
