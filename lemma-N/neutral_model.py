#!/usr/bin/env python3
"""LN — the neutral part Delta0 of the telescope in models [S = estimate/model; D-checks = numerical checks of proved statements].

(1) 3D SU(2) effective-string model (fixed-box §8, center-twist §3) with the zero-flux (e = 0) sector split into
    glueballs (0++ 4.72, 2± 7.8 [literature via fixed-box]; optional 0++* 6.83 [a memoria]) with lattice momenta, and
    multi-torelon e = 0 states: two torelons of the same flux e (any transverse momenta, bosons -> unordered pairs, no interaction)
    and the triple (1,0)+(0,1)+(1,1).  Delta0 = sum_S w_S d0_S,  d0_S = 2 log(1+a0(t)) - log(1+a0(2t)),  a0(t) = sum_{e=0 exc.} e^{-t E}.
(2) "first neutral >= two fluxes" in the model; required neutral gap for Delta0 <= 0.004.
(3) 2D lattice SU(2): Turan inequality u_1 <= u_{1/2}^2 (u_j = I_{2j+1}(b)/I_1(b)) -> neutral weight <= (flux weight)^2.
(4) counterexample: SU(2) x decoupled Gaussian scalar of mass m: Delta0 gets + Delta_phi(mL), twists unchanged.
Units sqrt(sigma) = 1.  Usage: .venv/bin/python lemma-N/neutral_model.py > lemma-N/out_neutral_model.txt   (< 30 s, 1 thread)"""
import importlib.util, os, itertools
import numpy as np
from scipy.special import ive
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("sm", os.path.join(here, "..", "fixed-box", "string_model.py"))
sm = importlib.util.module_from_spec(spec); spec.loader.exec_module(sm)          # read-only reuse of E0, M0, M2
E0, M0, M2 = sm.E0, sm.M0, sm.M2
M0S = 6.83                                                                       # 0++* [a memoria, Teper 1998]
SL = ((1, 1, 4), (1, 2, 2), (2, 2, 1))                                           # slices (a L, b L), weights
KM = 8

def flux_levels(Lx, Ly, sf=1.0):
    fx = np.array([np.hypot(sf * E0(Lx), 2 * np.pi * k / Ly) for k in range(-KM, KM + 1)])
    fy = np.array([np.hypot(sf * E0(Ly), 2 * np.pi * k / Lx) for k in range(-KM, KM + 1)])
    fd = np.array([sf * E0(np.hypot(Lx, Ly))])
    return fx, fy, fd

def glue_levels(Lx, Ly, gf=1.0, star=False):
    ms = [(gf * M0, 1), (gf * M2, 2)] + ([(gf * M0S, 1)] if star else [])
    E = []
    for m, mult in ms:
        for kx in range(-KM, KM + 1):
            for ky in range(-KM, KM + 1):
                E += [np.sqrt(m * m + (2 * np.pi * kx / Lx) ** 2 + (2 * np.pi * ky / Ly) ** 2)] * mult
    return np.array(E)

def pairs(E):  # unordered pairs of identical bosons (i <= j)
    i, j = np.triu_indices(len(E)); return E[i] + E[j]

def neutral_levels(Lx, Ly, sf=1.0, gf=1.0, star=False, glue=True, multi=True):
    out = []
    if glue: out.append(glue_levels(Lx, Ly, gf, star))
    if multi:
        fx, fy, fd = flux_levels(Lx, Ly, sf)
        out += [pairs(fx), pairs(fy), pairs(fd), (fx[:, None, None] + fy[None, :, None] + fd[None, None, :]).ravel()]
    return np.concatenate(out) if out else np.array([])

def d0(Lx, Ly, t, **kw):
    E = neutral_levels(Lx, Ly, **kw); a = np.exp(-t * E).sum(); b = np.exp(-2 * t * E).sum()
    return 2 * np.log1p(a) - np.log1p(b), a

def Delta0(L, **kw):
    return sum(w * d0(a * L, b * L, L, **kw)[0] for a, b, w in SL)

def flux_R(L, sf=1.0):
    """sum_S w_S sum_e (weight of e-sector excitations at t = L)^2  -> 'two-flux' prediction ~ sum w (a_e^2/2)*2"""
    s = 0.0
    for a, b, w in SL:
        for f in flux_levels(a * L, b * L, sf):
            ae = np.exp(-L * f).sum(); s += w * ae * ae        # 2 * (a_e^2 / 2): d0 ≈ 2 a0, a0(pairs) ≈ a_e^2/2
    return s

def bisect(f, lo, hi, it=60):
    flo = f(lo)
    for _ in range(it):
        mid = 0.5 * (lo + hi); fm = f(mid)
        if (fm > 0) == (flo > 0): lo, flo = mid, fm
        else: hi = mid
    return 0.5 * (lo + hi)

def main():
    print("(1) Delta0 in the string model, split by origin (units sqrt(sigma); t = L; weights 4,2,1)  [S]")
    print("  L√σ   ℓ=g²L  Δ0_glue    Δ0_multi   Δ0_total   Δ0(+0++*)  'two-flux' Σw·Σ_e a_e²   share_multi")
    for L in (2.0, 2.2, 2.4, 2.5, 2.6, 2.62, 2.65, 2.7, 2.8, 3.0, 3.3, 3.6):
        g = Delta0(L, multi=False); mu = Delta0(L, glue=False); tot = Delta0(L); st = Delta0(L, star=True)
        print(f"  {L:.2f}  {L/0.3351:5.2f}  {g:.3e}  {mu:.3e}  {tot:.3e}  {st:.3e}  {flux_R(L):.3e}             {mu/tot:.2f}")
    for T in (0.004, 0.001):
        Lc = bisect(lambda L: Delta0(L, star=True) - T, 1.0, 4.0)
        print(f"  Δ0 (with 0++*) = {T} at L√σ = {Lc:.3f} (ℓ = {Lc/0.3351:.2f})")
    print("  per slice at L√σ = 2.6 (with 0++*): " + ", ".join(
        f"{a}Lx{b}L: w·d0 = {w*d0(a*2.6, b*2.6, 2.6, star=True)[0]:.2e}" for a, b, w in SL))

    print("\n(2) 'first neutral >= two fluxes' in the model: E0_1 = min(m0++, 2 E_flux) on the LxL slice  [S]")
    for L in (2.0, 2.4, 2.5, 2.55, 2.572, 2.6, 2.65, 3.0, 4.0):
        Ef = E0(L); print(f"  L√σ={L:.3f}: E_flux={Ef:.3f}, 2E_flux={2*Ef:.3f}, m0++={M0:.2f} -> E0_1 >= 2 E_flux: {M0 >= 2*Ef}")
    Ls = bisect(lambda L: 2 * E0(L) - M0, 1.5, 4.0); print(f"  equality 2E_flux = m0++ at L√σ = {Ls:.3f}; for larger boxes the glueball is the lowest neutral state")
    print("  required neutral scale: glueball masses x f (flux unchanged) such that Δ0 = 0.004  [S]")
    for L in (2.6, 2.65, 2.7, 3.0, 3.3):
        f = bisect(lambda f: Delta0(L, gf=f, star=True) - 0.004, 0.2, 1.2)
        print(f"   L√σ={L:.2f}: f = {f:.3f}  (m0++ ≥ {f*M0:.2f}√σ, m0++·L ≥ {f*M0*L:.2f}); margin Δ0(f=1) = {Delta0(L, star=True):.2e} vs 0.004")

    print("\n(3) 2D lattice SU(2): u_j(b) = I_{2j+1}(b)/I_1(b); Turán I_2^2 >= I_1 I_3  =>  u_1 <= u_{1/2}^2  [D, K for Turán; N check]")
    bs = np.concatenate([np.linspace(0.01, 1, 100), np.linspace(1, 200, 2000)])
    def u(j, b): return ive(2 * j + 1, b) / ive(1, b)
    ratio = u(1, bs) / u(0.5, bs) ** 2
    print(f"  max_b u_1/u_(1/2)^2 on b in [0.01,200] = {ratio.max():.6f} (< 1);  log-concavity in j: max u_(j+1/2)u_(j-1/2)/u_j^2 over j<=5: "
          f"{max((u(j+0.5, bs)*u(j-0.5, bs)/u(j, bs)**2).max() for j in (1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5)):.6f}")
    for b in (0.5, 2, 5, 10, 20, 50, 200):
        print(f"  b={b:6.1f}: exponent log u_1 / log u_(1/2) = {np.log(u(1, b))/np.log(u(0.5, b)):.4f}   (strong coupling -> 2, continuum Casimir ratio 8/3 = 2.6667)")
    print("  consequence [D]: on a 2D torus slice of length L, time t, a0 = sum_{j=1,2,..} u_j^{Lt} <= q^2/(1-q^2), q = u_(1/2)^{Lt} <= flux weight;"
          " so d0 <= 2 a0 <= 2q^2/(1-q^2): N follows from U (quadratically) in 2D.")

    print("\n(4) Counterexample to any 'U => N' using only RP, centre Fourier, Schwarz in t: SU(2) x decoupled Gaussian scalar of mass m")
    print("  twists r_k unchanged exactly; Delta0_tot = Delta0_YM + Delta_phi,  Delta_phi = 8 log Z_n - log Z_2n (free lattice scalar) [D];  values [N]:")
    def logZ(N, m):
        k = 2 * np.pi * np.arange(N) / N; s = 4 * np.sin(k / 2) ** 2
        lam = m * m + s[:, None, None] + s[None, :, None] + s[None, None, :]
        return -0.5 * np.log(lam).sum()
    for n in (6, 12):
        row = []
        for mL in (1, 2, 4, 6, 8, 10, 12):
            m = mL / n; row.append(f"mL={mL}: {8*logZ(n, m) - logZ(2*n, m):.2e}")
        print(f"  n={n:2d}: " + ", ".join(row))
    print("  (Delta_phi depends essentially on mL: N fails unless the extra neutral particle has mL ≳ 10; massless limit diverges via the zero mode)")

if __name__ == "__main__":
    main()
