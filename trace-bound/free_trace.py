"""trace-bound/free_trace.py -- Gaussian (free-gluon) model of the normalized thermal
trace Q_a(u) = Tr e^{-u H_a} = Tr(T^{u/a}) / lambda_max^{u/a} on a periodic slice,
as the lattice spacing a -> 0 at fixed physical size.  NUMERICAL [N] (double precision),
a model, not SU(2).  Also: n = 2 certified data -> normalized traces at u = t.

Model: 3 colours x 1 transverse polarisation per spatial momentum k != 0 (2+1 D),
lattice transfer-matrix dispersion cosh(a w) = 1 + a^2 (s^2 + m^2)/2,
s^2 = sum_i (4/a^2) sin^2(k_i a/2).  log Q = -3 sum_k log(1 - e^{-u w_k}).
k = 0 (toron / holonomy modes) excluded for m = 0 (compact in SU(2), see README).
Units: l = 1 (slice short side), telescope time t = l.
Run: .venv/bin/python trace-bound/free_trace.py > trace-bound/out_free_trace.txt  (< 30 s)
"""
import math
import numpy as np

NCOL = 3  # adjoint colours, one transverse polarisation each in 2+1 D


def omegas_lattice(Nx, Ny, a, m):
    kx = 2 * np.pi * np.arange(Nx) / (Nx * a)
    ky = 2 * np.pi * np.arange(Ny) / (Ny * a)
    s2 = (4 / a**2) * (np.sin(kx[:, None] * a / 2) ** 2 + np.sin(ky[None, :] * a / 2) ** 2)
    om = np.arccosh(1 + a**2 * (s2 + m**2) / 2) / a
    om = om.ravel()
    if m == 0:
        om = om[1:]  # drop k = 0
    return om


def omegas_cont(Lx, Ly, m, K=600):
    i = np.arange(-K, K + 1)
    kx = 2 * np.pi * i / Lx
    ky = 2 * np.pi * i / Ly
    om = np.sqrt(kx[:, None] ** 2 + ky[None, :] ** 2 + m**2).ravel()
    if m == 0:
        om = om[om > 0]
    return om


def logQ(om, u):
    return -NCOL * np.sum(np.log1p(-np.exp(-u * om)))


def main():
    slices = [(1, 1), (2, 1), (2, 2)]  # n x n, 2n x n, 2n x 2n in units of l
    us = [0.5, 0.75, 1.0]
    for m in (0.0, 12.0):
        print(f"=== mass m*l = {m:g}  ({'massless gluons, k=0 excluded' if m == 0 else 'gapped toy'}) ===")
        for (Lx, Ly) in slices:
            print(f"-- slice {Lx}l x {Ly}l --")
            head = "   N=l/a " + "".join(f"  logQ(u={u:4.2f})" for u in us) + "   E0*l (vacuum, diverges)"
            print(head)
            for N in (4, 8, 16, 32, 64, 128, 256):
                a = 1.0 / N
                om = omegas_lattice(Lx * N, Ly * N, a, m)
                row = "".join(f"  {logQ(om, u):14.8f}" for u in us)
                print(f"   {N:5d} {row}   {NCOL * 0.5 * om.sum():.4e}")
            omc = omegas_cont(Lx, Ly, m)
            row = "".join(f"  {logQ(omc, u):14.8f}" for u in us)
            print(f"   cont. {row}")
            # check  log Q(u) <= D(u) = 2 log Q(u) - log Q(2u) <= 2 log Q(u)  at N = 64, u = 0.5
            om = omegas_lattice(Lx * 64, Ly * 64, 1 / 64, m)
            lq, lq2 = logQ(om, 0.5), logQ(om, 1.0)
            D = 2 * lq - lq2
            print(f"   check N=64,u=0.5: logQ={lq:.6f} <= D={D:.6f} <= 2logQ={2*lq:.6f}: {lq <= D <= 2*lq}")
        print()
    # Stefan-Boltzmann check: continuum massless log Q ~ NCOL*zeta(3)*A/(2 pi u^2) for u << l
    z3 = 1.2020569031595942
    for u in (0.1, 0.05):
        print(f"SB check slice 1x1, u={u}: logQ_cont={logQ(omegas_cont(1, 1, 0.0, K=2000), u):.4f}, "
              f"NCOL*zeta(3)/(2 pi u^2)={NCOL * z3 / (2 * math.pi * u * u):.4f}")
    print()
    # n = 2 certified data (coarse-cert sections 3-4, beta = 0.6129): normalized traces at u = t.
    # A0 <= min over the two bounds from d0 >= log(1+A0) (since Q(2t) <= Q(t)) and
    # d0 >= log(1 + 2A0/(1+A0^2)) (lemma-N); Ach = (1+A0)(1/p0 - 1), 1/p0 = exp(-log p0).
    # Inputs are the published upper bounds; outputs rounded UP (factor 1+1e-9 then ceil at 4 digits).
    data = {"2x2 (cube)": (3.26e-5, 2.106e-3), "2x4": (5.79e-5, 2.093e-3), "4x4": (4.18e-4, 2.07e-4)}
    print("n = 2, beta = 0.6129, u = t = 2a: certified-derived upper bounds (outward)")
    for name, (d0, mlogp0) in data.items():
        y = math.expm1(d0)
        a1 = y  # from log(1+A) <= d0
        a2 = (1 - math.sqrt(1 - y * y)) / y  # small root; large root excluded by a1
        A0 = min(a1, a2) * (1 + 1e-9)
        Ach = (1 + A0) * math.expm1(mlogp0) * (1 + 1e-9)
        up = lambda x: math.ceil(x * 1e4 / 10 ** math.floor(math.log10(x))) / 1e4 * 10 ** math.floor(math.log10(x))
        print(f"   slice {name:10s}: A0(t) <= {up(A0):.4e}, Ach(t) <= {up(Ach):.4e}, Q(t)-1 <= {up(A0 + Ach):.4e}")


if __name__ == "__main__":
    main()
