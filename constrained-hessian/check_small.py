"""Checks 1: dense (basis-free) vs Bloch/Fourier on 4^3->2^3 and 8^3->4^3; ranks; axial vs Landau."""
import itertools, sys, time
import numpy as np
from chlib import Phi_dense, Phi_fourier, bloch_mats

np.set_printoptions(linewidth=150)
chars = [t for t in itertools.product((0, 1), repeat=3)]
print("Double precision (numerical [N]). One adjoint colour component with Z2 holonomy character chi.")
print("Phi = log of Gaussian fluctuation factor (up to sector-independent constants).")
phi = np.array([0.3, 1.1, -2.0])
S, Gm, M, QQ, qb = bloch_mats(phi)
print(f"Bloch sanity at phi={phi}: |Q B|max={qb:.1e}; Gm eig range [{np.linalg.eigvalsh(Gm)[0]:.6f},{np.linalg.eigvalsh(Gm)[-1]:.6f}];"
      f" det(QQ*)/det(Gm)={np.linalg.det(QQ).real/np.linalg.det(Gm).real:.10f} (expected 4^3=64)")
for L in [int(a) for a in sys.argv[1:]] or [4, 8]:
    t0 = time.time()
    V = L ** 3
    print(f"\n=== torus {L}^3 -> {L//2}^3 ; V={V}, expected rank per component 2(V-V')={2*(V-V//8)} ===")
    ref = None
    for chi in chars:
        signs = [(-1) ** c for c in chi]
        theta = [np.pi * c for c in chi]
        r = Phi_dense(L, signs)
        f = Phi_fourier(L, theta)[0]
        if ref is None:
            ref = (r['landau'], r['axial'], f)
        print(f"chi={chi} harmonic={r['harmonic']} rankQ={r['rankQ']} gauge-zero={r['nzero']} rank={r['rank_fluct']} dimAx={r['dim_axial']}"
              f" | spec H'=[{r['minH']:.5f},{r['maxH']:.5f}] M=[{r['minM']:.5f},{r['maxM']:.5f}] axial=[{r['minA']:.5f},{r['maxA']:.5f}]")
        print(f"      Weitzenbock |d*d+dd*-Lap|max={r['weitz']:.1e}; Hodge Laplacian on ker Q >= {r['minHodgeQ']:.5f} (proved >= 2);"
              f" K on ker Q in [{r['minK']:.5f},{r['maxK']:.5f}] (proved >= 8*sqrt(3)-12 = 1.85641)")
        print(f"      dPhi(chi)-dPhi(0): dense-Landau={r['landau']-ref[0]:+.12e}  dense-axial={r['axial']-ref[1]:+.12e}  Bloch={f-ref[2]:+.12e}")
    print(f"[{time.time()-t0:.1f}s]")
