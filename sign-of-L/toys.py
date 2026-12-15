"""Modelli risolubili: come cambia L = log Z((2n)^2 x n/2) - 1/4 log Z((2n)^3) raffinando a taglia fisica fissa.
 (a) [D+N] bosone libero reticolare massivo 3D (gaussiano), a m = mu/n;   (b) [D+N] bosone senza massa (parte di fotone del Villain U(1) 3D)
     + settori di flusso del Villain (funzioni theta, dipendono solo da t = n/beta);
 (c) [D+N] SU(2) 2D esatto (Bessel): analogo L2 = log Z(area n^2) - 1/4 log Z(area 4n^2), beta = n^2/tau;
 (d) [D] costante K della limitazione unilaterale che si ottiene dalla SOLA convessita' in beta.
Uso: .venv/bin/python sign-of-L/toys.py   (1 thread, pochi secondi)"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy.special import ive

def khat2(L): return 4 * np.sin(np.pi * np.arange(L) / L) ** 2
def logZ_gauss(Lx, Ly, Lt, m):                      # -1/2 sum log(m^2 + khat^2), senza costanti (si cancellano in L)
    e = khat2(Lx)[:, None, None] + khat2(Ly)[None, :, None] + khat2(Lt)[None, None, :] + m * m
    e = e.ravel();  e = e[1:] if m == 0 else e
    return -0.5 * np.sum(np.log(e))
def thermal(Ls, Nt, m):                             # -sum_k log(1 - exp(-Nt w_k)),  2 sinh(w/2) = sqrt(m^2 + khat^2)  [D]
    e = (khat2(Ls)[:, None] + khat2(Ls)[None, :] + m * m).ravel()
    if m == 0: e = e[1:]
    w = 2 * np.arcsinh(np.sqrt(e) / 2)
    return -np.sum(np.log1p(-np.exp(-Nt * w))), np.sum(np.exp(-Nt * (w - w.min())))
def L_gauss(n, m): return thermal(2 * n, n // 2, m)[0] - 0.25 * thermal(2 * n, 2 * n, m)[0]
def e_gauss(n, m): return 2 * thermal(2 * n, n, m)[0] - thermal(2 * n, 2 * n, m)[0]
def cont_massive(mu_half, ell_over_tau=4.0, J=80):   # limite continuo: tau*m = mu_half, lato = 4 tau
    j = np.arange(-J, J + 1); kx, ky = np.meshgrid(2 * np.pi * j / ell_over_tau, 2 * np.pi * j / ell_over_tau)
    E = np.sqrt(mu_half ** 2 + kx ** 2 + ky ** 2)
    return -np.sum(np.log1p(-np.exp(-E))) + 0.25 * np.sum(np.log1p(-np.exp(-4 * E)))

print("(a) GAUSSIANO MASSIVO 3D [D+N]: a m = 6.333 t / n (stessa massa fisica del 0++: N_t a m = 3.166 t)")
# controllo dell'identita' spettrale contro il log-det diretto
n, m = 4, 1.3
d = (logZ_gauss(8, 8, 2, m) - 0.25 * logZ_gauss(8, 8, 8, m)); print(f"   controllo: log-det diretto {d:.12f}  =  somma termica {L_gauss(n, m):.12f}")
for t in (1.6202, 2.1047):
    print(f"   t = {t}:  continuo L = {cont_massive(3.166 * t):.5f}")
    print("      n      a m      L_gauss    N_eff = sum_k exp(-N_t (w_k - w_0))    e_gauss")
    prev = None
    for n in (4, 6, 8, 12, 16, 24, 32, 64, 128):
        m = 6.333 * t / n; L = L_gauss(n, m)
        print(f"   {n:4d}  {m:7.4f}  {L:10.6f}   {thermal(2*n, n//2, m)[1]:8.2f} di {(2*n)**2:6d} modi        {e_gauss(n, m):.3e}" + ("   (cala)" if prev is not None and L < prev else ""))
        prev = L
print("\n(b) SENZA MASSA (fotone del Villain U(1) 3D, modo zero escluso) [D+N]: dipende solo da n")
print("      n    L_SB(n)     e_SB(n)")
prev = None; mono = True
for n in (2, 4, 6, 8, 10, 12, 16, 24, 32, 64, 128):
    L = L_gauss(n, 0.0)
    if prev is not None and L >= prev: mono = False
    prev = L
    print(f"   {n:4d}  {L:10.6f}  {e_gauss(n, 0.0):10.6f}")
jj = np.arange(-200, 201); kx, ky = np.meshgrid(2 * np.pi * jj / 4, 2 * np.pi * jj / 4); E = np.sqrt(kx ** 2 + ky ** 2).ravel(); E = E[E > 0]
print(f"   continuo: {-np.sum(np.log1p(-np.exp(-E))) + 0.25*np.sum(np.log1p(-np.exp(-4*E))):.6f};  L_SB strettamente decrescente sui valori calcolati: {mono}")
th = lambda x: 1 + 2 * np.sum(np.exp(-x * np.arange(1, 60) ** 2))
print("   settori di flusso del Villain (monopoli esclusi): Theta(t) = log th(pi^2/4t) + 2 log th(4 pi^2/t) - 3/4 log th(pi^2/t), indipendente da n a t fisso [D]")
for t in (0.5, 1.0, 1.62, 2.1): print(f"      t = {t}:  Theta = {np.log(th(np.pi**2/(4*t))) + 2*np.log(th(4*np.pi**2/t)) - 0.75*np.log(th(np.pi**2/t)):.6f}")

print("\n(c) SU(2) 2D ESATTO [D+N]: Z(A) = sum_j (I_{2j+1}(beta)/I_1(beta))^A,  L2 = log Z(n^2) - 1/4 log Z(4 n^2),  beta = n^2/tau")
def Z2(beta, A): return 1 + np.sum((ive(np.arange(2, 400), beta) / ive(1, beta)) ** A)
for tau in (1.0, 2.0):
    jv = np.arange(1, 200); Cj = jv * (jv + 2) / 2.0        # limite continuo: exp(-tau C_j/..): (I_{k+1}/I_1)^A -> exp(-A (k(k+2))/(2 beta))
    cont = np.log(1 + np.sum(np.exp(-tau * Cj))) - 0.25 * np.log(1 + np.sum(np.exp(-4 * tau * Cj)))
    print(f"   tau = {tau}: continuo {cont:.6f};  n: L2 =", "  ".join(f"{n}: {np.log(Z2(n*n/tau, n*n)) - 0.25*np.log(Z2(n*n/tau, 4*n*n)):.6f}" for n in (2, 3, 4, 6, 8, 16, 32)))

print("\n(d) SOLA CONVESSITA' [D]: se 0 <= delta(N^3; b) <= D per b in [beta-h, beta+h], F_N e P convesse, allora")
print("    beta N^3 (e_N - e_inf)(beta) <= beta N^3 [e_inf(beta-h) - e_inf(beta)] + beta D/(3h);  con e_inf' ~ -c2/beta^2 e h ottimo: K_conv = 2 sqrt(c2 N^3 D/3)")
for N in (12, 16, 20, 32, 64):
    D = 1 / 560; K = 2 * np.sqrt(1.0 * N ** 3 * D / 3)
    print(f"    N = {N:3d}, D = 1/560, c2 = 1:  K_conv = {K:7.2f};  3 K_conv/N = {3*K/N:6.3f}  (margine disponibile 1/160 - 1/560 = {1/160-1/560:.5f})")
