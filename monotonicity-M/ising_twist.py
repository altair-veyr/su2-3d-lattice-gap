#!/usr/bin/env python3
"""
ising_twist.py — Toro di Ising 2D N x N, esatto (matrice di trasferimento 2^N x 2^N, virgola mobile) [N esatto].
Scomposizione dell'eccesso  delta = log Z_PP - N^2 P  in
   delta_tw    = log( 4 Z_PP / sum_ab Z_ab )          (parte di twist; a,b in {P, A} = periodico/antiperiodico)
   delta_Sigma = log( sum_ab Z_ab / 4 ) - N^2 P       (parte mediata sui twist)
Scopo: vedere in quale dei due pezzi sta il fallimento di (M_delta) nella fase ordinata.
Teorema (Griffiths, cambio di segno degli accoppiamenti): Z_ab/Z_PP non cresce con K  =>  delta_tw non decresce.
Uso: .venv/bin/python monotonicity-M/ising_twist.py > monotonicity-M/out_ising_twist.txt
"""
import numpy as np
from scipy import integrate

def pressure(K):
    # Onsager: P = log 2 + (1/(8 pi^2)) int int log( cosh^2 2K - sinh 2K (cos a + cos b) )
    c, s = np.cosh(2*K)**2, np.sinh(2*K)
    f = lambda b, a: np.log(c - s*(np.cos(a) + np.cos(b)))
    v, _ = integrate.dblquad(f, 0, np.pi, 0, np.pi, epsabs=1e-13, epsrel=1e-13)
    return np.log(2) + v/(2*np.pi**2)

def logZ_all(N, K):
    n = 1 << N
    spins = 1 - 2*((np.arange(n)[:, None] >> np.arange(N)[None, :]) & 1)       # n x N, +-1
    B = np.exp(K*(spins @ spins.T - N))                                        # normalizzata: max 1
    flip = (n - 1) - np.arange(n)
    out = {}
    for a in (0, 1):                                                           # seam spaziale
        eps = np.ones(N); eps[-1] = -1 if a else 1
        d = np.exp(0.5*K*((spins*np.roll(spins, -1, axis=1)*eps).sum(1) - N))
        T = d[:, None]*B*d[None, :]
        w, Vv = np.linalg.eigh(T)
        par = np.einsum('ij,ij->j', Vv, Vv[flip, :])                           # autovalore di R su ogni autovettore
        # autovalori degeneri fra settori: uso direttamente Tr(T^N R) = sum_s (T^N)[s, flip s]
        M = np.linalg.matrix_power(T / w.max(), N)
        lz0 = N*np.log(w.max()) + 2*K*N*N
        out[(a, 0)] = np.log(np.trace(M)) + lz0
        tr = M[np.arange(n), flip].sum()
        out[(a, 1)] = (np.log(tr) if tr > 0 else -np.inf) + lz0
    return out

def run(N, Ks, Ps):
    rows = []
    for K, P in zip(Ks, Ps):
        z = logZ_all(N, K)
        zpp = z[(0, 0)]
        ratios = [np.exp(z[k] - zpp) for k in ((1, 0), (0, 1), (1, 1))]
        S = 1 + sum(ratios)
        d = zpp - N*N*P
        dtw = np.log(4/S)
        rows.append((K, d, dtw, d - dtw, *ratios))
    return np.array(rows)

def negvar(x):
    dx = np.diff(x); return -dx[dx < 0].sum()

if __name__ == "__main__":
    Kc = 0.5*np.log(1 + np.sqrt(2))
    Ks = np.round(np.arange(0.05, 1.2001, 0.01), 4)
    Ps = [pressure(K) for K in Ks]
    print("== Ising 2D, toro N x N: delta = delta_tw + delta_Sigma  [N esatto in virgola mobile] ==")
    print(f" K_c = {Kc:.6f}; griglia K = 0.05 .. 1.20 passo 0.01; P(K) dall'integrale di Onsager")
    print(" variazione negativa totale (somma dei cali lungo la griglia) di ciascun pezzo; 'max twist' = massimo aumento di un rapporto Z_ab/Z_PP fra due K consecutivi (deve essere <= 0)")
    print(f" {'N':>3} {'negvar delta':>14} {'negvar d_tw':>14} {'negvar d_Sigma':>15} {'K max delta':>12} {'max delta':>10} {'min d_Sigma':>12} {'max twist incr':>15}")
    for N in (2, 3, 4, 6, 8, 10):
        r = run(N, Ks, Ps)
        tw_incr = max(np.diff(r[:, j]).max() for j in (4, 5, 6))
        print(f" {N:3d} {negvar(r[:,1]):14.3e} {negvar(r[:,2]):14.3e} {negvar(r[:,3]):15.3e} {r[np.argmax(r[:,1]),0]:12.3f} {r[:,1].max():10.6f} {r[:,3].min():12.6f} {tw_incr:15.3e}")
        if N in (4, 8):
            print(f"   dettaglio N = {N}:  K, delta, delta_tw, delta_Sigma, Z_AP/Z_PP, Z_PA/Z_PP, Z_AA/Z_PP")
            for row in r[::5]:
                print("   " + " ".join(f"{v:11.6f}" for v in row))
    print(" limiti K -> inf attesi: delta -> log 2 = 0.693147, delta_tw -> log 4 = 1.386294, delta_Sigma -> -log 2")
