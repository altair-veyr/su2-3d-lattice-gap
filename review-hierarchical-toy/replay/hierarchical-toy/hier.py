"""Modello SU(2) 3D (b=2) con decimazione di Migdal-Kadanoff esatta sui coefficienti di carattere.
Coefficienti c_n, n=2j, f = sum_n (n+1) c_n chi_n, c_0=1. Un passo: f -> (f^zeta)^{*b^2}, zeta=2, b^2=4:
   c~ = coefficienti normalizzati di f^2 ;  c' = c~^4  (componente per componente).
Twist (magnetico, pila di placchette negate): f_k(U) -> f_k(-U): c_n -> (-1)^n c_n, ricorsione invariante.
Chiusura (toro 2D di A placchette grossolane): Z=sum_n c_n^A, Z[z]=sum_n (-1)^n c_n^A, F=-log(Z[z]/Z).
"""
import numpy as np
from scipy.special import ive
import os
NMAX = int(os.environ.get('HT_NMAX',400))   # troncamento in n=2j
NG = int(os.environ.get('HT_NG',1600))    # punti di griglia (midpoint esatto per frequenze < 2*NG; serve NG > 1.5*(NMAX+1))
psi = np.pi*(np.arange(NG)+0.5)/NG
S = np.sin(psi)
n_arr = np.arange(NMAX+1)
SIN = np.sin(np.outer(n_arr+1, psi))      # (NMAX+1, NG)

def wilson_c(beta, nmax=NMAX):
    n = np.arange(nmax+1)
    return ive(n+1, beta)/ive(1, beta)    # r_n = I_{n+1}/I_1 ... normalizzato c_0 = I_1/I_1=1

def f_of(c):
    # f(psi)*sin(psi) = sum (n+1) c_n sin((n+1)psi)
    g = ((n_arr+1)*c) @ SIN
    return g/S
def step(c):
    # f = 1 + h ; f^2 = 1 + 2h + h^2 (precisione relativa anche per c piccoli)
    h = (((n_arr[1:]+1)*c[1:]) @ SIN[1:])/S
    a = (2.0/NG)*(SIN @ (h*h*S))
    t = a/(n_arr+1)
    ct = 2*c + t
    ct[0] = 1.0 + t[0]
    ct = ct/ct[0]
    return ct**4
def flow(c, K):
    out=[c]
    for _ in range(K):
        c = step(c); out.append(c)
    return out
def Fclos(c, A=1):
    cp = c**A
    sgn = (-1.0)**n_arr
    Z = cp.sum(); Zt = (sgn*cp).sum()
    return -np.log(Zt/Z), Z, Zt
def Fclos_stable(c, A=1):
    # 1 - Zt/Z = 2 S_odd/S: calcolo diretto per evitare cancellazione
    cp = c**A
    Sodd = cp[1::2].sum(); S_ = cp.sum()
    return -np.log1p(-2*Sodd/S_)
def sigma(beta, kmax=60):
    c = wilson_c(beta)
    for k in range(kmax):
        if c[1] < 1e-60:
            break
        c = step(c)
    # k livelli: log c1 + (4/3) log 2 = h, h_{k+1}=4 h_k  => sigma = -h/4^k
    # (sicuro solo se c piccolo: c tiny => c~_1=2 c_1)
    return -(np.log(c[1]) + 4.0/3*np.log(2))/4.0**k, k
