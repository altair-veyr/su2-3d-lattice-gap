"""Strumenti comuni per contraction-programme/.
Riusa (in sola lettura) il modello di ../hierarchical-toy/hier.py e aggiunge:
 - fusione esatta SU(2) a termini positivi (Clebsch-Gordan) e Jacobiano del passo in coordinate L_n = -log c_n;
 - coefficienti di carattere di un peso di plaquette arbitrario (quadratura sulla griglia di hier.py);
 - sigma_lat e linea di fisica costante per una famiglia arbitraria.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'hierarchical-toy'))
import numpy as np
import hier
from hier import step, flow, Fclos_stable, wilson_c, n_arr, SIN, S, NG, NMAX
from scipy.special import ive
from scipy.optimize import brentq

def villain_c(beta, nmax=NMAX):
    n = np.arange(nmax+1)
    return np.exp(-n*(n+2)/(2.0*beta))

def c_from_logf(logf, nmax=NMAX):
    """c_n (normalizzati c_0=1) di f(psi)=exp(logf(psi)) con la quadratura a punto medio di hier.py
    (esatta per polinomi trigonometrici di grado < 2 NG; f intera => errore di aliasing trascurabile)."""
    psi = hier.psi
    lf = logf(psi); f = np.exp(lf - lf.max())
    raw = (2.0/NG) * (SIN[:nmax+1] @ (f*S)) / (np.arange(nmax+1)+1)
    return raw/raw[0]

def fusion_K(c):
    """K[c,m] = sum_{b=|c-m|..min(c+m,N), b = c+m mod 2} d_b c_b  (somme di code: precisione relativa piena)."""
    N = len(c)-1
    d = np.arange(N+1)+1.0
    w = d*c
    Q = np.zeros((2, N+3))
    for p in (0,1):
        wp = np.where(np.arange(N+1)%2==p, w, 0.0)
        Q[p,:N+1] = np.cumsum(wp[::-1])[::-1]
    cc, mm = np.meshgrid(np.arange(N+1), np.arange(N+1), indexing='ij')
    lo = np.abs(cc-mm); hi = np.minimum(cc+mm, N)
    par = (cc+mm)%2
    K = Q[par, lo] - Q[par, hi+1]
    # Q contiene solo la parita' giusta; con lo e hi della stessa parita' di (c+m) la differenza e' esatta
    return K

def step_exact(c):
    """Passo MK (b=2,d=3): c~ = coeff. normalizzati di f^2 (fusione esatta), c' = c~^4. Restituisce anche raw e K."""
    N = len(c)-1; d = np.arange(N+1)+1.0
    K = fusion_K(c)
    raw = (K @ (d*c))/d
    ct = raw/raw[0]
    return ct**4, raw, K

def jacobian_L(c):
    """J[n,m] = dL'_n/dL_m, n,m = 1..N, L = -log c, al punto c (normalizzazione c_0=1 inclusa)."""
    N = len(c)-1; d = np.arange(N+1)+1.0
    cp, raw, K = step_exact(c)
    Jraw = 2.0*d[None,:]*K/d[:,None]          # d raw_c / d c_m
    G = Jraw/raw[:,None] - Jraw[0:1,:]/raw[0]  # d log c~_c / d c_m
    J = 4.0*G*c[None,:]                        # dL'_c/dL_m = -4 dlog c~/dc_m * dc_m/dL_m, dc_m/dL_m = -c_m
    return J[1:,1:], cp

def sigma_family(cfun, beta, kmax=60):
    c = cfun(beta)
    for k in range(kmax):
        if c[1] < 1e-60: break
        c = step(c)
    return -(np.log(c[1]) + 4.0/3*np.log(2))/4.0**k

def beta_for_sigma(cfun, sig, lo=0.3, hi=5000.0):
    f = lambda lb: np.log(sigma_family(cfun, np.exp(lb))) - np.log(sig)
    return float(np.exp(brentq(f, np.log(lo), np.log(hi), xtol=1e-13)))

def line_of_physics(cfun, beta0, J):
    s0 = sigma_family(cfun, beta0)
    return [beta0] + [beta_for_sigma(cfun, s0/4.0**j) for j in range(1, J+1)], s0
