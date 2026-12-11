"""Lemma P in SU(2) 3D at strong coupling: explicit two-sided bounds on the twist defect
delta = 1 - Z_k/Z_0 on the torus Lx x Ly x Lt (twist in the (x,t) plane, stack of Ly plaquettes).

Theorem L (lower, every beta):  delta >= Lo
Theorem U (upper, every beta, every p' in [1,inf]):  delta <= Up(p')
Formulas: see README.md section 2.  Double precision; no interval arithmetic.
"""
import numpy as np
from scipy.special import ive

NMAX = 80  # characters n = 2j = 0..NMAX (tails are < 1e-30 for the beta used here)


class SU2:
    name = "SU(2)"

    @staticmethod
    def logc0(x):  # c0(x) = int exp((x/2) tr U) dU = 2 I_1(x)/x
        return np.log(2.0 * ive(1, x) / x) + x

    @staticmethod
    def chars(x):  # (dimension d_n = n+1, coefficient c_n = I_{n+1}/I_1, odd flag) for n = 1..NMAX
        n = np.arange(1, NMAX + 1)
        return n + 1.0, ive(n + 1, x) / ive(1, x), (n % 2 == 1)


class Z2:
    name = "Z2"

    @staticmethod
    def logc0(x):
        return np.log(np.cosh(x))

    @staticmethod
    def chars(x):
        return np.array([1.0]), np.array([np.tanh(x)]), np.array([True])


def u_of(G, beta):
    d, c, odd = G.chars(beta)
    return c[0]


def log_Xi(G, x, S):  # 2D torus with S plaquettes: sum over all characters of c^S (trivial one included)
    d, c, odd = G.chars(x)
    return np.log1p(np.sum(c ** S))


def log_LO(G, Lx, Ly, Lt, beta):
    return np.log(2.0 * Ly) + Lx * Lt * np.log(u_of(G, beta))


def log_Lo(G, Lx, Ly, Lt, beta):
    """Theorem L: delta >= 2 Ly u^(Lx Lt) / [ c0(t beta)^S * Xi(t beta) * (1+s2)^(2S) ]."""
    t, S = Lt, Lx * Ly
    d, c, odd = G.chars(beta)
    s2 = np.sum(d ** 2 * c ** t)
    return (log_LO(G, Lx, Ly, Lt, beta) - S * G.logc0(t * beta) - log_Xi(G, t * beta, S)
            - 2 * S * np.log1p(s2))


def log_Up(G, Lx, Ly, Lt, beta, pp, envelope=False):
    """Theorem U with Hoelder exponent p' = pp in [1, inf].  Returns +inf if the cycle sum diverges.
    envelope=True replaces q by s_o in the bracket (monotone in beta; used for the half-line statement)."""
    t, S = Lt, Lx * Ly
    V = S * t
    d, c, odd = G.chars(beta)
    if np.isinf(pp):
        e_o, e_a, pref = 0.0, 1.0, V * beta if G is SU2 else V * beta
        # limit q -> inf of (V/q) log c0(q beta) = V beta  (both groups: sup of the weight exp(beta) resp. exp(K))
        xi = 0.0
    else:
        q = t * pp
        e_o, e_a = 2.0 / pp, 1.0 + 1.0 / pp
        pref = (V / q) * G.logc0(q * beta)
        xi = log_Xi(G, q * beta, S) / pp
    so = np.sum((d ** e_o * c ** t)[odd])
    sa = np.sum(d ** e_a * c ** t)
    qq = so if envelope else so / (1.0 + sa)
    if 3.0 * qq >= 1.0:
        return np.inf
    br = np.log1p(3.0 ** Lx * qq ** 2 / (1.0 - 9.0 * qq ** 2))
    return np.log(2.0 * Ly) + pref + xi + Lx * np.log(so) + (2 * S - Lx) * np.log1p(sa) + br


PGRID = [1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0, np.inf]


def log_Up_best(G, Lx, Ly, Lt, beta, envelope=False):
    vals = [log_Up(G, Lx, Ly, Lt, beta, pp, envelope) for pp in PGRID]
    i = int(np.argmin(vals))
    return vals[i], PGRID[i]


# --- physical-size parametrisation used in kappa-coarse / center-twist ---
def ell_m(n, beta):
    return 3.972 * n / beta * (1 + 0.9 / beta)


def beta_of(n, ell):  # inverse of ell_m in beta
    a = ell / (3.972 * n)
    return 1.8 / (-1.0 + np.sqrt(1.0 + 3.6 * a))
