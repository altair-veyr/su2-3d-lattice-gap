"""Passo di stabilita' in un caso esatto e non perturbativo: SU(2) di Wilson in 2D sul toro n x n.
Blocco b=2 = decimazione esatta (kernel = delta sui link conservati, normalizzato): l'azione effettiva resta a una placchetta,
   f_eff = sum_m (m+1) c_m(beta')^4 chi_m ,   f_W = exp(beta (cos psi - 1)) ;  taglia fisica fissa in 2D: beta' = 4 beta, n' = 2n.
Toro di A = n^2 placchette: Z_0 = sum_m chat_m^A, Z_k = sum_m (-1)^m chat_m^A (twist = una placchetta col segno, ovunque).
Interpolazione: f_s = f_W^(1-s) f_eff^s ;  D = sum_p d(V_p), d = log f_W - log f_eff ;  dF/ds = <D>_{s,k} - <D>_{s,0}.
Tutto double [N]; quadratura a punto medio sull'angolo di classe.
"""
import numpy as np
from scipy.special import ive
NMAX, NG = 600, 6000
psi = np.pi * (np.arange(NG) + 0.5) / NG
S = np.sin(psi); m_arr = np.arange(NMAX + 1)
SIN = np.sin(np.outer(m_arr + 1, psi))
sgn = (-1.0) ** m_arr
def coeffs(f):                      # chat_m = int f chi_m dU / (m+1),  dU = (2/pi) sin^2 psi dpsi
    return (2.0 / NG) * (SIN @ (f * S)) / (m_arr + 1)
def wil_c(beta): return ive(m_arr + 1, beta) / ive(1, beta)
def setup(beta, k=4):
    """log f_W, log f_eff (normalizzati: c_0 = 1 in entrambi), maschera dei punti affidabili."""
    cw = wil_c(beta)
    lw = beta * (np.cos(psi) - 1); lw = lw - np.log(coeffs(np.exp(lw))[0])
    ce = wil_c(k * beta) ** 4       # decimazione esatta di 4 placchette a beta' = 4 beta
    fe = ((m_arr + 1) * ce) @ SIN / S
    mask = (fe > 1e-11 * fe.max()) & (np.exp(lw) > 1e-11 * np.exp(lw).max())
    le = np.where(mask, np.log(np.where(mask, fe, 1.0)), 0.0)
    return lw, le, mask, cw, ce
def state(lw, le, mask, s, A):
    fs = np.where(mask, np.exp((1 - s) * lw + s * le), 0.0)
    d = np.where(mask, le * 0 + (lw - le), 0.0)     # d = S_eff - S_W per placchetta = log f_W - log f_eff
    c = coeffs(fs); c1 = coeffs(fs * d); c2 = coeffs(fs * d * d)
    out = {}
    for name, sg in (('0', 1.0), ('k', sgn)):
        w = sg * c ** A; Z = w.sum()
        # <d_p> = sum_m (+-)^m c_m^(A-1) c1_m / Z  (una placchetta marcata; identica per ogni placchetta)
        dm = (sg * c ** (A - 1) * c1).sum() / Z
        # Var(D) = A <d^2> + A(A-1) <d d'> - A^2 <d>^2
        d2 = (sg * c ** (A - 1) * c2).sum() / Z
        dd = (sg * c ** (A - 2) * c1 * c1).sum() / Z if A > 1 else 0.0
        out[name] = (Z, dm, A * d2 + A * (A - 1) * dd - (A * dm) ** 2, d2 - dm * dm)
    return out
def F_of(c, A):
    cp = c ** A
    return -np.log1p(-2 * cp[1::2].sum() / cp.sum())
xs, ws = np.polynomial.legendre.leggauss(12); xs = (xs + 1) / 2; ws = ws / 2
if __name__ == '__main__':
    print(__doc__)
    for (n0, b0, tag) in ((2, 2.0, 'A/beta = 2'), (2, 4.0, 'A/beta = 1'), (2, 1.0, 'A/beta = 4'), (3, 3.0, 'A/beta = 3')):
        print(f'--- linea a taglia fisica fissa: n_j = {n0}*2^j, beta_j = {b0}*4^j ({tag}) ---')
        print('  j   n   beta      F_j(W)       F_{j+1}(W)    eps=F_{j+1}-F_j  int_s(dF/ds)   |diff|   eps*beta  rapporto | delta_p(s=0)  delta_p(s=1)  sd(d)   | n*sd(d) [linea]  A*sd(d) [vol.] | Bogoliubov sup   int Var_0(D)')
        prev = None
        for j in range(0, 5):
            n = n0 * 2 ** j; beta = b0 * 4 ** j; A = n * n
            if 4 * beta > 2100: break
            lw, le, mask, cw, ce = setup(beta)
            F0 = F_of(cw, A); F1 = F_of(ce, A)             # F1 = F esatta del toro fine (2n)^2 a 4 beta
            F1chk = F_of(wil_c(4 * beta), 4 * A)
            eps = F1 - F0
            integ = 0.0; var0 = 0.0
            for x, w in zip(xs, ws):
                st = state(lw, le, mask, x, A)
                integ += w * A * (st['k'][1] - st['0'][1]); var0 += w * st['0'][2]
            s0 = state(lw, le, mask, 0.0, A); s1 = state(lw, le, mask, 1.0, A)
            dp0 = s0['k'][1] - s0['0'][1]; dp1 = s1['k'][1] - s1['0'][1]
            sd = np.sqrt(s0['0'][3])
            bog = A * (s0['k'][1] - s1['0'][1])             # <D_k>_{0,k} - <D_0>_{1,0} >= eps  [D]
            ratio = (prev / eps) if prev else float('nan'); prev = eps
            print(f'  {j}  {n:3d} {beta:7.1f}  {F0:.9e} {F1:.9e} {eps:+.6e} {integ:+.6e} {abs(eps-integ):.1e} {eps*beta:+.5f} {ratio:8.3f} |'
                  f' {dp0:+.4e}  {dp1:+.4e}  {sd:.3e} | {n*sd:.3e}        {A*sd:.3e}     | {bog:+.4e}      {var0:.4e}   (controllo F fine: {abs(F1-F1chk):.1e})')
        print()
