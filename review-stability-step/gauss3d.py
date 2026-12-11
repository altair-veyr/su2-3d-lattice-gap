"""Prototipo gaussiano 3D (una componente di colore, carattere chi in {0,1}^3) del passo di stabilita'.
Blocco b=2 con vincolo Q a = A (media di Balaban linearizzata, come in constrained-hessian/).
Per ogni momento di Bloch grosso phi:  G(phi) = forma quadratica dell'azione effettiva (3x3, rango 2),
W(phi)/2 = Wilson grosso con la normalizzazione abbinata (beta_j = beta_{j+1}/2).
Risposta dei modi conservati:  R(n,chi) = 1/2 [sum_{grid chi} - sum'_{grid 0}] log( det_T G / det_T (W/2) ).
Controllo indipendente [N]:  Func(2n) - Func(n) - R(n) + DPhi(n) = costante (DPhi da constrained-hessian/output_decay.txt).
Tutto in double: [N].
"""
import numpy as np, itertools, sys, re, os
np.set_printoptions(linewidth=200)
sites = list(itertools.product((0, 1), repeat=3))
sidx = {x: i for i, x in enumerate(sites)}
def lidx(x, mu): return 3 * sidx[x] + mu
def shift(x, mu):
    y = list(x); y[mu] += 1; wrap = 0
    if y[mu] == 2: y[mu] = 0; wrap = 1
    return tuple(y), wrap
PL = [(0, 1), (0, 2), (1, 2)]
# struttura: d1 = sum di termini (riga, colonna, segno, vettore d'avvolgimento)
terms = []
for x in sites:
    for ip, (mu, nu) in enumerate(PL):
        r = 3 * sidx[x] + ip
        xm, wm = shift(x, mu); xn, wn = shift(x, nu)
        em = np.zeros(3); em[mu] = wm; en = np.zeros(3); en[nu] = wn
        terms.append((r, lidx(x, mu), +1, np.zeros(3)))
        terms.append((r, lidx(xm, nu), +1, em))
        terms.append((r, lidx(xn, mu), -1, en))
        terms.append((r, lidx(x, nu), -1, np.zeros(3)))
qterms = []
for x in sites:
    for mu in range(3):
        xm, wm = shift(x, mu); em = np.zeros(3); em[mu] = wm
        qterms.append((mu, lidx(x, mu), 1 / 8, np.zeros(3)))
        qterms.append((mu, lidx(xm, mu), 1 / 8, em))

def build(phi, terms, shape):
    # phi: (N,3) -> (N,)+shape complesso
    M = np.zeros((phi.shape[0],) + shape, dtype=complex)
    for r, c, s, w in terms:
        M[:, r, c] += s * np.exp(1j * (phi @ w))
    return M

def GW(phi):
    """G(phi), W(phi)/2 proiettati sul trasverso (2x2) + matrici 3x3 complete."""
    N = phi.shape[0]
    d1 = build(phi, terms, (24, 24)); Q = build(phi, qterms, (3, 24))
    H = np.conj(np.swapaxes(d1, 1, 2)) @ d1
    Qh = np.conj(np.swapaxes(Q, 1, 2))
    Qp = Qh @ np.linalg.inv(Q @ Qh)                       # pseudo-inversa (24x3)
    # base di ker Q: da SVD
    U, S, Vh = np.linalg.svd(Q, full_matrices=True)
    Nb = np.conj(np.swapaxes(Vh[:, 3:, :], 1, 2))          # (N,24,21)
    Nh = np.conj(np.swapaxes(Nb, 1, 2))
    HN = H @ Nb
    Mk = Nh @ HN
    Mp = np.linalg.pinv(Mk, rcond=1e-10, hermitian=True)
    Heff = H - HN @ Mp @ np.conj(np.swapaxes(HN, 1, 2))
    G = np.conj(np.swapaxes(Qp, 1, 2)) @ Heff @ Qp
    G = (G + np.conj(np.swapaxes(G, 1, 2))) / 2
    e = np.exp(1j * phi)                                   # (N,3)
    dc = np.zeros((N, 3, 3), dtype=complex)
    for ip, (mu, nu) in enumerate(PL):
        dc[:, ip, mu] += 1 - e[:, nu]
        dc[:, ip, nu] += e[:, mu] - 1
    W2 = (np.conj(np.swapaxes(dc, 1, 2)) @ dc) / 2
    return G, W2

def transverse(phi, G, W2):
    v = np.exp(1j * phi) - 1                               # direzione di gauge grossa
    nv = np.linalg.norm(v, axis=1)
    # base ortonormale del complemento di v
    A = np.concatenate([v[:, :, None], np.broadcast_to(np.eye(3), (len(phi), 3, 3))], axis=2)
    Qm, _ = np.linalg.qr(A)
    P = Qm[:, :, 1:3]
    Ph = np.conj(np.swapaxes(P, 1, 2))
    return Ph @ G @ P, Ph @ W2 @ P, nv

def grid(n, chi, drop0=False):
    m = np.array(list(itertools.product(range(n), repeat=3)), dtype=float)
    if drop0: m = m[1:]
    return (2 * np.pi * m + np.pi * np.array(chi)) / n

def resp(n, chi, ss=(0.0, 0.5, 1.0)):
    """R(n,chi), integrando della risposta a vari s, residuo di gauge."""
    out = []
    for c, drop in ((chi, False), ((0, 0, 0), True)):
        phi = grid(n, c, drop)
        G, W2 = GW(phi)
        GT, WT, nv = transverse(phi, G, W2)
        v = np.exp(1j * phi) - 1
        gres = np.abs(np.einsum('nij,nj->ni', G, v)).max()
        ld = np.log(np.linalg.det(GT).real) - np.log(np.linalg.det(WT).real)
        integ = [0.5 * np.trace((GT - WT) @ np.linalg.inv((1 - s) * WT + s * GT), axis1=1, axis2=2).real.sum() for s in ss]
        mx = np.abs(np.linalg.eigvalsh(GT) / np.linalg.eigvalsh(WT) - 1).max()
        out.append((0.5 * ld.sum(), integ, gres, mx))
    R = out[0][0] - out[1][0]
    integ = [a - b for a, b in zip(out[0][1], out[1][1])]
    return R, integ, max(out[0][2], out[1][2]), out[0][0], out[1][0], max(out[0][3], out[1][3])

def Func(L, chi):
    def lap(p): return (2 - 2 * np.cos(p)).sum(axis=1)
    return 0.5 * (np.log(lap(grid(L, chi))).sum() - np.log(lap(grid(L, (0, 0, 0), True))).sum())

def read_dphi():
    d = {}
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'constrained-hessian', 'output_decay.txt')
    for line in open(f):
        m = re.match(r'\s*(\d+)\s+([-+]\S+)\s+([-+]\S+)\s+([-+]\S+)\s+\|', line)
        if m: d[int(m.group(1))] = [float(m.group(i)) for i in (2, 3, 4)]
    return d

if __name__ == '__main__':
    ns = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24, 32]
    dphi = read_dphi()
    chis = [(0, 0, 1), (0, 1, 1), (1, 1, 1)]
    print(__doc__)
    # controllo a piccolo phi: G -> W/2
    phi = np.array([[0.01, 0.02, -0.015], [0.1, 0.05, 0.2]])
    G, W2 = GW(phi); GT, WT, nv = transverse(phi, G, W2)
    print('Controllo G ~ W/2 a piccolo phi: autovalori trasversi di G / (Delta\'/2):')
    for i in range(2): print('  phi=', phi[i], np.linalg.eigvalsh(GT[i]) / np.linalg.eigvalsh(WT[i]))
    print()
    print('Tabella 1. R_j(n) = risposta dei modi conservati, carattere con j direzioni antiperiodiche (per componente).')
    print('  integrando a s=0, 1/2, 1 (per j=1): d/ds della parte di risposta; gres = max|G v_gauge|; maxdev = max |g/w - 1| sugli autovalori')
    print('  n       R1           R2           R3      | n^2 R1    n^2 R2    n^2 R3  | integr.(s=0)  (s=1/2)   (s=1)   |  gres   maxdev')
    res = {}
    for n in ns:
        row = []
        for chi in chis:
            R, integ, gres, a, b, mx = resp(n, chi)
            row.append((R, integ, gres, mx))
        res[n] = [r[0] for r in row]
        print(f' {n:3d}  {row[0][0]:+.5e} {row[1][0]:+.5e} {row[2][0]:+.5e} | {n*n*row[0][0]:+.4f} {n*n*row[1][0]:+.4f} {n*n*row[2][0]:+.4f} |'
              f' {row[0][1][0]:+.4e} {row[0][1][1]:+.4e} {row[0][1][2]:+.4e} | {max(r[2] for r in row):.1e} {max(r[3] for r in row):.3f}', flush=True)
    print()
    print('Tabella 2. Controllo indipendente: c_j(n) = Func_j(2n) - Func_j(n) - R_j(n) + DPhi_j(2n) deve essere costante in n')
    print('  (Func = differenza dei log det non vincolati, calcolata direttamente; DPhi = Delta_j di constrained-hessian, L=2n).')
    print('  n      c1            c2            c3        |  DPhi1(2n)    R1(n)     Func1(2n)-Func1(n)')
    for n in ns:
        if 2 * n not in dphi or 2 * n > 64: continue
        cs = [Func(2 * n, chi) - Func(n, chi) - res[n][j] + dphi[2 * n][j] for j, chi in enumerate(chis)]
        print(f' {n:3d}  {cs[0]:+.9f} {cs[1]:+.9f} {cs[2]:+.9f} | {dphi[2*n][0]:+.4e} {res[n][0]:+.4e} {Func(2*n,chis[0])-Func(n,chis[0]):+.9f}')
    print('  (-log 2 = %.9f)' % (-np.log(2)))
    print()
    print('Tabella 3. Incremento gaussiano per settore di twist: eps^G = R - DPhi (somma sulle tre componenti di colore).')
    print('  singolo m=e_i: 2*(j=1)+(j=2) ; |m|=2: (1)+(2)+(3) ; |m|=3: 3*(2).  Soglia di U: 459/140000 = 0.003279')
    print('  n     R singolo   -DPhi singolo   eps^G singolo |  eps^G |m|=2    eps^G |m|=3  | R/blocco (singolo)')
    for n in ns:
        R1, R2, R3 = res[n]
        if 2 * n in dphi: D1, D2, D3 = dphi[2 * n]; tag = ''
        else: D1 = D2 = D3 = 0.0; tag = ' (DPhi non tabulato: |DPhi| < 3e-10, posto 0)' if n > 16 else ' (DPhi non tabulato)'
        print(f' {n:3d}  {2*R1+R2:+.4e}  {-(2*D1+D2):+.4e}   {2*R1+R2-(2*D1+D2):+.4e}  | {R1+R2+R3-(D1+D2+D3):+.4e}  {3*R2-3*D2:+.4e} | {(2*R1+R2)/n**3:+.3e}{tag}')
    print()
    # localita' di kappa = G - W/2
    n = 16
    phi = grid(n, (0, 0, 0)); G, W2 = GW(phi)
    K = np.fft.ifftn((G - W2).reshape(n, n, n, 3, 3), axes=(0, 1, 2))
    print('Tabella 4. Localita\' di D: norma di Frobenius del nucleo K(x) = TF^-1 di (G - W/2), toro grosso 16^3, lungo l\'asse x=(r,0,0) e la diagonale (r,r,r)')
    for r in range(0, 9):
        print(f'   r={r}:  asse {np.linalg.norm(K[r,0,0]):.3e}   diagonale {np.linalg.norm(K[r,r,r]):.3e}')
    print()
    print('Tabella 5. Taglia di D per blocco (parte quadratica, settore periodico, per componente): <d>_s = (1/2V\') sum\' tr[(G_T-W_T)((1-s)W_T+sG_T)^-1]')
    print('  e sensibilita\' al settore per blocco delta(s) = [<D>_{s,chi} - <D>_{s,0}]/V\' (chi=(0,0,1), sola risposta).')
    print('  n     <d>_{s=0}   <d>_{s=1}  | delta(0)     delta(1)    | delta(0)/<d>_0')
    for n in [4, 8, 16]:
        vals = {}
        for c, drop in (((0, 0, 1), False), ((0, 0, 0), True)):
            phi = grid(n, c, drop); G, W2 = GW(phi); GT, WT, nv = transverse(phi, G, W2)
            vals[c] = [0.5 * np.trace((GT - WT) @ np.linalg.inv((1 - s) * WT + s * GT), axis1=1, axis2=2).real.sum() for s in (0.0, 1.0)]
        V = n ** 3; p = vals[(0, 0, 0)]; t = vals[(0, 0, 1)]
        print(f' {n:3d}   {p[0]/V:+.5f}   {p[1]/V:+.5f}  | {(t[0]-p[0])/V:+.3e}  {(t[1]-p[1])/V:+.3e} | {(t[0]-p[0])/p[0]:+.2e}')
