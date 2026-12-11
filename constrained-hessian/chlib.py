"""Constrained Gaussian Hessian for one b=2 block step around flat backgrounds (3D).

Each adjoint colour component on a flat background is a scalar field with
holonomy phases exp(i*theta_nu) around the three cycles of the torus L^3
(theta=0: trivial sector; theta in {0,pi}^3\\{0}: Z2-twisted sectors;
generic theta: abelian torons).  Everything below is per component.

Bloch form: cell = one 2^3 block, sites s in {0,1}^3, f(x+2n)=exp(i phi.n) f(x).
Admissible phi for torus side L and holonomy theta: phi=(2 pi n+theta)/(L/2).
"""
import itertools
import numpy as np

SITES = list(itertools.product((0, 1), repeat=3))
SIDX = {s: i for i, s in enumerate(SITES)}
PLAQ = [(0, 1), (0, 2), (1, 2)]


def bloch_shift(phi, nu):
    """(T f)(s) = f(s+e_nu) on the 8-site cell with Bloch phase."""
    T = np.zeros((8, 8), dtype=complex)
    for s in SITES:
        t = list(s)
        if s[nu] == 0:
            t[nu] = 1
            T[SIDX[s], SIDX[tuple(t)]] = 1.0
        else:
            t[nu] = 0
            T[SIDX[s], SIDX[tuple(t)]] = np.exp(1j * phi[nu])
    return T


def bloch_ops(phi):
    """Return d0 (8->24), d1 (24->24), Q (24->3), B (24x21 basis of ker Q), W (8x7)."""
    T = [bloch_shift(phi, nu) for nu in range(3)]
    I8 = np.eye(8)
    d0 = np.vstack([T[nu] - I8 for nu in range(3)])
    d1 = np.zeros((24, 24), dtype=complex)
    for r, (mu, nu) in enumerate(PLAQ):
        # F_{mu nu} = (T_mu - 1) a_nu - (T_nu - 1) a_mu
        d1[8 * r:8 * r + 8, 8 * nu:8 * nu + 8] += T[mu] - I8
        d1[8 * r:8 * r + 8, 8 * mu:8 * mu + 8] -= T[nu] - I8
    Q = np.zeros((3, 24), dtype=complex)
    for mu in range(3):
        Q[mu, 8 * mu:8 * mu + 8] = np.ones(8) @ (I8 + T[mu])
    # local basis of ker Q
    cols = []
    for mu in range(3):
        tr = [k for k in range(3) if k != mu]
        for (e1, e2) in [(1, 0), (0, 1), (1, 1)]:      # non-constant transverse Haar
            for j in (0, 1):
                v = np.zeros(24, dtype=complex)
                for s in SITES:
                    if s[mu] == j:
                        v[8 * mu + SIDX[s]] = 0.5 * (-1) ** (e1 * s[tr[0]] + e2 * s[tr[1]])
                cols.append(v)
        v = np.zeros(24, dtype=complex)                 # transverse-constant, (-1/2,1,-1/2)
        for s in SITES:
            v[8 * mu + SIDX[s]] = 1.0 if s[mu] == 0 else -0.5 * (1 + np.exp(1j * phi[mu]))
        cols.append(v)
    B = np.array(cols).T
    return d0, d1, Q, B


def haar7():
    """Orthonormal basis of block-mean-zero scalars (8x7), phi-independent."""
    cols = []
    for e in itertools.product((0, 1), repeat=3):
        if e == (0, 0, 0):
            continue
        cols.append([(-1) ** (e[0] * s[0] + e[1] * s[1] + e[2] * s[2]) / np.sqrt(8) for s in SITES])
    return np.array(cols).T


W7 = haar7()
P0 = W7 @ W7.T


def bloch_mats(phi):
    """S=B*KB (21x21), Gm=B*B, M (7x7), QQ* (3x3) at Bloch phase phi."""
    d0, d1, Q, B = bloch_ops(phi)
    K = d1.conj().T @ d1 + d0 @ P0 @ d0.conj().T
    S = B.conj().T @ K @ B
    Gm = B.conj().T @ B
    M = W7.T @ d0.conj().T @ d0 @ W7
    return S, Gm, M, Q @ Q.conj().T, np.abs(Q @ B).max()


def phis(L, theta):
    h = L // 2
    ax = [(2 * np.pi * np.arange(h) + theta[nu]) / h for nu in range(3)]
    return itertools.product(*ax)


def Phi_fourier(L, theta):
    """Returns (Phi, -1/2 logdet S, logdet M, 1/2 logdet Gm - 1/2 logdet QQ*)."""
    a = b = c = 0.0
    for phi in phis(L, theta):
        S, Gm, M, QQ, _ = bloch_mats(phi)
        a += -0.5 * np.linalg.slogdet(S)[1]
        b += np.linalg.slogdet(M)[1]
        c += 0.5 * np.linalg.slogdet(Gm)[1] - 0.5 * np.linalg.slogdet(QQ)[1]
    return a + b + c, a, b, c


# ---------------------------------------------------------------- dense, position space
def dense_ops(L, signs):
    """Real operators on the torus L^3; signs[nu]=-1 -> antiperiodic in nu."""
    V = L ** 3
    idx = lambda x: (x[0] * L + x[1]) * L + x[2]
    T = [np.zeros((V, V)) for _ in range(3)]
    for x in itertools.product(range(L), repeat=3):
        for nu in range(3):
            y = list(x)
            y[nu] = (x[nu] + 1) % L
            T[nu][idx(x), idx(tuple(y))] = signs[nu] if x[nu] == L - 1 else 1.0
    I = np.eye(V)
    d0 = np.vstack([T[nu] - I for nu in range(3)])
    d1 = np.zeros((3 * V, 3 * V))
    for r, (mu, nu) in enumerate(PLAQ):
        d1[V * r:V * r + V, V * nu:V * nu + V] += T[mu] - I
        d1[V * r:V * r + V, V * mu:V * mu + V] -= T[nu] - I
    blocks = list(itertools.product(range(0, L, 2), repeat=3))
    Q0 = np.zeros((len(blocks), V))
    for j, y in enumerate(blocks):
        for s in SITES:
            Q0[j, idx((y[0] + s[0], y[1] + s[1], y[2] + s[2]))] = 1.0
    Q = np.zeros((3 * len(blocks), 3 * V))
    for mu in range(3):
        Q[mu * len(blocks):(mu + 1) * len(blocks), mu * V:(mu + 1) * V] = Q0 @ (I + T[mu])
    # axial tree links: (x,0) with x=(0,0,0) in block; (x,1) with x=(.,0,0); (x,2) with x=(.,.,0)
    tree = np.zeros(3 * V, dtype=bool)
    for x in itertools.product(range(L), repeat=3):
        s = (x[0] % 2, x[1] % 2, x[2] % 2)
        if s == (0, 0, 0):
            tree[0 * V + idx(x)] = True
        if s[1] == 0 and s[2] == 0:
            tree[1 * V + idx(x)] = True
        if s[2] == 0:
            tree[2 * V + idx(x)] = True
    return d0, d1, Q0, Q, tree


def nullspace(A, tol=1e-9):
    u, s, vt = np.linalg.svd(A, full_matrices=True)
    rank = int((s > tol).sum())
    return vt[rank:].T, rank


def Phi_dense(L, signs):
    """Landau form (no local bases used) and Balaban axial form. Returns dict."""
    d0, d1, Q0, Q, tree = dense_ops(L, signs)
    V = L ** 3
    NQ, rQ = nullspace(Q)
    H = NQ.T @ (d1.T @ d1) @ NQ
    ev = np.linalg.eigvalsh(H)
    nzero = int((ev < 1e-8).sum())
    N0, r0 = nullspace(Q0)
    M = N0.T @ (d0.T @ d0) @ N0
    evM = np.linalg.eigvalsh(M)
    ldQQ = np.linalg.slogdet(Q @ Q.T)[1]
    landau = -0.5 * ldQQ - 0.5 * np.log(ev[nzero:]).sum() + 0.5 * np.log(evM).sum()
    # axial
    QA = Q[:, ~tree]
    NA, rA = nullspace(QA)
    dA = d1[:, ~tree] @ NA
    evA = np.linalg.eigvalsh(dA.T @ dA)
    axial = -0.5 * np.linalg.slogdet(QA @ QA.T)[1] - 0.5 * np.log(evA).sum()
    hodge = d1.T @ d1 + d0 @ d0.T
    lap = d0.T @ d0
    weitz = np.abs(hodge - np.kron(np.eye(3), lap)).max()
    evHodge = np.linalg.eigvalsh(NQ.T @ hodge @ NQ)
    P0full = N0 @ N0.T
    evK = np.linalg.eigvalsh(NQ.T @ (d1.T @ d1 + d0 @ P0full @ d0.T) @ NQ)
    return dict(weitz=weitz, minHodgeQ=evHodge[0], minK=evK[0], maxK=evK[-1], landau=landau, axial=axial, rankQ=rQ, dimkerQ=NQ.shape[1], nzero=nzero,
                rank_fluct=NQ.shape[1] - nzero, minH=ev[nzero], maxH=ev[-1],
                minM=evM[0], maxM=evM[-1], dim_axial=NA.shape[1], minA=evA[0], maxA=evA[-1],
                harmonic=int((np.linalg.eigvalsh(d1.T @ d1 + d0 @ d0.T) < 1e-9).sum()))
