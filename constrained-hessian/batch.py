"""Batched Bloch matrices: S(phi) (21x21, basis rescaled so that Gram has unit diagonal at
cos(phi)=0, i.e. transverse-constant vectors divided by sqrt(6)) and M(phi) (7x7)."""
import itertools
import numpy as np
from chlib import SITES, SIDX, PLAQ, W7, P0, bloch_mats

T0 = np.zeros((3, 8, 8)); T1 = np.zeros((3, 8, 8))
for nu in range(3):
    for s in SITES:
        t = list(s); t[nu] = 1 - s[nu]
        (T0 if s[nu] == 0 else T1)[nu, SIDX[s], SIDX[tuple(t)]] = 1.0
SCALE = np.ones(21); SCALE[[6, 13, 20]] = 1 / np.sqrt(6.0)


def mats(phi):
    """phi: (N,3) -> S (N,21,21) hermitian, M (N,7,7) hermitian."""
    phi = np.atleast_2d(phi); N = len(phi)
    z = np.exp(1j * phi)
    I8 = np.eye(8)
    T = [T0[nu][None] + z[:, nu, None, None] * T1[nu][None] for nu in range(3)]
    d0 = np.concatenate([T[nu] - I8 for nu in range(3)], axis=1)          # (N,24,8)
    d1 = np.zeros((N, 24, 24), dtype=complex)
    for r, (mu, nu) in enumerate(PLAQ):
        d1[:, 8*r:8*r+8, 8*nu:8*nu+8] += T[mu] - I8
        d1[:, 8*r:8*r+8, 8*mu:8*mu+8] -= T[nu] - I8
    B = np.zeros((N, 24, 21), dtype=complex)
    c = 0
    for mu in range(3):
        tr = [k for k in range(3) if k != mu]
        for (e1, e2) in [(1, 0), (0, 1), (1, 1)]:
            for j in (0, 1):
                for s in SITES:
                    if s[mu] == j:
                        B[:, 8*mu+SIDX[s], c] = 0.5 * (-1) ** (e1*s[tr[0]] + e2*s[tr[1]])
                c += 1
        for s in SITES:
            B[:, 8*mu+SIDX[s], c] = 1.0 if s[mu] == 0 else -0.5 * (1 + z[:, mu])
        c += 1
    B = B * SCALE
    dB = d1 @ B
    gB = P0 @ np.conj(np.swapaxes(d0, 1, 2)) @ B
    S = np.conj(np.swapaxes(dB, 1, 2)) @ dB + np.conj(np.swapaxes(gB, 1, 2)) @ gB
    dW = d0 @ W7
    M = np.conj(np.swapaxes(dW, 1, 2)) @ dW
    Gm = np.conj(np.swapaxes(B, 1, 2)) @ B
    return S, M, Gm


def grid(L, theta):
    h = L // 2
    ax = [(2 * np.pi * np.arange(h) + theta[nu]) / h for nu in range(3)]
    g = np.stack(np.meshgrid(*ax, indexing='ij'), -1).reshape(-1, 3)
    return g


def Phi(L, theta, chunk=20000):
    """(-1/2 sum logdet S, sum logdet M) over the admissible Bloch phases."""
    g = grid(L, theta); a = b = 0.0
    for i in range(0, len(g), chunk):
        S, M, _ = mats(g[i:i+chunk])
        a += -0.5 * np.linalg.slogdet(S)[1].sum()
        b += np.linalg.slogdet(M)[1].sum()
    return a, b


if __name__ == "__main__":
    phi = np.array([[0.3, 1.1, -2.0]])
    S, M, Gm = mats(phi)
    S0, Gm0, M0, QQ, _ = bloch_mats(phi[0])
    D = np.diag(SCALE)
    print("batch vs reference:", np.abs(S[0] - D @ S0 @ D).max(), np.abs(M[0] - M0).max())
