#!/usr/bin/env python3
"""Exact check of the electric-flux / centre-twist identity for the doubling pieces d_S (3D Z2 gauge theory) [numerical, double].

Model: Z2 gauge theory on a 3-torus, weight prod_p exp(K tau_p s_p), s_p = product of the 4 link spins, tau_p = -1 on twist stacks.
Transfer matrix on a periodic slice Lx x Ly (gauge-invariant subspace, maximal-tree gauge fixing, temporal gauge):
    T = D^{1/2} C D^{1/2},  C = prod_links (e^K + e^{-K} X_l),  D = exp(K sum_{spatial p} tau_p s_p),
    Z(Lx,Ly,t) = 2^{V t} Tr(T^t)          (V = Lx*Ly sites; 2^{Vt} = temporal links fixed by gauge + Gauss projector).
Centre transformations Omega_x (flip the x-links crossing the plane x = x0), Omega_y; sectors e in Z2^2:
    P_e = 1/4 sum_k (-1)^{e.k} Omega^k,  Zhat[e](t) = Tr(P_e T^t),  Z_k(t) = Tr(Omega^k T^t).
Checks (all printed with residuals):
  (1) Tr(Omega^k T^t) = Euclidean twisted partition function (twist in the (i,t) planes), by (a) brute force on 2x2x2 and
      (b) the transfer matrix along another axis (where the same twist is magnetic, i.e. a flipped spatial plaquette).
  (2) Zhat[e](t) from the eigenvalues of T restricted to sector e  ==  1/4 sum_k (-1)^{e.k} Z_k(t).
  (3) d_S := 2 log Z(t) - log Z(2t)  ==  d0_S + 2 log(1+R(t)) - log(1+R(2t)),
      d0_S := 2 log Zhat[0](t) - log Zhat[0](2t) (zero-flux sector, from its own eigenvalues), 1+R(t) := 4 / sum_k r_k(t), r_k = Z_k/Z_0.
  (4) the inequalities of the README: delta_k <= B(d_S) = 1 - sqrt(2 e^{-d_S} - 1); R(2t) <= e^{d0} R(t)^2; d_S <= d0_S + 2 log(1+R(t)).
Usage: .venv/bin/python center-twist/z2_twist_check.py  (about 1 min, 1 thread)."""
import itertools, sys
import numpy as np

def popc(a): return np.bitwise_count(a).astype(np.int64)

class Slice:
    """Periodic Lx x Ly slice; gauge-fixed basis of dimension 2^(E-V+1)."""
    def __init__(s, Lx, Ly):
        s.Lx, s.Ly = Lx, Ly; V = Lx * Ly; s.V = V; E = 2 * V
        site = lambda x, y: (x % Lx) + Lx * (y % Ly)
        s.links = [(site(x, y), site(x + 1 - d, y + d), d, x, y) for y in range(Ly) for x in range(Lx) for d in (0, 1)]
        tree = set()
        for y in range(Ly - 1): tree.add(2 * site(0, y) + 1)
        for y in range(Ly):
            for x in range(Lx - 1): tree.add(2 * site(x, y) + 0)
        assert len(tree) == V - 1
        s.cotree = [l for l in range(E) if l not in tree]; s.nb = len(s.cotree); s.N = 1 << s.nb
        pos = {l: i for i, l in enumerate(s.cotree)}
        def gf(bits):  # bits: set of flipped links (full config) -> gauge-fixed co-tree mask (GF(2)-linear)
            g = [0] * V
            for y in range(Ly):  # potentials along the comb tree from the root (0,0)
                if y > 0: g[site(0, y)] = g[site(0, y - 1)] ^ (1 if (2 * site(0, y - 1) + 1) in bits else 0)
                for x in range(1, Lx): g[site(x, y)] = g[site(x - 1, y)] ^ (1 if (2 * site(x - 1, y)) in bits else 0)
            m = 0
            for l in s.cotree:
                a, b = s.links[l][0], s.links[l][1]
                if ((1 if l in bits else 0) ^ g[a] ^ g[b]): m |= 1 << pos[l]
            return m
        s.lmask = [gf({l}) for l in range(E)]
        s.pmask = []  # spatial plaquettes: links (s,x),(s+x,y),(s+y,x),(s,y)
        for y in range(Ly):
            for x in range(Lx):
                ls = [2 * site(x, y), 2 * site(x + 1, y) + 1, 2 * site(x, y + 1), 2 * site(x, y) + 1]
                m = 0  # parity functional: the plaquette is the product of its co-tree links (tree links are +1 after gauge fixing)
                for l in ls:
                    if l in pos: m ^= 1 << pos[l]
                s.pmask.append(m)
        s.omega = [0, 0]
        for y in range(Ly): s.omega[0] ^= s.lmask[2 * site(Lx - 1, y)]       # x-links crossing the plane between x=Lx-1 and x=0
        for x in range(Lx): s.omega[1] ^= s.lmask[2 * site(x, Ly - 1) + 1]   # y-links crossing the plane between y=Ly-1 and y=0
        assert s.omega[0] and s.omega[1] and s.omega[0] != s.omega[1]
        s.w = np.arange(s.N, dtype=np.uint64)

    def T(s, K, mag=False):
        w = s.w; a, b = np.exp(K), np.exp(-K)
        act = np.zeros(s.N)
        for i, pm in enumerate(s.pmask):
            sp = 1.0 - 2.0 * (popc(w & np.uint64(pm)) & 1)
            act += (-1.0 if (mag and i == 0) else 1.0) * sp
        D = np.exp(K * act)
        chat = np.ones(s.N)
        for lm in s.lmask: chat *= a + b * (1.0 - 2.0 * (popc(w & np.uint64(lm)) & 1))
        c = wht(chat) / s.N
        C = c[(w[:, None] ^ w[None, :]).astype(np.int64)]
        sD = np.sqrt(D)
        return sD[:, None] * C * sD[None, :]

    def perm(s, k):  # index map of Omega^k (k = (kx,ky)); (Omega F)(w) = F(w ^ m)
        m = (s.omega[0] if k[0] else 0) ^ (s.omega[1] if k[1] else 0)
        return (s.w ^ np.uint64(m)).astype(np.int64)

def wht(v):
    v = v.copy(); h = 1; n = len(v)
    while h < n:
        v = v.reshape(-1, 2, h); v = np.stack([v[:, 0] + v[:, 1], v[:, 0] - v[:, 1]], axis=1).reshape(n); h *= 2
    return v

def logtr_twist(Sl, T, t, k, scale):
    """log Tr(Omega^k T^t) + t log(scale) (T already divided by scale)."""
    P = np.linalg.matrix_power(T, t)
    return np.log(P[Sl.perm(k), np.arange(Sl.N)].sum())

_cache = {}
def get_slice(Lx, Ly):
    if (Lx, Ly) not in _cache: _cache[(Lx, Ly)] = Slice(Lx, Ly)
    return _cache[(Lx, Ly)]

def logZ_torus(dims, planes, K, tax):
    """log of the Euclidean partition function on the torus dims=(L0,L1,L2) with twist stacks in the coordinate planes listed
    in `planes` (frozensets of two axes), computed with axis `tax` as Euclidean time."""
    sp = [a for a in range(3) if a != tax]; Lx, Ly, t = dims[sp[0]], dims[sp[1]], dims[tax]
    Sl = get_slice(Lx, Ly)
    mag = frozenset(sp) in planes
    k = (1 if frozenset((sp[0], tax)) in planes else 0, 1 if frozenset((sp[1], tax)) in planes else 0)
    T = Sl.T(K, mag); sc = np.abs(np.linalg.eigvalsh(T)).max(); T = T / sc
    return logtr_twist(Sl, T, t, k, sc) + t * np.log(sc) + Sl.V * t * np.log(2.0)

def brute_222(K, planes):
    """Direct sum over all 2^24 link configurations of the 2x2x2 torus."""
    L = 2; site = lambda x: (x[0] % L) + L * (x[1] % L) + L * L * (x[2] % L)
    lid = lambda x, mu: 3 * site(x) + mu
    pl = []
    for x in itertools.product(range(L), repeat=3):
        for mu, nu in ((0, 1), (0, 2), (1, 2)):
            xm = list(x); xm[mu] += 1; xn = list(x); xn[nu] += 1
            m = (1 << lid(x, mu)) | (1 << lid(xm, nu)) | (1 << lid(xn, mu)) | (1 << lid(x, nu))
            # twist stack in plane (mu,nu): plaquettes with x_mu = L-1 and x_nu = L-1 (one per value of the third coordinate)
            tw = -1.0 if (frozenset((mu, nu)) in planes and x[mu] == L - 1 and x[nu] == L - 1) else 1.0
            pl.append((m, tw))
    Z = 0.0
    for chunk in range(16):
        cfg = np.arange(chunk << 20, (chunk + 1) << 20, dtype=np.uint64); act = np.zeros(len(cfg))
        for m, tw in pl: act += tw * (1.0 - 2.0 * (popc(cfg & np.uint64(m)) & 1))
        Z += np.exp(K * act).sum()
    return np.log(Z)

def sector_eigs(Sl, T):
    """Eigenvalues of T in each sector e (built from orbits of the centre group, independent of the twisted traces)."""
    m = [0, Sl.omega[0], Sl.omega[1], Sl.omega[0] ^ Sl.omega[1]]; ks = [(0, 0), (1, 0), (0, 1), (1, 1)]
    reps = sorted({min(w ^ mm for mm in m) for w in range(Sl.N)})
    out = {}
    for e in ks:
        B = np.zeros((Sl.N, len(reps)))
        for j, w in enumerate(reps):
            for mm, k in zip(m, ks): B[w ^ mm, j] += 0.5 * (-1) ** (e[0] * k[0] + e[1] * k[1])
        out[e] = np.linalg.eigvalsh(B.T @ T @ B)
    return out

def main():
    np.set_printoptions(precision=16)
    X, Y, Tt = 0, 1, 2
    P = lambda *pp: frozenset(frozenset(p) for p in pp)
    twists = {(0, 0): P(), (1, 0): P((X, Tt)), (0, 1): P((Y, Tt)), (1, 1): P((X, Tt), (Y, Tt))}
    print("(1a) brute force 2x2x2 (2^24 configurations) vs transfer matrix along t, log Z_k; Z = 2^{Vt} Tr(Omega^k T^t)")
    worst = 0.0
    for K in (0.3, 0.76):
        for k, pl in twists.items():
            zb = brute_222(K, pl); zt = logZ_torus((2, 2, 2), pl, K, 2)
            worst = max(worst, abs(zb - zt)); print(f"  K={K}  k={k}  brute={zb:.15f}  TM={zt:.15f}  diff={zb-zt:+.2e}")
    print("(1b) same twisted torus with three different time axes (the twist is electric = Omega for one, magnetic for another)")
    for dims in ((2, 2, 4), (2, 4, 2), (3, 3, 3), (2, 3, 2)):
        for K in (0.4, 0.8):
            for k, pl in twists.items():
                vals = []
                for tax in range(3):
                    sp = [a for a in range(3) if a != tax]
                    if (1 << (dims[sp[0]] * dims[sp[1]] + 1)) > 2048: vals.append(np.nan); continue
                    vals.append(logZ_torus(dims, pl, K, tax))
                v = np.array(vals); ok = v[~np.isnan(v)]; dev = ok.max() - ok.min(); worst = max(worst, dev)
                print(f"  dims={dims} K={K} k={k}  logZ(t-axis 0,1,2) = " + "  ".join("   --   " if np.isnan(x) else f"{x:.13f}" for x in v) + f"  spread={dev:.1e}")
    print(f"  worst |difference| in (1): {worst:.2e}")
    print("\n(2)-(4) identity for d_S and bounds; slices (Lx,Ly), times t and 2t")
    print("  slice   t   K     d_S(direct)          d0_S + 2log(1+R(t)) - log(1+R(2t))   resid   | d0_S      R(t)       R(2t)     flux part  "
          "max_k delta_k  B(d_S)   e^{d0}R^2   sector-resid")
    wr = 0.0; wsec = 0.0; viol = 0
    for (Lx, Ly), tt in (((2, 2), 2), ((2, 2), 3), ((2, 3), 2), ((3, 2), 3), ((2, 4), 2), ((4, 2), 2), ((3, 3), 3), ((3, 3), 2)):
        Sl = get_slice(Lx, Ly)
        for K in (0.2, 0.5, 0.7, 0.76, 0.9, 1.2):
            T = Sl.T(K); sc = np.abs(np.linalg.eigvalsh(T)).max(); T = T / sc
            ks = [(0, 0), (1, 0), (0, 1), (1, 1)]
            Pt = np.linalg.matrix_power(T, tt); P2 = Pt @ Pt
            Zk = {k: Pt[Sl.perm(k), np.arange(Sl.N)].sum() for k in ks}
            Zk2 = {k: P2[Sl.perm(k), np.arange(Sl.N)].sum() for k in ks}
            ev = sector_eigs(Sl, T)
            Zh = {e: (ev[e] ** tt).sum() for e in ks}; Zh2 = {e: (ev[e] ** (2 * tt)).sum() for e in ks}
            for e in ks:  # (2) Fourier identity
                for ZZ, HH in ((Zk, Zh), (Zk2, Zh2)):
                    f = 0.25 * sum((-1) ** (e[0] * k[0] + e[1] * k[1]) * ZZ[k] for k in ks)
                    wsec = max(wsec, abs(f - HH[e]) / HH[(0, 0)])
            d = 2 * np.log(Zk[(0, 0)]) - np.log(Zk2[(0, 0)])
            d0 = 2 * np.log(Zh[(0, 0)]) - np.log(Zh2[(0, 0)])
            r = {k: Zk[k] / Zk[(0, 0)] for k in ks}; r2 = {k: Zk2[k] / Zk2[(0, 0)] for k in ks}
            R = 4 / sum(r.values()) - 1; R2 = 4 / sum(r2.values()) - 1
            rhs = d0 + 2 * np.log1p(R) - np.log1p(R2); res = d - rhs; wr = max(wr, abs(res))
            dmax = max(1 - r[k] for k in ks if k != (0, 0)); Bd = 1 - np.sqrt(max(0.0, 2 * np.exp(-d) - 1))
            bound2 = np.exp(d0) * R * R
            if dmax > Bd * (1 + 1e-12) or R2 > bound2 * (1 + 1e-12) + 1e-300 or d > d0 + 2 * np.log1p(R) + 1e-13: viol += 1
            print(f"  {Lx}x{Ly}  {tt}  {K:<4}  {d:.15f}  {rhs:.15f}            {res:+.1e} | {d0:.3e}  {R:.3e}  {R2:.3e}  "
                  f"{d-d0:.3e}  {dmax:.3e}     {Bd:.3e}  {bound2:.3e}  {wsec:.1e}")
    print(f"  worst |identity residual| = {wr:.2e};  worst relative Fourier residual (2) = {wsec:.2e};  inequality violations (4): {viol}")

if __name__ == "__main__":
    main()
