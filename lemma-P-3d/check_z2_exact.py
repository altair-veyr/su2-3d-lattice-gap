"""Independent test of the inequality chain of Theorems L and U on the 3D Z2 gauge theory, where
delta = 1 - Z_k/Z_0 is computed EXACTLY (transfer matrix in the basis of gauge-invariant characters =
cycle space of the slice graph).  Same proof, with d_j = 1 and one non-trivial character tanh K."""
import itertools, sys
import numpy as np
from p3d_bounds import Z2, log_Lo, log_Up, log_LO


def exact_delta(Lx, Ly, Lt, K):
    tau = np.tanh(K)
    # links of the slice: (x,y,0) = x-link from (x,y) to (x+1,y); (x,y,1) = y-link from (x,y) to (x,y+1)
    lid = {(x, y, d): 2 * (x * Ly + y) + d for x in range(Lx) for y in range(Ly) for d in (0, 1)}
    E = 2 * Lx * Ly
    plaq = []
    for x in range(Lx):
        for y in range(Ly):
            m = 0
            for l in [(x, y, 0), ((x + 1) % Lx, y, 1), (x, (y + 1) % Ly, 0), (x, y, 1)]:
                m ^= 1 << lid[l]
            plaq.append(m)
    wx = 0
    for x in range(Lx):
        wx ^= 1 << lid[(x, 0, 0)]
    wy = 0
    for y in range(Ly):
        wy ^= 1 << lid[(0, y, 1)]
    gens = plaq[:-1] + [wx, wy]          # basis of the cycle space (dimension S+1)
    N = 1 << len(gens)
    masks = np.zeros(N, dtype=np.int64)
    for i, g in enumerate(gens):
        h = 1 << i
        masks[h:2 * h] = masks[:h] ^ g
    assert len(set(masks.tolist())) == N
    idx = {int(m): i for i, m in enumerate(masks)}
    pop = np.array([bin(int(m)).count("1") for m in masks])
    cut = 0
    for y in range(Ly):
        cut |= 1 << lid[(0, y, 0)]       # x-links crossing the plane between x=0 and x=1
    sign = np.array([(-1.0) ** bin(int(m) & cut).count("1") for m in masks])
    # W = prod_p (1 + tau X_p),  X_p: A -> A xor boundary(p);  C = diag(tau^|A|)
    W = np.eye(N)
    for p in plaq:
        perm = np.array([idx[int(m) ^ p] for m in masks])
        W = W + tau * W[perm, :]
    T = W * (tau ** pop)[None, :]
    P = np.linalg.matrix_power(T, Lt)
    Z0 = np.trace(P)
    Zk = np.sum(np.diag(P) * sign)
    return 1.0 - Zk / Z0, Z0


def main():
    ok = True
    print("# Z2 3D exact check of Theorems L and U (same proof as SU(2), d_j = 1)")
    print("# torus      K     delta_exact    Lo/delta    Up(p'=1)/delta  Up(inf)/delta  delta/LO   Z0   Z0-bounds ok")
    for (Lx, Ly, Lt) in [(2, 4, 2), (2, 4, 3), (3, 4, 2), (3, 4, 3), (2, 6, 2)]:
        for K in [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0]:
            d, Z0 = exact_delta(Lx, Ly, Lt, K)
            lo = np.exp(log_Lo(Z2, Lx, Ly, Lt, K))
            up1 = np.exp(log_Up(Z2, Lx, Ly, Lt, K, 1.0))
            upi = np.exp(log_Up(Z2, Lx, Ly, Lt, K, np.inf))
            lo0 = np.exp(log_LO(Z2, Lx, Ly, Lt, K))
            S, V = Lx * Ly, Lx * Ly * Lt
            # the two partition-function bounds used in the proofs
            z_low = np.cosh(K) ** (-V)
            tK = np.tanh(Lt * K)
            z_up = (np.cosh(Lt * K) / np.cosh(K) ** Lt) ** S * (1 + tK ** S) * (1 + np.tanh(K) ** Lt) ** (2 * S)
            zok = (z_low <= Z0 * (1 + 1e-12)) and (Z0 <= z_up * (1 + 1e-12))
            good = (lo <= d * (1 + 1e-9)) and (d <= up1 * (1 + 1e-9)) and (d <= upi * (1 + 1e-9)) and zok
            ok &= good
            print(f"{Lx}x{Ly}x{Lt}  {K:5.2f}  {d:13.6e}  {lo/d:10.3e}  {up1/d:12.3e}  {upi/d:12.3e}  {d/lo0:8.4f}  {Z0:8.4f}  {zok}  {'ok' if good else 'VIOLATION'}")
    print("ALL Z2 CHECKS PASSED" if ok else "SOME Z2 CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
