"""Checks 2 [N]: sector dependence of the one-step Gaussian fluctuation factor versus L.
Phi_L(theta) = sum over admissible Bloch phases of  -1/2 logdet S + logdet M  (per colour component).
Delta_L(chi) = Phi_L(pi*chi) - Phi_L(0).  Twisted sector m: sum over the three characters in m^perp."""
import itertools, math
import numpy as np
from batch import mats, grid

def Phi(L, theta):
    g = grid(L, theta); vals = []
    for i in range(0, len(g), 20000):
        S, M, _ = mats(g[i:i+20000])
        vals.extend((-0.5 * np.linalg.slogdet(S)[1] + np.linalg.slogdet(M)[1]).tolist())
    return math.fsum(vals)

def unconstrained(L, chi):
    """scalar log det' of the covariant lattice Laplacian (zero mode dropped when chi=0)."""
    ax = [(2*np.pi*np.arange(L) + np.pi*c)/L for c in chi]
    k = np.stack(np.meshgrid(*ax, indexing='ij'), -1).reshape(-1, 3)
    lam = (2 - 2*np.cos(k)).sum(1)
    return math.fsum(np.log(lam[lam > 1e-12]).tolist())

def qq(L):
    h = L // 2; q = 3 - 2*math.sqrt(2); t = (-q)**h
    return -h*h*math.log((1+t)/(1-t))

print("Double precision, numerical [N]. Rounding noise of the sums ~1e-12 (fsum).")
print("\nTable A. Delta_L(chi) per colour component; chi has 1, 2 or 3 antiperiodic directions.")
print("  Sector sums: single twist m=e_i: 2*D1+D2 ; |m|=2: D1+D2+D3 ; |m|=3: 3*D2.")
print("  Last column: same difference for the UNCONSTRAINED scalar log det' (no blocking), chi=(0,0,1).")
print("  'QQ*': exact closed form of the constraint-Jacobian part of D1: -h^2*log((1+(-q)^h)/(1-(-q)^h)), q=3-2*sqrt(2), h=L/2 [D];")
print("  'rest': D1 - QQ* part (Hessian and Faddeev-Popov determinants).")
print(f"{'L':>3} {'D1':>12} {'D2':>12} {'D3':>12} | {'single':>12} {'|m|=2':>12} {'|m|=3':>12} | {'unconstr.':>10} | {'QQ*':>11} {'rest':>11}")
rows = []
for L in [4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32]:
    p0 = Phi(L, [0, 0, 0])
    D = [Phi(L, [np.pi*c for c in chi]) - p0 for chi in [(0, 0, 1), (0, 1, 1), (1, 1, 1)]]
    u = unconstrained(L, (0, 0, 1)) - unconstrained(L, (0, 0, 0))
    rows.append((L, D))
    print(f"{L:>3} {D[0]:>+12.4e} {D[1]:>+12.4e} {D[2]:>+12.4e} | {2*D[0]+D[1]:>+12.4e} {sum(D):>+12.4e} {3*D[1]:>+12.4e} | {u:>+10.4f} | {qq(L):>+11.4e} {D[0]-qq(L):>+11.4e}", flush=True)
print("\nThreshold of U per mode and torus: 459/140000 = %.6f" % (459/140000))
print("\nTable B. Decay rate: -log|D1(L2)/D1(L1)|/(L2-L1) per lattice site, and with the volume factor (L/2)^3 removed.")
for (L1, D1), (L2, D2) in zip(rows, rows[1:]):
    if L1 >= 8 and L2 <= 28 and (L2 - L1) % 4 == 0:
        r = -math.log(abs(D2[0]/D1[0]))/(L2-L1)
        r2 = -math.log(abs(D2[0]/D1[0]) * (L1/L2)**3)/(L2-L1)
        print(f"  L {L1:>2}->{L2:>2}: rate {r:.4f}/site ; after removing (L/2)^3: {r2:.4f}/site")
print("\nTable C. Abelian torons: max over theta in a 5^3 grid of [0,pi]^3 of |Phi_L(theta)-Phi_L(0)| (one charged component).")
ths = np.linspace(0, np.pi, 5)
for L in [4, 8, 12, 16]:
    p0 = Phi(L, [0, 0, 0]); best = (0, None)
    for th in itertools.combinations_with_replacement(ths, 3):
        d = abs(Phi(L, th) - p0)
        if d > best[0]: best = (d, th)
    print(f"  L={L:>2}: max |dPhi| = {best[0]:.4e} at theta/pi = {tuple(round(float(t/np.pi),2) for t in best[1])}", flush=True)
