"""Check 3 [C]: spectral bounds for S(phi) on the whole Bloch torus (hence for every L and every flat
background), by a grid + second-order remainder argument; then the explicit bounds of the Lemma.

Hypotheses of the certificate: IEEE double arithmetic; LAPACK eigvalsh / FFT errors << 1e-9 (matrices
21x21, entries O(10)); a safety 1e-6 is subtracted/added. No interval arithmetic: label [C], not [D].

Method. S(phi)=sum_n S_n exp(i n.phi), |n|_inf<=r (trigonometric polynomial, coefficients by FFT).
On a cell of half-width h/2 around phi0:  S(phi0+d) = S(phi0) + sum_nu d_nu dS_nu(phi0) + Rem,
||Rem|| <= (h^2/8) * sum_n ||S_n|| |n|_1^2.  lambda_min of the affine part is concave in d, so its
minimum over the cell is attained at one of the 8 corners (lambda_max: convex, same corners).
Symmetry S(-phi)=conj(S(phi)) halves the work."""
import itertools, math, sys, time
import numpy as np
from batch import mats, grid

NG = int(sys.argv[1]) if len(sys.argv) > 1 else 96
t0 = time.time()
n = 8
A = mats(grid(2*n, [0, 0, 0]))[0]
C = np.fft.fftn(A.reshape(n, n, n, 21, 21), axes=(0, 1, 2)) / n**3
fr = np.fft.fftfreq(n, 1/n).astype(int)
coef, freq = [], []
for i, j, k in itertools.product(range(n), repeat=3):
    nm = np.linalg.norm(C[i, j, k], 2)
    if nm > 1e-12:
        coef.append(C[i, j, k]); freq.append((fr[i], fr[j], fr[k]))
coef = np.array(coef); freq = np.array(freq)
norms = np.array([np.linalg.norm(c, 2) for c in coef])
r = int(np.abs(freq).max())
hess = float((norms * np.abs(freq).sum(1)**2).sum()) * (1 + 1e-9)
print(f"S(phi): {len(coef)} nonzero Fourier coefficients, range r = {r} blocks; sum ||S_n|| |n|_1^2 = {hess:.6f}")
test = np.array([[0.7, -1.9, 2.4]])
rec = np.einsum('k,kab->ab', np.exp(1j * freq @ test[0]), coef)
print(f"reconstruction error at a test point: {np.abs(rec - mats(test)[0][0]).max():.1e}")

h = 2*np.pi/NG
rem = hess * h*h/8
ax = (np.arange(NG) + 0.5) * h
ax0 = ax[:NG//2]                       # phi_0 in [0,pi] by conjugation symmetry
corners = np.array(list(itertools.product((-1, 1), repeat=3))) * (h/2)
lo, hi = np.inf, -np.inf
cells = np.stack(np.meshgrid(ax0, ax, ax, indexing='ij'), -1).reshape(-1, 3)
for i in range(0, len(cells), 4000):
    c = cells[i:i+4000]
    ph = np.exp(1j * c @ freq.T)                               # (N,K)
    S0 = np.einsum('nk,kab->nab', ph, coef)
    dS = [np.einsum('nk,kab->nab', ph * (1j*freq[:, nu]), coef) for nu in range(3)]
    for d in corners:
        ev = np.linalg.eigvalsh(S0 + d[0]*dS[0] + d[1]*dS[1] + d[2]*dS[2])
        lo = min(lo, ev[:, 0].min()); hi = max(hi, ev[:, -1].max())
cS = math.floor((lo - rem - 1e-6) * 1000) / 1000
CS = math.ceil((hi + rem + 1e-6) * 1000) / 1000
print(f"grid {NG}^3/2 cells, h={h:.5f}, remainder <= {rem:.5f}; corner min {lo:.6f}, corner max {hi:.6f}  [{time.time()-t0:.0f}s]")
print(f"[C] spectrum of S(phi) in [{cS}, {CS}] for every real phi  (observed on grids [N]: [4/3, 12])")
print("[D] spectrum of M(phi) in [2, 12] (intrablock Poincare' and ||d0||^2<=12); range 1 block")

def tail(q, m):            # sum_{j>=m} q^j/j <= q^m/(m(1-q))
    return q**m / (m * (1 - q))

def bounds(L, c, C, r, D1):
    h = L // 2; ms = -(-h // r)
    rho = 1 - c / C
    q = (math.sqrt(C) - math.sqrt(c)) / (math.sqrt(C) + math.sqrt(c))
    return 2 * D1 * tail(rho, ms), 4 * D1 * tail(q, ms), ms, rho, q

print("\nLemma bounds per twisted sector (3 colour components):  |Phi_k - Phi_0| <= 3*(1/2*E_S + E_M)")
print(" 'Taylor'   : E = 2 D rho^m*/(m*(1-rho)),  rho = 1-c/C          (form stated by the referee)")
print(" 'Chebyshev': E = 4 D q^m*/(m*(1-q)),      q = (sqrt C - sqrt c)/(sqrt C + sqrt c)")
_, _, _, rhoS, qS = bounds(8, cS, CS, r, 1); _, _, _, rhoM, qM = bounds(8, 2, 12, 1, 1)
print(f" S: D=21 V/8, r={r}, m*=ceil(L/{2*r}), rho<={rhoS:.4f}, q<={qS:.4f};  M: D=7 V/8, r=1, m*=L/2, rho={rhoM:.4f}, q<={qM:.4f}")
cD, CD = 1.237, 16.0     # [D]: (2/3)(8 sqrt3 - 12) = 1.2376..., rounded down; (4/3)*12
qD = (math.sqrt(CD) - math.sqrt(cD)) / (math.sqrt(CD) + math.sqrt(cD))
print(f" 'Cheb-[D]' : same with the proved constants S in [{cD}, {CD}] (q<={qD:.4f}) instead of the certified ones")
print(f"{'L':>5} {'Taylor':>12} {'Chebyshev':>12} {'Cheb-[D]':>12}")
thr = 459/140000
first = {}
for L in list(range(8, 801, 2)):
    V = L**3
    tS, cSb, *_ = bounds(L, cS, CS, r, 21*V/8)
    tM, cMb, *_ = bounds(L, 2, 12, 1, 7*V/8)
    T = 3*(0.5*tS + tM); Cb = 3*(0.5*cSb + cMb)
    Db = 3*(0.5*bounds(L, cD, CD, r, 21*V/8)[1] + cMb)
    if L in (8, 16, 32, 64, 96, 128, 160, 192, 256, 384, 512, 640):
        print(f"{L:>5} {T*1.0001:>12.3e} {Cb*1.0001:>12.3e} {Db*1.0001:>12.3e}")
    for name, val in (("Taylor", T), ("Chebyshev", Cb), ("Cheb-[D]", Db)):
        for lab, target in (("459/140000", thr), ("1e-6", 1e-6)):
            if val < target and (name, lab) not in first:
                first[(name, lab)] = L
for k in [(a, b) for a in ("Taylor", "Chebyshev", "Cheb-[D]") for b in ("459/140000", "1e-6")]:
    if k not in first:
        print(f"{k[0]} bound never below {k[1]} for L <= 800")
for k, v in first.items():
    print(f"smallest even L with {k[0]} bound < {k[1]} (and for all larger L checked up to 800): L = {v}")
