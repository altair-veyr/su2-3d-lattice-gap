"""Independent checks for OSA17 (referee Claude Opus). Does not import check.py.
[D] = exact rational / integer arithmetic or rational intervals; [N] = binary64."""
from fractions import Fraction as Q
from itertools import product
from math import comb, exp, log
import numpy as np
assert __debug__

# ---------- rational intervals with outward rounding on a 2^-P grid ----------
P = 160
def dn(x): return Q((x.numerator << P)//x.denominator, 1 << P)
def up(x): return -dn(-x)
def expI(x):
    """[lo,hi] of exp(x), x>=0 rational: halve until <=1/8, Taylor 20, square back."""
    k = 0
    while x > Q(1, 8): x /= 2; k += 1
    t = s = Q(1)
    for j in range(1, 21): t = t*x/j; s += t
    lo, hi = dn(s), up(s+2*t*x/21)
    for _ in range(k): lo, hi = dn(lo*lo), up(hi*hi)
    return lo, hi
def logI(x):
    """[lo,hi] of log(x), x>=1 rational, via 2 atanh, after halvings."""
    def at(z, n=60):
        s = Q(0); t = z; z2 = z*z
        for j in range(n): s += t/(2*j+1); t = up(t*z2)
        return s, t
    k = 0
    while x > 2: x /= 2; k += 1
    def L(w, hi):
        z = up((w-1)/(w+1)) if hi else dn((w-1)/(w+1))
        z2lo = dn(z*z); s = Q(0); t = z
        if not hi:
            for j in range(60): s += dn(t/(2*j+1)); t = dn(t*z2lo)
            return 2*s
        for j in range(60): s += up(t/(2*j+1)); t = up(t*z*z)
        return 2*(s+2*t)
    return k*L(Q(2), False)+L(x, False), k*L(Q(2), True)+L(x, True)
def powI(I, n):
    lo = hi = Q(1); a, b = I
    while n:
        if n & 1: lo, hi = dn(lo*a), up(hi*b)
        a, b = dn(a*a), up(b*b); n >>= 1
    return lo, hi
def f(x, hi, k=9):
    s = 10**k; v = -((-x*s)//1) if hi else (x*s)//1
    return f"{'-' if v<0 else ''}{abs(v)//s}.{abs(v)%s:0{k}d}"
W = (Q(176, 100), Q(180, 100))

# ---------- A. plane torus partition function by brute force over links ----------
def plane_Z(q, L1, L2, w):
    links = [(x, y, d) for x in range(L1) for y in range(L2) for d in (0, 1)]
    ix = {l: i for i, l in enumerate(links)}
    faces = [((x, y, 0), ((x+1) % L1, y, 1), (x, (y+1) % L2, 0), (x, y, 1)) for x in range(L1) for y in range(L2)]
    Z = Q(0); N1 = Q(0)
    for U in product(range(q), repeat=len(links)):
        k = 0; first = 0
        for j, (a, b, c, d) in enumerate(faces):
            nz = (U[ix[a]]+U[ix[b]]-U[ix[c]]-U[ix[d]]) % q != 0
            k += nz
            if j == 0: first = nz
        Z += w**k
        if first: N1 += w**k
    return Z/q**len(links), N1/Z
def formula(q, A, w):
    d = q-1; m = (1+d*w)/q; r = (1-w)/(1+d*w)
    p = d*(1-r)/q
    return m**A*(1+d*r**A), p*(1-r**(A-1))/(1+d*r**A)
w = Q(2, 7); n = 0
for q, L1, L2 in [(2,1,1),(2,1,2),(2,2,2),(2,2,3),(3,1,1),(3,1,2),(3,1,3),(3,2,2),(4,1,2),(4,1,3),(5,1,2),(5,1,3),(2,1,6)]:
    assert plane_Z(q, L1, L2, w) == formula(q, L1*L2, w), (q, L1, L2); n += 1
print(f"A [D] Z_A and p_A = brute force over all link configurations on {n} tori (q<=5, sides >=1): OK")

# ---------- B. plane counting, union-find on the full 3D link/face incidence ----------
def planes(L):
    """areas of the connected blocks of faces normal to i, linked through component-i links"""
    out = []
    for i in range(3):
        j, k = [(1, 2), (2, 0), (0, 1)][i]
        par = {}
        def find(a):
            while par[a] != a: par[a] = par[par[a]]; a = par[a]
            return a
        owner = {}; size = {}
        for x in product(*map(range, L)):
            par[x] = x
        for x in product(*map(range, L)):
            def sh(d):
                y = list(x); y[d] = (y[d]+1) % L[d]; return tuple(y)
            for l in ((x, j), (sh(j), k), (sh(k), j), (x, k)):
                if l in owner: par[find(x)] = find(owner[l])
                else: owner[l] = x
        for x in par: size[find(x)] = size.get(find(x), 0)+1
        out += list(size.values())
    c = {}
    for a in out: c[a] = c.get(a, 0)+1
    return c
def comb_(terms):
    c = {}
    for m, L in terms:
        for a, k in planes(L).items(): c[a] = c.get(a, 0)+m*k
    return {a: k for a, k in c.items() if k}
for s in (1, 2, 3, 4, 8):
    e = comb_([(2, (s, 2*s, 2*s)), (-1, (2*s,)*3)]); assert e == {2*s*s: 8*s, 4*s*s: -4*s}, e
    D = comb_([(8, (s,)*3), (-1, (2*s,)*3)]); assert D == {s*s: 24*s, 4*s*s: -6*s}, D
    assert sum(a*k for a, k in e.items()) == 0 == sum(a*k for a, k in D.items())
print("B [D] e: 8s planes of area 2s^2 minus 4s of area 4s^2; Delta: 24s of s^2 minus 6s of 4s^2; volume cancels; s=1,2,3,4,8: OK")

# ---------- C. flat configurations: rank of the coboundary = 2v-2 mod 2, 3 and 1048583 ----------
def rank(L, p):
    ix = {}
    for x in product(*map(range, L)):
        for d in range(3): ix[(x, d)] = len(ix)
    piv = {}
    for x in product(*map(range, L)):
        for a, b in ((0, 1), (0, 2), (1, 2)):
            def sh(d):
                y = list(x); y[d] = (y[d]+1) % L[d]; return tuple(y)
            row = {}
            for l, sg in ((ix[(x, a)], 1), (ix[(sh(a), b)], 1), (ix[(sh(b), a)], -1), (ix[(x, b)], -1)):
                row[l] = (row.get(l, 0)+sg) % p
            row = {k: v for k, v in row.items() if v}
            while row:
                k = min(row)
                if k not in piv:
                    inv = pow(row[k], -1, p); piv[k] = {u: v*inv % p for u, v in row.items()}; break
                c = row[k]
                for u, v in piv[k].items():
                    t = (row.get(u, 0)-c*v) % p
                    if t: row[u] = t
                    else: row.pop(u, None)
    return len(piv)
for L in ((1,2,2),(2,2,2),(3,3,3),(3,4,5),(3,6,6)):
    v = L[0]*L[1]*L[2]
    assert all(rank(L, p) == 2*v-2 for p in (2, 3, 1048583))
for v in (27, 108, 216, 1024*2):
    assert 6-6*v-6*(1-3*v) == 12*v
print("C [D] rank(coboundary)=2v-2 mod 2,3,1048583 => P(flat)=q^(2-2v) per component; q^(6-6v) lam^(1-3v)=q^(12v): OK")

# ---------- D. transfer matrix: trace powers and positivity, one component q=2, all faces ----------
def T_and_Z(L1, L2, y):
    """slice L1xL2, group Z_2, weight y^{number of flat faces}; T by summing temporal links"""
    S = [(a, b) for a in range(L1) for b in range(L2)]
    ix = {}
    for s in S:
        for d in (0, 1): ix[(s, d)] = len(ix)
    n = len(ix); N = 1 << n
    sh = lambda s, d: ((s[0]+1) % L1, s[1]) if d == 0 else (s[0], (s[1]+1) % L2)
    bits = (np.arange(N)[:, None] >> np.arange(n)) & 1
    sp = np.ones(N)
    for s in S:
        c = bits[:, ix[(s, 0)]] ^ bits[:, ix[(sh(s, 0), 1)]] ^ bits[:, ix[(sh(s, 1), 0)]] ^ bits[:, ix[(s, 1)]]
        sp *= np.where(c == 0, y, 1.)
    T = np.zeros((N, N))
    for g in product((0, 1), repeat=len(S)):
        gg = dict(zip(S, g)); K = np.ones((N, N))
        for (s, d), k in ix.items():
            c = bits[:, k][:, None] ^ bits[:, k][None, :] ^ gg[s] ^ gg[sh(s, d)]
            K *= np.where(c == 0, y, 1.)
        T += K
    T /= 2**len(S)*N
    return np.sqrt(sp)[:, None]*T*np.sqrt(sp)[None, :]
T12, T22 = T_and_Z(1, 2, 3.), T_and_Z(2, 2, 3.)
z1, z2 = np.trace(T12 @ T12), np.trace(T22)
assert abs(z1/z2-1) < 1e-12
z3, z4 = np.trace(T12), np.trace(T_and_Z(1, 1, 3.) @ T_and_Z(1, 1, 3.))
assert abs(z3/z4-1) < 1e-12
print(f"D [N] Z(1,2,2) from two time directions: {z1:.10f} = {z2:.10f}; Z(1,1,2) likewise; min eigenvalues {np.linalg.eigvalsh(T12).min():.1e}, {np.linalg.eigvalsh(T22).min():.1e} (>=0 up to rounding)")

# ---------- E. coupling doubling and G, directly from y at both couplings ----------
q, d, c, eps = 32, 31, Q(7, 4), Q(2, 32**6)
def ratioI(y, dd): return dn((y[0]-1)/(y[0]+dd)), up((y[1]-1)/(y[1]+dd))
for y in map(Q, (2, 5, 22, 23, 100, 7)):
    r = (y-1)/(y+d); assert r*(2+30*r)/(1+31*r*r) == (y*y-1)/(y*y+d)
def e0I(s, r, dd):
    """interval for 4s H(r^{2s^2}) (H increasing on [0,1])"""
    x = powI(r, 2*s*s)
    H = lambda t, hi: 2*logI(1+dd*t)[hi]-logI(1+dd*t*t)[1-hi]
    return 4*s*H(x[0], 0), 4*s*H(x[1], 1)
def D0up(s, r, dd): return 24*s*logI(1+dd*powI(r, s*s)[1])[1]-6*s*logI(1+dd*powI(r, 4*s*s)[0])[0]
def case(q, c, eps, tag):
    dd = q-1; b0, b1 = W
    rlo, rhi = ratioI(expI(c*b0), dd)[0], ratioI(expI(c*b1), dd)[1]
    Rlo = ratioI(expI(2*c*b0), dd)[0]
    # e(b) increases with r, Delta0(4) bounded by its first term
    D4 = 96*dd*powI((rhi, rhi), 16)[1]+b1*24*64*eps
    e4, e8 = [e0I(s, (rhi, rhi), dd)[1]+b1*24*s**3*eps for s in (4, 8)]
    G = e0I(8, (Rlo, Rlo), dd)[0]-e0I(8, (rhi, rhi), dd)[1]-3*b1*24*512*eps
    print(f"  {tag}: r in [{f(rlo,0,6)},{f(rhi,1,6)}], Delta(4)<={f(D4,1)}, e(4)<={f(e4,1)}, e(8)<={f(e8,1)}, G(8)>={f(G,0)}")
    return D4, e4, e8, G
print("E [D] direct rational intervals on the whole window (1.76,1.80]:")
D4, e4, e8, G = case(32, c, eps, "OSA17 q=32 c=7/4")
assert D4 < Q('0.0019857306') + Q(1, 10**12) and e4 < Q('0.000005150281') and e8 < Q('0.000041198731') and G > Q('0.447477860409')
rows = []
for b in (Q(176, 100), Q(180, 100), Q(2)):
    r = ratioI(expI(c*b), d); rows.append((str(float(b)), [f(e0I(s, r, d)[1]+b*24*s**3*eps, 1, 7) for s in (2, 3, 4, 5)]))
print("  e(2),e(3),e(4),e(5) of the model <=", rows)
assert e0I(3, ratioI(expI(c*2), d), d)[1]+2*24*27*eps < Q('0.055111183994')
print("  the certified *inequality* e(3;2)<=0.0551112 (OSA10) also holds in the model: the failure is only beyond 2")

# ---------- F. slope bound |e'|<=24 s^3 and variance ----------
def pA(A, r): p = Q(d)*(1-r)/q; return p*(1-r**(A-1))/(1+d*r**A)
mx = 0
for k in range(0, 400):
    r = Q(k, 400)
    for A in (2, 8, 18, 32):
        df = pA(2*A, r)-pA(A, r); assert 0 <= df <= Q(5, 6)
        mx = max(mx, float(df))
K, h = q*c*c/4, Q(1, 10**4)
err = K*h/2+(4+h)*eps/h
assert err < Q(2, 1000) and 2*c/3*Q(5, 6)+2*err < 1
assert c*d/(expI(4*c)[0]+d)+err < Q(6, 100)
M = 324
v1 = Q(3, 2)*K*M/(1-4*M*eps)+Q(3, 4)*(M*eps)**2; v2 = Q(6, 100)*(c+eps)*M*M
assert max(v1, v2) < 12100
print(f"F [D] constants: slope error {f(err,1)}, (2c/3)(5/6)+2err<1, tail mean<0.06, Var<= {f(v1,1,3)} / {f(v2,1,3)} < 12100")
print(f"  [N] actual max of (2c/3)(p_2A-p_A) on a grid: {2*1.75/3*mx:.4f} (bound used 0.9723)")
def F0(b, L):
    y = exp(1.75*b); r = (y-1)/(y+31); m = (1+31*exp(-1.75*b))/32
    return sum(k*(a*log(m)+log(1+31*r**a)) for a, k in planes(L).items())
pl = planes((3, 6, 6)); assert pl == {18: 12, 36: 3}
def F0p(b):
    y = exp(1.75*b); r = (y-1)/(y+31); m = (1+31*exp(-1.75*b))/32
    return sum(k*(a*log(m)+log(1+31*r**a)) for a, k in pl.items())
vmax = max(((F0p(b+.01)-2*F0p(b)+F0p(b-.01))/1e-4, b) for b in np.arange(.02, 8, .01))
print(f"  [N] actual max Var_(3,6,6) in model 0: {vmax[0]:.1f} at b={vmax[1]:.2f}")

# ---------- G. local ingredients of section 5 ----------
rng = np.random.default_rng(1)
def qm(a, b): return np.array([a[0]*b[0]-a[1:]@b[1:], *(a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:]))])
inv = lambda a: a*np.array([1, -1, -1, -1])
bad = 0
for _ in range(500):
    a, b = [z/np.linalg.norm(z) for z in rng.normal(size=(2, 4))]
    C = qm(qm(a, b), qm(inv(a), inv(b)))
    bad = max(bad, abs(np.linalg.norm(C-np.array([1, 0, 0, 0]))-2*np.linalg.norm(np.cross(a[1:], b[1:]))))
print(f"G [N] |[H,K]-1| = 2|x_H x x_K|: max error {bad:.1e}")

# ---------- H. where the UV agreement can start; physical scale ----------
gap = 10**5*24*512*eps
lo = e0I(8, ratioI(expI(c*6), d), d)[0]-gap
print(f"H [D] for every b in [6,1e5] the model has e(8;b)>= {f(lo,0,3)} (plateau 32 log 32={32*log(32):.3f}); Wilson-like log b starts only when lam*b is large, lam=2^-30")
for b in (1.76, 1.80):
    l = lambda t: -log((exp(1.75*t)-1)/(exp(1.75*t)+31))
    print(f"  [N] correlation area 1/(-log r): {1/l(b):.3f} -> {1/l(2*b):.3f}, factor {l(b)/l(2*b):.2f} for b={b}->{2*b} (canonical 3D scaling a~1/b: 4)")

# ---------- I. simpler / connected variants ----------
print("I [D] simpler variants, no lambda term, c<=3/2 (then |e'|<=24s^3 is immediate: (2c/3)p<1):")
for qq, cc in ((13, Q(3, 2)), (10, Q(7, 5))):
    a = case(qq, cc, Q(0), f"q={qq} c={cc}"); assert a[0] < Q('0.044888407760') and a[1] < Q('0.05') and a[3] > Q('0.0228094') and 2*cc/3*Q(qq-1, qq) < 1
# full OSA17-type model (SU(2) factor, lambda=q^-6, same UV constant) with q=13, c=3/2: no 5/6 lemma needed
q2, c2 = 13, Q(3, 2); eps2 = Q(2, q2**6); K2, h2 = q2*c2*c2/4, Q(1, 1000)
a = case(q2, c2, eps2, "q=13 c=3/2 WITH lambda=13^-6")
err2 = K2*h2/2+(4+h2)*eps2/h2; tail2 = c2*12/(expI(4*c2)[0]+12)+err2
vv = max(Q(3, 2)*K2*M/(1-4*M*eps2)+Q(3, 4)*(M*eps2)**2, tail2*(c2+eps2)*M*M)
assert a[0] < Q('0.044888407760') and a[2] < Q('0.05') and a[3] > Q('0.0228094')
assert 2*c2/3*Q(12, 13)+2*err2 < 1 and tail2 < 1 and vv < 12100
print(f"    slope ratio <= {f(2*c2/3*Q(12,13)+2*err2,1)}, Var_(3,6,6) <= {f(vv,1,2)}")
print("  connected group U(1)^3: face cost c(1-g(theta_i)), g=((1+cos theta)/2)^N, N=100, c=19/10")
N, cu, J = 100, Q(19, 10), 70
SC = 1 << 220
def coeffs(x, nmax):
    """bounds for hat-c_n = sum_j x^j/j! binom(2Nj,Nj-n)/4^{Nj}, n<=nmax (all g^j are positive definite, |hat g^j|<=1)"""
    lo = [0]*(nmax+1); hi = [0]*(nmax+1); t = Q(1)
    for j in range(J):
        if j: t = t*x/j
        M_ = N*j
        for n_ in range(min(M_, nmax)+1):
            v = t*comb(2*M_, M_-n_)/4**M_ if j <= 0 else None
            if v is None:
                num = t.numerator*comb(2*M_, M_-n_)*SC; den = t.denominator << (2*M_)
                fl = num//den
            else: fl = int(v*SC)
            lo[n_] += fl; hi[n_] += fl+1
    tail = 2*t*x/J; tl = int(tail*SC)+1
    return [Q(a, SC) for a in lo], [Q(a+tl, SC) for a in hi]
def Sbounds(x, A, nmax):
    lo, hi = coeffs(x, nmax)
    r_lo = [dn(lo[i]/hi[0]) for i in range(1, nmax+1)]; r_hi = [min(Q(1), up(hi[i]/lo[0])) for i in range(1, nmax+1)]
    # r_n decreases in n; sum_{all n} r_n^2 = int w^2/(int w)^2 <= max w/int w = exp(x)/hat-c_0
    out = []
    for a in A:
        s0 = 1+2*sum(powI((z, z), a)[0] for z in r_lo)
        s1 = 1+2*sum(powI((z, z), a)[1] for z in r_hi)+powI((r_hi[-1],)*2, a-2)[1]*up(expI(x)[1]/lo[0])
        out.append((s0, s1))
    return out, r_hi[0]
(S16, S32, S64, S128, S256), rmax = Sbounds(cu*W[1], (16, 32, 64, 128, 256), 60)
# r_n increases with b (Ginibre); for Delta drop the (nonnegative) subtracted log
D4u = 96*logI(S16[1])[1]; e4u = 32*logI(S32[1])[1]; e8u = 64*logI(S128[1])[1]
(R128, R256), _ = Sbounds(2*cu*W[0], (128, 256), 60)
Gu = 32*(2*logI(R128[0])[0]-logI(R256[1])[1])-e8u   # at 2*1.76
(T128, T256), Rm = Sbounds(2*cu*W[1], (128, 256), 60)
assert powI((Rm, Rm), 128)[1]*T128[1] < 1            # e increasing in every r_n up to 2*1.80
print(f"  Delta(4)<={f(D4u,1)}, e(4)<={f(e4u,1)}, e(8)<={f(e8u,1)}, G(8)>={f(Gu,0)} on the whole window")
assert D4u < Q('0.044888407760') and Gu > Q('0.0228094')
def mean(b, A):   # mean cost/face divided by c on a plane of area A, [N], numerical derivative of log Z_A
    th = (np.arange(20000)+.5)*np.pi/20000; g = ((1+np.cos(th))/2)**N
    def lz(b):
        ww = np.exp(-1.9*b*(1-g)); cn = np.array([np.mean(ww*np.cos(n_*th)) for n_ in range(0, 120)])
        r = cn/cn[0]; return A*log(cn[0])+log(1+2*np.sum(np.abs(r[1:])**A))
    return -(lz(b+1e-3)-lz(b-1e-3))/2e-3/A/1.9
mm = max((2*1.9/3*(mean(b, 2*A)-mean(b, A)), b, A) for b in np.arange(.2, 9, .2) for A in (2, 8, 18, 32))
print(f"  [N] max |e'|/(24 s^3) for this variant on a grid: {mm[0]:.3f} (b={mm[1]:.1f}, A={mm[2]})")
print("ALL OK")
