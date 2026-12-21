"""Independent referee checks for osare-astra-15 (Claude Opus 5.5).

A. Combinatorics of the tree gauge and of the triangular plaquette reconstruction (exact, integers).
B. Flat field: return links of direction i ALL set to H_i^0 (flat) vs only the axis links (not flat).
C. Commutator / Stokes inequality |1-[H_i,H_j]| <= sum_{plane} |1-U_p| and |H_iH_j-H_jH_i| = 2|x_i x x_j|.
D. One-dimensional constants (quadrature, floating point: [N]).
E. Exact integer arithmetic for C, margins.
No sharing with the producer's check.py beyond the statement.
"""
import itertools, math, random
from collections import deque
import numpy as np
from scipy import integrate

rng = np.random.default_rng(12345)
random.seed(12345)

# ---------- quaternions ----------
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return np.array([a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2,
                     a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2])
def qinv(q): return np.array([q[0], -q[1], -q[2], -q[3]])
ONE = np.array([1.0, 0, 0, 0])
def haar(): v = rng.normal(size=4); return v/np.linalg.norm(v)
def near(c, eps): v = c + eps*rng.normal(size=4); return v/np.linalg.norm(v)

# ---------- torus geometry ----------
def setup(L):
    L1, L2, L3 = L
    sites = list(itertools.product(range(L1), range(L2), range(L3)))
    def sh(x, mu, s=1):
        y = list(x); y[mu] = (y[mu]+s) % L[mu]; return tuple(y)
    links = [(x, mu) for x in sites for mu in range(3)]
    def wraps(x, mu): return x[mu] == L[mu]-1
    tree = set()
    for x in sites:
        if not wraps(x, 0): tree.add((x, 0))
        if x[0] == 0 and not wraps(x, 1): tree.add((x, 1))
        if x[0] == 0 and x[1] == 0 and not wraps(x, 2): tree.add((x, 2))
    H = {0: ((L1-1, 0, 0), 0), 1: ((0, L2-1, 0), 1), 2: ((0, 0, L3-1), 2)}
    return sites, links, tree, H, sh, wraps

def face_links(x, mu, nu, sh):
    # plaquette U = U_{x,mu} U_{x+mu,nu} U_{x+nu,mu}^-1 U_{x,nu}^-1
    return [(x, mu), (sh(x, mu), nu), (sh(x, nu), mu), (x, nu)]

def check_tree_and_reconstruction(L):
    L1, L2, L3 = L
    sites, links, tree, H, sh, wraps = setup(L)
    v = len(sites)
    assert len(tree) == v-1
    # spanning tree: union-find connectivity
    par = {s: s for s in sites}
    def f(s):
        while par[s] != s: par[s] = par[par[s]]; s = par[s]
        return s
    for (x, mu) in tree:
        a, b = f(x), f(sh(x, mu)); assert a != b; par[a] = b
    assert len({f(s) for s in sites}) == 1
    known = set(tree) | set(H.values())
    order = []
    # step 1a: plane x1=0, faces 23 at (0,x2,x3), x2<=L2-2
    for x2 in range(L2-1):
        for x3 in range(L3): order.append(((0, x2, x3), 1, 2))
    # step 1b: faces 23 at (0,L2-1,x3), x3<=L3-2
    for x3 in range(L3-1): order.append(((0, L2-1, x3), 1, 2))
    # step 2: faces 12 and 13 at x1<=L1-2
    for x1 in range(L1-1):
        for x2 in range(L2):
            for x3 in range(L3):
                order.append(((x1, x2, x3), 0, 1)); order.append(((x1, x2, x3), 0, 2))
    # step 3: transverse BFS tree from (0,0)
    seen = {(0, 0)}; dq = deque([(0, 0)])
    while dq:
        y2, y3 = dq.popleft()
        for (d, nb) in ((1, ((y2+1) % L2, y3)), (2, (y2, (y3+1) % L3)),
                        (-1, ((y2-1) % L2, y3)), (-2, (y2, (y3-1) % L3))):
            if nb in seen: continue
            seen.add(nb); dq.append(nb)
            base = (y2, y3) if d > 0 else nb
            nu = 1 if abs(d) == 1 else 2
            order.append(((L1-1, base[0], base[1]), 0, nu))
    assert len(order) == len(set(order)) == 2*v-2
    for (x, mu, nu) in order:
        unk = [l for l in face_links(x, mu, nu, sh) if l not in known]
        assert len(set(face_links(x, mu, nu, sh))) == 4
        assert len(unk) == 1, (x, mu, nu, unk)
        known.add(unk[0])
    assert known == set(links)
    return v, len(order)

def flat_checks(L, eps=0.0):
    sites, links, tree, H, sh, wraps = setup(L)
    n = haar()[1:]; n /= np.linalg.norm(n)
    th = rng.uniform(0, math.pi, 3)
    Hq = [np.concatenate([[math.cos(t)], math.sin(t)*n]) for t in th]
    def field(all_returns):
        U = {}
        for (x, mu) in links:
            if (x, mu) in tree: U[(x, mu)] = ONE
            elif wraps(x, mu) and (all_returns or (x, mu) == H[mu]): U[(x, mu)] = Hq[mu]
            else: U[(x, mu)] = ONE
        return U
    def maxdev(U):
        m = 0
        for x in sites:
            for mu, nu in ((0, 1), (0, 2), (1, 2)):
                a, b, c, d = face_links(x, mu, nu, sh)
                P = qmul(qmul(U[a], U[b]), qmul(qinv(U[c]), qinv(U[d])))
                m = max(m, np.linalg.norm(ONE-P))
        return m
    return maxdev(field(True)), maxdev(field(False))

def commutator_check(L, trials=200, eps=0.05):
    sites, links, tree, H, sh, wraps = setup(L)
    worst = 0.0; worst_cross = 0.0
    planes = {(0, 1): lambda x: x[2] == 0, (0, 2): lambda x: x[1] == 0, (1, 2): lambda x: x[0] == 0}
    for _ in range(trials):
        n = haar()[1:]; n /= np.linalg.norm(n)
        th = rng.uniform(0, math.pi, 3)
        Hq = [np.concatenate([[math.cos(t)], math.sin(t)*n]) for t in th]
        U = {}
        for (x, mu) in links:
            if (x, mu) in tree: U[(x, mu)] = ONE
            elif wraps(x, mu): U[(x, mu)] = near(Hq[mu], eps)
            else: U[(x, mu)] = near(ONE, eps)
        for (i, j), inplane in planes.items():
            Hi, Hj = U[H[i]], U[H[j]]
            C = qmul(qmul(Hi, Hj), qmul(qinv(Hi), qinv(Hj)))
            lhs = np.linalg.norm(ONE-C)
            rhs = 0.0
            for x in sites:
                if not inplane(x): continue
                a, b, c, d = face_links(x, i, j, sh)
                P = qmul(qmul(U[a], U[b]), qmul(qinv(U[c]), qinv(U[d])))
                rhs += np.linalg.norm(ONE-P)
            worst = max(worst, lhs/rhs)
            cr = 2*np.linalg.norm(np.cross(Hi[1:], Hj[1:]))
            worst_cross = max(worst_cross, abs(np.linalg.norm(qmul(Hi, Hj)-qmul(Hj, Hi))-cr))
    return worst, worst_cross

# ---------- D. constants ----------
def constants():
    out = []
    dens = lambda u: (2/math.pi)*u*u*math.sqrt(max(0.0, 1-u*u/4))
    tot, _ = integrate.quad(dens, 0, 2); out.append(('Haar chord density total mass', tot))
    for b in (1.0, 3.7, 100.0):
        g, _ = integrate.quad(lambda u: (2/math.pi)*u*u*math.exp(-b*u*u/4), 0, np.inf)
        out.append((f'gauss b={b}: integral / (4/sqrt(pi) b^-1.5)', g/(4/math.sqrt(math.pi)*b**-1.5)))
    worst = 0
    for a in np.linspace(1e-3, 0.5, 200):
        m, _ = integrate.quad(dens, 0, a); worst = max(worst, (a**3/8)/m)
    out.append(('max over a<=1/2 of (a^3/8)/ball mass  (<1 needed)', worst))
    # cap fraction on S^2 for chord rho: rho^2/4
    rho = 0.1; alpha = 2*math.asin(rho/2)
    out.append(('cap fraction / (rho^2/4)', (1-math.cos(alpha))/2/(rho**2/4)))
    # int r^{-2} dH = 2
    g, _ = integrate.quad(lambda t: (2/math.pi), 0, math.pi); out.append(('int r^-2 dH', g))
    # transverse lemma: I(c,r)=int_{|x|<=r} e^{-c r^2 |y|^2} dH <= 2/(c r)  (and <= 1)
    worst = 0
    for r in (0.01, 0.1, 0.3, 0.5, 0.51, 0.7, 0.9, 0.99):
        for c in (1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4):
            def inner(z):
                R = math.sqrt(max(r*r-z*z, 0.0))
                h = lambda p: 2*math.pi*p*math.exp(-c*r*r*p*p)/(math.pi**2*math.sqrt(max(1-z*z-p*p, 1e-300)))
                return integrate.quad(h, 0, R, limit=200)[0]
            I = integrate.quad(inner, -r, r, limit=200)[0]
            worst = max(worst, I/(2/(c*r)))
    out.append(('max I(c,r)/(2/(cr)) on grid (<=1 needed)', worst))
    # projection of Haar on a 2-plane is uniform on the unit disk: radial CDF = s^2
    X = rng.normal(size=(400000, 4)); X /= np.linalg.norm(X, axis=1)[:, None]
    s = np.linalg.norm(X[:, 1:3], axis=1)
    out.append(('MC: max_s |P(|y|<=s) - s^2|', max(abs((s <= q).mean()-q*q) for q in np.linspace(0.05, 1, 20))))
    return out

# ---------- E. exact arithmetic ----------
def arithmetic():
    V = 8*16*16; A = 256; B = 10**28000
    low = lambda v: 256**2 * 64**(2*v-2) * 3**(3*v)
    up = lambda v: 100*A**2 * 4**(2*v-2)
    C = low(V)**2 * up(2*V)
    assert 3**10 * C < B and 5*B < 10**31447
    # log(B/C) > 10 with margin; e^10 < 3^10
    lo2 = (B//C).bit_length()-1   # floor(log2(B/C)) >= lo2
    seed = 0.044888407760
    return dict(log2C_bits=C.bit_length(), log2_B_over_C_at_least=lo2,
                ln_B_over_C_at_least=lo2*math.log(2),
                G_lower_64=10-64*0.0449, G_lower_56=10-56*0.0449,
                G_lower_cell=10-56*seed)

if __name__ == '__main__':
    for L in ((3, 3, 3), (3, 4, 5), (5, 3, 4), (4, 6, 3), (8, 16, 16), (16, 16, 16)):
        print('[D] tree + reconstruction', L, 'v, faces =', check_tree_and_reconstruction(L))
    for L in ((3, 4, 5), (4, 3, 3)):
        a, b = flat_checks(L)
        print(f'[N] {L}: max |1-U_p| all return links = {a:.2e}; only axis links = {b:.3f}')
    for L in ((3, 3, 3), (3, 4, 5)):
        w, wc = commutator_check(L)
        print(f'[N] {L}: max lhs/rhs commutator-Stokes = {w:.4f} (<=1); max | |[Hi,Hj]| - 2|xi x xj| | = {wc:.1e}')
    for k, val in constants(): print('[N]', k, '=', f'{val:.6f}')
    for k, val in arithmetic().items(): print('[D]' if 'G_' not in k else '[D]', k, '=', val)
