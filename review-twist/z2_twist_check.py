#!/usr/bin/env python3
"""Referee twist: verifica esatta su Z2 gauge 3D delle disuguaglianze di vortex-bounds §2 e
certify-large §6. Riusa review-fluxfree/z2_check.py. Tori con fetta <= 20 link."""
import sys, math, itertools
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "review-fluxfree"))
import numpy as np
from z2_check import Zall

_c = {}
def ZZ(dims, beta, i=None):
    dims = tuple(dims)
    key = (dims, beta)
    if key not in _c: _c[key] = Zall(dims, beta)
    return _c[key]
def Bf(d, beta): return math.log(ZZ(d, beta)[(0,0,0)])
def Dbl(d, j): d = list(d); d[j] *= 2; return tuple(d)
def dj(d, j, beta): return 2*Bf(d, beta) - Bf(Dbl(d, j), beta)
def e_(i): return tuple(1 if a == i else 0 for a in range(3))
def delta(d, z, beta):
    Z = ZZ(d, beta); return 1 - Z[z]/Z[(0,0,0)]
def Bfun(x): return 1 - math.sqrt(max(0.0, 2*math.exp(-x) - 1))
def Aq(D): return (D/(2-3*D))**2
def slice_ok(d):
    i = int(np.argmax(d)); a, b = [d[x] for x in range(3) if x != i]; return 2*a*b <= 20

betas = (0.2, 0.35, 0.5, 0.7, 0.9, 1.2)
tori = [(2,2,2),(3,2,2),(2,3,2),(2,2,3),(4,2,2),(3,3,2),(3,3,3),(2,3,3),(2,2,4)]
res = {}
def rec(name, ok, margin):
    r = res.setdefault(name, [0, 0, 1e9, 0.0]); r[0] += 1; r[1] += (not ok)
    r[2] = min(r[2], margin)

# T1/T2: squaring q(D_j L) <= e^{d_j} q^2 ; delta <= B(d_j) (j != i);  e lower bound; j == i must fail
tight = {}
for beta in betas:
  for L in tori:
    for i in range(3):
      for j in range(3):
        D = Dbl(L, j)
        if not slice_ok(D) or not slice_ok(L): continue
        d = dj(L, j, beta); q = delta(L, e_(i), beta)/2; qD = delta(D, e_(i), beta)/2
        if j != i:
            rec("T1 q(D_jL) <= e^d q^2   (j!=i)", qD <= math.exp(d)*q*q*(1+1e-12), math.exp(d)*q*q - qD)
            rec("T1b q(D_jL) >= 1-e^d(1-q)^2", qD >= 1 - math.exp(d)*(1-q)**2 - 1e-12, qD-(1-math.exp(d)*(1-q)**2))
            rec("T2 delta(L) <= B(d_j(L))  (j!=i)", 2*q <= Bfun(d)+1e-12, Bfun(d)-2*q)
            tight.setdefault("T1", []).append((qD/(math.exp(d)*q*q), beta, L, i, j))
            tight.setdefault("T2", []).append((2*q/Bfun(d) if Bfun(d) > 0 else 0, beta, L, i, j))
        else:
            rec("T2' delta <= B(d_i) (j==i, ATTESO FALSO)", 2*q <= Bfun(d)+1e-12, Bfun(d)-2*q)

# T3 quartic chain: delta_i(D_k D_j L') <= (1/8) delta(L')^4 e^{2 d_j(L') + d_k(D_j L')}  (+ variante B(y))
for beta in betas:
  for L in tori:
    for i in range(3):
      j, k = [x for x in range(3) if x != i]
      for (jj, kk) in ((j, k), (k, j)):
        D1 = Dbl(L, jj); D2 = Dbl(D1, kk)
        if not (slice_ok(L) and slice_ok(D1) and slice_ok(D2)): continue
        b = delta(L, e_(i), beta); lhs = delta(D2, e_(i), beta)
        y = dj(L, jj, beta); zp = dj(D1, kk, beta)
        rhs = b**4/8*math.exp(2*y+zp); rhsB = Bfun(y)**4/8*math.exp(2*y+zp)
        rec("T3 quarta potenza (b=delta(L'))", lhs <= rhs*(1+1e-12), rhs-lhs)
        rec("T3b con B(y)^4", lhs <= rhsB*(1+1e-12), rhsB-lhs)
        tight.setdefault("T3", []).append((lhs/rhs, beta, L, i, jj, kk))
        tight.setdefault("T3b", []).append((lhs/rhsB, beta, L, i, jj, kk))

# T4 relazioni fra twist e identita' w_f
for beta in betas:
  for L in tori+[(4,4,2),(6,2,2),(3,6,3),(4,3,3),(4,4,3)]:
    if not slice_ok(L): continue
    Z = ZZ(L, beta); r = {z: Z[z]/Z[(0,0,0)] for z in Z}
    w = {f: sum((-1)**(sum(a*b for a, b in zip(f, z)))*r[z] for z in r)/8 for f in r}
    rec("T4 w_f>=0 per f!=111", all(w[f] > -1e-13 for f in w if f != (1,1,1)), min(w[f] for f in w if f != (1,1,1)))
    rec("T4 |w111|<=w011,w101,w110", all(abs(w[(1,1,1)]) <= w[f]+1e-13 for f in ((0,1,1),(1,0,1),(1,1,0))), min(w[f]-abs(w[(1,1,1)]) for f in ((0,1,1),(1,0,1),(1,1,0))))
    d2 = [1-r[z] for z in r if sum(z) == 2]; d111 = 1-r[(1,1,1)]
    rec("T4 1-r111 <= 1/2 sum_{|z|=2}(1-r)", d111 <= 0.5*sum(d2)+1e-13, 0.5*sum(d2)-d111)
    rec("T4 1-r111 = 2(w100+w010+w001+w111)", abs(d111-2*(w[(1,0,0)]+w[(0,1,0)]+w[(0,0,1)]+w[(1,1,1)])) < 1e-12, 1.0)
    # delta_z <= sum delta_ei  e  >= max
    for z in r:
        if sum(z) == 0: continue
        s = sum(1-r[e_(a)] for a in range(3) if z[a]); m = max(1-r[e_(a)] for a in range(3) if z[a])
        rec("T4 max d_ei <= d_z <= sum d_ei", m-1e-13 <= 1-r[z] <= s+1e-13, min(s-(1-r[z]), (1-r[z])-m))
        rec("T4 0<r_z<1", 0 < r[z] < 1, min(r[z], 1-r[z]))

# T5 certify-large: lastra (m,a,b)->(2m,a,b), asse t=0 : p-chain e 1-r_z <= 2A(e) per z con z_t=0 (tempo = asse raddoppiato)
for beta in betas:
  for M in [(2,2,2),(3,2,2),(2,3,3),(3,3,3),(2,2,4),(4,2,2),(2,3,2),(3,3,2)]:
    for t in range(3):
      Dm = Dbl(M, t)
      if not (slice_ok(M) and slice_ok(Dm)): continue
      e = dj(M, t, beta)
      if e >= 0.5: continue
      # spettro della fetta: lam^m da Tr; usiamo la purezza sperimentale
      Z0M = ZZ(M, beta)[(0,0,0)]; Z0D = ZZ(Dm, beta)[(0,0,0)]
      # p, p0 reali dalla traccia: autovalori fetta non esposti qui -> usiamo i due fatti derivati
      for z in itertools.product((0,1), repeat=3):
          if z[t] != 0 or sum(z) == 0: continue
          dz = delta(Dm, z, beta)
          rec("T5 1-r_z <= 2A(e)  (z_t=0, lastra raddoppiata)", dz <= 2*Aq(e)*(1+1e-12), 2*Aq(e)-dz)
          tight.setdefault("T5", []).append((dz/(2*Aq(e)), beta, M, t, z, e))
          # variante piu' fine: 1-r <= 1-sqrt(2e^{-e}-1) ? (stessa B su (2m,a,b), j=t e' temporale: twist elettrico)
          rec("T5b 1-r_z <= B(e) (z_t=0)", dz <= Bfun(e)+1e-12, Bfun(e)-dz)

print("%-52s %6s %6s %12s" % ("test", "n", "viol", "margine_min"))
for k, (n, v, m, _) in res.items(): print("%-52s %6d %6d %12.3e" % (k, n, v, m))
for k, l in tight.items():
    l.sort(key=lambda x: -x[0]); print(k, "rapporto lhs/rhs max:", ["%.3g"%l[0][0]] + [str(x) for x in l[0][1:]],
          " minimo:", "%.3g" % l[-1][0])
