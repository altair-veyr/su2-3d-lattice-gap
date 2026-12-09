#!/usr/bin/env python3
"""Numeri del filone fluxfree/ (vedi README.md). Un thread, pochi secondi.

1. la mappa RIGOROSA del Teorema FF (sez. 3 del README): dati del seme a flusso nullo
   (xh, yh, zh, r0..r4, R2) -> maggiorante di Delta(2n) completo;
2. un MODELLO fisico [C] per SU(2) 3D in unita' sqrt(sigma)=1:
   - glueball: un bosone libero di massa M0 = 4.716 (0++, Lucini-Teper) nel continuo;
     difetto d_i esatto per il bosone libero via spettro di Fock sulla fetta;
   - fogli di flusso (toreleoni euclidei): gas libero di fogli, peso di un foglio
     q = sum_l exp(-t*sqrt(E_T(L)^2 + (2 pi l / m_i)^2)), E_T di Nambu-Goto/Arvis,
     L = lato corto del piano (scelta conservativa), m_i = lato normale;
     Zhat[f] ~ prod_p (cosh q_p se f_p=0, sinh q_p se f_p=1);
3. soglie del modello: lemma completo vs Teorema FF (dati completi) vs versione "solo cubi".
Etichette: la mappa (1) e' [D] (non rivista); tutti i numeri del modello sono [C]/[N].
"""
import math
import itertools

DS = -math.log(97/98)
M0 = 4.716            # m(0++)/sqrt(sigma), Lucini-Teper hep-lat/0206027 [L via nogo/]

# ---------------------------------------------------------------- 1. mappa rigorosa
def L2(r):            # log(1+rho^2): correzione del rettangolo
    return math.log1p(r*r)

def G(s, r):          # quadratura per il doppietto magnetico (Lemma Q del README)
    v = (1 + r*r)*math.exp(s) - 1
    v = max(v, 0.0)
    if v >= 1:
        return math.inf
    return -math.log1p(-v*v)

def ff_bound(xh, yh, zh, r0, r1, r2, r3, r4, R2, verbose=False):
    """Maggiorante di Delta(2n) (completo) dal seme a flusso nullo alla scala n.
    r0=rho(n|n,n) r1=rho(n|n,2n) r2=rho(n|2n,2n) r3=rho(2n|n,2n) r4=rho(2n|n,n),
    rho(t|A,B) = peso del foglio nel piano di lati A,B, lato normale t; R2 = R((2n)^3)."""
    Dh = 4*xh + 2*yh + zh
    A1 = Dh + 4*L2(r0) + 2*L2(r1)
    a = G(A1, r2)
    gy = G(yh, r1)                       # >= d_1(2n,2n,n) = d_1(2n,n,2n)
    rho_b = min(1.0, 2*r2*r2*math.exp(gy))          # >= rho_2(4n,n,2n)
    B1 = 4*yh + 2*zh + a + 4*L2(r1) + 2*L2(r3)
    b = G(B1, rho_b)
    rho_c2 = min(1.0, 2*r3*r3*math.exp(gy))         # >= rho_2(4n,2n,n)
    C1 = 4*zh + 2*a + b + 4*L2(r3) + 2*L2(rho_c2)
    rho_3_42 = min(1.0, 2*r2*r2*math.exp(gy))       # >= rho_3(4n,2n,n)
    gx = G(xh, r0)                                  # >= d_1(2n,n,n)
    rho_2_4 = min(1.0, 2*r1*r1*math.exp(gx))        # >= rho_2(4n,n,n)
    d2_4 = 2*yh + gy + 2*L2(r4)                     # >= d_2(4n,n,n)
    d2_42 = G(d2_4, rho_2_4)                        # >= d_2(4n,2n,n)
    rho_c = min(1.0, 2*rho_3_42**2*math.exp(d2_42)) # >= rho_3(4n,4n,n)
    c = G(C1, rho_c)
    out = 4*a + 2*b + c + 8*math.log1p(R2)
    if verbose:
        print(f"    A1={A1:.5f} a={a:.3e}  B1={B1:.5f} b={b:.3e}  C1={C1:.5f} c={c:.3e}"
              f"  8log(1+R2)={8*math.log1p(R2):.2e}")
    return out

# ---------------------------------------------------------------- 2. modello [C]
def ET(L):            # Nambu-Goto/Arvis, D=3, sigma=1
    x = L*L
    return L*math.sqrt(max(1e-12, 1 - math.pi/(3*x)))

def q_sheet(mi, A, B, lmax=40):
    """peso di un foglio nel piano di lati A,B (normale di lato mi)."""
    L, t = min(A, B), max(A, B)
    E = ET(L)
    return sum(math.exp(-t*math.sqrt(E*E + (2*math.pi*l/mi)**2)) for l in range(-lmax, lmax+1))

def glue_d(t, A, B, M=M0, kmax=30):
    """d = 2 log Z(t) - log Z(2t) per bosone libero sulla fetta AxB (continuo)."""
    s = 0.0
    for a in range(-kmax, kmax+1):
        for b in range(-kmax, kmax+1):
            w = math.sqrt(M*M + (2*math.pi*a/A)**2 + (2*math.pi*b/B)**2)
            if t*w > 60:
                continue
            s += -2*math.log1p(-math.exp(-t*w)) + math.log1p(-math.exp(-2*t*w))
    return s

def qs(m):            # pesi dei tre fogli sul toro m=(m1,m2,m3); piano p = normale p
    m1, m2, m3 = m
    return (q_sheet(m1, m2, m3), q_sheet(m2, m1, m3), q_sheet(m3, m1, m2))

def dbl(m, i):
    mm = list(m); mm[i] *= 2; return tuple(mm)

def d_model(m, i, flux_free):
    """difetto in direzione i sul toro m (modello): glue + fogli."""
    others = [m[k] for k in range(3) if k != i]
    g = glue_d(m[i], *others)
    q0, q1 = qs(m), qs(dbl(m, i))
    if flux_free:
        f = sum(2*math.log(math.cosh(a)) - math.log(math.cosh(b)) for a, b in zip(q0, q1))
    else:
        f = sum(2*a - b for a, b in zip(q0, q1))
    return g + f

def rho(m, i):
    return math.tanh(qs(m)[i])

def R_model(m):
    return math.prod(math.exp(q)/math.cosh(q) for q in qs(m)) - 1

def seed(s):
    n = s
    xh = d_model((n, n, n), 0, True)
    yh = d_model((2*n, n, n), 1, True)
    zh = d_model((2*n, 2*n, n), 2, True)
    r0 = rho((n, n, n), 1)
    r1 = rho((n, 2*n, n), 2)
    r2 = rho((n, 2*n, 2*n), 0)
    r3 = rho((2*n, n, 2*n), 0)
    r4 = rho((2*n, n, n), 0)
    R2 = R_model((2*n, 2*n, 2*n))
    return xh, yh, zh, r0, r1, r2, r3, r4, R2

def full_Delta(s):
    n = s
    return (4*d_model((n, n, n), 0, False) + 2*d_model((2*n, n, n), 1, False)
            + d_model((2*n, 2*n, n), 2, False))

def ff_cube_only(s):
    """versione 'solo cubi': si usano solo Delta_hat(n), rho sul cubo n^3, R((2n)^3);
    r1..r4 da (P1)/(P2); componenti x,y,z ai loro massimi separati sul simplesso."""
    xh, yh, zh, r0, _, _, _, _, R2 = seed(s)
    Dh = 4*xh + 2*yh + zh
    lx = ly = lz = L2(r0)          # d_hat >= -log(1+rho^2); rho sui tori non cubici <= r0 [modello]
    X = (Dh + 2*ly + lz)/4; Y = (Dh + 4*lx + lz)/2; Z = Dh + 4*lx + 2*ly
    eta = 1 + r0*r0 - math.exp(-X)
    r4 = min(1.0, (2*r0 + eta)*math.exp(X))          # (P2)
    r1 = min(1.0, 2*r0*r0*math.exp(X))               # (P1)
    r3 = min(1.0, 2*r4*r4*math.exp(Y))               # (P1)
    r2 = min(1.0, 2*r1*r1*math.exp(Y))               # (P1)
    # A1 usa la combinazione esatta 4x+2y+z = Dh; B1, C1 i massimi separati
    return ff_bound_sep(Dh, X, Y, Z, r0, r1, r2, r3, r4, R2)

def ff_bound_sep(Dh, X, Y, Z, r0, r1, r2, r3, r4, R2):
    A1 = Dh + 4*L2(r0) + 2*L2(r1); a = G(A1, r2)
    gy = G(Y, r1)
    b = G(min(4*Y + 2*Z, 2*(Dh + 4*L2(r0))) + a + 4*L2(r1) + 2*L2(r3),
          min(1.0, 2*r2*r2*math.exp(gy)))
    rho_c2 = min(1.0, 2*r3*r3*math.exp(gy))
    C1 = 4*Z + 2*a + b + 4*L2(r3) + 2*L2(rho_c2)
    rho_3_42 = min(1.0, 2*r2*r2*math.exp(gy))
    rho_2_4 = min(1.0, 2*r1*r1*math.exp(G(X, r0)))
    d2_42 = G(2*Y + gy + 2*L2(r4), rho_2_4)
    c = G(C1, min(1.0, 2*rho_3_42**2*math.exp(d2_42)))
    return 4*a + 2*b + c + 8*math.log1p(R2)

def threshold(fun, d, lo=1.2, hi=5.0):
    """minimo s (griglia 0.005, poi bisezione) con fun(s) <= d; arrotondato per eccesso."""
    s = lo
    while s <= hi and not (fun(s) <= d):
        s += 0.005
    if s > hi:
        return math.inf
    a, b = s - 0.005, s
    for _ in range(30):
        mid = (a + b)/2
        if fun(mid) <= d: b = mid
        else: a = mid
    return math.ceil(b*1000)/1000

def asig(beta):       # Teper hep-lat/9804008 eq.(65) [L via nogo/]
    return (1.337 + 0.95/beta + 1.1/beta**2)/beta

if __name__ == "__main__":
    print("== 0. controlli della mappa ==")
    print("  G(s,0)/F(s) per s->0:", G(1e-4, 0)/(-math.log(1 - (math.expm1(1e-4))**2/2)))
    print("  ff_bound con seme nullo:", ff_bound(0, 0, 0, 0, 0, 0, 0, 0, 0))

    print("\n== 1. modello [C]: valori alla scala s = n sqrt(sigma) ==")
    for s in (1.6, 1.8, 2.0, 2.2, 2.5):
        xh, yh, zh, r0, r1, r2, r3, r4, R2 = seed(s)
        print(f" s={s}: Dfull={full_Delta(s):.4f}  Dhat={4*xh+2*yh+zh:.5f} (x={xh:.5f} y={yh:.5f} z={zh:.6f})"
              f"  r0={r0:.4f} r1={r1:.2e} r3={r3:.2e} r4={r4:.4f} R(2n)={R2:.1e}"
              f"  glue x={glue_d(s, s, s):.5f}")
        print(f"   bound FF su Delta(2n): {ff_bound(xh, yh, zh, r0, r1, r2, r3, r4, R2, verbose=True):.5f}"
              f"   modello Delta(2n) completo: {full_Delta(2*s):.2e}"
              f"   solo-cubi: {ff_cube_only(s):.4f}")

    print("\n== 2. soglie (minimo s = n a sqrt(sigma), per eccesso) [C] ==")
    print(" delta    | lemma completo (modello) | FF dati completi | FF solo cubi | (*) necessario nogo")
    star = {"delta_s": 2.724, "0.031": 2.514, "0.050": 2.417}
    rows = []
    for name, d in (("delta_s", DS), ("0.031", 0.031), ("0.050", 0.050)):
        s_full = threshold(full_Delta, d)
        s_ff = threshold(lambda s: ff_bound(*seed(s)), d)
        s_cu = threshold(ff_cube_only, d)
        rows.append((name, s_full, s_ff, s_cu))
        print(f" {name:8s} | {s_full:24.3f} | {s_ff:16.3f} | {s_cu:12.3f} | {star[name]}")
    print("\n   lati del toro piu' grande del seme (2n sqrt(sigma)) e n reticolare:")
    for name, s_full, s_ff, s_cu in rows:
        line = f" {name:8s} completo 2s={2*s_full:.2f}  FF 2s={2*s_ff:.2f}  cubi 2s={2*s_cu:.2f}"
        for b in (4.0, 5.0):
            line += (f" | beta={b:g}: n_full>={s_full/asig(b):.2f} n_FF>={s_ff/asig(b):.2f}"
                     f" n_cubi>={s_cu/asig(b):.2f}")
        print(line)
        print(f"          continuo t=n/beta: completo {s_full/1.337:.2f}, FF {s_ff/1.337:.2f}, cubi {s_cu/1.337:.2f}")

    print("\n== 3. sensibilita' [C] ==")
    # (a) solo glueball (nessun foglio): limite inferiore del guadagno possibile
    def glue_only(s):
        n = s
        xh = glue_d(n, n, n); yh = glue_d(n, 2*n, n); zh = glue_d(n, 2*n, 2*n)
        return ff_bound(xh, yh, zh, 0, 0, 0, 0, 0, 0)
    for name, d in (("0.031", 0.031),):
        print(f"  solo glueball (fogli spenti), delta={name}: s >= {threshold(glue_only, d)}")
    # (b) M0 ridotta del 20% (effetti di volume finito sulle glueball, ipotetici)
    global_M = M0
    def seed_M(s, M):
        n = s
        xh = glue_d(n, n, n, M) + (d_model((n, n, n), 0, True) - glue_d(n, n, n))
        yh = glue_d(n, 2*n, n, M) + (d_model((2*n, n, n), 1, True) - glue_d(n, 2*n, n))
        zh = glue_d(n, 2*n, 2*n, M) + (d_model((2*n, 2*n, n), 2, True) - glue_d(n, 2*n, 2*n))
        _, _, _, r0, r1, r2, r3, r4, R2 = seed(s)
        return xh, yh, zh, r0, r1, r2, r3, r4, R2
    for M in (0.8*M0, 0.6*M0):
        print(f"  M=0++ x {M/M0:.1f}: FF delta=0.031: s >= {threshold(lambda s: ff_bound(*seed_M(s, M)), 0.031)}")
    # (c) fogli piu' pesanti/leggeri: q -> 3q (interazioni, stati eccitati)
    def seed_q(s, k):
        n = s
        def dm(m, i):
            others = [m[j] for j in range(3) if j != i]
            g = glue_d(m[i], *others)
            q0 = [k*x for x in qs(m)]; q1 = [k*x for x in qs(dbl(m, i))]
            return g + sum(2*math.log(math.cosh(a)) - math.log(math.cosh(b)) for a, b in zip(q0, q1))
        rr = lambda m, i: math.tanh(k*qs(m)[i])
        R2 = math.prod(math.exp(k*q)/math.cosh(k*q) for q in qs((2*n, 2*n, 2*n))) - 1
        return (dm((n, n, n), 0), dm((2*n, n, n), 1), dm((2*n, 2*n, n), 2),
                rr((n, n, n), 1), rr((n, 2*n, n), 2), rr((n, 2*n, 2*n), 0),
                rr((2*n, n, 2*n), 0), rr((2*n, n, n), 0), R2)
    for k in (3.0,):
        print(f"  pesi dei fogli x{k:g}: FF delta=0.031: s >= {threshold(lambda s: ff_bound(*seed_q(s, k)), 0.031)}")
