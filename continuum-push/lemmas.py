#!/usr/bin/env python3
"""continuum-push/lemmas.py -- controlli numerici dei lemmi del README (1 thread, pochi secondi).
[N] = double, non e' una prova.  Le funzioni logZ/pressure del toro di Ising 2D ricalcano
sa-bridge-routes/routes2.py (formula di Kaufman, validata li' per enumerazione).
Uso: .venv/bin/python continuum-push/lemmas.py > continuum-push/out_lemmas.txt
"""
import math
from decimal import Decimal, getcontext, ROUND_FLOOR, ROUND_CEILING
from scipy.special import ive

# ---------- Ising 2D torus (exact) ----------
def logZ(m, n, K):
    c = math.cosh(2 * K) / math.tanh(2 * K)
    def gam(l):
        if l % (2 * n) == 0: return 2 * K + math.log(math.tanh(K))
        return math.acosh(c - math.cos(math.pi * l / n))
    p1 = p2 = p3 = p4 = 1.0
    for k in range(1, n + 1):
        go, ge = gam(2 * k - 1), gam(2 * k)
        p1 *= 2 * math.cosh(m * go / 2); p2 *= 2 * math.sinh(m * go / 2)
        p3 *= 2 * math.cosh(m * ge / 2); p4 *= 2 * math.sinh(m * ge / 2)
    return 0.5 * m * n * math.log(2 * math.sinh(2 * K)) + math.log(0.5 * (p1 + p2 + p3 + p4))
def pressure(K, M=40000):
    k = 2 * math.sinh(2 * K) / math.cosh(2 * K) ** 2
    s = sum(math.log(0.5 * (1 + math.sqrt(max(1 - (k * math.sin(math.pi * (i + 0.5) / M)) ** 2, 0.0)))) for i in range(M))
    return math.log(2 * math.cosh(2 * K)) + s / (2 * M)

print("== A. Lemma A' (rapporto reale), forma 2D, toro di Ising esatto [N] ==")
print(" enunciato 2D: per interi N' >= N, rho = N'/N:  delta(N',N) <= rho*delta(N,N),  delta(N',N') <= (2rho-1)*delta(N,N)")
Ks = (0.10, 0.20, 0.30, 0.38, 0.4407, 0.50, 0.60, 0.80, 1.00)
w1 = w2 = 0.0; mind = 1e9; ncase = 0; arg1 = arg2 = None
for K in Ks:
    P = pressure(K)
    for N in range(2, 13):
        d0 = logZ(N, N, K) - N * N * P
        mind = min(mind, d0)
        for Np in range(N, 17):
            rho = Np / N
            da = logZ(Np, N, K) - Np * N * P
            dc = logZ(Np, Np, K) - Np * Np * P
            r1 = da / (rho * d0); r2 = dc / ((2 * rho - 1) * d0); ncase += 1
            if r1 > w1: w1, arg1 = r1, (K, N, Np)
            if r2 > w2: w2, arg2 = r2, (K, N, Np)
print(f" casi: {ncase} (9 accoppiamenti, 2 <= N <= 12, N <= N' <= 16; i casi N' = N danno rapporto 1 e sono esclusi dal massimo sotto)")
w1 = w2 = 0.0
for K in Ks:
    P = pressure(K)
    for N in range(2, 13):
        d0 = logZ(N, N, K) - N * N * P
        for Np in range(N + 1, 17):
            rho = Np / N
            r1 = (logZ(Np, N, K) - Np * N * P) / (rho * d0); r2 = (logZ(Np, Np, K) - Np * Np * P) / ((2 * rho - 1) * d0)
            if r1 > w1: w1, arg1 = r1, (K, N, Np)
            if r2 > w2: w2, arg2 = r2, (K, N, Np)
print(f" min delta = {mind:.3e} (deve essere >= 0)")
print(f" max delta(N',N)/(rho*delta(N,N))        = {w1:.4f} a (K,N,N') = {arg1}   (deve essere <= 1)")
print(f" max delta(N',N')/((2rho-1)*delta(N,N))  = {w2:.4f} a (K,N,N') = {arg2}   (deve essere <= 1)")

print("\n== B. (M_delta) sul toro di Ising 2D esatto: delta(N,N;K) e' non decrescente in K? [N] ==")
grid = [0.02 + 0.005 * i for i in range(237)]          # K in [0.02, 1.2]
Pg = [pressure(K, 20000) for K in grid]
for N in (2, 3, 4, 6, 8, 12, 16):
    d = [logZ(N, N, K) - N * N * P for K, P in zip(grid, Pg)]
    dec = [(grid[i], d[i + 1] - d[i]) for i in range(len(d) - 1) if d[i + 1] - d[i] < -1e-9]
    imax = max(range(len(d)), key=lambda i: d[i])
    msg = "MONOTONA" if not dec else f"NON monotona: {len(dec)} passi decrescenti, da K = {dec[0][0]:.3f} a {dec[-1][0]:.3f}, calo totale {sum(x for _, x in dec):+.4f}"
    print(f" N = {N:2d}: delta(K=0.02) = {d[0]:.2e}, max = {d[imax]:.5f} a K = {grid[imax]:.3f}, delta(K=1.2) = {d[-1]:.5f} (log 2 = {math.log(2):.5f})  -> {msg}")
print(" lettura: nel modello di Ising 2D (che ha una transizione di fase) la monotonia in K dell'energia libera di Casimir")
print(" del toro puo' fallire vicino al punto critico; vedi README par. 4.3.")

print("\n== C. (M_delta) e (M) in SU(2) 2D di Wilson (esatto): delta(A;beta) = log sum_{nu>=1} (I_nu/I_1)^A [N] ==")
def d2(A, b):
    r = [ive(nu, b) / ive(1, b) for nu in range(1, 400)]
    return math.log(sum(x ** A for x in r if x > 0))
bs = [0.25 * i for i in range(1, 161)]                  # beta in [0.25, 40]
bad = 0; badD = 0
for A in (1, 2, 4, 9, 16, 36, 64, 144):
    v = [d2(A, b) for b in bs]
    bad += sum(1 for i in range(len(v) - 1) if v[i + 1] < v[i] - 1e-13)
    for L in (2, 3):
        D = [L * L * d2(A, b) - d2(L * L * A, b) for b in bs]
        badD += sum(1 for i in range(len(D) - 1) if D[i + 1] < D[i] - 1e-12)
print(f" passi decrescenti di delta(A;beta) su 8 aree x 159 passi: {bad};  di D_L (L = 2, 3): {badD}   (attesi 0: I_nu/I_1 e' crescente in beta)")

print("\n== D. Costanti del Corollario K (legge dell'area al continuo, condizionale) ==")
getcontext().prec = 50
x0 = Decimal("0.05"); theta = Decimal("12.9") * x0
Lam = -(theta.ln())
print(f" x0 = 1/20, theta = 12.9*x0 = {theta},  Lambda = log(1/theta) = {Lam:.12f}")
lo = (Lam / 2).quantize(Decimal("0.0001"), rounding=ROUND_FLOOR)
print(f" sigma/g^4 >= Lambda/(2 l^2)  con  Lambda/2 >= {lo}   (l = 4N/beta lato fisico del cubo buono, in unita' 1/g^2)")
for ell in (6, 8, 10, 12, 16):
    print(f"   l = {ell:2d}: sigma/g^4 >= {(Lam / 2 / ell / ell).quantize(Decimal('0.00001'), rounding=ROUND_FLOOR)}")
print(" confronto [K via fixed-box/: sqrt(sigma)/g^2 = 0.3351 per SU(2) 3D]: sigma/g^4 ~ 0.1123")
print(" reticolo, Teorema AL a beta = 1.80: sigma_lat >= 0.0170, cioe' sigma/g^4 = sigma_lat*beta^2/16 >= "
      f"{(Decimal('0.0170') * Decimal('1.8') ** 2 / 16).quantize(Decimal('0.00001'), rounding=ROUND_FLOOR)}")
print("\n== E. Budget del twist: taglia fisica alla quale la sola legge dell'area darebbe U ==")
print(" se z_-(N^3;beta) <= C*exp(-s*(N/beta)^2) con s = 16*sigma_t/g^4 (tensione del vortice), U chiede z_- <= 0.0029:")
for s_over in (0.00219, 0.02, 0.1123):
    for C in (1.0, 8.0):
        t = math.sqrt(math.log(C / 0.0029) / (16 * s_over))
        print(f"   sigma_t/g^4 = {s_over:7.5f}, C = {C:3.0f}: basta t = N/beta >= {t:6.2f}  (l = 4t >= {4*t:6.2f})")
