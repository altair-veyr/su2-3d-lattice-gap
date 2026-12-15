#!/usr/bin/env python3
"""middle-gap-map: soglie di Sussman-Alpoge (YM3) tradotte in beta di Wilson SU(2) 3D.

Solo libreria standard, un thread, < 1 s.  Uscita: gapmap.txt (stessa cartella).
Ogni numero e' il conto esplicito di una formula citata nel README (riga del .tex);
i maggioranti/minoranti sono arrotondati verso l'esterno dove indicato.
Uso:  python3 middle-gap-map/gapmap.py > middle-gap-map/gapmap.txt
"""
from decimal import Decimal as D, getcontext, ROUND_FLOOR, ROUND_CEILING
import math

getcontext().prec = 80
E = D(1).exp()
LN10 = D(10).ln()


def log10(x):
    return D(x).ln() / LN10


def down(x, nd=4):
    q = D(1).scaleb(-nd)
    return D(x).quantize(q, rounding=ROUND_FLOOR)


def up(x, nd=4):
    q = D(1).scaleb(-nd)
    return D(x).quantize(q, rounding=ROUND_CEILING)


print("== 1. Fattore di blocco L (YM3_II r.26250, r.27108; r.7592, r.9603) ==")
CE = D(4096)
L_bm7 = 48 * CE**2 * E**24           # BM(7): L > 48*4096^2*e^24
L_ext = 96 * CE**2 * E**24           # lista estesa AJ/AD: L >= 4*C_cs >= 96*C_E^2*e^24
print("48*4096^2*e^24 =", L_bm7.quantize(D("0.1")))
lo = int(L_bm7) + 1
if lo % 2 == 0:
    lo += 1
print("minimo L dispari ammesso da BM(7):", lo, "(SA r.26250: 21331858733892671083)")
print("96*4096^2*e^24 =", L_ext.quantize(D("0.1")), " -> log10 =", down(log10(L_ext)))
print("  (r.7592/9603 dichiarano 'L > 4*10^19': incoerenza di un fattore 2 con BM(7))")

print("\n== 2. Soglia di accoppiamento gamma^-2 >= (2L)^1602 (YM3_II r.27108) ==")
for name, L in [("L=13 (non ammesso)", D(13)), ("L=L_BM7", D(lo)), ("L=96 C_E^2 e^24", L_ext)]:
    print(f"  {name:22s} log10 gamma^-2 >= {down(1602 * log10(2 * L), 1)}")

print("\n== 3. Profondita' di cutoff K*-z (YM3_II r.27108-27110) ==")
cb = 4096 * E**16                     # c_b > c_c + 4096 e^16
print("4096 e^16 =", up(cb, 0))
k2 = 9 * cb / LN10                    # (K-z) log L > 9 c_b  -> log10 L^{K-z}
k3 = 163840 * E**16 / LN10            # criterio (3): (K-z) log L > 163840 e^16
print("criterio (2): log10 L^{K-z} >", down(k2, 0), " (SA: 10^{1.4226e11})")
print("criterio (3): log10 L^{K-z} >", down(k3, 0), " (SA: lato l > 10^{6.3228e11})")
g2 = 1602 * log10(2 * D(lo))
print("beta di Wilson al cutoff K: beta = L^{K-z} * L^z b >= L^{K-z} gamma^-2, quindi")
print("  criterio (2): log10 beta >", down(k2 + g2, 0))
print("  criterio (3): log10 beta >", down(k3 + g2, 0))

print("\n== 4. Pavimento del margine eta_K, indipendente dalle costanti salvo L (BM(7), r.26250) ==")


def varsigma_flat(L):
    s, j = 0.0, 0
    while True:
        t = (1 + j) ** 2.5 * L ** (-j / 10)
        s += t
        if t < 1e-18 * s:
            return s
        j += 1


for L in [13, 33, 101, 10001, float(lo)]:
    sf = varsigma_flat(L)
    rhs = math.log10(L**3 * 0.069 / 8)
    k = 1
    while math.log10(48 * sf) + 6 * math.log10(L) + 2.5 * math.log10(k) - k / 10 * math.log10(L) > rhs:
        k += 1
    side = math.log10(2) + (1 + k) * math.log10(L)
    print(f"  L={L:.4g}: k_flat={k}, lato del cubo piccolo 2L^(1+k) = 10^{side:.1f}")

print("\n== 5. [S] Raggio di piccolo campo eps(x)=A0 x^-1/2 (log x)^p0 (YM3_I r.70702) ==")
print("   minimo log10 x (= beta efficace) con eps(x) <= eps0, nel ramo decrescente log x > 2 p0")


def least_x(A0_log10, p, eps0_log10):
    # condizione: log A0 + p log y <= log eps0 + y/2, y = ln x, y > 2p
    lnA = A0_log10 * math.log(10)
    lne = eps0_log10 * math.log(10)
    f = lambda y: lnA + p * math.log(y) - lne - y / 2
    lo_, hi_ = 2.0 * p + 1e-9, 2.0 * p + 10.0
    if f(lo_) <= 0:
        return lo_ / math.log(10)
    while f(hi_) > 0:
        hi_ *= 2
    for _ in range(200):
        mid = (lo_ + hi_) / 2
        if f(mid) > 0:
            lo_ = mid
        else:
            hi_ = mid
    return hi_ / math.log(10)


A0big = math.log10(256) + 5 * math.log10(float(lo))  # A0 >= 256 L^5 A1, A1 = 1 (ignoto)
for A0l, A0n in [(0.0, "A0=1"), (A0big, "A0=256L^5")]:
    for e0l, e0n in [(0.0, "eps<=1"), (-math.log10(40), "eps<=1/40"), (-7 * math.log10(float(lo)), "eps<=L^-7")]:
        row = []
        for p in [1, 2, 6, 13]:
            row.append(f"p0={p}: {least_x(A0l, p, e0l):8.1f}")
        print(f"  {A0n:10s} {e0n:10s} " + "  ".join(row))

print("\n== 6. Nostri certificati nella scala t, l_m (review-continuum-dic14 par.7; coverage-map r.28) ==")
print("   t = n/beta (lato base l=n, scatola n x 2n x 2n); t_SA = l0/b = 2n/beta; l_m = 3.972 t (1+0.9/beta)")
for beta, n, what in [(1.80, 4, "fascia FB, n0=4 (Delta(4))"), (1.81, 3, "seed-3x3 e(3)"),
                      (1.81, 5, "seed-3x3 e(5)"), (2.00, 3, "nodo beta=2 (aperto)")]:
    t = n / beta
    lm = 3.972 * t * (1 + 0.9 / beta)
    print(f"  beta={beta:.2f} n={n}: t={t:.3f}  t_SA={2*t:.3f}  l_m={lm:.2f}   [{what}]")

print("\n== 7. Il buco in ordini di grandezza (log10 beta) ==")
b_cert = math.log10(1.81)
print(f"  certificati: log10 1.81 = {b_cert:.3f}")
for name, v in [("Teorema D applicabile (beta >= gamma^-2)", float(g2)),
                ("BM criterio (2)", float(k2 + g2)), ("BM criterio (3)", float(k3 + g2)),
                ("solo margine eta, L=13, t_SA=4 (beta ~ lato/t_SA)", None)]:
    if v is None:
        sf = varsigma_flat(13.0)
        k = 1
        while math.log10(48 * sf) + 6 * math.log10(13) + 2.5 * math.log10(k) - k / 10 * math.log10(13) > math.log10(13**3 * 0.069 / 8):
            k += 1
        v = math.log10(2) + (1 + k) * math.log10(13) - math.log10(4)
    print(f"  {name:52s} log10 beta >= {v:.4g}   buco = {v - b_cert:.4g} ordini")

print("\n== 8. Seme analitico di SA, BN(1): e(l) <= x0 se beta <= x0/(24 l^3) (r.26254 sgg.) ==")
for l in [3, 4]:
    print(f"  l={l}: beta <= {0.069/(24*l**3):.3e}")

print("\n== 9. [S] Controfattuale: tasso L^{-rK} al posto di L^{-K/10}, stesso prefattore 48 s L^6 k^{5/2} ==")
for L in [3.0, 13.0]:
    for r in [0.1, 0.5, 1.0]:
        s, j = 0.0, 0
        while True:
            tj = (1 + j) ** 2.5 * L ** (-r * j)
            s += tj
            if tj < 1e-18 * s:
                break
            j += 1
        k = 1
        while math.log10(48 * s) + 6 * math.log10(L) + 2.5 * math.log10(k) - r * k * math.log10(L) > math.log10(L**3 * 0.069 / 8):
            k += 1
        print(f"  L={L:.0f} r={r}: k={k}, lato 2L^(1+k) = 10^{math.log10(2) + (1 + k) * math.log10(L):.1f}")
