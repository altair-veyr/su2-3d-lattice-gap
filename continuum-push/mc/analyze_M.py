#!/usr/bin/env python3
"""continuum-push/mc/analyze_M.py -- test numerico [N] della congettura (M) in SU(2) 3D di Wilson.
Legge raw/eN_<N>_<beta>.txt (una riga per bin: media di S0 = sum_p (1/2)Re tr U_p), calcola
e_N(beta) = 1 - <S0>/(3N^3) con errore a blocchi (massimo fra tre livelli di blocco), e le differenze
e_N' - e_N per N' > N.  (M) per la coppia (N, N'): e_N' - e_N >= 0.   (M_delta): e_inf - e_N >= 0.
Uso: .venv/bin/python continuum-push/mc/analyze_M.py > continuum-push/mc/out_M.txt
"""
import os, math, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
Ns = (2, 3, 4, 6, 8, 12)
betas = ("0.5", "1.0", "1.5", "2.0", "2.5", "3.0", "3.5", "4.0", "5.0", "6.5", "9.0", "14.0")
def load(N, b):
    fn = os.path.join(here, "raw", f"eN_{N}_{b}.txt")
    if not os.path.exists(fn): return None
    txt = open(fn).read()
    if "cpu_s" not in txt: return None                      # run non finito
    x = np.array([float(l.split()[0]) for l in txt.splitlines() if l and l[0] != "#"])
    e = 1.0 - x / (3 * N ** 3)
    errs = []
    for k in (1, 2, 4):                                     # blocchi di 1, 2, 4 bin
        nb = len(e) // k
        if nb < 10: break
        m = e[: nb * k].reshape(nb, k).mean(axis=1)
        errs.append(m.std(ddof=1) / math.sqrt(nb))
    return e.mean(), max(errs), len(e)
E = {(N, b): load(N, b) for N in Ns for b in betas}
missing = [k for k, v in E.items() if v is None]
print("== Energia di placchetta e_N(beta) = 1 - <(1/2) tr U_p>, tori periodici N^3, SU(2) Wilson 3D [N, Monte Carlo] ==")
print(" heat-bath Kennedy-Pendleton + 1 sovrarilassamento (gauge_ti.c, copia di montecarlo-gauge/), 5000 sweep di termalizzazione;")
print(" misure: 1e6 sweep (N = 2, 3, 4), 4e5 (N = 6), 1e5 (N = 8), 4e4 (N = 12); errore = massimo fra blocchi di 1, 2, 4 bin")
if missing: print(f" ATTENZIONE: mancano {len(missing)} run: {missing}")
print("\n beta   " + "".join(f"   e_{N:<2d}             " for N in Ns))
for b in betas:
    print(f" {b:>5s}  " + "".join((f" {E[(N,b)][0]:.6f}({E[(N,b)][1]*1e6:4.0f}e-6)" if E[(N, b)] else "        --          ") for N in Ns))
pairs = ((2, 4), (3, 6), (4, 8), (6, 12), (2, 6), (4, 12), (2, 3), (3, 4), (4, 6), (6, 8), (8, 12))
print("\n== Differenze d = e_N' - e_N (in unita' 1e-6) e significativita' d/sigma;  (M) chiede d >= 0 ==")
print(" beta   " + "".join(f"  ({N},{M})".ljust(19) for N, M in pairs))
neg = []; tot = 0
for b in betas:
    row = f" {b:>5s}  "
    for N, M in pairs:
        if E[(N, b)] and E[(M, b)]:
            d = E[(M, b)][0] - E[(N, b)][0]; s = math.hypot(E[(M, b)][1], E[(N, b)][1]); tot += 1
            row += f" {d*1e6:+9.1f} ({d/s:+6.1f}s)"
            if d < 0: neg.append((b, N, M, d, d / s))
        else: row += "        --         "
    print(row)
print(f"\n coppie (beta, N, N') esaminate: {tot};  con d < 0: {len(neg)}")
for b, N, M, d, z in neg: print(f"   d < 0: beta = {b}, ({N},{M}): d = {d*1e6:+.1f}e-6, {z:+.2f} sigma")
worst = min((z for *_, z in neg), default=0.0)
print(f" scarto negativo piu' significativo: {worst:+.2f} sigma  (compatibile con (M) se >= circa -3 su {tot} confronti)")
print("\n== Coefficiente di taglia finita c_N = beta*N^3*(e_12 - e_N)  (e_12 come sostituto di e_inf; N <= 6) ==")
print(" stima euristica a beta grande, N fisso [S]: c_N -> 1/3 (6N^3-6 modi quadratici + settore costante Z ~ beta^-2); atteso solo il segno e l'ordine di grandezza")
print(" beta   " + "".join(f"   c_{N}              " for N in (2, 3, 4, 6)))
for b in betas:
    row = f" {b:>5s}  "
    for N in (2, 3, 4, 6):
        if E[(N, b)] and E[(12, b)]:
            f = float(b) * N ** 3
            d = E[(12, b)][0] - E[(N, b)][0]; s = math.hypot(E[(12, b)][1], E[(N, b)][1])
            row += f" {f*d:+8.4f}({f*s:6.4f})  "
        else: row += "        --         "
    print(row)
