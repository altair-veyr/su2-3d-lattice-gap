#!/usr/bin/env python3
"""
analyze.py — legge raw/e_<N>_<beta>.txt (su2hb) e stampa:
  energie e_N(beta) con errore (blocchi), differenze e_ref - e_N, derivata d delta/d beta = 3 N^3 (e_ref - e_N),
  coefficiente c_N = beta N^3 (e_ref - e_N), e il maggiorante numerico della variazione negativa di delta sulla finestra.
Tutto [N]: Monte Carlo, errori statistici a blocchi; e_ref (N_ref = 8 o 12) sostituisce e_inf.
Uso: .venv/bin/python monotonicity-M/mc/analyze.py > monotonicity-M/mc/out_mc.txt
"""
import os, glob, numpy as np
here = os.path.dirname(os.path.abspath(__file__))

def blockerr(x):
    best = 0.0
    for b in (1, 2, 4, 8, 16):
        n = len(x)//b
        if n < 20: break
        y = x[:n*b].reshape(n, b).mean(1)
        best = max(best, y.std(ddof=1)/np.sqrt(n))
    return best

data = {}
for f in sorted(glob.glob(os.path.join(here, "raw", "e_*_*.txt"))):
    if f.endswith("_b.txt"): continue
    N, beta = os.path.basename(f)[2:-4].split("_")
    try:
        d = np.loadtxt(f, ndmin=2)
        fb = f[:-4] + "_b.txt"          # eventuale completamento con seme diverso (run_mc2.sh): bin uniti
        if os.path.exists(fb):
            d2 = np.loadtxt(fb, ndmin=2)
            if len(d2): d = np.vstack([d, d2])
    except Exception:
        continue
    if len(d) < 40: continue
    d = d[np.isfinite(d).all(1)]
    ea, eb = 1 - d[:, 0], 1 - d[:, 1]
    data[(int(N), float(beta))] = dict(nb=len(d), e=ea.mean(), err=blockerr(ea), eb=eb.mean(), errb=blockerr(eb),
                                       hdr=open(f).readline().strip())

print("== SU(2) Wilson 3D, tori periodici N^3: energia di placchetta e_N = 1 - <(1/2) tr U_p>  [N, Monte Carlo] ==")
print(" codice su2hb.c (solo heat-bath); stimatore (a) integrato sul link; (b) placchetta semplice ogni 16 sweep (controllo)")
print(" errore = massimo dell'errore standard su blocchi di 1, 2, 4, 8, 16 bin")
print(f" {'N':>3} {'beta':>6} {'t=N/beta':>8} {'bin':>5} {'sweep':>10} {'e (a)':>12} {'err':>9} {'e (b)':>12} {'err':>9} {'(a-b)/err':>9}")
for (N, b), v in sorted(data.items()):
    bs = int(v['hdr'].split("bs=")[1].split()[0])
    print(f" {N:3d} {b:6.3f} {N/b:8.3f} {v['nb']:5d} {v['nb']*bs:10d} {v['e']:12.8f} {v['err']:9.2e} {v['eb']:12.8f} {v['errb']:9.2e} {(v['e']-v['eb'])/np.hypot(v['err'], v['errb']):9.2f}")

def ref(b):
    for Nr in (12, 8):
        if (Nr, b) in data: return Nr
    return None

print()
print("== Differenze d = e_ref - e_N (unita' 1e-6);  (M_delta) chiede d >= 0;  d delta/d beta = 3 N^3 d;  c_N = beta N^3 d ==")
print(f" {'N':>3} {'beta':>6} {'t':>6} {'Nref':>4} {'d [1e-6]':>10} {'err':>7} {'d/err':>7} {'ddelta/dbeta':>13} {'err':>9} {'c_N':>8} {'err':>7}")
rows = {}
for (N, b), v in sorted(data.items()):
    if N not in (4, 6): continue
    Nr = ref(b)
    if Nr is None: continue
    r = data[(Nr, b)]
    d, s = r['e'] - v['e'], np.hypot(r['err'], v['err'])
    rows.setdefault(N, []).append((b, d, s))
    print(f" {N:3d} {b:6.3f} {N/b:6.3f} {Nr:4d} {d*1e6:10.2f} {s*1e6:7.2f} {d/s:7.2f} {3*N**3*d:13.5f} {3*N**3*s:9.5f} {b*N**3*d:8.4f} {b*N**3*s:7.4f}")

print()
print("== Variazione di delta(N^3; beta) sulla finestra (regola dei trapezi sui punti misurati) ==")
print(" I = int 3 N^3 (e_ref - e_N) d beta = delta(beta_max) - delta(beta_min);  errore: propagazione lineare (punti indipendenti)")
print(" V2 = maggiorante a 2 sigma della variazione NEGATIVA: int 3 N^3 max(0, -(d - 2 err)) d beta (trapezi sull'inviluppo inferiore)")
for N, L in rows.items():
    L = sorted(L); b = np.array([x[0] for x in L]); d = np.array([x[1] for x in L]); s = np.array([x[2] for x in L])
    if len(b) < 2: continue
    w = np.zeros(len(b)); w[:-1] += np.diff(b)/2; w[1:] += np.diff(b)/2
    I = 3*N**3*(w*d).sum(); sI = 3*N**3*np.sqrt(((w*s)**2).sum())
    low = np.maximum(0, -(d - 2*s)); V2 = 3*N**3*(w*low).sum()
    K2 = max(0.0, (-(b*N**3*(d - 2*s))).max())
    print(f" N = {N}: K_2sigma = max(0, -(c_N - 2 err)) = {K2:.4f};  errore di un passo di CP' con tutti gli interi: 3 K log(N/(N-1)) = {3*K2*np.log(N/(N-1)):.5f}")
    print(f" N = {N}: beta in [{b[0]}, {b[-1]}] (t da {N/b[0]:.2f} a {N/b[-1]:.2f}):  I = {I:+.5f} +- {sI:.5f} ({I/sI:+.1f} sigma);  V2 <= {V2:.5f};  confronto: 1/160 = 0.00625")
