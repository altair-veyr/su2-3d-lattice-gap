"""Spettro del Jacobiano esatto di un passo MK in coordinate L_n = -log c_n (n = 1..N), lungo il debole accoppiamento.
Previsione (Teorema A + cambio di scala, sezione 1 del README): autovalori -> 2, 1/2, 1/8, 1/32, ... = 2^{3-2p}, p = 1,2,3,...
(p=1: modo rilevante, l'accoppiamento; p>=2: irrilevanti). In coordinate standardizzate (u = k sqrt(2s)) gli stessi modi
hanno 8^{1-p} = 1, 1/8, 1/64, ...  Controllo: step_exact coincide con hier.step."""
import numpy as np
from common import *
lines=[]
def P(s): print(s); lines.append(s)
# controllo di coerenza con hier.step
for b in [4.0, 50.0]:
    c = wilson_c(b); a = step(c); e,_,_ = step_exact(c)
    m = a > 1e-10
    P(f"# controllo beta={b}: max rel |step_exact - hier.step| (dove c'>1e-10; sotto, la griglia di hier.step ha solo errore assoluto ~1e-16) = {np.max(np.abs(e[m]/a[m]-1)):.2e}")
P("# famiglia beta N | primi 7 autovalori (per modulo) del Jacobiano in L")
for fam, cf in [("Wilson", wilson_c), ("Villain", villain_c)]:
    for b in [12.5, 25.0, 50.0, 100.0, 200.0, 400.0, 800.0, 1600.0]:
        N = int(12*np.sqrt(b))+40
        c = cf(b, N)
        J,_ = jacobian_L(c)
        ev = np.linalg.eigvals(J)
        ev = ev[np.argsort(-np.abs(ev))]
        s = " ".join(f"{x.real:+.5f}" + (f"{x.imag:+.1e}i" if abs(x.imag)>1e-9 else "") for x in ev[:7])
        P(f"{fam:7s} {b:7.1f} {N:4d} | {s}")
P("# previsione asintotica: +2 +0.5 +0.125 +0.03125 +0.0078125 ...")
# lungo una traiettoria (beta=1600, 7 passi): autovalori dei Jacobiani successivi
P("# lungo la traiettoria Wilson da beta=1600 (passi k=0..7, beta_eff ~ 1600/2^k)")
N = int(12*np.sqrt(1600))+40
c = wilson_c(1600.0, N)
for k in range(8):
    J, cn = jacobian_L(c)
    ev = np.linalg.eigvals(J); ev = ev[np.argsort(-np.abs(ev))]
    P(f"k={k} N={len(c)-1} c1={c[1]:.5f} | " + " ".join(f"{x.real:+.5f}" for x in ev[:5]))
    Nk = int(np.max(np.nonzero(cn > 1e-200)[0]))   # ritaglio: niente coefficienti sotto 1e-200 (evita artefatti di underflow)
    c = cn[:Nk+1]
open('out/jacobian_spectrum.txt','w').write("\n".join(lines)+"\n")
