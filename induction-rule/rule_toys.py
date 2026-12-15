"""induction-rule/rule_toys.py -- La regola d'induzione (n, beta) -> (2n, 2beta) sui modelli calcolabili.
 (A) SU(2) 2D esatto: e2(A;beta) = 2 log S_A - log S_2A, S_A = sum_nu (I_nu/I_1)^A, tau = A/beta fisso, raffinamento (A,beta)->(4A,4beta).
     [D] forchetta rigorosa di -log u_nu (Riccati, due lati) -> regola con R esplicito O(1/beta);  [N] forma a un loop kappa = 1/2 e resto O(beta^-2).
 (B) gaussiano massivo 3D a massa fisica fissa: e(n) = 2 th(2n,n) - th(2n,2n)  [N];
 (C) fotone del Villain U(1) 3D (modi non nulli; i settori di flusso dipendono solo da n/beta: contributo 0 alla perdita [D]);
 (D) NO-GO [D + N]: gaussiano locale, positivo per riflessione, con massa fisica m(beta) che scende in una banda intermedia:
     semi sotto soglia, coda UV convergente, ma seme violato nella banda.
 (E) bilancio della banda di mezzo con le soglie dichiarate da Sussman-Alpoge (aritmetica).
Uso: OMP_NUM_THREADS=1 .venv/bin/python -B induction-rule/rule_toys.py > induction-rule/out_rule_toys.txt   (1 thread, < 1 min)
Tutti i numeri sono in virgola mobile (binary64), senza arrotondamento diretto: etichetta [N] anche dove la disuguaglianza e' [D]."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy.special import ive

C_THR = 0.05

# ---------------------------------------------------------------- (A) SU(2) 2D
NUMAX = 400
def neglog_u(beta):                      # -log(I_nu/I_1), nu = 1..NUMAX  (esatto, binary64)
    nu = np.arange(1, NUMAX + 1)
    with np.errstate(divide="ignore"):
        return -(np.log(ive(nu, beta)) - np.log(ive(1, beta)))
def S_exact(A, beta):
    x = neglog_u(beta); x = x[np.isfinite(x)]
    return np.sum(np.exp(-A * x))
def e2(A, beta): return 2 * np.log(S_exact(A, beta)) - np.log(S_exact(2 * A, beta))
def S_cont(tau):
    nu = np.arange(1, 2000); return np.sum(np.exp(-tau * (nu * nu - 1) / 2.0))
def e2_cont(tau): return 2 * np.log(S_cont(tau)) - np.log(S_cont(2 * tau))
def bracket(beta):
    """[D] arsinh((n+1/2)/beta) <= -log r_n <= log((n+1/2+sqrt(beta^2+(n+3/2)^2))/beta),  r_n = I_{n+1}/I_n  (README par. 4.1)."""
    n = np.arange(1, NUMAX)
    lo = np.arcsinh((n + 0.5) / beta); hi = np.log((n + 0.5 + np.sqrt(beta * beta + (n + 1.5) ** 2)) / beta)
    return np.concatenate(([0.0], np.cumsum(lo))), np.concatenate(([0.0], np.cumsum(hi)))
def S_bounds(A, beta):
    lo, hi = bracket(beta)
    q = np.exp(-A * np.arcsinh(1.5 / beta))                      # coda: -log u_nu >= (nu-1) arsinh(3/(2 beta))
    tail = q ** NUMAX / (1 - q)
    return np.sum(np.exp(-A * hi)), np.sum(np.exp(-A * lo)) + tail   # S^- <= S <= S^+
def e2_bounds(A, beta):
    sA = S_bounds(A, beta); s2A = S_bounds(2 * A, beta)
    return 2 * np.log(sA[0]) - np.log(s2A[1]), 2 * np.log(sA[1]) - np.log(s2A[0])

print("(A) SU(2) 2D ESATTO.  e2(A;beta) = 2 log S_A - log S_2A;  raggio tau = A/beta, A = n^2, raffinamento n -> 2n (beta -> 4 beta).")
print("    kappa_2D = 1/2: tau_eff = A/(beta - 1/2).  eps = e2(4A;4beta) - e2(A;beta);  eps_1loop = e_inf(tau_eff(4A,4beta)) - e_inf(tau_eff(A,beta));")
print("    rho = e2 - e_inf(tau_eff)  (resto dopo lo spostamento a un loop);  [e-, e+] = forchetta rigorosa [D] valutata in binary64 [N].")
viol = 0; maxrho = {}
for tau in (0.25, 0.5, 1.0, 2.0):
    einf = e2_cont(tau)
    print(f"  tau = {tau}:  e_inf = {einf:.8f}")
    print("      n     beta        e2          eps        eps_1loop   eps/eps_1l    rho*beta^2     e-          e+        R=e+(4A,4b)-e-(A,b)   R*beta")
    for n in (2, 3, 4, 6, 8, 12, 16, 32, 64):
        A = n * n; beta = A / tau
        e = e2(A, beta); ef = e2(4 * A, 4 * beta); eps = ef - e
        e1 = e2_cont(4 * A / (4 * beta - 0.5)) - e2_cont(A / (beta - 0.5)) if beta > 0.6 else float("nan")
        rho = e - e2_cont(A / (beta - 0.5)) if beta > 0.6 else float("nan")
        lo, hi = e2_bounds(A, beta); lof, hif = e2_bounds(4 * A, 4 * beta); R = hif - lo
        ok = (lo <= e + 1e-12) and (e <= hi + 1e-12) and (eps <= R + 1e-12)
        viol += (not ok)
        if beta >= 8: maxrho[tau] = max(maxrho.get(tau, 0), abs(rho) * beta ** 2)
        print(f"   {n:4d} {beta:9.2f}  {e:.8f}  {eps:+.3e}  {e1:+.3e}   {eps/e1 if e1==e1 and e1!=0 else float('nan'):8.4f}   {rho*beta**2:+10.5f}   {lo:.6f}  {hi:.6f}     {R:+.3e}        {R*beta:8.4f}   {'ok' if ok else 'VIOLAZIONE'}")
print(f"    violazioni della forchetta / della regola eps <= R: {viol};   max |rho| beta^2 per beta >= 8: " + ", ".join(f"tau={k}: {v:.4f}" for k, v in maxrho.items()))
print("    Regola migliorata (raggio spostato): e2(4A; 4beta - 3/2) contro e2(A; beta)  [stesso tau_eff con kappa = 1/2]")
for tau in (0.5, 1.0, 2.0):
    row = []
    for n in (3, 4, 6, 8, 16, 32):
        A = n * n; beta = A / tau + 0.5
        d = e2(4 * A, 4 * beta - 1.5) - e2(A, beta); row.append(f"n={n}: {d:+.2e} (x beta^2 = {d*beta**2:+.3f})")
    print(f"      tau_eff = {tau}: " + "  ".join(row))

# ---------------------------------------------------------------- (B), (C) gaussiani
def khat2(L): return 4 * np.sin(np.pi * np.arange(L) / L) ** 2
def thermal(Ls, Nt, m):
    e = (khat2(Ls)[:, None] + khat2(Ls)[None, :] + m * m).ravel()
    if m == 0: e = e[1:]
    w = 2 * np.arcsinh(np.sqrt(e) / 2)
    return -np.sum(np.log1p(-np.exp(-Nt * w)))
def e_gauss(n, m): return 2 * thermal(2 * n, n, m) - thermal(2 * n, 2 * n, m)
def e_gauss_cont(M, J=60):               # limite continuo: lato spaziale 2 (unita' n), tempo 1 e 2, massa M (unita' 1/n)
    j = np.arange(-J, J + 1); kx, ky = np.meshgrid(np.pi * j, np.pi * j); E = np.sqrt(M * M + kx ** 2 + ky ** 2)
    return -2 * np.sum(np.log1p(-np.exp(-E))) + np.sum(np.log1p(-np.exp(-2 * E)))

print("\n(B) GAUSSIANO MASSIVO 3D, massa fisica fissa: a m = M/n  [N].  eps_j = e(2n) - e(n)")
for M in (2.0, 4.0, 8.0):
    ec = e_gauss_cont(M); prev = None; row = []; pos = 0
    for n in (2, 4, 8, 16, 32, 64, 128):
        e = e_gauss(n, M / n)
        if prev is not None:
            row.append(f"{n//2}->{n}: {e-prev:+.2e} (x n^2/4 = {(e-prev)*(n/2)**2:+.3f})"); pos += (e > prev)
        prev = e
    print(f"   M = {M}: e_cont = {ec:.6e}, e(128) = {prev:.6e};  " + "  ".join(row) + f";  passi con eps > 0: {pos}")

print("\n(C) FOTONE DEL VILLAIN U(1) 3D (modi non nulli, senza massa): dipende solo da n  [N];  flusso/olonomie: solo da n/beta [D] -> perdita 0")
prev = None; row = []; pos = 0
for n in (2, 4, 8, 16, 32, 64, 128):
    e = e_gauss(n, 0.0)
    if prev is not None: row.append(f"{n//2}->{n}: {e-prev:+.2e}"); pos += (e > prev)
    prev = e
print(f"   e_SB(128) = {prev:.6f} (>> 0.05: il seme non c'e' mai, come deve essere per una teoria senza gap a t fisso);  " + "  ".join(row) + f";  passi con eps > 0: {pos}")

# ---------------------------------------------------------------- (D) no-go
print("\n(D) NO-GO [D + N]: gaussiano con massa fisica dipendente dal cutoff, M_j = M0 * [1 - d * bump(j)], bump = 1 su J1 < j < J0.")
print("    Precisione Delta + (M_j/n_j)^2 su n_j = 4*2^j: locale, a primi vicini, ferromagnetico (positivo per riflessione), e >= 0, raddoppio a beta fisso valido.")
M0, d, J1, J0 = 8.0, 0.75, 2, 5
def Mj(j): return M0 if (j <= J1 or j >= J0) else M0 * (1 - d)
ys = []
for j in range(0, 6):
    n = 4 * 2 ** j; y = e_gauss(n, Mj(j) / n); ys.append(y)
    zona = "semi (certificabili)" if j <= J1 else ("coda UV (controllo RG)" if j >= J0 else "BANDA DI MEZZO")
    print(f"      j = {j}  n = {n:4d}  M_j = {Mj(j):5.2f}   e = {y:.6e}   {'<' if y < C_THR else '>'} {C_THR}   {zona}")
print(f"    semi tutti < {C_THR}: {all(y < C_THR for y in ys[:J1+1])};  coda < {C_THR}: {ys[-1] < C_THR};  banda di mezzo sopra soglia: {all(y > C_THR for y in ys[J1+1:J0])}")
print("    => nessun insieme di strumenti soddisfatto da questo modello (RP, scacchiera, norme di traccia, convessita' con il fattore beta^r di continuum-hplus par. 3)")
print("       puo' dedurre il seme nella banda da semi finiti + controllo asintotico. La regola e' dinamica (usa che l'azione e' la stessa a ogni beta).")

# ---------------------------------------------------------------- (E) bilancio
print("\n(E) BILANCIO DELLA BANDA DI MEZZO (aritmetica).  Soglia SA: lato del cubo > 10^(1.42e11) siti (YM3_II.tex, Teor. C-361-5(7), r. 26250).")
J = 1.42e11 * np.log2(10.0)
print(f"    raddoppi da n ~ 8 alla soglia: J ~ {J:.3e}")
print(f"    perdita costante per passo ammessa con margine 0.01: eps < {0.01/J:.2e}")
print(f"    perdite ~ c/j (controesempio di continuum-hplus): somma = c * (ln J + 0.577) = {np.log(J)+0.5772:.1f} c  -> c < {0.01/(np.log(J)+0.5772):.2e}")
print(f"    perdite geometriche eps_j = eps_0 2^-j (strada B, C g^2): somma <= 2 eps_0, indipendente da J;  eps_j = eps_0 4^-j (raggio spostato): 4/3 eps_0")
print("    margini dei semi n = 6 (seed-v2-analysis/out_final.txt, U(L+3sigma+q), [N] non certificato) e deriva attesa e_cont (sign-of-L/out_gas_model.txt, [S]):")
for t, U, ec in ((1.6202, 0.040504, 1.68e-3), (1.7868, 0.014031, 3.58e-4), (1.9482, 0.007225, 9.54e-5), (2.1047, 0.003849, 3.21e-5)):
    print(f"      t = {t}:  margine c - U = {C_THR-U:.4f};  deriva attesa <= e_cont = {ec:.2e};  scorta = margine/deriva = {(C_THR-U)/ec:8.0f}x")
print("    lettura come tolleranza sulla scala [S]: e_cont ~ t^-Lambda localmente; la regola equivale a beta_eff/beta <= scorta^(1/Lambda) su tutta la banda")
T = [(1.5046, 5.05e-3), (1.6202, 1.68e-3), (1.7868, 3.58e-4), (1.9482, 9.54e-5), (2.1047, 3.21e-5)]
for i, (t, U) in enumerate(((1.6202, 0.040504), (1.7868, 0.014031), (1.9482, 0.007225), (2.1047, 0.003849)), start=1):
    lam = np.log(T[i - 1][1] / T[i][1]) / np.log(T[i][0] / T[i - 1][0]); slack = (C_THR - U) / T[i][1]
    print(f"      t = {t}:  Lambda ~ {lam:5.1f};  fattore di scala tollerato = {slack**(1/lam):.3f};  spostamento a un loop al nodo n = 6: 1/(1 - kappa_1/beta) = {1/(1-0.6334*t/6):.3f};  al nodo n = 12: {1/(1-0.6334*t/12):.3f}")
print("    soglie della trappola (Lean step_005): e(n;beta) <= 0.05 => e(2n;beta) <= 0.0271906;  perdita ammessa nel passo beta -> 2 beta a reticolo fisso: 0.05 - 0.0271906 = 0.0228094 per passo, NON sommata")
