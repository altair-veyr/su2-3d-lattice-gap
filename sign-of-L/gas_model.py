"""[S]/[N] Modello a gas diluito per L(n; beta) = log Z((2n)^2 x n/2) - 1/4 log Z((2n)^3)  (SU(2) 3D Wilson).
Idea: L = log(1 + a_{N_t}) - 1/4 log(1 + a_{4 N_t}),  a_s = sum_{i != 0} (lambda_i/lambda_0)^s  [D, spettrale], N_t = n/2,
e gli stati eccitati della fetta (2n)^2 sono (i) un gas di glueball (estensivo nell'area) e (ii) stati di flusso elettrico (torelon).
  gas:    sum_specie g_s sum_{k nella zona (2n)^2} -log(1 - exp(-N_t w_s(k))),  cosh w = cosh M_s + (2 - cos kx - cos ky)   (bosone libero reticolare)
  flusso: 2 * sum_{ky} exp(-N_t E(ky)),  cosh E = cosh E_F + (1 - cos ky),  E_F(l = 2n) = sigma l sqrt(1 - pi/(3 sigma l^2))  (Nambu-Goto)
Ingressi [N], letti da coverage-map/out4_flux_energies_n{4,6}.txt (masse misurate) e calibrazioni del progetto:
  M_0++(beta): tabella misurata per beta <= 3.7; (6.333/beta)(1 + 0.9/beta) per beta >= 3.7 (m/g^2 = 1.583; controllata a 3.70, 4.14, 4.73)
  beta a sqrt(sigma) = 1.341 (1 + KS/beta), KS = 0.88 dai torelon l = 12 a beta = 3.70, 4.14, 4.73 (Teper: 0.686)
  specie: 0++ (1), 0++* (1.45 M), 2++ doppietto (1.65 M)  [rapporti di Teper hep-lat/9804008, citati a memoria]
Uso: .venv/bin/python sign-of-L/gas_model.py   (legge sign-of-L/l_curves.json; < 1 min, 1 thread)"""
import os, json, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.special import iv

# ---- masse misurate (medie delle fette grandi; coverage-map/out4_flux_energies_n4/n6.txt), [N]
MG_TAB = [(2.072, 3.49), (2.230, 3.297), (2.422, 3.09), (2.659, 2.905), (2.851, 2.79), (2.960, 2.735), (3.080, 2.65), (3.358, 2.50), (3.703, 2.15)]
_mg = PchipInterpolator(*zip(*MG_TAB))
C1 = 0.9
def M_scal(beta): return 6.333 / beta * (1 + C1 / beta)
def M_G(beta, c=1.0):
    beta = np.asarray(beta, float)
    lo = -4 * np.log(iv(2, np.minimum(beta, 2.072)) / iv(1, np.minimum(beta, 2.072)))      # forte accoppiamento sotto la tabella,
    lo = lo * (3.49 / (-4 * np.log(iv(2, 2.072) / iv(1, 2.072))))                          # raccordato al primo punto misurato
    mid = _mg(np.clip(beta, 2.072, 3.703)); hi = M_scal(beta) * (2.15 / M_scal(3.703))
    return c * np.where(beta < 2.072, lo, np.where(beta <= 3.703, mid, hi))
def sig(beta, ks=0.88): return (1.341 * (1 + ks / beta) / beta) ** 2
SPECIES = [(1.0, 1), (1.45, 1), (1.65, 2)]

def kgrid(Ls):
    k = 2 * np.pi * np.arange(Ls) / Ls
    return (1 - np.cos(k))[:, None] + (1 - np.cos(k))[None, :]
def gas(Nt, Ls, M, disp="free", species=SPECIES):
    K = kgrid(Ls); tot = 0.0
    for r, g in species:
        m = r * M
        w = np.arccosh(np.cosh(m) + K) if disp == "free" else (m + 0 * K if disp == "flat" else np.sqrt(m * m + 2 * K))
        tot += g * np.sum(-np.log1p(-np.exp(-Nt * w)))
    return tot
PART = [1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42, 56, 77, 101, 135, 176, 231, 297, 385, 490, 627, 792, 1002, 1255, 1575]
FLUX_EXC = True          # True: torre di Nambu-Goto (N, Ntilde) con molteplicita' p(N) p(Ntilde); False: solo lo stato fondamentale del torelon
def flux(Nt, Ls, s, exc=None):
    """peso dei settori di flusso elettrico (1,0),(0,1) [x2] e (1,1) [approssimato, solo fondamentale] sulla fetta Ls^2, tempo Nt.
    Nambu-Goto, D = 3: E^2 = (s l)^2 + 4 pi s (N + Nt' - 1/12) + (2 pi (N - Nt')/l)^2; moto trasverso: cosh E(k) = cosh E + 1 - cos k."""
    exc = FLUX_EXC if exc is None else exc
    x = s * Ls * Ls
    if x <= np.pi / 3: return np.nan
    k = 2 * np.pi * np.arange(Ls) / Ls; tot = 0.0
    NM = len(PART) if exc else 1
    for N in range(NM):
        for Nb in range(NM):
            E = np.sqrt(x * s + 4 * np.pi * s * (N + Nb - 1 / 12) + (2 * np.pi * (N - Nb) / Ls) ** 2)
            if Nt * E > 40: continue
            tot += PART[N] * PART[Nb] * np.sum(np.exp(-Nt * np.arccosh(np.cosh(E) + 1 - np.cos(k))))
    EF = np.sqrt(x * s - np.pi * s / 3)
    return 2 * tot + np.sum(np.exp(-Nt * np.arccosh(np.cosh(np.sqrt(2) * EF) + 1 - np.cos(k))))
def a_s(Nt, n, beta, c=1.0, ks=0.88, disp="free", fl=True, species=SPECIES):
    """log(1 + a_{Nt}) sulla fetta (2n)^2: gas + flusso"""
    v = gas(Nt, 2 * n, float(M_G(beta, c)), disp, species)
    if fl: v += np.log1p(flux(Nt, 2 * n, sig(beta, ks)))
    return v
def Lmod(n, beta, **kw): return a_s(n // 2, n, beta, **kw) - 0.25 * a_s(2 * n, n, beta, **kw)
def emod(n, beta, **kw): return 2 * a_s(n, n, beta, **kw) - a_s(2 * n, n, beta, **kw)

if __name__ == "__main__":
    dat = json.load(open("sign-of-L/l_curves.json"))
    print("1. VALIDAZIONE [N contro S]: L misurato (piano v2) e modello, nessun parametro aggiustato")
    print("   Ltf = L con la coda beta <= 1 sostituita dal forte accoppiamento (2n)^2 u^(2n) (toglie lo scarto accumulato a beta <= 1)")
    for n in (4, 6):
        rows = dat[str(n)]; b1 = [r for r in rows if abs(r["beta"] - 1.0) < 1e-9][0]
        sc1 = (2 * n) ** 2 * (iv(2, 1.0) / iv(1, 1.0)) ** (2 * n)
        print(f"\n n = {n}  (L(beta=1) misurato {b1['L']:.5f} +- {b1['sL']:.5f}; forte accoppiamento {sc1:.2e})")
        print("   beta   t      L_mis   sig     Ltf   | gas-free +flusso | gas-flat | solo 0++ free |  flusso")
        for r in rows:
            b = r["beta"]
            if b < 1.9 or (n == 6 and b < 2.6): continue
            ltf = r["L"] - b1["L"] + sc1
            print(f"  {b:5.3f} {n/b:6.3f} {r['L']:8.5f} {r['sL']:.5f} {ltf:8.5f} | {Lmod(n,b):8.5f}         | {Lmod(n,b,disp='flat'):8.5f} | {Lmod(n,b,species=[(1,1)],fl=False):8.5f}      | {flux(n//2,2*n,sig(b)):8.5f} | rel: {Lmod(n,b,disp='rel'):8.5f}  M={float(M_G(b)):.3f}")
    # calibrazione di c su n=6, beta in [3.0, 3.75]
    rows = [r for r in dat["6"] if r["beta"] >= 3.0]; b1 = [r for r in dat["6"] if abs(r["beta"] - 1) < 1e-9][0]
    def chi(c, tf):
        return sum(((r["L"] - (b1["L"] if tf else 0) - Lmod(6, r["beta"], c=c)) / 0.0075) ** 2 for r in rows)
    cs = np.linspace(0.85, 1.2, 141)
    for tf in (0, 1):
        ch = [chi(c, tf) for c in cs]; i = int(np.argmin(ch))
        print(f"\n calibrazione su n=6, beta>=3 ({'coda fissata' if tf else 'L grezzo'}): c* = {cs[i]:.4f}  (chi2 correlato, solo indicativo: {ch[i]:.1f} su {len(rows)} punti; c=1: {chi(1.0,tf):.1f})")
        if tf == 0: c6 = cs[i]
        else: c6t = cs[i]
    rows4 = [r for r in dat["4"] if r["beta"] >= 2.0]; b14 = [r for r in dat["4"] if abs(r["beta"] - 1) < 1e-9][0]
    for tf in (0, 1):
        ch = [sum(((r["L"] - (b14["L"] if tf else 0) - Lmod(4, r["beta"], c=c)) / 0.007) ** 2 for r in rows4) for c in cs]; i = int(np.argmin(ch))
        print(f" calibrazione su n=4, beta>=2 ({'coda fissata' if tf else 'L grezzo'}): c* = {cs[i]:.4f}")

    print("\n2. PREVISIONE [S] per n = 8 lungo le 8 semirette di seed-n8/plan_n8.txt  (scritta PRIMA dei dati n = 8)")
    ts = [4/2.6585, 4/2.4216, 4/2.2301, 4/2.0719, 6/3.7032, 6/3.3579, 6/3.0798, 6/2.8507]
    import importlib.util
    spec = importlib.util.spec_from_file_location("lc", "sign-of-L/l_curves.py")
    # L(4), L(6) misurati a t fisso: spline dell'integrale sui nodi
    def Lmeas(n, b):
        rows = [r for r in dat[str(n)] if r["L"] == r["L"]]
        x = np.array([r["beta"] for r in rows]); y = np.array([r["L"] for r in rows]); s = np.array([r["sL"] for r in rows])
        if b > x[-1] + 1e-9: return np.nan, np.nan
        return float(CubicSpline(x, y)(b)), float(np.interp(b, x, s))
    variants = {"centrale: dispersione libera, c da n=6, c1=0.9, ks=0.88": dict(c=c6), "c=1": dict(c=1.0), "c1=0.7 (massa piu' vicina alle misure a beta=4.73)": dict(c=c6, c1=0.7),
                "c1=0.5": dict(c=c6, c1=0.5), "ks=0.686 (Teper)": dict(c=c6, ks=0.686), "ks=1.05": dict(c=c6, ks=1.05), "senza flusso": dict(c=c6, fl=False), "flusso: solo stato fondamentale": dict(c=c6, exc=False),
                "dispersione relativistica w^2=M^2+khat^2": dict(c=c6, disp="rel"), "solo 0++": dict(c=c6, species=[(1, 1)]),
                "[fuori banda] banda piatta": dict(c=c6, disp="flat")}
    def run(n, b, kw):
        global C1
        global FLUX_EXC
        kw = dict(kw); C1 = kw.pop("c1", 0.9); FLUX_EXC = kw.pop("exc", True)
        v = Lmod(n, b, **kw); C1 = 0.9; FLUX_EXC = True
        return v
    print("   Lmod6 = modello a n=6 sullo stesso raggio; 'rapp' = L(6)mis * Lmod8/Lmod6 (stessa variante).  Banda = min/max delle varianti (banda piatta esclusa: a n=6 sovrastima x2.4).")
    print("      t  beta8 |   L(4)mis        L(6)mis      | L8 centrale  banda modello     gas   flusso | L8 'rapp' centrale, banda | estrap. cieca 1/n, 1/n^2 | PREVISIONE L8 (intervallo)")
    pred = []
    for t in sorted(ts):
        b8 = 8 / t
        vals = {k: run(8, b8, kw) for k, kw in variants.items()}
        v6 = {k: run(6, 6 / t, kw) for k, kw in variants.items()}
        inb = [k for k in variants if not k.startswith("[")]
        cen = vals[inb[0]]; lo, hi = min(vals[k] for k in inb), max(vals[k] for k in inb)
        g8 = gas(4, 16, float(M_G(b8, c6))); f8 = flux(4, 16, sig(b8))
        l4, s4 = Lmeas(4, 4 / t); l6, s6 = Lmeas(6, 6 / t)
        if l6 == l6:
            rr = {k: l6 * vals[k] / v6[k] for k in inb}; rc, rlo, rhi = rr[inb[0]], min(rr.values()), max(rr.values())
            e1 = l6 + 0.5 * (l6 - l4); e2 = l6 + (1/64 - 1/36) / (1/36 - 1/16) * (l6 - l4)
            plo, phi = min(lo, rlo), max(hi, rhi)
        else: rc = rlo = rhi = e1 = e2 = float("nan"); plo, phi = lo, hi
        print(f" {t:6.4f} {b8:6.3f} | {l4:7.4f}({s4:.4f}) {l6:7.4f}({s6:.4f}) | {cen:7.4f}  [{lo:.4f}, {hi:.4f}]  {g8:.4f} {f8:.4f} | {rc:7.4f} [{rlo:.4f}, {rhi:.4f}] | {e1:7.4f} {e2:7.4f} | {0.5*(cen+(rc if rc==rc else cen)):.3f}  [{plo:.3f}, {phi:.3f}]")
        pred.append(dict(t=t, beta8=b8, L4=l4, s4=s4, L6=l6, s6=s6, L8_model=cen, model_lo=lo, model_hi=hi, gas=g8, flux=f8, L8_ratio=rc, ratio_lo=rlo, ratio_hi=rhi,
                         blind_1n=e1, blind_1n2=e2, L8_pred=0.5*(cen+(rc if rc==rc else cen)), pred_lo=plo, pred_hi=phi, variants=vals, variants_n6=v6))
    print("\n   dettaglio delle varianti (L8 modello) per raggio, t crescente:")
    for k in variants: print(f"     {k:62s} " + " ".join(f"{p['variants'][k]:7.4f}" for p in pred))
    json.dump(pred, open("sign-of-L/prediction_n8.json", "w"), indent=1)

    print("\n3. ANDAMENTO IN n A t FISSO NEL MODELLO [S] (M e sigma di scaling per beta > 3.7: il limite continuo e' quello del modello)")
    print("   L e il difetto e = 2 log(1+a_n) - log(1+a_2n); 'cont' = formula continua (gas relativistico + flusso NG) con m = 1.583 g^2, sqrt(sigma) = 0.3353 g^2")
    def cont(t, half=True, exc=True):
        # N_t a = (n/2)(4/beta)/g^2 = 2t/g^2 (L) oppure 4t (e); lato 8t/g^2
        tau = 2 * t if half else 4 * t; ell = 8 * t; tot = 0
        j = np.arange(-60, 61); kx, ky = np.meshgrid(2 * np.pi * j / ell, 2 * np.pi * j / ell)
        for r, g in SPECIES:
            m = 1.583 * r; tot += g * np.sum(-np.log1p(-np.exp(-tau * np.sqrt(m * m + kx ** 2 + ky ** 2))))
        s = 0.3353 ** 2; k = 2 * np.pi * j / ell; fl = 0.0
        for N in range(len(PART) if exc else 1):
            for Nb in range(len(PART) if exc else 1):
                E2 = (s * ell) ** 2 + 4 * np.pi * s * (N + Nb - 1 / 12) + (2 * np.pi * (N - Nb) / ell) ** 2
                if tau * np.sqrt(E2) > 40: continue
                fl += 2 * PART[N] * PART[Nb] * np.sum(np.exp(-tau * np.sqrt(E2 + k ** 2)))
        fl += np.sum(np.exp(-tau * np.sqrt(2 * ((s * ell) ** 2 - np.pi * s / 3) + k ** 2)))
        return tot + np.log1p(fl), tot, fl
    for t in (1.5046, 1.6202, 1.7868, 1.9482, 2.1047):
        print(f"  t = {t}:  L_cont = {cont(t)[0]:.4f} (gas {cont(t)[1]:.4f}, flusso {cont(t)[2]:.4f});  con flusso solo fondamentale L_cont = {cont(t,True,False)[0]:.4f};  e_cont = {2*cont(t,False)[0]:.2e}")
        line1 = "     n:     "; line2 = "     L mod: "; line3 = "     e mod: "
        for n in (4, 6, 8, 10, 12, 16, 24, 32, 48, 64):
            b = n / t; line1 += f"{n:9d}"; line2 += f"{Lmod(n,b,c=c6):9.4f}"; line3 += f"{emod(n,b,c=c6):9.1e}"
        print(line1); print(line2); print(line3)

    print("\n4. CONFRONTO CON LA PROVA DI ESTENSIVITA' (mc_extensivity.py): rapporto [d/dbeta log(1+a)(fetta 4x)/4] / [d/dbeta log(1+a)(fetta v2)] nel modello")
    for n, b in ((4, 2.5), (4, 2.75), (6, 3.75)):
        for exc in (True, False):
            FLUX_EXC = exc; h = 0.02
            d1 = (a_s(n // 2, n, b + h, c=c6) - a_s(n // 2, n, b - h, c=c6)) / (2 * h)
            d2 = (a_s(n // 2, 2 * n, b + h, c=c6) - a_s(n // 2, 2 * n, b - h, c=c6)) / (2 * h) / 4
            dg = (a_s(n // 2, n, b + h, c=c6, fl=False) - a_s(n // 2, n, b - h, c=c6, fl=False)) / (2 * h)
            print(f"   n = {n}, beta = {b}: flusso {'NG completo' if exc else 'solo fondamentale'}:  dL/dbeta modello = {d1:.4f} (gas {dg:.4f}),  rapporto 4x/v2 = {d2/d1:.3f}")
    FLUX_EXC = True
