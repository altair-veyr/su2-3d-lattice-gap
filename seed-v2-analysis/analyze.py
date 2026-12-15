"""[N] Analisi del "piano v2" (seme a taglia fisica fissa).  Numerico, non rivisto.
Uso (dalla radice del progetto, <= 3 thread):
   .venv/bin/python seed-v2-analysis/analyze.py DATADIR [--jobs FILE] [--chains-L 71,72,73,74]
                                               [--chains-direct 61,62,63,64] [--legacy] [--list-missing]
DATADIR = copia di osare-astra-6/out/ (file fx_*.jsonl + logs/<nome>.done).  Un lavoro e' COMPLETO solo se
esiste logs/<nome>.done E il file ha il numero di blocchi previsto dal lavoro.  --legacy: nessuna lista lavori e
nessun .done (dati vecchi, p.es. coverage-map/data/out_flux, catene 1-4): si usano tutti i file trovati.
Formule: quelle di osare-astra-6/measure.py (spline cubica not-a-knot con F(0)=0, errore |trapezi - spline|, tetto
U(L) = 2 log(1+cap(L)^2)); errori statistici: blocchi, 4 catene, massimo su fusione x1,x2,x4.
Verdetto (soglie 0,05 e 0,0758; 3 sigma):  e_su = e + 3 sigma + |quad|,  e_giu = e - 3 sigma - |quad|  (diretto);
via L: e <= U(max(L + 3 sigma + |quad|, 0))  (U arrotondato per eccesso a 1e-6)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import argparse, json, re, sys, collections
from math import expm1, log1p, ceil, exp
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline

T1, T2, NSIG = 0.05, 0.0758, 3.0
# beta del piano: (n, [(l_m, beta)]) da osare-astra-6/measure.py
TARGETS = {4: [(8, 2.6585), (9, 2.4216), (10, 2.2301), (11, 2.0719)],
           6: [(8, 3.7032), (9, 3.3579), (10, 3.0798), (11, 2.8507)]}
def ell_m(n, beta): return 3.972 * n / beta * (1 + 0.9 / beta)
def up(x): return ceil(x * 1e6 - 1e-9) / 1e6          # arrotondamento per eccesso a 1e-6
def cap(L):                                            # come measure.py
    a = expm1(4 * L / 3)
    for _ in range(8): a = min(a, expm1(L + log1p(a ** 4) / 4))
    return a
def Ubound(L): return 2 * log1p(cap(max(L, 0.0)) ** 2)

# ---------------------------------------------------------------- lavori e dati
NAME = re.compile(r"fx_(\d+)x(\d+)x(\d+)_b([\d.]+)_c(\d+)\.jsonl$")
class Job:
    def __init__(s, name, beta, Lx, Ly, Lt, chain, blocks, B):
        s.name, s.beta, s.geom, s.chain, s.blocks, s.B = name, beta, (Lx, Ly, Lt), chain, blocks, B
        s.file = f"fx_{Lx}x{Ly}x{Lt}_b{beta:.4f}_c{chain}.jsonl"
        s.status, s.p, s.note = "missing", None, ""
def parse_jobs(path):
    jobs = []
    for line in Path(path).read_text().splitlines():
        if not line.strip(): continue
        name, cmd = line.split("|"); t = cmd.split()
        jobs.append(Job(name, float(t[2]), int(t[3]), int(t[4]), int(t[5]), int(t[6]), int(t[7]), int(t[8])))
    return jobs
def discover(d):
    jobs = []
    for f in sorted(Path(d).glob("fx_*.jsonl")):
        m = NAME.match(f.name)
        if m: jobs.append(Job(f.stem, float(m[4]), int(m[1]), int(m[2]), int(m[3]), int(m[5]), None, None))
    return jobs
def load(job, d, legacy):
    f = Path(d) / job.file
    done = legacy or (Path(d) / "logs" / (job.name + ".done")).exists()
    if not done:
        job.status = "in corso" if f.exists() else "mancante"; return
    if not f.exists(): job.status, job.note = "ANOMALIA", ".done senza file"; return
    rows = []
    for line in f.read_text().splitlines():
        try: rows.append(json.loads(line))
        except Exception: job.status, job.note = "ANOMALIA", "riga JSON illeggibile (file troncato?)"; return
    blks = [r["blk"] for r in rows]
    bad = (len(set(blks)) != len(blks) or
           any(abs(r["beta"] - job.beta) > 1e-6 or (r["Lx"], r["Ly"], r["Lt"]) != job.geom for r in rows) or
           (job.blocks is not None and (len(rows) != job.blocks or sorted(blks) != list(range(job.blocks)))) or
           (job.B is not None and any(r["B"] != job.B for r in rows)) or not rows)
    if bad: job.status, job.note = "ANOMALIA", f"{len(rows)} blocchi (attesi {job.blocks}) o intestazioni incoerenti"; return
    job.status = "completo"; job.p = np.array([r["p"] for r in sorted(rows, key=lambda r: r["blk"])])

def node(jobs_at_beta, nch):
    """(media, errore) su 4 catene o None se incompleto."""
    if len(jobs_at_beta) != nch or any(j.status != "completo" for j in jobs_at_beta): return None
    c = [j.p for j in jobs_at_beta]
    if len(set(map(len, c))) != 1: return None
    err = []
    for m in (1, 2, 4):
        z = np.concatenate([x[: len(x) // m * m].reshape(-1, m).mean(1) for x in c])
        if len(z) >= 4: err.append(z.std(ddof=1) / np.sqrt(len(z)))
    return float(np.mean(c)), max(err)

def collect(jobs, geom, chains):
    """{beta: [jobs]} per una geometria e un insieme di catene."""
    d = collections.defaultdict(list)
    for j in jobs:
        if j.geom == geom and j.chain in chains: d[round(j.beta, 4)].append(j)
    return d

# ---------------------------------------------------------------- integrazione termodinamica
def integrator(short, cube, k, nch):
    """short, cube = {beta: [jobs]}. Restituisce (at, info). at(b) -> (val, sigma, trap-val, diff_meta_nodi|None)."""
    common = sorted(set(short) & set(cube))
    miss = [b for b in sorted(set(short) | set(cube)) if b not in common]
    stat, nodes = {}, []
    for b in common:
        s1, s2 = node(short[b], nch), node(cube[b], nch)
        if s1 and s2: stat[b] = (s1, s2)
        else: break                      # prefisso contiguo di nodi completi
    xs = [b for b in common if b in stat]
    complete = len(xs) == len(common) and not miss and len(common) > 0
    info = dict(nodes=len(common), ok=len(xs), complete=complete, xmax=xs[-1] if xs else 0.0)
    if len(xs) < 3: return None, info
    x = np.array([0.0] + xs)
    g = np.array([0.0] + [k * (stat[b][0][0] - stat[b][1][0]) for b in xs])
    se = np.array([0.0] + [k * np.hypot(stat[b][0][1], stat[b][1][1]) for b in xs])
    def quad_at(x, g, se, b):
        sp = CubicSpline(x, np.eye(len(x)))
        w = sp.integrate(0, b)
        trap = np.trapezoid(np.interp(np.r_[x[x < b], b], x, g), np.r_[x[x < b], b])
        return w @ g, np.linalg.norm(w * se), trap - w @ g
    def at(b):
        if not (x[0] < b <= x[-1] + 1e-12): return None
        v, s, q = quad_at(x, g, se, b)
        half = None
        x2 = x[::2]
        if len(x) % 2 == 1 and b <= x2[-1] + 1e-12:       # griglia dimezzata (stessi dati, nodi alterni)
            half = quad_at(x2, g[::2], se[::2], b)[0] - v
        return v, s, q, half
    return at, info

# ---------------------------------------------------------------- analisi
def verdict_route(kind, val, sig, q):
    if kind == "L":
        u = up(Ubound(val + NSIG * sig + abs(q))); lo = None
    else:
        u = up(val + NSIG * sig + abs(q)); lo = val - NSIG * sig - abs(q)
    return u, lo
def label(u, lo):
    if u < T1: return "e < 0,05 deciso a 3σ"
    if u < T2: return "e < 0,0758 deciso"
    if lo is not None and lo > T2: return "e > soglia (0,0758)"
    if lo is not None and lo > T1: return "e > soglia (0,05)"
    return "indeciso"

def Lat(jobs, n, chL):
    m = 2 * n
    return integrator(collect(jobs, (m, m, n // 2), chL), collect(jobs, (m, m, m), chL), 6 * n ** 3, len(chL))

def compare_rays(a, pred, jobs8, chL, partial8):
    """Confronto a t fisso: L(4), L(6) misurati (dati v2), L(8) misurato (questi dati) e previsto (pre-registrato)."""
    import hashlib
    sha = hashlib.sha256(Path(a.prediction).read_bytes()).hexdigest()
    print(f"\nCONFRONTO A t FISSO  (previsione pre-registrata {a.prediction}, sha256 {sha[:8]}…{'  OK' if sha.startswith('ac6ae5fb') else '  ATTENZIONE: diverso da ac6ae5fb…'})")
    v2 = parse_jobs(a.v2jobs)
    for j in v2: load(j, a.v2data, False)
    v2part = any(j.status != "completo" for j in v2)
    A = {n: Lat(v2, n, chL) for n in (4, 6)}; A8 = Lat(jobs8, 8, chL)
    print(f"L(4), L(6): dati v2 in {a.v2data}" + ("  [PARZIALE: lavori v2 mancanti]" if v2part else "  (completi)"))
    print(f"{'t':>7} | {'L(4)':>8} {'σ':>7} | {'L(6)':>8} {'σ':>7} | {'L(8) mis':>9} {'σ':>7} {'U(L8)':>8} {'U(+3σ+q)':>9} | {'L(8) prev':>9} {'banda':>15} | dentro | L8-(L6-0,015)")
    ev, viol, rob, miss6 = [], [], [], []
    def get(R, b):
        at, info = R
        r = at(b) if at else None
        return (r[0], r[1], r[2]) if r else None, info
    for r in sorted(pred, key=lambda r: r["t"]):
        t = r["t"]; l4, _ = get(A[4], 4 / t); l6, _ = get(A[6], 6 / t); l8, i8 = get(A8, 8 / t)
        f = lambda x, k: f"{x[k]:>8.5f}" if x else f"{'n/d':>8}"
        fl = "" if i8["complete"] else " [PARZ]"
        if l8:
            u0 = up(Ubound(l8[0])); u3 = up(Ubound(l8[0] + NSIG * l8[1] + abs(l8[2])))
            inb = "sì" if r["pred_lo"] <= l8[0] <= r["pred_hi"] else "NO"
        else: u0 = u3 = None; inb = "-"
        crit = ""
        if t <= 1.8:
            if l6 and l8:
                d = l8[0] - (l6[0] - 0.015); crit = f"{d:+.5f}"
                (viol if d <= 0 else ev).append(t)
                if l8[0] + NSIG * np.hypot(l8[1], l6[1]) <= l6[0] - 0.015: rob.append(t)
            else: miss6.append(t); crit = "n/d"
        print(f"{t:>7.4f} | {f(l4,0)} {f(l4,1)[1:] if l4 else '':>7} | {f(l6,0)} {f(l6,1)[1:] if l6 else '':>7} | {f(l8,0)+fl:>9} {f(l8,1)[1:] if l8 else '':>7} "
              f"{(f'{u0:>8.5f}' if u0 is not None else f'{chr(110)+chr(47)+chr(100):>8}')} {(f'{u3:>9.6f}' if u3 is not None else f'{chr(110)+chr(47)+chr(100):>9}')} | "
              f"{r['L8_pred']:>9.5f} [{r['pred_lo']:.4f},{r['pred_hi']:.4f}] | {inb:>6} | {crit}")
    print("\nCRITERIO DI FALSIFICAZIONE (sign-of-L): modello falsificato se L(8) <= L(6) - 0,015 per tutti i t <= 1,8 (valori centrali).")
    tot = sorted(set(viol + ev + miss6))
    if ev: res = f"NON falsificato: a t={', '.join(f'{x:.4f}' for x in ev)} L(8) > L(6)-0,015"
    elif viol and not miss6: res = "FALSIFICATO (tutti i raggi t<=1,8 soddisfano L(8) <= L(6)-0,015)"
    elif viol: res = ("FALSIFICATO sui raggi valutabili (t=" + ", ".join(f'{x:.4f}' for x in viol) + f"); manca L(6) o L(8) a t={', '.join(f'{x:.4f}' for x in miss6)}: il criterio letterale 'tutti' non e' valutabile su quei raggi")
    else: res = "non valutabile (nessun raggio t<=1,8 con L(6) e L(8))"
    if partial8 or (v2part and True): res = "PARZIALE: " + res
    print("  " + res)
    print(f"  robusto a 3σ (L8+3σ <= L6-0,015, σ combinata) a t = {[round(x,4) for x in rob]}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("datadir"); ap.add_argument("--jobs", default="osare-astra-6/jobs_v2_combined.txt")
    ap.add_argument("--chains-L", default="71,72,73,74"); ap.add_argument("--chains-direct", default="61,62,63,64")
    ap.add_argument("--legacy", action="store_true"); ap.add_argument("--list-missing", action="store_true")
    ap.add_argument("--prediction", default="", help="prediction_n8.json: aggiunge n=8 (beta=8/t) e il confronto a t fisso")
    ap.add_argument("--v2data", default="seed-v2-analysis/data_final"); ap.add_argument("--v2jobs", default="osare-astra-6/jobs_v2_combined.txt")
    ap.add_argument("--betas", default="", help="n:beta,... (target aggiuntivi o sostitutivi, solo per prove)")
    a = ap.parse_args()
    chL = tuple(int(c) for c in a.chains_L.split(",")); chD = tuple(int(c) for c in a.chains_direct.split(","))
    jobs = discover(a.datadir) if a.legacy else parse_jobs(a.jobs)
    for j in jobs: load(j, a.datadir, a.legacy)
    cnt = collections.Counter(j.status for j in jobs)
    print(f"DATI: {a.datadir}   lavori in lista: {len(jobs)}   " + "  ".join(f"{k}: {v}" for k, v in sorted(cnt.items())))
    notdone = [j for j in jobs if j.status != "completo"]
    anomal = [j for j in jobs if j.status == "ANOMALIA"]
    for j in anomal: print(f"  ANOMALIA {j.name}: {j.note}")
    if notdone:
        grp = collections.Counter((j.geom, j.chain, j.status) for j in notdone)
        print("LAVORI NON COMPLETI per (geometria, catena, stato):")
        for (g, c, s), v in sorted(grp.items()): print(f"   {g[0]}x{g[1]}x{g[2]} c{c} {s}: {v}")
        names = [j.name for j in notdone]
        if a.list_missing or len(names) <= 40: print("  elenco: " + " ".join(names))
        else: print(f"  (primi 10 di {len(names)}: " + " ".join(names[:10]) + " ...; --list-missing per tutti)")
    tg = {n: list(v) for n, v in TARGETS.items()}
    if a.betas:
        tg = collections.defaultdict(list)
        for it in a.betas.split(","):
            n, b = it.split(":"); tg[int(n)].append((round(ell_m(int(n), float(b)), 1), float(b)))
    pred = None
    if a.prediction:
        pred = json.loads(Path(a.prediction).read_text())
        tg[8] = [(round(ell_m(8, 8 / r["t"]), 1), 8 / r["t"]) for r in pred]
        tg[8].sort(key=lambda x: -x[1])
    anyincomplete = bool(notdone)
    print(f"\nVERDETTI (soglie {T1} e {T2}; {NSIG:.0f}σ + |trapezi-spline|; numerico, non rivisto)")
    hdr = f"{'n':>2} {'l_m':>5} {'beta':>7} | {'L':>9} {'σ_L':>7} {'quad':>8} {'U(L+3σ+q)':>10} | {'e dir':>9} {'σ_e':>7} {'quad':>8} {'e+3σ+q':>8} {'e-3σ-q':>8} | {'dimez.nodi':>10} | verdetto"
    print(hdr)
    summary = []
    for n in sorted(tg):
        m = 2 * n
        if not any(j.geom == (m, m, n // 2) for j in jobs): continue     # n non presente nella lista lavori
        routes = {}
        sL, cL = collect(jobs, (m, m, n // 2), chL), collect(jobs, (m, m, m), chL)
        if sL: routes["L"] = (integrator(sL, cL, 6 * n ** 3, len(chL)), (sL, cL))
        sD, cD = collect(jobs, (m, n, m), chD), collect(jobs, (m, m, m), chD)
        if sD: routes["D"] = (integrator(sD, cD, 24 * n ** 3, len(chD)), (sD, cD))
        rinfo = {r: v[0][1] for r, v in routes.items()}
        for r, i in rinfo.items():
            print(f"  n={n} via {'L' if r=='L' else 'diretta'}: nodi {i['ok']}/{i['nodes']} completi (prefisso contiguo), "
                  f"{'COMPLETA' if i['complete'] else 'INCOMPLETA: fino a beta=%.4f' % i['xmax']}")
        if not routes: print(f"  n={n}: nessun dato"); continue
        for lm, b in tg[n]:
            row, ups, los, parts = [f"{n:>2} {lm:>5} {b:>7.4f} |"], [], [], []
            full = True
            for r in ("L", "D"):
                if r not in routes:
                    if r == "L": row.append(f"{'-':>9} {'-':>7} {'-':>8} {'-':>10} |")
                    else: row.append(f"{'-':>9} {'-':>7} {'-':>8} {'-':>8} {'-':>8} |")
                    continue
                at, info = routes[r][0]
                res = at(b) if at else None
                if res is None:
                    full = False
                    row.append(f"{'n/d':>9} {'':>7} {'':>8} {'':>10} |" if r == "L" else f"{'n/d':>9} {'':>7} {'':>8} {'':>8} {'':>8} |")
                    parts.append(f"{'L' if r=='L' else 'dir'}: parziale"); continue
                v, s, q, hf = res
                u, lo = verdict_route(r, v, s, q)
                if not info["complete"]: full = False
                if r == "L":
                    row.append(f"{v:>9.5f} {s:>7.5f} {q:>8.5f} {u:>10.6f} |")
                    ups.append(u); parts.append("L: " + label(u, None) + ("" if info["complete"] else " [PARZ]")); half = hf
                else:
                    row.append(f"{v:>9.5f} {s:>7.5f} {q:>8.5f} {u:>8.5f} {lo:>8.5f} |")
                    ups.append(u); los.append(lo); parts.append("dir: " + label(u, lo) + ("" if info["complete"] else " [PARZ]"))
                    half = hf if half is None else half
            hf = locals().get("half");
            row.append(f"{hf:>10.5f} |" if hf is not None else f"{'-':>10} |")
            if not ups: final = "parziale (nessun dato utile)"
            else:
                U, LO = min(ups), (max(los) if los else None)
                if LO is not None and LO > U: final = "INCONSISTENTE (limite inf. > limite sup.)"
                else: final = label(U, LO)
                if not full or anyincomplete: final = "PARZIALE: " + final
            print(" ".join(row), final)
            print("      " + "; ".join(parts))
            summary.append((n, lm, final))
    print("\nRIEPILOGO")
    for n, lm, f in summary: print(f"  n={n} l_m={lm}: {f}")
    if anyincomplete: print("\nESITO GLOBALE: PARZIALE (mancano lavori: nessun verdetto vale come definitivo)")
    else: print("\nESITO GLOBALE: dati completi")
    if pred is not None: compare_rays(a, pred, jobs, chL, anyincomplete)
if __name__ == "__main__": main()
