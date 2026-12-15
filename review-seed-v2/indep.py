"""[N] Referee indipendente del piano v2 (review-seed-v2).  Numerico, non rivisto da altri.
Riscritto da zero (non importa seed-v2-analysis/analyze.py): lettura dati, diagnostica statistica, quadrature
alternative, errori alternativi (bootstrap a blocchi, bootstrap e jackknife per catene, rebinning fino a x16),
verdetti ricalcolati, coerenza L/diretta a n = 4, andamento in n a t fisso (strada B).
Uso (dalla radice del progetto, 1 thread):  .venv/bin/python review-seed-v2/indep.py > review-seed-v2/indep.txt
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import json, collections
from math import log, log1p, expm1, exp, ceil, sqrt
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator, Akima1DInterpolator
from scipy.optimize import brentq
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "seed-v2-analysis" / "data_final"
JOBS = ROOT / "osare-astra-6" / "jobs_v2_combined.txt"
T1, T2 = 0.05, 0.0758
TARGETS = {4: [(8, 2.6585), (9, 2.4216), (10, 2.2301), (11, 2.0719)],
           6: [(8, 3.7032), (9, 3.3579), (10, 3.0798), (11, 2.8507)]}
def ell_m(n, b): return 3.972 * n / b * (1 + 0.9 / b)
def up6(x): return ceil(x * 1e6 - 1e-9) / 1e6
rng = np.random.default_rng(20261214)

# ------------------------------------------------------------------ 1. lettura e controlli di integrita'
def load():
    J = {}
    bad = []
    for line in JOBS.read_text().splitlines():
        if not line.strip(): continue
        name, cmd = line.split("|"); t = cmd.split()
        beta = float(t[2]); Lx, Ly, Lt, ch, nb, B, therm, nor, k = map(int, t[3:12])
        f = D / f"fx_{Lx}x{Ly}x{Lt}_b{beta:.4f}_c{ch}.jsonl"
        rows = [json.loads(l) for l in f.read_text().splitlines() if l.strip()]
        ok = ((D / "logs" / f"{name}.done").exists() and len(rows) == nb and
              [r["blk"] for r in rows] == list(range(nb)) and all(r["B"] == B for r in rows) and
              all(abs(r["beta"] - beta) < 1e-6 and (r["Lx"], r["Ly"], r["Lt"]) == (Lx, Ly, Lt) for r in rows) and
              therm == 2000 and nor == 1 and k == 0)
        seeds = {r["seed"] for r in rows}
        p = np.array([r["p"] for r in rows]); po = np.array([r["po"] for r in rows])
        if not ok or len(seeds) != 1: bad.append(name)
        J[(Lx, Ly, Lt, round(beta, 4), ch)] = dict(p=p, po=po, B=B, nb=nb, seed=seeds.pop(), name=name)
    return J, bad

J, bad = load()
print("=" * 100)
print("1. INTEGRITA' DEI DATI")
print(f"lavori: {len(J)}   non conformi (blocchi, B, beta, geometria, .done, therm=2000, nor=1, seme unico): {len(bad)} {bad[:5]}")
allseeds = [v["seed"] for v in J.values()]
print(f"semi distinti: {len(set(allseeds))} su {len(allseeds)}")
dpo = max(np.max(np.abs(v["p"] - v["po"].mean(1))) for v in J.values())
print(f"max |p - media(po)| su tutti i blocchi: {dpo:.2e}  (p = media sui 3 orientamenti, come richiesto da d log Z/d beta)")
# convenzione: a beta piccolo <P> = I2/I1 ~ beta/4
from scipy.special import iv
v = J[(12, 12, 12, 0.125, 71)]["p"].mean()
print(f"controllo convenzione: <P>(beta=0.125, 12^3) = {v:.6f}  vs I2/I1(0.125) = {iv(2,0.125)/iv(1,0.125):.6f} (accoppiamento forte, volume infinito)")
tot_sw = sum(v["nb"] * v["B"] for v in J.values())
print(f"sweep di misura totali: {tot_sw:.3e}")

# ------------------------------------------------------------------ 2. diagnostica per lavoro
def binned_err(x, m):
    nb = len(x) // m
    if nb < 4: return np.nan
    y = x[: nb * m].reshape(nb, m).mean(1)
    return y.std(ddof=1) / sqrt(nb)
print("\n" + "=" * 100)
print("2. AUTOCORRELAZIONI E TERMALIZZAZIONE (per lavoro; blocchi di B sweep, B = 1000-21000)")
z1, zf, zq, R = [], [], [], collections.defaultdict(list)
for key, v in J.items():
    p = v["p"]; n = len(p); x = p - p.mean()
    r1 = (x[:-1] @ x[1:]) / (x @ x); z1.append((r1 + 1 / n) * sqrt(n))
    rest = p[1:]; zf.append((p[0] - rest.mean()) / (rest.std(ddof=1) * sqrt(1 + 1 / len(rest))))
    q = max(1, n // 10); a, b = p[:q], p[q:]
    zq.append((a.mean() - b.mean()) / (p.std(ddof=1) * sqrt(1 / q + 1 / len(b))))
    e1 = binned_err(p, 1)
    for m in (2, 4, 8, 16):
        r = binned_err(p, m) / e1
        if np.isfinite(r): R[m].append(r)
z1, zf, zq = map(np.array, (z1, zf, zq))
print(f"autocorrelazione a passo 1 fra blocchi, z = (r1 + 1/n) sqrt(n): media {z1.mean():+.3f} (atteso 0 +- {1/sqrt(len(z1)):.3f}), "
      f"dev.st {z1.std():.3f} (atteso ~1), |z|>3: {np.sum(np.abs(z1)>3)} su {len(z1)}")
for m in (2, 4, 8, 16):
    r = np.array(R[m])
    print(f"rapporto errore rebinning x{m:<2}/x1: mediana {np.median(r):.3f}, media {r.mean():.3f}, 95° perc. {np.percentile(r,95):.3f}  "
          f"(senza autocorrelazione: media ~ 1 - O(m/n))")
print(f"termalizzazione: primo blocco contro gli altri, z: media {zf.mean():+.3f} (+-{1/sqrt(len(zf)):.3f}), dev.st {zf.std():.3f}, "
      f"|z|>3: {np.sum(np.abs(zf)>3)}, min {zf.min():+.2f}")
print(f"termalizzazione: primo 10% contro il resto, z: media {zq.mean():+.3f} (+-{1/sqrt(len(zq)):.3f}), dev.st {zq.std():.3f}, "
      f"|z|>3: {np.sum(np.abs(zq)>3)}")
byg = collections.defaultdict(list)
for (key, v), a, b in zip(J.items(), zf, zq): byg[key[:3]].append((a, b, key[3]))
for g, lst in sorted(byg.items()):
    a = np.array([u for u, _, _ in lst]); b = np.array([u for _, u, _ in lst]); hi = np.array([u for u, _, bb in lst if bb >= 2.0])
    print(f"   {g[0]}x{g[1]}x{g[2]}: z primo blocco media {a.mean():+.3f}±{1/sqrt(len(a)):.3f} (beta>=2: {hi.mean():+.3f}±{1/sqrt(max(len(hi),1)):.3f}, n={len(hi)}); "
          f"z primo 10% media {b.mean():+.3f}±{1/sqrt(len(b)):.3f}")
print("  (partenza calda: <P> iniziale = 0 < <P> di equilibrio, quindi una termalizzazione incompleta darebbe z negativi)")

# ------------------------------------------------------------------ 3. nodi: medie, errori, chi^2 fra catene
ROUTES = {  # nome: (geometria corta, cubo, fattore, catene)
    "L4": ((8, 8, 2), (8, 8, 8), 6 * 4 ** 3, (71, 72, 73, 74)),
    "D4": ((8, 4, 8), (8, 8, 8), 24 * 4 ** 3, (61, 62, 63, 64)),
    "L6": ((12, 12, 3), (12, 12, 12), 6 * 6 ** 3, (71, 72, 73, 74)),
}
def node_stats(geom, beta, chains, boot_idx=None):
    cs = [J[(*geom, beta, c)]["p"] for c in chains]
    m = float(np.mean(np.concatenate(cs)))
    errs = {}
    for k in (1, 2, 4, 8, 16):
        z = np.concatenate([x[: len(x) // k * k].reshape(-1, k).mean(1) for x in cs])
        errs[k] = z.std(ddof=1) / sqrt(len(z)) if len(z) >= 8 else errs[k // 2]   # troppo pochi blocchi: tiene il livello precedente
    cm = np.array([x.mean() for x in cs]); ce = np.array([x.std(ddof=1) / sqrt(len(x)) for x in cs])
    w = 1 / ce ** 2; mw = (w * cm).sum() / w.sum()
    chi2 = float(((cm - mw) ** 2 * w).sum())
    return dict(m=m, e124=max(errs[1], errs[2], errs[4]), e8=errs[8], e16=errs[16], cm=cm, ce=ce, chi2=chi2,
                ebetween=cm.std(ddof=1) / 2)
print("\n" + "=" * 100)
print("3. COERENZA FRA LE 4 CATENE (chi^2 a 3 gdl per nodo, errori interni alle catene)")
NODES = {}
for r, (gs, gc, k, ch) in ROUTES.items():
    betas = sorted({key[3] for key in J if key[:3] == gs and key[4] in ch})
    betas_c = sorted({key[3] for key in J if key[:3] == gc and key[4] in ch})
    assert betas == betas_c, r
    NODES[r] = {b: (node_stats(gs, b, ch), node_stats(gc, b, ch)) for b in betas}
chis = []
for r in ROUTES:
    for b, (s, c) in NODES[r].items():
        for g in (s, c): chis.append(g["chi2"])
chis = np.array(chis); pv = stats.chi2.sf(chis, 3)
print(f"nodi x volumi: {len(chis)}; somma chi^2 = {chis.sum():.1f} su {3*len(chis)} gdl (p = {stats.chi2.sf(chis.sum(), 3*len(chis)):.3f}); "
      f"chi^2/gdl = {chis.sum()/(3*len(chis)):.3f}")
print(f"KS dei p-value contro uniforme: p = {stats.kstest(pv, 'uniform').pvalue:.3f}; p<0.01: {np.sum(pv<0.01)} (attesi {0.01*len(pv):.1f}); "
      f"p<0.001: {np.sum(pv<0.001)} (attesi {0.001*len(pv):.2f})")
for r in ROUTES:
    c2 = np.array([[s["chi2"], c["chi2"]] for s, c in NODES[r].values()]).ravel()
    worst = max(((b, i, sc[i]["chi2"]) for b, sc in NODES[r].items() for i in (0, 1)), key=lambda z: z[2])
    gw = ROUTES[r][worst[1]]
    cmw = NODES[r][worst[0]][worst[1]]
    print(f"  {r}: chi^2/gdl = {c2.sum()/(3*len(c2)):.3f} su {3*len(c2)} gdl, max chi^2 nodo {c2.max():.1f} (p={stats.chi2.sf(c2.max(),3):.4f}; "
          f"{gw[0]}x{gw[1]}x{gw[2]} beta={worst[0]}, medie {np.round(cmw['cm'],6)}, σ {np.round(cmw['ce'],6)})")
ratio = np.array([[s["e124"] / s["e8"], c["e124"] / c["e8"]] for r in ROUTES for s, c in NODES[r].values()]).ravel()
print(f"errore del nodo: (max x1,x2,x4)/(x8): mediana {np.median(ratio):.3f}; quota di nodi con x8 > max(x1,x2,x4): {np.mean(ratio<1):.2f}")

# ------------------------------------------------------------------ 4. quadrature come pesi lineari
def weights(x, b, method):
    """pesi w (lunghezza len(x)) con  int_0^b f = w . f(x)  per il metodo dato (x[0] = 0)."""
    n = len(x); W = np.zeros(n)
    if method == "trap":
        xx = np.r_[x[x < b], b]
        for i in range(n):
            e = np.zeros(n); e[i] = 1; W[i] = np.trapezoid(np.interp(xx, x, e), xx)
        return W
    if method == "simpson+spl":   # Simpson composito su [0, x_K] (K pari) + spline not-a-knot su [x_K, b]
        K = int(np.searchsorted(x, b, side="right") - 1); K -= K % 2
        h = x[1] - x[0]
        assert np.allclose(np.diff(x[: K + 1]), h)
        sw = np.zeros(n); sw[0:K + 1:2] = 2; sw[1:K:2] = 4; sw[0] = sw[K] = 1
        S = sw * h / 3
        I = np.eye(n)
        return S + CubicSpline(x, I).integrate(x[K], b)
    I = np.eye(n)
    if method == "spline": return CubicSpline(x, I).integrate(0, b)
    if method == "natural": return CubicSpline(x, I, bc_type="natural").integrate(0, b)
    for i in range(n):
        if method == "pchip": W[i] = PchipInterpolator(x, I[i]).integrate(0, b)
        elif method == "akima": W[i] = Akima1DInterpolator(x, I[i]).integrate(0, b)
        elif method == "makima": W[i] = Akima1DInterpolator(x, I[i], method="makima").integrate(0, b)
    return W
METHODS = ["spline", "natural", "pchip", "akima", "makima", "simpson+spl", "trap"]

def route_arrays(r, which="e124", drop_first=False):
    gs, gc, k, ch = ROUTES[r]
    bs = sorted(NODES[r]); x = np.array([0.0] + bs)
    if drop_first:
        def mean(geom, b):
            cs = [J[(*geom, b, c)]["p"] for c in ch]
            return float(np.mean(np.concatenate([x[(1 if drop_first == 1 else max(1, len(x) // 10)):] for x in cs])))
        g = np.array([0.0] + [k * (mean(gs, b) - mean(gc, b)) for b in bs])
    else:
        g = np.array([0.0] + [k * (NODES[r][b][0]["m"] - NODES[r][b][1]["m"]) for b in bs])
    se = np.array([0.0] + [k * np.hypot(NODES[r][b][0][which], NODES[r][b][1][which]) for b in bs])
    return x, g, se

def drop_first_se(r):
    """σ atteso della variazione 'senza primo blocco' se il primo blocco e' equilibrato: ~ sd_blocco/N per catena."""
    gs, gc, k, ch = ROUTES[r]; bs = sorted(NODES[r]); out = [0.0]
    for b in bs:
        v = 0.0
        for geom in (gs, gc):
            for c in ch:
                p = J[(*geom, b, c)]["p"]; v += (p.std(ddof=1) / len(p)) ** 2 / len(ch) ** 2
        out.append(k * sqrt(v))
    return np.array(out)

def chain_integrand(r, chains):
    gs, gc, k, _ = ROUTES[r]; bs = sorted(NODES[r])
    return np.array([0.0] + [k * (np.mean(np.concatenate([J[(*gs, b, c)]["p"] for c in chains])) -
                                  np.mean(np.concatenate([J[(*gc, b, c)]["p"] for c in chains]))) for b in bs])

def bootstrap_blocks(r, nrep=2000):
    """replica: ricampiona i blocchi (con reinserimento) dentro ogni lavoro; integranda per replica."""
    gs, gc, k, ch = ROUTES[r]; bs = sorted(NODES[r]); G = np.zeros((nrep, len(bs) + 1))
    for i, b in enumerate(bs):
        tot = np.zeros(nrep)
        for geom, sgn in ((gs, 1), (gc, -1)):
            ms = []
            for c in ch:
                p = J[(*geom, b, c)]["p"]; idx = rng.integers(0, len(p), size=(nrep, len(p)))
                ms.append(p[idx].sum(1)); cnt = len(p)
            tot += sgn * np.sum(ms, 0) / (cnt * len(ch))
        G[:, i + 1] = k * tot
    return G

def bootstrap_chains(r, nrep=4000):
    """replica: a ogni nodo e volume, ricampiona le 4 catene (medie di catena) con reinserimento."""
    gs, gc, k, ch = ROUTES[r]; bs = sorted(NODES[r]); G = np.zeros((nrep, len(bs) + 1))
    for i, b in enumerate(bs):
        tot = np.zeros(nrep)
        for geom, sgn in ((gs, 1), (gc, -1)):
            cm = np.array([J[(*geom, b, c)]["p"].mean() for c in ch])
            tot += sgn * cm[rng.integers(0, len(ch), size=(nrep, len(ch)))].mean(1)
        G[:, i + 1] = k * tot
    return G

# ------------------------------------------------------------------ 5. tetto U(L)
def cap_iter(h):
    a = expm1(4 * h / 3)
    for _ in range(8): a = min(a, expm1(h + log1p(a ** 4) / 4))
    return a
def R_exact(h):
    """massimo R in [0,1] con (1+R)^4 <= e^{4h} (1+R^4)  (per e^{4h} < 8: R <= 1 forzato)."""
    K = exp(4 * h)
    if K >= 8: return float("inf")
    f = lambda R: 4 * log1p(R) - log1p(R ** 4) - 4 * h
    return brentq(f, 0.0, 1.0, xtol=1e-15) if h > 0 else 0.0
def U(h, exact=False):
    h = max(h, 0.0); a = R_exact(h) if exact else cap_iter(h)
    return 2 * log1p(a * a)
hstar = brentq(lambda h: U(h, True) - T1, 0.01, 0.3, xtol=1e-12)
hstar2 = brentq(lambda h: U(h, True) - T2, 0.01, 0.4, xtol=1e-12)
print("\n" + "=" * 100)
print("5. TETTO U(L)")
print(f"U(h) = 0.05 a h* = {hstar:.6f};  U(h) = 0.0758 a h = {hstar2:.6f};  validita' del ramo R <= 1: e^(4h) < 8, cioe' h < {log(8)/4:.4f}")
print(f"iterazione a 8 passi (measure.py) contro radice esatta: max |U_it - U_ex| su h in [0, 0.3] = "
      f"{max(abs(U(h)-U(h,True)) for h in np.linspace(0.001,0.3,300)):.2e} (U_it >= U_ex: "
      f"{all(U(h) >= U(h,True)-1e-15 for h in np.linspace(0.001,0.3,300))})")
for h in (0.147, 0.1481, 0.2408):
    print(f"   U({h}) = {U(h):.6f}")

# ------------------------------------------------------------------ 6. integrali, errori, verdetti
print("\n" + "=" * 100)
print("6. INTEGRALI AI PUNTI DEL PIANO: QUADRATURE ALTERNATIVE ED ERRORI ALTERNATIVI")
BB = {r: bootstrap_blocks(r) for r in ROUTES}
BC = {r: bootstrap_chains(r) for r in ROUTES}
RES = {}
for n in (4, 6):
    for r in ([f"L{n}", f"D{n}"] if n == 4 else [f"L{n}"]):
        x, g, se = route_arrays(r); _, _, se16 = route_arrays(r, "e16"); _, _, se8 = route_arrays(r, "e8")
        x2, g2 = x[::2], g[::2]
        _, gdf, _ = route_arrays(r, drop_first=1); _, gdq, _ = route_arrays(r, drop_first=10)
        gs, gc, k, ch = ROUTES[r]
        chain_g = [chain_integrand(r, [c]) for c in ch]
        jk_g = [chain_integrand(r, [c2 for c2 in ch if c2 != c]) for c in ch]
        print(f"\n--- via {r[0]} n={n}: nodi {len(x)-1} (passo {x[2]-x[1]:.3f}, fino a {x[-1]})")
        print(f"{'l_m':>4} {'beta':>7} | " + " ".join(f"{m:>11}" for m in METHODS) + f" | {'mezzi nodi':>10} {'±σ(diff)':>9}")
        for lm, b in TARGETS[n]:
            W = {m: weights(x, b, m) for m in METHODS}
            val = {m: W[m] @ g for m in METHODS}
            v0 = val["spline"]; s0 = np.linalg.norm(W["spline"] * se)
            # griglia dimezzata
            if len(x) % 2 == 1 and b <= x2[-1]:
                wh = CubicSpline(x2, np.eye(len(x2))).integrate(0, b); whf = np.zeros(len(x)); whf[::2] = wh
            else:
                wh = None
            half = (whf @ g - v0) if wh is not None else np.nan
            shalf = np.linalg.norm((whf - W["spline"]) * se) if wh is not None else np.nan
            print(f"{lm:>4} {b:>7.4f} | " + " ".join(f"{val[m]:>11.6f}" for m in METHODS) + f" | {half:>10.6f} {shalf:>9.6f}")
            sysq = {m: (val[m] - v0, np.linalg.norm((W[m] - W['spline']) * se)) for m in METHODS if m != "spline"}
            s8 = np.linalg.norm(W["spline"] * se8); s16 = np.linalg.norm(W["spline"] * se16)
            sbb = (BB[r] @ W["spline"]).std(ddof=1)
            sbc = (BC[r] @ W["spline"]).std(ddof=1) * sqrt(4 / 3)
            cv = np.array([W["spline"] @ cg for cg in chain_g]); sch = cv.std(ddof=1) / 2
            jv = np.array([W["spline"] @ jg for jg in jk_g]); sjk = sqrt(3 / 4 * ((jv - jv.mean()) ** 2).sum())
            vdf = W["spline"] @ gdf; sdf = np.linalg.norm(W["spline"] * drop_first_se(r)); vdq = W["spline"] @ gdq
            RES[(r, lm)] = dict(b=b, v=v0, s=s0, s8=s8, s16=s16, sbb=sbb, sbc=sbc, sch=sch, sjk=sjk, cv=cv,
                                trap=val["trap"] - v0, sdf=sdf, vdq=vdq, half=half, shalf=shalf, sysq=sysq, vdf=vdf)
        print(f"{'l_m':>4} | {'valore':>9} {'σ dich.':>8} {'σ x8':>8} {'σ x16':>8} {'boot blk':>8} {'boot cat':>8} {'jack cat':>8} "
              f"{'σ catene':>8} | {'4 stime per catena':>36} | {'senza 1° blocco':>18} {'senza 10%':>9}")
        for lm, b in TARGETS[n]:
            q = RES[(r, lm)]
            print(f"{lm:>4} | {q['v']:>9.5f} {q['s']:>8.5f} {q['s8']:>8.5f} {q['s16']:>8.5f} {q['sbb']:>8.5f} {q['sbc']:>8.5f} "
                  f"{q['sjk']:>8.5f} {q['sch']:>8.5f} | " + " ".join(f"{c:>8.4f}" for c in q['cv']) + f" | {q['vdf']-q['v']:>+9.5f} (z={(q['vdf']-q['v'])/q['sdf']:+.1f}) {q['vdq']-q['v']:>+9.5f}")
        print("  differenze (metodo - spline) e loro σ statistico (pesi diversi sugli stessi dati):")
        for lm, b in TARGETS[n]:
            q = RES[(r, lm)]
            print(f"  {lm:>4}: " + "  ".join(f"{m}: {d:+.5f}±{s:.5f}" for m, (d, s) in q["sysq"].items()))

# ------------------------------------------------------------------ 7. verdetti
def lab(u, lo=None):
    if u < T1: return "e < 0,05"
    if u < T2: return "e < 0,0758"
    if lo is not None and lo > T2: return "e > 0,0758"
    if lo is not None and lo > T1: return "e > 0,05"
    return "indeciso"
print("\n" + "=" * 100)
print("7. VERDETTI RICALCOLATI (3σ)")
print("  A = come dichiarato: σ dich., |trapezi - spline|")
print("  B = prudente: σ = max(dich., x8, x16, boot blocchi, boot catene), quad = max(|trap-spl|, |altri metodi - spl|, |mezzi nodi|)")
print("      + spostamento verso l'alto togliendo il primo blocco o il primo 10% (transitorio iniziale)")
print("  C = molto prudente: come B ma σ anche >= jackknife e dispersione per catena (stime a 3 gdl, molto rumorose)")
VER = {}
for n in (4, 6):
    for lm, b in TARGETS[n]:
        line = []; ups = {"A": [], "B": [], "C": []}; los = {"A": [], "B": [], "C": []}
        for r in ([f"L{n}", f"D{n}"] if n == 4 else [f"L{n}"]):
            q = RES[(r, lm)]
            sA, qA = q["s"], abs(q["trap"])
            sB = max(q["s"], q["s8"], q["s16"], q["sbb"], q["sbc"])
            qB = max([abs(q["trap"])] + [abs(d) for d, _ in q["sysq"].values()] + ([abs(q["half"])] if np.isfinite(q["half"]) else []))
            qB += max(0.0, q["vdf"] - q["v"], q["vdq"] - q["v"])   # transitorio iniziale: solo lo spostamento verso l'alto
            sC = max(sB, q["sjk"], q["sch"])
            for tag, s, qq in (("A", sA, qA), ("B", sB, qB), ("C", sC, qB)):
                if r[0] == "L":
                    h = q["v"] + 3 * s + qq; u = up6(U(h)); lo = None
                    line.append(f"{tag}{r}: h={h:.4f} U={u:.6f}")
                else:
                    u = up6(q["v"] + 3 * s + qq); lo = q["v"] - 3 * s - qq
                    line.append(f"{tag}{r}: e+={u:.5f}")
                ups[tag].append(u)
                if lo is not None: los[tag].append(lo)
        v = {t: lab(min(ups[t]), max(los[t]) if los[t] else None) for t in "ABC"}
        VER[(n, lm)] = v
        print(f" n={n} l_m={lm} (beta {b}, t={n/b:.3f}, h*={hstar:.4f}):  A: {v['A']:<11} B: {v['B']:<11} C: {v['C']:<11}")
        print("      " + "; ".join(line))

print("\n  margine in unita' di σ dichiarata: k tale che il limite (valore + k σ + |quad dich.|) tocchi la soglia del verdetto")
for n in (4, 6):
    for lm, b in TARGETS[n]:
        out = []
        for r in ([f"L{n}", f"D{n}"] if n == 4 else [f"L{n}"]):
            q = RES[(r, lm)]
            for thr in (T1, T2):
                if r[0] == "L":
                    hthr = brentq(lambda h: U(h, True) - thr, 0.0, 0.5)
                    k_ = (hthr - q["v"] - abs(q["trap"])) / q["s"]
                else:
                    k_ = (thr - q["v"] - abs(q["trap"])) / q["s"]
                out.append(f"{r} soglia {thr}: k = {k_:+.2f}")
        print(f"  n={n} l_m={lm}: " + ";  ".join(out))
print("\n  integranda ai primi nodi (contributo di [0, 0.125] ~ 0.0625 g(0.125)):")
for r in ROUTES:
    x, g, se = route_arrays(r)
    print(f"  {r}: " + "  ".join(f"g({x[i]:.3f})={g[i]:+.2e}±{se[i]:.1e}" for i in range(1, 5)))

print("\n  quota della varianza di σ dai nodi a beta piccolo e test 'integranda = 0' (accoppiamento forte) su beta <= 1:")
for r in ROUTES:
    x, g, se = route_arrays(r); n = int(r[1]); b = TARGETS[n][1][1]
    w = weights(x, b, "spline"); v = (w * se) ** 2
    m1 = (x > 0) & (x <= 1.0); m15 = (x > 0) & (x <= 1.5)
    c2 = float(((g[m1] / se[m1]) ** 2).sum())
    print(f"  {r} (al beta di l_m=9): beta<=1: {v[m1].sum()/v.sum():.2f}, beta<=1.5: {v[m15].sum()/v.sum():.2f};  "
          f"chi^2(g=0, beta<=1) = {c2:.1f} su {m1.sum()} gdl (p={stats.chi2.sf(c2, m1.sum()):.2f})")

# ------------------------------------------------------------------ 8. n = 4: coerenza L / diretta
print("\n" + "=" * 100)
print("8. n = 4: COERENZA FRA LE DUE VIE (catene indipendenti: 71-74 contro 61-64)")
print("   relazioni esatte: 0 <= e <= 2s <= U(L); nel regime di poche eccitazioni e ~ 2 sum r_i^2 <= 2 R^2, R <= a(L)")
for lm, b in TARGETS[4]:
    qL, qD = RES[("L4", lm)], RES[("D4", lm)]
    uc = U(qL["v"])
    z = (qD["v"] - uc) / qD["s"]
    print(f"  l_m={lm}: e_dir = {qD['v']:+.5f} ± {qD['s']:.5f};  U(L centrale) = {uc:.5f};  (e_dir - U(L))/σ_e = {z:+.2f};  "
          f"e_dir >= 0 entro {max(0,-qD['v'])/qD['s']:.2f}σ")

# ------------------------------------------------------------------ 9. confronto con i dati vecchi (OSA6, catene 1-4)
print("\n" + "=" * 100)
print("9. CONFRONTO CON OSA6 (coverage-map/data/out_flux, catene 1-4, README di osare-astra-6 §3)")
old = {(4, 8): (0.0334, 0.1164, 0.1797, 0.0277), (4, 9): (-0.0102, 0.1106, 0.0904, 0.0263),
       (6, 8): (-0.0031, 0.1239, 0.1328, 0.0286), (6, 9): (0.0025, 0.1204, 0.0735, 0.0278)}
for (n, lm), (e0, se0, L0, sL0) in old.items():
    qL = RES[(f"L{n}", lm)]
    s = f"  n={n} l_m={lm}: L nuovo {qL['v']:.4f}±{qL['s']:.4f} vecchio {L0:.4f}±{sL0:.4f}  z={(qL['v']-L0)/np.hypot(qL['s'],sL0):+.2f}"
    if n == 4:
        qD = RES[("D4", lm)]; s += f";  e nuovo {qD['v']:.4f}±{qD['s']:.4f} vecchio {e0:.4f}±{se0:.4f} z={(qD['v']-e0)/np.hypot(qD['s'],se0):+.2f}"
    print(s)

# ------------------------------------------------------------------ 10. andamento in n (strada B)
print("\n" + "=" * 100)
print("10. L(n; beta) A t FISSO, A l_m FISSO E A t_eff = n/(beta - kappa) FISSO: n = 4 contro n = 6 (dati indipendenti)")
def Lfun(r):
    x, g, se = route_arrays(r); I = np.eye(len(x)); sp = CubicSpline(x, I)
    def f(b):
        w = sp.integrate(0, b); return w @ g, np.linalg.norm(w * se)
    return f, x[-1]
L4f, b4max = Lfun("L4"); L6f, b6max = Lfun("L6")
def show(title, pairs):
    print(f"  {title}")
    print(f"   {'t(4)':>6} {'β4':>6} {'L(4)':>8} {'σ':>7} | {'t(6)':>6} {'β6':>6} {'L(6)':>8} {'σ':>7} | {'L6-L4':>8} {'z':>6} | {'U(L4)':>7} {'U(L6)':>7}")
    out = []
    for b4, b6 in pairs:
        if not (1.0 <= b4 <= b4max and 1.0 <= b6 <= b6max): continue
        (l4, s4), (l6, s6) = L4f(b4), L6f(b6)
        d = l6 - l4; sd = np.hypot(s4, s6)
        out.append((b4, b6, l4, s4, l6, s6))
        print(f"   {4/b4:>6.3f} {b4:>6.3f} {l4:>8.4f} {s4:>7.4f} | {6/b6:>6.3f} {b6:>6.3f} {l6:>8.4f} {s6:>7.4f} | {d:>+8.4f} {d/sd:>+6.1f} | "
              f"{U(l4):>7.4f} {U(l6):>7.4f}")
    return out
ts = [1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6]
show("t nominale fisso (beta = n/t):", [(4 / t, 6 / t) for t in ts])
def beta_of_lm(n, lm): return brentq(lambda b: ell_m(n, b) - lm, 0.5, 20)
show("l_m fisso (beta da l_m = 3,972 t (1+0,9/beta)):", [(beta_of_lm(4, lm), beta_of_lm(6, lm)) for lm in (8, 8.5, 9, 9.5, 10, 10.5, 11, 12)])
for kap in (0.6334, 0.9):
    show(f"t_eff = n/(beta - {kap}) fisso (modello della strada B: L dipende solo da t_eff):",
         [(4 / te + kap, 6 / te + kap) for te in (1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0)])
print("  predizione della strada B (kappa > 0, L decrescente in t): a t nominale fisso L(6) - L(4) > 0 (il difetto cresce raffinando);")
print("  a t_eff fisso L(6) - L(4) = O(a^2) ~ 0.")

# ------------------------------------------------------------------ 11. seme del continuo stimato
print("\n" + "=" * 100)
print("11. SEME DEL CONTINUO SUL RAGGIO t = n/beta DI OGNI PUNTO v2 (stime [S])")
print("   M0: nessuna deriva (U del punto stesso, 3σ+quad prudente B)")
print("   M1: strada B moltiplicativa: U x 12,2 (n0 = 4) o x 5,9 (n0 = 6)  [fattori di delta_G2 a l_m = 8, uv-perturbative §3.3]")
print("   M2: strada B come spostamento: L_inf(t) = L(6; 6/t + kappa) (kappa = 0,6334 e 0,9), U a 3σ;  'fuori' se beta > 3,75")
print("   M3: estrapolazione lineare in 1/n a t fisso dai due n: L_inf = 3 L6 - 2 L4 (O(a)) e L6 + 0,8 (L6 - L4) (O(a^2))")
for n in (4, 6):
    for lm, b in TARGETS[n]:
        t = n / b
        q = RES[(f"L{n}", lm)]
        uB = min([up6(U(q["v"] + 3 * max(q["s"], q["s8"], q["s16"], q["sbb"], q["sbc"]) + abs(q["trap"])))] +
                 ([up6(RES[("D4", lm)]["v"] + 3 * RES[("D4", lm)]["s"] + abs(RES[("D4", lm)]["trap"]))] if n == 4 else []))
        fac = 12.2 if n == 4 else 5.9
        s = f"  n={n} l_m={lm:>2} t={t:.3f} l_m_inf(0,9)={3.972*t:.2f}:  M0 {uB:.4f}  M1 {fac*uB:.3f}"
        for kap in (0.6334, 0.9):
            bb = 6 / t + kap
            if bb <= b6max:
                l, sl = L6f(bb); s += f"  M2(k={kap:.2f}) {U(l+3*sl):.4f} [L={l:.3f}]"
            else: s += f"  M2(k={kap:.2f}) fuori(beta={bb:.2f})"
        b4, b6 = 4 / t, 6 / t
        if 1.0 <= b4 <= b4max and b6 <= b6max:
            (l4, s4), (l6, s6) = L4f(b4), L6f(b6)
            e1, se1 = 3 * l6 - 2 * l4, np.hypot(3 * s6, 2 * s4); e2, se2 = 1.8 * l6 - 0.8 * l4, np.hypot(1.8 * s6, 0.8 * s4)
            s += f"  M3: L_inf {e1:+.3f}±{se1:.3f} / {e2:+.3f}±{se2:.3f}"
        print(s)
print("\nfine.")
