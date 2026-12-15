"""[N] Order of magnitude of the OSA5 seed quantity e(l;beta) = 2F(l,2l,2l) - F(2l,2l,2l) from EXISTING plaquette data
(coverage-map/data/out_flux, read only; nothing is relaunched).  Run from the project root:
   OMP_NUM_THREADS=1 nice -n 10 .venv/bin/python review-continuum-dic14/seed_e_from_data.py
Thermodynamic integration (F(beta) = int_0^beta <S>, F(0) = 0 with probability Haar):
  direct :  e(l) = 2 int_0^beta 3 S l (p_{S x l} - p_{S x 2l}),            S = (2l)^2   (needs tori S x l and S x 2l)
  bound  :  e(l) = 2 L - D(2l)/2 <= 2 L,  L = int 3 S l (p_{S x l} - p_{S x 4l})  (the coverage-map 'half-time trace')
Also: I_J >= e/2 always [D, OSA5 Sec.2]; I_J = e for Gaussian transfer matrices [D, this review].
Errors: statistical (blocks, max over merging x1,x2,x4, MC over nodes); 'quad' = |spline - trapezoid| (indicator, not a bound)."""
import glob, json, collections, numpy as np
from scipy.interpolate import CubicSpline
DIR = "coverage-map/data/out_flux"
D = collections.defaultdict(lambda: collections.defaultdict(list))
kvals = collections.Counter()
for f in glob.glob(DIR + "/fx_*.jsonl"):
    for line in open(f):
        try: r = json.loads(line)
        except Exception: continue
        kvals[(r.get("k"), r.get("nm"))] += 1
        D[(r["Lx"], r["Ly"], r["Lt"], round(r["beta"], 4))][r["seed"]].append((r["blk"], r["p"]))
print("(k, nm) values present in the files:", dict(kvals))
def stat(key):
    ch = D.get(key)
    if not ch: return None
    chains = [np.array([p for _, p in sorted(v)]) for v in ch.values()]
    allp = np.concatenate(chains); errs = []
    for m in (1, 2, 4):
        bl = np.concatenate([c[: len(c) // m * m].reshape(-1, m).mean(1) for c in chains if len(c) >= m])
        if len(bl) >= 4: errs.append(bl.std(ddof=1) / np.sqrt(len(bl)))
    return allp.mean(), max(errs)
rng = np.random.default_rng(14)
def integral(S, tau, T, targets):
    bs = sorted({k[3] for k in D if k[:3] == (S, S, tau)} & {k[3] for k in D if k[:3] == (S, S, T)})
    x = [0.0]; g = [0.0]; e = [0.0]; c = 3 * S * S * tau
    for b in bs:
        s1, s2 = stat((S, S, tau, b)), stat((S, S, T, b))
        if s1 and s2: x.append(b); g.append(c * (s1[0] - s2[0])); e.append(c * np.hypot(s1[1], s2[1]))
    x, g, e = map(np.array, (x, g, e))
    sp = CubicSpline(x, g).antiderivative()
    draws = [CubicSpline(x, g + rng.normal(size=len(x)) * e).antiderivative() for _ in range(400)]
    out = []
    for b in targets:
        if b > x[-1] + 1e-9: out.append((b, None)); continue
        val = float(sp(b)); err = float(np.std([d(b) for d in draws], ddof=1))
        xi = x[x <= b]; gi = g[: len(xi)]; trap = np.trapezoid(np.append(gi, np.interp(b, x, g)), np.append(xi, b))
        out.append((b, (val, err, abs(val - trap))))
    return x[-1], out
def ell_m(n, beta): return 3.972 * n / beta * (1 + 0.9 / beta)   # coverage-map calibrated physical size (cube side n)
print("\n e(l;beta) estimates.  n = 2l is the side of the doubled cube; t = l/beta; ell_m as in coverage-map for side n.")
print(" %-34s %4s %6s %5s %6s %22s %8s   %s" % ("method", "l", "beta", "t", "ell_m", "e  +- stat (quad)", "I>=e/2", "e<=0.075 / I(Gauss)=e<=0.0375 ?"))
for (l, S, tau, T, lab) in ((4, 8, 4, 8, "direct (8x8x4 vs 8x8x8)"),
                            (2, 4, 2, 8, "bound 2L (4x4x2 vs 4x4x8)"),
                            (3, 6, 3, 12, "bound 2L (6x6x3 vs 6x6x12)"),
                            (4, 8, 4, 16, "bound 2L (8x8x4 vs 8x8x16)")):
    fac = 2.0
    bmax, res = integral(S, tau, T, [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0])
    for b, r in res:
        if r is None: continue
        val, err, q = r
        E, sE, qE = fac * val, fac * err, fac * q
        print(" %-34s %4d %6.2f %5.2f %6.2f %10.4f +- %.4f (%.4f) %8.4f   %s / %s" % (lab, l, b, l / b, ell_m(2 * l, b), E, sE, qE, E / 2,
              "yes" if E + 2 * sE <= 0.075 else ("no" if E - 2 * sE > 0.075 else "undecided"),
              "yes" if E + 2 * sE <= 0.0375 else ("no" if E - 2 * sE > 0.0375 else "undecided")))
print("\n t = 1 points (l = beta): read the rows with beta = l above (l = 2: beta 2.0; l = 3: beta 3.0; l = 4: beta 4.0 only in the 2L bound).")
