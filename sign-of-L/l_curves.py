"""[N] Curve L(n; beta) e nodi dell'integranda dai dati del piano v2 (seed-v2-analysis/data_final), n = 4 e n = 6.
Riusa (importa, non modifica) seed-v2-analysis/analyze.py.  Uso dalla radice:  .venv/bin/python sign-of-L/l_curves.py
Scrive sign-of-L/l_curves.json (griglie, integranda g = 6 n^3 (P_short - P_cube), L, sigma) e stampa tabelle."""
import os, sys, json, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
spec = importlib.util.spec_from_file_location("an", "seed-v2-analysis/analyze.py"); an = importlib.util.module_from_spec(spec); spec.loader.exec_module(an)
D = "seed-v2-analysis/data_final"
jobs = an.parse_jobs("osare-astra-6/jobs_v2_combined.txt")
for j in jobs: an.load(j, D, False)
out = {}
for n in (4, 6):
    m = 2 * n
    sL, cL = an.collect(jobs, (m, m, n // 2), (71, 72, 73, 74)), an.collect(jobs, (m, m, m), (71, 72, 73, 74))
    at, info = an.integrator(sL, cL, 6 * n ** 3, 4)
    bs = sorted(set(sL) & set(cL))
    rows = []
    print(f"\nn = {n}: nodi {len(bs)}  (g = dL/dbeta = 6 n^3 (P_short - P_cube), sigma_g; L(beta), sigma_L)")
    print("   beta      t=n/b        g     sig_g   g/sig         L     sig_L")
    for b in bs:
        s1, s2 = an.node(sL[b], 4), an.node(cL[b], 4)
        g = 6 * n ** 3 * (s1[0] - s2[0]); sg = 6 * n ** 3 * np.hypot(s1[1], s2[1])
        v, s, q, hf = at(b) if b >= bs[2] else (float("nan"),) * 4
        rows.append(dict(beta=b, g=g, sg=sg, L=v, sL=s, Ps=s1[0], Pc=s2[0]))
        print(f" {b:6.3f}  {n/b:8.4f}  {g:8.4f}  {sg:7.4f}  {g/sg:6.2f}  {v:8.5f}  {s:7.5f}")
    out[n] = rows
    neg = [r for r in rows if r["g"] < 0]
    print(f"  nodi con g < 0: {len(neg)}/{len(rows)}; il piu' negativo in sigma: {min(r['g']/r['sg'] for r in rows):.2f}")
    out[f"at{n}"] = None
    globals()[f"at{n}"] = at
print("\nConfronto a t fisso (interpolazione spline dell'integrale; errori indipendenti)")
print("     t   beta4   beta6      L(4)   sig      L(6)   sig    L6-L4      z   L6/L4")
for t in (1.45, 1.5046, 1.55, 1.6202, 1.6518, 1.7, 1.7868, 1.7936, 1.9, 1.9306, 1.9482, 2.0, 2.1047, 2.2, 2.4, 2.6):
    b4, b6 = 4 / t, 6 / t
    r4, r6 = at4(b4), at6(b6)
    if r4 is None or r6 is None: continue
    d = r6[0] - r4[0]; s = np.hypot(r4[1], r6[1])
    print(f" {t:6.4f} {b4:6.3f} {b6:6.3f}  {r4[0]:8.5f} {r4[1]:.5f} {r6[0]:8.5f} {r6[1]:.5f} {d:8.5f} {d/s:6.2f} {r6[0]/r4[0]:6.3f}")
json.dump({str(k): v for k, v in out.items() if v is not None}, open("sign-of-L/l_curves.json", "w"), indent=0)
