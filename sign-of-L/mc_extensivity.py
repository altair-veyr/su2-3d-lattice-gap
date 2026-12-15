"""[N] Prova di estensivita' di dL/dbeta: se L e' un gas (estensivo nell'area della fetta) allora P(fetta 4x, stesso N_t) = P(fetta del piano v2);
se L fosse dominato da stati di flusso / effetti di volume finito, P(fetta 4x) - P(cubo) sarebbe molto piu' piccolo (-> 0).
Dati nuovi: sign-of-L/mc/fx_*.jsonl (run_mc.sh, 1 catena ciascuno); riferimento: seed-v2-analysis/data_final (4 catene 71-74).
Uso: .venv/bin/python sign-of-L/mc_extensivity.py"""
import json, importlib.util, numpy as np
spec = importlib.util.spec_from_file_location("an", "seed-v2-analysis/analyze.py"); an = importlib.util.module_from_spec(spec); spec.loader.exec_module(an)
jobs = an.parse_jobs("osare-astra-6/jobs_v2_combined.txt")
for j in jobs: an.load(j, "seed-v2-analysis/data_final", False)
def ref(geom, b): return an.node(an.collect(jobs, geom, (71, 72, 73, 74))[round(b, 4)], 4)
def new(fn):
    p = np.array([json.loads(l)["p"] for l in open(fn)]); p = p[len(p) // 20:]
    err = max(np.std(p[: len(p) // m * m].reshape(-1, m).mean(1), ddof=1) / np.sqrt(len(p) // m) for m in (1, 2, 4, 8))
    return p.mean(), err, len(p)
print("  beta  N_t | P(fetta v2)            P(fetta 4x area)        P(cubo)       | dP_v2 = P_v2 - P_cubo   dP_4x = P_4x - P_cubo   rapporto dP_4x/dP_v2 (gas: 1; flusso: << 1)")
for b, big, small, cube in ((2.5, (16, 16, 2), (8, 8, 2), (8, 8, 8)), (2.75, (16, 16, 2), (8, 8, 2), (8, 8, 8)), (3.75, (24, 24, 3), (12, 12, 3), (12, 12, 12))):
    pb, eb, nb = new(f"sign-of-L/mc/fx_{big[0]}x{big[1]}x{big[2]}_b{b:.4f}.jsonl")
    ps, es = ref(small, b); pc, ec = ref(cube, b)
    d1, s1 = ps - pc, np.hypot(es, ec); d2, s2 = pb - pc, np.hypot(eb, ec)
    r = d2 / d1; sr = abs(r) * np.sqrt((s2 / d2) ** 2 + (s1 / d1) ** 2)       # (errore del cubo in comune: stima prudente)
    print(f"  {b:5.3f}  {big[2]}  | {ps:.6f}({es:.1e})  {pb:.6f}({eb:.1e}) [{nb} bl.]  {pc:.6f}({ec:.1e}) | {d1:.2e}({s1:.1e})   {d2:.2e}({s2:.1e})   {r:.3f} +- {sr:.3f}")
