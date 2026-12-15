"""Genera dati SINTETICI nel formato del piano v2 (tutti i 592 lavori, .done compresi) per provare analyze.py.
p_cubo(b)=0.3 tanh(b); p_corto = p_cubo + d(b); p_diretto = p_cubo + 2 d(b); d(b)=amp*b*exp(-b/2); rumore gaussiano per blocco.
Uso: .venv/bin/python seed-v2-analysis/make_synthetic.py OUTDIR [AMP] [skip_n] [JOBSFILE relativo alla radice]   (skip_n: omette gli ultimi N lavori = prova 'parziale')"""
import sys, json, numpy as np
from pathlib import Path
out = Path(sys.argv[1]); amp = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01; skip = int(sys.argv[3]) if len(sys.argv) > 3 else 0
(out / "logs").mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(5)
jf = sys.argv[4] if len(sys.argv) > 4 else "osare-astra-6/jobs_v2_combined.txt"
lines = (Path(__file__).resolve().parent.parent / jf).read_text().split("\n")
lines = [l for l in lines if l.strip()]
d = lambda b: amp * b * np.exp(-b / 2)
for l in lines[: len(lines) - skip]:
    name, cmd = l.split("|"); t = cmd.split()
    b, Lx, Ly, Lt, c, nb, B = float(t[2]), *map(int, t[3:8]), int(t[8])
    n = Lx // 2
    base = 0.3 * np.tanh(b)
    mean = base + (d(b) if (Ly, Lt) == (Lx, Lx // 4) else 2 * d(b) if Ly == n else 0)
    with open(out / f"fx_{Lx}x{Ly}x{Lt}_b{b:.4f}_c{c}.jsonl", "w") as f:
        for k in range(nb): f.write(json.dumps(dict(beta=b, Lx=Lx, Ly=Ly, Lt=Lt, seed=c, blk=k, B=B, k=0, nm=0, p=mean + rng.normal() * 0.02 / np.sqrt(B / 100))) + "\n")
    (out / "logs" / (name + ".done")).touch()
