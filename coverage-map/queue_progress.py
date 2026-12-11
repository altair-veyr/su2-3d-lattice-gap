#!/usr/bin/env python3
"""Progress of the workstation centre-twist production queue (jobs_prod.txt, 816 jobs) from the data snapshot: per (n, l_m, geometry) fraction of planned
sweeps already accumulated, jobs not started, and the remaining cost estimate (1.0 us per site-sweep, as gen_twist_jobs.py). [numerico: bookkeeping]
Usage: .venv/bin/python coverage-map/queue_progress.py > coverage-map/out_queue_progress.txt"""
import os, re, json, math, collections
here = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(here, "data/out_prod")
GEO = {}
planned = collections.defaultdict(lambda: dict(jobs=0, started=0, plan=0.0, done=0.0, cost_rem=0.0, beta=None, dims=None))
import sys
for l in open(os.path.join(here, sys.argv[1] if len(sys.argv) > 1 else "data/jobs_prod.txt")):
    if l.startswith("#") or "|" not in l: continue
    name, cmd = l.strip().split("|"); a = cmd.split()
    beta = float(a[2]); Lx, Ly, Lt, mode = map(int, a[3:7]); lam = float(a[7]); nbl = int(a[9]); B = int(a[10]); therm = int(a[11])
    m = re.match(r"tw_n(\d+)l(\d+)(G\d)l", name); n, lm, g = int(m[1]), int(m[2]), m[3]
    fn = os.path.join(D, f"tw_{Lx}x{Ly}x{Lt}_m{mode}_b{beta:.4f}_l{lam:+.4f}_c1.jsonl")
    nl = 0
    if os.path.exists(fn):
        for x in open(fn):
            try: json.loads(x); nl += 1
            except Exception: pass
    p = planned[(n, lm, g)]; p["jobs"] += 1; p["started"] += (nl > 0); p["plan"] += nbl * B; p["done"] += min(nl, nbl) * B; p["beta"] = beta; p["dims"] = (Lx, Ly, Lt, mode)
    p["cost_rem"] += (max(nbl - nl, 0) * B + (therm if nl == 0 else 0)) * Lx * Ly * Lt * 1e-6 / 3600
print("Queue snapshot:", open(os.path.join(here, "data/SNAPSHOT_TIME.txt")).read().split("\n")[0])
print(f"{'n':>2} {'l_m':>3} {'geo':>3} {'beta':>7} {'l=4n/b':>7} {'torus/mode':>11} {'jobs':>4} {'started':>7} {'sweeps done/planned':>20} {'rem. core-h':>11}")
tot = 0.0; totp = 0.0
for k in sorted(planned):
    p = planned[k]; n, lm, g = k; tot += p["cost_rem"]; totp += p["plan"]
    print(f"{n:>2} {lm:>3} {g:>3} {p['beta']:7.4f} {4*n/p['beta']:7.3f} {str(p['dims'][:3])+'/m'+str(p['dims'][3]):>11} {p['jobs']:>4} {p['started']:>7} {p['done']/p['plan']:>20.3f} {p['cost_rem']:>11.1f}")
print(f"total remaining ≈ {tot:.0f} core-hours (≈ {tot/24:.1f} h at 24 jobs)")
