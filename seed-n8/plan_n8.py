"""Plan n = 8 (14 Dec 2026, coordinator): same L route and cost model as review-continuum-dic14/plan_v2.py, extended to n = 8.
Geometries (16,16,4) and (16,16,16), integrand 6 n^3 (P_{n/2} - P_{2n}), beta grid step 0.125 from 0 to END.
END covers beta = 8/t for the eight t values of the n = 4 and n = 6 rows of seed-v2-analysis/out_final.txt (same rays):
t = n/beta: n=4: 4/2.6585, 4/2.4216, 4/2.2301, 4/2.0719; n=6: 6/3.7032, 6/3.3579, 6/3.0798, 6/2.8507.
Run from the project root: .venv/bin/python seed-n8/plan_n8.py  -> seed-n8/jobs_n8.txt"""
import importlib.util, sys
from pathlib import Path
import numpy as np
spec = importlib.util.spec_from_file_location("p2", "review-continuum-dic14/plan_v2.py")
src = Path("review-continuum-dic14/plan_v2.py").read_text().split('print("Reference')[0]   # functions only, no side effects
ns = {}; exec(src, ns)
ts = [4/2.6585, 4/2.4216, 4/2.2301, 4/2.0719, 6/3.7032, 6/3.3579, 6/3.0798, 6/2.8507]
betas = sorted(8 / t for t in ts)
END = np.ceil(max(betas) / 0.125) * 0.125
print("rays t:", [round(t, 4) for t in ts]); print("n=8 target betas:", [round(b, 4) for b in betas], "END =", END)
for target in (0.015, 0.010, 0.0075):
    s, c = ns["plan"](8, END, [(16, 16, 4), (16, 16, 16)], 6 * 512, target)
    print(f"target sigma_L {target}: sigma_L = {s:.4f}, cost = {c:.1f} core-h")
jobs = []
s, c = ns["plan"](8, END, [(16, 16, 4), (16, 16, 16)], 6 * 512, 0.0075, tag="n8", jobs=jobs)
assert len(set(l.split("|")[0] for l in jobs)) == len(jobs)
Path("seed-n8/jobs_n8.txt").write_text("\n".join(jobs) + "\n")
print(f"jobs_n8.txt: {len(jobs)} jobs, sigma_L = {s:.4f}, cost = {c:.1f} core-h")
