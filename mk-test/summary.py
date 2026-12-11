"""Collect the certified and numerical results of mk-test into one table (out/summary.txt)."""
import json, glob, os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(HERE, 'out')


def load(p):
    return json.load(open(p))


lines = []
lines.append('Certified coarse side u_{2^3}(alpha c^U(beta)) [cert]:')
for p in sorted(glob.glob(os.path.join(O, 'slice22_coarse_*.json'))):
    r = load(p)
    lines.append(f"  beta={r['beta']:>4s} alpha={r.get('alpha', '1'):>5s} EP={r['EP']} E1={r['E1']} EL={r['EL']}: "
                 f"u in [{r['u'][0]:.9f}, {r['u'][1]:.9f}]   ({os.path.basename(p)})")
lines.append('Certified Wilson 2^3 (feasibility illustration) [cert]:')
for p in sorted(glob.glob(os.path.join(O, 'slice22_wilson_*.json'))):
    r = load(p)
    lines.append(f"  beta={r['beta']:>4s}: u in [{r['u'][0]:.9f}, {r['u'][1]:.9f}]")
lines.append('Certified fine side u^W_{4^3}(beta) <= Q0^4/mu0^4 [cert]:')
for p in sorted(glob.glob(os.path.join(O, 'fine_chain_b*.json'))):
    r = load(p)
    lines.append(f"  beta={r['beta']:>4s}: u <= {float(Fraction(r['u_hi'])):.6e}")
lines.append('Monte Carlo (thermodynamic integration) [N]:')
if os.path.exists(os.path.join(O, 'ti.jsonl')):
    for ln in open(os.path.join(O, 'ti.jsonl')):
        r = json.loads(ln)
        lines.append(f"  {r['kind']:6s} L={str(r['L']):>5s} beta={r['beta']}: lnR = {r['lnR']:.5f} +- {r['lnR_err']:.5f}, "
                     f"u = {r['u']:.5f} +- {r['u_err']:.5f}  (nodes {r['nodes']}, {r['nmeas']} sweeps/node)")
for p in sorted(glob.glob(os.path.join(O, 'defect_*.json'))):
    r = load(p)
    lines.append(f"  defect D = 4 log Z_224 - log Z_444 at beta={r['beta']}: {r['D']:.4f} +- {r['D_err']:.4f}")
open(os.path.join(O, 'summary.txt'), 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
