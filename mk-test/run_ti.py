"""[N] Thermodynamic integration driver for mc_twist: u = (1 - Z[z]/Z)/2 on an L^3 torus.

usage: run_ti.py OUT.jsonl L|L0xL1xL2 kind beta nmeas [nodes=16] [procs=2] [seed0=1]
  kind = wilson | coarse  (coarse: weight (f_beta^2/int f_beta^2)^{*3}, c_n = (I_{n+1}(2beta)/I_1(2beta))^3)
log(Z[z]/Z) = int_0^1 <G>_lam dlam with Gauss-Legendre nodes; errors: binned (per node) combined
in quadrature with the GL weights.  Numerical only.
"""
import sys, os, json, subprocess, math
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.special import iv

HERE = os.path.dirname(os.path.abspath(__file__))


def coeffs(kind, beta, N=12):
    if kind == 'wilson':
        return None
    B = 2 * beta
    return [(iv(n + 1, B) / iv(1, B)) ** 3 for n in range(1, N + 1)]


def run(args):
    out = subprocess.run(args, capture_output=True, text=True, check=True).stdout.split()
    return [float(x) for x in out]


def main():
    out, L, kind, beta, nmeas = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5])
    nodes = int(sys.argv[6]) if len(sys.argv) > 6 else 16
    procs = int(sys.argv[7]) if len(sys.argv) > 7 else 2
    seed0 = int(sys.argv[8]) if len(sys.argv) > 8 else 1
    x, w = np.polynomial.legendre.leggauss(nodes)
    lam, wt = (x + 1) / 2, w / 2
    c = coeffs(kind, beta)
    jobs = []
    for k, l in enumerate(lam):
        dims = L.split('x') if 'x' in L else [L, L, L]
        a = [os.path.join(HERE, 'mc_twist')] + dims + [ '0' if kind == 'wilson' else '1',
             repr(beta), repr(float(l)), str(max(2000, nmeas // 50)), str(nmeas), str(seed0 + 1000 * k)]
        if c is not None:
            a += [str(len(c))] + ['%.17g' % v for v in c]
        jobs.append(a)
    with ThreadPoolExecutor(procs) as ex:
        res = list(ex.map(run, jobs))
    G = np.array([r[1] for r in res])
    E = np.array([r[2] for r in res])
    lnR = float(np.dot(wt, G))
    err = float(math.sqrt(np.dot(wt ** 2, E ** 2)))
    R = math.exp(lnR)
    u = (1 - R) / 2
    rec = dict(L=L, stack='plane (0,1) at x0=x1=0, vortex along axis 2', kind=kind, beta=beta, nmeas=nmeas, nodes=nodes, lnR=lnR, lnR_err=err, R=R,
               u=u, u_err=R * err / 2, plaq=[r[4] for r in res], G=G.tolist(), Gerr=E.tolist(),
               tau=[r[3] for r in res], lam=lam.tolist())
    with open(out, 'a') as fh:
        fh.write(json.dumps(rec) + '\n')
    print(f'L={L} {kind} beta={beta}: lnR = {lnR:.5f} +- {err:.5f}  u = {u:.5f} +- {R * err / 2:.5f}', flush=True)


if __name__ == '__main__':
    main()
