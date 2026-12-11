"""[N] How lossy is the fine-side chain u_{4^3} <= Q0^4/Z444 at beta = 3 even with EXACT inputs?
   Q0^4/Z444 = u_{2x2x4}^4 * exp(D),  D = 4 log Z_{2x2x4} - log Z_{4^3} = 192 int_0^beta [e_224(s) - e_444(s)] ds,
with e_L(s) = <Tr U_p/2> (Haar-normalized partition functions, Z(0) = 1), u_{2x2x4} = Z_odd/Z on the
2x2x4 torus for the twist whose vortex runs along the long axis (the twist on the slice plaquettes
of the 2x2 slice, i.e. Q0 = Z_odd(4,2,2) of seed-reimpl).  Gauss-Legendre in s, two seeds per node.
usage: energy_defect.py OUT.json beta nmeas [nodes=12]
"""
import sys, os, json, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def plaq(dims, s, nmeas, seed):
    a = [os.path.join(HERE, 'mc_twist')] + [str(d) for d in dims] + ['0', repr(float(s)), '0.0', str(max(2000, nmeas // 20)),
                                                                     str(nmeas), str(seed)]
    return float(subprocess.run(a, capture_output=True, text=True, check=True).stdout.split()[4])


def main():
    out, beta, nmeas = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    nodes = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    x, w = np.polynomial.legendre.leggauss(nodes)
    s, ws = beta * (x + 1) / 2, beta * w / 2
    rows = []
    for k, sk in enumerate(s):
        e224 = [plaq((2, 2, 4), sk, nmeas, 11 + 100 * k + j) for j in range(2)]
        e444 = [plaq((4, 4, 4), sk, nmeas, 13 + 100 * k + j) for j in range(2)]
        rows.append(dict(s=float(sk), e224=e224, e444=e444))
        print(f's={sk:.4f}  e224={np.mean(e224):.6f} ({abs(e224[0]-e224[1])/2:.1e})  '
              f'e444={np.mean(e444):.6f} ({abs(e444[0]-e444[1])/2:.1e})', flush=True)
    d = np.array([np.mean(r['e224']) - np.mean(r['e444']) for r in rows])
    derr = np.array([np.hypot(abs(r['e224'][0] - r['e224'][1]), abs(r['e444'][0] - r['e444'][1])) / 2 for r in rows])
    D = 192 * float(np.dot(ws, d))
    Derr = 192 * float(np.sqrt(np.dot(ws ** 2, derr ** 2)))
    print(f'D = 4 log Z_224 - log Z_444 = {D:.4f} +- {Derr:.4f} (seed spread)')
    json.dump(dict(beta=beta, nmeas=nmeas, rows=rows, D=D, D_err=Derr), open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
