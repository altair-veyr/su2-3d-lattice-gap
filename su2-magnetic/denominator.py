"""Recompute the su2-trc4 denominator with the new P3 and the same dump."""
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
z = np.load(HERE.parent / 'su2-interp' / 'dump_beta1.5.npz')
fin, corr0 = float(z['finite']), float(z['corr'])
input_p3 = json.loads((HERE / sys.argv[1]).read_text())['P3']
p3_values = [float(p[-1]) if isinstance(p, list) else p for p in input_p3]
baseline = json.loads((HERE.parent / 'su2-trc4' / 'trc4.json').read_text())
P = {2: [row['P2'] for row in baseline]}
P4 = [row['P4'] for row in baseline]

def old_c4(c): return float(z[f'c4_{c}'])
rows = []; tot_old = tot_new = 0.
for c in range(4):
    nP = int(z[f'nP_{c}']); h = z[f'hQ_{c}']; rt = z[f'rtQ_{c}']; p3 = p3_values[c]
    trY = float(rt@rt); hr = float(rt@h@rt); h2r = float(rt@h@h@rt)
    trh4 = float(np.trace(np.linalg.matrix_power(h, 4)))
    a = float(np.linalg.norm(h, 2))
    # norma di D = C22: min delle tre radici dei momenti
    ell = min(p3**(1/3), P4[c]**.25, P[2][c]**.5)
    # Tr D^4 <= min(ell*P3, ell^2*P2, P4)   (D>=0, ||D||<=ell)
    t4d = min(ell*p3, ell**2*P[2][c], P4[c])
    terms = dict(trh4=trh4, A2Y=4*h2r, Y2=2*trY**2, cross=4*ell*hr, D2ZZ=4*ell**2*trY, trD4=t4d)
    new_direct = sum(terms.values())
    c3 = float(np.trace(np.linalg.matrix_power(h, 3))) + 3*hr + 3*p3**(1/3)*trY + p3
    c4o = old_c4(c)
    c4n = min(c4o, new_direct, c3**(4/3))
    # rho = ||C||: min( c3^(1/3) [=c4old^(1/4)], c4n^(1/4), 2x2 majorante [[a,z],[z,ell]] )
    zz = math.sqrt(trY)
    maj = (a+ell)/2 + math.sqrt(((ell-a)/2)**2 + zz**2)
    rho_old = c4o**.25; rho_new = min(rho_old, c4n**.25, maj)
    row = dict(c=c, nP=nP, c4_old=c4o, c4_new_direct=new_direct, c4_new=c4n, rho_old=rho_old, rho_new=rho_new,
               c4_from_new_c3=c3**(4/3), maj2x2=maj, ell=ell, a=a, trY=trY, P3=p3, P2=P[2][c], P4=P4[c], terms=terms)
    if nP:
        H = z[f'Hhi_{c}']; Y = z[f'Yhi_{c}']
        hy = float(np.sum(H*Y.T)); h2y = float(np.sum((H@H)*Y.T)); y2 = min(float(np.trace(Y))**2, float(np.sum(Y*Y.T)))
        tY = float(np.trace(Y))
        for tag, rho, c4 in (('old', rho_old, c4o), ('new', rho_new, c4n)):
            row['hy_'+tag] = 4*rho*hy; row['ty_'+tag] = 4*rho**2*tY
            row['corr_'+tag] = 4*h2y + 2*y2 + 4*rho*hy + 4*rho**2*tY + c4
    else:
        row['corr_old'] = c4o; row['corr_new'] = c4n; row['hy_old']=row['ty_old']=row['hy_new']=row['ty_new']=0.
    rows.append(row); tot_old += row['corr_old']; tot_new += row['corr_new']
for row in rows: print(json.dumps(row))
print('corr old', tot_old, 'dump', corr0, 'diff', tot_old-corr0)
print('corr new', tot_new)
print('eps_hi old', tot_old/fin, 'new', tot_new/fin, 'atteso(Tr C4/10)=0.0345')
print('sum c4 old', sum(r['c4_old'] for r in rows), 'new', sum(r['c4_new'] for r in rows))
print('sum 4rho TrHY old', sum(r['hy_old'] for r in rows), 'new', sum(r['hy_new'] for r in rows))
print('sum 4rho2 TrY old', sum(r['ty_old'] for r in rows), 'new', sum(r['ty_new'] for r in rows))
