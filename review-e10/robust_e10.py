#!/usr/bin/env python3
"""RE10: robustezza del margine a beta = 1,80 in termini degli ingressi
primari (P_442 sup, P_444 inf, P_422 sup), non solo delle derivate di xhat.

Uso: .venv/bin/python review-e10/robust_e10.py
"""
from fractions import Fraction as Fr
import importlib.util
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CERT = ROOT/'certify-ff'

spec = importlib.util.spec_from_file_location('ffref', ROOT/'review-cfb'/'ff_referee.py')
ffref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ffref)
ff, log_up, num = ffref.ff, ffref.log_up, ffref.num
OutOfDomain = ffref.OutOfDomain

NAMES = ('xh', 'yh', 'zh', 'r0', 'r1', 'r2', 'r3', 'r4', 'R2')


def block(label, point='1.8'):
    """Righe della VARIANT `label` sotto il POINT `point`."""
    lines = (CERT/'assemble-e10.log').read_text().splitlines()
    out, on, cur = [], False, None
    for line in lines:
        if line.startswith('POINT '):
            cur = line.split()[1]
            continue
        if line.startswith('VARIANT '):
            on = (line.split(None, 1)[1].strip() == label
                  and cur == point)
            continue
        if on:
            if line.startswith('ENDPOINTS '):
                break
            out.append(line)
    return out


def parse(lines):
    u = {k: num(v) for k, v in
         re.findall(r"'(\w+)': '([^']+)'", next(
             l for l in lines if l.startswith('FF inputs upper ')))}
    zp = {}
    for l in lines:
        m = re.match(r"^\((\d), (\d), (\d)\) Z \('([^']+)', '([^']+)'\) "
                     r"P \('([^']+)', '([^']+)'\)", l)
        if m:
            zp[int(m.group(1)), int(m.group(2)), int(m.group(3))] = (
                (num(m.group(4)), num(m.group(5))),
                (num(m.group(6)), num(m.group(7))))
    return u, zp


def main():
    u, zp = parse(block('Coda E12 e leve'))
    base = ff(*[u[k] for k in NAMES])
    thr = Fr('0.050')
    p442 = zp[4, 4, 2][1][1]
    p444 = zp[4, 4, 4][1][0]
    p422 = zp[4, 2, 2][1][1]
    print('beta = 1,80, variante "Coda E12 e leve"')
    print(f'  FF = {float(base):.12f}   margine su 0,050 = '
          f'{float(thr-base):.9f}')
    print(f'  P_422 sup = {float(p422):.9f}')
    print(f'  P_442 sup = {float(p442):.9f}')
    print(f'  P_444 inf = {float(p444):.9f}')
    print(f'  zh = log(P442^2/P444) = {float(u["zh"]):.9f}  '
          f'(ricalcolo dai P {float(log_up(p442**2/p444)):.9f})')

    def at(zh):
        v = dict(u)
        v['zh'] = zh
        return ff(*[v[k] for k in NAMES])

    print('\n  FF come funzione di zh (altri ingressi fissi):')
    for z in (Fr(0), Fr(1, 100), Fr(2, 100), Fr(3, 100), u['zh'],
              Fr(4, 100), Fr(5, 100), Fr(6, 100), Fr(1, 10)):
        try:
            print(f'    zh = {float(z):.6f} -> FF = {float(at(z)):.9f}'
                  f'   {"sotto 0,050" if at(z) <= thr else "SOPRA 0,050"}')
        except OutOfDomain:
            print(f'    zh = {float(z):.6f} -> fuori dominio')
    print(f'    minimo in zh = 0: FF = {float(at(Fr(0))):.9f} '
          f'(quindi P_444 = P_442^2 non basterebbe a scendere sotto '
          f'{float(at(Fr(0))):.6f})')

    # margine in zh: massimo zh con FF <= 0,050 (monotonia per zh >= 0)
    lo, hi = u['zh'], u['zh'] + Fr(1, 10)
    for _ in range(80):
        mid = (lo+hi)/2
        if at(mid) <= thr:
            lo = mid
        else:
            hi = mid
    zbud = lo
    print(f'\n  tetto su zh con gli altri fissi: {float(zbud):.9f}')
    print(f'  margine in zh: {float(zbud-u["zh"]):+.9f} '
          f'({float(100*(zbud-u["zh"])/u["zh"]):+.2f}% relativo)')
    dz = zbud - u['zh']
    print('\n  traduzione sugli ingressi primari (zh = 2 log P442 - log P444):')
    print(f'    P_442 puo\' salire fino a  {float(p442*ffref.exp_up(dz/2)):.9f}'
          f'  ({float(100*(ffref.exp_up(dz/2)-1)):+.3f}%)')
    print(f'    P_444 puo\' scendere fino a {float(p444/ffref.exp_up(dz)):.9f}'
          f'  ({float(100*(1/ffref.exp_up(dz)-1)):+.3f}%)')
    print(f'    P_422 puo\' salire fino a  {float(p422*ffref.exp_up(dz/4)):.9f}'
          f'  ({float(100*(ffref.exp_up(dz/4)-1)):+.3f}%)'
          f'  [P442 ~ P422^2]')

    print('\n  se invece si azzera un singolo ingresso (diagnostica del log):')
    for k in NAMES:
        v = dict(u)
        v[k] = Fr(0)
        try:
            print(f'    {k:3s} = 0 -> FF = {float(ff(*[v[j] for j in NAMES])):.9f}')
        except OutOfDomain:
            print(f'    {k:3s} = 0 -> fuori dominio')

    print('\n  margine su 0,031: mancano '
          f'{float(base-Fr("0.031")):.9f} di FF')
    print('  tetto su zh per 0,031: 0,025954 (log), ricalcolato sotto')
    lo, hi = Fr(0), u['zh']
    for _ in range(80):
        mid = (lo+hi)/2
        if at(mid) <= Fr('0.031'):
            lo = mid
        else:
            hi = mid
    print(f'    ricalcolo {float(lo):.6f}')

    # effetto dei due tetti di coda
    u12 = dict(u)
    print('\n  confronto con la coda r_1^12 (Temple E10 non raffinato):')
    lines12 = parse(block('Temple'))[0]
    print(f'    FF(Temple, r_1^12) = {float(ff(*[lines12[k] for k in NAMES])):.9f}')
    print(f'    guadagno della coda raffinata = '
          f'{float(ff(*[lines12[k] for k in NAMES])-base):+.9f}')
    d = ff(*[lines12[k] for k in NAMES]) - base
    print(f'    in unita\' di zh: {float(d/2.616902):.9f}'
          f'  (dFF/dzh = 2,617)')
    print(f'    differenza di zh fra i due: '
          f'{float(lines12["zh"]-u["zh"]):.9f}')

    print('\n  budget su zh anche per delta_s (soglia 0,0102565):')
    lo, hi = Fr(0), u['zh']
    if at(hi) <= Fr('0.0102565'):
        print(f'    zh attuale basta gia\' per delta_s')
    elif at(Fr(0)) > Fr('0.0102565'):
        print(f'    nemmeno zh = 0 basta (FF = {float(at(Fr(0))):.9f})')
    else:
        for _ in range(80):
            mid = (lo+hi)/2
            if at(mid) <= Fr('0.0102565'):
                lo = mid
            else:
                hi = mid
        print(f'    zh <= {float(lo):.6f} basterebbe (attuale '
              f'{float(u["zh"]):.6f})')


if __name__ == '__main__':
    main()
