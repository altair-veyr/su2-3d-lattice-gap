#!/usr/bin/env python3
"""RE10: ricontrollo indipendente della sezione E10 di certify-ff.

Riusa il valutatore razionale gia' scritto in review-cfb/ff_referee.py
(mappa FF stretta, exp/log con resto, arrotondamento verso l'esterno).
Nessun import da certify-ff/.

Uso: .venv/bin/python review-e10/ff_e10.py
"""
from fractions import Fraction as Fr
import importlib.util
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CERT = ROOT / 'certify-ff'

spec = importlib.util.spec_from_file_location('ffref', ROOT/'review-cfb'/'ff_referee.py')
ffref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ffref)
ff = ffref.ff
OutOfDomain = ffref.OutOfDomain
log_up, exp_up = ffref.log_up, ffref.exp_up
ceil9, num = ffref.ceil9, ffref.num


def floor9(x):
    """Decimale a 9 cifre arrotondato per difetto."""
    n = 10**9
    scaled = x * n
    k = scaled.numerator // scaled.denominator
    sign = "-" if k < 0 else ""
    k = abs(k)
    return f"{sign}{k // n}.{k % n:09d}"

NAMES = ('xh', 'yh', 'zh', 'r0', 'r1', 'r2', 'r3', 'r4', 'R2')
THRESH = (('delta_s', Fr('0.0102565')), ('0.031', Fr('0.031')),
          ('0.050', Fr('0.050')))

ZP_RE = re.compile(r"^\((\d), (\d), (\d)\) Z \('([^']+)', '([^']+)'\) "
                   r"P \('([^']+)', '([^']+)'\)")
INPUTS_RE = re.compile(r"^FF inputs upper (\{.*\})$")


def parse_table(line):
    """'TABLE <point> <label...> <ff|None> [margini...]' -> (label, ff, marg)."""
    tokens = line.split()
    for i in range(2, len(tokens)):
        try:
            Fr(tokens[i])
            is_num = True
        except ValueError:
            is_num = tokens[i] == 'None'
        if is_num:
            return ' '.join(tokens[1:i]), tokens[i], tokens[i+1:]
    raise ValueError(line)


def parse_variants(path):
    """Blocchi {point, label} -> ingressi, intervalli, TABLE."""
    out, cur, label, point = {}, None, None, None
    for line in path.read_text().splitlines():
        if line.startswith('POINT '):
            point = line.split()[1]
            cur = None
            continue
        if line.startswith('VARIANT '):
            label = line.split(None, 1)[1].strip()
            cur = {'point': point, 'label': label, 'zp': {}, 'upper': None,
                   'table': None, 'zero': {}, 'rterm': None, 'firstv': None}
            out[point, label] = cur
            continue
        m = ZP_RE.match(line)
        if m and cur is not None:
            a, b, c, zlo, zhi, plo, phi = m.groups()
            cur['zp'][(int(a), int(b), int(c))] = (
                (num(zlo), num(zhi)), (num(plo), num(phi)))
            continue
        m = INPUTS_RE.match(line)
        if m and cur is not None:
            cur['upper'] = {k: num(v) for k, v in
                            re.findall(r"'(\w+)': '([^']+)'", m.group(1))}
            continue
        if cur is not None and line.startswith('R term upper '):
            cur['rterm'] = num(line.split()[3])
            continue
        if cur is not None and line.startswith('first v upper '):
            cur['firstv'] = num(line.split()[3])
            continue
        if line.startswith('Sensitivity with counterfactual'):
            cur['sens'] = True
            continue
        if line.startswith('(') and cur is not None and cur.get('sens'):
            key = tuple(x.strip("' ") for x in
                        re.search(r'^\(([^)]*)\)', line).group(1).split(','))
            key = tuple(k for k in key if k)
            val = line.split('FF upper')[1].split()
            cur['zero'][key] = val[0] if val[0] != 'outside' else 'fuori'
            continue
        if line.startswith('TABLE ') and cur is not None:
            lab, ffx, rest = parse_table(line)
            cur['table'] = (lab, ffx, rest)
    return out


def parse_baseline(path, point, head=None):
    """Primo blocco 'beta <point>' (eventualmente dopo un marcatore head)."""
    lines = path.read_text().splitlines()
    start = 0
    if head is not None:
        start = next(i for i, l in enumerate(lines) if l.startswith(head))
    found = False
    zp = {}
    for line in lines[start:]:
        if line.startswith('beta ') and not found:
            if Fr(line.split()[1]) == Fr(point):
                found = True
            continue
        if found and line.startswith('beta '):
            break
        if not found:
            continue
        m = ZP_RE.match(line)
        if m:
            a, b, c, zlo, zhi, plo, phi = m.groups()
            zp[(int(a), int(b), int(c))] = ((num(zlo), num(zhi)),
                                            (num(plo), num(phi)))
    return zp


def recompute(u):
    return ff(*[u[k] for k in NAMES])


def window(u):
    """Intervallo di FF coerente con ingressi stampati a 9 decimali."""
    shaved = {k: v - Fr(1, 10**9) for k, v in u.items()}
    return recompute(shaved), recompute(u)


def budget(u, key, thr, top=10**6):
    """Massimo valore di u[key] con gli altri fissi e FF <= thr."""
    def passes(k):
        v = dict(u)
        v[key] = Fr(k, 10**6)
        try:
            return recompute(v) <= thr
        except OutOfDomain:
            return False
    if not passes(0):
        return None
    lo, hi = 0, top
    if passes(hi):
        return Fr(hi, 10**6)
    while lo + 1 < hi:
        mid = (lo + hi)//2
        if passes(mid):
            lo = mid
        else:
            hi = mid
    return Fr(lo, 10**6)


def main():
    var = parse_variants(CERT/'assemble-e10.log')

    # ---------------------------------------------------------- autocontrolli
    print('='*78)
    print('[0] autocontrollo del valutatore')
    print('    FF(0,...,0) =', ff(*[Fr(0)]*9))
    probe = var['1.8', 'Coda E12 e leve']['upper']
    base = recompute(probe)
    bad = 0
    for k in NAMES:
        v = dict(probe)
        v[k] = probe[k] + Fr(1, 10**6)
        if recompute(v) < base:
            bad += 1
    print(f'    monotonia (9 coordinate, +1e-6): violazioni {bad}')

    # ------------------------------------------------------ FF a 1,75 e 1,80
    print('\n' + '='*78)
    print('[1] FF stretto ricalcolato dai log (mappa razionale indipendente)')
    CASES = [('1.75', 'Rayleigh'), ('1.8', 'Coda E12 e leve')]
    verdicts = []
    for point, label in CASES:
        blk = var[point, label]
        u = blk['upper']
        mine = recompute(u)
        lo, hi = window(u)
        tlab, tff, tmarg = blk['table']
        target = num(tff)
        print(f'\n  beta = {point}   variante "{label}"')
        print(f'    ingressi  ' + '  '.join(f'{k}={float(u[k]):.9f}'
                                            for k in NAMES))
        print(f'    FF razionale (ingressi stampati) {ffref.dig(mine)}')
        print(f'    ceil9                            {ceil9(mine)}')
        print(f'    README/TABLE                     {tff}')
        print(f'    scarto                           {float(mine-target):+.3e}'
              f'  ({float((mine-target)*1e9):+.3f} unita 1e-9)')
        print(f'    finestra (ingressi +-1e-9)       [{ffref.dig(lo)}; '
              f'{ffref.dig(hi)}]')
        print(f'    ceil9 possibili                  [{ceil9(lo)}; '
              f'{ceil9(hi)}]   README dentro? '
              f'{num(ceil9(lo)) <= target <= num(ceil9(hi))}')
        print(f'    valore interno nel dominio       '
              f'{num(ceil9(lo)) <= target <= num(ceil9(hi))}')
        for name, thr in THRESH:
            # margine stampato = floor9(soglia - maggiorante interno), e
            # interno sta in [lo, hi]: il margine sta in [floor9(t-hi),
            # floor9(t-lo)].
            mtab = num(blk['table'][2][
                ('delta_s', '0.031', '0.050').index(name)])
            lo_m = floor9(thr - hi)
            hi_m = floor9(thr - lo)
            ok = num(lo_m) <= mtab <= num(hi_m)
            print(f'    margine {name:8s} tab {float(mtab):+.9f}  '
                  f'finestra [{lo_m}; {hi_m}]  '
                  f'{"OK" if ok else "DIVERSO"}')
        # ricostruzione indipendente di xh,yh,zh,R2 dai Z/P stampati
        zp = blk['zp']
        rec = {
            'xh': log_up(zp[(2, 2, 2)][1][1]**2/zp[(4, 2, 2)][1][0]),
            'yh': log_up(zp[(4, 2, 2)][1][1]**2/zp[(4, 4, 2)][1][0]),
            'zh': log_up(zp[(4, 4, 2)][1][1]**2/zp[(4, 4, 4)][1][0]),
        }
        print('    ricostruzione dai P stampati vs "FF inputs upper":')
        for k, v in rec.items():
            print(f'      {k:3s} da P {float(v):.9f}   log {float(u[k]):.9f}'
                  f'   diff {float(v-u[k]):+.2e}')
        print('    controlli ausiliari del log:')
        det = {}
        ff(*[u[k] for k in NAMES], detail=det)
        for key, tag in (('first_v', 'firstv'), ('Rterm', 'rterm')):
            got = blk[tag]
            print(f'      {tag:8s} log {float(got):.9f}  ricalc '
                  f'{float(det[key]):.9f}  diff {float(det[key]-got):+.2e}')
        verdicts.append((point, label, mine, target, lo, hi))

    # ------------------------------------------ replay del bilancio E8 a 1,75
    print('\n' + '='*78)
    print('[1b] replay del bilancio E8 (CFF4) a beta = 1,75 dentro assemble-e10')
    lines = (CERT/'assemble-e10.log').read_text().splitlines()
    u8 = None
    ff8 = None
    for line in lines:
        if line.startswith('FF inputs upper ') and u8 is None:
            u8 = {k: num(v) for k, v in
                  re.findall(r"'(\w+)': '([^']+)'", line)}
        if line.startswith('FF upper ') and ff8 is None:
            ff8 = num(line.split()[2])
    m8 = recompute(u8)
    lo8, hi8 = window(u8)
    print(f'    FF upper nel log     {float(ff8):.9f}')
    print(f'    ricalcolo razionale  {ffref.dig(m8)}   ceil9 {ceil9(m8)}')
    print(f'    finestra 9 dp        [{ceil9(lo8)}; {ceil9(hi8)}]   '
          f'log dentro? {num(ceil9(lo8)) <= ff8 <= num(ceil9(hi8))}')
    print(f'    README CFF4 a 1,75  0,028139595 -> '
          f'{"coerente" if num("0.028139595") == ff8 else "DIVERSO"}')

    # ----------------------------------------------- robustezza a beta = 1,80
    print('\n' + '='*78)
    print('[1c] stessa cosa con il Temple E10 non raffinato (r_1^12)')
    u12 = var['1.8', 'Temple']['upper']
    m12 = recompute(u12)
    lo12, hi12 = window(u12)
    print(f'    FF ricalcolato       {ffref.dig(m12)}   ceil9 {ceil9(m12)}')
    print(f'    log TABLE            0.051050308  '
          f'dentro [{ceil9(lo12)}; {ceil9(hi12)}]? '
          f'{num(ceil9(lo12)) <= num("0.051050308") <= num(ceil9(hi12))}')
    print(f'    differenza dai due tetti di coda: '
          f'{float(m12 - recompute(u)):+.9f} (r_1^12 contro alpha_12)')

    print('\n' + '='*78)
    print('[2] robustezza del margine a beta = 1,80 (soglia 0,050)')
    blk = var['1.8', 'Coda E12 e leve']
    u = blk['upper']
    mine = recompute(u)
    print(f'    FF = {float(mine):.12f}   margine su 0,050 = '
          f'{float(Fr("0.050")-mine):.9f}')
    print('    contributo di ciascun ingresso (controcfattuale a zero):')
    for k in NAMES:
        v = dict(u)
        v[k] = Fr(0)
        try:
            val = recompute(v)
            print(f'      {k:3s} -> FF = {float(val):.9f}   '
                  f'contributo {float(mine-val):+.9f}')
        except OutOfDomain:
            print(f'      {k:3s} -> fuori dominio')
    print('    sensibilita\' locale dFF/d(ingresso) e margine speso:')
    for k in NAMES:
        v = dict(u)
        h = max(u[k] * Fr(1, 1000), Fr(1, 10**12))
        v[k] = u[k] + h
        try:
            slope = (recompute(v) - mine) / h
            print(f'      {k:3s} dFF/d{k} = {float(slope):.6f}')
        except OutOfDomain:
            print(f'      {k:3s} fuori dominio con +1e-3 relativo')
    print('    budget: massimo valore dell\'ingresso con gli altri fissi')
    print(f'    {"ingresso":>8} {"attuale":>13} {"budget 0,050":>14} '
          f'{"variazione":>12} {"relativo":>10}')
    for k in NAMES:
        b50 = budget(u, k, Fr('0.050'))
        b31 = budget(u, k, Fr('0.031'))
        b31s = 'nessuno' if b31 is None else f'{float(b31):.9f}'
        if b50 is None:
            print(f'    {k:>8} {float(u[k]):13.9f} {"<nessuno":>14} '
                  f'{"-":>12} {"-":>10}   (0,031: {b31s})')
            continue
        d = b50 - u[k]
        rel = d/u[k] if u[k] > 0 else Fr(0)
        print(f'    {k:>8} {float(u[k]):13.9f} {float(b50):14.9f} '
              f'{float(d):+12.2e} {float(rel):+10.2%}   (0,031: {b31s})')
    print('    confronto con i "zh target" del log:')
    print('      log: 0,025954 per 0,031 e 0,034499 per 0,050')

    print('\n    lo stesso a beta = 1,75 (soglie 0,031 e 0,050):')
    u75 = var['1.75', 'Rayleigh']['upper']
    f75 = recompute(u75)
    print(f'    FF = {float(f75):.12f}')
    for k in NAMES:
        v = dict(u75)
        v[k] = Fr(0)
        try:
            print(f'      {k:3s} azzerato -> {float(recompute(v)):.9f}')
        except OutOfDomain:
            print(f'      {k:3s} azzerato -> fuori dominio')
    for k in ('zh', 'R2', 'r3'):
        b = budget(u75, k, Fr('0.031'))
        print(f'      budget {k} per 0,031: '
              f'{"nessuno" if b is None else f"{float(b):.9f}"}'
              f'  (attuale {float(u75[k]):.9f})')

    # ------------------------------------------------ contenimento intervalli
    print('\n' + '='*78)
    print('[3] contenimento degli intervalli E10 in CFB/CFF4')
    baselines = {
        '1.75': parse_baseline(CERT/'assemble-cff4.log', '1.75',
                               head='CFF4 endpoints'),
    }
    for point, frac in (('1.8', '9/5'), ('1.85', '37/20'), ('1.9', '19/10')):
        baselines[point] = parse_baseline(
            CERT/'assemble-cfb.log', frac,
            head=f'CFB {frac} CFF4+CFF3 Temple')
    # A 2,0 il README dichiara che il bilancio E10 parte dagli ingressi
    # storici CFF4, non dalla griglia CFB.
    baselines['2.0'] = parse_baseline(CERT/'assemble-cff4.log', '2',
                                      head='CFF4 endpoints')
    SELECTED = {'1.75': 'Rayleigh', '1.8': 'Coda E12 e leve',
                '1.85': 'Rayleigh', '1.9': 'Rayleigh', '2.0': 'Temple'}
    bad = 0
    seen = 0
    for point in ('1.75', '1.8', '1.85', '1.9', '2.0'):
        label = SELECTED[point]
        old = baselines[point]
        new = var[point, label]['zp']
        print(f'\n  beta = {point}  (variante "{label}" contro baseline '
              f'{"CFF4" if point == "1.75" else "CFB"})')
        if not old:
            print('    baseline non trovata')
            continue
        for torus in sorted(old):
            for idx, what in ((0, 'Z'), (1, 'P')):
                o = old[torus][idx]
                n = new[torus][idx]
                ok = o[0] <= n[0] and n[1] <= o[1]
                seen += 1
                if not ok:
                    bad += 1
                print(f'    {what} {torus}  E10 [{float(n[0]):.9f}; '
                      f'{float(n[1]):.9f}]  dentro [{float(o[0]):.9f}; '
                      f'{float(o[1]):.9f}]? {ok}')
    print(f'\n    righe confrontate {seen}, violazioni {bad}')

    # contenimento per TUTTE le varianti disponibili a ogni beta
    print('\n  contenimento su tutte le varianti (non solo la selezionata):')
    tot = badall = 0
    for (point, label), blk in sorted(var.items()):
        old = baselines.get(point)
        if not old or not blk['zp']:
            continue
        ok = True
        for torus in old:
            for idx in (0, 1):
                o, n = old[torus][idx], blk['zp'][torus][idx]
                if not (o[0] <= n[0] and n[1] <= o[1]):
                    ok = False
        tot += 1
        badall += not ok
        if not ok:
            print(f'    VIOLAZIONE {point} {label}')
    print(f'    varianti controllate {tot}, con violazioni {badall}')

    # ---------------------------------------------------------- verdetto
    print('\n' + '='*78)
    print('[4] verdetto')
    for point, label, mine, target, lo, hi in verdicts:
        inside = num(ceil9(lo)) <= target <= num(ceil9(hi))
        print(f'    beta {point}: ricalcolo {ceil9(mine)} vs tabella '
              f'{float(target):.9f} -> '
              f'{"riprodotto" if inside else "NON riprodotto"}')
    # tutti i punti della tabella E10
    print('\n[5] tutte le righe TABLE di assemble-e10.log (finestra 9 dp)')
    nok = nbad = 0
    for (point, label), blk in sorted(var.items()):
        if blk['table'] is None:
            continue
        tlab, tff, marg = blk['table']
        u = blk['upper']
        try:
            lo, hi = window(u)
            inside = num(ceil9(lo)) <= num(tff) <= num(ceil9(hi))
            got = f'[{ceil9(lo)}; {ceil9(hi)}]'
        except OutOfDomain:
            inside = tff == 'None'
            got = 'fuori dominio'
        mok = None
        if marg:
            mok = True
            for i, (name, thr) in enumerate(THRESH):
                if i >= len(marg):
                    continue
                want = num(marg[i])
                wlo, whi = floor9(thr - hi), floor9(thr - lo)
                if not (num(wlo) <= want <= num(whi)):
                    mok = False
        nok += inside and (mok is not False)
        nbad += not (inside and (mok is not False))
        print(f'    {point:5s} {label:18s} tabella {tff:>11s}  '
              f'finestra {got:>24}  '
              f'{"OK" if inside else "NON OK"}'
              f'{"  margini OK" if mok else ("  margini NON OK" if mok is False else "")}')
    print(f'    righe con tabella nel ricalcolo: {nok}, fuori: {nbad}')


if __name__ == '__main__':
    main()
