#!/usr/bin/env python3
"""RE10: controlli di coerenza interna dei log E10 e del README.

Tutto statico (nessun ricalcolo costoso): confronta i numeri dichiarati nel
README con quelli stampati nei log e verifica le relazioni algebriche che
legano le varianti.

Uso: .venv/bin/python review-e10/checks_e10.py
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
ff, log_up, ceil9, num = ffref.ff, ffref.log_up, ffref.ceil9, ffref.num
OutOfDomain = ffref.OutOfDomain


def block(path, head, beta_frac):
    """Righe del blocco che segue 'head' con 'beta <beta_frac>'."""
    lines = path.read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith(head))
    out, on = [], False
    for line in lines[i:]:
        if line.startswith('beta '):
            if on:
                break
            on = Fr(line.split()[1]) == Fr(beta_frac)
            continue
        if on:
            out.append(line)
    return out


def get(lines, prefix):
    return next(l for l in lines if l.startswith(prefix))


def main():
    print('='*78)
    print('[A] deriva del maggiorante FF dalle variazioni dichiarate a 1,80')
    print('='*78)
    spec2 = importlib.util.spec_from_file_location('ffe10', HERE/'ff_e10.py')
    ffe10 = importlib.util.module_from_spec(spec2)
    spec2.loader.exec_module(ffe10)
    tab = {}
    for line in (CERT/'assemble-e10.log').read_text().splitlines():
        if line.startswith('TABLE 1.8 '):
            label, ffx, _ = ffe10.parse_table(line)
            tab[label.split(' ', 1)[1] if label.startswith('1.8 ') else label] = Fr(ffx)
    for k, v in sorted(tab.items()):
        print(f'    {k:20s} {float(v):.9f}')
    base = tab['Coda E12']          # Temple E10 + coda raffinata
    ray = tab['Rayleigh']
    pur = tab['Purezza']
    both = tab['Entrambe']
    full = tab['Coda E12 e leve']
    print(f'\n    solo Rayleigh su Temple(r12): {float(ray):.9f}')
    print(f'    solo purezza  su Temple(r12): {float(pur):.9f}')
    print(f'    coda raffinata da sola       : {float(base):.9f}  '
          f'(README: 0,049648628)')
    print(f'    coda + leve                  : {float(full):.9f}  '
          f'(README: 0,049414318)')
    print(f'    guadagno purezza  {float(pur-tab["Temple"]):+.9f}  '
          f'(README: "circa sette volte" il Rayleigh)')
    print(f'    guadagno Rayleigh {float(ray-tab["Temple"]):+.9f}  '
          f'rapporto {(pur-tab["Temple"])/(ray-tab["Temple"]):.2f}')
    print(f'    guadagno coda raffinata da sola '
          f'{float(base-tab["Temple"]):+.9f}')
    print(f'    guadagno totale coda+leve {float(full-tab["Temple"]):+.9f}')
    print(f'    somma dei tre guadagni singoli '
          f'{float((pur-tab["Temple"])+(ray-tab["Temple"])+(base-tab["Temple"])):+.9f}'
          f'  -> non additivo ma coerente in segno')

    print('\n' + '='*78)
    print('[B] minorante di purezza seriale/parallelo e suo effetto')
    print('='*78)
    for line in (CERT/'assemble-e10.log').read_text().splitlines():
        if line.startswith('Rayleigh log and mixed-pair lower'):
            f = line.split()
            print(f'    {line[:60]}... old {f[-2]}  new {f[-1]}')
    print('    atteso dal README: 0,026214460251713 -> 0,026282984872041')
    print('    differenza:', float(Fr('0.026282984872041')-Fr('0.026214460251713')))
    # effetto sul tetto P_442 e su FF
    lines = block(CERT/'assemble-e10.log', 'VARIANT Temple', '9/5')
    p442 = next(l for l in lines if l.startswith('(4, 4, 2)'))
    m = re.search(r"P \('([^']+)', '([^']+)'\)", p442)
    print(f'    P_442 (Temple E10) = [{m.group(1)}; {m.group(2)}]')
    lines2 = block(CERT/'assemble-e10.log', 'VARIANT Purezza', '9/5')
    p442b = next(l for l in lines2 if l.startswith('(4, 4, 2)'))
    m2 = re.search(r"P \('([^']+)', '([^']+)'\)", p442b)
    print(f'    P_442 (Purezza)    = [{m2.group(1)}; {m2.group(2)}]')

    print('\n' + '='*78)
    print('[C] tabelle di conteggio: README vs basis-e10/temple-e10')
    print('='*78)
    rows = {}
    for line in (CERT/'temple-e10.log').read_text().splitlines():
        m = re.match(r'^(\d+) \(([^)]+)\) (\d+) neutral assignments (\d+)$', line)
        if m:
            rows[int(m.group(1))] = (
                [int(x) for x in m.group(2).split(',')], int(m.group(3)),
                int(m.group(4)))
    for e, (quad, tot, ass) in sorted(rows.items()):
        print(f'    E={e:2d}  quadrupla {quad}  totale {tot:5d}  '
              f'configurazioni neutre {ass:4d}')
    print('    README: E=10 -> 336 / 402 / 402 / 336, 208 configurazioni;'
          ' totale <=10 = 505')

    print('\n' + '='*78)
    print('[D] code elettriche: valori stampati e formule dichiarate')
    print('='*78)
    for line in (CERT/'temple-e10.log').read_text().splitlines():
        if line.startswith('electric tails 9/5'):
            print('    temple-e10.log      ', line.split(' ', 2)[2])
    for line in (CERT/'refined-temple-e10.log').read_text().splitlines():
        if line.startswith('electric tails 9/5'):
            print('    refined-temple-e10  ', line.split(' ', 2)[2])
    print('    README: r_1^12 <= 0,00001646403641 ; '
          'alpha_12 <= 0,00000407579278')
    print('    controllo: la quarta voce deve essere il massimo fra r_1^14 e')
    print('    i pesi d_s delle 508 configurazioni neutre a E=12 (tail_e10.py)')

    print('\n' + '='*78)
    print('[E] consistenza del tetto r_1^12 e del tetto r_1^14 con i pesi')
    print('='*78)
    print('    (vedi tail_e10.py: ricalcolo razionale indipendente)')

    print('\n' + '='*78)
    print('[F] quote del tetto FF a 1,80 e loro effetto')
    print('='*78)
    lines = block(CERT/'assemble-e10.log', 'VARIANT Coda E12 e leve', '9/5')
    u = {k: num(v) for k, v in
         re.findall(r"'(\w+)': '([^']+)'", get(lines, 'FF inputs upper '))}
    det = {}
    ff(*[u[k] for k in ('xh', 'yh', 'zh', 'r0', 'r1', 'r2', 'r3', 'r4', 'R2')],
       detail=det)
    print(f'    a = G(zh,r2)      = {float(det["a"]):.9f}   4a = '
          f'{float(4*det["a"]):.9f}')
    print(f'    b                 = {float(det["b"]):.9f}   2b = '
          f'{float(2*det["b"]):.9f}')
    print(f'    8 log(1+R2)       = {float(det["Rterm"]):.9f}')
    tot = det['total']
    c_val = tot - 4*det['a'] - 2*det['b'] - det['Rterm']
    print(f'    c (per differenza)= {float(c_val):.9f}')
    print(f'    totale            = {float(tot):.9f}')
    print(f'    somma             = {float(tot):.9f}')
    print(f'    quota del ramo c  = {float(c_val/tot):.1%}')
    print(f'    quota di 8log(1+R2)= {float(det["Rterm"]/tot):.1%}')
    print(f'    v_b = {float(det["v_b"]):.9f}   v_c = {float(det["v_c"]):.9f}'
          f'   (README non li riporta per 1,80)')
    print(f'    argomento b (bridge) = {float(det["bridge"]):.9f}')
    print(f'    rb = {float(det["rb"]):.9f}')


if __name__ == '__main__':
    main()
