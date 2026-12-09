#!/usr/bin/env python3
"""Riepilogo FF dai dati sufficienti salvati da analyze.py più controlli sui bin."""
import argparse
import ast
import json
import math
from pathlib import Path

import numpy as np

from ana import dbridge, sem
from runner import fname

BETAS = (1.0, 1.5, 1.508, 1.55, 1.6, 1.75, 2.0)
BRIDGES = ((4, 2, 2), (4, 4, 2), (4, 4, 4))
WEIGHTS = (4, 2, 1)


def checked_file(job):
    path = Path(fname(job))
    with path.open('rb') as stream:
        stream.seek(-min(256, path.stat().st_size), 2)
        if not stream.read().rstrip().splitlines()[-1].startswith(b'# cpu_s'):
            raise ValueError(f'File incompleto: {path}')
    return path


def direct():
    result = {}
    nodes = (np.polynomial.legendre.leggauss(8)[0] + 1) / 2
    for beta in (1.0, 1.5, 1.6, 2.0):
        estimates = []
        for axis, torus in enumerate(BRIDGES):
            job = dict(mode='B', N=[2 * n for n in torus], beta=beta, arg=axis)
            for node in nodes:
                for start in ('cold', 'hot'):
                    checked_file(dict(job, par=node, start=start))
            estimates.append(dbridge(job, 8, beta))
        result[str(beta)] = dict(
            delta=sum(w * row[0] for w, row in zip(WEIGHTS, estimates)),
            se=math.hypot(*(w * row[1] for w, row in zip(WEIGHTS, estimates))),
            bridges=estimates,
        )
    return result


def hot508():
    nodes, weights = np.polynomial.legendre.leggauss(8)

    def integrate(mode, torus, arg):
        stats = []
        for node in (nodes + 1) / 2:
            path = checked_file(dict(mode=mode, N=torus, beta=1.508, arg=arg,
                                     par=node, start='hot', dir='raw_508'))
            bins = np.loadtxt(path, usecols=1)
            bins = bins[len(bins) // 10:]
            stats.append((bins.mean(), sem(bins)))
        factor = 1.508 * (2 if mode == 'T' else 1)
        return (-factor * sum(w * v for w, (v, _) in zip(weights / 2, stats)),
                factor * math.hypot(*(w * e for w, (_, e) in zip(weights / 2, stats))))

    tori = (((2, 2, 2), (1, 3, 7)), (BRIDGES[0], (1, 2, 3, 6, 7)),
            (BRIDGES[1], (1, 4, 3, 5, 7)), (BRIDGES[2], (1, 3, 7)))
    twists = {str(torus): {mask: integrate('T', torus, mask) for mask in masks}
              for torus, masks in tori}
    bridges = [integrate('B', torus, axis) for axis, torus in enumerate(BRIDGES)]
    return [{torus: {mask: pair[i] for mask, pair in row.items()}
             for torus, row in twists.items()} for i in range(2)] + [
        [pair[i] for pair in bridges] for i in range(2)]


def summarize(raw, ns=20000):
    from analyze import derived

    logs, errors = ({ast.literal_eval(t): {int(m): v for m, v in row.items()}
                     for t, row in entries.items()} for entries in raw[:2])
    bridges, bridge_errors = raw[2:]
    central = derived(logs, bridges)
    rng = np.random.default_rng(408)
    samples = []
    for _ in range(ns):
        ls = {t: {m: v + errors[t][m] * rng.standard_normal() for m, v in row.items()}
              for t, row in logs.items()}
        ds = rng.normal(bridges, bridge_errors)
        samples.append(derived(ls, ds))
    # Il percentile empirico include i campioni fuori dominio come +infinito.
    upper = {k: sorted(s[k] for s in samples)[math.ceil(.975 * ns) - 1]
             for k in ('ffB', 'ffT')}
    ratios = {str(t): {m: (math.exp(v), math.exp(v) * errors[t][m])
                       for m, v in row.items()} for t, row in logs.items()}
    central = {k: central[k] for k in ('Dord', 'Dhat', 'R2', 'ffB', 'ffT')}
    for row in (central, upper):
        for k, v in row.items():
            if math.isinf(v):
                row[k] = '+inf'
    return dict(central=central, upper=upper, ratios=ratios)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bins', action='store_true', help='Analizza i bin sulla workstation')
    args = parser.parse_args()
    if args.bins:
        result = dict(direct=direct(), hot508=hot508())
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        primary = json.loads(Path('analysis_out.json').read_text())
        checks = json.loads(Path('checks_fl4.json').read_text())
        result = {str(beta): summarize(primary[str(beta)]['raw'])
                  for beta in sorted((*BETAS, 1.8, 1.9, 2.1, 2.2))}
        result['1.508 hot'] = summarize(checks['hot508'])
        print(json.dumps(result, indent=2, allow_nan=False))
