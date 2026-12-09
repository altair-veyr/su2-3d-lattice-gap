#!/usr/bin/env python3
"""RE10: conteggio indipendente dei grafi di parita' neutri su 2x4 a E=6,8,10.

Ricostruisce la griglia 2 (larghezza) x 4 (altezza) da zero e conta i
sottoinsiemi di esattamente `energy` link con grado pari a ogni vertice e
carica di avvolgimento nulla (parita' delle somme lungo le due cuciture).
Serve a controllare le righe "parity graphs 6/8/10 -> 24/50/24" di
purity-parallel-1.8-e10.log e la frase del README sui 24 grafi a E=10.
"""
from itertools import combinations

W, H = 2, 4
AREA = W*H
LINKS = 2*AREA


def xy(v):
    return v % W, v // W


def vid(x, y):
    return (y % H)*W + x % W


def ends(e):
    v = e//2
    x, y = xy(v)
    return (v, vid(x+1, y)) if e % 2 == 0 else (v, vid(x, y+1))


ENDS = [ends(e) for e in range(LINKS)]
# Cuciture duali: bit 0 = parita' dei link orizzontali con x = W-1,
# bit 1 = parita' dei link verticali con y = H-1. La carica e' il vettore dei
# due bit e deve essere nulla in entrambe le componenti.
SEAM = [(1 if xy(e//2)[0] == W-1 else 0) if e % 2 == 0
        else (2 if xy(e//2)[1] == H-1 else 0) for e in range(LINKS)]


def neutral(edges):
    deg = [0]*AREA
    for e in edges:
        a, b = ENDS[e]
        deg[a] += 1
        deg[b] += 1
    if any(d % 2 for d in deg):
        return False
    charge = 0
    for e in edges:
        charge ^= SEAM[e]
    return charge == 0


def main():
    print(f'griglia {W}x{H}: {AREA} vertici, {LINKS} link')
    for energy in (6, 8, 10):
        total = 0
        for edges in combinations(range(LINKS), energy):
            if neutral(edges):
                total += 1
        print(f'  E={energy:2d}: grafi di parita\' neutri = {total}')
    print('  log purity-parallel-1.8-e10.log: 6 -> 24, 8 -> 50, 10 -> 24')


if __name__ == '__main__':
    main()
