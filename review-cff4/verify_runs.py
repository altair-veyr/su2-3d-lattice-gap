"""Confronto letterale delle diagnostiche riprodotte con quelle consegnate."""
from pathlib import Path
import re
import sys

here = Path(__file__).resolve().parent
author = here.parent / 'certify-ff'
repro = here if len(sys.argv) == 1 else Path(sys.argv[1])


def relevant(path, betas, plain=False):
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith(('neutral by energy', 'projected ')):
            rows.append(line)
        if re.match(r'^(prepared|baseline|beta|electric tail) (' + betas + r')(?= )', line):
            if plain and line.startswith('electric tail'):
                continue
            rows.append(line.replace(' r10 projection ', ' projection ') if plain else line)
    return sorted(rows)


assert relevant(author / 'temple-cff4.log', '7/4|3/2', True) == relevant(
    repro / 'plain.log', '7/4|3/2', True)
assert relevant(author / 'refined-temple-cff4.log', '7/4') == relevant(
    repro / 'translated.log', '7/4')
print('Temple: diagnostiche coincidenti cifra per cifra')

original = (author / 'assemble-cff4.log').read_text().split('\nMonte Carlo central')
actual = (repro / 'assembly-matched.log').read_text().split('\nMonte Carlo central')
assert [s.strip() for s in original[1:3]] == [s.strip() for s in actual[1:]]
print('Aggregazione: entrambi i blocchi coincidono cifra per cifra')
