"""Adapter that runs the target implementation in a separate process."""
from fractions import Fraction
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "seed-reimpl"))
from amplitudes import Multiplier, product, single
from ivl import I
from lattice import Torus


def main():
    results = []
    for mode,dims,payload in json.load(sys.stdin):
        g = Torus(*dims)
        if mode == "single":
            labels,xs,coefficients,face = payload
            multiplier = Multiplier([I(Fraction(c)) for c in coefficients])
            results.append([[r.lo,r.hi] for r in single(g,(labels,xs),multiplier,face)])
        else:
            a,b = payload
            results.append([[labels,xs,str(s),str(d)]
                            for labels,xs,(s,d) in product(g,a,b)])
    json.dump(results,sys.stdout)


if __name__ == "__main__":
    main()
