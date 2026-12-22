"""Audit the archived 1810 inputs and re-evaluate the two affected cells."""
import hashlib
import json
from pathlib import Path
import runpy

from check import ROOT, Q, ceil, decimal, log_bounds

BASE = ROOT / "cells-to-2"
ARCHIVE = BASE / "out_n1810"
# Reuse the previous referee's denominator and Bessel bounds, with independent
# rational logarithms from this review. Importing the script only defines functions.
previous = runpy.run_path(str(ROOT / "review-cells-to-2/indep_cells.py"))
den_hi, c0 = previous["den_hi"], previous["C0"]
SEED = ROOT / "seed-3x3"


def read(path):
    return json.loads(path.read_text())


def node(i, ref_path, ray_path):
    ref, ray = read(ref_path), read(ray_path)
    assert Q(ref["beta"]) == Q(ray["beta"]) == Q(i, 1000)
    assert ray["L"] == 6 and ray["mu_lo"] > 0
    if i != 1800:
        assert (ref["P"], ref["R"], ref["N"], ref["states"], ray["degree"]) == (8, 16, 11, 142177, 6)
    u, t = (Q(ref[k]["Z_hi"]) for k in ("0", "1"))
    assert u > 0 and t > 0
    h = (u*u+t*t)/2
    return h, 2*log_bounds(h)[1] - 6*log_bounds(Q(ray["mu_lo"]))[0]


def endpoint(h, beta, center, mid, gamma):
    den = den_hi(gamma, beta)[0]
    slope = Q(mid["slope"][beta < center])
    tangent = (log_bounds(Q(mid["num_lo"]))[0] + 72*log_bounds(c0(center)[0])[0]
               + center*slope*log_bounds(beta/center)[0])
    return 2*log_bounds(h)[1] + 432*log_bounds(c0(beta)[1])[1] + 6*log_bounds(den)[1] - 6*tangent


def main():
    job_lines = (BASE / "jobs_n1810.txt").read_text().splitlines()
    jobs = [line.split("|") for line in job_lines if not line.startswith("#")]
    phases = ["bridge", "ray", "mid", *(f"cls {k}" for k in range(48))]
    names = ["bridge", "ray", "mid", *(f"c{k}" for k in range(48))]
    assert jobs == [[f"osa11n_1810_{name}", f"../cells-to-2/run_par_n1810.py OUT 1810 1827 {phase}"]
                    for name, phase in zip(names, phases)]
    print("Queue list: 51 expected unique jobs.")
    old = read(BASE / "out/1810/mid.json")
    new = read(ARCHIVE / "mid.json")
    fields = {k for k in old.keys() | new.keys() if old.get(k) != new.get(k)}
    print("Changed mid fields:", ", ".join(sorted(fields)))
    assert fields == {"rss", "seconds"}
    for name in ("ref.json", "ray6.json", "mid.json", "SUMMARY_n1810.txt", "out_n1810.chain.log"):
        print(hashlib.sha256((ARCHIVE / name).read_bytes()).hexdigest(), name)
    n1810 = node(1810, ARCHIVE / "ref.json", ARCHIVE / "ray6.json")
    print("1810 e(3) <=", decimal(n1810[1], 12, ceil))
    n1800 = node(1800, SEED / "plus18.json", SEED / "ray18.json")
    n1827 = node(1827, BASE / "out/1827/ref.json", BASE / "out/1827/ray6.json")
    cells = [(1800, 1810, n1800, n1810, read(BASE / "mid1805.json"), ("0.049516", "0.009712")),
             (1810, 1827, n1810, n1827, new, ("0.016530", "0.015817"))]
    for i, j, left, right, mid, ceilings in cells:
        center = Q(i+j, 2000)
        assert Q(mid["beta"]) == center and mid["L"] == 6
        assert mid["degree"] == (5 if i == 1800 else 6)
        assert 0 < Q(mid["slope"][0]) <= Q(mid["slope"][1]) and mid["num_lo"] > 0
        gamma = list(map(Q, mid["gamma"]))
        bounds = [endpoint(data[0], Q(k, 1000), center, mid, gamma)
                  for k, data in ((i, left), (j, right))]
        assert all(bound <= Q(cap) for bound, cap in zip(bounds, ceilings))
        print(i, j, "endpoint upper bounds", *(decimal(b, 12, ceil) for b in bounds))


if __name__ == "__main__":
    main()
