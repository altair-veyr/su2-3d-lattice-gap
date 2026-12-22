"""RN2 checks. Run with -B and active assertions from any directory."""
import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import os
import re
import sys
import tempfile
import time
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
assert __debug__
ROOT = Path(__file__).resolve().parents[1]
C = ROOT / "cells-to-2"
S = ROOT / "seed-3x3"
OUT = C / "out_near2"
WORK = Path(__file__).resolve().parent
LIMIT = Q("0.055202157913")
CAP = Q("0.055126704135")
PAIRS = [(19860, 19945), (19945, 19990), (19990, 20000)]
GRID = 10**42

spec = importlib.util.spec_from_file_location(
    "tube_referee", ROOT/"review-tension-to-2/check.py")
tube = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tube)
conditions, decimal, log_bounds = tube.conditions, tube.decimal, tube.log_bounds
spectral, tube_checks = tube.spectral, tube.tube_checks


def load(path):
    return json.loads(path.read_text())


def box(low, high):
    return Q(math.floor(low * GRID), GRID), Q(math.ceil(high * GRID), GRID)


@lru_cache(None)
def character(n, x):
    """Enclose 2 I_(n+1)(x)/x using 36 positive terms and a geometric tail."""
    term = (x / 2)**n / math.factorial(n + 1)
    total = term
    for k in range(1, 36):
        term *= (x / 2)**2 / (k * (k + n + 1))
        total += term
    omitted = term * (x / 2)**2 / (36 * (37 + n))
    assert 0 < x <= 2
    return box(total, total + 2 * omitted)


def raw_den(gamma, x):
    """Upper bound for the raw denominator on the 36-face torus."""
    g2 = [Q(0)] * (2 * len(gamma) - 1)
    for i, a in enumerate(gamma):
        for j, b in enumerate(gamma):
            for k in range(abs(i-j), i+j+1, 2):
                g2[k] += a*b
    total = Q(0)
    cutoff = 32
    degree = len(g2)-1
    for m in range(cutoff + 1):
        low = high = Q(0)
        for k, a in enumerate(g2):
            for j in range(abs(m-k), m+k+1, 2):
                ends = sorted(a * (-1)**j * (j+1) * z for z in character(j, x))
                low += ends[0]
                high += ends[1]
        total += box(0, (max(abs(low), abs(high))/(m+1))**36)[1]
    # (j+1)*character(j,x) <= 2/j! for 0<x<=2, by the series.
    # Dropping 1/(m+1) weakens the majorant. Successive ratios <= 1/2.
    tail_base = 2 * len(g2) * sum(map(abs, g2)) / math.factorial(cutoff+1-degree)
    return total + box(0, 2*tail_base**36)[1]


def edge(ref, x, mid, c):
    z = [Q(ref[m]["Z_hi"]) for m in "01"]
    assert min(z) > 0
    h = sum(t*t for t in z) / 2
    assert Q(ref["beta"]) == x and Q(mid["beta"]) == c
    assert (mid["L"], mid["degree"]) == (6, 6)
    lo, hi = map(Q, mid["slope"])
    assert 0 < lo <= hi and mid["num_lo"] > 0
    tangent = (log_bounds(Q(mid["num_lo"]))[0]
               + 72*log_bounds(character(0, c)[0])[0]
               + c*(hi if x < c else lo)*log_bounds(x/c)[0])
    den = raw_den(list(map(Q, mid["gamma"])), x)
    return (2*log_bounds(h)[1] + 648*log_bounds(character(0, x)[1])[1]
            + 6*log_bounds(den)[1] - 6*tangent)


def cells():
    near = {19860: C/"out/1986/ref.json", 20000: S/"out_beta2/ref.json"}
    near.update({i: OUT/str(i)/"ref.json" for i in (19945, 19990)})
    old = (C/"out_n1810/SUMMARY_n1810.txt").read_text()
    archived = [tuple(map(int, row)) for row in re.findall(
        r"^PASS (\d+) (\d+) edges <= (\d+)e-12 (\d+)e-12", old, re.M)]
    assert len(archived) == 10 and archived[-1][:2] == (1986, 2000)
    summary = (OUT/"SUMMARY_near2.txt").read_text()
    recorded = [tuple(map(int, row)) for row in re.findall(
        r"^PASS (\d+) (\d+) width \S+ edges <= (\d+)e-12 (\d+)e-12 margin >= (\d+)e-12",
        summary, re.M)]
    assert [row[:2] for row in recorded] == PAIRS
    rows = [(10*a, 10*b, Q(max(l, r), 10**12)) for a,b,l,r in archived[:-1]]
    for a, b, left, right, margin in recorded:
        c = Q(a+b, 20000)
        mid = load(OUT/str(a)/"mid.json")
        values = [edge(load(near[i]), Q(i, 10000), mid, c) for i in (a,b)]
        for value, bound in zip(values, (left,right)):
            assert 0 <= Q(bound, 10**12)-value < Q(8, 10**12)
        top = max(values)
        assert Q(margin, 10**12) == LIMIT - Q(max(left, right), 10**12)
        print(f"[{a},{b}] centre {c}; rational edges <=",
              *(decimal(v, 12, math.ceil) for v in values),
              "margin >=", decimal(LIMIT-top, 12, math.floor), flush=True)
        rows.append((a,b,top))
        if b == 20000:
            width = Q(mid["slope"][1])-Q(mid["slope"][0])
            cost = 6*c*width*max(-log_bounds(Q(a,10000)/c)[0],
                                 log_bounds(Q(b,10000)/c)[1])
            assert cost < Q(2, 10**14)
            print("Last cell: using slope endpoints costs < 2e-14")
    assert rows[0][0] == 18000 and rows[-1][1] == 20000 and len(rows) == 12
    assert all(a < b and top <= CAP for a,b,top in rows)
    assert all(left[1] == right[0] for left,right in itertools.pairwise(rows))
    print("12 closed cells; uniform cap", CAP, flush=True)


def consequences():
    tube_checks()
    threshold = log_bounds((1+Q(".0284"))**2/(1+Q(".0284")**2))
    assert threshold[0] > LIMIT and threshold[1] < Q("0.055202157914")
    for x in (CAP, LIMIT):
        r, (finite, n), tail = spectral(x)
        mu = min(finite, tail)
        v, passes = conditions(r, mu, 6)
        assert all(passes)
        if x == CAP:
            assert mu > Q(".427831")
        print("seed", decimal(x, 12, math.ceil), "mu, 6mu lower",
              *(decimal(t, 12, math.floor) for t in (mu, 6*mu)),
              "r3,r6,r12 upper",
              *(decimal(t, 12, math.ceil) for t in v), "limiting n", n, flush=True)
    lam = log_bounds(1/(Q("12.9")*CAP))[0]
    print("SA conditional Prop. 18.7 and BH(b) sigma >",
          *(decimal(t/18, 12, math.floor) for t in (lam, lam+Q(".835"))))


def provenance():
    sys.path[:0] = [str(S), str(ROOT/"full-band-corrected/code")]
    from slice3 import T, orbit
    orbits = orbit(16, 0)
    n = sum(sum(s[0]) <= 8 for s,_ in orbits)
    assert len(orbits) == 15813 and sum(len(g) for _,g in orbits) == 142177
    seen_states = set()
    for state, group in orbits:
        translated = {T.translate(*state, dx, dy) for dx in range(3) for dy in range(3)}
        assert set(group) == translated and seen_states.isdisjoint(group)
        assert len(group) == len(translated) and min(group) == state
        seen_states.update(group)
    assert len(seen_states) == 142177
    expected = set(range(n, len(orbits)))
    files = [C/"run.py", C/"run_par_near2.py", *sorted(S.glob("*.py")),
             *sorted((ROOT/"full-band-corrected/code").glob("*.py"))]
    manifest = ROOT/"review-seed-3x3/inputs_seed3x3.sha256"
    matched = set()
    for line in manifest.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        path = (manifest.parent/name).resolve()
        if path in files:
            assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
            matched.add(path)
    assert len(matched) >= 12
    archival = ROOT/"review-cells-to-2/provenance.txt"
    for line in archival.read_text().splitlines():
        if re.match(r"^[0-9a-f]{64}  ", line):
            digest, name = line.split()
            assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest
    print("Previously reviewed source hashes matched:", len(matched),
          "; beta=2 and legacy archive inputs matched")
    code = b"".join(p.read_bytes() for p in files)
    jobs = (C/"jobs_near2.txt").read_text().splitlines()
    actual_jobs = [j for j in jobs if j and not j.startswith("#")]
    targets = []
    for i,j in PAIRS:
        folder = OUT/str(i)
        stage = hashlib.sha256(code+str((i,j,False,24)).encode()).hexdigest()
        flags = ["mid"]
        phases = ["mid"]
        if i != 19860:
            flags += ["bridge","ray","complete"] + [f"c{k}" for k in range(48)]
            phases += ["bridge","ray"] + [f"cls {k}" for k in range(48)]
        for flag in flags:
            name = flag if flag == "complete" else flag+".ok"
            assert (folder/name).read_text() == stage
        for phase in phases:
            label = phase.replace("cls ", "c")
            targets.append(f"osa11x_{i}_{label}|../cells-to-2/run_par_near2.py OUT {i} {j} {phase}")
            assert (OUT/"logs"/f"osa11x_{i}_{label}.done").exists()
        if i == 19860:
            continue
        b = Q(i,10000)
        bridge = folder/("bridge_"+str(b).replace("/","_")+".json")
        assert Q(load(bridge)["beta"]) == b
        tag = hashlib.sha256(str((8,16,24)).encode()+code+bridge.read_bytes()).hexdigest()[:20]
        for name in ("raw","ref","ray6"):
            data = load(folder/(name+".json"))
            assert Q(data["beta"]) == b
            if name == "ray6":
                assert (data["L"],data["degree"]) == (6,6) and data["mu_lo"] > 0
            else:
                assert tuple(data[k] for k in ("P","R","N","states","orbits")) == (8,16,11,142177,15813)
        assert {p.name for p in folder.glob("*.jsonl")} == {
            f"{tag}_{m}_{k}.jsonl" for m in range(2) for k in range(24)}
        for m in range(2):
            seen = set()
            for k in range(24):
                with (folder/f"{tag}_{m}_{k}.jsonl").open() as stream:
                    for line in stream:
                        index, row = json.loads(line)
                        assert index not in seen and index % 24 == k and len(row) == n
                        assert all(math.isfinite(a) and math.isfinite(b) and a <= b for a,b in row)
                        seen.add(index)
            assert seen == expected
        bundle = hashlib.sha256()
        for path in sorted([bridge, *folder.glob("*.jsonl"),
                            *(folder/name for name in ("raw.json","ref.json","ray6.json","mid.json"))]):
            bundle.update(path.name.encode()+b"\0"+hashlib.sha256(path.read_bytes()).digest())
        print(i, "stage", stage, "shards", tag, "Ritz", n,
              "rows/sign", len(expected), flush=True)
        print(i, "input/output bundle SHA256", bundle.hexdigest())
    assert len(actual_jobs) == 103 and sorted(actual_jobs) == sorted(targets)


def without_runtime(file):
    return {k:v for k,v in load(file).items() if k not in ("seconds","rss")}


def replay(i, mode):
    """Run the actual row/merge kernel with isolated output and read-only input shards."""
    sys.path[:0] = [str(S), str(ROOT/"full-band-corrected/code")]
    from refine import refine
    from finish import finish
    src = OUT/str(i)
    b = Q(i,10000)
    with tempfile.TemporaryDirectory(dir=WORK, prefix=f"replay-{i}-") as path:
        dest = Path(path)
        old = Path.cwd()
        try:
            os.chdir(dest)
            for filename in ("bridge_"+str(b).replace("/","_")+".json", "ray6.json"):
                (dest/filename).symlink_to(src/filename)
            code = (S/"slice3.py").read_text()
            namespace = {"__name__": "rn2_slice"}
            if mode == "merge":
                for shard in src.glob("*.jsonl"):
                    (dest/shard.name).symlink_to(shard)
                exec(compile(code, str(S/"slice3.py"), "exec"), namespace)
                tag = next(src.glob("*.jsonl")).name.split("_")[0]
                result = namespace["run"](b,8,16,job=("merge",24,dest,tag))
                (dest/"raw.json").write_text(json.dumps(result))
                refine(dest/"raw.json",dest/"ref.json")
                finish(dest/"ref.json",dest/"ray6.json")
                for name in ("raw.json","ref.json"):
                    assert without_runtime(src/name) == without_runtime(dest/name)
                print(i, "merge raw/ref exact except seconds/rss", flush=True)
            else:
                # Cover every column of selected full rows with a fresh amplitude cache.
                clause = "        for i,(s,_) in enumerate(orb[:n] if second else orb):"
                assert code.count(clause) == 1
                code = code.replace(clause, clause + "\n            if i not in selected: continue")
                namespace["selected"] = set()
                exec(compile(code, str(S/"slice3.py"), "exec"), namespace)
                for m, index in [(0, 98), (1, 8000), (0, 15812), (1, 15800)]:
                    k = index % 24
                    source = next(src.glob(f"*_{m}_{k}.jsonl"))
                    reference = next(row for row in map(json.loads,source.read_text().splitlines()) if row[0]==index)
                    namespace["selected"] = {index}
                    start = time.monotonic()
                    namespace["run"](b,8,16,job=((m,k),24,dest,"sample"))
                    rows = [json.loads(line) for line in (dest/f"sample_{m}_{k}.jsonl").read_text().splitlines()]
                    assert rows[-1] == reference
                    print(i, "sign", m, "row", index, "exact match;",
                          round(time.monotonic()-start,1), "s", flush=True)
        finally:
            os.chdir(old)


def centre():
    sys.path.insert(0, str(C))
    from run import ray
    with tempfile.TemporaryDirectory(dir=WORK, prefix="centre-19990-") as path:
        output = Path(path)/"mid.json"
        ray(Q(3999,2000),6,str(output))
        assert without_runtime(output) == without_runtime(OUT/"19990/mid.json")
    print("19990 centre ray and derivative exact except seconds/rss", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["audit","rows","merge","centre"], nargs="?", default="audit")
    parser.add_argument("node", type=int, choices=[19945,19990], nargs="?")
    args = parser.parse_args()
    if args.mode == "audit":
        cells()
        consequences()
        provenance()
    elif args.mode == "centre":
        centre()
    else:
        if args.node is None:
            parser.error("rows and merge require a node")
        replay(args.node, args.mode)
