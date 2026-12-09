#!/usr/bin/env python3
"""Job (beta, N, chain) for the delta-map: runs ./hb3d with incremental saving and restart.  [numerico]
Usage: run_job.py OUTDIR beta N chain nblocks [B=100] [therm=1000] [nor=1]
 -> OUTDIR/dm_N{N}_b{beta}_c{chain}.jsonl  (one line per block of B sweeps), OUTDIR/ckpt/*.bin (links+RNG, for restart).
Each (beta,N,chain) gets its own RNG seed (no common random numbers across beta: errors stay independent).
Re-launch with a larger nblocks to extend the statistics (B and therm must stay the same)."""
import sys, os, struct, subprocess
from pathlib import Path
here = Path(__file__).resolve().parent
out, beta, N, chain, nblocks = Path(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
B = int(sys.argv[6]) if len(sys.argv) > 6 else 100
therm = int(sys.argv[7]) if len(sys.argv) > 7 else 1000
nor = int(sys.argv[8]) if len(sys.argv) > 8 else 1
exe = here / "hb3d"
if not exe.exists():
    subprocess.run(["gcc", "-O3", "-march=native", "-o", str(exe), str(here / "hb3d.c"), "-lm"], check=True)
(out / "ckpt").mkdir(parents=True, exist_ok=True)
tag = f"dm_N{N:02d}_b{beta:.4f}_c{chain}"
jf, ck = out / f"{tag}.jsonl", out / "ckpt" / f"{tag}.bin"
seed = chain + 1000 * round(beta * 1e4) + 10**9 * N
done = None
if ck.exists():
    with open(ck, "rb") as f:
        n_, b_, d_ = struct.unpack("3i", f.read(12))
    if n_ == N and b_ == B:
        done = d_
    else:
        sys.exit(f"checkpoint {ck} has N={n_},B={b_}: B/N changed, remove it or the jsonl")
if done is None:
    if jf.exists(): jf.unlink()
else:  # keep only the lines covered by the checkpoint
    lines = jf.read_text().splitlines() if jf.exists() else []
    jf.write_text("".join(l + "\n" for l in lines[:done]))
subprocess.run([str(exe), f"{beta:.6f}", str(N), str(seed), str(nblocks), str(B), str(therm), str(nor), str(jf), str(ck)], check=True)
