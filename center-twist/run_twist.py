#!/usr/bin/env python3
"""One job (beta, torus, twist mode, lambda, chain) of the centre-twist measurement: runs ./hb3d_twist with incremental saving and restart. [numerico]
Usage: run_twist.py OUTDIR beta Lx Ly Lt mode lam chain nblocks [B=100] [therm=1000] [nor=1]
 -> OUTDIR/tw_{Lx}x{Ly}x{Lt}_m{mode}_b{beta}_l{lam}_c{chain}.jsonl (one line per block of B sweeps), OUTDIR/ckpt/*.bin (links+RNG, restart).
mode: 1 = twist in the (x,t) plane (stack of Ly plaquettes), 2 = (y,t) plane (Lx plaquettes), 3 = both; lam = coefficient of the stack
plaquettes (1 = untwisted, -1 = twisted).  Every (beta, torus, mode, lam, chain) has its own seed (independent nodes).
Re-launch with a larger nblocks to extend the statistics (B and therm must stay the same).  Same structure as delta-map/run_job.py."""
import sys, os, struct, subprocess
from pathlib import Path
here = Path(__file__).resolve().parent
out = Path(sys.argv[1]); beta = float(sys.argv[2]); Lx, Ly, Lt, mode = (int(v) for v in sys.argv[3:7]); lam = float(sys.argv[7])
chain, nblocks = int(sys.argv[8]), int(sys.argv[9])
B = int(sys.argv[10]) if len(sys.argv) > 10 else 100
therm = int(sys.argv[11]) if len(sys.argv) > 11 else 1000
nor = int(sys.argv[12]) if len(sys.argv) > 12 else 1
exe = here / "hb3d_twist"
if not exe.exists():
    subprocess.run(["gcc", "-O3", "-march=native", "-o", str(exe), str(here / "hb3d_twist.c"), "-lm"], check=True)
(out / "ckpt").mkdir(parents=True, exist_ok=True)
tag = f"tw_{Lx}x{Ly}x{Lt}_m{mode}_b{beta:.4f}_l{lam:+.4f}_c{chain}"
jf, ck = out / f"{tag}.jsonl", out / "ckpt" / f"{tag}.bin"
seed = (chain + 100 * round((lam + 2) * 1e4) + 10**7 * mode + 10**8 * (Lx + 64 * Ly + 4096 * Lt) + 10**14 * round(beta * 1e4)) % (2**63)
done = None
if ck.exists():
    with open(ck, "rb") as f:
        h = struct.unpack("6i", f.read(24))
    if h[:5] == (Lx, Ly, Lt, mode, B):
        done = h[5]
    else:
        sys.exit(f"checkpoint {ck} has header {h}: torus/mode/B changed, remove it or the jsonl")
if done is None:
    if jf.exists(): jf.unlink()
else:  # keep only the lines covered by the checkpoint
    lines = jf.read_text().splitlines() if jf.exists() else []
    jf.write_text("".join(l + "\n" for l in lines[:done]))
subprocess.run([str(exe), f"{beta:.6f}", str(Lx), str(Ly), str(Lt), str(mode), f"{lam:.6f}", str(seed), str(nblocks), str(B), str(therm), str(nor),
                str(jf), str(ck)], check=True)
