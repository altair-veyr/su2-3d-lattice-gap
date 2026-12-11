#!/usr/bin/env python3
"""Job (beta, Lx, Ly, Lt, chain) for the flux-box: runs ./hb3d_aniso with incremental saving and restart.  [numerico]
Usage: run_flux.py OUTDIR beta Lx Ly Lt chain nblocks [B=100] [therm=1000] [nor=1] [k=0] [levels=0,2,4] [alpha=0.5]
 -> OUTDIR/fx_{Lx}x{Ly}x{Lt}_b{beta}_c{chain}.jsonl (one line per block of B sweeps), OUTDIR/ckpt/*.bin (links+RNG, restart).
k=0: plaquette only (jobs for n_S(tau)); k>0: Polyakov/glueball correlators every k sweeps.
Re-launch with a larger nblocks to extend the statistics (B, k, levels and therm must stay the same).
Each (beta,Lx,Ly,Lt,chain) has its own seed."""
import sys, struct, subprocess
from pathlib import Path
here = Path(__file__).resolve().parent
a = sys.argv[1:]
out = Path(a[0]); beta = float(a[1]); Lx, Ly, Lt, chain, nblocks = (int(v) for v in a[2:7])
B = int(a[7]) if len(a) > 7 else 100
therm = int(a[8]) if len(a) > 8 else 1000
nor = int(a[9]) if len(a) > 9 else 1
k = int(a[10]) if len(a) > 10 else 0
levels = a[11] if len(a) > 11 else "0,2,4"
alpha = a[12] if len(a) > 12 else "0.5"
exe = here / "hb3d_aniso"
if not exe.exists():
    subprocess.run(["gcc", "-O3", "-march=native", "-o", str(exe), str(here / "hb3d_aniso.c"), "-lm"], check=True)
(out / "ckpt").mkdir(parents=True, exist_ok=True)
tag = f"fx_{Lx}x{Ly}x{Lt}_b{beta:.4f}_c{chain}"
jf, ck = out / f"{tag}.jsonl", out / "ckpt" / f"{tag}.bin"
seed = chain + 1000 * round(beta * 1e4) + 10**9 * (Lx * 10000 + Ly * 100 + Lt)
done = None
if ck.exists():
    with open(ck, "rb") as f:
        x_, y_, t_, b_, d_ = struct.unpack("5i", f.read(20))
    if (x_, y_, t_, b_) == (Lx, Ly, Lt, B):
        done = d_
    else:
        sys.exit(f"checkpoint {ck} has dims/B ({x_},{y_},{t_},{b_}) different from the request: remove it or the jsonl")
if done is None:
    if jf.exists(): jf.unlink()
else:  # keep only the lines covered by the checkpoint
    lines = jf.read_text().splitlines() if jf.exists() else []
    jf.write_text("".join(l + "\n" for l in lines[:done]))
subprocess.run([str(exe), f"{beta:.6f}", str(Lx), str(Ly), str(Lt), str(seed), str(nblocks), str(B), str(therm), str(nor), str(k), str(jf), str(ck), levels, alpha], check=True)
