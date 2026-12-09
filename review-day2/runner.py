#!/usr/bin/env python3
"""Lancia una lista di job flux4 (json: lista di dict) con N processi, saltando i file gia' completi.
uso: runner.py jobs.json NPROC"""
import json, sys, os, subprocess, concurrent.futures as cf
def fname(j):
    return "%s/%s_N%d-%d-%d_b%s_a%d_p%.5f_%s.txt" % (j.get("dir","raw"), j["mode"], *j["N"], j["beta"], j["arg"], j["par"], j["start"])
def done(fn):
    try:
        return open(fn).read().rstrip().split("\n")[-1].startswith("# cpu_s")
    except Exception:
        return False
def run(j):
    fn = fname(j)
    if done(fn): return fn
    cmd = ["nice", "-n", "5", "./flux4", j["mode"], *map(str, j["N"]), str(j["beta"]), "%.10g" % j["par"], str(j["arg"]),
           str(j["ntherm"]), str(j["nmeas"]), str(j["bs"]), str(j.get("nor", 3)), str(j["seed"]), fn]
    if j["start"] == "hot": cmd.append("hot")
    subprocess.run(cmd, check=True, env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"))
    return fn
if __name__ == "__main__":
    jobs = json.load(open(sys.argv[1])); n = int(sys.argv[2])
    [os.makedirs(d, exist_ok=True) for d in {j.get("dir","raw") for j in jobs}]
    with cf.ThreadPoolExecutor(n) as ex:
        for k, fn in enumerate(ex.map(run, jobs)):
            if k % 20 == 0: print(k, len(jobs), fn, flush=True)
