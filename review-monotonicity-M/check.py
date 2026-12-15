"""Independent finite Ising enumeration and diagnostics on stored MC bins."""
from collections import Counter
from itertools import product
from pathlib import Path
import re

import numpy as np
from scipy.special import ive

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "monotonicity-M/mc/raw"


def ising_counts(size, twist_x=0, twist_y=0):
    """Count states by broken bonds, retaining both periodic bonds for size 2."""
    states = np.arange(2 ** (size * size), dtype=np.int64)
    spins = 1 - 2 * ((states[:, None] >> np.arange(size * size)) & 1)
    spins = spins.reshape(-1, size, size)
    horizontal = spins * np.roll(spins, -1, axis=2)
    vertical = spins * np.roll(spins, -1, axis=1)
    horizontal[:, :, -1] *= (-1) ** twist_x
    vertical[:, -1, :] *= (-1) ** twist_y
    broken = (horizontal < 0).sum(axis=(1, 2)) + (vertical < 0).sum(axis=(1, 2))
    return Counter(broken)


def ising_logz(counts, size, coupling):
    return 2 * size**2 * coupling + np.log(
        sum(number * np.exp(-2 * coupling * broken) for broken, number in counts.items())
    )


def block_error(chains, block):
    """Batch means within chains, then combine with retained-bin weights."""
    batches = [x[:len(x) // block * block].reshape(-1, block).mean(1) for x in chains]
    if min(map(len, batches)) < 2:
        return np.nan
    variance = sum(len(x) * x.var(ddof=1) for x in batches)
    return np.sqrt(variance) / sum(map(len, batches))


def lag_one(chains):
    numerator = denominator = 0.0
    for chain in chains:
        centered = chain - chain.mean()
        numerator += centered[:-1] @ centered[1:]
        denominator += centered @ centered
    return numerator / denominator


def load_chains(size, beta):
    base = RAW / f"e_{size}_{beta:g}.txt"
    paths = [base, base.with_name(f"{base.stem}_b.txt")]
    chains = []
    for path in paths:
        if path.is_file():
            with path.open() as stream:
                header = stream.readline()
            seed = int(re.search(r"seed=(\d+)", header)[1])
            data = 1 - np.loadtxt(path, ndmin=2)
            assert data.shape[1] == 2 and np.isfinite(data).all()
            chains.append((seed, data))
    return chains


def main():
    print("ISING: exact counts through eight broken bonds, independent enumeration")
    for size in (2, 3, 4):
        counts = ising_counts(size)
        print(f"N={size}: {sorted((int(k), v) for k, v in counts.items() if k <= 8)}")
    print("ISING: numeric log(Z_tw/Z_PP) at K=0.54, all twists, N=4")
    logz = [ising_logz(ising_counts(4, x, y), 4, 0.54) for x, y in product((0, 1), repeat=2)]
    print(np.array(logz) - logz[0])

    print("\nMC: energies in units 1e-6 for SE and (a-b), bin units for blocking")
    print(" N beta Nbins per seed   lag1(a)  SE(a): b=1,2,4,8,16,32,64   (a-b) +/- paired SE")
    datasets = {}
    blocks = (1, 2, 4, 8, 16, 32, 64)
    for path in sorted(RAW.glob("e_*_*.txt")):
        if path.stem.endswith("_b"):
            continue
        _, size, beta = path.stem.split("_")
        size, beta = int(size), float(beta)
        chains = load_chains(size, beta)
        datasets[size, beta] = chains
        ea = [data[:, 0] for _, data in chains]
        paired = [data[:, 0] - data[:, 1] for _, data in chains]
        sizes = "+".join(str(len(x)) for x in ea)
        errors = " ".join(f"{block_error(ea, b)*1e6:5.2f}" for b in blocks)
        paired_se = max(block_error(paired, b) for b in blocks[:5])
        print(f"{size:2} {beta:4.2f} {sizes:>9} {lag_one(ea):+8.3f} {errors}  "
              f"{np.concatenate(paired).mean()*1e6:+6.2f} +/- {paired_se*1e6:5.2f}")
        if len(chains) > 1:
            for seed, data in chains:
                x = data[:, 0]
                se = max(block_error([x], b) for b in blocks[:5])
                print(f"   seed {seed}: e(a)={x.mean():.9f}, SE={se*1e6:.2f} (1e-6), bins={len(x)}")
    print("\nMC: contrasts at t=1.6, batch sizes 1..16 bins, errors in 1e-6")
    for size, ref, beta in ((4, 8, 2.5), (6, 12, 3.75)):
        chains = [[d[:, 0] for _, d in datasets[n, beta]] for n in (size, ref)]
        means = [np.concatenate(a).mean() for a in chains]
        errors = [max(block_error(a, b) for b in blocks[:5]) for a in chains]
        diff, se = means[1] - means[0], np.hypot(*errors)
        print(f"N={size}, Nref={ref}, beta={beta}: {diff*1e6:+.2f} +/- {se*1e6:.2f} ({diff/se:.2f} SE)")

    print("\nBessel table: sampled interpolation error on x=[0,15] (numeric)")
    x = np.arange(15 * 1024 + 1) / 1024
    mid = (x[1:] + x[:-1]) / 2
    table = np.zeros_like(x)
    table[1:] = ive(2, x[1:]) / ive(1, x[1:])
    error = np.abs((table[1:] + table[:-1]) / 2 - ive(2, mid) / ive(1, mid))
    print(f"max midpoint error in I2/I1: {error.max():.3e}")


if __name__ == "__main__":
    main()
