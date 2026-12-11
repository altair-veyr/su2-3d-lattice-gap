#!/usr/bin/env python3
"""Recompute tube statistics and check sensitivity to within-chain blocking."""
from collections import defaultdict
from pathlib import Path
import re

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tube-lemma" / "out"
NAME = re.compile(r"n(\d+)_l(\d+)_w(\d+)_v(\d+)_s(\d+)\.txt")
BLOCKS = (1, 4, 8, 16, 32)
BUDGET = 459 / 140000


def load_chains():
    groups = defaultdict(list)
    for path in sorted(DATA.glob("n*_s*.txt")):
        n, lm, width, variant, seed = map(int, NAME.fullmatch(path.name).groups())
        with path.open() as stream:
            header = stream.readline()
            settings = dict(re.findall(r"(\w+)=([^ ]+)", header.strip()))
            assert int(settings["seed"]) == seed
            assert int(settings["nsep"]) == 5
            chain = np.loadtxt(stream, ndmin=2)
        assert chain.shape[1] == 5 and np.isfinite(chain).all()
        groups[n, lm, width, variant].append((int(settings["nmeas"]), chain))
    return groups


def block_error(chains, block):
    """Weighted chain means, estimating their variance from complete batch means."""
    total = sum(len(chain) for chain in chains)
    variance = 0.0
    for chain in chains:
        batches = len(chain) // block
        if batches < 4:
            return np.nan
        means = chain[:batches * block].reshape(batches, block).mean(axis=1)
        variance += (len(chain) / total) ** 2 * means.var(ddof=1) / batches
    return np.sqrt(variance)


def autocorrelation(chains, lag):
    """Within-chain normalized lag covariance, pooled after centering each run."""
    centered = [chain - chain.mean() for chain in chains]
    cross = sum(chain[:-lag] @ chain[lag:] for chain in centered)
    left = sum(chain[:-lag] @ chain[:-lag] for chain in centered)
    right = sum(chain[lag:] @ chain[lag:] for chain in centered)
    return cross / np.sqrt(left * right) if left * right else np.nan


def fmt(values):
    return "/".join(f"{value:.5g}" for value in values)


def summarize(label, entries):
    data = [chain for _, chain in entries]
    joined = np.vstack(data)
    half_diff = [chain[:, 0] - chain[:, 1] for chain in data]
    costs = [chain[:, :2].mean(axis=1) for chain in data]
    exponentials = [np.exp(-cost) for cost in costs]
    pooled_cost = np.concatenate(costs)
    noise = np.concatenate(half_diff).var(ddof=1) / 4
    correction = np.exp(-noise / 2)
    ratios = [correction * arr for arr in exponentials]
    corrected = correction * np.exp(-pooled_cost).mean()
    errors_cost = [block_error(costs, block) for block in BLOCKS]
    errors_r = [block_error(ratios, block) for block in BLOCKS]
    print(f"{label} N={len(joined)} lengths={fmt(map(len, data))}"
          f" nmeas={fmt(sorted({size for size, _ in entries}))}"
          f" J={pooled_cost.mean():.6f} SE_J={fmt(errors_cost)}"
          f" r_raw={np.exp(-pooled_cost).mean():.6f}"
          f" r_corr={corrected:.6f} SE_r={fmt(errors_r)}")
    print(f"  rho1/5(J)={fmt(autocorrelation(costs, lag) for lag in (1, 5))}"
          f" rho1/5(r)={fmt(autocorrelation(ratios, lag) for lag in (1, 5))}"
          f" A-B={np.concatenate(half_diff).mean():+.6f}"
          f" SE_A-B={fmt(block_error(half_diff, block) for block in BLOCKS)}"
          f" both_halves_gt_b={np.mean((joined[:, :2] > BUDGET).all(axis=1)):.4f}")


def theta_ratio(phi, precision=2.0):
    shifts = 2 * np.pi * np.arange(-12, 13)
    weights = np.exp(-precision * (shifts - phi) ** 2 / 2)
    twisted_weights = np.exp(-precision * (shifts - (phi + np.pi)) ** 2 / 2)
    return twisted_weights.sum() / weights.sum()


def main():
    print("[N] Stored Monte Carlo only. SE by batch sizes 1/4/8/16/32 boundaries"
          " (5 outer sweeps per boundary).")
    print("nan: fewer than 4 complete batches in at least one chain."
          " SE_r holds the Gaussian correction fixed.")
    print("A-B and the joint threshold count are diagnostics on noisy halves.")
    groups = load_chains()
    for key, entries in sorted(groups.items()):
        label = "n={} lm={} w={} var={}".format(*key)
        summarize(label, entries)
        settings = sorted({size for size, _ in entries})
        if len(settings) > 1:
            for setting in settings:
                summarize(label + " split", [entry for entry in entries if entry[0] == setting])
    print("[N] T5 lift check with L_y=8, phi=pi, beta*||h||^2=2."
          " Adding 4*pi to one lifted boundary link changes Phi from 0 to pi/2.")
    print(f"  same compact boundary, claimed ratios {theta_ratio(0):.10f}"
          f" and {theta_ratio(np.pi / 2):.10f}")


if __name__ == "__main__":
    main()
