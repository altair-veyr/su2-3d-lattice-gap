"""Independent numerical audit from the coarse blocks and fine summary."""
from collections import defaultdict
from dataclasses import dataclass
import json
from math import exp, expm1, factorial, sqrt
from pathlib import Path
import re

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FINE = ROOT / "center-twist/out_partial_10dic.txt"


@dataclass
class Point:
    n: int
    beta: float
    delta: float
    sigma: float

    def length(self, scale=1, correction=0.9):
        return 3.972 * scale * self.n / self.beta * (1 + correction / self.beta)


def weights(count):
    w = np.ones(count)
    w[1:-1:2] = 4
    w[2:-1:2] = 2
    return w * 2 / (3 * (count - 1))


def audit_blocks():
    groups = defaultdict(dict)
    seeds = set()
    for path in sorted((ROOT / "kappa-coarse/out_prod").glob("*.jsonl")):
        with path.open() as stream:
            rows = [json.loads(line) for line in stream if line.strip()]
        first = rows[0]
        n, beta, lam, seed = [first[key] for key in ("Lx", "beta", "lam", "seed")]
        assert seed not in seeds and lam not in groups[n, beta]
        seeds.add(seed)
        for i, row in enumerate(rows):
            assert (row["Lx"], row["Ly"], row["Lt"], row["mode"], row["nst"]) == (n, 2*n, n, 1, 2*n)
            assert (row["beta"], row["lam"], row["seed"], row["B"], row["blk"]) == (beta, lam, seed, 2000, i)
        groups[n, beta][lam] = np.array([[r[k] for k in ("si", "si2", "s")] for r in rows])

    w = weights(17)
    w9 = np.zeros(17)
    w9[::2] = weights(9)
    trap = np.ones(17) / 8
    trap[[0, -1]] /= 2
    print(f"Raw audit [numerical]: {len(groups)} tori, {len(seeds)} distinct chains, B=2000")
    print("n beta ell delta sigma tau_mean sigma_Bx2/B sigma_Bx4/B plain_delta "
          "(d17-dtrap)/d17 (F17-Ftrap)/se_diff F17-F9 se_diff")
    points = []
    for (n, beta), nodes in sorted(groups.items(), key=lambda item: (item[0][0], -item[0][1])):
        assert list(sorted(nodes)) == list(np.linspace(-1, 1, 17))
        arrays = [nodes[l] for l in sorted(nodes)]
        means = np.array([a.mean(axis=0) for a in arrays])
        variances = np.array([a[:, 0].var(ddof=1) for a in arrays])
        errors = np.sqrt(variances / [len(a) for a in arrays])
        tau = 1000 * variances / (means[:, 1] - means[:, 0]**2)
        f = beta * (w @ means[:, 0])
        delta = -expm1(-f)
        sigma = exp(-f) * beta * np.linalg.norm(w * errors)
        point = Point(n, beta, delta, sigma)
        points.append(point)
        ratios = []
        for factor in (2, 4):
            # Compare identical prefixes to avoid attributing omitted tail blocks to reblocking.
            prefixes = [a[:len(a)//factor*factor, 0].reshape(-1, factor) for a in arrays]
            err_base = [a.std(ddof=1) / sqrt(a.size) for a in prefixes]
            err_wide = [a.mean(axis=1).std(ddof=1) / sqrt(len(a)) for a in prefixes]
            ratios.append(np.linalg.norm(w * err_wide) / np.linalg.norm(w * err_base))
        ftrap = beta * (trap @ means[:, 0])
        delta_trap = -expm1(-ftrap)
        se_trap_diff = beta * np.linalg.norm((w-trap) * errors)
        d9 = beta * ((w-w9) @ means[:, 0])
        s9 = beta * np.linalg.norm((w-w9) * errors)
        plain = -expm1(-beta * (w @ means[:, 2]))
        print(f"{n} {beta:.4f} {point.length():6.3f} {delta:+.7f} {sigma:.6f} "
              f"{tau.mean():.3f} {ratios[0]:.3f} {ratios[1]:.3f} {plain:+.7f} "
              f"{(delta-delta_trap)/delta:+.4f} {(f-ftrap)/se_trap_diff:+.2f} {d9:+.6f} {s9:.6f}")
    return points


def fine_points():
    result = []
    for line in FINE.read_text().splitlines():
        match = re.match(r"^\s*(\d+\.\d+)\s+6x12x\s*6\s+1\s+12\s+17\s+(.*)", line)
        if match:
            delta, error = map(float, match[2].split()[3:5])
            result.append(Point(6, float(match[1]), delta, error))
    assert len(result) == 3
    return sorted(result, key=lambda p: p.length())


def get_arrays(points):
    return [np.array([getattr(p, attr) for p in points]) for attr in ("delta", "sigma")]


def cubic_fit(x, d, errors, target):
    if min(d) <= 0 or target <= 0:
        return np.nan, False, 0
    # Rescale the polynomial domain to [0, 1] before the fit.
    t = (x - x[0]) / (x[-1] - x[0])
    coefficients = np.polynomial.polynomial.polyfit(t, np.log(d), 3, w=d/errors)
    derivative = np.polynomial.polynomial.polyder(coefficients)
    extrema = [0, 1] + [r.real for r in np.polynomial.polynomial.polyroots(
        np.polynomial.polynomial.polyder(derivative)) if abs(r.imag) < 1e-10 and 0 < r.real < 1]
    monotone = np.max(np.polynomial.polynomial.polyval(extrema, derivative)) < 0
    coefficients[0] -= np.log(target)
    roots = [r.real for r in np.polynomial.polynomial.polyroots(coefficients)
             if abs(r.imag) < 1e-10 and 0 <= r.real <= 1]
    root = x[0] + roots[0] * (x[-1] - x[0]) if len(roots) == 1 else np.nan
    return root, monotone, len(roots)


def match_sizes(coarse, fine, rng):
    n = coarse[0].n
    x = np.array([p.length() for p in coarse])
    delta, error = get_arrays(coarse)
    assert np.all(np.diff(delta) < 0)
    print(f"\n{n}->6 [numerical, statistical only]: piecewise exact nominal and Gaussian q16/50/84; "
          "cubic nominal and Gaussian q16/50/84")
    for p in fine:
        if p.delta <= 2 * p.sigma:
            print(f"ell={p.length():.3f}: unresolved (delta/sigma={p.delta/p.sigma:.2f})")
            continue
        j = np.searchsorted(-delta, -p.delta)
        left, right = coarse[j-1:j+1]
        fraction = np.log(p.delta / left.delta) / np.log(right.delta / left.delta)
        root = x[j-1] + fraction * (x[j] - x[j-1])
        trials = 20_000
        draws = rng.normal(delta, error, (trials, len(delta)))
        targets = rng.normal(p.delta, p.sigma, trials)
        above = draws >= targets[:, None]
        crossing = (above[:, :-1] != above[:, 1:]) & (draws[:, :-1] > 0) & (draws[:, 1:] > 0)
        good = crossing.sum(axis=1) == 1
        k = crossing[good].argmax(axis=1)
        a = draws[good, k]
        b = draws[good, k+1]
        roots = x[k] + (x[k+1]-x[k])*np.log(targets[good]/a)/np.log(b/a)
        cub, monotone, count = cubic_fit(x, delta, error, p.delta)
        # Freeze the nominal resolved set. Require a unique root and report global monotonicity separately.
        cubic = np.array([cubic_fit(x, d, error, target) for d, target in zip(draws, targets)])
        valid = np.isfinite(cubic[:, 0])
        q_piece = np.quantile(roots / p.length(), [0.16, 0.5, 0.84])
        q_cubic = np.quantile(cubic[valid, 0] / p.length(), [0.16, 0.5, 0.84])
        print(f"ell={p.length():.4f} bracket={x[j-1]:.4f},{x[j]:.4f} ell'={root:.5f} "
              f"pw={root/p.length():.5f} q={q_piece.round(5)} valid={good.mean():.5f} "
              f"cubic={cub/p.length():.5f} q={q_cubic.round(5)} valid={valid.mean():.5f} "
              f"nominal_roots={count} nominal_monotone={monotone} monotone_draws={cubic[:, 1].mean():.5f}")
        for correction in (0.855, 0.9, 0.945, 0):
            print(f"  common correction={correction:g}: " + " ".join(
                f"scale={scale:g} k={(left.length(scale, correction)*(1-fraction) + right.length(scale, correction)*fraction)/p.length(scale, correction):.5f}"
                for scale in (0.95, 1, 1.05)))
        print("  coarse-only scale +/-5%:", *(f"{scale*root/p.length():.5f}" for scale in (.95, 1.05)))


def bessel_series(order, beta):
    z = beta / 2
    return sum(z**(2*k+order)/(factorial(k)*factorial(k+order)) for k in range(12))


if __name__ == "__main__":
    coarse_points = audit_blocks()
    fine = fine_points()
    rng = np.random.default_rng(20261210)
    for n in (3, 2):
        resolved = [p for p in coarse_points if p.n == n and p.delta > 2*p.sigma]
        match_sizes(resolved, fine, rng)
    p = next(p for p in coarse_points if p.n == 2 and p.beta == 0.8885)
    i1, i2 = [bessel_series(order, p.beta) for order in (1, 2)]
    u = i2 / i1
    lo = 8 * u**4
    print(f"\nStrong coupling [numerical]: beta={p.beta} I1={i1:.10f} I2={i2:.10f} "
          f"u={u:.10f} delta_LO={lo:.9f} ratio={p.delta/lo:.5f} +/- {p.sigma/lo:.5f}")
