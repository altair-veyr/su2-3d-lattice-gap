#!/usr/bin/env python3
"""Independent numerical audit from the archived derivative nodes (no raw chains)."""

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[1] / "delta-map/out"
INPUTS = {
    4: ("delta_table.csv", 0),
    6: ("delta_table.csv", 0),
    8: ("delta2/table_8_10.csv", 3),
    10: ("delta2/table_8_10.csv", 3),
    12: ("delta2/table_12.csv", 4),
}
LEVELS = (0.05, 0.10, 0.25, 0.50)
SCALES = ("bare", "mass", "string")


def integration_matrix(beta, quadratic):
    """Integrate each panel by two-point Gauss quadrature, exact for its interpolant."""
    weights = np.zeros((len(beta), len(beta)))
    for i, width in enumerate(np.diff(beta)):
        weights[i + 1] = weights[i]
        if not quadratic:
            weights[i + 1, i:i + 2] += width / 2
            continue
        start = i
        if i % 2 or i + 2 == len(beta):
            start -= 1
        panel = np.arange(start, start + 3)
        points = beta[i] + width / 2 * (1 + np.array([-1, 1]) / np.sqrt(3))
        for index in panel:
            other = panel[panel != index]
            basis = (points[:, None] - beta[other]) / (beta[index] - beta[other])
            weights[i + 1, index] += width / 2 * np.prod(basis, axis=1).sum()
    return weights


class Run:
    def __init__(self, n, filename, origin):
        self.n = n
        with (ROOT / filename).open() as source:
            rows = [r for r in csv.DictReader(source)
                    if int(r["n"]) == n and float(r["beta"]) >= origin]
        keys = ("beta", "p_2n", "g", "g_err", "Delta", "Delta_err", "Delta_trap")
        data = np.array([[float(r[key]) for key in keys] for r in rows])
        self.beta, self.plaq, derivative, error, *stored = data.T
        assert np.all(np.diff(self.beta) > 0) and self.beta[0] == origin
        weights = integration_matrix(self.beta, True)
        self.delta = weights @ derivative
        self.trap = integration_matrix(self.beta, False) @ derivative
        noisy_weights = weights * error
        self.cov = noisy_weights @ noisy_weights.T
        self.error = np.sqrt(np.diag(self.cov))
        self.recheck = np.max(np.abs(np.array([self.delta, self.error, self.trap]) - stored))

    def size(self, beta, scale, correction=0.9):
        if scale == "bare":
            return 4 * self.n / beta
        if scale == "mass":
            return self.n * (6.3 / 1.586) / beta * (1 + correction / beta)
        improved = beta * np.interp(beta, self.beta, self.plaq)
        return self.n * (1.341 - 0.421 / improved) / improved / 0.3351

    def crossing(self, level, values):
        upward = np.flatnonzero((values[:-1] < level) & (values[1:] >= level))
        assert len(upward) and values[-1] >= level
        i = upward[-1]
        fraction = (level - values[i]) / (values[i + 1] - values[i])
        return i, fraction, self.beta[i] + fraction * np.diff(self.beta)[i]

    def error_at(self, i, fraction):
        weight = np.array([1 - fraction, fraction])
        return np.sqrt(weight @ self.cov[i:i + 2, i:i + 2] @ weight)

    def at_size(self, target, scale, values):
        lower = self.beta[self.beta > 0][0]
        upper = self.beta[-1]
        if scale == "string":
            # Use the decreasing branch of A/beta_I - B/beta_I**2.
            def branch(beta):
                return beta * np.interp(beta, self.beta, self.plaq) - 2 * 0.421 / 1.341

            if branch(lower) < 0:
                lower = brentq(branch, lower, upper)
        if not self.size(upper, scale) <= target <= self.size(lower, scale):
            return None
        beta = brentq(lambda b: self.size(b, scale) - target, lower, upper)
        i = min(np.searchsorted(self.beta, beta, side="right") - 1, len(self.beta) - 2)
        fraction = (beta - self.beta[i]) / np.diff(self.beta)[i]
        return beta, np.interp(beta, self.beta, values), self.error_at(i, fraction)


def summary(sizes):
    sizes = np.asarray(sizes)
    return 100 * np.std(sizes, axis=0) / sizes.mean(axis=0)


def thresholds(runs):
    print("level n beta±local_sigma  4n/beta    Lm   Lsqrt(sigma)  "
          "ell_m ell_s  ell_m[pointwise ±sigma]  ell_m(trap)-ell_m")
    for level in LEVELS:
        entries = []
        for n, run in runs.items():
            i, frac, beta = run.crossing(level, run.delta)
            beta_error = run.error_at(i, frac) * np.diff(run.beta)[i] / np.diff(run.delta)[i]
            sizes = [run.size(beta, scale) for scale in SCALES]
            entries.append(sizes)
            _, _, early = run.crossing(level, run.delta + run.error)
            _, _, late = run.crossing(level, run.delta - run.error)
            _, _, trap_beta = run.crossing(level, run.trap)
            print(f"{level:.2f} {n:2d} {beta:6.3f}±{beta_error:.3f} "
                  f"{sizes[0]:7.3f} {1.586*sizes[1]:7.3f} {0.3351*sizes[2]:7.3f} "
                  f"{sizes[1]:7.3f} {sizes[2]:7.3f} "
                  f"[{run.size(late, 'mass'):.3f},{run.size(early, 'mass'):.3f}] "
                  f"{run.size(trap_beta, 'mass')-sizes[1]:+.3f}")
        for label, group in (("4..12", entries), ("6..12", entries[1:])):
            values = np.asarray(group)
            spans = 100 * np.ptp(values, axis=0) / values.mean(axis=0)
            print(f"  n={label}: RMS% {summary(values).round(2)}, span% {spans.round(2)}")


def offset_and_scale_sensitivity(runs, full8):
    print("\nRMS% (bare, glueball, string) after adding common offset to n>=8 [scenarios, not bounds]")
    for offset in (0.00, 0.02, 0.05):
        for level in LEVELS:
            sizes = []
            for n, run in runs.items():
                values = run.delta + (offset if n >= 8 else 0)
                if values[0] >= level:
                    continue
                _, _, beta = run.crossing(level, values)
                sizes.append([run.size(beta, scale) for scale in SCALES])
            print(f"offset={offset:.2f}, level={level:.2f}, count={len(sizes)}: {summary(sizes).round(2)}")
    j = np.searchsorted(full8.beta, 3)
    print(f"full run n=8 anchor at 3: {full8.delta[j]:.5f} ± {full8.error[j]:.5f} "
          f"(trapezoid {full8.trap[j]:.5f})")
    for level in LEVELS:
        run = runs[8]
        _, _, beta = run.crossing(level, run.delta + full8.delta[j])
        print(f"n=8 with full-run central offset, level={level:.2f}: beta={beta:.3f}, "
              f"ell_m={run.size(beta, 'mass'):.3f}")
    print("Post-hoc correction c in 1+c/beta, each level independently")
    for level in LEVELS[2:]:
        betas = [run.crossing(level, run.delta)[2] for run in runs.values()]

        def spread(c):
            return summary([run.size(beta, "mass", c) for run, beta in zip(runs.values(), betas)])

        fit = minimize_scalar(spread, bounds=(0, 3), method="bounded")
        print(f"level={level:.2f}: best c={fit.x:.3f}, RMS={fit.fun:.2f}%; "
              f"c=0.5 -> {spread(0.5):.2f}%, c=1.2 -> {spread(1.2):.2f}%")


def steps(runs):
    print("\npair size scale beta_coarse/fine D ± statistical sigma; D_trap-D")
    maximum = {scale: 0.0 for scale in SCALES}
    for n in (4, 6):
        coarse, fine = runs[n], runs[2*n]
        for target in (8, 7.5, 7, 6.5, 6, 5.5):
            for scale in SCALES:
                a = coarse.at_size(target, scale, coarse.delta)
                b = fine.at_size(target, scale, fine.delta)
                label = f"{n}->{2*n}  {target:3.1f}  {scale:6}"
                if a is None or b is None:
                    print(f"{label} ---")
                    continue
                defect = b[1] - a[1]
                # The CSVs lack paired blocks, so cross-run covariance is unavailable.
                err = np.hypot(a[2], b[2])
                trap = np.interp(b[0], fine.beta, fine.trap) - np.interp(a[0], coarse.beta, coarse.trap)
                maximum[scale] = max(maximum[scale], abs(defect) / err)
                print(f"{label} {a[0]:.4f}/{b[0]:.4f} {defect:+.4f} ± {err:.4f}  {trap-defect:+.4f}")
    print("maximum |D|/sigma:", {k: round(float(v), 2) for k, v in maximum.items()})


def tails(runs):
    print("\nExploratory GLS log(Delta) vs ell_m^power (central cuts 4 sigma < Delta < 1.5)")
    for n, run in runs.items():
        selected = (run.delta > 4 * run.error) & (run.delta < 1.5)
        delta = run.delta[selected]
        ell = run.size(run.beta[selected], "mass")
        log_cov = run.cov[np.ix_(selected, selected)] / np.outer(delta, delta)
        chol = np.linalg.cholesky(log_cov)
        results = []
        for power in (1, 2):
            design = np.column_stack((np.ones(len(ell)), -ell**power))
            white_design = np.linalg.solve(chol, design)
            white_log = np.linalg.solve(chol, np.log(delta))
            params, *_ = np.linalg.lstsq(white_design, white_log, rcond=None)
            chi2 = np.sum((white_log - white_design @ params)**2)
            se = np.sqrt(np.linalg.inv(white_design.T @ white_design)[1, 1])
            results.append(f"p={power}: {params[1]:.3f}±{se:.3f}, chi2={chi2:.2f}")
        print(f"n={n:2d} df={len(ell)-2}: " + " | ".join(results))


def main():
    runs = {n: Run(n, *spec) for n, spec in INPUTS.items()}
    full8 = Run(8, "delta_table.csv", 0)
    print("NUMERICAL / ESTIMATE: independent derivative-node audit, reviewed by GPT.")
    print("Inputs: archived g, g_err, p_2n. Independent beta nodes assumed within each run.")
    print("D errors are nominal (independent runs), but seeds repeat at identical (N,beta,chain).")
    print("Errors condition on the anchor, scale coefficients and plaq; no systematic coverage.")
    print("Exact inverse scales for D; last upward linear crossing in beta.")
    for n, run in runs.items():
        print(f"n={n:2d}: max abs discrepancy vs archived Delta, error, trapezoid "
              f"{run.recheck:.2g}; max |Simpson-trap|={max(abs(run.delta-run.trap)):.5f}")
        assert run.recheck < 1e-6
    thresholds(runs)
    offset_and_scale_sensitivity(runs, full8)
    steps(runs)
    tails(runs)


if __name__ == "__main__":
    main()
