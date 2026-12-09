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
        self.derivative, self.node_error, self.weights = derivative, error, weights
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
            return self.n * 3.972 / beta * (1 + correction / beta)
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
        for target in (8, 7.5, 7, 6.5, 6):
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
    print("\nExploratory GLS log(Delta) vs size^power (central cuts 4 sigma < Delta < 1.5)")
    for n, run in runs.items():
        selected = (run.delta > 4 * run.error) & (run.delta < 1.5)
        delta = run.delta[selected]
        nodes = run.beta[selected]
        log_cov = run.cov[np.ix_(selected, selected)] / np.outer(delta, delta)
        chol = np.linalg.cholesky(log_cov)
        results = []
        for power, scale in ((1, "mass"), (2, "mass"), (2, "bare")):
            design = np.column_stack((np.ones(len(nodes)), -run.size(nodes, scale)**power))
            white_design = np.linalg.solve(chol, design)
            white_log = np.linalg.solve(chol, np.log(delta))
            params, *_ = np.linalg.lstsq(white_design, white_log, rcond=None)
            chi2 = np.sum((white_log - white_design @ params)**2)
            se = np.sqrt(np.linalg.inv(white_design.T @ white_design)[1, 1])
            results.append(f"p={power} {scale}: {params[1]:.5f}±{se:.5f}, chi2={chi2:.2f}")
        print(f"n={n:2d} df={len(nodes)-2}: " + " | ".join(results))


def main():
    runs = {n: Run(n, *spec) for n, spec in INPUTS.items()}
    full8 = Run(8, "delta_table.csv", 0)
    print("NUMERICAL / ESTIMATE: independent derivative-node audit, reviewed by GPT.")
    print("Inputs: archived g, g_err, p_2n. Independent beta nodes assumed within each run.")
    print("D errors are nominal (independent runs), but seeds repeat at identical (N,beta,chain).")
    print("Errors condition on the anchor, scale coefficients and plaq; no systematic coverage.")
    print("Bracketed root solves for D; linear interpolation of defects.")
    for n, run in runs.items():
        print(f"n={n:2d}: max abs discrepancy vs archived Delta, error, trapezoid "
              f"{run.recheck:.2g}; max |Simpson-trap|={max(abs(run.delta-run.trap)):.5f}")
        assert run.recheck < 1e-6
        mask = run.beta >= INPUTS[n][1]
        print("  3-sigma below:", run.beta[mask & (run.delta+3*run.error < 0.05)])
        print("  3-sigma above:", run.beta[mask & (run.delta-3*run.error > 0.05)])
    rng = thresholds(runs)
    anchor_test(runs[8], full8, rng)
    offset_and_scale_sensitivity(runs, full8)
    steps(runs)
    tails(runs)
    lemma_thresholds()


def bootstrap_curves(run, rng):
    nodes = rng.normal(size=(20_000, len(run.beta)))
    return (run.derivative + nodes * run.node_error) @ run.weights.T


def bootstrap_crossings(run, curves, level):
    rep, panel = np.nonzero((curves[:, :-1] < level) & (curves[:, 1:] >= level))
    counts = np.bincount(rep, minlength=len(curves))
    rep, last = np.unique(rep[::-1], return_index=True)
    panel = panel[::-1][last]
    left = curves[rep, panel]
    right = curves[rep, panel + 1]
    crossings = run.beta[panel] + (level - left) * np.diff(run.beta)[panel] / (right - left)
    ends_above = curves[rep, -1] >= level
    return crossings, ends_above, np.mean(counts > 1), np.mean(counts == 0)


def thresholds(runs):
    rng = np.random.default_rng(20261209)
    print("\nBootstrap: same seed and draw order as archived analysis, independent integration.")
    print("Percentiles condition on an upward crossing and last node >= level.")
    print("Rates (%): multi / rejected [no upward crossing / excluded by last node].")
    print("level n beta_c beta_boot[16,50,84] bare[16,84] mass[16,84] "
          "mass[0.135,99.865] string_c rates trap_shift")
    for level in LEVELS:
        sizes = []
        for n, run in runs.items():
            curves = bootstrap_curves(run, rng)
            crossings, kept, multi, none = bootstrap_crossings(run, curves, level)
            discarded = np.count_nonzero(~kept) / len(curves)
            _, _, beta = run.crossing(level, run.delta)
            _, _, trap_beta = run.crossing(level, run.trap)
            bc = crossings[kept]
            mass = run.size(bc, "mass")
            central = [run.size(beta, scale) for scale in SCALES]
            sizes.append(central)
            print(f"{level:.2f} {n:2d} {beta:.3f} {np.percentile(bc, [16, 50, 84]).round(3)} "
                  f"{np.percentile(run.size(bc, 'bare'), [16, 84]).round(2)} "
                  f"{np.percentile(mass, [16, 84]).round(2)} "
                  f"{np.percentile(mass, [.135, 99.865]).round(2)} {central[2]:.2f} "
                  f"{100*multi:.3f}/{100*(none+discarded):.3f} "
                  f"[{100*none:.3f}/{100*discarded:.3f}] "
                  f"{run.size(trap_beta, 'mass')-central[1]:+.3f}")
        print(f"  central RMS % (bare, mass, string): {summary(sizes).round(3)}")
    return rng


def anchor_test(run, full8, rng):
    j = np.searchsorted(full8.beta, 3)
    anchor = full8.delta[j]
    error = full8.error[j]
    print("\nAnchor n=8: independent Gaussian scenario, rates in percent")
    print(f"Weight of shared beta=3 derivative in the full anchor: {full8.weights[j, j]:.6f}")
    for level in LEVELS:
        curves = bootstrap_curves(run, rng)
        offsets = rng.normal(anchor, error, len(curves))
        curves += offsets[:, None]
        bc, kept, multi, none = bootstrap_crossings(run, curves, level)
        q = np.percentile(run.size(bc[kept], "mass"), [16, 50, 84])
        central = [run.size(run.crossing(level, run.delta + shift)[2], "mass")
                   for shift in (0, anchor)]
        above = np.mean(curves[:, 0] >= level)
        # Count actual crossings among replicas which already start above the level.
        starting_above = curves[curves[:, 0] >= level]
        _, valid_above, _, _ = bootstrap_crossings(run, starting_above, level) if len(starting_above) else (
            np.empty(0), np.empty(0, dtype=bool), 0, 0)
        rejected = none + np.count_nonzero(~kept) / len(curves)
        print(f"{level:.2f}: central {np.round(central, 3)}, percentiles {q.round(3)}, "
              f"rejected {100*rejected:.3f}, no upward {100*none:.3f}, multi {100*multi:.3f}, "
              f"start above {100*above:.3f}, starts above with accepted crossing "
              f"{100*np.count_nonzero(valid_above)/len(curves):.3f}")


def lemma_thresholds():
    from decimal import Decimal, ROUND_CEILING, localcontext
    from fractions import Fraction
    from math import factorial

    print("\nLemma C: proved sufficient condition t * gap > 2 log(14/epsilon).")
    with localcontext() as context:
        context.prec = 40
        for epsilon in map(Decimal, ("0.031", "0.050")):
            threshold = 2 * (Decimal(14) / epsilon).ln()
            ceiling = threshold.quantize(Decimal("0.01"), rounding=ROUND_CEILING)
            x = Fraction(ceiling) / 2
            # Positive Taylor terms give a rational lower bound on exp(x).
            assert sum(x**k / factorial(k) for k in range(41)) > 14 / Fraction(epsilon)
            flux_size = threshold.sqrt() / Decimal("0.3351")
            print(f"epsilon={epsilon}: 2 log(14/epsilon) = {threshold:.14f} (numerical), "
                  f"upper rounding {ceiling}; bare flux size {flux_size:.5f} (estimate)")


if __name__ == "__main__":
    main()
