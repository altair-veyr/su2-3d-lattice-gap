"""Independent finite-cutoff check using SU(2) fusion and extended precision."""

import numpy as np
from scipy.optimize import brentq

Real = np.longdouble


class Fusion:
    def __init__(self, cutoff, stop):
        self.n = np.arange(cutoff + 1)
        self.dim = self.n + 1
        self.stop = Real(stop)
        left = self.n[:, None]
        right = self.n[None, :]
        # For chi_i chi_j to contain chi_n, |n-i| <= j <= n+i,
        # with j of parity n+i. Sum that window using parity suffix sums.
        self.start = np.abs(left - right)
        end = left + right + 2
        self.end = np.minimum(end, cutoff + 1)

    def seed(self, family, beta):
        beta = Real(beta)
        if family == "Villain":
            return np.exp(-self.n * (self.n + 2) / (2 * beta))
        # I_k/I_(k-1) by the backward Bessel continued fraction.
        ratios = np.ones(len(self.n), dtype=Real)
        ratio = Real(0)
        for k in range(len(self.n) + 256, 1, -1):
            ratio = 1 / (2 * k / beta + ratio)
            if k <= len(self.n):
                ratios[k - 1] = ratio
        return np.cumprod(ratios)

    def step(self, c):
        raw = self.dim * c
        suffix = np.zeros(len(raw) + 1, dtype=Real)
        for parity in (0, 1):
            indices = self.n[parity::2][::-1]
            suffix[indices] = np.cumsum(raw[indices])
        windows = suffix[self.start] - suffix[self.end]
        product = np.sum(windows * raw, axis=1) / self.dim
        return (product / product[0]) ** 4

    def sigma(self, family, beta):
        c = self.seed(family, beta)
        for level in range(60):
            if c[1] < self.stop:
                return -(np.log(c[1]) + (Real(4) / 3) * np.log(Real(2))) / 4**level
            c = self.step(c)
        raise ArithmeticError("Strong-coupling stopping condition was not reached")

    def beta_for(self, family, target):
        def residual(beta):
            return self.sigma(family, beta) / target - 1

        # Use a double root to obtain a short bracket, then bisect in longdouble.
        beta = brentq(residual, 1, 600, xtol=2e-12)
        lo, hi = Real(beta) - Real("1e-9"), Real(beta) + Real("1e-9")
        assert residual(lo) > 0 > residual(hi)
        for _ in range(40):
            mid = (lo + hi) / 2
            if mid == lo or mid == hi:
                break
            if residual(mid) > 0:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    def line(self, family, target, base_beta=None):
        values = []
        for j in range(7):
            beta = base_beta if j == 0 and base_beta is not None else self.beta_for(
                family, target / 4**j
            )
            c = self.seed(family, beta)
            for _ in range(2 + j):
                c = self.step(c)
            free_energy = -np.log1p(-2 * np.sum(c[1::2]) / np.sum(c))
            values.append(free_energy)
            print(f"{j} {beta:.14g} {free_energy:.16g}")
        values = np.array(values)
        differences = np.diff(values)
        print("dF:", " ".join(f"{d:.8e}" for d in differences))
        print("ratios:", " ".join(f"{r:.5g}" for r in differences[:-1] / differences[1:]))
        return values


def main():
    computed = {}
    print("j beta F (m0=2, A=1)")
    for cutoff, stop in ((140, "1e-45"), (200, "1e-90")):
        fusion = Fusion(cutoff, stop)
        wilson_sigma = fusion.sigma("Wilson", 4)
        villain_sigma = fusion.sigma("Villain", 4)
        check_beta = Real(4)
        expected = fusion.seed("Wilson", 2 * check_beta) ** 4
        step_error = np.max(np.abs(fusion.step(fusion.seed("Wilson", check_beta)) - expected))
        print(f"N={cutoff}, stop={stop}; Wilson first-step sup error={step_error:.3e}")
        for family, target, beta0, label in (
            ("Wilson", wilson_sigma, 4, "Wilson"),
            ("Villain", villain_sigma, 4, "Villain"),
            ("Villain", wilson_sigma, None, "Villain at Wilson sigma0"),
        ):
            print(f"{label}; sigma0={target:.16g}")
            computed[cutoff, label] = fusion.line(family, target, beta0)
    for label in ("Wilson", "Villain", "Villain at Wilson sigma0"):
        error = np.max(np.abs(computed[140, label] - computed[200, label]))
        print(f"{label}; max cutoff/stop spread in F={error:.3e}")


if __name__ == "__main__":
    main()
