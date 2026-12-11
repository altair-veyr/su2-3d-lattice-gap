"""Replay the source suite and independently check its rational and numerical results."""

from fractions import Fraction
from math import comb, prod
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import ive

REVIEW = Path(__file__).resolve().parent
ROOT = REVIEW.parent
Real = np.longdouble


def replay():
    source = ROOT / "contraction-programme"
    destination = REVIEW / "out"
    destination.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=REVIEW) as directory:
        work = Path(directory)
        program = work / source.name
        program.mkdir()
        (program / "out").mkdir()
        for path in sorted(source.glob("*.py")) + [source / "run_all.sh"]:
            shutil.copyfile(path, program / path.name)
        (work / "hierarchical-toy").mkdir()
        shutil.copyfile(ROOT / "hierarchical-toy/hier.py", work / "hierarchical-toy/hier.py")
        (work / ".venv").symlink_to(ROOT / ".venv", target_is_directory=True)
        subprocess.run(["bash", program / "run_all.sh"], check=True, timeout=600)
        for path in sorted((program / "out").glob("*.txt")):
            shutil.copyfile(path, destination / path.name)
            actual = path.read_text()
            reference = (source / "out" / path.name).read_text()
            timing = re.compile(r"^   \(\d+ s\)\n", re.M)
            status = "identical" if actual == reference else "differs"
            if status == "differs" and timing.sub("", actual) == timing.sub("", reference):
                status = "identical excluding timing"
            print(f"Replay {path.name}: {status}", flush=True)


def rational_bound():
    v = Fraction(4, 7)
    moments = [prod(range(3, 2 * k + 2, 2)) for k in range(5)]

    def moment(constant, slope, power):
        return sum(
            comb(power, k) * constant ** (power - k) * slope**k * moments[k]
            for k in range(power + 1)
        )

    m4_squared = 16 * 24 * moment(3, 2 * v, 4)
    hermite_squared = sum(c * m for c, m in zip((225, -300, 130, -20, 1), moments))
    md_squared = 16 * hermite_squared * moment(1, v, 4)
    # Check the displayed decimal upper bounds directly by squaring rationals.
    m4 = Fraction("1385.9440")
    md = Fraction("644.5393")
    assert m4**2 >= m4_squared and md**2 >= md_squared
    # Compare the sum of two square roots by squaring twice.
    def near_at_most(bound):
        x, y = md_squared / 84**2, m4_squared / 24**2
        remainder = bound**2 - x - y
        return remainder >= 0 and remainder**2 >= 4 * x * y

    assert near_at_most(Fraction("65.420754"))
    assert not near_at_most(Fraction("65.420753"))
    far = moment(3, 2 * v, 2) + moment(1, v, 2)
    assert Fraction("58.4897") < far <= Fraction("58.4898")
    assert max(md / 84 + m4 / 24, far) <= Fraction("65.43")
    print(f"[D] moments={moments}, Hermite squared moment={hermite_squared}, far={far}")
    print("[D] M4 <= 1385.9440, M_Delta <= 644.5393; 65.420753 < near <= 65.420754; K <= 65.4208")


class Fusion:
    def __init__(self, cutoff, dtype):
        self.n = np.arange(cutoff + 1)
        self.dim = self.n + 1
        self.dtype = dtype

    def kernel(self, weights):
        # Add the highest admissible spin to the window for (n-1,m-1).
        # This recurrence uses no subtraction of tail sums.
        nmax = self.n[-1]
        k = np.empty((nmax + 1, nmax + 1), dtype=self.dtype)
        k[0, :] = k[:, 0] = weights
        for n in self.n[1:]:
            k[n, 1:] = k[n - 1, :-1]
            k[n, 1:nmax - n + 1] += weights[n + 1:]
        return k

    def step(self, c):
        weights = self.dim * c
        raw = np.sum(self.kernel(weights) * weights, axis=1) / self.dim
        return (raw / raw[0]) ** 4


def spectrum():
    for beta, cutoffs in ((100, (120, 160)), (1600, (400, 520))):
        for family in ("Wilson", "Villain"):
            results = []
            for cutoff in cutoffs:
                fusion = Fusion(cutoff, np.float64)
                n = fusion.n
                c = (
                    ive(n + 1, beta) / ive(1, beta)
                    if family == "Wilson"
                    else np.exp(-n * (n + 2) / (2 * beta))
                )
                weights = fusion.dim * c
                mass = fusion.kernel(weights) * weights
                probability = mass / mass.sum(axis=1, keepdims=True)
                jacobian = 8 * (probability[1:, 1:] - probability[:1, 1:])
                eigenvalues = np.linalg.eigvals(jacobian)
                leading = eigenvalues[np.argsort(-abs(eigenvalues))][:4]
                results.append(leading)
                print(f"[N] {family} beta={beta}, N={cutoff}: "
                      + " ".join(f"{e.real:.10f}" for e in leading))
            print(f"[N] max cutoff spread of four eigenvalues: {max(abs(results[0] - results[1])):.2e}")


def improved_line():
    def experiment(cutoff, grid, stop):
        fusion = Fusion(cutoff, Real)
        pi = np.arccos(Real(-1))
        angle = pi * (np.arange(grid, dtype=Real) + Real("0.5")) / grid
        basis = np.sin(fusion.dim[:, None] * angle) * np.sin(angle)
        shift = -2 * np.sin(angle / 2) ** 2

        def seed(beta, lam):
            weight = np.exp(beta * (shift + lam * shift**2))
            coefficients = np.sum(basis * weight, axis=1) / fusion.dim
            return coefficients / coefficients[0]

        def sigma(beta, lam):
            c = seed(beta, lam)
            for j in range(60):
                if c[1] < stop:
                    return -(np.log(c[1]) + Real(4) / 3 * np.log(Real(2))) / 4**j
                c = fusion.step(c)
            raise ArithmeticError("Strong-coupling stopping condition was not reached")

        def beta_for(target, lam, j):
            lo, hi = Real(3 * 2**j), Real(5 * 2**j)
            assert sigma(lo, lam) > target > sigma(hi, lam)
            for _ in range(np.finfo(Real).nmant + 2):
                mid = (lo + hi) / 2
                if mid == lo or mid == hi:
                    break
                if sigma(mid, lam) > target:
                    lo = mid
                else:
                    hi = mid
            return (lo + hi) / 2

        target = sigma(Real(4), Real(0))
        outputs = []
        for lam in (Real(0), -Real(1) / 6):
            values = []
            for j in range(7):
                c = seed(beta_for(target / 4**j, lam, j), lam)
                for _ in range(1 + j):
                    c = fusion.step(c)
                values.append(-np.log1p(-2 * c[1::2].sum() / c.sum()))
            d_f = np.diff(values)
            ratios = d_f[:-1] / d_f[1:]
            outputs.append((np.array(values), ratios))
            print(f"[N] N={cutoff}, grid={grid}, stop={stop:.0e}, lambda={lam:.8f}, m0=1: "
                  + " ".join(f"{r:.7f}" for r in ratios)
                  + f"; last dF={d_f[-1]:.9e}", flush=True)
        return outputs

    first = experiment(100, 384, Real("1e-45"))
    second = experiment(140, 576, Real("1e-85"))
    for (f1, ratios1), (f2, ratios2) in zip(first, second):
        print(f"[N] grid/cutoff/stop spread: max |F1-F2|={max(abs(f1-f2)):.2e}, "
              f"max |ratio shift|={max(abs(ratios1-ratios2)):.2e}")


if __name__ == "__main__":
    replay()
    rational_bound()
    spectrum()
    improved_line()
