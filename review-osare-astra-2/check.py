"""Recompute OSA2 from published inputs with decimal arithmetic and exact rational checks."""
import csv
import json
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from math import atan, factorial, log10, pi, sqrt
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "coverage-map"
TARGET = D(".05")
WEIGHTS = (8, 4, 2)
SECTIONS = ((1, 1), (2, 1), (2, 2))
BETAS = {
    8: ("2.6585", "3.7032", "4.7283"),
    9: ("2.4216", "3.3579", "4.2744"),
}
COEFFICIENTS = {
    8: dict(zip(("G1", "G2", "G3", "G4", "G1d", "G2d"), (4, 1, 1, 2, 2, 1))),
    9: dict(zip(("G1", "G2", "G3", "G4"), (8, 2, 2, 2))),
}


def inputs():
    twists = json.loads((SOURCE / "map5_deltas.json").read_text(), parse_float=D)
    with (SOURCE / "out4_nS.csv").open(newline="") as file:
        traces = {
            (int(row["Lx"]), int(row["Ly"]), int(row["tau"]), int(row["T"]), D(row["beta"])):
            (D(row["L"]), D(row["err"]))
            for row in csv.DictReader(file)
        }
    for ell, betas in BETAS.items():
        for n, beta in zip((4, 6, 8), betas):
            groups = [(c, twists[f"({n}, {beta}, {key!r})"])
                      for key, c in COEFFICIENTS[ell].items()]
            y = sum(c * row["d"] for c, row in groups)
            sigma = sum((c * row["e"]) ** 2 for c, row in groups).sqrt()
            ls = [traces[i * n, j * n, n // 2, 2 * n, D(beta)] for i, j in SECTIONS]
            yield ell, n, beta, y, sigma, ls


def cap(ell):
    value = (4 * ell / 3).exp() - 1
    for _ in range(5):
        value = min(value, ell.exp() * (1 + value**4).sqrt().sqrt() - 1)
    return value


def bound(y, caps, g):
    return -2 * (1 - y / 2).ln() + sum(
        w * (1 + a * (-g / 2).exp()).ln() for w, a in zip(WEIGHTS, caps)
    )


def threshold(y, caps):
    # Solve the equivalent algebraic inequality in x = exp(-g/2).
    rhs = TARGET.exp() * (1 - y / 2) ** 2
    if rhs <= 1:
        return D("Infinity"), D(0)

    def product(x):
        result = D(1)
        for w, a in zip(WEIGHTS, caps):
            result *= (1 + a * x) ** w
        return result

    if product(D(1)) <= rhs:
        return D(0), D(0)
    low, high = D(0), D(1)
    for _ in range(100):
        mid = (low + high) / 2
        if product(mid) <= rhs:
            low = mid
        else:
            high = mid
    return -2 * low.ln(), 2 * (high.ln() - low.ln())


def evaluate(precision):
    result = {}
    with localcontext() as context:
        context.prec = precision
        for ell, n, beta, y, sigma, ls in inputs():
            for z in (0, 2):
                caps = [cap(l + z * err) for l, err in ls]
                yz = y + z * sigma
                root, width = threshold(yz, caps)
                u11 = bound(yz, caps, D(11))
                result[ell, n, z] = (beta, y, sigma, yz, max(caps), root, width, u11)
    return result


def finite_fit_scenario(n, beta, y, caps):
    # In the published l_m=9 comparison all three slice estimates select G.
    # This recomputes that model scenario, using slice-wise shifts as a check.
    data = {}
    for line in (SOURCE / f"out4_flux_energies_n{n}.txt").read_text().splitlines():
        fields = line.split()
        if len(fields) >= 12 and fields[0].isdigit() and fields[4] == "G":
            if abs(D(fields[3]) - D(beta)) < D(".0006"):
                section = tuple(map(int, fields[:2]))
                data[section] = (n * D(fields[6]), n * D(fields[7]), fields[11] != "ok")
    fits = [data[i * n, j * n] for i, j in SECTIONS]
    g, sigma, _ = min(fits)
    shifted = min(gi - 2 * si for gi, si, _ in fits)
    print(f"n={n} fits={[(str(gi), str(si), flagged) for gi, si, flagged in fits]}")
    print(f"  g_min={g}, g_min-2se={g-2*sigma}, min(slice-2se)={shifted}")
    print(f"  U(+2, section-6 g)={bound(y, caps, g-2*sigma):.8f}, "
          f"U(+2, slice-wise g)={bound(y, caps, shifted):.8f}")


def main():
    report = evaluate(75)
    lower_precision = evaluate(45)
    differences = [
        abs(values[5] - lower_precision[key][5])
        for key, values in report.items()
        if values[5].is_finite()
    ]
    print(f"[N/S] Maximum root shift (45 vs 75 decimal digits) = {max(differences):.2E}")
    print(f"[N/S] Maximum numerical root bracket width = {max(v[6] for v in report.values()):.2E}")
    print("ell_m n z beta nominal_s Y se Y_z max(A_z) g_star ceil_cent U_z(11)")
    for (ell, n, z), (beta, y, sigma, yz, a, root, _, u11) in report.items():
        threshold_up = root.quantize(D(".01"), rounding=ROUND_CEILING) if root.is_finite() else root
        print(f"{ell} {n} {z} {beta} {4*n/D(beta):.6f} {y:.8f} {sigma:.8f} "
              f"{yz:.8f} {a:.8f} {root:.9f} {threshold_up} {u11:.9f}")

    print("[N/S] l_m=9, spectral model with published G fits; flag=True means unverified fit")
    for ell, n, beta, y, sigma, ls in inputs():
        if ell == 9 and n in (4, 6):
            finite_fit_scenario(n, beta, y + 2 * sigma, [cap(l + 2 * se) for l, se in ls])

    series = sum(F(11, 2) ** k / factorial(k) for k in range(13))
    universal = F(37, 1000) / (1 - F(37, 2000)) + F(14) * F(4, 25) / 240
    bridge = F("0.1401") * F("0.04461")
    assert series > 240 and universal < F(".04704") < F(".05")
    assert bridge < F(1, 160)
    print(f"[D] exp(11/2) > 240; U(11) <= {universal} < 0.04704")
    print(f"[D] bridge: 0.1401 * 0.04461 = {D(bridge.numerator)/D(bridge.denominator)} < 1/160")

    print("[N] T=9: slit Poisson weight via atan, input digits per output decade, "
          "and digits for |D1-D2|<=.05 ignoring the exponential normalization cost")
    for b in (1, 3, 6, 8):
        x = (b / 9) ** 3
        omega = (2 / pi) * atan(x / sqrt(1 - x * x))
        print(f"b={b} omega={omega:.12f} digits/decade={1/omega:.7f} digits={log10(40)/omega:.4f}")


if __name__ == "__main__":
    main()
