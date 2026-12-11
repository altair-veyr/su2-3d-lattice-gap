#!/usr/bin/env python3
"""Numerical audit from the stored block means, independent of coverage-map code."""
from collections import defaultdict
from functools import lru_cache
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "coverage-map/data/out_prod"
COARSE = ROOT / "kappa-coarse/out_prod"
THRESHOLD = 0.0459
GRID = np.linspace(-1, 1, 17)
HALF = GRID[1::2]
SIMPSON = np.array([1] + [4, 2] * 7 + [4, 1]) / 24
TRAPEZOID = np.array([0.5] + [1] * 15 + [0.5]) / 8


def load(directory):
    groups = defaultdict(lambda: defaultdict(list))
    for path in sorted(directory.glob("*.jsonl")):
        rows = []
        for line in path.read_text().splitlines():
            try:
                rows.append(json.loads(line))
            except json.JSONDecodeError:
                continue
        if rows:
            row = rows[0]
            key = row["Lt"], round(row["beta"], 4), row["Lx"], row["Ly"], row["mode"]
            groups[key][round(row["lam"], 6)].append(rows)
    return groups


def moments(nodes, pool=True):
    result = {}
    for lam, chains in sorted(nodes.items()):
        rows = sum(chains, []) if pool else chains[-1]
        field = "si" if all("si" in row for row in rows) else "s"
        values = np.array([row[field] for row in rows])
        error = values.std(ddof=1) / np.sqrt(len(values)) if len(values) > 1 else np.nan
        result[lam] = values.mean(), error, len(values)
    return result


@lru_cache(maxsize=None)
def spline_weights(grid):
    # Integrate cardinal splines on the symmetric subset of the original nodes.
    return CubicSpline(grid, np.eye(len(grid)), axis=0).integrate(-1, 1)


def estimate(nodes, beta, method):
    grid = tuple(lam for lam in nodes if -lam in nodes)
    if method == "half":
        grid = tuple(HALF)
    if method == "simpson" and grid != tuple(GRID):
        return None
    if len(grid) < 7 or any(lam not in nodes for lam in grid):
        return None
    y, e, _ = np.array([nodes[lam] for lam in grid]).T
    weights = SIMPSON if method == "simpson" else spline_weights(grid)
    f = beta * (weights @ y)
    sf = beta * np.linalg.norm(weights * e)
    even = (y + y[::-1]) / 2
    alternative = (
        beta * (TRAPEZOID @ y) if method == "simpson"
        else beta * PchipInterpolator(grid, even).integrate(-1, 1)
    )
    return f, sf, abs(f - alternative)


def defect(estimate_f):
    f, stat, quad = estimate_f
    return -np.expm1(-f), np.exp(-f) * stat, np.exp(-f) * quad


def validation():
    # Match the validation's directory precedence and last-file policy.
    groups = defaultdict(dict)
    for directory in (SNAPSHOT, COARSE, ROOT / "center-twist/out_sc", ROOT / "center-twist/out_pilot2"):
        for key, nodes in load(directory).items():
            groups[key].update(nodes)
    records = []
    for key, nodes in sorted(groups.items()):
        m = moments(nodes, pool=False)
        if tuple(m) != tuple(GRID):
            continue
        n, beta, lx, ly, mode = key
        y, e, _ = np.array(list(m.values())).T
        half_weights = np.zeros(17)
        half_weights[1::2] = spline_weights(tuple(HALF))
        diff_weights = half_weights - SIMPSON
        z_half = (diff_weights @ y) / np.linalg.norm(half_weights * e)
        z_paired = (diff_weights @ y) / np.linalg.norm(diff_weights * e)
        f_full, s_full, q_full = estimate(m, beta, "simpson")
        f_spline, _, _ = estimate(m, beta, "spline")
        records.append((z_half, z_paired, (f_spline - f_full) / s_full, q_full))
        if (n, lx, ly, mode) == (6, 6, 12, 1):
            f_half, s_half, q_half = estimate(m, beta, "half")
            print(f"validation G2 beta={beta:.4f}: half-Simpson={f_half-f_full:+.3g}, "
                  f"paired sigma={beta*np.linalg.norm(diff_weights*e):.3g}, "
                  f"Simpson-trap={q_full:.3g}, half-spline–PCHIP={q_half:.3g}")
    print(f"validation {len(records)} complete groups")
    for label, x in zip(("z / half sigma", "z / paired sigma", "full spline-Simpson / Simpson sigma"),
                        np.array(records).T):
        print(f"  {label}: mean={x.mean():+.3f}, rms={np.sqrt(np.mean(x*x)):.3f}, max|z|={max(abs(x)):.3f}")
    print(f"halving weights on positive nodes: {spline_weights(tuple(HALF))[4:]}")
    print("minimum rigorous lower bound on D from known G1=a and G2=b is D1>=3a, D2>=2b")


def scales(n, beta):
    ell = 4 * n / beta
    return np.array([0.993 * ell * (1 + 0.9 / beta), ell])


def nominal_scale(n, lm):
    return 2 * lm / (0.993 * (1 + np.sqrt(1 + 0.9 * lm / (0.993 * n))))


def budget(a, b, c=0.0, d=0.0, first=1.0):
    return -8 * np.log1p(-first * a) - 4 * np.log1p(-(b + c) / 2) - 2 * np.log1p(-d)


def crossing(x0, x1, y0, y1, threshold):
    return x0 + (x1 - x0) * np.log(y0 / threshold) / np.log(y0 / y1)


def twist_edges():
    groups = load(SNAPSHOT)
    groups.update(load(COARSE))
    stats = {}
    for key, nodes in sorted(groups.items()):
        n, beta, lx, ly, mode = key
        if mode != 1 or lx != n or ly not in (n, 2 * n):
            continue
        raw = moments(nodes)
        geo = 1 if ly == n else 2
        for method in ("simpson", "half", "spline"):
            value = estimate(raw, beta, method)
            if value is not None:
                stats[n, beta, geo, method] = defect(value)
                if n == 6 and beta in (4.1442, 3.7032, 3.3579):
                    d, s, q = stats[n, beta, geo, method]
                    print(f"n=6 beta={beta:.4f} G{geo} {method:7s} delta={d:+.7f} stat={s:.7f} quad_proxy={q:.7f}")
    rng = np.random.default_rng(625)
    pairs = {2: (0.7359, 0.6990), 3: (1.9387, 1.7906), 4: (2.9600, 2.6585), 6: (4.1442, 3.7032)}
    th = brentq(lambda d: budget(d / 1.8, d) - THRESHOLD, 0, 0.04)
    print(f"central scenario G2 threshold={th:.8f}")
    central_edges = []
    for n, (b0, b1) in pairs.items():
        x0, x1 = scales(n, b0), scales(n, b1)
        for method in ("spline", "simpson", "half"):
            keys = [(n, beta, 2, method) for beta in (b0, b1)]
            if not all(key in stats for key in keys):
                continue
            d, s, q = np.array([stats[key] for key in keys]).T
            center = crossing(x0, x1, *d, th)
            a, b = rng.normal(d, s, size=(50000, 2)).T
            keep = (a > b) & (b > 0)
            samples = crossing(x0[None, :], x1[None, :], a[keep, None], b[keep, None], th)
            lo, hi = np.quantile(samples, (0.16, 0.84), axis=0)
            linear = x0 + (x1 - x0) * (d[0] - th) / (d[0] - d[1])
            log_extrap = np.mean(b > th)
            converted = nominal_scale(n, center[0])
            print(f"n={n} {method:7s}: lm={center[0]:.4f} [{lo[0]:.4f},{hi[0]:.4f}], "
                  f"l={center[1]:.4f} [{lo[1]:.4f},{hi[1]:.4f}], "
                  f"l(converted)={converted:.4f}, lm(linear)={linear[0]:.4f}, draws with last above threshold={log_extrap:.1%}")
            if method == "spline":
                central_edges.append((n, center[0], (hi[0] - lo[0]) / 2))
    b0, b1 = pairs[6]
    x0, x1 = scales(6, b0), scales(6, b1)
    for method in ("spline", "half", "simpson"):
        g1_method = "spline" if method == "simpson" else method
        values = np.array([[stats[6, beta, 1, g1_method], stats[6, beta, 2, method]] for beta in (b0, b1)])
        a, b = values[:, :, 0].T
        sa, sb = values[:, :, 1].T
        w = budget(a, b)
        if method == "spline":
            rho = b / a
            print(f"n=6 rho={rho}, stat_sigma={rho*np.hypot(sa/a, sb/b)}")
        draw_a = rng.normal(a, sa, (50000, 2))
        draw_b = rng.normal(b, sb, (50000, 2))
        w0, w1 = budget(draw_a, draw_b).T
        w_edge = crossing(x0, x1, *w, THRESHOLD)
        samples = crossing(x0[None, :], x1[None, :], w0[:, None], w1[:, None], THRESHOLD)
        lo, hi = np.quantile(samples, (0.16, 0.84), axis=0)
        print(f"n=6 G1({g1_method})+G2({method}) budget envelope: W0={w}, "
              f"adverse W={budget(a,b,b,b)}, lower W={budget(a,b,first=.75)}, "
              f"lm={w_edge[0]:.4f} [{lo[0]:.4f},{hi[0]:.4f}], l={w_edge[1]:.4f} [{lo[1]:.4f},{hi[1]:.4f}]")
    return np.array(central_edges).T


def fits(n, y, error):
    for selected in (slice(None), slice(1, None)):
        x, v, s = n[selected], y[selected], error[selected]

        def fit(p):
            design = np.column_stack((np.ones(len(x)), (x / x[0]) ** -p))
            params = np.linalg.lstsq(design / s[:, None], v / s, rcond=None)[0]
            return np.sum(((design @ params - v) / s) ** 2), params

        optimum = minimize_scalar(lambda p: fit(p)[0], bounds=(0.1, 20), method="bounded")
        for p in (1, 2, optimum.x):
            residual, params = fit(p)
            print(f"power shape n={x.astype(int)} p={p:.3f}: lm_infty={params[0]:.4f}, "
                  f"weighted squared residual={residual:.3g} (stat-only weights, descriptive)")


def local_module(path):
    path = ROOT / path
    spec = importlib.util.spec_from_file_location("model", path)
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    return model


def models_and_cost():
    string = local_module("center-twist/string_twist.py")

    def model_budget(lm):
        tot, _ = string.delta_parts(lm * 0.3351)
        return tot["ub"] - tot["d0"]

    model_root = brentq(lambda lm: model_budget(lm) - THRESHOLD, 7, 9)
    print(f"string model aggregate W=0.0459 at lm={model_root:.4f}; 2.65/0.3351={2.65/0.3351:.4f}")
    model = local_module("lemma-N/neutral_model.py")
    print("neutral model roots (exact root solve within model, all glueball masses rescaled):")
    for gf in (.809, .831, .965, 1, 1.015, 1.084):
        edge = brentq(lambda lm: model.Delta0(0.3351 * lm, gf=gf, star=True) - 0.004, 6, 9)
        print(f"  gf={gf:.3f}: lm_N={edge:.4f}, Delta0(lm=8)={model.Delta0(0.3351*8, gf=gf, star=True):.4g}")
    print("planning costs, ignoring thermalization and scheduling:")
    for n, lm in ((8, 7.5), (8, 8), (8, 8.5), (12, 8)):
        beta = 4 * n / nominal_scale(n, lm)
        unit = 0.75 * beta**2 * n**4 / 3600
        print(f"  n={n}, lm={lm}: G1+G2={5*unit:.1f} h-core (1e-3) or {5*unit/4:.1f} (2e-3), "
              f"G3+G4={10*unit/4:.1f} (2e-3), full (G1+G2 at 1e-3)={7.5*unit:.1f}")
    print("linearized sigma(W) if all 4 single defects have sigma=0.002: "
          f"{0.002*np.linalg.norm([8,2,2,2]):.4f} near zero (independent errors)")


if __name__ == "__main__":
    print("RCM — numerical estimates, no interval certification. Statistical errors assume independent block means and nodes.")
    validation()
    fits(*twist_edges())
    models_and_cost()
