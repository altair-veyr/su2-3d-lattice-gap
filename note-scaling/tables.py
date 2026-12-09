#!/usr/bin/env python3
"""Tables for note-scaling/note.tex (9 Dec 2026, revised after the GPT referee review-note-scaling/) [numerical; scale-setting
fits from the literature, see lit-continuum/README.md].

Inputs (read only): delta-map/out/delta_table.csv (n = 4, 6 integrated from beta = 0; n = 8 full run from 0, used only for the
anchor test) and delta-map/out/delta2/table_{8_10,12}.csv (n = 8, 10, 12 integrated from B0 = 3, 3, 4 with Delta(B0) = 0 ASSUMED).

Method.
 * Delta = W g, with W the Simpson (quadratic Lagrange, two-point Gauss per panel) integration matrix of the node derivatives
   g = dDelta/dbeta; W copied from review-note-scaling/recompute.py (GPT referee), which reproduces the archived Delta,
   Delta_err and Delta_trap to < 1e-7. Covariance C = W diag(g_err^2) W^T (independent nodes within a run).
 * Thresholds: Gaussian bootstrap of the nodes, g -> g + g_err * z, R replicas, fixed RNG seed; in each replica the crossing is
   the LAST UPWARD linear crossing in beta of the level; replicas with no crossing or with several upward crossings are counted.
   Reported: median and 16/84 (1 sigma) and 0.135/99.865 (3 sigma) percentiles. No pointwise envelopes Delta +- sigma.
 * Comparison (not a guaranteed error bound): shift of the central crossing when Simpson is replaced by the trapezoidal rule.
 * Anchor test for n = 8: Delta(8;3) from the full run from 0 (0.0487 +- 0.0507) added as an offset; in the Gaussian scenario the
   anchor is drawn independently of the run-2 nodes (an assumption: the beta = 3 node enters both integrals).
 * Replica acceptance: a replica is accepted if it has an upward crossing and Delta at the final node >= level; percentiles are
   conditional on acceptance.
 * Physical sizes (units of 1/g^2):
     bare      l0  = 4n/beta
     glueball  l_m = L*m/1.586,  a*m = 6.3/beta*(1 + c/beta), c = 0.9   -> l_m = 3.972*n/beta*(1 + c/beta)
     string    l_s = L*sqrt(sigma)/0.3351, beta_I*a*sqrt(sigma) = 1.341 - 0.421/beta_I, beta_I = beta*<plaq>_{2n} (Teper eq. 67)
 * One-step defect at equal size: D = Delta(2n; beta') - Delta(n; beta), sizes inverted on a fine grid of 40001 points (string: decreasing branch),
   errors from C by local interpolation, the two runs treated as independent (cross-covariance NOT estimated: seeds repeat at
   identical (N, beta, chain) across campaigns).
 * Tail: GLS fit of log Delta = c - kappa * l_m^2 with the full covariance (points 4 sigma < Delta < 1.5), as in the referee script.

Writes: note-scaling/tables.txt and note-scaling/tables/*.tex.   Usage (from mass_gap_YM/): .venv/bin/python note-scaling/tables.py"""
import csv, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "note-scaling")
os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)
R = 20000
RNG = np.random.default_rng(20261209)
LEVELS = (0.05, 0.1, 0.25, 0.5)
C_MASS = 0.9


def integration_matrix(beta, quadratic):
    """Copied from review-note-scaling/recompute.py: integrate each panel by two-point Gauss quadrature, exact for its interpolant."""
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
    def __init__(self, n, fn, origin):
        rows = [r for r in csv.DictReader(open(os.path.join(ROOT, fn))) if int(r["n"]) == n and float(r["beta"]) >= origin]
        a = np.array([[float(r[k]) for k in ("beta", "g", "g_err", "p_2n", "Delta", "Delta_err", "Delta_trap")] for r in rows])
        self.n, self.fn, self.origin = n, fn, origin
        self.beta, self.g, self.ge, self.plaq, d0, e0, t0 = a.T
        self.W = integration_matrix(self.beta, True)
        self.Wt = integration_matrix(self.beta, False)
        self.delta = self.W @ self.g
        self.trap = self.Wt @ self.g
        nw = self.W * self.ge
        self.cov = nw @ nw.T
        self.err = np.sqrt(np.diag(self.cov))
        self.recheck = max(np.abs(self.delta - d0).max(), np.abs(self.err - e0).max(), np.abs(self.trap - t0).max())

    def size(self, b, scale, c=C_MASS):
        if scale == "bare":
            return 4 * self.n / b
        if scale == "mass":
            return 3.972 * self.n / b * (1 + c / b)
        bI = b * np.interp(b, self.beta, self.plaq)
        return self.n * (1.341 - 0.421 / bI) / bI / 0.3351


def last_up(beta, y, T):
    """Last upward linear crossing of level T; returns (beta_c or nan, number of upward crossings)."""
    up = np.flatnonzero((y[:-1] < T) & (y[1:] >= T))
    if len(up) == 0 or y[-1] < T:
        return np.nan, len(up)
    i = up[-1]
    return beta[i] + (T - y[i]) * (beta[i + 1] - beta[i]) / (y[i + 1] - y[i]), len(up)


def last_up_many(beta, Y, T):
    """Vectorised over replicas (rows of Y)."""
    below = Y[:, :-1] < T
    above = Y[:, 1:] >= T
    up = below & above
    nup = up.sum(1)
    idx = np.where(up.any(1), up.shape[1] - 1 - np.argmax(up[:, ::-1], axis=1), -1)
    ok = (idx >= 0) & (Y[:, -1] >= T)
    i = np.clip(idx, 0, None)
    r = np.arange(len(Y))
    y0, y1 = Y[r, i], Y[r, i + 1]
    bc = beta[i] + (T - y0) * (beta[i + 1] - beta[i]) / (y1 - y0)
    return np.where(ok, bc, np.nan), nup


runs = {4: Run(4, "delta-map/out/delta_table.csv", 0), 6: Run(6, "delta-map/out/delta_table.csv", 0),
        8: Run(8, "delta-map/out/delta2/table_8_10.csv", 3), 10: Run(10, "delta-map/out/delta2/table_8_10.csv", 3),
        12: Run(12, "delta-map/out/delta2/table_12.csv", 4)}
full8 = Run(8, "delta-map/out/delta_table.csv", 0)
NS = sorted(runs)
txt = ["NUMERICAL / ESTIMATE. Bootstrap R = %d, seed 20261209, last upward crossing; Delta(B0)=0 assumed for n >= 8." % R]
for n, r in list(runs.items()) + [("8 full", full8)]:
    txt.append(f"n={n}: max |recomputed - archived| (Delta, err, trap) = {r.recheck:.1e}; max |Simpson - trap| = {np.abs(r.delta - r.trap).max():.4f}")
    assert r.recheck < 1e-6
txt.append("")

# ---------------- thresholds (bootstrap)
pct = lambda v, q: np.nanpercentile(v, q)
res = {}
txt.append("level | n | beta_c central | bootstrap median [16,84] | l0 [16,84] | l_m [16,84] [0.135,99.865] | l_s central | "
           "no-crossing % | multi-crossing % | Simpson->trap shift of l_m")
for T in LEVELS:
    for n in NS:
        r = runs[n]
        bc, _ = last_up(r.beta, r.delta, T)
        Z = RNG.standard_normal((R, len(r.g)))
        Y = (r.g + r.ge * Z) @ r.W.T
        bb, nup = last_up_many(r.beta, Y, T)
        none = np.mean(np.isnan(bb)) * 100
        multi = np.mean(nup > 1) * 100
        btr, _ = last_up(r.beta, r.trap, T)
        lm_b = r.size(bb, "mass")
        e = dict(bc=bc, med=pct(bb, 50), b16=pct(bb, 16), b84=pct(bb, 84),
                 l0=r.size(bc, "bare"), l0_16=r.size(pct(bb, 84), "bare"), l0_84=r.size(pct(bb, 16), "bare"),
                 lm=r.size(bc, "mass"), lm16=pct(lm_b, 16), lm84=pct(lm_b, 84), lm3lo=pct(lm_b, 0.135), lm3hi=pct(lm_b, 99.865),
                 ls=r.size(bc, "string"), none=none, multi=multi, trap=r.size(btr, "mass") - r.size(bc, "mass"))
        res[(T, n)] = e
        txt.append(f"{T:.2f} | {n:2d} | {bc:.3f} | {e['med']:.3f} [{e['b16']:.3f},{e['b84']:.3f}] | {e['l0']:.2f} [{e['l0_16']:.2f},{e['l0_84']:.2f}] | "
                   f"{e['lm']:.2f} [{e['lm16']:.2f},{e['lm84']:.2f}] [{e['lm3lo']:.2f},{e['lm3hi']:.2f}] | {e['ls']:.2f} | "
                   f"{none:.1f} | {multi:.1f} | {e['trap']:+.3f}")
    txt.append("")

lines = [r"\begin{tabular}{@{}c c c c c c c c c@{}}", r"\toprule",
         r"level & $n$ & $\beta_c$ & $\ell_0$ [$1\sigma$] & $\ell_m$ [$1\sigma$] & $\ell_m$ [$3\sigma$] & $\ell_\sigma$ & multi/rej. & trap \\",
         r"\midrule"]
for T in LEVELS:
    for k, n in enumerate(NS):
        e = res[(T, n)]
        lev = f"{T:g}" if k == 0 else ""
        lines.append(f"{lev} & {n} & {e['bc']:.2f} & {e['l0']:.2f} [{e['l0_16']:.2f},\\,{e['l0_84']:.2f}] & "
                     f"{e['lm']:.2f} [{e['lm16']:.2f},\\,{e['lm84']:.2f}] & [{e['lm3lo']:.2f},\\,{e['lm3hi']:.2f}] & {e['ls']:.2f} & "
                     f"{e['multi']:.0f}/{e['none']:.0f}\\,\\% & ${e['trap']:+.2f}$ \\\\")
    if T != LEVELS[-1]:
        lines.append(r"\addlinespace")
lines += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(OUT, "tables", "thresholds.tex"), "w").write("\n".join(lines) + "\n")

# ---------------- anchor sensitivity (n = 8)
j = np.searchsorted(full8.beta, 3.0)
A8, eA8 = full8.delta[j], full8.err[j]
txt.append(f"Anchor test n=8: full run from 0 gives Delta(8;3) = {A8:.4f} +- {eA8:.4f} (trapezoid {full8.trap[j]:.4f})")
r = runs[8]
anchor_rows = []
for T in LEVELS:
    b0, _ = last_up(r.beta, r.delta, T)
    b1, _ = last_up(r.beta, r.delta + A8, T)
    Z = RNG.standard_normal((R, len(r.g)))
    Y = (r.g + r.ge * Z) @ r.W.T + (A8 + eA8 * RNG.standard_normal(R))[:, None]
    bb, _ = last_up_many(r.beta, Y, T)
    lb = r.size(bb, "mass")
    none = np.mean(np.isnan(bb)) * 100
    above = np.mean(Y[:, 0] >= T) * 100
    txt.append(f"  level {T:.2f}: l_m anchor 0 -> {r.size(b0, 'mass'):.2f}; anchor {A8:.4f} -> {r.size(b1, 'mass'):.2f}; "
               f"anchor ~ N({A8:.3f},{eA8:.3f}) independent of the run-2 nodes: median {np.nanmedian(lb):.2f} [16,84] [{pct(lb,16):.2f},{pct(lb,84):.2f}] "
               f"(accepted replicas), start above level {above:.1f} %, no accepted upward crossing {none:.1f} %")
    anchor_rows.append(f"{T:g} & {r.size(b0, 'mass'):.2f} & {r.size(b1, 'mass'):.2f} & {np.nanmedian(lb):.2f} [{pct(lb,16):.2f},\\,{pct(lb,84):.2f}] & {above:.1f}\\,\\% & {none:.1f}\\,\\% \\\\")
txt.append("")
lines = [r"\begin{tabular}{@{}c c c c c c@{}}", r"\toprule",
         r"level & anchor $0$ & anchor $0.0487$ & anchor $\sim N(0.0487,0.0507)$ [$1\sigma$] & start above & no crossing \\", r"\midrule"] \
    + anchor_rows + [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(OUT, "tables", "anchor.tex"), "w").write("\n".join(lines) + "\n")

# ---------------- spread across n, and optimal c
txt.append("Spread across n of central threshold sizes: rms/mean and (max-min)/mean in %")
stats = {}
for T in LEVELS:
    for key in ("l0", "lm", "ls"):
        v = np.array([res[(T, n)][key] for n in NS])
        stats[(T, key)] = (v.mean(), (v.max() - v.min()) / v.mean() * 100, v.std() / v.mean() * 100)
        txt.append(f"level {T:.2f} {key}: mean {v.mean():.2f}, max-min {stats[(T, key)][1]:.1f} %, rms {stats[(T, key)][2]:.1f} %")
cgrid = np.linspace(0, 3, 3001)
for T in LEVELS:
    bcs = np.array([res[(T, n)]["bc"] for n in NS]); ns = np.array(NS)
    rms = [np.std(3.972 * ns / bcs * (1 + c / bcs)) / np.mean(3.972 * ns / bcs * (1 + c / bcs)) * 100 for c in cgrid]
    k = int(np.argmin(rms))
    stats[(T, "copt")] = (cgrid[k], rms[k])
    txt.append(f"level {T:.2f}: c minimising the glueball rms = {cgrid[k]:.2f} (rms {rms[k]:.2f} %); c = 0.9 -> {rms[900]:.2f} %; c = 0 -> {rms[0]:.2f} %")
txt.append("")
lines = [r"\begin{tabular}{@{}c l c c c@{}}", r"\toprule",
         r"level & size variable & mean & (max$-$min)/mean & rms/mean \\", r"\midrule"]
names = {"l0": r"$\ell_0$ (bare)", "lm": r"$\ell_m$ (glueball, $c=0.9$)", "ls": r"$\ell_\sigma$ (string)"}
for T in LEVELS:
    for k, key in enumerate(("l0", "lm", "ls")):
        mean, spread, rms = stats[(T, key)]
        lines.append(f"{f'{T:g}' if k == 0 else ''} & {names[key]} & {mean:.2f} & {spread:.1f}\\,\\% & {rms:.1f}\\,\\% \\\\")
    c, rm = stats[(T, "copt")]
    lines.append(f" & \\quad optimal $c={c:.2f}$ & & & {rm:.1f}\\,\\% \\\\")
    if T != LEVELS[-1]:
        lines.append(r"\addlinespace")
lines += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(OUT, "tables", "spread.tex"), "w").write("\n".join(lines) + "\n")

# ---------------- one-step defect at equal size, three scales


def at_size(r, target, scale):
    bmin = r.beta[r.beta > 0][0]
    grid = np.linspace(bmin, r.beta[-1], 40001)
    s = r.size(grid, scale)
    if scale == "string":
        keep = grid * np.interp(grid, r.beta, r.plaq) > 2 * 0.421 / 1.341   # decreasing branch
        grid, s = grid[keep], s[keep]
    if not (s.min() <= target <= s.max()):
        return None
    b = np.interp(target, s[::-1], grid[::-1])
    i = min(np.searchsorted(r.beta, b, side="right") - 1, len(r.beta) - 2)
    f = (b - r.beta[i]) / (r.beta[i + 1] - r.beta[i])
    w = np.array([1 - f, f])
    return b, np.interp(b, r.beta, r.delta), np.sqrt(w @ r.cov[i:i + 2, i:i + 2] @ w), np.interp(b, r.beta, r.trap)


txt.append("One-step defect D = Delta(2n) - Delta(n) at equal size (errors nominal: runs treated as independent)")
rows = []
maxz = {"bare": 0, "mass": 0, "string": 0}
for n, m in ((4, 8), (6, 12)):
    for size in (8.0, 7.5, 7.0, 6.5, 6.0):
        row = [f"${n}\\to{m}$", f"{size:.1f}"]
        out = [f"{n}->{m} {size:.1f}"]
        for scale in ("bare", "mass", "string"):
            x, y = at_size(runs[n], size, scale), at_size(runs[m], size, scale)
            if x and y:
                D, s = y[1] - x[1], np.hypot(x[2], y[2])
                maxz[scale] = max(maxz[scale], abs(D) / s)
                out.append(f"{scale}: {D:+.3f} +- {s:.3f} (beta {x[0]:.2f}/{y[0]:.2f}; trap-Simpson {(y[3]-x[3])-D:+.3f})")
                row.append(f"${D:+.3f}\\pm{s:.3f}$")
            else:
                out.append(f"{scale}: -"); row.append("--")
        txt.append(" | ".join(out)); rows.append(" & ".join(row) + r" \\")
txt.append("max |D|/sigma: " + ", ".join(f"{k} {v:.2f}" for k, v in maxz.items()))
txt.append("")
lines = [r"\begin{tabular}{@{}c c c c c@{}}", r"\toprule",
         r"pair & size & equal $\ell_0$ (bare) & equal $\ell_m$ (glueball) & equal $\ell_\sigma$ (string) \\", r"\midrule"] \
    + rows + [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(OUT, "tables", "onestep.tex"), "w").write("\n".join(lines) + "\n")

# ---------------- tail: GLS with full covariance
txt.append("Tail: GLS log Delta = c - kappa*l^p with full covariance, points 4 sigma < Delta < 1.5 (sigma/g^4 = 0.3351^2 = 0.1123)")
rows = []
for n in NS:
    r = runs[n]
    sel = (r.delta > 4 * r.err) & (r.delta < 1.5)
    d = r.delta[sel]
    L = np.linalg.cholesky(r.cov[np.ix_(sel, sel)] / np.outer(d, d))
    res_p = {}
    for var, ell in (("l0", r.size(r.beta[sel], "bare")), ("lm", r.size(r.beta[sel], "mass"))):
        for p in (1, 2):
            X = np.linalg.solve(L, np.column_stack((np.ones(len(ell)), -ell ** p)))
            yv = np.linalg.solve(L, np.log(d))
            par, *_ = np.linalg.lstsq(X, yv, rcond=None)
            chi2 = float(np.sum((yv - X @ par) ** 2))
            se = float(np.sqrt(np.linalg.inv(X.T @ X)[1, 1]))
            res_p[(var, p)] = (par[1], se, chi2)
    k0, s0, _ = res_p[("l0", 2)]; km, sm, cm = res_p[("lm", 2)]; _, _, c1 = res_p[("lm", 1)]
    txt.append(f"n={n:2d} points {sel.sum()} (dof {sel.sum()-2}): kappa(l0^2) = {k0:.3f} +- {s0:.3f}; kappa(l_m^2) = {km:.3f} +- {sm:.3f}, "
               f"chi2 {cm:.2f}; linear-in-l_m chi2 {c1:.2f}")
    rows.append(f"{n} & {sel.sum()} & ${k0:.3f}\\pm{s0:.3f}$ & ${km:.3f}\\pm{sm:.3f}$ & {cm:.1f} & {c1:.1f} \\\\")
txt.append("")
lines = [r"\begin{tabular}{@{}c c c c c c@{}}", r"\toprule",
         r"$n$ & points & $\kappa$ ($\ell_0^2$) & $\kappa$ ($\ell_m^2$) & $\chi^2$ ($\ell_m^2$) & $\chi^2$ ($\ell_m^1$) \\", r"\midrule"] \
    + rows + [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(OUT, "tables", "tail.tex"), "w").write("\n".join(lines) + "\n")

# ---------------- sign of dDelta/dbeta
txt.append("Sign of g = dDelta/dbeta on all nodes with beta > 0")
tot = neg = 0
for name, r in [(f"n={n}", runs[n]) for n in NS] + [("n=8 (full run)", full8)]:
    m = r.beta > 0
    z = r.g[m] / r.ge[m]
    tot += m.sum(); neg += (z < 0).sum()
    txt.append(f"{name}: nodes {m.sum()}, negative {(z < 0).sum()}, min g/sigma {z.min():+.2f} at beta {r.beta[m][z.argmin()]:.2f}, below -2 sigma {(z < -2).sum()}")
txt.append(f"total nodes {tot}, negative {neg}")
txt.append("")

open(os.path.join(OUT, "tables.txt"), "w").write("\n".join(txt) + "\n")
print("\n".join(txt))
