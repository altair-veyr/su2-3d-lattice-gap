#!/usr/bin/env python3
"""Flux-box analysis: torelon (Polyakov) and 0++ correlators -> E_flux, E_0++ in lattice units, t*E1 vs 12.2.  [numerico]
Usage: analyze_flux.py OUTDIR [--nbin 32] [--chi2max 2.0] [--snr 0.5] [--n N] [--csv FILE] [--verbose] [--strong]
Input: OUTDIR/fx_*.jsonl written by run_flux.py (k>0 jobs).  One group = (Lx,Ly,Lt,beta), all chains pooled.
Units for the jackknife: each chain's blocks are cut into consecutive bins (about --nbin bins in total); errors = delete-1 jackknife.
Connected correlator: c_ab(tau) = C_ab(tau) - m_a m_b (m = mean of the operator; ~0 for the Polyakov loops by Z2 centre symmetry).
Estimators per class (G = 0++, Fx, Fy = flux along x / y, i.e. Polyakov loop of length Lx / Ly):
  diag_s : diagonal correlator at smearing level s;  gevp : principal correlator of the generalized eigenproblem c(tau) v = lam c(t0) v,
  t0 = 1, all smearing levels together (lam(tau) ~ A exp(-E (tau - t0))).
Plateau (automatic, declared): usable range tau = 1..tlast, tlast = last tau before the first with c<=0 or err/c > --snr (or Lt/2-1);
  tmin = smallest tau in [1, tlast-1] whose fit on [tmin, tlast] has chi2/dof <= --chi2max (dof = npts-2 >= 1);  if only 2 points
  are usable the effective mass ln(c(tau)/c(tau+1)) is reported and flagged 'unverified' (no chi2).  Fit: A exp(-E tau), uncorrelated
  chi2 with jackknife errors of c(tau) (declared approximation: data correlations ignored in chi2; E error from a full jackknife refit).
  Wrap-around e^{-E(Lt-tau)} is neglected (relative size e^{-E(Lt-2 tau)}, tiny for Lt >= 6n at the sizes of interest).
Selection reported as E: fits with chi2 check ('ok') before 2-point effective masses ('unverified'); then gevp before diag; then smallest tmin, then smallest error; E_1(S) = min over {G,Fx,Fy}
of (E - 0 sigma);  the pass criterion uses E - 2 sigma:  t*(E-2sigma) >= 12.2 with t = n (side of the cubic box of Delta; n = Lx for Lx=Ly=n
slices, the shorter side for 2n x n, n = Lx/2 for 2n x 2n via --t or the Lx,Ly rule below).
Other flux sectors (winding (1,1)) and operators not coupled to the chosen ones are not measured: E_1 is an UPPER estimate of the true
gap if a lower state is missed (declared; see README)."""
import sys, glob, json, argparse, collections, numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import eigh
from scipy.special import iv
ap = argparse.ArgumentParser(); ap.add_argument("out")
ap.add_argument("--nbin", type=int, default=32); ap.add_argument("--chi2max", type=float, default=2.0); ap.add_argument("--snr", type=float, default=0.5)
ap.add_argument("--csv", default=""); ap.add_argument("--verbose", action="store_true"); ap.add_argument("--strong", action="store_true")
ap.add_argument("--t", type=int, default=0, help="t = side of the cubic box (default: n = min(Lx,Ly))"); ap.add_argument("--thr", type=float, default=12.2)
a = ap.parse_args()
CL = ("G", "Fx", "Fy")

def load(out):
    G = collections.defaultdict(lambda: collections.defaultdict(list))
    for f in sorted(glob.glob(out.rstrip("/") + "/fx_*.jsonl")):
        for l in open(f):
            try: r = json.loads(l)
            except Exception: continue
            if r.get("k", 0) > 0: G[(r["Lx"], r["Ly"], r["Lt"], round(r["beta"], 4))][r["seed"]].append(r)
    return G

def units(chains, nbin):
    """list of (weights, dict) bins; every bin is the mean over its blocks"""
    q = max(1, nbin // len(chains)); U = []
    for sd, bl in chains.items():
        bl.sort(key=lambda r: r["blk"]); idx = np.array_split(np.arange(len(bl)), min(q, len(bl)))
        for ix in idx:
            if len(ix) == 0: continue
            rs = [bl[i] for i in ix]; U.append(rs)
    return U

def stack(U):
    """arrays: m[u, cl, lev], C[u, cl, lev, lev, tau] (symmetrised full matrix)"""
    r0 = U[0][0]; nlev = len(r0["lev"]); nT = len(r0["G"]["C"][0])
    m = np.zeros((len(U), 3, nlev)); C = np.zeros((len(U), 3, nlev, nlev, nT)); w = np.zeros(len(U))
    for u, rs in enumerate(U):
        w[u] = sum(r["nm"] for r in rs)
        for r in rs:
            for c, nm in enumerate(CL):
                m[u, c] += np.array(r[nm]["m"]) * r["nm"] / w[u]
                pr = 0
                for i in range(nlev):
                    for j in range(i, nlev):
                        v = np.array(r[nm]["C"][pr]) * r["nm"] / w[u]; C[u, c, i, j] += v
                        if i != j: C[u, c, j, i] += v
                        pr += 1
    return m, C, w

def jk_means(m, C, w):
    """full mean and leave-one-out means (weights w)"""
    W = w.sum(); fm = (m * w[:, None, None]).sum(0) / W; fC = (C * w[:, None, None, None, None]).sum(0) / W
    jm = [(fm * W - m[u] * w[u]) / (W - w[u]) for u in range(len(w))]
    jC = [(fC * W - C[u] * w[u]) / (W - w[u]) for u in range(len(w))]
    return (fm, fC), list(zip(jm, jC))

def connected(mC):
    m, C = mC; return C - np.einsum("cl,ck->clk", m, m)[..., None]

def gevp(c, t0=1):
    """c[lev,lev,tau] -> principal correlator lam[tau] (tau>t0), nan if not positive definite"""
    nl, _, nT = c.shape; lam = np.full(nT, np.nan)
    M0 = c[:, :, t0]
    try:
        for t in range(t0 + 1, nT):
            ev = eigh(0.5 * (c[:, :, t] + c[:, :, t].T), 0.5 * (M0 + M0.T), eigvals_only=True); lam[t] = ev[-1]
    except Exception: pass
    return lam

def fit_exp(tau, y, sig):
    """min chi2 of A exp(-E tau): for fixed E, A analytic. returns E, A, chi2"""
    w = 1 / sig ** 2
    def chi(E):
        f = np.exp(-E * tau); A = (w * f * y).sum() / (w * f * f).sum(); return (w * (y - A * f) ** 2).sum(), A
    r = minimize_scalar(lambda E: chi(E)[0], bounds=(-1, 30), method="bounded", options=dict(xatol=1e-9))
    c, A = chi(r.x); return r.x, A, c

def analyse_series(ser_full, ser_jk, t_lo, tmax, snr, chi2max, label):
    """ser_full[tau], ser_jk list of such arrays; returns dict(E,err,tmin,tlast,chi2dof,flag) or None"""
    N = len(ser_jk); S = np.array(ser_jk); err = np.sqrt((N - 1) / N * ((S - S.mean(0)) ** 2).sum(0))
    tlast = None
    for t in range(t_lo, tmax + 1):
        if not (ser_full[t] > 0) or not (err[t] / ser_full[t] <= snr): break
        tlast = t
    if tlast is None or tlast < t_lo + 1: return dict(E=np.nan, err=np.nan, tmin=-1, tlast=tlast if tlast else -1, chi2=np.nan, flag="no plateau (fewer than 2 usable tau)", meff=None)
    npts_all = tlast - t_lo + 1
    for tmin in range(t_lo, tlast):
        tau = np.arange(tmin, tlast + 1); n = len(tau)
        if n == 2:
            E = np.log(ser_full[tmin] / ser_full[tmin + 1]); flag = "unverified (2 points, effective mass)"
            Es = [np.log(s[tmin] / s[tmin + 1]) if s[tmin] > 0 and s[tmin + 1] > 0 else np.nan for s in S]; chi = np.nan
        else:
            E, A0, chi = fit_exp(tau, ser_full[tau], err[tau])
            if chi / (n - 2) > chi2max: continue
            flag = "ok"; Es = [fit_exp(tau, s[tau], err[tau])[0] if np.all(s[tau] > 0) else np.nan for s in S]; chi = chi / (n - 2)
        Es = np.array(Es); Es = Es[np.isfinite(Es)]
        if len(Es) < N * 0.8: continue
        e = np.sqrt((len(Es) - 1) / len(Es) * ((Es - Es.mean()) ** 2).sum())
        return dict(E=E, err=e, tmin=tmin, tlast=tlast, chi2=chi, flag=flag, meff=None)
    return dict(E=np.nan, err=np.nan, tmin=-1, tlast=tlast, chi2=np.nan, flag=f"no plateau with chi2/dof<={chi2max}", meff=None)

def analyse_group(key, chains):
    Lx, Ly, Lt, beta = key; U = units(chains, a.nbin); m, C, w = stack(U)
    if len(U) < 6: return None
    full, jk = jk_means(m, C, w); cf = connected(full); cj = [connected(j) for j in jk]
    nlev = m.shape[2]; nT = C.shape[-1]; tmax = nT - 2; res = {}
    for c, nm in enumerate(CL):
        cand = []
        for s in range(nlev):
            r = analyse_series(cf[c, s, s], [x[c, s, s] for x in cj], 1, tmax, a.snr, a.chi2max, f"{nm} diag{s}"); r["method"] = f"diag{s}"; cand.append(r)
        lam = gevp(cf[c]); lj = [gevp(x[c]) for x in cj]
        r = analyse_series(lam, lj, 2, tmax, a.snr, a.chi2max, f"{nm} gevp") if np.isfinite(lam[2:]).all() and nlev > 1 else dict(E=np.nan, err=np.nan, tmin=-1, tlast=-1, chi2=np.nan, flag="gevp unavailable", meff=None)
        r["method"] = "gevp"; cand.append(r)
        good = [r for r in cand if np.isfinite(r["E"])]
        best = sorted(good, key=lambda r: (r["flag"] != "ok", r["method"] != "gevp", r["tmin"], r["err"]))[0] if good else None
        res[nm] = dict(best=best, cand=cand)
        if a.verbose:   # effective masses of the diagonal correlators
            for s in range(nlev):
                cc = cf[c, s, s]; me = [np.log(cc[t] / cc[t + 1]) if cc[t] > 0 and cc[t + 1] > 0 else np.nan for t in range(1, nT - 1)]
                print(f"   {nm} diag{s} c(tau)=" + " ".join(f"{x:.3g}" for x in cc[:min(nT, 8)]) + " | meff(1..)=" + " ".join(f"{x:.3f}" for x in me[:6]))
    return res

G = load(a.out)
rows = []
print(f"{'Lx':>3}{'Ly':>3}{'Lt':>4}{'beta':>7} {'class':>4} {'method':>6} {'E':>9}{'+-':>8}  tmin tlast chi2/dof  flag")
for key in sorted(G, key=lambda k: (k[0], k[1], k[2], k[3])):
    Lx, Ly, Lt, beta = key; R = analyse_group(key, G[key])
    if R is None: print(f"{Lx:>3}{Ly:>3}{Lt:>4}{beta:>7.3f} too few bins"); continue
    t = a.t or min(Lx, Ly); E1 = []; Es = {}
    for nm in CL:
        b = R[nm]["best"]
        if nm == "Fy" and Lx == Ly: pass
        if b is None: print(f"{Lx:>3}{Ly:>3}{Lt:>4}{beta:>7.3f} {nm:>4} {'-':>6} {'no plateau':>9}"); continue
        print(f"{Lx:>3}{Ly:>3}{Lt:>4}{beta:>7.3f} {nm:>4} {b['method']:>6} {b['E']:>9.4f}{b['err']:>8.4f}  {b['tmin']:>4} {b['tlast']:>5} {b['chi2']:>8.2f}  {b['flag']}")
        Es[nm] = (b["E"], b["err"]); E1.append((b["E"], b["err"], nm))
    if len(Es) == 3:
        e, s, nm = min(E1, key=lambda x: x[0] - 2 * x[1]); lo = t * (e - 2 * s)
        print(f"     -> E1 = min = {e:.4f} +- {s:.4f} ({nm}),  t = {t}: t*E1 = {t*e:.3f} +- {t*s:.3f}, t*(E1-2sigma) = {lo:.3f}  {'>=' if lo >= a.thr else '<'} {a.thr}")
        rows.append((Lx, Ly, Lt, beta, t, Es["G"][0], Es["G"][1], Es["Fx"][0], Es["Fx"][1], Es["Fy"][0], Es["Fy"][1], e, s, t * e, t * s, int(lo >= a.thr)))
    if a.strong:
        u = iv(2, beta) / iv(1, beta)
        print(f"     strong-coupling prediction (leading, area law): E_Fx ~ -Lx ln u = {-Lx*np.log(u):.4f}, E_Fy ~ -Ly ln u = {-Ly*np.log(u):.4f}  (u = I2/I1 = {u:.5f})")
if a.csv and rows:
    open(a.csv, "w").write("Lx,Ly,Lt,beta,t,E_G,err_G,E_Fx,err_Fx,E_Fy,err_Fy,E1,err_E1,tE1,err_tE1,pass_2sigma\n" + "\n".join(",".join(f"{v:.8g}" for v in r) for r in rows) + "\n")
