"""Independent referee checks for monotonicity-cert (MCE).  Run from the project root:
   OMP_NUM_THREADS=1 nice -n 10 .venv/bin/python review-continuum-dic14/mce_indep.py
 A  own brute-force enumeration of link-even plaquette sets on the 2^3 torus (sizes <= 6)          [D, finite check]
 B  own exact-rational re-check of the polymer constants (r, q, u, t, b, s) and the two Cauchy tails  [cert]
 C  Fuss-Catalan numbers 1, 12, 210 (subtrees of the 12-ary tree)                                   [D]
 D  MC consistency: small-beta series at beta = 0.5 and the large-beta limit (1 - N^3/12^3)/3 by a + b/beta fits [N]
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
import numpy as np, re

print("A. link-even plaquette subsets of the periodic 2^3 torus")
N = 2
def lid(x, mu):  # link index
    return ((x[0] % N) * N * N + (x[1] % N) * N + (x[2] % N)) * 3 + mu
plaqs = []
for x0 in range(N):
    for x1 in range(N):
        for x2 in range(N):
            x = (x0, x1, x2)
            for mu in range(3):
                for nu in range(mu + 1, 3):
                    xm = list(x); xm[mu] += 1; xn = list(x); xn[nu] += 1
                    links = [lid(x, mu), lid(xm, nu), lid(xn, mu), lid(x, nu)]
                    mask = 0
                    for l in links: mask ^= 1 << l   # parity of incidences
                    plaqs.append(mask)
print("  plaquettes:", len(plaqs), "(3V = 24)")
counts = {}
for k in range(1, 7):
    c = 0
    for S in combinations(range(len(plaqs)), k):
        m = 0
        for p in S: m ^= plaqs[p]
        if m == 0: c += 1
    counts[k] = c
print("  number of link-even subsets by size:", counts, "(README: 6 planes at size 4, 8 cubes at size 6, none else)")

print("B. polymer constants and Cauchy tails, own code (exact Fractions)")
r = Q(1, 41); q = r * r / (8 * (1 - r)); u = (r + r * r / (2 * (1 - r)) + q) / (1 - q); s = Q(1, 125)
t = u / (1 - s) ** 13; b = Q(49, 1000)
print("  t(1+b)^12 <= b :", t * (1 + b) ** 12 <= b, float(t * (1 + b) ** 12), "; (1-s)(b-t-12t^2-210t^3) <= s :",
      (1 - s) * (b - t - 12 * t ** 2 - 210 * t ** 3) <= s, float((1 - s) * (b - t - 12 * t ** 2 - 210 * t ** 3)), "vs s =", float(s))
# |c-1| <= q check numerically on |z| = r: c(z) = int exp(zX), X = cos(theta) with density (2/pi) sin^2
th = np.linspace(0, np.pi, 20001); w = (2 / np.pi) * np.sin(th) ** 2
mx = 0
for ph in np.linspace(0, 2 * np.pi, 73):
    z = float(r) * np.exp(1j * ph); c = np.trapezoid(w * np.exp(z * np.cos(th)), th)
    mx = max(mx, abs(c - 1))
print("  max_{|z|=1/41} |c(z)-1| = %.3e <= q = %.3e : %s" % (mx, float(q), mx <= float(q)))
def tail(V, d, B0):
    M = 6 * V * s / (1 - s); x = (B0 / r) ** 2
    return M / r ** d * (d * x / (1 - x) + 2 * x / (1 - x) ** 2)
B0 = Q(1, 5000); T2 = tail(8, 6, B0) * B0 ** 2 + 6 * Q(1, 256) * B0 ** 2
print("  N=2: tail radius on delta'/beta^3 = %.4e <= 3/64 = %.4e : %s" % (float(T2), 3 / 64, T2 <= Q(3, 64)))
B0 = Q(1, 10 ** 19); T4 = tail(64, 16, B0)
print("  N=4: tail radius on delta'/beta^15 = %.4e <= 15/2^27 = %.4e : %s" % (float(T4), 15 / 2 ** 27, T4 <= Q(15, 2 ** 27)))
for B0 in (Q(1, 2000), Q(1, 3000), Q(1, 4000)):
    print("     (N=2 with B0 = %s: %s)" % (B0, tail(8, 6, B0) * B0 ** 2 + 6 * Q(1, 256) * B0 ** 2 <= Q(3, 64)))
print("  leading coefficients: 16*15/2^30 = 15/2^26 =", Q(16 * 15, 2 ** 30) == Q(15, 2 ** 26), "; 4*3/128 = 3/32 :", 4 * Q(3, 128) == Q(3, 32))

print("C. Fuss-Catalan c_k = C(12k,k)/(11k+1):", [comb(12 * k, k) // (11 * k + 1) for k in (1, 2, 3)])

print("D. MC consistency (continuum-push/mc/out_M.txt) [N]")
rows = {}
for line in open("continuum-push/mc/out_M.txt"):
    m = re.match(r"\s+([0-9.]+)\s+(\d\.\d+\(.*)", line)
    if not m: continue
    vals = re.findall(r"(\d\.\d+)\(\s*(\d+)e-6\)", m.group(2))
    if len(vals) == 6: rows[float(m.group(1))] = [(float(a), float(e) * 1e-6) for a, e in vals]
sides = [2, 3, 4, 6, 8, 12]
b = 0.5; (e2, s2), (e4, s4), (e12, s12) = rows[b][0], rows[b][2], rows[b][5]
print("  beta=0.5: MC delta'_2 ~ 24(e12-e2) = %.4f +- %.4f ; series 4(3/128)b^3 - 6(1/256)b^5 = %.4f (outside the certified disk, heuristic)"
      % (24 * (e12 - e2), 24 * np.hypot(s2, s12), 4 * 3 / 128 * b ** 3 - 6 / 256 * b ** 5))
print("            MC delta'_4 ~ 192(e12-e4) = %.4f +- %.4f ; series ~ %.1e" % (192 * (e12 - e4), 192 * np.hypot(s4, s12), 16 * 15 / 2 ** 30 * b ** 15))
for Nn, idx in ((2, 0), (4, 2)):
    bs = [5.0, 6.5, 9.0, 14.0]
    y = np.array([bb * Nn ** 3 * (rows[bb][5][0] - rows[bb][idx][0]) for bb in bs])
    sy = np.array([bb * Nn ** 3 * np.hypot(rows[bb][5][1], rows[bb][idx][1]) for bb in bs])
    X = np.vstack([np.ones(len(bs)), 1 / np.array(bs)]).T; Wm = np.diag(1 / sy ** 2)
    cov = np.linalg.inv(X.T @ Wm @ X); coef = cov @ X.T @ Wm @ y
    X3 = np.vstack([np.ones(len(bs)), 1 / np.array(bs), 1 / np.array(bs) ** 2]).T
    cov3 = np.linalg.inv(X3.T @ Wm @ X3); coef3 = cov3 @ X3.T @ Wm @ y
    print("  N=%d: beta N^3 (e12-eN) at beta=5,6.5,9,14: %s ; fit a+b/beta: a = %.3f +- %.3f ; a+b/beta+c/beta^2: a = %.3f +- %.3f ; [D] limit (1-N^3/1728)/3 = %.4f"
          % (Nn, np.round(y, 3), coef[0], np.sqrt(cov[0, 0]), coef3[0], np.sqrt(cov3[0, 0]), (1 - Nn ** 3 / 1728) / 3))
