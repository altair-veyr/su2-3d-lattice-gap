"""ROA4 - bookkeeping of the rescaled flux theorem (OSA4 section 3): base 4 -> n, L = 8h -> 2nh.

The numerical constants of OSA3 (a, d, t, v, q, B, C, H, ...) enter only through ratios that do not
depend on n; they are re-certified by review-osare-astra-3/indep_flux.py (rerun into out/indep_flux_rerun.out).
Here we check, exactly, the integer/ratio bookkeeping that changes with n, for n = 3..64 and h = 2^j, j <= 10:
  * D4 applicability: L/n = 2h and 2L/(2n) = 2h are powers of two >= 2 (k >= 1), so t-exponents are t^{2h}, v^{2h};
  * column lengths m = 34 h L, n_col = 26 h L are integers; m/L = 34h; n_col/(2L) = 13h; 2L/(m - n_col) = 1/(4h);
  * base: times 4n, 5n on the section (2n)^2: 2n/(5n - 4n) = 2, 5n/n = 5, (4n)/(2n) = 2 (r_{4n} <= r_{2n}^2);
  * the three M-ranges [n,4n), [4n,32n), [32n 4^j, 128n 4^j) are contiguous and cover [n, inf);
    in the third, L = 2nh and 16h <= M/L < 64h;
  * final exponent: h^2 (M/L)^2 = M^2/(4 n^2), i.e. s_n = log(1/q)/(4 n^2), = log(1/q)/64 at n = 4.
"""
from fractions import Fraction as Q

bad = 0
for n in range(3, 65):
    # contiguity of the M ranges
    edges = [n, 4 * n, 32 * n]
    for j in range(0, 12):
        lo, hi = 32 * n * 4 ** j, 128 * n * 4 ** j
        bad += lo != edges[-1]
        edges.append(hi)
        h = 2 ** j
        L = 2 * n * h
        bad += not (Q(lo, L) == 16 * h and Q(hi, L) == 64 * h)
        bad += Q(L, n) != 2 * h or (2 * h) & (2 * h - 1) != 0
        bad += Q(2 * L, 2 * n) != 2 * h
        m, ncol = 34 * h * L, 26 * h * L
        bad += Q(m, L) != 34 * h or Q(ncol, 2 * L) != 13 * h or Q(2 * L, m - ncol) != Q(1, 4 * h)
        for M in (lo, (lo + hi) // 2, hi - 1):
            bad += Q(h * h) * Q(M, L) ** 2 != Q(M * M, 4 * n * n)
    bad += Q(2 * n, 5 * n - 4 * n) != 2 or Q(5 * n, n) != 5 or Q(4 * n, 2 * n) != 2
    # regime [n,4n) with L = n: (M/n) < 4 so delta(n,M,n) <= (M/n) delta_n < 4 D; widening exponent (M/n)^2
    # regime [4n,32n) with L = 2n: M/(2n) < 16
    bad += Q(4 * n - 1, n) >= 4 or Q(32 * n - 1, 2 * n) >= 16
print('bookkeeping violations for n = 3..64, h = 2^0..2^11:', bad)
q = Q(28, 100000)
print('s_n * n^2 = log(1/q)/4 =', __import__('math').log(1 / float(q)) / 4, '; at n = 4: s =',
      __import__('math').log(1 / float(q)) / 64, '(OSA3: > 0.127823)')
