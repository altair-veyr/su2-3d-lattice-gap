"""ROA4 - the fourth-derivative hypothesis of OSA4 section 1 on two toy models. [N]

(A) 3D Villain U(1), photon part (continuum-toy/README.md section 2, [D] there):
    delta_G(N; beta) = B(N/beta) + Q_N + H_N with Q_N, H_N independent of beta and
    B(t) = (1/2) log(t/2pi) + 3 log Theta(t/2), Theta(y) = sum_n exp(-y n^2).
    Hence Delta_N(beta) = 8 delta_G(N) - delta_G(2N) = G(N/beta) + const, G(t) = 8B(t) - B(2t), and
    beta^4 d^4/dbeta^4 Delta_N = Phi(t) := [D(D+1)(D+2)(D+3) G](t), D = t d/dt   (exact identity).
    So h^4 Delta'''' = (h/beta)^4 Phi(t): hypothesis 2 of OSA4 holds for beta >= h (max Phi/0.6)^(1/4).
    Monopole terms (relative size <= V h_beta, exponentially small) are NOT controlled here in
    derivative form [S].
(B) 2D Wilson SU(2) (exact Bessel model), variable x = sqrt(beta) (the 2D analogue of 1/a),
    Delta_2(n) = 4 delta_{n^2} - delta_{4n^2}, delta_A = log sum_{nu>=1} u_nu^A, u_nu = prod_{k<nu} R_k,
    R_k = I_{k+1}/I_k. Derivatives in beta are computed in Taylor mode from the Riccati equation
    R_k' = 1 - (2k+1) R_k/beta - R_k^2 (exact ODE, continuum-toy section 1); only the initial values
    R_k(beta0) come from the backward continued fraction, 50-digit decimals. Cross-check: 4th central differences of a 60-digit
    decimal Bessel series (independent of scipy and of the Riccati route).
"""
import math
from decimal import Decimal as Dm, getcontext

ORDER = 5  # coefficients 0..4


# ---------------- truncated Taylor series (float) ----------------
def s_mul(a, b):
    r = [0.0] * ORDER
    for i in range(ORDER):
        if a[i] == 0.0:
            continue
        for j in range(ORDER - i):
            r[i + j] += a[i] * b[j]
    return r


def s_add(a, b):
    return [u + v for u, v in zip(a, b)]


def s_scale(a, c):
    return [c * u for u in a]


def s_exp(a):
    # exp(a0 + w) = e^{a0} * sum w^k/k!
    w = [0.0] + a[1:]
    r, p = [1.0] + [0.0] * (ORDER - 1), [1.0] + [0.0] * (ORDER - 1)
    for k in range(1, ORDER):
        p = s_mul(p, w)
        r = s_add(r, s_scale(p, 1.0 / math.factorial(k)))
    return s_scale(r, math.exp(a[0]))


def s_log(a):
    w = s_scale([0.0] + a[1:], 1.0 / a[0])
    r, p = [math.log(a[0])] + [0.0] * (ORDER - 1), [1.0] + [0.0] * (ORDER - 1)
    for k in range(1, ORDER):
        p = s_mul(p, w)
        r = s_add(r, s_scale(p, (-1) ** (k + 1) / k))
    return r


def s_compose(a, e):
    """a(eps) with eps = e(eta), e[0] = 0."""
    r, p = [0.0] * ORDER, [1.0] + [0.0] * (ORDER - 1)
    for k in range(ORDER):
        r = s_add(r, s_scale(p, a[k]))
        p = s_mul(p, e)
    return r


# ---------------- (A) Villain U(1) photon part ----------------
def theta_derivs(y):
    """log Theta(y) and its first four derivatives (cumulants of -n^2 under weights e^{-y n^2})."""
    nmax = int(math.sqrt(80.0 / y)) + 2
    m = [0.0] * 5
    for n in range(-nmax, nmax + 1):
        w = math.exp(-y * n * n)
        for k in range(5):
            m[k] += w * (-(n * n)) ** k
    m = [v / m[0] for v in m]
    m1, m2, m3, m4 = m[1], m[2], m[3], m[4]
    k1 = m1
    k2 = m2 - m1 ** 2
    k3 = m3 - 3 * m1 * m2 + 2 * m1 ** 3
    k4 = m4 - 4 * m1 * m3 - 3 * m2 ** 2 + 12 * m1 ** 2 * m2 - 6 * m1 ** 4
    return k1, k2, k3, k4


def B_derivs(t):
    """B, B', B'', B''', B'''' at t (derivatives in t)."""
    k1, k2, k3, k4 = theta_derivs(t / 2)
    # (1/2) log t : 1/(2t), -1/(2t^2), 1/t^3, -3/t^4 ; 3 log Theta(t/2): chain factor (1/2)^k
    return (0.5 / t + 3 * k1 / 2,
            -0.5 / t ** 2 + 3 * k2 / 4,
            1.0 / t ** 3 + 3 * k3 / 8,
            -3.0 / t ** 4 + 3 * k4 / 16)


def Phi(t):
    # G(t) = 8B(t) - B(2t); D(D+1)(D+2)(D+3) = t^4 d^4 + 12 t^3 d^3 + 36 t^2 d^2 + 24 t d
    b1 = B_derivs(t)
    b2 = B_derivs(2 * t)
    g = [8 * b1[i] - (2 ** (i + 1)) * b2[i] for i in range(4)]  # G', G'', G''', G''''
    return t ** 4 * g[3] + 12 * t ** 3 * g[2] + 36 * t ** 2 * g[1] + 24 * t * g[0]


def Gdec(t, prec=50):
    getcontext().prec = prec
    t = Dm(t)

    def B(tt):
        y = tt / 2
        th = Dm(0)
        nmax = int(math.sqrt(150.0 / float(y))) + 2
        for n in range(-nmax, nmax + 1):
            th += (-y * n * n).exp()
        return (tt / (2 * Dm(math.pi))).ln() / 2 + 3 * th.ln()

    return 8 * B(t) - B(2 * t)


def Phi_fd(t, hstep='1e-4'):
    """D(D+1)(D+2)(D+3)G by finite differences in s = log t, in 50-digit decimals."""
    getcontext().prec = 50
    hs = Dm(hstep)
    s0 = Dm(t).ln()
    f = {j: Gdec((s0 + j * hs).exp()) for j in (-3, -2, -1, 0, 1, 2, 3)}
    # central differences, error O(h^2)
    d1 = (f[1] - f[-1]) / (2 * hs) - (f[2] - 2 * f[1] + 2 * f[-1] - f[-2]) / (12 * hs)  # O(h^4) not needed
    d1 = (-f[2] + 8 * f[1] - 8 * f[-1] + f[-2]) / (12 * hs)
    d2 = (-f[2] + 16 * f[1] - 30 * f[0] + 16 * f[-1] - f[-2]) / (12 * hs ** 2)
    d3 = (-f[3] + 8 * f[2] - 13 * f[1] + 13 * f[-1] - 8 * f[-2] + f[-3]) / (8 * hs ** 3)
    d4 = (-f[3] + 12 * f[2] - 39 * f[1] + 56 * f[0] - 39 * f[-1] + 12 * f[-2] - f[-3]) / (6 * hs ** 4)
    # (D)(D+1)(D+2)(D+3) with D = d/ds : D^4 + 6 D^3 + 11 D^2 + 6 D
    return float(d4 + 6 * d3 + 11 * d2 + 6 * d1)


print('(A) 3D Villain U(1), photon part: Phi(t) = beta^4 d^4/dbeta^4 [8 delta_N - delta_2N], t = N/beta')
print('    t        Phi(t)          Phi_fd(t) [50-digit decimal FD]   beta_min(h=1) = (|Phi|/0.6)^(1/4)')
ts = [0.05, 0.1, 0.2, 0.5, 1, 2, 3, 5, 8, 12, 20, 50, 100]
phimax = 0.0
for t in ts:
    p = Phi(t)
    pf = Phi_fd(t)
    phimax = max(phimax, p)
    print('  %6.2f  %+.10e  %+.10e   %.4f' % (t, p, pf, (abs(p) / 0.6) ** 0.25))
# fine scan for the max of Phi (the one-sided hypothesis needs only the upper side)
grid = [0.02 * 1.01 ** i for i in range(1000)]
vals = [(Phi(t), t) for t in grid if t <= 200]
pmax, tmax = max(vals)
pmin, tmin = min(vals)
print('  scan t in [0.02, 200]: max Phi = %.6g at t = %.4g ; min Phi = %.6g at t = %.4g' % (pmax, tmax, pmin, tmin))
print('  => hypothesis 2 (h=1) holds on the whole Gaussian part as soon as beta >= %.4f' % (max(pmax, 0) / 0.6) ** 0.25)
print('  exact limits: Phi -> -42 for t -> 0 (G ~ -7 log t) and Phi -> +21 for t -> inf (G ~ (7/2) log t)')
print('  seed floor (continuum-toy, [D] there): liminf delta(N^3; N/t) >= 1/20 + 4/550 for every t > 0,')
print('  so hypothesis 1 (seed on a ray) fails while hypothesis 2 holds: the scheme sees U(1) only through the seed.')


# ---------------- (B) 2D SU(2) ----------------
# Decimal Taylor mode (50 digits); R_k(beta0) from the backward continued fraction
# R_{k-1} = 1/(2k/beta + R_k) (Bessel recurrence, DLMF 10.29.1), started at K = 3 beta + 200 with R_K = 0.
NU = 30


def d_mul(a, b):
    r = [Dm(0)] * ORDER
    for i in range(ORDER):
        for j in range(ORDER - i):
            r[i + j] += a[i] * b[j]
    return r


def d_add(a, b):
    return [u + v for u, v in zip(a, b)]


def d_scale(a, c):
    return [c * u for u in a]


def d_exp(a):
    w = [Dm(0)] + a[1:]
    r, p = [Dm(1)] + [Dm(0)] * (ORDER - 1), [Dm(1)] + [Dm(0)] * (ORDER - 1)
    f = Dm(1)
    for k in range(1, ORDER):
        p = d_mul(p, w)
        f *= k
        r = d_add(r, d_scale(p, 1 / f))
    return d_scale(r, a[0].exp())


def d_log(a):
    w = d_scale([Dm(0)] + a[1:], 1 / a[0])
    r, p = [a[0].ln()] + [Dm(0)] * (ORDER - 1), [Dm(1)] + [Dm(0)] * (ORDER - 1)
    for k in range(1, ORDER):
        p = d_mul(p, w)
        r = d_add(r, d_scale(p, Dm((-1) ** (k + 1)) / k))
    return r


def d_compose(a, e):
    r, p = [Dm(0)] * ORDER, [Dm(1)] + [Dm(0)] * (ORDER - 1)
    for k in range(ORDER):
        r = d_add(r, d_scale(p, a[k]))
        p = d_mul(p, e)
    return r


def ratios(beta):
    getcontext().prec = 50
    K = int(3 * beta) + 200
    R = Dm(0)
    out = {}
    for k in range(K, 0, -1):
        R = 1 / (2 * (k + 1) / beta + R)  # R_k = I_{k+1}/I_k = 1/(2(k+1)/beta + R_{k+1})
        if k <= NU:
            out[k] = R
    return [out[k] for k in range(1, NU + 1)]


def delta_series(A, beta0, R0):
    invb = [Dm((-1) ** m) / beta0 ** (m + 1) for m in range(ORDER)]
    Rs = []
    for k in range(1, NU + 1):
        r = [R0[k - 1]] + [Dm(0)] * (ORDER - 1)
        for m in range(ORDER - 1):
            rhs = d_add(d_scale(d_mul(r, invb), -(2 * k + 1)), d_scale(d_mul(r, r), -1))
            rhs[0] += 1
            r[m + 1] = rhs[m] / (m + 1)
        Rs.append(r)
    S = [Dm(1)] + [Dm(0)] * (ORDER - 1)
    logu = [Dm(0)] * ORDER
    for nu in range(2, NU + 1):
        logu = d_add(logu, d_log(Rs[nu - 2]))  # u_nu = prod_{k=1}^{nu-1} R_k
        S = d_add(S, d_exp(d_scale(logu, A)))
    return d_log(S)


def Delta2_x_series(n, x0):
    getcontext().prec = 50
    x0 = Dm(x0)
    beta0 = x0 * x0
    R0 = ratios(beta0)
    d = d_add(d_scale(delta_series(n * n, beta0, R0), 4), d_scale(delta_series(4 * n * n, beta0, R0), -1))
    e = [Dm(0), 2 * x0, Dm(1), Dm(0), Dm(0)]  # beta - beta0 = 2 x0 eta + eta^2
    return [float(v) for v in d_compose(d, e)]


def bessel_series(j, b):
    term = Dm(1)
    for i in range(1, j + 1):
        term *= b / (2 * i)
    s, k = term, 0
    while True:
        k += 1
        term *= b * b / (4 * k * (j + k))
        if term < s * Dm('1e-70'):
            return s
        s += term


def Delta2_dec(n, x):
    b = Dm(x) ** 2
    a = bessel_series(1, b)

    def dl(A):
        return sum((bessel_series(j, b) / a) ** A for j in range(1, 16)).ln()

    return 4 * dl(n * n) - dl(4 * n * n)


print('\n(B) 2D SU(2): d^4/dx^4 Delta_2(n; x^2), x = sqrt(beta), n = 2 x0 (A/beta = 4)')
print('   x0   n   Delta_2          x0^4 * d4/dx4 Delta_2   (Riccati Taylor mode)   [decimal FD check]')
for x0 in (4, 8, 16, 32, 64):
    n = 2 * x0
    s = Delta2_x_series(n, x0)
    d4 = 24 * s[4]
    line = '  %3d %4d  %.10e   %+.8e' % (x0, n, s[0], x0 ** 4 * d4)
    if x0 <= 16:
        getcontext().prec = 60
        hh = Dm('1e-3')
        f = {j: Delta2_dec(n, Dm(x0) + j * hh) for j in (-3, -2, -1, 0, 1, 2, 3)}
        fd4 = (-f[3] + 12 * f[2] - 39 * f[1] + 56 * f[0] - 39 * f[-1] + 12 * f[-2] - f[-3]) / (6 * hh ** 4)
        line += '   [%+.8e]' % (x0 ** 4 * float(fd4))
    print(line)

print('\n(B2) window sup of h^4 Delta_2\'\'\'\' (h=1 in x) on [x0-1, x0+2], n = 2(x0+2) (OSA4 choice)')
for x0 in (8, 16, 32, 64):
    n = 2 * (x0 + 2)
    sup = max(24 * Delta2_x_series(n, Dm(x0 - 1) + Dm(3 * i) / 60)[4] for i in range(61))
    print('  x0 = %3d  n = %3d  sup d4 = %+.4e   (<= 0.6 needed)' % (x0, n, sup))
