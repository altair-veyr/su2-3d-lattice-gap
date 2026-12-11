/* mk-test/mc_twist.c -- [N] Monte Carlo for the twist free energy of a single centre twist
 * on a periodic L0 x L1 x L2 torus, SU(2), plaquette weight either Wilson exp(beta/2 Tr U)
 * or a general positive class function w(U) = sum_n (n+1) c_n chi_n(U) (n = 2j).
 *
 * Twist stack: plaquettes in the (0,1) plane at x0 = x1 = 0, all x2 (L2 plaquettes).
 * Interpolation (thermodynamic integration): stack weight w_lam(U) = w(U)^(1-lam) w(-U)^lam,
 *   d/dlam log Z(lam) = < sum_stack [log w(-U_p) - log w(U_p)] >_lam =: <G>_lam,
 *   log(Z[z]/Z) = int_0^1 <G>_lam dlam.   (Wilson: G = -beta sum_stack Tr U_p.)
 * Wilson: heat bath (Kennedy-Pendleton) + overrelaxation, linear in per-plaquette couplings.
 * General weight: Metropolis (NHIT hits per link).
 *
 * usage: mc_twist L0 L1 L2 kind beta lam ntherm nmeas seed [N c_1 ... c_N]
 *   kind = 0 Wilson (beta), kind = 1 general weight with coefficients c_n (c_0 = 1).
 * output: one line: lam meanG errG(binned, 50 bins) tau_hint plaquette
 * Labels: numerical [N]; errors are binned standard errors.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

typedef struct { double a[4]; } su2;   /* U = a0 + i a.sigma */

static uint64_t s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next(void) {
    const uint64_t result = rotl(s[1] * 5, 7) * 9; const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return result;
}
static inline double rnd(void) { return ((next() >> 11) + 0.5) * 0x1.0p-53; }

static inline su2 mul(su2 x, su2 y) {
    su2 z;
    z.a[0] = x.a[0]*y.a[0] - x.a[1]*y.a[1] - x.a[2]*y.a[2] - x.a[3]*y.a[3];
    /* (x0 + i x.s)(y0 + i y.s) = x0y0 - x.y + i(x0 y + y0 x) - (x cross y).s * i ... */
    /* with U = a0 1 + i a.sigma: product vector = x0 y + y0 x - x cross y */
    z.a[1] = x.a[0]*y.a[1] + y.a[0]*x.a[1] - (x.a[2]*y.a[3] - x.a[3]*y.a[2]);
    z.a[2] = x.a[0]*y.a[2] + y.a[0]*x.a[2] - (x.a[3]*y.a[1] - x.a[1]*y.a[3]);
    z.a[3] = x.a[0]*y.a[3] + y.a[0]*x.a[3] - (x.a[1]*y.a[2] - x.a[2]*y.a[1]);
    return z;
}
static inline su2 dag(su2 x) { su2 z = {{x.a[0], -x.a[1], -x.a[2], -x.a[3]}}; return z; }
static inline su2 add(su2 x, su2 y, double c) { su2 z; for (int i = 0; i < 4; i++) z.a[i] = x.a[i] + c*y.a[i]; return z; }
static inline double tr(su2 x) { return 2.0 * x.a[0]; }

static int L[3], V;
static su2 *U;            /* U[3*site + mu] */
static int kind; static double beta, lam;
static int NC; static double cc[64];

static inline int site(int x0, int x1, int x2) {
    x0 = (x0 % L[0] + L[0]) % L[0]; x1 = (x1 % L[1] + L[1]) % L[1]; x2 = (x2 % L[2] + L[2]) % L[2];
    return x0 + L[0]*(x1 + L[1]*x2);
}
static inline void coords(int i, int *x) { x[0] = i % L[0]; x[1] = (i / L[0]) % L[1]; x[2] = i / (L[0]*L[1]); }
static inline int shift(int i, int mu, int d) { int x[3]; coords(i, x); x[mu] += d; return site(x[0], x[1], x[2]); }
/* plaquette (x; mu<nu) is in the stack iff {mu,nu} = {0,1} and x0 = x1 = 0 */
static inline int in_stack(int i, int mu, int nu) {
    if (!((mu == 0 && nu == 1) || (mu == 1 && nu == 0))) return 0;
    int x[3]; coords(i, x); return x[0] == 0 && x[1] == 0;
}
/* general weight: w(theta), Tr U = 2 cos theta */
static double logw_c(double c) {     /* c = cos theta = Tr U / 2 */
    if (c > 1) c = 1; if (c < -1) c = -1;
    double th = acos(c), sn = sin(th), w = 0;
    for (int n = 0; n <= NC; n++) {
        double ch = (sn > 1e-7) ? sin((n+1)*th)/sn : ((c > 0) ? (n+1) : ((n % 2) ? -(n+1) : (n+1)));
        w += (n+1) * cc[n] * ch;
    }
    return log(w);
}
static inline double logw_p(double c, int st) {  /* log weight of a plaquette with cos = c */
    if (kind == 0) return (st ? beta*(1 - 2*lam) : beta) * c;
    if (!st) return logw_c(c);
    return (1 - lam)*logw_c(c) + lam*logw_c(-c);
}

/* staples of link (i,mu): fills S[k] (so that plaquette trace = Tr(U S[k])) and stack flags */
static int staples(int i, int mu, su2 *S, int *st) {
    int k = 0;
    for (int nu = 0; nu < 3; nu++) {
        if (nu == mu) continue;
        int ipm = shift(i, mu, 1), ipn = shift(i, nu, 1), imn = shift(i, nu, -1), ipmmn = shift(ipm, nu, -1);
        /* forward: P = U_mu(x) U_nu(x+mu) U_mu(x+nu)^+ U_nu(x)^+ , base x, plane (mu,nu) */
        S[k] = mul(mul(U[3*ipm+nu], dag(U[3*ipn+mu])), dag(U[3*i+nu]));
        st[k] = in_stack(i, mu, nu); k++;
        /* backward: plaquette with base x-nu: U_mu(x-nu) U_nu(x-nu+mu) U_mu(x)^+ U_nu(x-nu)^+;
           its trace = Tr( U_mu(x) U_nu(x-nu+mu)^+ U_mu(x-nu)^+ U_nu(x-nu) )^*  (real) */
        S[k] = mul(mul(dag(U[3*ipmmn+nu]), dag(U[3*imn+mu])), U[3*imn+nu]);
        st[k] = in_stack(imn, mu, nu); k++;
    }
    return k;
}

static su2 rand_su2_near(double eps) {
    su2 r; double n2;
    do { r.a[1] = 2*rnd()-1; r.a[2] = 2*rnd()-1; r.a[3] = 2*rnd()-1; n2 = r.a[1]*r.a[1]+r.a[2]*r.a[2]+r.a[3]*r.a[3]; } while (n2 > 1);
    double nr = sqrt(n2); if (nr < 1e-12) { su2 one = {{1,0,0,0}}; return one; }
    double ang = eps * rnd();
    double sa = sin(ang) / nr;
    r.a[0] = cos(ang); r.a[1] *= sa; r.a[2] *= sa; r.a[3] *= sa;
    if (rnd() < 0.5) { r.a[1] = -r.a[1]; r.a[2] = -r.a[2]; r.a[3] = -r.a[3]; }
    return r;
}
static su2 rand_su2(void) {
    su2 r; double n;
    do { for (int i = 0; i < 4; i++) r.a[i] = 2*rnd()-1; n = r.a[0]*r.a[0]+r.a[1]*r.a[1]+r.a[2]*r.a[2]+r.a[3]*r.a[3]; } while (n > 1 || n < 1e-6);
    n = sqrt(n); for (int i = 0; i < 4; i++) r.a[i] /= n; return r;
}
/* Kennedy-Pendleton: sample a0 with density ~ sqrt(1-a0^2) exp(k a0) */
static double kp(double k) {
    if (k < 1e-8) { return 2*rnd()-1; }
    if (k < 1.0) { /* Creutz-like rejection for small k */
        for (;;) {
            double x = rnd(); double a0 = 1 + log(x + (1-x)*exp(-2*k))/k;  /* density exp(k a0) on [-1,1] */
            if (rnd() < sqrt(1 - a0*a0)) return a0;
        }
    }
    for (;;) {
        double r1 = rnd(), r2 = rnd(), r3 = rnd();
        double d = -(log(r1) + cos(2*M_PI*r2)*cos(2*M_PI*r2)*log(r3)) / k;
        double r4 = rnd();
        if (r4*r4 <= 1 - d/2) return 1 - d;
    }
}
static su2 su2_from_a0(double a0) {
    su2 r; double rr = sqrt(fmax(0, 1 - a0*a0)), c = 2*rnd()-1, ph = 2*M_PI*rnd(), sc = sqrt(1-c*c);
    r.a[0] = a0; r.a[1] = rr*sc*cos(ph); r.a[2] = rr*sc*sin(ph); r.a[3] = rr*c; return r;
}

static int NHIT = 6; static double EPS = 0.9; static long acc = 0, tries = 0;

static void sweep(int over) {
    su2 S[4]; int st[4];
    for (int i = 0; i < V; i++) for (int mu = 0; mu < 3; mu++) {
        int k = staples(i, mu, S, st);
        su2 *u = &U[3*i+mu];
        if (kind == 0) {
            su2 A = {{0,0,0,0}};
            for (int q = 0; q < k; q++) A = add(A, S[q], st[q] ? beta*(1-2*lam) : beta);
            double kk = sqrt(A.a[0]*A.a[0]+A.a[1]*A.a[1]+A.a[2]*A.a[2]+A.a[3]*A.a[3]);
            if (kk < 1e-12) { *u = rand_su2(); continue; }
            su2 Vn; for (int q = 0; q < 4; q++) Vn.a[q] = A.a[q]/kk;   /* weight exp(k Re tr(U Vn)/1 * a0) */
            if (over) { *u = dag(mul(mul(Vn, *u), Vn)); continue; }
            /* (1/2) Tr(U A) = kk * (U Vn)_0 ; W = U Vn ~ exp(kk W0) */
            su2 W = su2_from_a0(kp(kk));
            *u = mul(W, dag(Vn));
        } else {
            double cur[4], lw = 0;
            for (int q = 0; q < k; q++) { cur[q] = mul(*u, S[q]).a[0]; lw += logw_p(cur[q], st[q]); }
            for (int h = 0; h < NHIT; h++) {
                su2 nu_ = mul(rand_su2_near(EPS), *u);
                double nw = 0, nc[4];
                for (int q = 0; q < k; q++) { nc[q] = mul(nu_, S[q]).a[0]; nw += logw_p(nc[q], st[q]); }
                tries++;
                if (nw >= lw || rnd() < exp(nw - lw)) { *u = nu_; lw = nw; acc++; }
            }
        }
    }
    /* reunitarize */
    for (int i = 0; i < 3*V; i++) { double n = 0; for (int q = 0; q < 4; q++) n += U[i].a[q]*U[i].a[q]; n = sqrt(n); for (int q = 0; q < 4; q++) U[i].a[q] /= n; }
}

static double plaq_cos(int i, int mu, int nu) {
    int ipm = shift(i, mu, 1), ipn = shift(i, nu, 1);
    su2 P = mul(mul(U[3*i+mu], U[3*ipm+nu]), mul(dag(U[3*ipn+mu]), dag(U[3*i+nu])));
    return P.a[0];
}
static double measureG(void) {
    double g = 0;
    for (int x2 = 0; x2 < L[2]; x2++) {
        double c = plaq_cos(site(0, 0, x2), 0, 1);
        if (kind == 0) g += -beta * 2 * c;
        else g += logw_c(-c) - logw_c(c);
    }
    return g;
}
static double measureP(void) {
    double p = 0; int n = 0;
    for (int i = 0; i < V; i++) for (int mu = 0; mu < 3; mu++) for (int nu = mu+1; nu < 3; nu++) {
        if (in_stack(i, mu, nu)) continue; p += plaq_cos(i, mu, nu); n++; }
    return p / n;
}

int main(int argc, char **argv) {
    if (argc < 10) { fprintf(stderr, "usage\n"); return 1; }
    L[0] = atoi(argv[1]); L[1] = atoi(argv[2]); L[2] = atoi(argv[3]); kind = atoi(argv[4]);
    beta = atof(argv[5]); lam = atof(argv[6]); long nth = atol(argv[7]), nmeas = atol(argv[8]);
    uint64_t seed = strtoull(argv[9], 0, 10);
    if (kind == 1) { NC = atoi(argv[10]); cc[0] = 1; for (int n = 1; n <= NC; n++) cc[n] = atof(argv[10+n]); }
    char *e = getenv("NHIT"); if (e) NHIT = atoi(e); e = getenv("EPS"); if (e) EPS = atof(e);
    s[0] = seed*0x9E3779B97F4A7C15ULL + 1; s[1] = seed ^ 0xD1B54A32D192ED03ULL; s[2] = 0x8CB92BA72F3D8DD7ULL + seed; s[3] = 0x2545F4914F6CDD1DULL;
    for (int i = 0; i < 20; i++) next();
    V = L[0]*L[1]*L[2]; U = malloc(sizeof(su2)*3*V);
    for (int i = 0; i < 3*V; i++) { su2 one = {{1,0,0,0}}; U[i] = one; }
    int nor = (kind == 0) ? 3 : 0;
    for (long t = 0; t < nth; t++) { sweep(0); for (int o = 0; o < nor; o++) sweep(1); }
    int NB = 50; long bs = nmeas / NB; double bm[50] = {0}; double sum = 0, sum2 = 0, sp = 0;
    for (long t = 0; t < NB*bs; t++) {
        sweep(0); for (int o = 0; o < nor; o++) sweep(1);
        double g = measureG(); bm[t / bs] += g; sum += g; sum2 += g*g; sp += measureP();
    }
    long n = NB*bs; double mean = sum / n, var = 0;
    for (int b = 0; b < NB; b++) { double d = bm[b]/bs - mean; var += d*d; }
    double err = sqrt(var / (NB*(NB-1.0)));
    double naive = sqrt((sum2/n - mean*mean)/n);
    printf("%.6f %.10f %.10f %.3f %.8f %.4f\n", lam, mean, err, (err/naive)*(err/naive), sp/n,
           tries ? (double)acc/tries : 1.0);
    return 0;
}
