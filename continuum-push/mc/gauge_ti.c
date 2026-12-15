/*
 * gauge_ti.c — Filone M3: azione di Wilson U(1) / SU(2) su toro N^d, con
 * interpolazione "a ponte" fra 2^d tori L^d disgiunti (alpha=0) e il toro 2L
 * (alpha=1), per misurare Delta(L) = 2^d log Z_L - log Z_2L.
 *
 * Peso: exp( beta * sum_p w_p * (1/n) ReTr U_p ),  n=1 (U(1)), n=2 (SU(2)),
 * misura di Haar normalizzata (Z(beta=0)=1).
 *
 * Geometria (N = 2L, L = lato del blocco):
 *   classe 0: placchette che non attraversano tagli di blocco (peso 1)
 *   classe 1: placchette del toro N che attraversano un taglio (peso alpha)
 *   classe 2: le stesse placchette "avvolte" dentro il proprio blocco L
 *             (vicino x+mu preso periodico nel blocco) (peso 1-alpha)
 *   d log Z(alpha)/d alpha = beta < S1 - S2 >,   S_c = sum_{p in c} (1/n)ReTr U_p
 *   => Delta(L) = -beta * int_0^1 <S1-S2>_alpha d alpha.
 * Con L == N non ci sono tagli: toro N ordinario (per integrazione in beta:
 *   d log Z/d beta = <S0>).
 *
 * Aggiornamento: 1 sweep heat-bath (U(1): von Mises, Best–Fisher; SU(2):
 * Kennedy–Pendleton, o rifiuto da Haar se beta*k<1) + NOR sweep di
 * sovrarilassamento. Una misura (S0,S1,S2) per sweep composto.
 * RNG: xoshiro256** seminato con splitmix64 (come montecarlo-o3/wolff_o3.c).
 *
 * Uso: gauge_ti G d N L beta alpha ntherm nmeas binsize nor seed out.txt
 *   G = u1 | su2 ; out.txt: riga di intestazione, poi una riga per bin con le
 *   medie di S0 S1 S2 sul bin.
 * Compilazione: gcc -O3 -march=native -o gauge_ti gauge_ti.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ---------- xoshiro256** (Blackman & Vigna), seeding con splitmix64 ---------- */
typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t *s = r->s;
    const uint64_t result = rotl(s[1] * 5, 7) * 9;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return result;
}
static inline double rng_u01(rng_t *r) { return (rng_next(r) >> 11) * 0x1.0p-53; }
static inline double rng_u01o(rng_t *r) { return ((rng_next(r) >> 11) + 1) * 0x1.0p-53; } /* (0,1] */
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(rng_t *r, uint64_t seed, uint64_t stream) {
    uint64_t x = seed ^ (0xD1B54A32D192ED03ULL * (stream + 1));
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}

/* ---------- geometria ---------- */
#define MAXD 4
#define MAXINC 64
typedef struct { int l[4]; int cls; } plaq_t;   /* P = U0 U1 U2^dag U3^dag */
static const int DAG[4] = {0, 0, 1, 1};
static int D, N, L, V, NL, NP;
static plaq_t *P;
static double W[3];                 /* pesi per classe */
static int *inc_n, *inc_p, *inc_k;  /* incidenza link -> (placchetta, posizione) */

static int site_of(const int *x) { int s = 0; for (int m = D - 1; m >= 0; m--) s = s * N + x[m]; return s; }
static void coords(int s, int *x) { for (int m = 0; m < D; m++) { x[m] = s % N; s /= N; } }

static void build(double alpha) {
    V = 1; for (int m = 0; m < D; m++) V *= N;
    NL = D * V;
    int maxp = 2 * V * D * (D - 1) / 2;
    P = malloc(sizeof(plaq_t) * maxp);
    W[0] = 1.0; W[1] = alpha; W[2] = 1.0 - alpha;
    NP = 0;
    int x[MAXD], y[MAXD];
    for (int s = 0; s < V; s++) {
        coords(s, x);
        for (int mu = 0; mu < D; mu++) for (int nu = mu + 1; nu < D; nu++) {
            int bnd = (L < N) && ((x[mu] % L == L - 1) || (x[nu] % L == L - 1));
            for (int ver = 0; ver < (bnd ? 2 : 1); ver++) {
                int cls = bnd ? (ver == 0 ? 1 : 2) : 0;
                if (W[cls] == 0.0 && cls != 0) {}  /* tenute comunque per la misura */
                int xm[MAXD], xn[MAXD];
                memcpy(xm, x, sizeof(int) * D); memcpy(xn, x, sizeof(int) * D);
                if (cls == 2) {  /* vicini periodici nel blocco */
                    xm[mu] = x[mu] - x[mu] % L + (x[mu] % L + 1) % L;
                    xn[nu] = x[nu] - x[nu] % L + (x[nu] % L + 1) % L;
                } else {
                    xm[mu] = (x[mu] + 1) % N;
                    xn[nu] = (x[nu] + 1) % N;
                }
                plaq_t p; p.cls = cls;
                p.l[0] = D * s + mu;
                p.l[1] = D * site_of(xm) + nu;
                p.l[2] = D * site_of(xn) + mu;
                p.l[3] = D * s + nu;
                P[NP++] = p;
                (void)y;
            }
        }
    }
    inc_n = calloc(NL, sizeof(int));
    inc_p = malloc(sizeof(int) * NL * MAXINC);
    inc_k = malloc(sizeof(int) * NL * MAXINC);
    for (int p = 0; p < NP; p++) {
        if (W[P[p].cls] == 0.0) continue;   /* non contribuisce all'azione */
        for (int k = 0; k < 4; k++) {
            int l = P[p].l[k];
            for (int j = 0; j < 4; j++) if (j != k && P[p].l[j] == l) { fprintf(stderr, "link ripetuto\n"); exit(1); }
            if (inc_n[l] >= MAXINC) { fprintf(stderr, "MAXINC\n"); exit(1); }
            inc_p[l * MAXINC + inc_n[l]] = p; inc_k[l * MAXINC + inc_n[l]] = k; inc_n[l]++;
        }
    }
}

/* ---------- U(1) ---------- */
static double *th;
static double vonmises(rng_t *r, double kap) { /* Best & Fisher (1979), angolo in (-pi,pi] */
    if (kap < 1e-8) return M_PI * (2 * rng_u01(r) - 1);
    double tau = 1 + sqrt(1 + 4 * kap * kap), rho = (tau - sqrt(2 * tau)) / (2 * kap);
    double rr = (1 + rho * rho) / (2 * rho), f;
    for (;;) {
        double z = cos(M_PI * rng_u01(r)), u2 = rng_u01o(r);
        f = (1 + rr * z) / (rr + z);
        double c = kap * (rr - f);
        if (c * (2 - c) - u2 > 0 || log(c / u2) + 1 - c >= 0) break;
    }
    if (f > 1) f = 1; if (f < -1) f = -1;
    return (rng_u01(r) < 0.5 ? -1 : 1) * acos(f);
}
static void u1_staple(int l, double *kr, double *ki) {
    double re = 0, im = 0;
    for (int i = 0; i < inc_n[l]; i++) {
        const plaq_t *p = &P[inc_p[l * MAXINC + i]]; int k = inc_k[l * MAXINC + i];
        double R = 0;
        for (int j = 0; j < 4; j++) if (j != k) R += (DAG[j] ? -th[p->l[j]] : th[p->l[j]]);
        if (DAG[k]) R = -R;
        double w = W[p->cls];
        re += w * cos(R); im += w * sin(R);
    }
    *kr = re; *ki = im;
}
static void u1_sweep(rng_t *r, double beta, int nor) {
    for (int l = 0; l < NL; l++) {
        double kr, ki; u1_staple(l, &kr, &ki);
        double k = hypot(kr, ki), phi = -atan2(ki, kr);
        th[l] = phi + vonmises(r, beta * k);
    }
    for (int o = 0; o < nor; o++)
        for (int l = 0; l < NL; l++) {
            double kr, ki; u1_staple(l, &kr, &ki);
            double phi = -atan2(ki, kr);
            th[l] = remainder(2 * phi - th[l], 2 * M_PI);
        }
}
static double u1_plaq(const plaq_t *p) {
    return cos(th[p->l[0]] + th[p->l[1]] - th[p->l[2]] - th[p->l[3]]);
}

/* ---------- SU(2): quaternioni U = a0 + i a.sigma ---------- */
typedef struct { double a[4]; } q_t;
static q_t *U;
static inline q_t qmul(q_t x, q_t y) {
    q_t z;
    z.a[0] = x.a[0] * y.a[0] - x.a[1] * y.a[1] - x.a[2] * y.a[2] - x.a[3] * y.a[3];
    z.a[1] = x.a[0] * y.a[1] + y.a[0] * x.a[1] - (x.a[2] * y.a[3] - x.a[3] * y.a[2]);
    z.a[2] = x.a[0] * y.a[2] + y.a[0] * x.a[2] - (x.a[3] * y.a[1] - x.a[1] * y.a[3]);
    z.a[3] = x.a[0] * y.a[3] + y.a[0] * x.a[3] - (x.a[1] * y.a[2] - x.a[2] * y.a[1]);
    return z;
}
static inline q_t qdag(q_t x) { x.a[1] = -x.a[1]; x.a[2] = -x.a[2]; x.a[3] = -x.a[3]; return x; }
static void qrenorm(q_t *x) { double n = 0; for (int i = 0; i < 4; i++) n += x->a[i] * x->a[i]; n = 1 / sqrt(n); for (int i = 0; i < 4; i++) x->a[i] *= n; }
static q_t haar(rng_t *r) {
    q_t x; double n;
    do { n = 0; for (int i = 0; i < 4; i++) { x.a[i] = 2 * rng_u01(r) - 1; n += x.a[i] * x.a[i]; } } while (n > 1 || n < 1e-12);
    n = 1 / sqrt(n); for (int i = 0; i < 4; i++) x.a[i] *= n;
    return x;
}
static q_t su2_hb(rng_t *r, double a) { /* X con densita' ~ exp(a x0) dHaar */
    double x0;
    if (a < 1.0) {
        for (;;) { q_t h = haar(r); if (rng_u01(r) < exp(a * (h.a[0] - 1))) { x0 = h.a[0]; break; } }
    } else {
        for (;;) { /* Kennedy–Pendleton */
            double r1 = rng_u01o(r), r2 = rng_u01(r), r3 = rng_u01o(r), r4 = rng_u01(r);
            double c = cos(2 * M_PI * r2);
            double l2 = -(log(r1) + c * c * log(r3)) / (2 * a);
            if (r4 * r4 <= 1 - l2) { x0 = 1 - 2 * l2; break; }
        }
    }
    double ct = 2 * rng_u01(r) - 1, st = sqrt(1 - ct * ct), ph = 2 * M_PI * rng_u01(r);
    double s = sqrt(fmax(0, 1 - x0 * x0));
    q_t X = {{x0, s * st * cos(ph), s * st * sin(ph), s * ct}};
    return X;
}
static q_t su2_staple(int l) {
    q_t Wq = {{0, 0, 0, 0}};
    for (int i = 0; i < inc_n[l]; i++) {
        const plaq_t *p = &P[inc_p[l * MAXINC + i]]; int k = inc_k[l * MAXINC + i];
        q_t B = {{1, 0, 0, 0}};
        for (int j = 1; j < 4; j++) { int jj = (k + j) & 3; q_t v = U[p->l[jj]]; B = qmul(B, DAG[jj] ? qdag(v) : v); }
        if (DAG[k]) B = qdag(B);
        double w = W[p->cls];
        for (int c = 0; c < 4; c++) Wq.a[c] += w * B.a[c];
    }
    return Wq;
}
static void su2_sweep(rng_t *r, double beta, int nor) {
    for (int l = 0; l < NL; l++) {
        q_t Wq = su2_staple(l);
        double k = sqrt(Wq.a[0] * Wq.a[0] + Wq.a[1] * Wq.a[1] + Wq.a[2] * Wq.a[2] + Wq.a[3] * Wq.a[3]);
        if (k < 1e-12) { U[l] = haar(r); continue; }
        for (int c = 0; c < 4; c++) Wq.a[c] /= k;
        U[l] = qmul(su2_hb(r, beta * k), qdag(Wq));   /* U = X V^dag */
        qrenorm(&U[l]);
    }
    for (int o = 0; o < nor; o++)
        for (int l = 0; l < NL; l++) {
            q_t Wq = su2_staple(l);
            double k = sqrt(Wq.a[0] * Wq.a[0] + Wq.a[1] * Wq.a[1] + Wq.a[2] * Wq.a[2] + Wq.a[3] * Wq.a[3]);
            if (k < 1e-12) continue;
            for (int c = 0; c < 4; c++) Wq.a[c] /= k;
            q_t Vd = qdag(Wq);
            U[l] = qmul(qmul(Vd, qdag(U[l])), Vd);
            qrenorm(&U[l]);
        }
}
static double su2_plaq(const plaq_t *p) {
    q_t A = qmul(qmul(U[p->l[0]], U[p->l[1]]), qmul(qdag(U[p->l[2]]), qdag(U[p->l[3]])));
    return A.a[0];
}

int main(int argc, char **argv) {
    if (argc != 13) {
        fprintf(stderr, "uso: %s G d N L beta alpha ntherm nmeas binsize nor seed out\n", argv[0]);
        return 1;
    }
    int su2 = !strcmp(argv[1], "su2");
    D = atoi(argv[2]); N = atoi(argv[3]); L = atoi(argv[4]);
    double beta = atof(argv[5]), alpha = atof(argv[6]);
    long ntherm = atol(argv[7]), nmeas = atol(argv[8]); int bs = atoi(argv[9]), nor = atoi(argv[10]);
    uint64_t seed = strtoull(argv[11], 0, 10);
    if (D < 2 || D > MAXD || (L < N && N != 2 * L) || L < 2) { fprintf(stderr, "parametri\n"); return 1; }
    build(alpha);
    rng_t r; rng_seed(&r, seed, 0);
    if (su2) { U = malloc(sizeof(q_t) * NL); for (int l = 0; l < NL; l++) U[l] = (q_t){{1, 0, 0, 0}}; }
    else { th = calloc(NL, sizeof(double)); }   /* partenza fredda */
    FILE *f = fopen(argv[12], "w");
    fprintf(f, "# G=%s d=%d N=%d L=%d beta=%.10g alpha=%.10g ntherm=%ld nmeas=%ld bs=%d nor=%d seed=%llu NP=%d\n",
            argv[1], D, N, L, beta, alpha, ntherm, nmeas, bs, nor, (unsigned long long)seed, NP);
    clock_t t0 = clock();
    for (long i = 0; i < ntherm; i++) { if (su2) su2_sweep(&r, beta, nor); else u1_sweep(&r, beta, nor); }
    double acc[3] = {0, 0, 0}; int nb = 0;
    for (long i = 0; i < nmeas; i++) {
        if (su2) su2_sweep(&r, beta, nor); else u1_sweep(&r, beta, nor);
        double s[3] = {0, 0, 0};
        for (int p = 0; p < NP; p++) s[P[p].cls] += su2 ? su2_plaq(&P[p]) : u1_plaq(&P[p]);
        for (int c = 0; c < 3; c++) acc[c] += s[c];
        if (++nb == bs) { fprintf(f, "%.12g %.12g %.12g\n", acc[0] / bs, acc[1] / bs, acc[2] / bs); acc[0] = acc[1] = acc[2] = 0; nb = 0; }
    }
    fprintf(f, "# cpu_s=%.2f\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    fclose(f);
    return 0;
}
