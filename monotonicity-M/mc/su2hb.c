/*
 * su2hb.c — SU(2) Wilson 3D, toro periodico N^3, solo heat-bath (Kennedy–Pendleton / rifiuto da Haar).
 * Scopo: energia di placchetta e_N(beta) = 1 - <(1/2) tr U_p> con errore ~ 1e-5 o meno (filone monotonicity-M).
 * Peso: exp( (beta/2) sum_p tr U_p ), Haar normalizzata.
 *
 * Due stimatori di  s = (1/NP) sum_p (1/2) tr U_p :
 *  (a) "integrato sul link" (Parisi–Petronzio–Rapuano): quando si aggiorna il link l con somma delle graffe
 *      A_l = k_l W_l (k_l >= 0, W_l in SU(2)), il valore atteso condizionato di (1/2)tr(U_l A_l) e'
 *      k_l I_2(beta k_l)/I_1(beta k_l).  sum_p (1/2)tr U_p = (1/4) sum_l (1/2) tr(U_l A_l).
 *      Stimatore non distorto (la catena e' stazionaria a ogni passo), calcolato gratis durante lo sweep.
 *  (b) placchetta semplice, misurata ogni PM sweep (solo controllo).
 * Uscita: una riga per bin:  media_bin(a)  media_bin(b)   (valori di s, non di e).
 * Uso: su2hb N beta ntherm nbins binsize seed out.txt
 * Compilazione: gcc -O3 -march=native -o su2hb su2hb.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t *s = r->s; const uint64_t result = rotl(s[1] * 5, 7) * 9; const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return result;
}
static inline double u01(rng_t *r) { return (rng_next(r) >> 11) * 0x1.0p-53; }
static inline double u01o(rng_t *r) { return ((rng_next(r) >> 11) + 1) * 0x1.0p-53; }
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31);
}

typedef struct { double a[4]; } q_t;
static inline q_t qmul(q_t x, q_t y) {
    q_t z;
    z.a[0] = x.a[0]*y.a[0] - x.a[1]*y.a[1] - x.a[2]*y.a[2] - x.a[3]*y.a[3];
    z.a[1] = x.a[0]*y.a[1] + y.a[0]*x.a[1] - (x.a[2]*y.a[3] - x.a[3]*y.a[2]);
    z.a[2] = x.a[0]*y.a[2] + y.a[0]*x.a[2] - (x.a[3]*y.a[1] - x.a[1]*y.a[3]);
    z.a[3] = x.a[0]*y.a[3] + y.a[0]*x.a[3] - (x.a[1]*y.a[2] - x.a[2]*y.a[1]);
    return z;
}
static inline q_t qdag(q_t x) { x.a[1] = -x.a[1]; x.a[2] = -x.a[2]; x.a[3] = -x.a[3]; return x; }

#define NT 65536
#define XMAX 64.0
static double RT[NT + 2];           /* I_2(x)/I_1(x) su griglia uniforme in [0, XMAX] */
static double ratio21(double x) {   /* frazione continua di Gauss (Lentz modificato) per I_{nu+1}/I_nu, nu = 1 */
    if (x < 1e-12) return x / 4.0;
    /* I_{nu+1}/I_nu = 1/( 2(nu+1)/x + 1/( 2(nu+2)/x + ... ) ) : valutazione all'indietro */
    double f = 0.0;
    for (int j = 400; j >= 1; j--) f = 1.0 / (2.0 * (1 + j) / x + f);
    return f;
}
static inline double r21(double x) {
    double u = x * (NT / XMAX); int i = (int)u; double w = u - i;
    return RT[i] + w * (RT[i + 1] - RT[i]);
}

static int N, V; static q_t *U; static int *up, *dn;
static rng_t R;

static inline q_t staple(int s, int mu) {
    q_t A = {{0, 0, 0, 0}};
    int sm = up[3 * s + mu];
    for (int nu = 0; nu < 3; nu++) if (nu != mu) {
        int sn = up[3 * s + nu], sd = dn[3 * s + nu], smd = dn[3 * sm + nu];
        q_t f = qmul(qmul(U[3 * sm + nu], qdag(U[3 * sn + mu])), qdag(U[3 * s + nu]));
        q_t b = qmul(qmul(qdag(U[3 * smd + nu]), qdag(U[3 * sd + mu])), U[3 * sd + nu]);
        for (int i = 0; i < 4; i++) A.a[i] += f.a[i] + b.a[i];
    }
    return A;
}
static double sweep(double beta) {   /* ritorna sum_l k_l r21(beta k_l) */
    double acc = 0;
    for (int s = 0; s < V; s++) for (int mu = 0; mu < 3; mu++) {
        q_t A = staple(s, mu);
        double k = sqrt(A.a[0]*A.a[0] + A.a[1]*A.a[1] + A.a[2]*A.a[2] + A.a[3]*A.a[3]);
        double a = beta * k, x0;
        acc += k * r21(a);
        if (a < 1.0) {
            for (;;) { double h[4], n; do { n = 0; for (int i = 0; i < 4; i++) { h[i] = 2*u01(&R) - 1; n += h[i]*h[i]; } } while (n > 1 || n < 1e-12);
                x0 = h[0] / sqrt(n); if (u01(&R) < exp(a * (x0 - 1))) break; }
        } else {
            for (;;) { double r1 = u01o(&R), r2 = u01(&R), r3 = u01o(&R), r4 = u01(&R);
                double c = cos(2 * M_PI * r2); double l2 = -(log(r1) + c*c*log(r3)) / (2 * a);
                if (r4 * r4 <= 1 - l2) { x0 = 1 - 2 * l2; break; } }
        }
        double ct = 2*u01(&R) - 1, st = sqrt(1 - ct*ct), ph = 2 * M_PI * u01(&R), sn = sqrt(fmax(0, 1 - x0*x0));
        q_t X = {{x0, sn*st*cos(ph), sn*st*sin(ph), sn*ct}};
        q_t Wd; if (k > 1e-12) { for (int i = 0; i < 4; i++) Wd.a[i] = A.a[i] / k; Wd = qdag(Wd); } else { Wd = (q_t){{1,0,0,0}}; }
        q_t Un = qmul(X, Wd);
        double nn = 1 / sqrt(Un.a[0]*Un.a[0] + Un.a[1]*Un.a[1] + Un.a[2]*Un.a[2] + Un.a[3]*Un.a[3]);
        for (int i = 0; i < 4; i++) Un.a[i] *= nn;
        U[3 * s + mu] = Un;
    }
    return acc;
}
static double plaq(void) {
    double acc = 0;
    for (int s = 0; s < V; s++) for (int mu = 0; mu < 3; mu++) for (int nu = mu + 1; nu < 3; nu++) {
        q_t p = qmul(qmul(U[3*s+mu], U[3*up[3*s+mu]+nu]), qmul(qdag(U[3*up[3*s+nu]+mu]), qdag(U[3*s+nu])));
        acc += p.a[0];
    }
    return acc;
}
int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "uso: su2hb N beta ntherm nbins binsize seed out.txt\n"); return 1; }
    N = atoi(argv[1]); double beta = atof(argv[2]); long ntherm = atol(argv[3]), nbins = atol(argv[4]), bs = atol(argv[5]);
    uint64_t seed = strtoull(argv[6], 0, 10); const char *out = argv[7];
    const int PM = 16;
    V = N * N * N; int NP = 3 * V;
    if (beta * 4.0 >= XMAX) { fprintf(stderr, "beta troppo grande per la tabella\n"); return 1; }
    for (int i = 0; i <= NT + 1; i++) RT[i] = ratio21(i * (XMAX / NT));
    U = malloc(sizeof(q_t) * 3 * V); up = malloc(sizeof(int) * 3 * V); dn = malloc(sizeof(int) * 3 * V);
    for (int s = 0; s < V; s++) {
        int x[3] = {s % N, (s / N) % N, s / (N * N)}; int pw[3] = {1, N, N * N};
        for (int m = 0; m < 3; m++) {
            up[3*s+m] = s + pw[m] * (((x[m] + 1) % N) - x[m]);
            dn[3*s+m] = s + pw[m] * (((x[m] + N - 1) % N) - x[m]);
        }
        for (int m = 0; m < 3; m++) U[3*s+m] = (q_t){{1,0,0,0}};
    }
    uint64_t z = seed; for (int i = 0; i < 4; i++) R.s[i] = splitmix64(&z);
    for (long t = 0; t < ntherm; t++) sweep(beta);
    FILE *f = fopen(out, "w");
    fprintf(f, "# su2hb N=%d beta=%.10g ntherm=%ld nbins=%ld bs=%ld seed=%llu NP=%d PM=%d\n", N, beta, ntherm, nbins, bs, (unsigned long long)seed, NP, PM);
    for (long b = 0; b < nbins; b++) {
        double sa = 0, sb = 0; long nb = 0;
        for (long t = 0; t < bs; t++) {
            sa += sweep(beta);
            if (t % PM == 0) { sb += plaq(); nb++; }
        }
        fprintf(f, "%.15g %.15g\n", sa / (4.0 * NP * bs), sb / ((double)NP * nb));
        if (b % 16 == 0) fflush(f);
    }
    fclose(f);
    return 0;
}
