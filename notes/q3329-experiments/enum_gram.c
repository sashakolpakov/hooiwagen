/* Hooiwagen. See repository LICENSE for the base terms.
 * PUBLIC ATTRIBUTION CONDITION: Any person or entity using this software,
 * its copies and modifications, must ensure every public product produced
 * with it -- including benchmark results, hall-of-fame entries, publications
 * and web pages -- conspicuously states "Built upon Hooiwagen" and links to
 * this repository. Public use without it is unlicensed.
 */
/* enum_fast5: pruned Schnorr-Euchner enumeration over a basis file.
 * Gram-Schmidt in MPFR (224-bit), DFS enumeration in double with radius
 * pruning (widened safety margin vs enum_fast4's long double; exact leaf
 * verification with GMP integers unchanged). On Apple Silicon long double
 * is software-emulated quad precision, so the double DFS is several times
 * faster there; on x86 it also avoids x87 excess-precision stalls.
 * Usage: enum_fast BASIS R2 NODES OUTFILE
 * Usage: enum_fast BASIS R2 NODES OUTFILE
 *   Finds min-q nonzero combination with q <= R2 (best kept, written to
 *   OUTFILE whenever improved: coefficients c_0..c_{n-1} then q).
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#include <gmp.h>
#include <mpfr.h>
#if defined(__SSE__)
#include <x86intrin.h>
#endif

static int n;
static mpz_t *B;              /* n*n row-major */
static double *restrict mu;       /* mu[j*n+i], j>i */
static double *restrict bnorm;    /* ||b*_i||^2 */
static long long *coef;
static double *restrict ctr;      /* incremental centers */
static mpz_t *vec;            /* scratch for leaf eval */
static mpz_t best_q;
static int have_best = 0;
static double best_ld = 0;
static int crack_mode = 0; /* ENUM_CRACK, read once in main */
static int gram_mode = 0; /* ENUM_QMAT set: Q-metric enumeration */
static long long *Qmat = NULL;
static double R2_ld;
static unsigned long long nodes = 0, node_budget = 0;
static FILE *outf = NULL;
static struct timespec t0spec;

static double elapsed_s(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (t.tv_sec - t0spec.tv_sec) + (t.tv_nsec - t0spec.tv_nsec) * 1e-9;
}

static void save_best(mpz_t q) {
    mpz_set(best_q, q); have_best = 1;
    best_ld = mpz_get_d(best_q);
    if (outf) {
        rewind(outf);
        for (int i = 0; i < n; i++) fprintf(outf, "%lld%c", coef[i], i + 1 == n ? ' ' : ' ');
        char *s = mpz_get_str(NULL, 10, q);
        fprintf(outf, "%s\n", s); free(s);
        fflush(outf);
    }
}

static void leaf_eval(double partial) {
    if (have_best && partial >= best_ld * (1.0L - 1e-9L)) return;
    if (!have_best && crack_mode && partial > R2_ld * (1.0 - 1e-9)) return;
    int allzero = 1;
    for (int i = 0; i < n; i++) if (coef[i]) { allzero = 0; break; }
    if (allzero) return;
    if (gram_mode) {
        /* fast record: DFS partial IS the Q-norm in double; exact q verified
           offline from coefficients. Avoids per-leaf mpz reconstruction. */
        double lim = have_best ? best_ld : R2_ld;
        if (partial <= lim * (1.0 - 1e-6)) {
            mpz_t qq; mpz_init_set_ui(qq, (unsigned long long) llround(partial));
            if (!have_best || mpz_cmp(qq, best_q) < 0) save_best(qq);
            mpz_clear(qq);
        }
        return;
    }
    for (int k = 0; k < n; k++) mpz_set_ui(vec[k], 0);
    for (int i = 0; i < n; i++) {
        long long c = coef[i];
        if (!c) continue;
        unsigned long uc = c > 0 ? (unsigned long)c : (unsigned long)(-c);
        for (int k = 0; k < n; k++) {
            if (c > 0) mpz_addmul_ui(vec[k], B[i * n + k], uc);
            else       mpz_submul_ui(vec[k], B[i * n + k], uc);
        }
    }
    mpz_t q, tmp; mpz_inits(q, tmp, NULL);
    mpz_set_ui(q, 0);
    if (gram_mode) {
        /* fast path: int128 accumulation when vec entries are small */
        int small = 1;
        for (int i = 0; i < n; i++) {
            if (mpz_sgn(vec[i]) == 0) continue;
            if (!mpz_fits_slong_p(vec[i])) { small = 0; break; }
            long long vi = mpz_get_si(vec[i]);
            if (vi > 400000000LL || vi < -400000000LL) { small = 0; break; }
        }
        if (small) {
            __int128 acc = 0;
            for (int i = 0; i < n; i++) {
                long long vi = mpz_get_si(vec[i]);
                if (!vi) continue;
                for (int j = 0; j < n; j++) {
                    long long qij = Qmat[i*n+j];
                    if (!qij) continue;
                    long long vj = mpz_get_si(vec[j]);
                    if (!vj) continue;
                    acc += (__int128)vi * (__int128)qij * (__int128)vj;
                }
            }
            /* acc >= 0 for positive-definite Q; convert via string */
            char buf[64];
            unsigned __int128 u = (unsigned __int128)acc;
            int pos = 63; buf[pos] = '\0';
            if (u == 0) buf[--pos] = '0';
            while (u) { buf[--pos] = (char)('0' + (int)(u % 10)); u /= 10; }
            mpz_set_str(q, buf + pos, 10);
        } else {
            for (int i = 0; i < n; i++) {
                if (mpz_sgn(vec[i]) == 0) continue;
                for (int j = 0; j < n; j++) {
                    long long qij = Qmat[i*n+j];
                    if (!qij || mpz_sgn(vec[j]) == 0) continue;
                    mpz_mul(tmp, vec[i], vec[j]);
                    mpz_mul_si(tmp, tmp, qij);
                    mpz_add(q, q, tmp);
                }
            }
        }
    } else {
        for (int k = 0; k < n; k++) {
            mpz_mul(tmp, vec[k], vec[k]);
            mpz_add(q, q, tmp);
        }
    }
    if (mpz_cmp(q, best_q) < 0) save_best(q);
    mpz_clears(q, tmp, NULL);
}

static void dfs(int i, double partial) {
    if (nodes >= node_budget) return;
    if (i < 0) { leaf_eval(partial); return; }
    double limit = have_best ? best_ld : R2_ld;
    limit = limit * (1.0 + 1e-9) + 1e-3; /* double safety margin (was 4e-12L/1e-6 in long double) */
    double rem = limit - partial;
    if (rem < 0) return;
    double cval = ctr[i];
    long long nearest = llrint(cval);
    double Bi = bnorm[i];
    for (long long t = 0;; t++) {
        for (int s = 0; s < 2; s++) {
            if (s == 1 && t == 0) continue;
            long long cc = (s == 0) ? nearest + t : nearest - t;
            double d = (double)cc - cval;
            double term = d * d * Bi;
            if (partial + term > limit) continue;
            coef[i] = cc;
            nodes++;
            if ((nodes & 0xFFFFFFULL) == 0) {
                fprintf(stderr, "nodes=%llu elapsed=%.1f best=%d\n", nodes,
                        elapsed_s(), have_best);
                fflush(stderr);
                if (nodes >= node_budget) return;
            }
            if (cc) { double *restrict murow = mu + (size_t)i * n; double dcc = (double)cc;
                      for (int k = 0; k < i; k++) ctr[k] -= murow[k] * dcc; }
            dfs(i - 1, partial + term);
            if (cc) { double *restrict murow = mu + (size_t)i * n; double dcc = (double)cc;
                      for (int k = 0; k < i; k++) ctr[k] += murow[k] * dcc; }
            if (nodes >= node_budget) return;
        }
        double d1 = fabs((double)(nearest + t + 1) - cval);
        double d2 = fabs((double)(nearest - t - 1) - cval);
        double dnext = d1 < d2 ? d1 : d2;
        if (dnext * dnext * Bi > rem) break;
    }
    coef[i] = 0;
}

int main(int argc, char **argv) {
    clock_gettime(CLOCK_MONOTONIC, &t0spec);
#if defined(__SSE__)
    _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
    _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
#endif
    { const char *e = getenv("ENUM_CRACK"); crack_mode = (e && e[0] && e[0] != '0'); }
    { const char *e = getenv("ENUM_QMAT"); gram_mode = (e && e[0] && e[0] != '0'); }
    if (argc < 5) { fprintf(stderr, "usage: enum_fast BASIS R2 NODES OUTFILE\n"); return 2; }
    const char *basis_path = argv[1];
    unsigned long long R2 = strtoull(argv[2], NULL, 10);
    node_budget = strtoull(argv[3], NULL, 10);
    const char *out_path = argv[4];

    FILE *f = fopen(basis_path, "r");
    if (!f) { perror("fopen basis"); return 1; }
    /* n = tokens on first line */
    char *line = NULL; size_t cap = 0;
    ssize_t len = getline(&line, &cap, f);
    if (len < 0) { fprintf(stderr, "empty basis\n"); return 1; }
    n = 0; { char *p = line; while (*p) { while (*p==' '||*p=='\t'||*p=='\r'||*p=='\n') p++; if (!*p) break; n++; while (*p && *p!=' '&&*p!='\t'&&*p!='\r'&&*p!='\n') p++; } }
    free(line);
    rewind(f);
    fprintf(stderr, "n=%d R2=%llu budget=%llu\n", n, R2, node_budget); fflush(stderr);

    B = malloc(sizeof(mpz_t) * (size_t)n * n);
    for (int i = 0; i < n * n; i++) {
        char tok[4096];
        if (fscanf(f, "%4095s", tok) != 1) { fprintf(stderr, "short basis at %d\n", i); return 1; }
        mpz_init(B[i]); mpz_set_str(B[i], tok, 10);
    }
    fclose(f);

    /* Q-metric mode: Gram from B Q B^T, Cholesky, mu/bnorm; else original GS. */
    if (gram_mode) {
        const char *qpath = getenv("ENUM_QMAT");
        FILE *qf = fopen(qpath, "r");
        if (!qf) { perror("fopen qmat"); return 1; }
        Qmat = malloc(sizeof(long long)*(size_t)n*n);
        for (int i = 0; i < n*n; i++) { if (fscanf(qf, "%lld", &Qmat[i]) != 1) { fprintf(stderr, "short qmat\n"); return 1; } }
        fclose(qf);
        const int PREC = 224;
        mu = calloc((size_t)n*n, sizeof(double));
        bnorm = malloc(sizeof(double)*n);
        mpfr_t **Bf = malloc(sizeof(mpfr_t*)*n);
        for (int i = 0; i < n; i++) { Bf[i] = malloc(sizeof(mpfr_t)*n); for (int k = 0; k < n; k++) { mpfr_init2(Bf[i][k], PREC); mpfr_set_z(Bf[i][k], B[i*n+k], MPFR_RNDN); } }
        mpfr_t **Gm = malloc(sizeof(mpfr_t*)*n);
        for (int i = 0; i < n; i++) { Gm[i] = malloc(sizeof(mpfr_t)*n); for (int k = 0; k < n; k++) { mpfr_init2(Gm[i][k], PREC); mpfr_set_ui(Gm[i][k], 0, MPFR_RNDN); } }
        mpfr_t tmp, acc; mpfr_init2(tmp, PREC); mpfr_init2(acc, PREC);
        for (int a = 0; a < n; a++) {
            for (int b = a; b < n; b++) {
                mpfr_set_ui(acc, 0, MPFR_RNDN);
                for (int i = 0; i < n; i++) {
                    if (mpfr_zero_p(Bf[a][i])) continue;
                    for (int j = 0; j < n; j++) {
                        long long qij = Qmat[i*n+j];
                        if (!qij || mpfr_zero_p(Bf[b][j])) continue;
                        mpfr_mul(tmp, Bf[a][i], Bf[b][j], MPFR_RNDN);
                        mpfr_mul_ui(tmp, tmp, (unsigned long)(qij >= 0 ? qij : -qij), MPFR_RNDN);
                        if (qij >= 0) mpfr_add(Gm[a][b], Gm[a][b], tmp, MPFR_RNDN);
                        else mpfr_sub(Gm[a][b], Gm[a][b], tmp, MPFR_RNDN);
                    }
                }
                if (b != a) mpfr_set(Gm[b][a], Gm[a][b], MPFR_RNDN);
            }
            if (a % 50 == 0) { fprintf(stderr, "Gram %d elapsed=%.1f\n", a, elapsed_s()); fflush(stderr); }
        }
        /* in-place Cholesky on upper triangle of Gm */
        for (int i = 0; i < n; i++) {
            for (int j = i; j < n; j++) {
                mpfr_set(acc, Gm[i][j], MPFR_RNDN);
                for (int k = 0; k < i; k++) { mpfr_mul(tmp, Gm[k][i], Gm[k][j], MPFR_RNDN); mpfr_sub(acc, acc, tmp, MPFR_RNDN); }
                if (j == i) {
                    if (mpfr_sgn(acc) <= 0) { fprintf(stderr, "chol fail at %d\n", i); return 1; }
                    mpfr_sqrt(Gm[i][j], acc, MPFR_RNDN);
                } else {
                    mpfr_div(Gm[i][j], acc, Gm[i][i], MPFR_RNDN);
                }
            }
        }
        for (int i = 0; i < n; i++) {
            mpfr_mul(tmp, Gm[i][i], Gm[i][i], MPFR_RNDN);
            bnorm[i] = mpfr_get_d(tmp, MPFR_RNDU);
            for (int j = i + 1; j < n; j++) {
                mpfr_div(tmp, Gm[i][j], Gm[i][i], MPFR_RNDN);
                mu[j*n+i] = mpfr_get_d(tmp, MPFR_RNDD);
            }
        }
        fprintf(stderr, "GS done elapsed=%.1f Bmin=%.6e Bmax=%.6e\n", elapsed_s(),
                bnorm[0], bnorm[n - 1]); fflush(stderr);
    } else {
/* Gram-Schmidt in MPFR */
    const int PREC = 224;
    mpfr_t **bstar = malloc(sizeof(mpfr_t*) * n);
    for (int i = 0; i < n; i++) { bstar[i] = malloc(sizeof(mpfr_t) * n); for (int k = 0; k < n; k++) mpfr_init2(bstar[i][k], PREC); }
    mu = calloc((size_t)n * n, sizeof(double));
    bnorm = malloc(sizeof(double) * n);
    mpfr_t *v = malloc(sizeof(mpfr_t) * n);
    for (int k = 0; k < n; k++) mpfr_init2(v[k], PREC);
    mpfr_t num, den, mui, tmp; mpfr_inits2(PREC, num, den, mui, tmp, NULL);
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < n; k++) mpfr_set_z(v[k], B[i * n + k], MPFR_RNDN);
        for (int j = 0; j < i; j++) {
            mpfr_set_ui(num, 0, MPFR_RNDN);
            for (int k = 0; k < n; k++) { mpfr_mul(tmp, v[k], bstar[j][k], MPFR_RNDN); mpfr_add(num, num, tmp, MPFR_RNDN); }
            /* den = ||bstar_j||^2 recomputed from stored bnorm via mpfr below */
            mpfr_set_ui(den, 0, MPFR_RNDN);
            for (int k = 0; k < n; k++) { mpfr_mul(tmp, bstar[j][k], bstar[j][k], MPFR_RNDN); mpfr_add(den, den, tmp, MPFR_RNDN); }
            mpfr_div(mui, num, den, MPFR_RNDN);
            mu[i * n + j] = mpfr_get_d(mui, MPFR_RNDD);
            for (int k = 0; k < n; k++) { mpfr_mul(tmp, mui, bstar[j][k], MPFR_RNDN); mpfr_sub(v[k], v[k], tmp, MPFR_RNDN); }
        }
        for (int k = 0; k < n; k++) mpfr_set(bstar[i][k], v[k], MPFR_RNDN);
        mpfr_set_ui(den, 0, MPFR_RNDN);
        for (int k = 0; k < n; k++) { mpfr_mul(tmp, v[k], v[k], MPFR_RNDN); mpfr_add(den, den, tmp, MPFR_RNDN); }
        bnorm[i] = mpfr_get_d(den, MPFR_RNDU);
        if (i % 50 == 0) { fprintf(stderr, "GS %d elapsed=%.1f\n", i, elapsed_s()); fflush(stderr); }
    }
    fprintf(stderr, "GS done elapsed=%.1f Bmin=%.6e Bmax=%.6e\n", elapsed_s(),
            bnorm[0], bnorm[n - 1]); fflush(stderr);
    }


    coef = calloc(n, sizeof(long long));
    ctr = calloc(n, sizeof(double));
    vec = malloc(sizeof(mpz_t) * n);
    for (int i = 0; i < n; i++) mpz_init(vec[i]);
    mpz_init_set_ui(best_q, 0);
    /* best_q init = R2+1 sentinel via have_best=0 and limit logic: set best_q=R2+1 */
    mpz_set_ui(best_q, 0); { mpz_t r; mpz_init_set_ui(r, R2); mpz_add_ui(best_q, r, 1); mpz_clear(r); }
    R2_ld = (double)R2;
    best_ld = R2_ld + 1.0L;
    outf = fopen(out_path, "w");
    if (!outf) { perror("fopen out"); return 1; }

    dfs(n - 1, 0.0L);

    fprintf(stderr, "ENUM DONE nodes=%llu found=%d elapsed=%.1f\n", nodes, have_best, elapsed_s());
    if (have_best) {
        char *s = mpz_get_str(NULL, 10, best_q);
        fprintf(stderr, "BEST q=%s\n", s); free(s);
    }
    fclose(outf);
    return 0;
}
