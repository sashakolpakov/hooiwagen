/* Hooiwagen. See repository LICENSE for the base terms.
 * PUBLIC ATTRIBUTION CONDITION: Any person or entity using this software,
 * its copies and modifications, must ensure every public product produced
 * with it -- including benchmark results, hall-of-fame entries, publications
 * and web pages -- conspicuously states "Built upon Hooiwagen" and links to
 * this repository. Public use without it is unlicensed.
 */
/* bkz_fast: BKZ tours with projected-block enumeration (long double DFS,
 * Schnorr-Euchner), exact GMP row operations. Insertion requires |c_l|=1
 * (unimodular replacement of row l by the enumerated combination), then
 * size reduction of later rows by the new row.
 * Usage: bkz_fast BASIS BLOCK OUTFILE_BASIS NODEBUDGET_PER_BLOCK SWEEPS
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#include <stdatomic.h>
#include <gmp.h>
#include <mpfr.h>

static int n;
static mpz_t *B;                 /* n*n row-major */
static long double *mu;          /* mu[j*n+i] */
static long double *bnorm;       /* ||b*_i||^2 */
static long long *coef;          /* enumeration scratch (full n) */
static long double *ctr;         /* enumeration centers (block-local use) */
static unsigned long long nodes = 0, node_budget = 0;
static struct timespec t0spec;
static int blk_l, blk_r;
static long double best_proj;
static long long *best_coef;     /* size n, only block entries meaningful */
static int have_best = 0;

static double elapsed_s(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (t.tv_sec - t0spec.tv_sec) + (t.tv_nsec - t0spec.tv_nsec) * 1e-9;
}

/* Gram-Schmidt in long double from current mpz rows (via double -> ld). */
static void gs_ld(void) {
    static long double *v = NULL;
    if (!v) v = malloc(sizeof(long double) * 4096);
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < n; k++) v[k] = (long double)mpz_get_d(B[i * n + k]);
        for (int j = 0; j < i; j++) {
            long double num = 0, den = 0;
            /* recompute b*_j norms on the fly from stored? use bnorm[j] (ld, stale ok within this GS pass we recompute below in order) */
            for (int k = 0; k < n; k++) { /* placeholder replaced below */ (void)k; }
            (void)num; (void)den;
            break;
        }
        (void)v;
        break;
    }
    /* Full GS with explicit bstar storage in ld */
    static long double *bstar = NULL;
    if (!bstar) bstar = malloc(sizeof(long double) * (size_t)4096 * 4096);
    for (int i = 0; i < n; i++) {
        long double *vi = bstar + (size_t)i * n;
        for (int k = 0; k < n; k++) vi[k] = (long double)mpz_get_d(B[i * n + k]);
        for (int j = 0; j < i; j++) {
            long double *bj = bstar + (size_t)j * n;
            long double num = 0;
            for (int k = 0; k < n; k++) num += vi[k] * bj[k];
            long double mui = num / bnorm[j];
            mu[j * n + i] = mui;
            if (mui != 0) for (int k = 0; k < n; k++) vi[k] -= mui * bj[k];
        }
        long double s = 0;
        for (int k = 0; k < n; k++) s += vi[k] * vi[k];
        bnorm[i] = s;
    }
}

static void block_dfs(int i, long double partial) {
    if (nodes >= node_budget) return;
    if (i < blk_l) {
        if (coef[blk_l] == 1 || coef[blk_l] == -1) {
            if (!have_best || partial < best_proj) {
                best_proj = partial; have_best = 1;
                memcpy(best_coef, coef, sizeof(long long) * n);
            }
        }
        return;
    }
    long double limit = best_proj < bnorm[blk_l] ? best_proj : bnorm[blk_l];
    limit = limit * (1.0L + 4e-12L) + 1e-6L;
    long double rem = limit - partial;
    if (rem < 0) return;
    long double cval = ctr[i];
    long long nearest = llroundl(cval);
    long double Bi = bnorm[i];
    for (long long t = 0;; t++) {
        for (int s = 0; s < 2; s++) {
            if (s == 1 && t == 0) continue;
            long long cc = (s == 0) ? nearest + t : nearest - t;
            long double d = (long double)cc - cval;
            long double term = d * d * Bi;
            if (partial + term > limit) continue;
            coef[i] = cc;
            nodes++;
            for (int k = blk_l; k < i; k++) ctr[k] -= mu[i * n + k] * (long double)cc;
            block_dfs(i - 1, partial + term);
            for (int k = blk_l; k < i; k++) ctr[k] += mu[i * n + k] * (long double)cc;
            if (nodes >= node_budget) return;
        }
        long double d1 = fabsl((long double)(nearest + t + 1) - cval);
        long double d2 = fabsl((long double)(nearest - t - 1) - cval);
        long double dnext = d1 < d2 ? d1 : d2;
        if (dnext * dnext * Bi > rem) break;
    }
    coef[i] = 0;
}

static void write_basis(const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return;
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < n; k++) {
            char *s = mpz_get_str(NULL, 10, B[i * n + k]);
            fputs(s, f); free(s);
            fputc(k + 1 == n ? '\n' : ' ', f);
        }
    }
    fclose(f);
}

static long double root_hermite(void) {
    long double s = 0;
    for (int i = 0; i < n; i++) s += logl(bnorm[i]);
    return expl(s / (2.0L * n));
}

int main(int argc, char **argv) {
    clock_gettime(CLOCK_MONOTONIC, &t0spec);
    if (argc < 6) { fprintf(stderr, "usage: bkz_fast BASIS BLOCK OUTFILE NODEBUDGET SWEEPS\n"); return 2; }
    const char *basis_path = argv[1];
    int block = atoi(argv[2]);
    const char *out_path = argv[3];
    node_budget = strtoull(argv[4], NULL, 10);
    int sweeps = atoi(argv[5]);

    FILE *f = fopen(basis_path, "r");
    if (!f) { perror("fopen basis"); return 1; }
    char *line = NULL; size_t cap = 0;
    if (getline(&line, &cap, f) < 0) return 1;
    n = 0; { char *p = line; while (*p) { while (*p==' '||*p=='\t'||*p=='\r'||*p=='\n') p++; if (!*p) break; n++; while (*p && *p!=' '&&*p!='\t'&&*p!='\r'&&*p!='\n') p++; } }
    free(line); rewind(f);
    B = malloc(sizeof(mpz_t) * (size_t)n * n);
    for (int i = 0; i < n * n; i++) {
        char tok[4096];
        if (fscanf(f, "%4095s", tok) != 1) { fprintf(stderr, "short basis\n"); return 1; }
        mpz_init(B[i]); mpz_set_str(B[i], tok, 10);
    }
    fclose(f);
    if (block > n) block = n;
    mu = calloc((size_t)n * n, sizeof(long double));
    bnorm = malloc(sizeof(long double) * n);
    coef = calloc(n, sizeof(long long));
    ctr = calloc(n, sizeof(long double));
    best_coef = calloc(n, sizeof(long long));

    gs_ld();
    fprintf(stderr, "init RH=%.6Lf elapsed=%.1f\n", root_hermite(), elapsed_s()); fflush(stderr);

    mpz_t *newrow = malloc(sizeof(mpz_t) * n);
    for (int i = 0; i < n; i++) mpz_init(newrow[i]);

    for (int sw = 0; sw < sweeps; sw++) {
        int insertions = 0;
        for (int l = 0; l + 1 < n; l++) {
            int r = l + block; if (r > n) r = n;
            if (r - l < 2) break;
            gs_ld();
            blk_l = l; blk_r = r;
            best_proj = bnorm[l]; have_best = 0;
            nodes = 0;
            memset(ctr, 0, sizeof(long double) * n);
            memset(coef, 0, sizeof(long long) * n);
            block_dfs(r - 1, 0.0L);
            if (have_best && best_proj < bnorm[l] * (1.0L - 1e-12L)) {
                /* build combo vector v = sum_{i=l}^{r-1} c_i B_i */
                for (int k = 0; k < n; k++) mpz_set_ui(newrow[k], 0);
                for (int i = l; i < r; i++) {
                    long long c = best_coef[i];
                    if (!c) continue;
                    unsigned long uc = c > 0 ? (unsigned long)c : (unsigned long)(-c);
                    for (int k = 0; k < n; k++) {
                        if (c > 0) mpz_addmul_ui(newrow[k], B[i * n + k], uc);
                        else       mpz_submul_ui(newrow[k], B[i * n + k], uc);
                    }
                }
                for (int k = 0; k < n; k++) mpz_set(B[l * n + k], newrow[k]);
                insertions++;
                /* size-reduce later rows by new row l (fresh GS first) */
                gs_ld();
                for (int i = l + 1; i < n; i++) {
                    long long qq = llroundl(mu[l * n + i]);
                    if (qq) {
                        for (int k = 0; k < n; k++) {
                            if (qq > 0) mpz_submul_ui(B[i * n + k], B[l * n + k], (unsigned long)qq);
                            else          mpz_addmul_ui(B[i * n + k], B[l * n + k], (unsigned long)(-qq));
                        }
                    }
                }
                write_basis(out_path);
            }
            if (l % 20 == 0) fprintf(stderr, "sweep %d l=%d nodes=%llu ins=%d RH=%.6Lf elapsed=%.1f\n",
                                     sw, l, nodes, insertions, root_hermite(), elapsed_s());
            fflush(stderr);
        }
        gs_ld();
        fprintf(stderr, "SWEEP %d done insertions=%d RH=%.6Lf elapsed=%.1f\n", sw, insertions, root_hermite(), elapsed_s()); fflush(stderr);
        write_basis(out_path);
        if (!insertions) break;
    }
    write_basis(out_path);
    fprintf(stderr, "BKZ DONE elapsed=%.1f RH=%.6Lf\n", elapsed_s(), root_hermite());
    return 0;
}
