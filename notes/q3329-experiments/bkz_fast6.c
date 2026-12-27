/* Hooiwagen. See repository LICENSE for the base terms.
 * PUBLIC ATTRIBUTION CONDITION: Any person or entity using this software,
 * its copies and modifications, must ensure every public product produced
 * with it -- including benchmark results, hall-of-fame entries, publications
 * and web pages -- conspicuously states "Built upon Hooiwagen" and links to
 * this repository. Public use without it is unlicensed.
 */
/* bkz_fast5: BKZ tours with projected-block enumeration + insertion.
 * Insertion: combo row inserted, projected LLL (weighted GS coords), drop
 * projected-zero row; determinant verified mod two primes after every
 * writeback -- on mismatch the block is rolled back (basis stays valid).
 * Usage: bkz_fast5 BASIS BLOCK OUTFILE NODEBUDGET_PER_BLOCK SWEEPS
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#include <gmp.h>

static int n;
static mpz_t *B;
static long double *mu;
static long double *bnorm;
static long double *bstar;
static long long *coef, *best_coef;
static long double *ctr;
static unsigned long long nodes = 0, node_budget = 0;
static struct timespec t0spec;
static int blk_l, blk_r;
static long double best_proj;
static int have_best = 0;
static long long g_rejected = 0;

static double elapsed_s(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (t.tv_sec - t0spec.tv_sec) + (t.tv_nsec - t0spec.tv_nsec) * 1e-9;
}

static void gs_ld(void) {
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

/* determinant of B modulo prime p (Gaussian elimination) */
static long long det_mod(long long p) {
    long long *a = malloc(sizeof(long long) * (size_t)n * n);
    for (int i = 0; i < n * n; i++) a[i] = (long long)mpz_fdiv_ui(B[i], (unsigned long)p);
    long long det = 1;
    for (int col = 0, row = 0; col < n && row < n; col++, row++) {
        int sel = -1;
        for (int i = row; i < n; i++) if (a[(size_t)i * n + col]) { sel = i; break; }
        if (sel < 0) { free(a); return 0; }
        if (sel != row) {
            det = (p - det) % p;
            for (int j = col; j < n; j++) { long long t = a[(size_t)row * n + j]; a[(size_t)row * n + j] = a[(size_t)sel * n + j]; a[(size_t)sel * n + j] = t; }
        }
        long long piv = a[(size_t)row * n + col];
        det = (long long)((__int128)det * piv % p);
        long long inv = 0; { long long b = p, u = 1, v = 0, x = piv, y = p; long long aa=x, bb=y, uu=1, vv=0; (void)b;(void)u;(void)v;
            /* extended gcd for inverse */
            long long old_r = aa, r = bb, old_s = uu, s = vv;
            while (r) { long long qq = old_r / r; long long t = r; r = old_r - qq * r; old_r = t; t = s; s = old_s - qq * s; old_s = t; }
            inv = old_s % p; if (inv < 0) inv += p; }
        (void)inv;
        for (int i = row + 1; i < n; i++) {
            if (!a[(size_t)i * n + col]) continue;
            long long factor = (long long)((__int128)a[(size_t)i * n + col] * inv % p);
            for (int j = col; j < n; j++) {
                a[(size_t)i * n + j] = (long long)((( (__int128)a[(size_t)i * n + j] - (__int128)factor * a[(size_t)row * n + j]) % p + p) % p);
            }
        }
    }
    free(a);
    return det;
}

static void block_dfs(int i, long double partial) {
    if (nodes >= node_budget) return;
    if (i < blk_l) {
        int nonzero = 0;
        for (int t = blk_l; t < blk_r; t++) if (coef[t]) { nonzero = 1; break; }
        if (nonzero && (!have_best || partial < best_proj)) {
            best_proj = partial; have_best = 1;
            memcpy(best_coef, coef, sizeof(long long) * n);
        }
        return;
    }
    long double limit = have_best && best_proj < bnorm[blk_l] ? best_proj : bnorm[blk_l];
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

static int projected_lll_drop(mpz_t *rows_buf, int m, int kb, long double *P, const long double *W) {
    long double *Pb = malloc(sizeof(long double) * (size_t)m * kb);
    long double *muP = calloc((size_t)m * m, sizeof(long double));
    long double *nb = calloc(m, sizeof(long double));
    long double *tmpP = malloc(sizeof(long double) * kb);
    #define RECOMPUTE() do { \
        for (int i = 0; i < m; i++) { \
            memcpy(Pb + (size_t)i * kb, P + (size_t)i * kb, sizeof(long double) * kb); \
            for (int j = 0; j < i; j++) { \
                long double num = 0; \
                for (int t = 0; t < kb; t++) num += Pb[(size_t)i * kb + t] * Pb[(size_t)j * kb + t] * W[t]; \
                long double mui = (nb[j] > 0) ? num / nb[j] : 0; \
                muP[(size_t)i * m + j] = mui; \
                if (mui != 0) for (int t = 0; t < kb; t++) Pb[(size_t)i * kb + t] -= mui * Pb[(size_t)j * kb + t]; \
            } \
            long double s = 0; \
            for (int t = 0; t < kb; t++) s += Pb[(size_t)i * kb + t] * Pb[(size_t)i * kb + t] * W[t]; \
            nb[i] = s; \
        } \
    } while (0)
    RECOMPUTE();
    int k = 1;
    long long iters = 0;
    while (k < m && iters < 5000) {
        iters++;
        for (int j = k - 1; j >= 0; j--) {
            long long qq = llroundl(muP[(size_t)k * m + j]);
            if (qq) {
                for (int t = 0; t < kb; t++) P[(size_t)k * kb + t] -= (long double)qq * P[(size_t)j * kb + t];
                for (int t = 0; t < n; t++) {
                    if (qq > 0) mpz_submul_ui(rows_buf[(size_t)k * n + t], rows_buf[(size_t)j * n + t], (unsigned long)qq);
                    else        mpz_addmul_ui(rows_buf[(size_t)k * n + t], rows_buf[(size_t)j * n + t], (unsigned long)(-qq));
                }
                for (int t = 0; t < j; t++) muP[(size_t)k * m + t] -= (long double)qq * muP[(size_t)j * m + t];
                muP[(size_t)k * m + j] -= (long double)qq;
            }
        }
        RECOMPUTE();
        long double muk = muP[(size_t)k * m + (k - 1)];
        if (nb[k] >= (0.99L - muk * muk) * nb[k - 1]) {
            k++;
        } else {
            memcpy(tmpP, P + (size_t)k * kb, sizeof(long double) * kb);
            memcpy(P + (size_t)k * kb, P + (size_t)(k - 1) * kb, sizeof(long double) * kb);
            memcpy(P + (size_t)(k - 1) * kb, tmpP, sizeof(long double) * kb);
            for (int t = 0; t < n; t++) mpz_swap(rows_buf[(size_t)k * n + t], rows_buf[(size_t)(k - 1) * n + t]);
            RECOMPUTE();
            if (k > 1) k--;
        }
    }
    int drop = 0;
    for (int i = 1; i < m; i++) if (nb[i] < nb[drop]) drop = i;
    int ok = (nb[drop] <= 1e-12L * bnorm[blk_l]);
    free(Pb); free(muP); free(nb); free(tmpP);
    return ok ? drop : -1;
}

int main(int argc, char **argv) {
    clock_gettime(CLOCK_MONOTONIC, &t0spec);
    if (argc < 6) { fprintf(stderr, "usage: bkz_fast5 BASIS BLOCK OUTFILE NODEBUDGET SWEEPS\n"); return 2; }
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
    bstar = malloc(sizeof(long double) * (size_t)n * n);
    coef = calloc(n, sizeof(long long));
    ctr = calloc(n, sizeof(long double));
    best_coef = calloc(n, sizeof(long long));

    gs_ld();
    long long det0a = det_mod(1000000007LL), det0b = det_mod(998244353LL);
    fprintf(stderr, "init b0=%.6Le detmod=%lld/%lld elapsed=%.1f\n", bnorm[0], det0a, det0b, elapsed_s()); fflush(stderr);
    write_basis(out_path);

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
                int kb = r - l;
                int m = kb + 1;
                mpz_t *rows_buf = malloc(sizeof(mpz_t) * (size_t)m * n);
                for (int i = 0; i < m * n; i++) mpz_init(rows_buf[i]);
                mpz_t *sav = malloc(sizeof(mpz_t) * (size_t)kb * n);
                for (int i = 0; i < kb * n; i++) mpz_init(sav[i]);
                for (int i = l; i < r; i++) for (int k2 = 0; k2 < n; k2++) mpz_set(sav[(size_t)(i - l) * n + k2], B[i * n + k2]);
                int pdim = n - l;
                long double *P = calloc((size_t)m * pdim, sizeof(long double));
                long double *W = malloc(sizeof(long double) * pdim);
                for (int t = 0; t < pdim; t++) W[t] = bnorm[l + t];
                for (int k2 = 0; k2 < n; k2++) mpz_set_ui(rows_buf[k2], 0);
                for (int i = l; i < r; i++) {
                    long long c = best_coef[i];
                    if (!c) continue;
                    unsigned long uc = c > 0 ? (unsigned long)c : (unsigned long)(-c);
                    for (int k2 = 0; k2 < n; k2++) {
                        if (c > 0) mpz_addmul_ui(rows_buf[k2], B[i * n + k2], uc);
                        else       mpz_submul_ui(rows_buf[k2], B[i * n + k2], uc);
                    }
                    for (int t = 0; t < pdim; t++) {
                        int j = l + t;
                        long double gam = 0;
                        if (j == i) gam = 1.0L;
                        else if (j < i) gam = mu[j * n + i];
                        P[t] += (long double)c * gam;
                    }
                }
                for (int i = l; i < r; i++) {
                    int tri = 1 + (i - l);
                    for (int k2 = 0; k2 < n; k2++) mpz_set(rows_buf[(size_t)tri * n + k2], B[i * n + k2]);
                    for (int t = 0; t < pdim; t++) {
                        int j = l + t;
                        long double gam = 0;
                        if (j == i) gam = 1.0L;
                        else if (j < i) gam = mu[j * n + i];
                        P[(size_t)tri * pdim + t] = gam;
                    }
                }
                int drop = projected_lll_drop(rows_buf, m, pdim, P, W);
                int accepted = 0;
                if (drop >= 0) {
                    int wpos = l;
                    for (int tri = 0; tri < m; tri++) {
                        if (tri == drop) continue;
                        for (int k2 = 0; k2 < n; k2++) mpz_set(B[wpos * n + k2], rows_buf[(size_t)tri * n + k2]);
                        wpos++;
                    }
                    if (det_mod(1000000007LL) == det0a && det_mod(998244353LL) == det0b) {
                        accepted = 1;
                    } else {
                        for (int i = l; i < r; i++) for (int k2 = 0; k2 < n; k2++) mpz_set(B[i * n + k2], sav[(size_t)(i - l) * n + k2]);
                        g_rejected++;
                    }
                } else {
                    g_rejected++;
                }
                fprintf(stderr, "ATTEMPT l=%d drop=%d accepted=%d\n", l, drop, accepted); fflush(stderr);
                if (accepted) { insertions++; write_basis(out_path); }
                for (int i = 0; i < m * n; i++) mpz_clear(rows_buf[i]);
                for (int i = 0; i < kb * n; i++) mpz_clear(sav[i]);
                free(rows_buf); free(sav); free(P); free(W);
            }
            if (l % 10 == 0) fprintf(stderr, "sweep %d l=%d nodes=%llu ins=%d rej=%lld b0=%.6Le elapsed=%.1f\n",
                                     sw, l, nodes, insertions, g_rejected, bnorm[0], elapsed_s());
            fflush(stderr);
        }
        gs_ld();
        fprintf(stderr, "SWEEP %d done insertions=%d rejected=%lld b0=%.6Le elapsed=%.1f\n", sw, insertions, g_rejected, bnorm[0], elapsed_s()); fflush(stderr);
        write_basis(out_path);
        if (!insertions) break;
    }
    write_basis(out_path);
    fprintf(stderr, "BKZ DONE elapsed=%.1f b0=%.6Le rejected=%lld\n", elapsed_s(), bnorm[0], g_rejected);
    return 0;
}
