/* Hooiwagen. See repository LICENSE for the base terms.
 * PUBLIC ATTRIBUTION CONDITION: Any person or entity using this software,
 * its copies and modifications, must ensure every public product produced
 * with it -- including benchmark results, hall-of-fame entries, publications
 * and web pages -- conspicuously states "Built upon Hooiwagen" and links to
 * this repository. Public use without it is unlicensed.
 */
/* enum_fast v2: parallel Schnorr-Euchner enumeration.
 * Gram-Schmidt in MPFR (224-bit, cached norms), DFS enumeration in long
 * double split over the top two coefficients across OpenMP threads,
 * exact leaf verification with GMP integers.
 * Usage: enum_fast BASIS R2 NODES OUTFILE [THREADS]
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
#include <omp.h>

static int n;
static mpz_t *B;                 /* n*n row-major, read-only after GS */
static long double *mu;          /* mu[j*n+i], j>i */
static long double *bnorm;       /* ||b*_i||^2 */
static long double R2_ld;
static unsigned long long node_budget = 0;
static _Atomic unsigned long long g_nodes = 0;
static _Atomic unsigned long long g_best = 0;   /* best q found (<= R2) */
static _Atomic int g_stop = 0;
static FILE *outf = NULL;
static struct timespec t0spec;

static double elapsed_s(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (t.tv_sec - t0spec.tv_sec) + (t.tv_nsec - t0spec.tv_nsec) * 1e-9;
}

/* thread-local state */
static _Thread_local long long *coef = NULL;
static _Thread_local long double *ctr = NULL;
static _Thread_local mpz_t *vec = NULL;
static _Thread_local unsigned long long loc_nodes = 0;

static void save_best_locked(unsigned long long q) {
    rewind(outf);
    for (int i = 0; i < n; i++) fprintf(outf, "%lld%c", coef[i], i + 1 == n ? ' ' : ' ');
    fprintf(outf, "%llu\n", q);
    fflush(outf);
}

static void leaf_eval(void) {
    int allzero = 1;
    for (int i = 0; i < n; i++) if (coef[i]) { allzero = 0; break; }
    if (allzero) return;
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
    for (int k = 0; k < n; k++) { mpz_mul(tmp, vec[k], vec[k]); mpz_add(q, q, tmp); }
    if (mpz_fits_ulong_p(q)) {
        unsigned long long qu = mpz_get_ui(q);
        unsigned long long cur = atomic_load_explicit(&g_best, memory_order_relaxed);
        while (qu < cur) {
            if (atomic_compare_exchange_weak_explicit(&g_best, &cur, qu,
                    memory_order_relaxed, memory_order_relaxed)) {
                #pragma omp critical(bestio)
                save_best_locked(qu);
                break;
            }
        }
    }
    mpz_clears(q, tmp, NULL);
}

static void dfs(int i, long double partial) {
    if (atomic_load_explicit(&g_stop, memory_order_relaxed)) return;
    if (i < 0) { leaf_eval(); return; }
    unsigned long long bl = atomic_load_explicit(&g_best, memory_order_relaxed);
    long double limit = bl == 0 ? R2_ld : (long double)bl;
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
            if (++loc_nodes >= (1ULL << 20)) {
                unsigned long long tot = atomic_fetch_add_explicit(&g_nodes, loc_nodes, memory_order_relaxed) + loc_nodes;
                loc_nodes = 0;
                if (tot >= node_budget) atomic_store_explicit(&g_stop, 1, memory_order_relaxed);
                double el = elapsed_s();
                if ((tot >> 24) != ((tot - (1ULL<<20)) >> 24))
                    fprintf(stderr, "nodes=%llu elapsed=%.1f best=%llu\n", tot, el,
                            atomic_load_explicit(&g_best, memory_order_relaxed));
            }
            for (int k = 0; k < i; k++) ctr[k] -= mu[i * n + k] * (long double)cc;
            dfs(i - 1, partial + term);
            for (int k = 0; k < i; k++) ctr[k] += mu[i * n + k] * (long double)cc;
            if (atomic_load_explicit(&g_stop, memory_order_relaxed)) return;
        }
        long double d1 = fabsl((long double)(nearest + t + 1) - cval);
        long double d2 = fabsl((long double)(nearest - t - 1) - cval);
        long double dnext = d1 < d2 ? d1 : d2;
        if (dnext * dnext * Bi > rem) break;
        unsigned long long bl2 = atomic_load_explicit(&g_best, memory_order_relaxed);
        if (bl2) { limit = (long double)bl2 * (1.0L + 4e-12L) + 1e-6L; rem = limit - partial; if (rem < 0) return; }
    }
    coef[i] = 0;
}

typedef struct { long long c1, c2; long double partial; int two; } Task;
static int task_cmp(const void *a, const void *b) {
    long double d = ((const Task *)a)->partial - ((const Task *)b)->partial;
    return (d > 0) - (d < 0);
}

int main(int argc, char **argv) {
    clock_gettime(CLOCK_MONOTONIC, &t0spec);
    if (argc < 5) { fprintf(stderr, "usage: enum_fast BASIS R2 NODES OUTFILE [THREADS]\n"); return 2; }
    const char *basis_path = argv[1];
    unsigned long long R2 = strtoull(argv[2], NULL, 10);
    node_budget = strtoull(argv[3], NULL, 10);
    const char *out_path = argv[4];
    int nthreads = argc > 5 ? atoi(argv[5]) : 1;
    if (nthreads < 1) nthreads = 1;

    FILE *f = fopen(basis_path, "r");
    if (!f) { perror("fopen basis"); return 1; }
    char *line = NULL; size_t cap = 0;
    ssize_t len = getline(&line, &cap, f);
    if (len < 0) { fprintf(stderr, "empty basis\n"); return 1; }
    n = 0; { char *p = line; while (*p) { while (*p==' '||*p=='\t'||*p=='\r'||*p=='\n') p++; if (!*p) break; n++; while (*p && *p!=' '&&*p!='\t'&&*p!='\r'&&*p!='\n') p++; } }
    free(line);
    rewind(f);
    fprintf(stderr, "n=%d R2=%llu budget=%llu threads=%d\n", n, R2, node_budget, nthreads); fflush(stderr);

    B = malloc(sizeof(mpz_t) * (size_t)n * n);
    for (int i = 0; i < n * n; i++) {
        char tok[4096];
        if (fscanf(f, "%4095s", tok) != 1) { fprintf(stderr, "short basis at %d\n", i); return 1; }
        mpz_init(B[i]); mpz_set_str(B[i], tok, 10);
    }
    fclose(f);

    const int PREC = 224;
    mpfr_t **bstar = malloc(sizeof(mpfr_t*) * n);
    for (int i = 0; i < n; i++) { bstar[i] = malloc(sizeof(mpfr_t) * n); for (int k = 0; k < n; k++) mpfr_init2(bstar[i][k], PREC); }
    mpfr_t *bnorm_mpfr = malloc(sizeof(mpfr_t) * n);
    for (int i = 0; i < n; i++) mpfr_init2(bnorm_mpfr[i], PREC);
    mu = calloc((size_t)n * n, sizeof(long double));
    bnorm = malloc(sizeof(long double) * n);
    mpfr_t *v = malloc(sizeof(mpfr_t) * n);
    for (int k = 0; k < n; k++) mpfr_init2(v[k], PREC);
    mpfr_t num, mui, tmp; mpfr_inits2(PREC, num, mui, tmp, NULL);
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < n; k++) mpfr_set_z(v[k], B[i * n + k], MPFR_RNDN);
        for (int j = 0; j < i; j++) {
            mpfr_set_ui(num, 0, MPFR_RNDN);
            for (int k = 0; k < n; k++) { mpfr_mul(tmp, v[k], bstar[j][k], MPFR_RNDN); mpfr_add(num, num, tmp, MPFR_RNDN); }
            mpfr_div(mui, num, bnorm_mpfr[j], MPFR_RNDN);
            mu[j * n + i] = mpfr_get_ld(mui, MPFR_RNDD);
            for (int k = 0; k < n; k++) { mpfr_mul(tmp, mui, bstar[j][k], MPFR_RNDN); mpfr_sub(v[k], v[k], tmp, MPFR_RNDN); }
        }
        for (int k = 0; k < n; k++) mpfr_set(bstar[i][k], v[k], MPFR_RNDN);
        mpfr_set_ui(bnorm_mpfr[i], 0, MPFR_RNDN);
        for (int k = 0; k < n; k++) { mpfr_mul(tmp, v[k], v[k], MPFR_RNDN); mpfr_add(bnorm_mpfr[i], bnorm_mpfr[i], tmp, MPFR_RNDN); }
        bnorm[i] = mpfr_get_ld(bnorm_mpfr[i], MPFR_RNDU);
    }
    fprintf(stderr, "GS done elapsed=%.1f\n", elapsed_s()); fflush(stderr);

    R2_ld = (long double)R2;
    atomic_store(&g_best, R2 + 1);
    outf = fopen(out_path, "w");
    if (!outf) { perror("fopen out"); return 1; }

    /* build tasks over top two levels (fallback: top level only) */
    Task *tasks = NULL; size_t ntasks = 0, tcap = 0;
    int two = (n >= 3);
    {
        long double Btop = bnorm[n - 1];
        long long tmax = (long long)sqrtl(R2_ld / Btop) + 1;
        for (long long c1 = -tmax; c1 <= tmax; c1++) {
            long double term1 = (long double)c1 * c1 * Btop;
            if (term1 > R2_ld) continue;
            if (two) {
                long double ctr2 = -mu[(n - 1) * n + (n - 2)] * (long double)c1;
                long double rem2 = R2_ld - term1;
                long long dmax = (long long)sqrtl(rem2 / bnorm[n - 2]) + 1;
                long long cen = llroundl(ctr2);
                for (long long cc = cen - dmax; cc <= cen + dmax; cc++) {
                    long double d = (long double)cc - ctr2;
                    long double term2 = term1 + d * d * bnorm[n - 2];
                    if (term2 > R2_ld) continue;
                    if (ntasks == tcap) { tcap = tcap ? tcap * 2 : 1024; tasks = realloc(tasks, tcap * sizeof(Task)); }
                    tasks[ntasks].c1 = c1; tasks[ntasks].c2 = cc; tasks[ntasks].partial = term2; tasks[ntasks].two = 1; ntasks++;
                    if (ntasks > 2000000) break;
                }
                if (ntasks > 2000000) break;
            } else {
                if (ntasks == tcap) { tcap = tcap ? tcap * 2 : 1024; tasks = realloc(tasks, tcap * sizeof(Task)); }
                tasks[ntasks].c1 = c1; tasks[ntasks].c2 = 0; tasks[ntasks].partial = term1; tasks[ntasks].two = 0; ntasks++;
            }
        }
        if (ntasks > 2000000) { /* too many: fall back to top-level tasks */
            ntasks = 0;
            for (long long c1 = -tmax; c1 <= tmax; c1++) {
                long double term1 = (long double)c1 * c1 * Btop;
                if (term1 > R2_ld) continue;
                if (ntasks == tcap) { tcap = tcap * 2; tasks = realloc(tasks, tcap * sizeof(Task)); }
                tasks[ntasks].c1 = c1; tasks[ntasks].c2 = 0; tasks[ntasks].partial = term1; tasks[ntasks].two = 0; ntasks++;
            }
            two = 0;
        }
    }
    qsort(tasks, ntasks, sizeof(Task), task_cmp);
    fprintf(stderr, "tasks=%zu two=%d elapsed=%.1f\n", ntasks, two, elapsed_s()); fflush(stderr);

    #pragma omp parallel num_threads(nthreads)
    {
        coef = calloc(n, sizeof(long long));
        ctr = calloc(n, sizeof(long double));
        vec = malloc(sizeof(mpz_t) * n);
        for (int i = 0; i < n; i++) mpz_init(vec[i]);
        #pragma omp for schedule(dynamic, 4)
        for (size_t ti = 0; ti < ntasks; ti++) {
            if (atomic_load_explicit(&g_stop, memory_order_relaxed)) continue;
            Task *tk = &tasks[ti];
            memset(coef, 0, sizeof(long long) * n);
            memset(ctr, 0, sizeof(long double) * n);
            coef[n - 1] = tk->c1;
            for (int j = 0; j < n - 1; j++) ctr[j] -= mu[(n - 1) * n + j] * (long double)tk->c1;
            if (tk->two) {
                coef[n - 2] = tk->c2;
                for (int j = 0; j < n - 2; j++) ctr[j] -= mu[(n - 2) * n + j] * (long double)tk->c2;
                dfs(n - 3, tk->partial);
            } else {
                dfs(n - 2, tk->partial);
            }
        }
        if (loc_nodes) { atomic_fetch_add_explicit(&g_nodes, loc_nodes, memory_order_relaxed); loc_nodes = 0; }
    }

    unsigned long long tot = atomic_load(&g_nodes);
    unsigned long long best = atomic_load(&g_best);
    fprintf(stderr, "ENUM DONE nodes=%llu found=%d elapsed=%.1f\n", tot, best <= R2, elapsed_s());
    if (best <= R2) fprintf(stderr, "BEST q=%llu\n", best);
    fclose(outf);
    return 0;
}
