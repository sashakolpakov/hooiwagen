/* Certify a lower squared GS length and one-unit error in each scaled shift. */
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/arf.h>
#include <flint/fmpz.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(LONG_MAX >= 0x7fffffffffffffffLL, "requires 64-bit C long");
enum { SCALE = 32768 };

/* Physical columns selected by the driver form a signed unit-triangular
   suffix. Its GS unit vectors are coordinate axes, independently of C.
   Compute the cross block from the exact Gram matrix: L10^T=L00^-1 G01. */
static int factor_tail(arb_mat_t lower, arb_mat_t unit, const arb_mat_t gram,
                       const arb_mat_t rows, int n, int d, const int *cols, slong *precision) {
    int r = n-d;
    for (int j=0; j<d; ++j) {
        int k = cols[j];
        if (k<0 || k>=n) return 9;
        for (int h=0; h<j; ++h) if (cols[h]==k) return 9;
        for (int i=0; i<r+j; ++i)
            if (!arb_is_zero(arb_mat_entry(rows,i,k))) return 9;
        arb_srcptr diag = arb_mat_entry(rows,r+j,k);
        int sign = arb_equal_si(diag,1) ? 1 : arb_equal_si(diag,-1) ? -1 : 0;
        if (!sign) return 9;
        arb_set_si(arb_mat_entry(unit,r+j,k),sign);
        for (int i=r+j; i<n; ++i) {
            if (sign>0) arb_set(arb_mat_entry(lower,i,r+j),arb_mat_entry(rows,i,k));
            else arb_neg(arb_mat_entry(lower,i,r+j),arb_mat_entry(rows,i,k));
        }
    }
    if (!r) return 0;
    arb_mat_t l00,g00,g01,a0,v0,cross;
    arb_mat_window_init(l00,lower,0,0,r,r);
    arb_mat_window_init(g00,gram,0,0,r,r);
    while (!arb_mat_cho(l00,g00,*precision)) {
        if (*precision>=8192) return 3;
        *precision*=2;
    }
    arb_mat_window_init(g01,gram,0,r,r,n);
    arb_mat_window_init(a0,rows,0,0,r,n);
    arb_mat_window_init(v0,unit,0,0,r,n);
    arb_mat_init(cross,r,d);
    arb_mat_solve_tril(v0,l00,a0,0,*precision);
    arb_mat_solve_tril(cross,l00,g01,0,*precision);
    for (int i=r; i<n; ++i)
        for (int j=0; j<r; ++j)
            arb_set(arb_mat_entry(lower,i,j),arb_mat_entry(cross,j,i-r));
    arb_mat_clear(cross);
    arb_mat_window_clear(v0); arb_mat_window_clear(a0); arb_mat_window_clear(g01);
    arb_mat_window_clear(g00); arb_mat_window_clear(l00);
    return 0;
}

int main(int argc, char **argv) {
    int tail = 0;
    if (argc == 3 && strcmp(argv[1], "--directions-tail") == 0) {
        char *end;
        long d = strtol(argv[2], &end, 10);
        if (*end || d < 1 || d > 1024) return 1;
        tail = (int) d;
    }
    int affine = argc == 2 && strcmp(argv[1], "--affine") == 0;
    int directions = (argc == 2 && strcmp(argv[1], "--directions") == 0) || tail>0;
    if (argc != 1 && !affine && !directions) return 1;
    int rank;
    long entry;
    if (scanf("%d", &rank) != 1 || rank < 1 || rank > 1024 || tail>rank) return 1;
    fmpz_t input;
    fmpz_init(input);
    arb_mat_t gram, lower;
    arb_mat_init(gram, rank, rank);
    arb_mat_init(lower, rank, rank);
    for (int i = 0; i < rank; ++i) {
        for (int j = 0; j < rank; ++j) {
            if (fmpz_fread(stdin, input) <= 0) return 2;
            arb_set_fmpz(arb_mat_entry(gram, i, j), input);
        }
    }

    arb_mat_t rows, orthogonal;
    if (affine || directions) {
        arb_mat_init(rows, rank, rank);
        arb_mat_init(orthogonal, rank, rank);
        for (int i = 0; i < rank; ++i) {
            for (int j = 0; j < rank; ++j) {
                if (fmpz_fread(stdin, input) <= 0) return 2;
                arb_set_fmpz(arb_mat_entry(rows, i, j), input);
            }
        }
    }
    fmpz_clear(input);
    slong precision = 256;
    if (tail) {
        int cols[1024];
        for (int i=0; i<tail; ++i) if (scanf("%d",cols+i)!=1) return 2;
        int rc=factor_tail(lower,orthogonal,gram,rows,rank,tail,cols,&precision);
        if (rc) {
            fprintf(stderr,"exact coordinate suffix factorization failed at precision %ld (exit %d)\n",precision,rc);
            return rc;
        }
    }
    while (!tail && !arb_mat_cho(lower, gram, precision)) {
        precision *= 2;
        if (precision > 8192) {
            fprintf(stderr, "Cholesky was not certified at precision 8192\n");
            return 3;
        }
    }

    arb_t value, one;
    arf_t endpoint;
    arb_init(value);
    arb_init(one);
    arb_one(one);
    arf_init(endpoint);
    for (int i = 0; i < rank; ++i) {
        arb_sqr(value, arb_mat_entry(lower, i, i), precision);
        arb_get_lbound_arf(endpoint, value, precision);
        if (arf_cmp_si(endpoint, 1) < 0) {
            fprintf(stderr, "GS squared length lower bound below 1 at row %d, precision %ld\n", i, precision);
            return 4;
        }
        /* Weakening a very large lower weight preserves every genuine leaf. */
        const long max_weight = 1L << 55;
        const long weight = arf_cmp_si(endpoint, max_weight) >= 0
                                ? max_weight : arf_get_si(endpoint, ARF_RND_FLOOR);
        printf("%ld ", weight);
        for (int j = i+1; j < rank; ++j) {
            arb_div(value, arb_mat_entry(lower, j, i), arb_mat_entry(lower, i, i), precision);
            arb_mul_si(value, value, SCALE, precision);
            if (arf_cmpabs_d(arb_midref(value), 1e10) > 0) {
                fprintf(stderr, "scaled shift exceeds 1e10 at %d,%d\n", i, j);
                return 5;
            }
            entry = arf_get_si(arb_midref(value), ARF_RND_NEAR);
            arb_sub_si(value, value, entry, precision);
            arb_abs(value, value);
            if (!arb_lt(value, one)) {
                fprintf(stderr, "unresolved rounded shift at %d,%d, precision %ld\n", i, j, precision);
                return 6;
            }
            printf("%ld ", entry);
        }
        puts("");
    }
    if (affine || directions) {
        // With G=L L^T and A the physical row basis, the rows of V=L^-1 A
        // are orthonormal. V_ij/L_ii gives the affine shift of physical axis j.
        if (!tail) arb_mat_solve_tril(orthogonal, lower, rows, 0, precision);
        for (int i = 0; i < rank; ++i) {
            for (int j = 0; j < rank; ++j) {
                if (directions)
                    arb_set(value, arb_mat_entry(orthogonal, i, j));
                else
                    arb_div(value, arb_mat_entry(orthogonal, i, j),
                            arb_mat_entry(lower, i, i), precision);
                arb_mul_2exp_si(value, value, 46);
                if (arf_cmpabs_d(arb_midref(value), 1e17) >= 0) {
                    fprintf(stderr, "scaled reading exceeds range at %d,%d\n", i, j);
                    return 7;
                }
                entry = arf_get_si(arb_midref(value), ARF_RND_NEAR);
                arb_sub_si(value, value, entry, precision);
                arb_abs(value, value);
                if (!arb_lt(value, one)) {
                    fprintf(stderr, "unresolved reading at %d,%d, precision %ld\n", i, j, precision);
                    return 8;
                }
                printf("%ld ", entry);
            }
            puts("");
        }
        arb_mat_clear(orthogonal);
        arb_mat_clear(rows);
    }
    fprintf(stderr, "precision %ld\n", precision);
    arf_clear(endpoint);
    arb_clear(value);
    arb_clear(one);
    arb_mat_clear(gram);
    arb_mat_clear(lower);
    return 0;
}
