/* Print rigorous downward-rounded squared GSO lengths for a 256-row basis. */
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/arf.h>
#include <limits.h>
#include <stdio.h>

_Static_assert(LONG_MAX >= 0x7fffffffffffffffLL, "requires a 64-bit long");

#define N 256

int main(void)
{
    arb_mat_t gram, triangular;
    arb_t bound;
    arf_t left;
    slong row, column, precision;
    long entry;
    arb_mat_init(gram, N, N);
    arb_mat_init(triangular, N, N);
    for (row = 0; row < N; row++) {
        for (column = 0; column < N; column++) {
            if (scanf("%ld", &entry) != 1) return 1;
            arb_set_si(arb_mat_entry(gram, row, column), entry);
        }
    }
    for (precision = 256; precision <= 4096; precision *= 2)
        if (arb_mat_cho(triangular, gram, precision)) break;
    if (precision > 4096) return 2;
    arb_init(bound);
    arf_init(left);
    for (row = 0; row < N; row++) {
        arb_sqr(bound, arb_mat_entry(triangular, row, row), precision);
        arb_mul_2exp_si(bound, bound, 10);
        arb_get_lbound_arf(left, bound, precision);
        if (arf_cmp_si(left, 1) < 0 || arf_cmp_si(left, WORD_MAX) >= 0) return 3;
        printf("%ld\n", arf_get_si(left, ARF_RND_FLOOR));
    }
    fprintf(stderr, "%ld\n", precision);
    arf_clear(left);
    arb_clear(bound);
    arb_mat_clear(gram);
    arb_mat_clear(triangular);
    return 0;
}
