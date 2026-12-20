// Integer representation of the recurrences in deterministic_gram_lll.py.
// D[j] is the j-th leading Gram determinant; B[i][j] = D[j] * mu[i][j].
#include <algorithm>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>

using Integer = mpz_class;
using Matrix = std::vector<std::vector<Integer>>;

static Integer exact_quotient(const Integer &n, const Integer &d) {
    Integer result;
    mpz_divexact(result.get_mpz_t(), n.get_mpz_t(), d.get_mpz_t());
    return result;
}

static Integer nearest_integer(const Integer &b, const Integer &d) {
    Integer centered = 2 * b + d;
    Integer denominator = 2 * d;
    Integer result;
    mpz_fdiv_q(result.get_mpz_t(), centered.get_mpz_t(), denominator.get_mpz_t());
    return result;
}

int main() {
    int n, delta_n, delta_d, alternating;
    if (!(std::cin >> n >> delta_n >> delta_d >> alternating) || n < 2 || delta_d <= 0 ||
        4LL * delta_n <= delta_d || delta_n >= delta_d || (alternating != 0 && alternating != 1)) {
        return 2;
    }
    std::vector<Integer> first(n);
    for (auto &x : first) if (!(std::cin >> x)) return 2;
    if (first[0] <= 1) return 2;

    Matrix rows(n, std::vector<Integer>(n));
    Matrix b(n);
    for (int i = 0; i < n; ++i) {
        rows[i][0] = first[i];
        b[i].resize(i);
        if (i > 0) {
            rows[i][i] = 1;
        }
    }
    // On the first i+1 sites of the centered cyclic quotient the metric
    // is (n+1)I - sign*sign^T. The triangular prefix determinant is P.
    const int prime = n + 1;
    std::vector<Integer> d(n);
    Integer power = first[0] * first[0];
    for (int i = 0; i < n; ++i) {
        d[i] = power * (n-i);
        power *= prime;
    }
    std::vector<Integer> sums(n);
    for (int i = 0; i < n; ++i) {
        sums[i] = first[i];
        if (i > 0) sums[i] += alternating && i % 2 ? -1 : 1;
    }
    const Integer one(1);
    long swaps = 0, reductions = 0;
    int k = 1;
    // Row k before its first arrival has zero entries in every coordinate
    // touched by earlier rows except coordinate 0. Its first k Gram
    // products can be lifted from these dot products via Bareiss.
    int active = 0;
    while (k < n) {
        if (k > active) {
            for (int j = 0; j < k; ++j) b[k][j] = prime * first[k] * rows[j][0] - sums[k] * sums[j];
            for (int j = 0; j < k; ++j) {
                const Integer &p = j == 0 ? one : d[j-1];
                for (int l = j+1; l < k; ++l)
                    b[k][l] = exact_quotient(d[j]*b[k][l] - b[l][j]*b[k][j], p);
            }
            active = k;
        }
        for (int j = k - 1; j >= 0; --j) {
            Integer twice = 2 * b[k][j];
            if (twice >= d[j] || twice < -d[j]) {
                const Integer q = nearest_integer(b[k][j], d[j]);
                for (int i = 0; i <= active; ++i) {
                    mpz_submul(rows[k][i].get_mpz_t(), q.get_mpz_t(), rows[j][i].get_mpz_t());
                }
                for (int i = 0; i < j; ++i) {
                    mpz_submul(b[k][i].get_mpz_t(), q.get_mpz_t(), b[j][i].get_mpz_t());
                }
                b[k][j] -= q * d[j];
                sums[k] -= q * sums[j];
                ++reductions;
            }
        }
        const Integer &p = k == 1 ? one : d[k-2];
        const Integer &prev = d[k-1];
        const Integer &end = d[k];
        const Integer a = b[k][k-1];
        Integer numerator = p * end + a * a;
        if (delta_d * numerator >= delta_n * prev * prev) {
            ++k;
            continue;
        }
        std::swap(rows[k-1], rows[k]);
        sums[k-1].swap(sums[k]);
        for (int j = 0; j < k - 1; ++j) b[k-1][j].swap(b[k][j]);
        for (int i = k+1; i <= active; ++i) {
            const Integer old = b[i][k-1];
            b[i][k-1] = exact_quotient(p * b[i][k] + a * old, prev);
            b[i][k] = exact_quotient(end * old - a * b[i][k], prev);
        }
        d[k-1] = exact_quotient(numerator, prev);
        if (++swaps % 10000 == 0)
            std::cerr << "swaps " << swaps << ", active row " << k << '\n';
        k = std::max(k-1, 1);
    }
    std::cerr << "complete swaps " << swaps << ", reductions " << reductions << '\n';
    for (const auto &row : rows) {
        for (int i = 0; i < n; ++i) std::cout << (i ? " " : "") << row[i];
        std::cout << '\n';
    }
}
