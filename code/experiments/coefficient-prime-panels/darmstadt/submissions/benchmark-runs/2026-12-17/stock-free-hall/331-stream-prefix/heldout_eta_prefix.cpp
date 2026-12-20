// Integer representation of the recurrences in deterministic_gram_lll.py.
// D[j] is the j-th leading Gram determinant; B[i][j] = D[j] * mu[i][j].
#include <algorithm>
#include <gmpxx.h>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <set>
#include <stdexcept>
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

static void prefix_checkpoint(const Matrix &rows, int prefix,
                              const std::filesystem::path &directory,
                              const std::chrono::steady_clock::time_point began) {
    const auto output=directory/("prefix-"+std::to_string(prefix)+".basis");
    const auto temporary=directory/("prefix-"+std::to_string(prefix)+".basis.tmp");
    std::ofstream stream(temporary);
    if (!stream) throw std::runtime_error("cannot open checkpoint");
    for (int i=0;i<prefix;++i) {
        for (int j=0;j<prefix;++j) stream<<(j?" ":"")<<rows[i][j];
        stream<<"\n";
    }
    stream.close();
    if (!stream) throw std::runtime_error("cannot save checkpoint");
    std::filesystem::rename(temporary,output);
    const auto duration=std::chrono::steady_clock::now()-began;
    std::cerr<<"prefix "<<prefix<<" CPU "<<static_cast<double>(std::clock())/CLOCKS_PER_SEC
             <<" elapsed "<<std::chrono::duration<double>(duration).count()<<"\n";
}

int main(int argc,char **argv) {
    const auto began=std::chrono::steady_clock::now();
    int n, delta_n, delta_d;
    if (!(std::cin >> n >> delta_n >> delta_d) || n < 2 || delta_d <= 0 ||
        4 * delta_n <= delta_d || delta_n >= delta_d) {
        return 2;
    }
    std::filesystem::path directory;
    std::set<int> requested;
    if (argc>1) {
        directory=argv[1];
        if (!std::filesystem::is_directory(directory)) return 2;
        for (int i=2;i<argc;++i) {
            const int size=std::stoi(argv[i]);
            if (size<2 || size>n || !requested.insert(size).second) return 2;
        }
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
    std::vector<Integer> d(n, first[0] * first[0]);
    // The first-coordinate functional follows the same fraction-free recurrences
    // as projections of any later row.
    std::vector<Integer> first_functional(n);
    first_functional[0] = first[0];
    const Integer one(1);
    long swaps = 0, reductions = 0;
    int k = 1;
    int active = 0;
    while (k < n) {
        if (k > active) {
            if (requested.count(k)) prefix_checkpoint(rows,k,directory,began);
            // Earlier rows fill the exact first k physical coordinates.
            // The residual of the new canonical row is e_k, orthogonal to e_0.
            // All its previous Gram coefficients come from its first coordinate.
            for (int j = 0; j < k; ++j) b[k][j] = first[k] * first_functional[j];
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
        for (int j = 0; j < k - 1; ++j) b[k-1][j].swap(b[k][j]);
        for (int i = k+1; i <= active; ++i) {
            const Integer old = b[i][k-1];
            b[i][k-1] = exact_quotient(p * b[i][k] + a * old, prev);
            b[i][k] = exact_quotient(end * old - a * b[i][k], prev);
        }
        const Integer old_functional = first_functional[k-1];
        first_functional[k-1] = exact_quotient(p * first_functional[k] + a * old_functional, prev);
        first_functional[k] = exact_quotient(end * old_functional - a * first_functional[k], prev);
        d[k-1] = exact_quotient(numerator, prev);
        if (++swaps % 10000 == 0)
            std::cerr << "swaps " << swaps << ", active row " << k << '\n';
        k = std::max(k-1, 1);
    }
    if (requested.count(n)) prefix_checkpoint(rows,n,directory,began);
    std::cerr << "complete swaps " << swaps << ", reductions " << reductions << '\n';
    for (const auto &row : rows) {
        for (int i = 0; i < n; ++i) std::cout << (i ? " " : "") << row[i];
        std::cout << '\n';
    }
}
