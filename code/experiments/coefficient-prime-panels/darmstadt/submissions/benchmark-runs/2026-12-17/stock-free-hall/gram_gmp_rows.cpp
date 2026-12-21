// Floating projections propose exact integral row operations. The caller
// independently verifies the lattice and the signed word.
#include <algorithm>
#include <gmpxx.h>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Z = mpz_class;
using Rows = std::vector<std::vector<Z>>;
constexpr unsigned row_bit_limit=4096;

struct Reducer {
    Rows rows;
    int n, metric;
    bool deep;
    long limit, swaps=0, reductions=0;
    int precision;
    // Floating point state as mpf_class with adaptive precision
    std::vector<mpf_class> square;
    std::vector<std::vector<mpf_class>> mu;
    mpf_class delta;

    mpf_class fresh() const { return mpf_class(0, precision); }

    void compute_precision() {
        int max_bits = 1;
        for (const auto &row : rows) for (int j = 0; j < n; ++j) {
            int b = mpz_sizeinbase(row[j].get_mpz_t(), 2);
            if (b > max_bits) max_bits = b;
        }
        precision = std::max(128, max_bits + 128);
    }

    void project() {
        compute_precision();
        const int d = n + (metric != 0);
        std::vector<std::vector<mpf_class>> ortho(n, std::vector<mpf_class>(d, fresh()));
        square.assign(n, fresh());
        mu.assign(n, std::vector<mpf_class>(n, fresh()));
        for (int i = 0; i < n; ++i) {
            auto &v = ortho[i];
            mpf_class sum = fresh();
            for (int j = 0; j < n; ++j) {
                mpf_set_z(v[j].get_mpf_t(), rows[i][j].get_mpz_t());
                if (metric == 2 && j % 2) v[j] = -v[j];
                sum += v[j];
            }
            if (metric) for (mpf_class &x : v) x -= sum / d;
            std::fill(mu[i].begin(), mu[i].end(), mpf_class(0, precision));
            for (int pass = 0; pass < 2; ++pass) for (int j = 0; j < i; ++j) {
                const auto &w = ortho[j];
                mpf_class dot = fresh();
                for (int k = 0; k < d; ++k) dot += v[k] * w[k];
                const mpf_class coeff = dot / square[j];
                mu[i][j] += coeff;
                for (int k = 0; k < d; ++k) v[k] -= coeff * w[k];
            }
            square[i] = fresh();
            for (mpf_class x : v) square[i] += x * x;
            if (!(square[i] > 0))
                throw std::runtime_error("invalid Gram--Schmidt pivot");
        }
    }

    void project_precise() { project(); } // same, already adaptive

    std::vector<Z> scratch;
    int projection_recoveries = 0;
    unsigned peak_row_bits = 0;
    long wide_updates = 0;

    bool try_size_reduce(int i, int j) {
        // Convert mu[i][j] to nearest integer
        mpf_class rounded_val = mu[i][j] + mpf_class(0.5, precision);
        Z rounded_z;
        mpz_set_f(rounded_z.get_mpz_t(), rounded_val.get_mpf_t());
        if (rounded_z == 0) return true;
        if (mpz_sizeinbase(rounded_z.get_mpz_t(), 2) > 63) return false; // long double precision limit for factor

        const Z factor = rounded_z;
        scratch.resize(n);
        unsigned update_bits = 0;
        for (int k = 0; k < n; ++k) {
            scratch[k] = rows[i][k];
            Z product;
            mpz_mul(product.get_mpz_t(), factor.get_mpz_t(), rows[j][k].get_mpz_t());
            mpz_sub(scratch[k].get_mpz_t(), scratch[k].get_mpz_t(), product.get_mpz_t());
            const auto bits = mpz_sizeinbase(scratch[k].get_mpz_t(), 2);
            if (bits > row_bit_limit) return false;
            update_bits = std::max(update_bits, static_cast<unsigned>(bits));
        }
        peak_row_bits = std::max(peak_row_bits, update_bits);
        wide_updates += update_bits > 127;
        rows[i].swap(scratch);
        mpf_class rounded_f(0, precision);
        mpf_set_z(rounded_f.get_mpf_t(), rounded_z.get_mpz_t());
        for (int k = 0; k < j; ++k) mu[i][k] -= rounded_f * mu[j][k];
        mu[i][j] -= rounded_f;
        ++reductions;
        return true;
    }

    void reduce_size(int i, int j) {
        if (try_size_reduce(i, j)) return;
        if (++projection_recoveries > 12)
            throw std::runtime_error("projection refresh allowance exhausted");
        std::cerr << "projection_refresh " << projection_recoveries << " row " << i << " column " << j << "\n";
        project();
        if (!try_size_reduce(i, j))
            throw std::runtime_error("basis coefficient exceeded limit after projection refresh");
    }

    void swap_adjacent(int i) {
        const int j = i - 1;
        const mpf_class a = mu[i][j], previous = square[j], current = square[i];
        const mpf_class replacement = current + a * a * previous;
        if (!(replacement > 0))
            throw std::runtime_error("invalid adjacent-swap pivot");
        const mpf_class t = a * previous / replacement;
        std::swap(rows[i], rows[j]);
        for (int k = 0; k < j; ++k) std::swap(mu[i][k], mu[j][k]);
        for (int k = i + 1; k < n; ++k) {
            const mpf_class old_i = mu[k][i];
            mu[k][i] = mu[k][j] - a * old_i;
            mu[k][j] = old_i + t * mu[k][i];
        }
        square[j] = replacement;
        square[i] = previous * current / replacement;
        mu[i][j] = t;
        ++swaps;
    }

    Rows run() {
        project();
        int i = 1;
        long reset = 2048;
        while (i < n && swaps < limit) {
            for (int j = i - 1; j >= 0; --j) reduce_size(i, j);
            int dest = i;
            mpf_class projection = square[i];
            const int left = deep ? std::max(0, i - 24) : i - 1;
            for (int j = i - 1; j >= left; --j) {
                projection += mu[i][j] * mu[i][j] * square[j];
                if (projection < delta * square[j]) dest = j;
            }
            if (dest == i) { ++i; continue; }
            for (int j = i; j > dest; --j) swap_adjacent(j);
            if (swaps >= reset) { project(); reset = swaps + 2048; }
            i = std::max(1, dest);
        }
        std::cerr << (i == n ? "complete" : "guarded") << " swaps " << swaps
                  << ", reductions " << reductions << ", peak row bits " << peak_row_bits
                  << ", updates above 127 magnitude bits " << wide_updates << '\n';
        return rows;
    }
};

int main() {
    try {
        int n, a, b, metric, deep;
        long limit;
        if (!(std::cin >> n >> a >> b >> metric >> deep >> limit) || n < 2 || b <= 0 ||
            4LL * a <= b || a >= b || metric < 0 || metric > 2 || (deep != 0 && deep != 1) || limit < 1)
            return 2;
        Rows basis(n, std::vector<Z>(n));
        for (auto &row : basis) for (Z &x : row)
            if (!(std::cin >> x) || mpz_sizeinbase(x.get_mpz_t(), 2) > row_bit_limit) return 2;
        Reducer reducer;
        reducer.rows = std::move(basis);
        reducer.n = n;
        reducer.metric = metric;
        reducer.deep = deep != 0;
        reducer.limit = limit;
        reducer.delta = mpf_class(a, 128) / b;
        reducer.square.resize(n);
        reducer.mu.resize(n, std::vector<mpf_class>(n, mpf_class(0, 128)));
        reducer.compute_precision();
        reducer.square.assign(n, mpf_class(0, reducer.precision));
        reducer.mu.assign(n, std::vector<mpf_class>(n, mpf_class(0, reducer.precision)));
        for (const auto &row : reducer.run()) {
            for (int j = 0; j < n; ++j) std::cout << (j ? " " : "") << row[j];
            std::cout << '\n';
        }
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
