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
using F = mpf_class;
using Rows = std::vector<std::vector<Z>>;
constexpr unsigned row_bit_limit=4096;

static F to_float(const Z &x) {
    F result(0, 128);
    mpf_set_z(result.get_mpf_t(), x.get_mpz_t());
    return result;
}

struct Reducer {
    Rows rows;
    int n, metric;
    bool deep;
    long limit, swaps=0, reductions=0;
    F delta;
    std::vector<F> square;
    std::vector<std::vector<F>> mu;
    const int precision = 128;

    F fresh() const { return F(0, precision); }

    void project() {
        const int d = n + (metric != 0);
        std::vector<std::vector<F>> ortho(n, std::vector<F>(d, fresh()));
        for (int i = 0; i < n; ++i) {
            auto &v = ortho[i];
            F sum = fresh();
            for (int j = 0; j < n; ++j) {
                v[j] = to_float(rows[i][j]);
                if (metric == 2 && j % 2) v[j] = -v[j];
                sum += v[j];
            }
            if (metric) for (F &x : v) x -= sum / d;
            std::fill(mu[i].begin(), mu[i].end(), F(0, precision));
            for (int pass = 0; pass < 2; ++pass) for (int j = 0; j < i; ++j) {
                const auto &w = ortho[j];
                F dot = fresh();
                for (int k = 0; k < d; ++k) dot += v[k] * w[k];
                const F coeff = dot / square[j];
                mu[i][j] += coeff;
                for (int k = 0; k < d; ++k) v[k] -= coeff * w[k];
            }
            square[i] = fresh();
            for (F x : v) square[i] += x * x;
            if (!(square[i] > 0))
                throw std::runtime_error("invalid Gram--Schmidt pivot");
        }
    }

    void project_precise() {
        const int dimension = n + (metric != 0);
        std::vector<F> pivots(n, fresh());
        std::vector<std::vector<F>> orthogonal(n, std::vector<F>(dimension, fresh()));
        F sum = fresh(), product = fresh(), dot = fresh(), coefficient = fresh();
        for (int i = 0; i < n; ++i) {
            auto &row = orthogonal[i];
            sum = fresh();
            for (int j = 0; j < n; ++j) {
                row[j] = to_float(rows[i][j]);
                if (metric == 2 && j % 2) row[j] = -row[j];
                if (metric) sum += row[j];
            }
            if (metric) {
                sum /= dimension;
                for (auto &entry : row) entry -= sum;
            }
            std::fill(mu[i].begin(), mu[i].end(), F(0, precision));
            for (int pass = 0; pass < 2; ++pass) for (int j = 0; j < i; ++j) {
                const auto &previous = orthogonal[j];
                dot = fresh();
                for (int k = 0; k < dimension; ++k) {
                    product = row[k] * previous[k];
                    dot += product;
                }
                coefficient = dot / pivots[j];
                mu[i][j] += coefficient;
                for (int k = 0; k < dimension; ++k) {
                    product = coefficient * previous[k];
                    row[k] -= product;
                }
            }
            for (const auto &entry : row) {
                product = entry * entry;
                pivots[i] += product;
            }
            square[i] = pivots[i];
            if (!(square[i] > 0))
                throw std::runtime_error("invalid pivot after wider projection");
        }
    }

    std::vector<Z> scratch;
    int projection_recoveries = 0;
    unsigned peak_row_bits = 0;
    long wide_updates = 0;

    bool try_size_reduce(int i, int j) {
        F rounded_val = mu[i][j] + F(0.5, precision);
        Z rounded_z;
        mpz_set_f(rounded_z.get_mpz_t(), rounded_val.get_mpf_t());
        if (rounded_z == 0) return true;
        if (mpz_sizeinbase(rounded_z.get_mpz_t(), 2) > row_bit_limit) return false;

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
        F rounded_f = to_float(rounded_z);
        for (int k = 0; k < j; ++k) mu[i][k] -= rounded_f * mu[j][k];
        mu[i][j] -= rounded_f;
        ++reductions;
        return true;
    }

    void reduce_size(int i, int j) {
        if (try_size_reduce(i, j)) return;
        if (++projection_recoveries > 12)
            throw std::runtime_error("projection refresh allowance exhausted");
        std::cerr << "projection_refresh " << projection_recoveries << " row " << i << " column " << j << '\n';
        project_precise();
        if (!try_size_reduce(i, j))
            throw std::runtime_error("basis coefficient exceeded limit after wider projection refresh");
    }

    void swap_adjacent(int i) {
        const int j = i - 1;
        const F a = mu[i][j], previous = square[j], current = square[i];
        const F replacement = current + a * a * previous;
        if (!(replacement > 0))
            throw std::runtime_error("invalid adjacent-swap pivot");
        const F t = a * previous / replacement;
        std::swap(rows[i], rows[j]);
        for (int k = 0; k < j; ++k) std::swap(mu[i][k], mu[j][k]);
        for (int k = i + 1; k < n; ++k) {
            const F old_i = mu[k][i];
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
            F projection = square[i];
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
        Reducer reducer{std::move(basis), n, metric, deep != 0, limit, 0, 0, F(a, 128) / b,
                        std::vector<F>(n, F(0, 128)), std::vector<std::vector<F>>(n, std::vector<F>(n, F(0, 128)))};
        reducer.delta = F(a, 128) / b;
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
