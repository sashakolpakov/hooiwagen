// The original Hooiwagen quartic Gram policy with GMP transform digits.
// The descriptor and numerical quotient and swap policy are unchanged.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Complex = std::complex<double>;
using Integer = std::array<int64_t, 4>;
using WideInteger = std::array<mpz_class, 4>;
using WideRow = std::vector<WideInteger>;
using Embeddings = std::array<Complex, 2>;
using Pivots = std::array<double, 2>;
using Clock = std::chrono::steady_clock;

static const double h = std::sqrt(0.5);

Embeddings embed(const Integer &v) {
    const double a = v[0], b = v[1], c = v[2], d = v[3];
    return {Complex(a + h*(b-d), c + h*(b+d)),
            Complex(a - h*(b-d), -c + h*(b+d))};
}

Integer nearest(const Embeddings &value) {
    const auto [u, v] = value;
    const std::array<double, 4> coefficients = {
        0.5*(u.real()+v.real()),
        0.5*h*(u.real()-v.real()+u.imag()+v.imag()),
        0.5*(u.imag()-v.imag()),
        0.5*h*(v.real()-u.real()+u.imag()+v.imag())
    };
    Integer answer;
    for (int i = 0; i < 4; ++i) {
        if (!std::isfinite(coefficients[i]) || std::abs(coefficients[i]) > 1e17)
            throw std::runtime_error("quartic quotient floating range");
        answer[i] = std::llround(coefficients[i]);
    }
    return answer;
}

void subtract_product(WideInteger &dest, const WideInteger &source, const Integer &multiplier) {
    static_assert(std::numeric_limits<unsigned long>::digits >= 63);
    for (int i = 0; i < 4; ++i) {
        if (!mpz_sgn(source[i].get_mpz_t())) continue;
        for (int j = 0; j < 4; ++j) {
            const int64_t coefficient = multiplier[j];
            if (!coefficient) continue;
            const auto magnitude = static_cast<unsigned long>(coefficient < 0 ? -coefficient : coefficient);
            const bool wrap = i+j >= 4;
            auto target = dest[(i+j)%4].get_mpz_t();
            if (wrap == (coefficient > 0)) mpz_addmul_ui(target, source[i].get_mpz_t(), magnitude);
            else mpz_submul_ui(target, source[i].get_mpz_t(), magnitude);
        }
    }
}

void print_row(std::ostream &stream, const char* tag, const WideRow &row) {
    stream << tag;
    for (const auto &entry : row)
        for (const auto &digit : entry) stream << ' ' << digit;
    stream << '\n';
}

int main(int argc, char **argv) {
    const long step_limit = argc > 1 ? std::stol(argv[1]) : 0;
    std::ios::sync_with_stdio(false);
    if (argc != 3) return 3;
    std::ofstream operations(argv[2]);
    if (!operations) return 3;
    size_t traced_shears = 0, traced_swaps = 0;
    int n, seconds;
    double delta;
    if (!(std::cin >> n >> seconds >> delta) || n < 1 || n > 1024 ||
        seconds < 1 || !(delta > 0 && delta < 1)) return 2;
    std::vector<Pivots> g(n);
    std::vector<std::vector<Embeddings>> m(n, std::vector<Embeddings>(n));
    std::vector<WideRow> exact(n, WideRow(n));
    for (auto &p : g) std::cin >> p[0] >> p[1];
    for (int i = 0; i < n; ++i) {
        exact[i][i][0] = 1;
        for (int j = 0; j < i; ++j) {
            double ar, ai, br, bi;
            std::cin >> ar >> ai >> br >> bi;
            m[i][j] = {Complex(ar, ai), Complex(br, bi)};
        }
    }
    if (!std::cin) return 2;
    operations << "quartic-ops-v1 " << n << '\n';
    int k = 1, high = 0;
    long steps = 0, swaps = 0;
    const char *reason = "wall limit";
    auto start = Clock::now();
    auto row = [&](int i, const char *tag) { print_row(std::cout,tag,exact[i]); };
    double best = g[0][0] + g[0][1];
    row(0, "word");
    const Integer zero = {};
    const double threshold = 2 * std::log(delta);
    const mpz_class old_limit = mpz_class(1) << 58;
    WideRow scratch(n);
    bool recorded_wide_update = false;
    try {
        while (k < n) {
            high = std::max(k, high);
            if (step_limit && steps >= step_limit) { reason = "refresh"; break; }
            if ((++steps % 32) == 0 && Clock::now() - start >= std::chrono::seconds(seconds))
                break;
            for (int j = k-1; j >= 0; --j) {
                Integer coefficient;
                try { coefficient = nearest(m[k][j]); }
                catch (const std::runtime_error &) {
                    std::cerr << "quotient guard row " << k << " column " << j
                              << " embeddings " << m[k][j][0] << " " << m[k][j][1] << '\n';
                    throw;
                }
                if (coefficient == zero) continue;
                int wide_column=-1, wide_digit=-1;
                for (int t = 0; t <= high; ++t) {
                    scratch[t] = exact[k][t];
                    subtract_product(scratch[t], exact[j][t], coefficient);
                    if (!recorded_wide_update && wide_column<0) {
                        for (int d = 0; d < 4; ++d) {
                            if (mpz_cmpabs(scratch[t][d].get_mpz_t(),old_limit.get_mpz_t())>=0) {
                                wide_column=t;
                                wide_digit=d;
                                break;
                            }
                        }
                    }
                }
                if (wide_column>=0) {
                    std::cerr << "wide_guard " << steps << ' ' << k << ' ' << j << ' '
                              << wide_column << ' ' << wide_digit << '\n';
                    std::cerr << "wide_multiplier";
                    for (const auto v : coefficient) std::cerr << ' ' << v;
                    std::cerr << '\n';
                    print_row(std::cerr,"wide_before",exact[k]);
                    print_row(std::cerr,"wide_source",exact[j]);
                    for (int t=high+1;t<n;++t) scratch[t]=exact[k][t];
                    print_row(std::cerr,"wide_image",scratch);
                    recorded_wide_update=true;
                }
                const auto q = embed(coefficient);
                for (int e = 0; e < 2; ++e) {
                    for (int t = 0; t < j; ++t) m[k][t][e] -= q[e] * m[j][t][e];
                    m[k][j][e] -= q[e];
                }
                std::copy_n(scratch.begin(), high+1, exact[k].begin());
                operations << "s " << k << ' ' << j;
                for (const auto c : coefficient) operations << ' ' << c;
                operations << '\n';
                ++traced_shears;
                if (wide_column>=0) std::cerr << "wide_committed " << steps << ' ' << k << ' ' << j << '\n';
            }
            Pivots new_g;
            double log_gain = 0;
            for (int e = 0; e < 2; ++e) {
                const double older = g[k-1][e];
                new_g[e] = g[k][e] + std::norm(m[k][k-1][e]) * older;
                if (!(older > 0 && new_g[e] > 0) || !std::isfinite(new_g[e]))
                    throw std::runtime_error("quartic Gram range");
                log_gain += std::log(new_g[e]) - std::log(older);
            }
            if (log_gain >= threshold) { ++k; continue; }
            ++swaps;
            for (int e = 0; e < 2; ++e) {
                const auto z = m[k][k-1][e];
                const double factor = g[k-1][e] / new_g[e];
                const auto next = std::conj(z) * factor;
                for (int j = 0; j < k-1; ++j) std::swap(m[k][j][e], m[k-1][j][e]);
                for (int i = k+1; i < n; ++i) {
                    const auto a = m[i][k-1][e], b = m[i][k][e], residual = a-z*b;
                    m[i][k][e] = residual;
                    m[i][k-1][e] = b+next*residual;
                }
                m[k][k-1][e] = next;
                g[k][e] *= factor;
                g[k-1][e] = new_g[e];
            }
            std::swap(exact[k], exact[k-1]);
            operations << "p " << k << ' ' << k-1 << '\n';
            ++traced_swaps;
            if (k == 1 && g[0][0] + g[0][1] < 0.96*best) {
                best = g[0][0] + g[0][1];
                row(0, "word");
            }
            k = std::max(1, k-1);
        }
    } catch (const std::runtime_error &error) {
        std::cerr << error.what() << '\n';
        reason = "arithmetic refresh";
    }
    std::vector<std::pair<double, int>> priced;
    for (int i = 0; i < n; ++i) {
        double price = g[i][0] + g[i][1];
        for (int j = 0; j < i; ++j)
            for (int e = 0; e < 2; ++e) price += std::norm(m[i][j][e])*g[j][e];
        if (std::isfinite(price)) priced.emplace_back(price, i);
    }
    std::sort(priced.begin(), priced.end());
    for (size_t i = 0; i < std::min<size_t>(16, priced.size()); ++i)
        row(priced[i].second, "word");
    for (int i = 0; i < n; ++i) row(i, "matrix");
    std::cerr << (k == n ? "complete" : reason) << " steps " << steps
              << " swaps " << swaps << " prefix " << high+1 << '/' << n << '\n';
    operations << "done " << traced_shears << ' ' << traced_swaps << '\n';
    operations.flush();
    if (!operations || traced_swaps != static_cast<size_t>(swaps)) return 3;
}
