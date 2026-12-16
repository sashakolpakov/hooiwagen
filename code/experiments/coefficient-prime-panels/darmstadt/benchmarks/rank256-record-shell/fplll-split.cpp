// Stock fplll enumeration with the last coefficient fixed to fit its dimension limit.
#include <fplll/enum/enumerate.h>
#include <fplll/fplll.h>
#include <fplll/threadpool.h>
#include <gmpxx.h>
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

using namespace fplll;
using Integer = Z_NR<mpz_t>;
using Real = FP_NR<mpfr_t>;
using Word = std::vector<mpz_class>;

class PhysicalResults final : public Evaluator<Real> {
public:
    PhysicalResults(const ZZ_mat<mpz_t>& rows, long cap) : rows(rows), cap(cap) {}
    long tail = 0;
    size_t callbacks = 0;
    std::set<Word> words;

    void eval_sol(const std::vector<Real>& coefficients, const enumf&, enumf&) override {
        ++callbacks;
        Word word(rows.get_cols());
        for (int i = 0; i < rows.get_rows(); ++i) {
            long value = tail;
            if (i + 1 < rows.get_rows()) {
                const auto& entry = coefficients.at(i).get_data();
                if (!mpfr_integer_p(entry) || !mpfr_fits_slong_p(entry, MPFR_RNDN))
                    throw std::runtime_error("Nonintegral or oversized returned coefficient");
                value = mpfr_get_si(entry, MPFR_RNDN);
            }
            if (!value) continue;
            mpz_class coefficient(value);
            for (int j = 0; j < rows.get_cols(); ++j)
                mpz_addmul(word[j].get_mpz_t(), coefficient.get_mpz_t(), rows[i][j].get_data());
        }
        mpz_class norm = 0;
        for (const auto& v : word) norm += v*v;
        if (norm == 0 || norm > cap) return;
        words.insert(word);
        for (auto& v : word) v = -v;
        words.insert(word);
    }

    void eval_sub_sol(int, const std::vector<Real>&, const enumf&) override {
        throw std::runtime_error("Unexpected partial solution");
    }

private:
    const ZZ_mat<mpz_t>& rows;
    long cap;
};

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const long cap = std::stol(argv[1]);
    ZZ_mat<mpz_t> rows, transform, inverse;
    if (cap <= 0 || !(std::cin >> rows) || rows.get_rows() != 256 || rows.get_cols() != 256) return 2;
    const int head = rows.get_rows() - 1;
    Real::set_prec(1024);
    set_threads(1);
    set_external_enumerator(nullptr);
    MatGSO<Integer, Real> gso(rows, transform, inverse, GSO_INT_GRAM);
    if (!gso.update_gso()) return 3;
    Real pivot;
    gso.get_r(pivot, head, head);
    const double last_squared = pivot.get_d();
    if (!(last_squared > 0) || !std::isfinite(last_squared)) return 3;
    const double expanded = cap * (1.0 + std::ldexp(1.0, -28)) + 0.125;
    PhysicalResults result(rows, cap);
    std::vector<Real> center(head);
    uint64_t nodes = 0;
    int slices = 0;
    for (long tail = 0; tail * double(tail) * last_squared <= expanded; ++tail) {
        ++slices;
        result.tail = tail;
        Real radius;
        radius = expanded - tail * double(tail) * last_squared;
        Enumeration<Integer, Real> search(gso, result);
        if (!tail) {
            search.enumerate(0, head, radius, 0);
        } else {
            for (int i = 0; i < head; ++i) {
                Real mu;
                gso.get_mu(mu, head, i);
                center[i] = -tail * mu.get_d();
            }
            // Include the zero head explicitly for an inhomogeneous slice.
            enumf unused = 0;
            std::vector<Real> zero(head);
            for (auto& coefficient : zero) coefficient = 0.0;
            result.eval_sol(zero, unused, unused);
            search.enumerate(0, head, radius, 0, center);
        }
        nodes += search.get_nodes();
    }
    for (const auto& word : result.words) {
        for (const auto& x : word) std::cout << x << ' ';
        std::cout << '\n';
    }
    std::cout << "{\"nodes\":" << nodes << ",\"signed_count\":" << result.words.size()
              << ",\"callbacks\":" << result.callbacks << ",\"slices\":" << slices << "}\n";
}
