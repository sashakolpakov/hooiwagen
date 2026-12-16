#include <fplll/fplll.h>
#include <ctime>
#include <iomanip>
#include <iostream>

using namespace fplll;

int main() {
    using Z = Z_NR<mpz_t>;
    using F = FP_NR<mpfr_t>;
    ZZ_mat<mpz_t> basis, unused, unused_inverse;
    long cap;
    if (!(std::cin >> basis >> cap) || basis.get_rows() != basis.get_cols() || cap < 1) return 2;
    int n = basis.get_rows();
    double rho;
    int prec = std::max(53, gso_min_prec(rho, n, LLL_DEF_DELTA, LLL_DEF_ETA) + 10);
    F::set_prec(prec);
    MatGSO<Z,F> gso(basis, unused, unused_inverse, GSO_INT_GRAM);
    if (!gso.update_gso()) return 3;
    ExactErrorBoundedEvaluator evaluator(n, gso, EVALMODE_PRINT);
    evaluator.int_max_dist = cap;
    evaluator.init_delta_def(prec, rho, true);
    F bound, error;
    bound.set_z(evaluator.int_max_dist, GMP_RNDU);
    if (!evaluator.get_max_error_aux(bound, true, error)) return 4;
    bound.add(bound, error, GMP_RNDU);
    std::cerr << std::setprecision(17) << "prec " << prec << " inflate " << error.get_d(GMP_RNDU) << std::endl;
    Enumeration<Z,F> engine(gso,evaluator);
    auto start = std::clock();
    engine.enumerate(0,n,bound,0);
    std::cerr << "nodes " << engine.get_nodes() << " enumeration_cpu "
              << double(std::clock()-start)/CLOCKS_PER_SEC << std::endl;
}
