// Numerical fixed-radius comparator. Reuse the public exact integer leaf collector.
#define main guarded_small_rank_main
#include "../fplll_ball.cpp"
#undef main

int main(int argc, char **argv) {
    try {
        check(argc == 2, "usage: native-plane-fplll CAP < basis");
        const auto start = std::chrono::steady_clock::now();
        const mpz_class cap(argv[1]);
        ZZ_mat<mpz_t> basis, empty;
        check(cap > 0 && (std::cin >> basis), "invalid cap or matrix");
        const int n = basis.get_rows();
        check(n > 0 && n <= FPLLL_MAX_ENUM_DIM && n <= basis.get_cols(), "unsupported rank");
        F::set_prec(1024);
        set_threads(1);
        set_external_enumerator(nullptr);
        MatGSO<Z,F> gso(basis, empty, empty, GSO_INT_GRAM);
        check(gso.update_gso(), "GSO failed");
        Collector results(basis, cap, mpz_class(1), 0, cap, true, start);
        F radius;
        // Relative 2^-28 slack protects the inclusive endpoint in practice.
        // This run makes no certified floating-point completeness claim.
        Q slack(cap, mpz_class(1) << 28);
        Q enlarged = Q(cap) + slack + Q(1,8);
        mpfr_set_q(radius.get_data(), enlarged.get_mpq_t(), MPFR_RNDU);
        std::cerr << "{\"event\":\"enumeration_start\"}\n" << std::flush;
        Enumeration<Z,F> search(gso, results);
        search.enumerate(0, n, radius, 0);
        std::cout << "{\"signed_count\":" << results.words.size()
                  << ",\"nodes\":" << search.get_nodes()
                  << ",\"leaf_callbacks\":" << results.callbacks << "}\n";
    } catch (const std::exception &err) {
        std::cerr << err.what() << '\n';
        return 2;
    }
}
