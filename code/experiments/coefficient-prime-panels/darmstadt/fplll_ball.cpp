// Enumerate a complete closed ball in a supplied integer row basis, with fplll 5.5.0.
// Usage: fplll-ball CAP < basis.fplll. Both signs are returned and zero is excluded.
#include <fplll/fplll.h>
#include <fplll/enum/enumerate.h>
#include <fplll/threadpool.h>
#include <gmpxx.h>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace fplll;
using Z = Z_NR<mpz_t>;
using F = FP_NR<mpfr_t>;
using Q = mpq_class;
using Word = std::vector<mpz_class>;
using QMatrix = std::vector<std::vector<Q>>;

static void check(bool ok, const char *message) {
    if (!ok) throw std::runtime_error(message);
}

// Recompute the LDL decomposition in Q; no reducedness or floating GSO
// accuracy assumption is needed. Bound errors of the DOUBLE triangular
// search on every suffix belonging to a true through-cap vector.
static Q error_bound(const ZZ_mat<mpz_t>& b, MatGSO<Z,F>& gso, const mpz_class& cap) {
    const int n = b.get_rows();
    QMatrix l(n, std::vector<Q>(n)), inv(n, std::vector<Q>(n));
    std::vector<Q> diag(n);
    Q rmax(0), mumax(0), er(0), emu(0);
    Q scale_limit(mpz_class(1) << 100);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            mpz_class dot(0);
            for (int h = 0; h < b.get_cols(); ++h)
                mpz_addmul(dot.get_mpz_t(), b[i][h].get_data(), b[j][h].get_data());
            Q v(dot);
            for (int h = 0; h < j; ++h) v -= l[i][h]*diag[h]*l[j][h];
            F approx;
            if (i == j) {
                diag[i] = v; l[i][i] = 1; inv[i][i] = 1;
                gso.get_r(approx, i, i);
                check(v >= 1/scale_limit && v <= scale_limit,"unsupported diagonal range");
                const double f = approx.get_d();
                check(std::isnormal(f) && f > 0 && f < 2*std::ldexp(1.,100),"GSO diagonal range");
                er = std::max(er,Q(abs(Q(f)-v))); rmax = std::max(rmax,v);
            } else {
                l[i][j] = v/diag[j];
                gso.get_mu(approx, i, j);
                const double f = approx.get_d();
                check(std::isfinite(f),"nonfinite GSO coefficient");
                emu = std::max(emu,Q(abs(Q(f)-l[i][j])));
                mumax = std::max(mumax,std::max(Q(abs(l[i][j])),Q(std::fabs(f))));
            }
        }
        for (int j = 0; j < i; ++j)
            for (int h = j; h < i; ++h) inv[i][j] -= l[i][h]*inv[h][j];
    }
    // ||b_i^dual||^2 = (G^-1)_ii for G = L D L^T.
    mpz_class xbound(0);
    for (int i = 0; i < n; ++i) {
        Q s(0);
        for (int h = i; h < n; ++h) s += inv[h][i]*inv[h][i]/diag[h];
        Q sq = cap*s;
        mpz_class floor = sq.get_num()/sq.get_den(), root;
        mpz_sqrt(root.get_mpz_t(),floor.get_mpz_t());
        xbound = std::max(xbound,root);
    }
    // All true coefficients satisfy |z_i| <= xbound. A bounds the absolute
    // sum of a center's products plus its integer coordinate (and is >=1).
    const Q a = 1+xbound*(1+n*mumax);
    check(a < (mpz_class(1)<<46),"coordinate/center range exceeds binary64 exact integer guard");
    const Q eps = Q(8*n+32)/(mpz_class(1)<<52);
    const Q dy = n*xbound*emu + eps*a;
    const Q inflated = a+dy;
    // Dot products of <= n terms and subtraction have error <= eps*A;
    // exact-to-stored mu errors add <= n*xbound*emu. Squaring, scaling and
    // adding <= n partial costs has the analogous relative allowance eps.
    // The slack in eps covers binary64 subnormal absolute errors under the
    // diagonal/coordinate guards, even after the common power-of-two rescale.
    check(dy <= 1,"GSO coefficient discrepancy exceeds adapter range");
    return n*(er*a*a + (rmax+er+1)*dy*(2*a+dy) + eps*(rmax+er+1)*inflated*inflated);
}

class Collector final : public Evaluator<F> {
public:
    const ZZ_mat<mpz_t>& basis;
    const mpz_class cap;
    const mpz_class projection_scale, original_cap;
    const int projection_dim;
    std::set<Word> words;
    size_t auxiliary_half_count = 0;
    size_t callbacks = 0;
    bool progress = false;
    std::chrono::steady_clock::time_point start;
    Collector(const ZZ_mat<mpz_t>& b, const mpz_class& r, const mpz_class& scale, int dim, const mpz_class& original, bool emit_progress, std::chrono::steady_clock::time_point started)
        : basis(b), cap(r), projection_scale(scale), original_cap(original), projection_dim(dim), progress(emit_progress), start(started) {}
    void eval_sol(const std::vector<F>& x, const enumf&, enumf&) override {
        ++callbacks;
        Word w(basis.get_cols());
        for (int i=0; i < basis.get_rows(); ++i) {
            check(mpfr_integer_p(x[i].get_data()),"nonintegral coefficient");
            mpz_class z; mpfr_get_z(z.get_mpz_t(),x[i].get_data(),MPFR_RNDN);
            for (int j=0; j < basis.get_cols(); ++j)
                mpz_addmul(w[j].get_mpz_t(),z.get_mpz_t(),basis[i][j].get_data());
        }
        mpz_class grade(0); for (const auto& z : w) grade += z*z;
        if (grade > cap) return;
        ++auxiliary_half_count;
        if (projection_dim) {
            w.resize(projection_dim); grade=0;
            for (auto& coord : w) {
                check(mpz_divisible_p(coord.get_mpz_t(),projection_scale.get_mpz_t()),"projection not integral");
                coord/=projection_scale; grade+=coord*coord;
            }
            if (grade>original_cap) return;
        }
        check(grade>0 && words.insert(w).second,"zero or duplicate enumeration");
        for (auto& z : w) z = -z;
        check(words.insert(w).second,"duplicate sign pair");
        if (progress) {
            const auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now()-start).count();
            std::cerr<<"{\"event\":\"pair\",\"elapsed_ms\":"<<elapsed<<",\"half_count\":"<<words.size()/2<<",\"signed_count\":"<<words.size()<<",\"squared_norm\":"<<grade<<",\"vector\":[";
            for (size_t j=0;j<w.size();++j) std::cerr<<(j?",":"")<<w[j];
            std::cerr<<"]}\n"<<std::flush;
        }
    }
    void eval_sub_sol(int,const std::vector<F>&,const enumf&) override {
        throw std::runtime_error("unexpected subsolution");
    }
};

int main(int argc, char **argv) {
  try {
    const auto start = std::chrono::steady_clock::now();
    check(argc==2 || (argc==6 && std::string(argv[2])=="--project"),"usage: fplll-ball CAP [--project SCALE DIM ORIGINAL_CAP] < basis");
    const mpz_class cap(argv[1]);
    check(cap>=0 && cap<(mpz_class(1)<<95),"unsupported cap");
    ZZ_mat<mpz_t> b, empty;
    check(bool(std::cin>>b),"invalid fplll matrix");
    const int n=b.get_rows();
    check(n>=1 && n<=128 && b.get_cols()>=n,"unsupported basis dimensions");
    const int prec=std::max(256,4*n);
    F::set_prec(prec);
    MatGSO<Z,F> gso(b, empty, empty, GSO_INT_GRAM);
    check(gso.update_gso(),"GSO failed");
    const Q err=error_bound(b,gso,cap);
    Q radius=cap+err+Q(1,8); // strict slack for inclusive endpoint
    F bound; mpfr_set_q(bound.get_data(),radius.get_mpq_t(),MPFR_RNDU);
    const int project_dim = argc==6 ? std::stoi(argv[4]) : 0;
    const mpz_class project_scale(argc==6 ? argv[3] : "1"), orig_cap(argc==6 ? argv[5] : argv[1]);
    check(argc==2 || (project_dim>0 && project_dim<=b.get_cols() && project_scale>0 && orig_cap>=0),"invalid projection");
    const char* progress_env=std::getenv("FPLLL_PROGRESS");
    const bool progress=progress_env && std::string(progress_env)=="1";
    const char* backend_env=std::getenv("FPLLL_BACKEND");
    const std::string backend=backend_env ? backend_env : "native";
    check(backend=="native" || backend=="default","FPLLL_BACKEND must be native or default");
    if (backend=="native") set_external_enumerator(nullptr);
    const bool configured_external=get_external_enumerator()!=nullptr;
    check(backend!="native" || !configured_external,"requires native fplll enumeration");
    set_threads(1);
    Collector results(b,cap,project_scale,project_dim,orig_cap,progress,start);
    Enumeration<Z,F> search(gso,results);
    search.enumerate(0,n,bound,0);  // unpruned, fixed radius, no early termination
    auto levels=search.get_nodes_array();
    mpz_class nodes(0); for (int i=0;i<n;++i) nodes+=static_cast<unsigned long>(levels[i]);
    std::cout<<"{\"backend_setting\":\""<<backend<<"\",\"external_configured\":"<<(configured_external?"true":"false")<<",\"fplll_threads\":"<<get_threads()<<",\"nodes\":"<<nodes<<",\"nodes_by_level\":[";
    for(int i=0;i<n;++i) std::cout<<(i?",":"")<<levels[i];
    std::cout<<"],\"half_count\":"<<results.words.size()/2<<",\"signed_count\":"<<results.words.size()
             <<",\"auxiliary_half_count\":"<<results.auxiliary_half_count<<",\"leaf_callbacks\":"<<results.callbacks<<",\"error_bound\":"<<err.get_d()<<",\"vectors\":[";
    bool first=true;
    for (const auto& w : results.words) {
        std::cout<<(first?"[":",["); first=false;
        for(size_t j=0;j<w.size();++j) std::cout<<(j?",":"")<<w[j];
        std::cout<<"]";
    }
    std::cout<<"]}\n";
  } catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 2; }
}
