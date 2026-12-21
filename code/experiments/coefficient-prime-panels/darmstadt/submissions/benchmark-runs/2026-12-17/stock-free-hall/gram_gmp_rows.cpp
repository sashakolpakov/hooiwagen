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
using F = long double;
using Rows = std::vector<std::vector<Z>>;
constexpr unsigned row_bit_limit=2048;

static F project_scalar(const Z &x) {
    F magnitude=0;
    for (std::size_t k=mpz_size(x.get_mpz_t());k>0;--k)
        magnitude=std::ldexp(magnitude,GMP_NUMB_BITS)+mpz_getlimbn(x.get_mpz_t(),k-1);
    return x<0 ? -magnitude : magnitude;
}

static Z integer_proposal(F rounded) {
    constexpr int precision=std::numeric_limits<F>::digits;
    static_assert(precision<=std::numeric_limits<unsigned long>::digits);
    int exponent;
    const F mantissa=std::frexp(std::abs(rounded),&exponent);
    Z factor(static_cast<unsigned long>(std::ldexp(mantissa,precision)));
    if (exponent>=precision) mpz_mul_2exp(factor.get_mpz_t(),factor.get_mpz_t(),exponent-precision);
    else mpz_fdiv_q_2exp(factor.get_mpz_t(),factor.get_mpz_t(),precision-exponent);
    return rounded<0 ? -factor : factor;
}

struct Reducer {
    Rows rows;
    int n, metric;
    bool deep;
    long limit, swaps=0, reductions=0;
    F delta;
    std::vector<F> square;
    std::vector<std::vector<F>> mu;

    void project() {
        const int d=n+(metric!=0);
        std::vector<std::vector<F>> ortho(n,std::vector<F>(d));
        for (int i=0;i<n;++i) {
            auto &v=ortho[i];
            F sum=0;
            for (int j=0;j<n;++j) {
                v[j]=project_scalar(rows[i][j]);
                if (metric==2 && j%2) v[j]=-v[j];
                sum+=v[j];
            }
            if (metric) for (F &x:v) x-=sum/d;
            std::fill(mu[i].begin(),mu[i].end(),0);
            for (int pass=0;pass<2;++pass) for (int j=0;j<i;++j) {
                const auto &w=ortho[j];
                F dot=0;
                for (int k=0;k<d;++k) dot+=v[k]*w[k];
                const F coeff=dot/square[j];
                mu[i][j]+=coeff;
                for (int k=0;k<d;++k) v[k]-=coeff*w[k];
            }
            square[i]=0;
            for (F x:v) square[i]+=x*x;
            if (!(square[i]>0) || !std::isfinite(square[i]))
                throw std::runtime_error("invalid Gram--Schmidt pivot");
        }
    }

    // Use a wider projection for proposals when a signed row update fails.
    void project_precise() {
        static_assert(sizeof(unsigned long)==8, "Requires 64-bit unsigned long");
        const int dimension=n+(metric!=0);
        const auto fresh=[] { return mpf_class(0,512); };
        std::vector<mpf_class> pivots(n,fresh());
        std::vector<std::vector<mpf_class>> orthogonal(n,std::vector<mpf_class>(dimension,fresh()));
        auto sum=fresh(), product=fresh(), dot=fresh(), coefficient=fresh();
        for (int i=0;i<n;++i) {
            auto &row=orthogonal[i];
            sum=0;
            for (int j=0;j<n;++j) {
                mpf_set_z(row[j].get_mpf_t(),rows[i][j].get_mpz_t());
                if (metric==2 && j%2) mpf_neg(row[j].get_mpf_t(),row[j].get_mpf_t());
                if (metric) sum+=row[j];
            }
            if (metric) {
                sum/=dimension;
                for (auto &entry:row) entry-=sum;
            }
            std::fill(mu[i].begin(),mu[i].end(),0);
            for (int pass=0;pass<2;++pass) for (int j=0;j<i;++j) {
                const auto &previous=orthogonal[j];
                dot=0;
                for (int k=0;k<dimension;++k) {
                    mpf_mul(product.get_mpf_t(),row[k].get_mpf_t(),previous[k].get_mpf_t());
                    mpf_add(dot.get_mpf_t(),dot.get_mpf_t(),product.get_mpf_t());
                }
                coefficient=dot/pivots[j];
                mu[i][j]+=coefficient.get_d();
                for (int k=0;k<dimension;++k) {
                    mpf_mul(product.get_mpf_t(),coefficient.get_mpf_t(),previous[k].get_mpf_t());
                    mpf_sub(row[k].get_mpf_t(),row[k].get_mpf_t(),product.get_mpf_t());
                }
            }
            for (const auto &entry:row) {
                mpf_mul(product.get_mpf_t(),entry.get_mpf_t(),entry.get_mpf_t());
                mpf_add(pivots[i].get_mpf_t(),pivots[i].get_mpf_t(),product.get_mpf_t());
            }
            square[i]=pivots[i].get_d();
            if (!(square[i]>0) || !std::isfinite(square[i]))
                throw std::runtime_error("invalid pivot after wider projection");
        }
    }

    std::vector<Z> scratch;
    int projection_recoveries=0;
    unsigned peak_row_bits=0;
    long wide_updates=0;

    bool try_size_reduce(int i,int j) {
        const F rounded=std::floor(mu[i][j]+.5L);
        if (rounded==0) return true;
        if (!std::isfinite(rounded) || std::abs(rounded)>=std::ldexp(1.0L,row_bit_limit)) return false;
        const Z factor=integer_proposal(rounded);
        scratch.resize(n);
        unsigned update_bits=0;
        for (int k=0;k<n;++k) {
            scratch[k]=rows[i][k];
            mpz_submul(scratch[k].get_mpz_t(),factor.get_mpz_t(),rows[j][k].get_mpz_t());
            const auto bits=mpz_sizeinbase(scratch[k].get_mpz_t(),2);
            if (bits>row_bit_limit) return false;
            update_bits=std::max(update_bits,static_cast<unsigned>(bits));
        }
        peak_row_bits=std::max(peak_row_bits,update_bits);
        wide_updates+=update_bits>127;
        rows[i].swap(scratch);
        for (int k=0;k<j;++k) mu[i][k]-=rounded*mu[j][k];
        mu[i][j]-=rounded;
        ++reductions;
        return true;
    }

    void reduce_size(int i,int j) {
        if (try_size_reduce(i,j)) return;
        if (++projection_recoveries>12)
            throw std::runtime_error("projection refresh allowance exhausted");
        std::cerr << "projection_refresh " << projection_recoveries << " row " << i << " column " << j << '\n';
        project_precise();
        if (!try_size_reduce(i,j))
            throw std::runtime_error("basis coefficient exceeded 2048 bits after wider projection refresh");
    }

    void swap_adjacent(int i) {
        const int j=i-1;
        const F a=mu[i][j], previous=square[j], current=square[i];
        const F replacement=current+a*a*previous;
        if (!(replacement>0) || !std::isfinite(replacement))
            throw std::runtime_error("invalid adjacent-swap pivot");
        const F t=a*previous/replacement;
        std::swap(rows[i],rows[j]);
        for (int k=0;k<j;++k) std::swap(mu[i][k],mu[j][k]);
        for (int k=i+1;k<n;++k) {
            const F old_i=mu[k][i];
            mu[k][i]=mu[k][j]-a*old_i;
            mu[k][j]=old_i+t*mu[k][i];
        }
        square[j]=replacement;
        square[i]=previous*current/replacement;
        mu[i][j]=t;
        ++swaps;
    }
    Rows run() {
        project();
        int i=1;
        long reset=2048;
        while (i<n && swaps<limit) {
            for (int j=i-1;j>=0;--j) reduce_size(i,j);
            int dest=i;
            F projection=square[i];
            const int left=deep ? std::max(0,i-24):i-1;
            for (int j=i-1;j>=left;--j) {
                projection+=mu[i][j]*mu[i][j]*square[j];
                if (projection<delta*square[j]) dest=j;
            }
            if (dest==i) { ++i; continue; }
            for (int j=i;j>dest;--j) swap_adjacent(j);
            if (swaps>=reset) { project(); reset=swaps+2048; }
            i=std::max(1,dest);
        }
        std::cerr << (i==n?"complete":"guarded") << " swaps " << swaps
                  << ", reductions " << reductions << ", peak row bits " << peak_row_bits
                  << ", updates above 127 magnitude bits " << wide_updates << '\n';
        return rows;
    }
};

int main() {
    try {
        int n,a,b,metric,deep;
        long limit;
        if (!(std::cin>>n>>a>>b>>metric>>deep>>limit) || n<2 || b<=0 ||
            4LL*a<=b || a>=b || metric<0 || metric>2 || (deep!=0 && deep!=1) || limit<1)
            return 2;
        Rows basis(n,std::vector<Z>(n));
        for (auto &row:basis) for (Z &x:row) if (!(std::cin>>x) || mpz_sizeinbase(x.get_mpz_t(),2)>row_bit_limit) return 2;
        Reducer reducer{std::move(basis),n,metric,deep!=0,limit,0,0,F(a)/b,
                        std::vector<F>(n),std::vector<std::vector<F>>(n,std::vector<F>(n))};
        for (const auto &row:reducer.run()) {
            for (int j=0;j<n;++j) std::cout<<(j?" ":"")<<row[j];
            std::cout<<'\n';
        }
    } catch(const std::exception &e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
    return 0;
}
