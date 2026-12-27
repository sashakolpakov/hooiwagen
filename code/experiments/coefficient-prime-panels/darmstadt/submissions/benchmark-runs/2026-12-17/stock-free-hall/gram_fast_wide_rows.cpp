// Floating projections propose exact integral row operations. The caller
// independently verifies the lattice and the signed word.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Z = __int128;
using UZ = __uint128_t;

static std::istream &operator>>(std::istream &input, Z &value) {
    std::string token;
    if (!(input >> token)) return input;
    const bool negative=token.front()=='-';
    std::size_t i=negative?1:0;
    constexpr UZ high=UZ(1)<<127;
    const UZ limit=negative?high:high-1;
    UZ magnitude=0;
    bool valid=i<token.size();
    for (;i<token.size() && valid;++i) {
        const char digit=token[i];
        if (digit<'0' || digit>'9' || magnitude>(limit-(digit-'0'))/10)
            valid=false;
        else
            magnitude=10*magnitude+(digit-'0');
    }
    if (!valid) input.setstate(std::ios::failbit);
    else value=negative && magnitude ? -static_cast<Z>(magnitude-1)-1 : static_cast<Z>(magnitude);
    return input;
}

static std::ostream &operator<<(std::ostream &output,Z value) {
    const bool negative=value<0;
    UZ magnitude=negative?UZ(-(value+1))+1:UZ(value);
    char digits[40];
    auto next=digits+sizeof(digits);
    do {
        *--next=static_cast<char>('0'+magnitude%10);
        magnitude/=10;
    } while (magnitude);
    if (negative) *--next='-';
    return output.write(next,digits+sizeof(digits)-next);
}
using F = double; /* was long double: quad-emulated on ARM64 (M-series) and x87 on x86;
                     proposals only -- exactness lives in Z insertion + verified_frame */
using Rows = std::vector<std::vector<Z>>;

struct Reducer {
    Rows rows;
    int n, metric;
    bool deep;
    long limit, swaps=0, reductions=0;
    F delta;
    std::vector<F> square;
    std::vector<std::vector<F>> mu;
    int centered_cycle=0;

    void project() {
        const int d=n+(metric!=0);
        std::vector<std::vector<F>> ortho(n,std::vector<F>(d));
        for (int i=0;i<n;++i) {
            auto &v=ortho[i];
            F sum=0;
            for (int j=0;j<n;++j) {
                v[j]=rows[i][j];
                if (metric==2 && j%2) v[j]=-v[j];
                sum+=v[j];
            }
            if (metric && centered_cycle) {
                const F mean=sum/centered_cycle;
                for (int j=0;j<n;++j) v[j]-=mean;
                // The padded entries all equal -mean after centering.
                v[n]=-mean*std::sqrt(F(centered_cycle-n));
            } else if (metric) for (F &x:v) x-=sum/d;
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

    std::vector<Z> scratch;
    int projection_recoveries=0;

    bool try_size_reduce(int i,int j) {
        const F rounded=std::floor(mu[i][j]+.5L);
        if (rounded==0) return true;
        if (!std::isfinite(rounded) || std::abs(rounded)>=0x1p126L) return false;
        const Z factor=static_cast<Z>(rounded);
        scratch.resize(n);
        for (int k=0;k<n;++k) {
            Z multiple;
            if (__builtin_mul_overflow(factor, rows[j][k], &multiple)
                || __builtin_sub_overflow(rows[i][k], multiple, &scratch[k]))
                return false;
        }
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
        project();
        if (!try_size_reduce(i,j))
            throw std::runtime_error("basis coefficient overflow after an exact-row projection refresh");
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
                  << ", reductions " << reductions << '\n';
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
        for (auto &row:basis) for (Z &x:row) if (!(std::cin>>x)) return 2;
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
