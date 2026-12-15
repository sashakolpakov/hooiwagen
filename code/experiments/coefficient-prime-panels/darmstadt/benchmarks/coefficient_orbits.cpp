// Minimize the coefficient norm over one root-of-unity orbit, in exact arithmetic.
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Vec = std::vector<int64_t>;
using Wide = __int128_t;
using Clock = std::chrono::steady_clock;

int64_t narrow(Wide a) {
    if (a < std::numeric_limits<int64_t>::min() || a > std::numeric_limits<int64_t>::max())
        throw std::overflow_error("coefficient or grade exceeds signed 64-bit output range");
    return static_cast<int64_t>(a);
}

int64_t grade(const Vec& v) {
    int64_t sum = 0;
    for (auto x : v) sum = narrow(Wide(sum) + Wide(x)*x);
    return sum;
}

struct Answer { int64_t grade; int exponent; Vec word; };

Answer orbit(const Vec& input, const Vec& phi, int m, Vec* grades=nullptr) {
    Vec v=input;
    Answer best{grade(v),0,v};
    if(grades) grades->push_back(best.grade);
    for (int t=1;t<=m;++t) {
        const auto top=v.back();
        for (size_t i=v.size()-1;i>0;--i)
            v[i]=narrow(Wide(v[i-1])-Wide(top)*phi[i]);
        v[0]=narrow(-Wide(top)*phi[0]);
        auto g=grade(v);
        if(grades && t<m) grades->push_back(g);
        if (g<best.grade) best={g,t,v};
    }
    if (v!=input) throw std::runtime_error("rotation does not close");
    return best;
}

int prime_block_size(const Vec& phi, int m) {
    int p=m;
    while(p%2==0) p/=2;
    if(p<3) return 0;
    for(int k=3;k<=p/k;k+=2) if(p%k==0) return 0;
    const int d=m%2?1:m/(2*p);
    if(static_cast<int>(phi.size())!=d*(p-1)) return 0;
    for(int t=0;t<static_cast<int>(phi.size());++t){
        const int expected=t%d ? 0 : ((m%2 || (t/d)%2==0)?1:-1);
        if(phi[t]!=expected) return 0;
    }
    return p;
}

Answer linear_orbit(const Vec& input,int m,int p) {
    // d interleaved power bases in a primitive pth root. Moving the
    // coefficient that is omitted from any one block changes its grade
    // using only that coefficient and the block sum.
    const int d=input.size()/(p-1);
    const bool alternating=m%2==0;
    std::vector<Vec> v(d,Vec(p));
    std::vector<int64_t> sum(d),norm(d);
    auto sign=[&](int j){return alternating && j%2 ? -1 : 1;};
    for(int h=0;h<d;++h) {
        for(int j=0;j<p-1;++j) {
            v[h][j]=narrow(Wide(sign(j))*input[h+d*j]);
            sum[h]=narrow(Wide(sum[h])+v[h][j]);
        }
        norm[h]=grade(v[h]);
    }
    auto cost=[&](int h,int step){
        const auto c=v[h][p-1-step%p];
        return narrow(Wide(norm[h])-2*Wide(c)*sum[h]+Wide(p)*c*c);
    };
    int64_t best=grade(input);
    int exponent=0;
    for(int step=0;step<p;++step){
        Wide total=0;
        for(int h=0;h<d;++h) total+=cost(h,step);
        for(int r=0;r<d;++r) {
            if(total<best){best=narrow(total);exponent=d*step+r;}
            int h=d-1-r;
            total+=Wide(cost(h,step+1))-cost(h,step);
        }
    }
    Vec word(input.size());
    for(int h=0;h<d;++h) {
        int offset=(h+exponent%d)%d;
        int step=exponent/d+(h+exponent%d>=d);
        auto c=v[h][p-1-step%p];
        for(int j=0;j<p-1;++j){
            int old=(j+p-step%p)%p;
            word[offset+d*j]=narrow(Wide(sign(step+j))*(Wide(v[h][old])-c));
        }
    }
    if(grade(word)!=best) throw std::runtime_error("linear orbit grade mismatch");
    return {best,exponent,word};
}

// Multiplication by X drops the leading coefficient u and subtracts u*phi.
// Consecutive grade differences need only u and one further linear reading.
struct Poly {
    fmpz_poly_t p;
    Poly() { fmpz_poly_init(p); }
    ~Poly() { fmpz_poly_clear(p); }
    Poly(const Poly&) = delete;
};
struct Integer {
    fmpz_t z;
    Integer() { fmpz_init(z); }
    ~Integer() { fmpz_clear(z); }
    Integer(const Integer&) = delete;
};

Answer polynomial_orbit(const Vec& input, const Vec& phi, int m, Vec* grades=nullptr) {
    const int n=static_cast<int>(input.size());
    if(n>m) throw std::runtime_error("polynomial degree exceeds the period");
    Poly reciprocal, reversed_input, inverse, top, c, rev_c, product, lags, doubled, window;
    fmpz_poly_set_coeff_si(reciprocal.p,0,1);
    for(int j=0;j<n;++j) {
        fmpz_poly_set_coeff_si(reciprocal.p,n-j,phi[j]);
        fmpz_poly_set_coeff_si(reversed_input.p,n-1-j,input[j]);
    }
    // The first m coefficients of reverse_length_n(input)/reciprocal(phi)
    // are the periodically repeated leading coefficients of the rotated words.
    fmpz_poly_inv_series_newton(inverse.p,reciprocal.p,m);
    fmpz_poly_mullow(top.p,reversed_input.p,inverse.p,m);
    fmpz_poly_set_trunc(c.p,reciprocal.p,n);
    fmpz_poly_reverse(rev_c.p,c.p,n);
    fmpz_poly_mul(product.p,c.p,rev_c.p);
    Integer tmp,u,reading,factor,current,best;
    // Store the lag autocorrelations in reverse order for a cyclic dot product.
    for(int l=0;l<n;++l) {
        fmpz_poly_get_coeff_fmpz(tmp.z,product.p,n-1+l);
        fmpz_poly_set_coeff_fmpz(lags.p,n-1-l,tmp.z);
    }
    fmpz_poly_shift_left(doubled.p,top.p,m);
    fmpz_poly_add(doubled.p,doubled.p,top.p);
    fmpz_poly_mul(window.p,doubled.p,lags.p);
    fmpz_set_si(factor.z,grade(phi)-1);
    const auto initial=grade(input);
    fmpz_set_si(current.z,initial);
    fmpz_set(best.z,current.z);
    int exponent=0;
    for(int t=0;t<m;++t) {
        if(grades) {
            if(!fmpz_fits_si(current.z)) throw std::overflow_error("grade exceeds output range");
            grades->push_back(fmpz_get_si(current.z));
        }
        fmpz_poly_get_coeff_fmpz(u.z,top.p,t);
        fmpz_poly_get_coeff_fmpz(reading.z,window.p,n-1+t);
        fmpz_sub(reading.z,reading.z,u.z);
        fmpz_mul_2exp(reading.z,reading.z,1);
        fmpz_mul(tmp.z,u.z,factor.z);
        fmpz_sub(tmp.z,tmp.z,reading.z);
        fmpz_addmul(current.z,u.z,tmp.z);
        if(fmpz_cmp(current.z,best.z)<0) {
            fmpz_set(best.z,current.z);
            exponent=t+1;
        }
    }
    if(fmpz_cmp_si(current.z,initial) || !fmpz_fits_si(best.z))
        throw std::runtime_error("polynomial orbit grade does not close");
    Poly future,reversed_word;
    for(int j=0;j<n;++j) {
        fmpz_poly_get_coeff_fmpz(tmp.z,top.p,(exponent+j)%m);
        fmpz_poly_set_coeff_fmpz(future.p,j,tmp.z);
    }
    fmpz_poly_mullow(reversed_word.p,c.p,future.p,n);
    Vec word(n);
    for(int j=0;j<n;++j) {
        fmpz_poly_get_coeff_fmpz(tmp.z,reversed_word.p,n-1-j);
        if(!fmpz_fits_si(tmp.z)) throw std::overflow_error("physical word exceeds output range");
        word[j]=fmpz_get_si(tmp.z);
    }
    if(grade(word)!=fmpz_get_si(best.z)) throw std::runtime_error("polynomial orbit reconstruction failed");
    return {fmpz_get_si(best.z),exponent,word};
}

int main() {
    try {
        int n,m,repeats;
        if(!(std::cin>>n>>m>>repeats)||n<1||n>8192||m<2||m>65536||repeats<1||repeats>100)
            throw std::runtime_error("invalid input dimensions or repeats");
        Vec phi(n),v(n);
        for(auto& x:phi) if(!(std::cin>>x)) throw std::runtime_error("missing polynomial");
        for(auto& x:v) if(!(std::cin>>x)) throw std::runtime_error("missing word");
        const int prime=prime_block_size(phi,m);
        // Warm up each eligible method and compare all m independently priced grades.
        Vec direct_grades,polynomial_grades;
        Answer best=orbit(v,phi,m,&direct_grades);
        auto check=[&best](const Answer& other) {
            if(other.word!=best.word || other.exponent!=best.exponent || other.grade!=best.grade)
                throw std::runtime_error("orbit methods disagree");
        };
        check(polynomial_orbit(v,phi,m,&polynomial_grades));
        if(direct_grades!=polynomial_grades || direct_grades.size()!=static_cast<size_t>(m))
            throw std::runtime_error("full polynomial and direct grade sequences disagree");
        std::vector<int> order{0,1};
        if(prime) {
            check(linear_orbit(v,m,prime));
            order.push_back(2);
        }
        std::vector<int64_t> times[3];
        for(int i=0;i<repeats;++i) {
            for(const int method:order) {
                const auto start=Clock::now();
                Answer answer;
                switch(method) {
                    case 0: answer=orbit(v,phi,m); break;
                    case 1: answer=polynomial_orbit(v,phi,m); break;
                    default: answer=linear_orbit(v,m,prime); break;
                }
                const auto elapsed=Clock::now()-start;
                times[method].push_back(std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count());
                check(answer);
            }
            std::next_permutation(order.begin(),order.end());
        }
        auto write=[](auto const& data){std::cout<<'[';bool first=true;for(auto x:data){
            if(!first) std::cout<<','; first=false;std::cout<<x;}std::cout<<']';};
        std::cout<<"{\"best_squared\":"<<best.grade<<",\"exponent\":"<<best.exponent<<",\"word\":";
        write(best.word);std::cout<<",\"full_ns\":";write(times[0]);std::cout<<",\"linear_ns\":";write(times[2]);std::cout<<",\"polynomial_ns\":";write(times[1]);std::cout<<",\"grades_verified\":"<<direct_grades.size();
        std::cout<<"}\n";
    } catch (const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
