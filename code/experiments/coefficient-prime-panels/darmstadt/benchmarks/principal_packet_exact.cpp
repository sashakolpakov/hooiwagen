#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using Z = mpz_class;
using Clock = std::chrono::steady_clock;
static std::vector<std::vector<Z>> cross;
static std::vector<Z> delta;
static std::vector<long> x;
static std::vector<int> active;
static uint64_t nodes=0,leaves=0;
static int dim;
static Clock::time_point deadline;
static bool expired=false;

static void walk(int i,const Z& rem) {
    ++nodes;
    if((nodes&8191)==0 && Clock::now()>=deadline) {expired=true;return;}
    if(i<0) {
        ++leaves;
        std::cout<<"V";
        for(auto j:active) std::cout<<' '<<j<<' '<<x[j];
        std::cout<<'\n';
        return;
    }
    const Z &d=delta[i+1];
    Z dot=0;
    for(auto j:active) {
        if(x[j]>0) mpz_addmul_ui(dot.get_mpz_t(),cross[i][j].get_mpz_t(),x[j]);
        else mpz_submul_ui(dot.get_mpz_t(),cross[i][j].get_mpz_t(),-x[j]);
    }
    Z left;
    mpz_neg(left.get_mpz_t(),dot.get_mpz_t());
    mpz_fdiv_q(left.get_mpz_t(),left.get_mpz_t(),d.get_mpz_t());
    if(!mpz_fits_slong_p(left.get_mpz_t()) || abs(left)>100000000) throw std::runtime_error("coefficient center outside guard");
    long start=left.get_si();
    Z budget=delta[i]*rem;
    for(int dir: { -1,1 }) {
        long a=start+(dir==1);
        Z b=d*a+dot;
        while(!expired) {
            if(a < -100000000 || a > 100000000) throw std::runtime_error("coefficient outside guard");
            Z spare=budget-b*b;
            if(spare<0) break;
            if(!mpz_divisible_p(spare.get_mpz_t(),d.get_mpz_t())) throw std::runtime_error("nonintegral residual");
            mpz_divexact(spare.get_mpz_t(),spare.get_mpz_t(),d.get_mpz_t());
            x[i]=a;
            if(a)active.push_back(i);
            walk(i-1,spare);
            if(a)active.pop_back();
            x[i]=0;
            a+=dir;
            if(dir<0)b-=d;else b+=d;
        }
    }
}

int main(int argc,char **argv) {
    if(argc!=2)return 1;
    auto begin=Clock::now();deadline=begin+std::chrono::seconds(std::stoi(argv[1]));
    Z cap;
    if(!(std::cin>>dim>>cap)||dim<1||dim>128||cap<=0)return 2;
    std::vector<std::vector<Z>> a(dim,std::vector<Z>(dim));
    for(auto&row:a)for(auto&v:row)if(!(std::cin>>v))return 2;
    cross.assign(dim,std::vector<Z>(dim));delta.assign(dim+1,Z(0));delta[0]=1;
    for(int i=0;i<dim;++i) {
        Z pivot=a[i][i];
        if(pivot<=0) throw std::runtime_error("minorant not positive definite");
        delta[i+1]=pivot;
        for(int j=i+1;j<dim;++j)cross[i][j]=a[i][j];
        for(int j=i+1;j<dim;++j)for(int k=j;k<dim;++k) {
            Z v=pivot*a[j][k]-a[i][j]*a[i][k];
            mpz_divexact(a[j][k].get_mpz_t(),v.get_mpz_t(),delta[i].get_mpz_t());
        }
    }
    auto split=Clock::now();
    x.assign(dim,0);walk(dim-1,delta.back()*cap);
    std::cerr<<(expired?"timeout":"complete")<<' '<<nodes<<' '<<leaves<<' '
             <<std::chrono::duration<double>(split-begin).count()<<' '
             <<std::chrono::duration<double>(Clock::now()-split).count()<<'\n';
}
