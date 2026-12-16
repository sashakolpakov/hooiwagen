// Thin I/O harness for the unmodified public fplll proved-CVP backend.
#include <fplll/fplll.h>
#include <gmp.h>
#include <chrono>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace fplll;
using Clock=std::chrono::steady_clock;
double cpu(){return double(std::clock())/CLOCKS_PER_SEC;}
double wall(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
int main(){
    std::ios::sync_with_stdio(false);std::cout<<std::setprecision(9);
    int d,n,k; Z_NR<mpz_t> cap;
    if(!(std::cin>>d>>n>>k>>cap) || d<=0 || n<d || n>512 || d>48 || k<1 || k>64)return 2;
    ZZ_mat<mpz_t> b(d,n),u;u.gen_identity(d);
    for(int j=0;j<d;j++)for(int i=0;i<n;i++)if(!(std::cin>>b[j][i]))return 2;
    std::vector<std::vector<Z_NR<mpz_t>>> ts(k,std::vector<Z_NR<mpz_t>>(n));
    for(auto& t:ts)for(auto& v:t)if(!(std::cin>>v))return 2;
    double c0=cpu();auto w0=Clock::now();
    int ret=lll_reduction(b,u,.995,.505,LM_WRAPPER);
    std::cout<<"lll "<<ret<<" "<<cpu()-c0<<" "<<wall(w0)<<"\n";
    if(ret)return 3;
    for(int j=0;j<d;j++){
        std::cout<<"U";for(int l=0;l<d;l++)std::cout<<" "<<u[j][l];std::cout<<"\n";
    }
    std::cout<<std::flush;
    for(int j=0;j<k;j++){
        std::cout<<"start "<<j<<std::endl;
        c0=cpu();w0=Clock::now();std::vector<Z_NR<mpz_t>> z(d);
        ret=closest_vector(b,ts[j],z,CVPM_PROVED,CVP_DEFAULT);
        double elapsed=cpu()-c0,seconds=wall(w0);
        if(ret || int(z.size())!=d){std::cout<<"failure "<<j<<" "<<ret<<std::endl;return 4;}
        Z_NR<mpz_t> grade,term;grade=0;
        for(int i=0;i<n;i++){
            mpz_neg(term.get_data(),ts[j][i].get_data());
            for(int l=0;l<d;l++)mpz_addmul(term.get_data(),b[l][i].get_data(),z[l].get_data());
            mpz_addmul(grade.get_data(),term.get_data(),term.get_data());
        }
        std::cout<<"answer "<<j<<" "<<ret<<" "<<grade<<" "<<elapsed<<" "<<seconds;
        for(const auto& v:z)std::cout<<" "<<v;
        std::cout<<std::endl;
        if(grade<=cap)break;
    }
}
