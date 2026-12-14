// Exact fixed-point lower bounds on an eigensection SVP search.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <unordered_map>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

namespace {
constexpr int d=32, dim=64, S=1<<14, cost_scale=16;
using Z = std::array<int,d>;
using Word = std::array<int,dim>;
using Clock = std::chrono::steady_clock;
struct Record {int norm; Z coefficients;};
struct Counts {uint64_t nodes=0, candidates=0, matched=0;};

int eta, drop, best;
int gs[d], mu[d][d], basis[d][dim];
uint32_t masks[d], reverse_masks[d];
Z coefficients{};
std::unordered_map<uint32_t, Record> lightest;
Word answer{};
bool found=false, light=true;
int light_cap, heavy_start;
Counts counts;
Clock::time_point tick;

uint32_t parity(const Word& w) {
    uint32_t result=0;
    for (int k=1;k<32;k++)
        result |= (static_cast<uint32_t>(w[k])&1u) << (k-1);
    return result;
}

Word rotation(const Word& w) {
    Word out{};
    for (int i=0;i<dim;i++)
        out[(i+32)%dim] = i<32 ? w[i] : -w[i];
    return out;
}

Word materialize(const Z& v) {
    Word w{};
    for (int j=0;j<d;j++)
        for (int k=0;k<dim;k++)
            w[k] += v[j]*basis[j][k];
    return w;
}

int squared_norm(const Word& w) {
    int64_t value=0;
    for (int t:w)
        value += int64_t(t)*t;
    assert(value<=std::numeric_limits<int>::max());
    return static_cast<int>(value);
}

void consider(const Word& w, int norm, const Record& rec) {
    if (norm+rec.norm>=4*best)
        return;
    Word r=rotation(materialize(rec.coefficients));
    Word x{};
    for (int i=0;i<dim;i++) {
        assert((w[i]+r[i])%2==0);
        x[i]=(w[i]+r[i])/2;
    }
    int n=squared_norm(x);
    assert(4*n==norm+rec.norm && n>0);
    best=n;
    answer=x;
    found=true;
    std::cerr<<"original squared norm "<<best<<" at "<<counts.nodes<<" nodes\n";
}

void leaf(uint32_t key, uint32_t other, int spent) {
    ++counts.candidates;
    if (light) {
        Word w=materialize(coefficients);
        int n=squared_norm(w);
        if (n>light_cap)
            return;
        assert(key==parity(w) && other==parity(rotation(w)) && n>=eta);
        auto existing=lightest.find(other);
        if (existing!=lightest.end())
            consider(w,n,existing->second);
        auto inserted=lightest.emplace(key,Record{n,coefficients});
        if (!inserted.second && n<inserted.first->second.norm)
            inserted.first->second=Record{n,coefficients};
        if (key==other)
            consider(w,n,inserted.first->second);
    } else {
        auto candidate=lightest.find(other);
        if (candidate==lightest.end() || spent >= (4*best-candidate->second.norm)*cost_scale)
            return;
        ++counts.matched;
        Word w=materialize(coefficients);
        int n=squared_norm(w);
        assert(n>=eta);
        if (n<=heavy_start)
            consider(w,n,candidate->second);
    }
}

void visit(int i, uint32_t key, uint32_t other, int spent, int error, bool nonzero) {
    ++counts.nodes;
    int current_cap=light ? light_cap : 4*(best-1)-eta;
    int budget=current_cap*cost_scale-spent;
    if (budget<0)
        return;
    if (i<0) {
        if (nonzero)
            leaf(key,other,spent);
        return;
    }
    int64_t center=0;
    for (int j=i+1;j<d;j++)
        center+=int64_t(mu[i][j])*coefficients[j];
    int64_t below=-center/S;
    if ((-center)%S<0)
        --below;
    for (int direction : {-1,1}) {
        int v=static_cast<int>(below)+(direction==1);
        for (;; v+=direction) {
            if (!nonzero && v<0) {
                assert(direction==-1);
                break;
            }
            int64_t err=std::max<int64_t>(0,std::llabs(v*int64_t(S)+center)-error);
            int64_t charge=gs[i]*err*err >> 32;
            if (charge>budget)
                break;
            coefficients[i]=v;
            bool odd=v%2!=0;
            visit(i-1, key^(odd?masks[i]:0),other^(odd?reverse_masks[i]:0),
                  spent+static_cast<int>(charge),error+std::abs(v),nonzero || v!=0);
        }
    }
}

double seconds() {
    return std::chrono::duration<double>(Clock::now()-tick).count();
}
}

int main() {
    std::cin>>eta>>drop;
    for (int& x:gs) std::cin>>x;
    for (auto& r:mu) for (int& x:r) std::cin>>x;
    for (int i=0;i<d;i++) {
        Word w{};
        for (int j=0;j<dim;j++) {std::cin>>basis[i][j]; w[j]=basis[i][j];}
        masks[i]=parity(w);
        reverse_masks[i]=parity(rotation(w));
    }
    if (!std::cin) return 2;
    best=eta;
    light_cap=2*(best-1)-drop;
    tick=Clock::now();
    visit(d-1,0,0,0,0,false);
    Counts first=counts;
    double light_time=seconds();
    std::cerr<<"light cap "<<light_cap<<", keys "<<lightest.size()<<", nodes "<<first.nodes
             <<", best "<<best<<", seconds "<<light_time<<"\n";
    heavy_start=4*(best-1)-eta;
    light=false;
    counts={};
    visit(d-1,0,0,0,0,false);
    double total_time=seconds();
    std::cout<<"{\"squared_minimum\":"<<best<<",\"light_cap\":"<<light_cap
             <<",\"heavy_initial_cap\":"<<heavy_start<<",\"heavy_final_cap\":"<<4*(best-1)-eta
             <<",\"light_nodes\":"<<first.nodes<<",\"light_candidate_leaves\":"<<first.candidates
             <<",\"light_keys\":"<<lightest.size()<<",\"heavy_nodes\":"<<counts.nodes
             <<",\"heavy_candidate_leaves\":"<<counts.candidates<<",\"heavy_possible_hits\":"<<counts.matched
             <<",\"light_seconds\":"<<light_time<<",\"enumeration_seconds\":"<<total_time;
#if defined(__unix__) || defined(__APPLE__)
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF,&usage)==0) {
#ifdef __APPLE__
        std::cout<<",\"peak_rss_bytes\":"<<usage.ru_maxrss;
#else
        std::cout<<",\"peak_rss_bytes\":"<<usage.ru_maxrss*1024LL;
#endif
    }
#endif
    if (found) {
        std::cout<<",\"local_word\":[";
        for(int i=0;i<dim;i++) std::cout<<(i?",":"")<<answer[i];
        std::cout<<"]";
    }
    std::cout<<"}\n";
}
