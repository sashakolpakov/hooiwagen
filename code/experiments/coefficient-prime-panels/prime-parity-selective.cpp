// Reuse the validated light enumeration, integer pruning and original witness assembly.
#define main two_ball_benchmark_main
#include "prime-glue.cpp"
#undef main
#include <vector>
#include <utility>

namespace {
using Bits = uint32_t;
std::array<Bits,31> pivots{}, combinations{};
Bits kernel_mask=0;
uint64_t partner_keys=0, cached_keys=0, budget_skips=0, parity_branches=0;

Bits reversed_key(Bits key) {
    Bits rev=0;
    for(int k=0; k<31; k++) rev |= ((key>>k)&1u)<<(30-k);
    return rev;
}
void build_map() {
    for(int j=0;j<d;j++) {
        Bits x=masks[j], comb=Bits(1)<<j;
        for(int i=30;i>=0;i--) {
            if(!(x & (Bits(1)<<i))) continue;
            if(pivots[i]) {x^=pivots[i]; comb^=combinations[i];}
            else {pivots[i]=x; combinations[i]=comb; break;}
        }
        if(!x) {assert(!kernel_mask); kernel_mask=comb;}
    }
    for(auto v:pivots) assert(v);
    assert(kernel_mask);
}
Bits preimage(Bits key) {
    Bits x=key, coeff=0;
    for(int i=30;i>=0;i--) if(x & (Bits(1)<<i)) {
        x^=pivots[i];coeff^=combinations[i];
    }
    assert(x==0);
    return coeff;
}
// Fix the parity of every basis coefficient. Directions advance by two;
// the GS charge is monotone on each side of the rational center.
void visit_partner(int i, Bits prescribed, Bits wanted_key, const Record &lightrec,
                   int spent,int error,bool nonzero) {
    counts.nodes++;
    int cap=4*(best-1)-lightrec.norm;
    int budget=cost_scale*cap-spent;
    if(budget<0) return;
    if(i<0) {
        counts.candidates++;
        Word w=materialize(coefficients);
        int n=squared_norm(w);
        assert(nonzero && n>=eta && parity(w)==wanted_key);
        if(n<=cap) {counts.matched++;consider(w,n,lightrec);}
        return;
    }
    int64_t center=0;
    for(int j=i+1;j<d;j++) center+=int64_t(mu[i][j])*coefficients[j];
    int64_t below=-center/S;
    if((-center)%S<0) --below;
    int wanted=(prescribed>>i)&1u;
    if((Bits(below)&1u)!=unsigned(wanted)) --below;
    for(int direction:{-1,1}) {
        int v=int(below)+(direction==1?2:0);
        for(;;v+=2*direction) {
            if(!nonzero && v<0) {assert(direction==-1);break;}
            int64_t delta=std::max<int64_t>(0,std::llabs(int64_t(v)*S+center)-error);
            auto charge=(__int128(gs[i])*delta*delta)>>32;
            if(charge>budget) break;
            coefficients[i]=v;
            visit_partner(i-1,prescribed,wanted_key,lightrec,spent+int(charge),
                          error+std::abs(v),nonzero || v!=0);
        }
    }
}
}

int main() {
    std::cin>>eta>>drop;
    assert(drop==0);
    for(auto &n:gs) std::cin>>n;
    for(auto &r:mu) for(auto &n:r) std::cin>>n;
    for(int i=0;i<d;i++) {
        Word w{};
        for(int j=0;j<dim;j++) {std::cin>>basis[i][j];w[j]=basis[i][j];}
        masks[i]=parity(w);reverse_masks[i]=parity(rotation(w));
        assert(reverse_masks[i]==reversed_key(masks[i]));
    }
    if(!std::cin) return 2;
    best=eta;
    build_map();
    tick=Clock::now();
    light_cap=2*(eta-1);
    visit(d-1,0,0,0,0,false);
    auto first=counts;
    double light_secs=seconds();
    std::cerr<<"light keys "<<lightest.size()<<" nodes "<<counts.nodes<<" seconds "<<light_secs<<"\n";
    counts={};
    std::vector<std::pair<int,Bits>> keys;
    for(const auto &entry:lightest) keys.emplace_back(entry.second.norm,entry.first);
    std::sort(keys.begin(),keys.end());
    for(const auto &[norm,key]:keys) {
        assert(key);
        Bits partner=reversed_key(key);
        if(lightest.count(partner)) {cached_keys++;continue;}
        // Unseen partners have grade >= light_cap+1 because the light table
        // contains every eligible key at or below the original light cap.
        if(norm+light_cap+1>4*(best-1)) {budget_skips++;continue;}
        partner_keys++;
        Bits z=preimage(partner);
        for(Bits k:{z,z^kernel_mask}) {
            Bits raw=0;
            for(int j=0;j<d;j++) if((k>>j)&1u) raw^=masks[j];
            assert(raw==partner);
            parity_branches++;
            visit_partner(d-1,k,partner,lightest.at(key),0,0,false);
        }
    }
    std::cout<<"{\"squared_minimum\":"<<best<<",\"light_cap\":"<<light_cap
             <<",\"light_keys\":"<<keys.size()<<",\"light_nodes\":"<<first.nodes
             <<",\"light_candidate_leaves\":"<<first.candidates
             <<",\"cached_partner_keys\":"<<cached_keys<<",\"absent_keys_over_budget\":"<<budget_skips
             <<",\"partner_keys_queried\":"<<partner_keys<<",\"binary_preimages_queried\":"<<parity_branches
             <<",\"partner_nodes\":"<<counts.nodes<<",\"partner_candidates\":"<<counts.candidates
             <<",\"qualifying_partner_leaves\":"<<counts.matched<<",\"light_seconds\":"<<light_secs
             <<",\"enumeration_seconds\":"<<seconds();
    if(found) {
        std::cout<<",\"local_word\":[";
        for(int i=0;i<dim;i++) std::cout<<(i?",":"")<<answer[i];
        std::cout<<"]";
    }
    std::cout<<"}\n";
}
