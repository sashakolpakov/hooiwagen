#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using I=std::int64_t;
using Q=__int128_t;
struct Search {
    int n;
    std::vector<I> factor,target,values;
    std::vector<int> active;
    std::ofstream &out;
    std::uint64_t limit,nodes,leaves,sum_active;
    double deadline;
    int request;
    I clamp;
    bool guard;
    I root(Q x) const {
        I a=I(std::sqrt((long double)x));
        while(Q(a)*a>x)--a;
        while(Q(a+1)*(a+1)<=x)++a;
        return a;
    }
    I floor_div(Q x,I d) const {
        Q k=x/d-(x%d<0);
        if(k<-(Q(1)<<44)||k>(Q(1)<<44))std::abort();
        return I(k);
    }
    void walk(int col,Q budget) {
        if(++nodes>limit || ((nodes&65535)==0 && double(clock())/CLOCKS_PER_SEC>deadline)){
            guard=true;return;
        }
        if(col<0) {
            if(!active.empty()){
                out<<request;
                for(int i:active)out<<' '<<i<<' '<<values[i];
                out<<'\n';
                if(++leaves>=65536)guard=true;
            }
            return;
        }
        Q center=target[col];
        sum_active+=active.size();
        for(int i:active)center+=Q(values[i])*factor[std::size_t(i)*n+col];
        I d=factor[std::size_t(col)*n+col],rad=root(budget);
        I lo=std::max(-clamp,-floor_div(center+rad,d));
        I hi=std::min(clamp,floor_div(Q(rad)-center,d));
        for(I c=lo;c<=hi && !guard;++c) {
            Q residual=center+Q(c)*d;
            if(c){values[col]=c;active.push_back(col);}
            walk(col-1,budget-residual*residual);
            if(c)active.pop_back();
        }
    }
};
int main(int argc,char **argv){
    if(argc!=6)return 2;
    int n=std::stoi(argv[1]);
    if(n<2||n>2048)return 3;
    std::ofstream out(argv[5]);
    Search s{n,std::vector<I>(n*n),std::vector<I>(n),std::vector<I>(n),{},out};
    s.limit=std::stoull(argv[3]);s.deadline=std::stod(argv[4])+double(clock())/CLOCKS_PER_SEC;
    for(I &v:s.factor)if(!(std::cin>>v)||std::abs(v)>(I(1)<<56))return 4;
    for(int i=0;i<n;++i)if(s.factor[std::size_t(i)*n+i]<=0)return 5;
    const bool pinned=std::string(argv[2])=="pin";
    std::string decimal;
    while(std::cin>>s.request>>decimal){
        Q cap=0;for(char c:decimal){if(c<'0'||c>'9')return 6;cap=10*cap+c-'0';if(cap>(Q(1)<<111))return 7;}
        for(I &v:s.target)if(!(std::cin>>v)||std::abs(v)>(I(1)<<60))return 8;
        s.nodes=s.leaves=s.sum_active=0;s.guard=false;
        if(pinned){
            if(s.request<1 || s.request>(1<<20))return 9;
            s.clamp=s.request;s.values[n-1]=s.request;s.active.push_back(n-1);
            Q last=Q(s.request)*s.factor.back()+s.target.back();
            if(last*last<=cap)s.walk(n-2,cap-last*last);
            s.active.pop_back();
        }else{s.clamp=I(1)<<44;s.walk(n-1,cap);}
        std::cout<<s.request<<' '<<s.nodes<<' '<<s.leaves<<' '<<s.guard<<' '<<s.sum_active<<' '<<double(clock())/CLOCKS_PER_SEC<<std::endl;
        if(double(clock())/CLOCKS_PER_SEC>=s.deadline)break;
    }
    return out?0:10;
}
