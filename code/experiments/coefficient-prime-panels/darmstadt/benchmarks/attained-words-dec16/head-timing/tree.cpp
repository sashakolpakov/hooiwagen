// Two certified lower forms for a nearest point in an integral affine head.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using I=std::int64_t;
using Wide=__int128;
constexpr int h=48;
using Row=std::array<I,h>;
constexpr int per_label=2000000;
constexpr int global=80000000;

I isqrt(I x) {
    I r=std::sqrt((long double)x);
    while(Wide(r+1)*(r+1)<=x) ++r;
    while(Wide(r)*r>x) --r;
    return r;
}
I floorq(I n,I d) { return n/d-(n%d<0); }
I sq_lower(I x) {
    I v=std::max<I>(0,std::abs(x)-1);
    if(v>2000000000) return 4000000000000000000LL;
    return v*v;
}

struct Tree {
    std::array<Row,h> mat{};
    Row z{},off{},weight{},center{},minimum{};
    I nodes=0,total=0,leaves=0,index=0;
    bool guarded=false;
    void walk(int j,I left) {
        if(nodes>=per_label || total>=global) {guarded=true;return;}
        ++nodes;++total;
        if(j<0) {
            ++leaves;
            std::cout<<"L "<<index;
            for(auto v:z)std::cout<<" "<<v;
            std::cout<<"\n";
            return;
        }
        Wide a=off[j];
        for(int i=j+1;i<h;++i) a+=Wide(z[i])*mat[i][j];
        if(a<-(Wide(1)<<56)||a>(Wide(1)<<56))throw std::runtime_error("offset");
        I val=I(a),diag=mat[j][j],rad=isqrt(left)+1;
        I lo=-floorq(val+rad,diag),hi=floorq(rad-val,diag);
        if(lo>hi)return;
        if(lo<-(I(1)<<26)||hi>(I(1)<<26))throw std::runtime_error("coeff");
        I first=std::clamp<I>(std::llround(-static_cast<long double>(val)/diag),lo,hi);
        for(I dist=0;dist<=std::max(first-lo,hi-first)&&!guarded;++dist) {
            for(int sign: {-1,1}) {
                if(sign==1 && !dist)continue;
                I k=first+sign*dist;
                if(k<lo||k>hi)continue;
                I fixed=sq_lower(weight[j]*k+center[j])-minimum[j];
                if(fixed<0)throw std::runtime_error("nonminimal base charge");
                I err=sq_lower(val+diag*k);
                if(err>left || fixed>left-err)continue;
                z[j]=k;walk(j-1,left-err-fixed);
                if(guarded)break;
            }
        }
    }
};

int main() {
    Tree t;
    int count;std::cin>>count;
    if(count<1 || count>5000)return 2;
    for(int i=0;i<h;++i)for(int j=0;j<=i;++j) {
        std::cin>>t.mat[i][j];
        if(std::abs(t.mat[i][j])>(I(1)<<32)||(i==j && t.mat[i][j]<=0))return 2;
    }
    for(I& w:t.weight){std::cin>>w;if(w<0 || w>(I(1)<<31))return 2;}
    for(t.index=0;t.index<count;++t.index) {
        I left;std::cin>>left;if(left>(I(1)<<61))return 2;
        for(auto& q:t.off){std::cin>>q;if(std::abs(q)>(I(1)<<48))return 2;}
        for(int i=0;i<h;++i) {
            std::cin>>t.center[i];if(std::abs(t.center[i])*2>t.weight[i]+1)return 2;
            t.minimum[i]=sq_lower(t.center[i]);
            if(left>=0)left-=t.minimum[i];
        }
        if(!std::cin)return 2;
        t.nodes=t.leaves=0;t.guarded=false;
        if(left>=0)t.walk(h-1,left);
        std::cout<<"R "<<t.index<<" "<<t.nodes<<" "<<t.leaves<<" "<<t.guarded<<" "<<(left<0)<<"\n";
    }
}
