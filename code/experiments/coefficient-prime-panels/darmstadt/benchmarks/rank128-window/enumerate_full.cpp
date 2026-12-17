// Independent integer closed-ball tree. Visit siblings in decreasing integer order.
// Discover stale partial sums by comparing each row's saved literal suffix.
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <iostream>
using namespace std;
using I=long long;
constexpr int N=128;
using Row=array<int,N>;
using Sum=array<I,N+1>;
struct Verifier {
    int scale,cap; I reserve,limit,seen=0,leaves=0;
    array<Row,N> a,t,observed{};
    array<Sum,N> accumA{},accumT{};
    Row z{},box{}; array<I,N> d{},e{};
    static I root(I x) {
        I r=I(sqrt(double(x)));
        while((r+1)*(r+1)<=x)++r;
        while(r*r>x)--r;
        return r;
    }
    static I floor_div(I a,I b){return a>=0 ? a/b : -((-a+b-1)/b);}
    static I ceil_div(I a,I b){return -floor_div(-a,b);}
    void visit(int i,I budget,I secondary,bool nonzero){
        ++seen;
        if(seen>limit){cerr<<"guard "<<seen<<" "<<leaves<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;exit(2);}
        if((seen%268435456)==0)cerr<<"progress "<<seen<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;
        if(i<0){++leaves;cout<<seen;for(int k:z)cout<<" "<<k;cout<<"\n";return;}
        int j=N;
        while(j-4>=i+1 && !memcmp(z.data()+j-4,observed[i].data()+j-4,4*sizeof(int)))j-=4;
        while(j>i+1 && z[j-1]==observed[i][j-1])--j;
        for(--j;j>i;--j){
            observed[i][j]=z[j];
            accumA[i][j]=accumA[i][j+1]+I(a[i][j])*z[j];
            accumT[i][j]=accumT[i][j+1]+I(t[i][j])*z[j];
        }
        I aa=accumA[i][i+1],tt=accumT[i][i+1];
        I rad=root(budget/d[i]);
        I low=max<I>(nonzero?-box[i]:0,ceil_div(-rad-aa,scale));
        I high=min<I>(box[i],floor_div(rad-aa,scale));
        if(low>high)return;
        if(e[i]){
            rad=root(secondary/e[i]);low=max(low,ceil_div(-rad-tt,scale));high=min(high,floor_div(rad-tt,scale));
        }
        for(I k=high;k>=low;--k){z[i]=int(k);I v=aa+scale*k,w=tt+scale*k;visit(i-1,budget-v*v*d[i],secondary-(e[i]?w*w*e[i]:0),nonzero||k!=0);}
    }
    int run(){
        cin>>scale>>cap>>reserve>>limit;
        for(I&v:d)cin>>v;for(I&v:e)cin>>v;for(int&v:box)cin>>v;
        for(auto&r:a)for(int&v:r)cin>>v;
        for(auto&r:t)for(int&v:r)cin>>v;
        I bound=I(scale)*scale*cap;
        if(!cin||scale!=131072||cap<=0||cap>3000000||reserve<0||reserve>(I(1)<<60))return 3;
        for(int i=0;i<N;++i){
            if(d[i]<=0||e[i]<0||box[i]<0||box[i]>100000)return 4;
            I va=0,vt=0;
            for(int j=0;j<N;++j){
                if(j<i&&(a[i][j]||t[i][j]))return 4;
                if(j==i&&(a[i][j]!=scale||t[i][j]!=scale))return 4;
                va+=I(abs(a[i][j]))*box[j];vt+=I(abs(t[i][j]))*box[j];
            }
            if(va>(I(1)<<45)||vt>(I(1)<<45))return 4;
        }
        visit(N-1,bound,reserve,false);
        cerr<<"complete "<<seen<<" "<<leaves<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;
        return 0;
    }
};
int main(){Verifier v;return v.run();}
