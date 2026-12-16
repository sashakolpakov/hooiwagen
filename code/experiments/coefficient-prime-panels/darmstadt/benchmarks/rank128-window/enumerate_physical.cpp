// Intersect two certified lower triangular costs and save every unvisited subtree at the visit cutoff.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <string>
using I=std::int64_t;
using W=__int128_t;
struct Tree {
    int n, owner;
    I form[2][128][128]{}, offset[2][128]{}, z[128]{}, limit[128]{};
    I small, modulus[128]{}, second[128]{}, cap, allowance, nodes=0, leaves=0, queued=0;
    W large, longmod[128]{};
    FILE *labels,*pending;
    static W big(const std::string &s){W v=0;for(char c:s){if(c<'0'||c>'9')std::abort();v=v*10+(c-'0');}return v;}
    static I floor_div(I x,I d){return x/d-(x%d<0);}
    static I root(I x){I r=std::sqrt(double(x));while((r+1)*(r+1)<=x)++r;while(r*r>x)--r;return r;}
    void step(int i,I c) {
        if(c)for(int j=0;j<i;++j){offset[0][j]+=c*form[0][i][j];offset[1][j]+=c*form[1][i][j];}
    }
    void write_label(){
        ++leaves; W x=0,y=0,v=0;
        for(int j=0;j<n;++j){x+=W(z[j])*modulus[j];y+=W(z[j])*longmod[j];v+=W(z[j])*second[j];}
        x=(x%small+small)%small;y=(y%large+large)%large;v=(v%257+257)%257;
        std::uint64_t out[4]={std::uint64_t(x),std::uint64_t(y),std::uint64_t(y>>64),std::uint64_t(v)};
        if(std::fwrite(out,8,4,labels)!=4)std::abort();
    }
    void search(int i,I a,I b,bool signed_already){
        if(allowance>0 && nodes==allowance){
            ++queued;std::fprintf(pending,"%d %d",owner,n-i-1);
            for(int j=n-1;j>i;--j)std::fprintf(pending," %lld",(long long)z[j]);
            std::fputc('\n',pending);return;
        }
        ++nodes;
        if(i<0){if(signed_already)write_label();return;}
        I lo=-limit[i],hi=limit[i];
        if(!signed_already)lo=0;
        for(int u=0;u<2;++u){
            const I d=form[u][i][i],o=offset[u][i],v=u==0?a:b;
            if(v<d*d/4){
                const I m=floor_div(-o+d/2,d),e=o+m*d;
                if(m<lo||m>hi||e*e>v)return;
                lo=hi=m;
            }else{
                const I r=root(v);
                lo=std::max(lo,-floor_div(o+r,d));
                hi=std::min(hi,floor_div(r-o,d));
                if(lo>hi)return;
            }
        }
        for(I c=lo;c<=hi;++c){
            I e=offset[0][i]+c*form[0][i][i],f=offset[1][i]+c*form[1][i][i];
            if(W(e)*e>a||W(f)*f>b)std::abort();
            z[i]=c;step(i,c);search(i-1,a-e*e,b-f*f,signed_already||c!=0);step(i,-c);
        }
    }
    void start(int depth){
        std::fill(z,z+n,0);
        for(auto &a:offset)std::fill(a,a+n,0);
        I rest[2]={cap,cap};bool on=false,feasible=true;
        for(int i=n-1;i>=n-depth;--i){
            I c;if(!(std::cin>>c)||std::abs(c)>limit[i]||(!on&&c<0))std::abort();
            for(int u=0;u<2;++u){
                I e=offset[u][i]+c*form[u][i][i];if(W(e)*e>rest[u])feasible=false;
                if(feasible)rest[u]-=e*e;
            }
            z[i]=c;step(i,c);on|=(c!=0);
        }
        if(feasible)search(n-depth-1,rest[0],rest[1],on);
    }
};
int main(int argc,char **argv){
    if(argc!=3)return 1;
    Tree t;
    t.labels=std::fopen(argv[1],"wb");t.pending=std::fopen(argv[2],"w");
    if(!t.labels||!t.pending)return 2;
    std::string a;if(!(std::cin>>t.n>>t.cap>>t.allowance>>t.small>>a)||t.n!=96||t.cap<=0||t.cap>=(I(1)<<52))return 3;
    t.large=t.big(a);I mx=0;
    for(int i=0;i<t.n;++i){
        if(!(std::cin>>t.limit[i]>>t.modulus[i]>>a>>t.second[i])||t.limit[i]<0||t.limit[i]>=(I(1)<<30))return 4;
        t.longmod[i]=t.big(a);mx+=t.limit[i];
    }
    if(W(mx)*t.large>=(W(1)<<125))return 5;
    for(int u=0;u<2;++u){
        for(int i=0;i<t.n;++i)for(int j=0;j<=i;++j)if(!(std::cin>>t.form[u][i][j]))return 6;
        for(int j=0;j<t.n;++j){
            W bound=0;for(int i=j;i<t.n;++i)bound+=W(t.limit[i])*std::abs(t.form[u][i][j]);
            if(t.form[u][j][j]<=0||t.form[u][j][j]>=(I(1)<<30)||bound>=(W(1)<<51))return 7;
        }
    }
    int depth;const auto tic=std::clock();
    I bills[29][3]{};
    while(std::cin>>t.owner>>depth){
        if(depth<1||depth>t.n||t.owner<0||t.owner>=29)return 8;
        auto n0=t.nodes,l0=t.leaves,q0=t.queued;
        t.start(depth);
        auto *v=bills[t.owner];
        v[0]+=t.nodes-n0;v[1]+=t.leaves-l0;v[2]+=t.queued-q0;
    }
    for(int j=0;j<29;++j)if(bills[j][0]||bills[j][1]||bills[j][2])
        std::cout<<j<<" "<<bills[j][0]<<" "<<bills[j][1]<<" "<<bills[j][2]<<"\n";
    if(std::fclose(t.labels)||std::fclose(t.pending))return 9;
    std::cout<<t.nodes<<" "<<t.leaves<<" "<<t.queued<<" "<<double(std::clock()-tic)/CLOCKS_PER_SEC<<"\n";
}
