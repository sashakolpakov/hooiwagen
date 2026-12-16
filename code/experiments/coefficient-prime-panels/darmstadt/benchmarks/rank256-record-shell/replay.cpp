#include <algorithm>
#include <string>
#include <cstdint>
#include <cmath>
#include <iostream>
#include <vector>
using Z = int64_t;
using W = __int128_t;
static Z n, threshold, nodes=0, maxnodes;
static std::vector<std::vector<Z>> l;
static std::vector<Z> coeff,off;
static Z down(Z a,Z b){return a/b-(a%b<0);}
// In signed-half mode keep the sign whose last nonzero coefficient is positive.
static bool signed_half = false;
static void tree(int t,Z used,bool nonzero){
    if(++nodes>maxnodes){std::cerr<<"node guard\n";exit(4);}
    if(t<0){
        if(signed_half && !nonzero) return;
        for(Z c:coeff)std::cout<<c<<' ';
        std::cout<<'\n';
        return;
    }
    Z rem=threshold-used,root=static_cast<Z>(sqrtl(rem));
    while(W(root)*root>rem)--root;
    while(W(root+1)*(root+1)<=rem)++root;
    Z r=off[t],pivot=l[t][t];
    Z top=down(root-r,pivot),bottom=-down(root+r,pivot);
    if(signed_half && !nonzero) bottom=std::max<Z>(0,bottom);
    for(Z c=top;c>=bottom;--c){
        coeff[t]=c;
        if(c) for(int j=0;j<t;++j){
            W v=W(off[j])+W(c)*l[t][j];
            if(v>(W(1)<<55)||v<-(W(1)<<55)){std::cerr<<"range guard\n";exit(3);}
            off[j]=(Z)v;
        }
        Z residual=(Z)(W(c)*pivot+r);
        tree(t-1,used+residual*residual,nonzero || c != 0);
        if(c) for(int j=0;j<t;++j)off[j]=(Z)(W(off[j])-W(c)*l[t][j]);
    }
}
int main(int argc,char* argv[]){
    if(argc==2 && std::string(argv[1])=="--half") signed_half=true;
    else if(argc!=1) return 1;
    if(!(std::cin>>n>>threshold>>maxnodes)||n>256||n<1||threshold<0||threshold>(Z(1)<<60))return 1;
    l.assign(n,std::vector<Z>(n));coeff.resize(n);off.resize(n);
    for(int i=0;i<n;++i){for(int j=0;j<=i;++j)std::cin>>l[i][j];if(l[i][i]<=0)return 2;}
    tree(n-1,0,false);std::cerr<<nodes<<'\n';return 0;
}
