// Reverse-order traversal of one exact lower Gram for the full 112-row frame.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using Int = int64_t;
using Wide = __int128;
constexpr int h=48, rank0=112;
using V = std::array<Int,rank0>;
Int floorq(Int a,Int b){return a/b-(a%b<0);}
Int sqrtq(Int q){
    Int r=std::sqrt((long double)q);
    while(Wide(r+1)*(r+1)<=q)++r;
    while(Wide(r)*r>q)--r;
    return r;
}
Int get(Int lim){Int a;if(!(std::cin>>a)||a<=-lim||a>=lim)std::exit(2);return a;}
struct Tree{
    std::array<V,rank0> T{};
    V off{},z{};
    Int nodes=0,leaves=0,id=0;
    void visit(int j,Int left){
        if(++nodes>6000000)std::exit(3);
        if(j<0){++leaves;std::cout<<"leaf "<<id;for(int k=0;k<h;k++)std::cout<<" "<<z[k];std::cout<<"\n";return;}
        Wide a=off[j];
        for(int i=j+1;i<h;i++)a+=Wide(T[i][j])*z[i];
        if(a<=-(Wide(1)<<56)||a>=(Wide(1)<<56))std::exit(4);
        Int center=Int(a),d=T[j][j],r=sqrtq(left);
        if(d<=0)std::exit(5);
        Int lo=-floorq(r+center,d),hi=floorq(r-center,d);
        if(lo<=-(Int(1)<<28)||hi>=(Int(1)<<28))std::exit(6);
        for(Int v=hi;v>=lo;--v){
            Wide err=a+Wide(v)*d;if(err*err>left)std::exit(7);
            z[j]=v;visit(j-1,left-Int(err*err));
        }
    }
};
int main(){
    std::ios::sync_with_stdio(false);
    Int C=get(Int(1)<<62),count=get(100000);if(C<0||count<1)return 1;
    Tree tree;
    for(int i=0;i<rank0;i++)for(int j=0;j<=i;j++)tree.T[i][j]=get(Int(1)<<40);
    for(int id=0;id<count;id++){
        tree.id=id;tree.nodes=tree.leaves=0;tree.off.fill(0);
        int k=get(3);if(k<0)return 8;
        for(int u=0;u<k;u++){
            int ix=get(64);Int v=get(65536);
            if(ix<0)return 9;
            for(int j=0;j<rank0;j++)tree.off[j]+=v*tree.T[ix+h][j];
        }
        Wide left=C;
        for(int i=h;i<rank0;i++)left-=Wide(tree.off[i])*tree.off[i];
        if(left>=0)tree.visit(h-1,Int(left));
        std::cout<<"done "<<id<<" "<<tree.nodes<<" "<<tree.leaves<<"\n";
    }
}
