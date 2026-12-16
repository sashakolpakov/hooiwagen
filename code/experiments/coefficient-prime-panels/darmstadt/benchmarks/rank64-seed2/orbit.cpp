#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
using namespace std;
using i64=int64_t;
constexpr int n=64;
struct Search {
    int shard=0, shardcount=1;
    int S, cap, A[n][n]={}, x[n]={}, bound[n]={}, imax[n]={};
    int suffix[n][n+1]={}, right[n]={};
    i64 d[n], e[n], upper_nodes=0, nodes=0, leaves=0, limit;
    void visit(int i, i64 left, i64 orbit, bool sign) {
        // Partition by the first eleven (high-index) coordinates. The partition
        // only removes whole subtrees. Updating right[] before every following
        // visit refreshes any cached suffix modified by an omitted branch.
        if(i>52)++upper_nodes;
        if (i==52) {
            uint64_t h=1469598103934665603ULL;
            for(int j=53;j<64;j++) h=(h^uint64_t(int64_t(x[j])))*1099511628211ULL;
            if(int(h%shardcount)!=shard){ right[i]=max(right[i],63);return;}
        }
        if (++nodes>limit) { cerr<<"node limit "<<nodes<<"\n"; exit(2); }
        if(i<0){
            ++leaves;for(auto a:x) cout<<a<<' ';cout<<'\n';return;
        }
        const int h=right[i];
        // Higher changes reach each lower cache even if this node has no child.
        if(i>0)right[i-1]=max(right[i-1],max(i,h));
        right[i]=i;
        int off=suffix[i][max(i+1,h+1)];
        for(int j=h;j>i;--j) suffix[i][j]=off+=A[i][j]*x[j];
        off=suffix[i][i+1];
        const auto child=[&](int z,int r){
            if(abs(r)>imax[i])return false;
            i64 r2=i64(r)*r, c=r2*d[i], h=r2*e[i];
            if(c>left || h>orbit)return false;
            if(abs(z)<=bound[i] && (sign||z>=0)){
                x[i]=z; if(i>0)right[i-1]=max(right[i-1],i); visit(i-1,left-c,orbit-h,sign||z!=0);
            }
            return true;
        };
        int near=(S/2-off)/S; if((S/2-off)%S<0)--near;
        int r=off+near*S;
        if(!child(near,r))return;
        for(int t=1;child(near+t,r+t*S);++t){}
        if(sign)for(int t=1;child(near-t,r-t*S);++t){}
    }
    void run(){
        cin>>S>>cap>>limit;
        for(auto &j:d)cin>>j;
        for(auto &j:e)cin>>j;
        for(auto &j:bound)cin>>j;
        for(auto &r:A)for(auto &v:r)cin>>v;
        if(!cin||S!=32768||cap>6000000||cap<=0)exit(3);
        const i64 budget=i64(S)*S*cap;
        for(int i=0;i<n;i++){
            i64 s=0;
            for(int j=i+1;j<n;j++) s+=i64(abs(A[i][j]))*bound[j];
            if(s>(1<<29)|| d[i]<=0||e[i]<0||bound[i]<0||A[i][i]!=S)exit(4);
            i64 w=max(d[i],e[i]);
            imax[i]=sqrt(double(budget/w))+1;
            while(i64(imax[i])*imax[i]>budget/w) --imax[i];
            while(i64(imax[i]+1)*(imax[i]+1)<=budget/w) ++imax[i];
            if(imax[i]>(1<<28))exit(5);
        }
        visit(n-1,budget,budget,false);
        cerr<<nodes<<' '<<leaves<<' '<<upper_nodes<<'\n';
    }
};
int main(int argc,char** argv){Search s;if(argc!=3)return 2;s.shard=atoi(argv[1]);s.shardcount=atoi(argv[2]);if(s.shard<0||s.shard>=s.shardcount)return 2;s.run();}
