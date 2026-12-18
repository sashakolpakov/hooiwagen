#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
using namespace std;
using i64=int64_t;
constexpr int n=70;
struct Search {
    int S, cap, A[n][n]={}, x[n]={}, bound[n]={}, imax[n]={};
    i64 d[n], e[n], nodes=0, leaves=0, limit;
    void visit(int i, i64 left, i64 orbit, bool sign) {
        if (++nodes>limit) { cerr<<"node limit "<<nodes<<"\n"; exit(2); }
        if ((nodes & ((i64(1)<<26)-1))==0) cerr<<"progress "<<nodes<<" "<<leaves<<"\n";
        if(i<0){
            ++leaves;for(auto a:x) cout<<a<<' ';cout<<'\n';return;
        }
        int off=0;
        for(int j=i+1;j<n;j++) off+=A[i][j]*x[j];
        const auto child=[&](int z,int r){
            if(abs(r)>imax[i])return false;
            i64 r2=i64(r)*r, c=r2*d[i], h=r2*e[i];
            if(c>left || h>orbit)return false;
            if(abs(z)<=bound[i] && (sign||z>=0)){
                x[i]=z; visit(i-1,left-c,orbit-h,sign||z!=0);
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
        if(!cin||S!=32768||cap>5000000||cap<=0)exit(3);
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
        cerr<<nodes<<' '<<leaves<<'\n';
    }
};
int main(){Search s;s.run();}
