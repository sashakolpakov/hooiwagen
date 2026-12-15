// Exact increasing-grade search for a signed-negacyclic residue kernel.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
struct Point { int x,y; };
struct Term { int i,c; };
class Search {
    int p,d;
    vector<Point> v;
    vector<int> shape, mags;
    vector<Term> left,right,answer;
    unordered_map<uint64_t,vector<Term>> table;
    int mod(int64_t x) const {x%=p;return x<0?x+p:x;}
    uint64_t key(int x,int y) const {return uint64_t(x)*p+y;}
    uint64_t add(uint64_t k,int pos,int coeff) const {
        return key(mod(int(k/p)+int64_t(coeff)*v[pos].x),mod(int(k%p)+int64_t(coeff)*v[pos].y));}
    void before(int pos,int end,int j,int count,uint64_t sum) {
        if(j==count) {
            for(int sign : {1,-1}) {left.push_back({end,sign*mags[j]});
                table.try_emplace(add(sum,end,sign*mags[j]),left);left.pop_back();}
            return;
        }
        for(int a=pos;a<=end-(count-j);++a)
            for(int sign : {1,-1}) {left.push_back({a,sign*mags[j]});
                before(a+1,end,j+1,count,add(sum,a,sign*mags[j]));left.pop_back();}
    }
    bool after(int pos,int j,uint64_t sum) {
        if(j==int(mags.size())) {
            const auto it=table.find(key(mod(-int(sum/p)),mod(-int(sum%p))));
            if(it==table.end())return false;
            answer={{0,shape[0]}};answer.insert(answer.end(),it->second.begin(),it->second.end());
            answer.insert(answer.end(),right.begin(),right.end());return true;
        }
        for(int a=pos;a<=d-(int(mags.size())-j);++a)
            for(int sign : {1,-1}) {right.push_back({a,sign*mags[j]});
                if(after(a+1,j+1,add(sum,a,sign*mags[j])))return true;
                right.pop_back();}
        return false;
    }
    bool split() {
        int l=mags.size()/2,r=mags.size()-l;
        if(!r) {if(shape[0]%p)return false;answer={{0,shape[0]}};return true;}
        table.clear();if(l==0)table.emplace(0,vector<Term>{});
        for(int cut=l+1;cut<=d-r;++cut) {
            if(l) before(1,cut-1,0,l-1,0);
            for(int sign : {1,-1}) {int c=sign*mags[l];right.push_back({cut,c});
                if(after(cut+1,l+1,add(key(shape[0]%p,0),cut,c)))return true;
                right.pop_back();}
        }return false;
    }
    bool partitions(int leftgrade,int maximum) {
        if(leftgrade==0){if(int(shape.size())>d)return false;
            mags.assign(shape.begin()+1,shape.end());sort(mags.begin(),mags.end());
            do {if(split())return true;}while(next_permutation(mags.begin(),mags.end()));return false;}
        for(int a=maximum;a>=1;--a)if(a*a<=leftgrade){shape.push_back(a);
            if(partitions(leftgrade-a*a,a))return true;shape.pop_back();}
        return false;
    }
public:
    void run(){int cap;cin>>p>>d>>cap;v.resize(d);for(auto &u:v)cin>>u.x>>u.y;
        for(int g=1;g<=cap;++g){int a=1;while((a+1)*(a+1)<=g)++a;
            if(partitions(g,a)){cout<<g;for(auto t:answer)cout<<' '<<t.i<<' '<<t.c;cout<<'\n';return;}
        }cout<<0<<'\n';}
};
int main(){Search search;search.run();}
