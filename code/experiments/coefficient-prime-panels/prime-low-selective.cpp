// Original signed fixed coordinates. Axis 0 has weight one, all other pairs weight two.
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <utility>
#include <vector>
using namespace std;
using Terms=vector<pair<int,int>>;
using Key=vector<int>;
struct Record {int q; Terms v;};
struct Solver {
    int p,d,h,cap,eta;
    vector<int> residue;
    vector<vector<pair<int,int>>> last;
    map<Key, Record> table;
    Terms current,eigen,partner;
    vector<int> word;
    uint64_t visited=0,coset_nodes=0,keys_queried=0,keys_collected=0,cached=0;
    bool stop_first;
    int mod(int v) { int r=v%p;return r<0?r+p:r;}
    bool accept(int grade) {
        if(!grade) return false;
        if(stop_first){eigen=current;return true;}
        Key k;
        for(auto [j,c]:current) if(j && c%2) k.push_back(j);
        if(k.empty()) return false;
        auto it=table.find(k);
        if(it==table.end()||it->second.q>grade)table[k]={grade,current};
        return false;
    }
    // List all increasing supports, using a syndrome lookup for the last term.
    bool prefixes(int pos,int used,int syndrome) {
        visited++;
        for(auto [j,c]:last[mod(-syndrome)]) {
            int q=used+2*c*c;
            if(j<pos||q>cap)continue;
            current.emplace_back(j,c);
            if(accept(q))return true;
            current.pop_back();
        }
        for(int a=1;used+2*a*a+2<=cap;a++)for(int j=pos;j<h-1;j++)for(int c:{-a,a}) {
            current.emplace_back(j,c);
            if(prefixes(j+1,used+2*a*a,mod(syndrome+c*residue[j])))return true;
            current.pop_back();
        }
        return false;
    }
    bool fixed_list(int limit,bool find_first) {
        cap=limit;stop_first=find_first;
        table.clear();last.assign(p,{});
        for(int j=1;j<h;j++)for(int a=1;2*a*a<=cap;a++)for(int c:{-a,a})
            last[mod(c*residue[j])].emplace_back(j,c);
        for(int a0=-int(sqrt(cap));a0*a0<=cap;a0++) {
            if(!find_first&&a0%2)continue;
            current.clear();
            if(a0)current.emplace_back(0,a0);
            if(a0&&mod(a0)==0&&accept(a0*a0))return true;
            if(prefixes(1,a0*a0,mod(a0)))return true;
        }
        return false;
    }
    bool even_terms(const vector<bool>& odd,int pos,int used,int syndrome) {
        coset_nodes++;
        // At these caps sqrt(cap)<p/2, so the centered axis is the unique possible one.
        int a0=mod(-syndrome);if(a0>p/2)a0-=p;
        if(!(a0%2)&&int64_t(used)+int64_t(a0)*a0<=cap) {
            partner=current;if(a0)partner.emplace_back(0,a0);return true;
        }
        for(int a=2;used+2*a*a<=cap;a+=2)for(int j=pos;j<h;j++)if(!odd[j])for(int c:{-a,a}){
            current.emplace_back(j,c);
            if(even_terms(odd,j+1,used+2*a*a,mod(syndrome+c*residue[j])))return true;
            current.pop_back();
        }
        return false;
    }
    bool odd_terms(const Key& k,const vector<bool>& odd,size_t i,int used,int syndrome) {
        coset_nodes++;
        if(i==k.size())return even_terms(odd,1,used,syndrome);
        int j=k[i],left=int(k.size()-i-1);
        for(int a=1;used+2*a*a+2*left<=cap;a+=2)for(int c:{-a,a}) {
            current.emplace_back(j,c);
            if(odd_terms(k,odd,i+1,used+2*a*a,mod(syndrome+c*residue[j])))return true;
            current.pop_back();
        }
        return false;
    }
    vector<int> ambient(const Terms& v) {
        vector<int> w(d);
        for(auto [j,c]:v){w[j]=c;if(j)w[d-j]=(j%2?1:-1)*c;}
        return w;
    }
    bool join(int g){
        fixed_list(2*g,false);
        keys_collected+=table.size();
        for(const auto& [k,rec]:table) {
            Key rev;for(auto it=k.rbegin();it!=k.rend();++it)rev.push_back(h-*it);
            auto it=table.find(rev);
            cap=4*g-rec.q;
            if(it!=table.end()) {cached++;if(it->second.q>cap)continue;partner=it->second.v;}
            else {
                if(cap<=2*g)continue;
                vector<bool> odd(h);for(int j:rev)odd[j]=true;current.clear();keys_queried++;
                if(!odd_terms(rev,odd,0,0,0))continue;
            }
            auto a=ambient(rec.v),b=ambient(partner);word.resize(d);
            int norm=0;
            for(int j=0;j<d;j++) {int twice=a[j]+(j>=h?b[j-h]:-b[j+h]);assert(twice%2==0);
                word[j]=twice/2;norm+=word[j]*word[j];}
            assert(norm==g);return true;
        }
        return false;
    }
    void run(){
        cin>>p>>d;h=d/2;residue.resize(h);
        assert((d==128||d==256) && p<100000 && p%(2*d)==d-1);
        for(auto&v:residue)cin>>v;
        assert(cin && residue[0]==1);
        for(eta=1;eta<=12;eta++)if(fixed_list(eta,true))break;
        if(eta>12){cout<<"0\n";return;}
        int g=(eta+1)/2;
        for(;g<eta;g++)if(join(g))break;
        if(g==eta)word=ambient(eigen);
        cout<<g<<" "<<eta<<' '<<visited<<' '<<keys_collected<<' '<<keys_queried<<' '<<coset_nodes<<' '<<cached<<'\n';
        for(int c:word)cout<<c<<" ";cout<<'\n';
    }
};
int main(){Solver engine;engine.run();}
