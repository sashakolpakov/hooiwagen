// Exact values only. Integer-ceiling parabola envelope; no saturation/pruning.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>
#include <cstdio>
using namespace std;
using Clock=chrono::steady_clock;
struct Counts {uint64_t offers=0,pops=0,queries=0,states=0,layers=0;};
string counts(const Counts& c){ostringstream s;s<<"{\"offered_parabolas\":"<<c.offers<<",\"hull_removals\":"<<c.pops<<",\"value_queries\":"<<c.queries<<",\"state_updates\":"<<c.states<<",\"completed_layers\":"<<c.layers<<"}";return s.str();}
int ceildiv(int a,int b){if(b<=0)throw runtime_error("bad denominator");return a>=0?(a+b-1)/b:a/b;}
void envelope(const vector<uint32_t>& cost,int X,bool positive,vector<uint16_t>& out,Counts& work){
    int centers[64],starts[64],ids[64],size=0;
    const int P=2*X+1;if(P>64)throw runtime_error("alphabet guard");
    for(int xi=P-1;xi>=(positive?X+1:0);--xi){
        ++work.offers;int c=X-xi,begin=numeric_limits<int>::min();
        while(size){int last=size-1;begin=ceildiv(int(cost[xi])+c*c-int(cost[ids[last]])-centers[last]*centers[last],2*(c-centers[last]));
            if(begin>starts[last])break;--size;++work.pops;}
        if(!size)begin=numeric_limits<int>::min();centers[size]=c;starts[size]=begin;ids[size]=xi;++size;
    }
    if(!size)throw runtime_error("empty alphabet");int active=0;
    for(int pi=0;pi<P;++pi){int p=pi-X;while(active+1<size&&starts[active+1]<=p)++active;
        uint32_t v=cost[ids[active]]+uint32_t((p-centers[active])*(p-centers[active]));
        if(v>65535)throw runtime_error("height guard");out[pi]=uint16_t(v);++work.queries;}
}
void publish(const string& path,const string& value,bool replace=false){
    string tmp=path+".tmp."+to_string(getpid());{ofstream f(tmp,ios::binary);f.exceptions(ios::badbit|ios::failbit);f<<value;f.flush();}
    if(replace){if(rename(tmp.c_str(),path.c_str()))throw runtime_error("rename");}
    else {if(link(tmp.c_str(),path.c_str()))throw runtime_error("exclusive publish");if(unlink(tmp.c_str()))throw runtime_error("unlink");}
}
void save_array(const string& path,const vector<uint16_t>& a){
    uint16_t test=1;if(*reinterpret_cast<unsigned char*>(&test)!=1)throw runtime_error("little endian required");
    string tmp=path+".tmp."+to_string(getpid());{ofstream f(tmp,ios::binary);f.exceptions(ios::badbit|ios::failbit);f.write(reinterpret_cast<const char*>(a.data()),a.size()*2);f.flush();}
    if(link(tmp.c_str(),path.c_str()))throw runtime_error("exclusive array publish");if(unlink(tmp.c_str()))throw runtime_error("array unlink");
}
struct Model {
    int n,Q,D,B,X,P,M;vector<int> U,V;vector<uint32_t> next;vector<int> neg;vector<uint16_t> local;
    Model(int nn,int qq,int dd,int bb,int xx,vector<int> uu,vector<int> vv):n(nn),Q(qq),D(dd),B(bb),X(xx),P(2*xx+1),M(1),U(uu),V(vv){
        for(int j=0;j<D;++j)M*=Q;
        if(D<1||D>6||Q>8||P>19||U.size()!=size_t(D+1)||V.size()!=size_t(D+1)||U[0]!=1)throw runtime_error("model guard");
        next.resize(size_t(M)*P);neg.resize(M);local.resize(Q*P);
        for(int a=0;a<Q;++a)for(int xi=0;xi<P;++xi){int x=xi-X,d=(1+2*V[0])*x-2*a;d=(d+Q)%(2*Q);if(d<0)d+=2*Q;d-=Q;
            if((x*x+d*d)%2)throw runtime_error("parity");local[a*P+xi]=(x*x+d*d)/2;}
        for(int s=0;s<M;++s){int digits[7]={},v=s,negative=0,power=1;for(int j=0;j<D;++j){digits[j]=v%Q;v/=Q;negative+=((Q-digits[j])%Q)*power;power*=Q;}neg[s]=negative;
            for(int xi=0;xi<P;++xi){int x=xi-X,ns=0;power=1;for(int r=0;r<D;++r){int z=digits[r+1]-U[r+1]*digits[0]+(V[0]*U[r+1]-V[r+1])*x;z%=Q;if(z<0)z+=Q;ns+=z*power;power*=Q;}next[size_t(s)*P+xi]=uint32_t(ns*P+xi);}}
    }
    size_t negative_index(size_t z)const{return size_t(neg[z/P])*P+(P-1-z%P);}
    uint32_t edge(int s,int pi,int xi)const{int sum=pi+xi-2*X;return sum*sum+local[(s%Q)*P+xi];}
};
vector<uint16_t> block(const Model& m,const vector<uint16_t>& h,Counts& work,Clock::time_point deadline,const function<void(int,const Counts&)>& checkpoint){
    vector<uint16_t> next(h.size()),cur(h.size()),row(m.P);vector<uint32_t> cost(m.P);
    for(size_t j=0;j<h.size();++j)next[j]=h[m.negative_index(j)];
    for(int layer=m.n-1;layer>=0;--layer){
        for(int s=0;s<m.M;++s){if((s&2047)==0&&Clock::now()>deadline)throw runtime_error("BUDGET");
            size_t base=size_t(s)*m.P;int local=(s%m.Q)*m.P;
            for(int xi=0;xi<m.P;++xi)cost[xi]=m.local[local+xi]+next[m.next[base+xi]];
            envelope(cost,m.X,layer==0,row,work);copy(row.begin(),row.end(),cur.begin()+base);++work.states;
        }
        next.swap(cur);++work.layers;checkpoint(layer,work);
    }return next;
}
string controls(){
    uint64_t controls=0,queries=0,path_count=0,closed=0;Counts work;
    for(int t=0;t<32;++t){int X=t%10,P=2*X+1;vector<uint32_t> cost(P);vector<uint16_t> out(P);
        for(int j=0;j<P;++j)cost[j]=(17*j*j+5*j+11*t)%97;
        for(bool positive:{false,true}){if(positive&&!X)continue;envelope(cost,X,positive,out,work);++controls;
            for(int pi=0;pi<P;++pi){uint32_t best=100000;for(int xi=positive?X+1:0;xi<P;++xi){int z=pi+xi-2*X;best=min(best,cost[xi]+uint32_t(z*z));}if(best!=out[pi])throw runtime_error("envelope control");++queries;}}
    }
    Model m(4,4,2,3,2,{1,1,1},{1,0,0});vector<uint16_t> h(m.M*m.P);for(size_t i=0;i<h.size();++i)h[i]=(7*(i/m.P)+3*(i%m.P)+1)%11;
    Counts tiny;auto got=block(m,h,tiny,Clock::now()+chrono::seconds(2),[](int,const Counts&){});
    for(int start=0;start<int(h.size());++start){uint32_t best=100000;
        function<void(int,int,int,uint32_t)> dfs=[&](int layer,int s,int pi,uint32_t energy){
            if(layer==m.n){++path_count;size_t end=size_t(s)*m.P+pi;best=min(best,energy+h[m.negative_index(end)]);
                if(end==m.negative_index(start)){++closed;if(int(got[start])-int(h[start])>int(energy))throw runtime_error("closed inequality");}return;}
            for(int xi=layer==0?m.X+1:0;xi<m.P;++xi){uint32_t z=m.next[size_t(s)*m.P+xi];dfs(layer+1,z/m.P,z%m.P,energy+m.edge(s,pi,xi));}};
        dfs(0,start/m.P,start%m.P,0);if(best!=got[start])throw runtime_error("block control");
    }
    if(!closed)throw runtime_error("vacuous closure control");ostringstream s;s<<"{\"status\":\"PASS\",\"envelope_controls\":"<<controls<<",\"direct_value_checks\":"<<queries<<",\"direct_paths\":"<<path_count<<",\"closed_paths\":"<<closed<<",\"envelope_work\":"<<counts(work)<<",\"tiny_block_work\":"<<counts(tiny)<<"}";return s.str();
}
int main(int argc,char** argv){
    if(argc!=4)return 2;const string out=argv[2];auto started=Clock::now();double limit=stod(argv[3]);auto deadline=started+chrono::duration_cast<Clock::duration>(chrono::duration<double>(limit));int completed=0,pass=0;Counts work;
    auto seconds=[&](){return chrono::duration<double>(Clock::now()-started).count();};
    auto checkpoint=[&](const string& status,int layer){ostringstream s;s.precision(17);s<<"{\"status\":\""<<status<<"\",\"completed_passes\":"<<completed<<",\"current_pass\":"<<pass<<",\"last_completed_layer\":"<<layer<<",\"work\":"<<counts(work)<<",\"seconds\":"<<seconds()<<"}";publish(out+"/backend_checkpoint.json",s.str(),true);};
    try{
        publish(out+"/controls.json",controls());ifstream input(argv[1]);int n,Q,D,B,X,passes;input>>n>>Q>>D>>B>>X>>passes;vector<int> U(D+1),V(D+1);for(auto&x:U)input>>x;for(auto&x:V)input>>x;
        if(!input||n!=16||Q!=8||B>47||passes!=4)throw runtime_error("main configuration");Model m(n,Q,D,B,X,U,V);
        {ostringstream s;s.precision(17);s<<"{\"residue_states\":"<<m.M<<",\"boundary_states\":"<<size_t(m.M)*m.P<<",\"transition_entries\":"<<m.next.size()<<",\"local_cost_entries\":"<<m.local.size()<<",\"seconds_including_controls\":"<<seconds()<<"}";publish(out+"/backend_setup.json",s.str());}
        vector<uint16_t> h(size_t(m.M)*m.P,0);vector<unsigned char> eligible;uint64_t eligible_count=0;
        for(pass=1;pass<=passes;++pass){work=Counts{};checkpoint("RUNNING",n);auto next=block(m,h,work,deadline,[&](int layer,const Counts&){checkpoint("RUNNING",layer);});
            if(pass==1){eligible.resize(h.size());for(size_t i=0;i<h.size();++i){eligible[i]=next[i]<=B;eligible_count+=eligible[i];}}
            int gap=numeric_limits<int>::max();uint16_t minimum=65535,maximum=0;
            for(size_t i=0;i<h.size();++i){minimum=min(minimum,next[i]);maximum=max(maximum,next[i]);if(eligible[i])gap=min(gap,int(next[i])-int(h[i]));}
            bool passing=eligible_count==0||gap>B;string name="pass_"+to_string(pass)+".u16";save_array(out+"/"+name,next);
            ostringstream s;s.precision(17);s<<"{\"pass\":"<<pass<<",\"array\":\""<<name<<"\",\"entries\":"<<next.size()<<",\"minimum\":"<<minimum<<",\"maximum\":"<<maximum<<",\"eligible_count\":"<<eligible_count<<",\"minimum_gap\":";
            if(eligible_count)s<<gap;else s<<"null";s<<",\"passing\":"<<(passing?"true":"false")<<",\"work\":"<<counts(work)<<",\"seconds\":"<<seconds()<<"}";publish(out+"/pass_"+to_string(pass)+".json",s.str());
            ++completed;h.swap(next);checkpoint(passing?"CERTIFIED":"PASS_COMPLETE",0);if(passing)break;
        }
        checkpoint(completed&&pass<=passes?"CERTIFIED":"UNKNOWN",0);return 0;
    }catch(const exception& e){string why=e.what();checkpoint(why=="BUDGET"?"BUDGET":"ERROR",-1);publish(out+"/backend_error.json","{\"kind\":\""+why+"\"}");return why=="BUDGET"?0:1;}
}
