// Independent replay: explicit y minimization and rational line intersections.
// Never imports or includes the producer. All completed arrays are compared.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Time=chrono::steady_clock;
struct Work{uint64_t offers=0,removals=0,queries=0,states=0,layers=0;};
void require(bool b,const char* why){if(!b)throw runtime_error(why);}
int floor_div(int a,int b){int q=a/b,r=a%b;return q-(r<0);}
int mod(int a,int b){int z=a%b;return z<0?z+b:z;}
struct Ratio{int64_t num=0,den=1;bool minus_infinity=false;};
bool leq(const Ratio&a,const Ratio&b){if(a.minus_infinity)return true;if(b.minus_infinity)return false;return a.num*b.den<=b.num*a.den;}
bool leq_int(const Ratio&a,int p){return a.minus_infinity||a.num<=int64_t(p)*a.den;}
// Compare exact real breakpoints; integer-ceiling bookkeeping below is separate.
void transform(const vector<uint32_t>&v,int X,bool first,vector<uint16_t>&answer,Work&w){
    const int P=2*X+1;int ids[64],count=0;Ratio cut[64];
    for(int i=P-1;i>=(first?X+1:0);--i){
        int center=X-i;Ratio r{0,1,true};
        while(count){int j=ids[count-1],old=X-j;
            r={int64_t(v[i])+int64_t(center)*center-int64_t(v[j])-int64_t(old)*old,2LL*(center-old),false};
            if(!leq(r,cut[count-1]))break;--count;
        }
        if(!count)r={0,1,true};ids[count]=i;cut[count]=r;++count;
    }
    require(count>0,"empty action set");int active=0;
    for(int p=-X;p<=X;++p){while(active+1<count&&leq_int(cut[active+1],p))++active;
        int x=ids[active]-X;uint32_t z=v[ids[active]]+uint32_t((p+x)*(p+x));
        require(z<=65535,"replay overflow");answer[p+X]=uint16_t(z);++w.queries;
    }
    // Exact producer-count replay only; never used for the values above.
    int ci[64],start[64],used=0;
    for(int i=P-1;i>=(first?X+1:0);--i){++w.offers;int begin=numeric_limits<int>::min();
        while(used){int j=ci[used-1],a=X-i,b=X-j;
            int numerator=int(v[i])+a*a-int(v[j])-b*b;
            begin=-floor_div(-numerator,2*(a-b));
            if(begin>start[used-1])break;--used;++w.removals;
        }
        if(!used)begin=numeric_limits<int>::min();ci[used]=i;start[used]=begin;++used;
    }
}
struct Graph{
    int n,Q,D,X,P,M=1;vector<int>U,V,neg;vector<uint32_t>successor;vector<uint16_t>cost;
    Graph(int nn,int q,int d,int x,vector<int>u,vector<int>v):n(nn),Q(q),D(d),X(x),P(2*x+1),U(u),V(v){
        require(D>0&&D<=6&&Q<=8&&P<=19&&U[0]==1,"replay model bound");
        for(int j=0;j<D;++j)M*=Q;neg.resize(M);successor.resize(size_t(M)*P);cost.resize(Q*P);
        vector<int>ychoice(Q*P);
        for(int r=0;r<Q;++r)for(int p=0;p<P;++p){int xx=p-X,y0=mod(V[0]*xx-r,Q),k=floor_div(-xx-2*y0,2*Q);
            int y=y0+k*Q,z=y+Q;
            int a=(xx+y)*(xx+y)+y*y,b=(xx+z)*(xx+z)+z*z;
            if(b<a){y=z;a=b;}require(a>=0&&a<=65535,"local height");cost[r*P+p]=a;ychoice[r*P+p]=y;
        }
        for(int s=0;s<M;++s){int digits[7]={},z=s,minus=0,pow=1;
            for(int j=0;j<D;++j){digits[j]=z%Q;z/=Q;minus+=mod(-digits[j],Q)*pow;pow*=Q;}neg[s]=minus;
            for(int xi=0;xi<P;++xi){int xx=xi-X,yy=ychoice[digits[0]*P+xi],next=0;pow=1;
                require(mod(digits[0]+yy-V[0]*xx,Q)==0,"current syndrome");
                for(int j=0;j<D;++j){int digit=mod(digits[j+1]+U[j+1]*yy-V[j+1]*xx,Q);next+=pow*digit;pow*=Q;}
                successor[size_t(s)*P+xi]=uint32_t(size_t(next)*P+xi);
            }
        }
    }
    size_t opposite(size_t a)const{return size_t(neg[a/P])*P+(P-1-a%P);}
    uint32_t edge(int s,int p,int x)const{int z=p+x-2*X;return z*z+cost[(s%Q)*P+x];}
};
vector<uint16_t> apply(const Graph&m,const vector<uint16_t>&old,Work&w,Time::time_point deadline){
    vector<uint16_t>a(old.size()),b(old.size()),row(m.P);vector<uint32_t>t(m.P);
    for(size_t i=0;i<a.size();++i)a[i]=old[m.opposite(i)];
    for(int layer=m.n-1;layer>=0;--layer){
        for(int s=0;s<m.M;++s){if((s&2047)==0)require(Time::now()<deadline,"replay deadline");
            size_t at=size_t(s)*m.P;for(int x=0;x<m.P;++x)t[x]=m.cost[(s%m.Q)*m.P+x]+a[m.successor[at+x]];
            transform(t,m.X,layer==0,row,w);copy(row.begin(),row.end(),b.begin()+at);++w.states;
        }a.swap(b);++w.layers;
    }return a;
}
string work_json(const Work&w){ostringstream s;s<<"{\"offered_parabolas\":"<<w.offers<<",\"hull_removals\":"<<w.removals<<",\"value_queries\":"<<w.queries<<",\"state_updates\":"<<w.states<<",\"completed_layers\":"<<w.layers<<"}";return s.str();}
string tiny_controls(Time::time_point deadline){
    uint64_t transforms=0,queries=0,paths=0,closed=0;Work w;
    for(int t=0;t<32;++t){int X=t%10,P=2*X+1;vector<uint32_t>v(P);vector<uint16_t>out(P);
        for(int j=0;j<P;++j)v[j]=(17*j*j+5*j+11*t)%97;
        for(int first=0;first<2;++first){if(first&&X==0)continue;transform(v,X,first,out,w);++transforms;
            for(int p=0;p<P;++p){uint32_t best=UINT32_MAX;for(int x=first?X+1:0;x<P;++x){int z=p+x-2*X;best=min(best,v[x]+uint32_t(z*z));}
                require(out[p]==best,"rational envelope control");++queries;}
        }
    }
    Graph m(4,4,2,2,{1,1,1},{1,0,0});vector<uint16_t>h(m.M*m.P);
    for(size_t i=0;i<h.size();++i)h[i]=(7*(i/m.P)+3*(i%m.P)+1)%11;
    Work tw;auto got=apply(m,h,tw,deadline);
    for(int initial=0;initial<int(h.size());++initial){uint32_t best=UINT32_MAX;
        function<void(int,int,int,uint32_t)>visit=[&](int k,int s,int p,uint32_t energy){
            if(k==m.n){++paths;size_t last=size_t(s)*m.P+p;best=min(best,energy+h[m.opposite(last)]);
                if(last==m.opposite(initial)){++closed;require(int(got[initial])-int(h[initial])<=int(energy),"closed inequality");}return;}
            for(int x=k==0?m.X+1:0;x<m.P;++x){uint32_t next=m.successor[size_t(s)*m.P+x];visit(k+1,next/m.P,next%m.P,energy+m.edge(s,p,x));}
        };visit(0,initial/m.P,initial%m.P,0);require(best==got[initial],"nonconstant terminal control");
    }
    require(closed>0,"vacuous small closure");ostringstream s;s<<"{\"status\":\"PASS\",\"envelope_controls\":"<<transforms<<",\"direct_value_checks\":"<<queries<<",\"direct_paths\":"<<paths<<",\"closed_paths\":"<<closed<<",\"envelope_work\":"<<work_json(w)<<",\"tiny_block_work\":"<<work_json(tw)<<"}";return s.str();
}
vector<uint16_t> read_array(const string&path,size_t size){
    ifstream in(path,ios::binary);require(bool(in),"missing completed array");vector<unsigned char>bytes(2*size);in.read(reinterpret_cast<char*>(bytes.data()),bytes.size());
    require(size_t(in.gcount())==bytes.size()&&in.peek()==EOF,"array size mismatch");vector<uint16_t>a(size);
    for(size_t j=0;j<size;++j)a[j]=uint16_t(bytes[2*j])+uint16_t(bytes[2*j+1])*256;return a;
}
int main(int argc,char**argv){
    if(argc!=5)return 2;auto start=Time::now();auto deadline=start+chrono::duration_cast<Time::duration>(chrono::duration<double>(stod(argv[4])));
    try{ifstream cfg(argv[1]);int n,Q,D,B,X,passes;cfg>>n>>Q>>D>>B>>X>>passes;require(bool(cfg)&&passes==4,"configuration");
        vector<int>U(D+1),V(D+1);for(int&x:U)cfg>>x;for(int&x:V)cfg>>x;require(bool(cfg),"configuration coefficients");
        int completed=stoi(argv[3]);require(0<=completed&&completed<=passes,"completed count");string directory=argv[2];
        string controls=tiny_controls(deadline);Graph m(n,Q,D,X,U,V);vector<uint16_t>h(size_t(m.M)*m.P,0);vector<unsigned char>eligible;uint64_t elig=0;
        ostringstream report;report.precision(17);report<<"{\"status\":\"PASS\",\"controls\":"<<controls<<",\"passes\":[";
        for(int k=1;k<=completed;++k){Work w;auto next=apply(m,h,w,deadline);auto saved=read_array(directory+"/pass_"+to_string(k)+".u16",next.size());
            require(next==saved,"completed potential mismatch");if(k==1){eligible.resize(h.size());for(size_t j=0;j<h.size();++j){eligible[j]=next[j]<=B;elig+=eligible[j];}}
            int gap=INT32_MAX;uint16_t low=65535,high=0;
            for(size_t j=0;j<h.size();++j){low=min(low,next[j]);high=max(high,next[j]);if(eligible[j])gap=min(gap,int(next[j])-int(h[j]));}
            bool ok=elig==0||gap>B;if(k>1)report<<",";report<<"{\"pass\":"<<k<<",\"entries\":"<<next.size()<<",\"minimum\":"<<low<<",\"maximum\":"<<high<<",\"eligible_count\":"<<elig<<",\"minimum_gap\":";
            if(elig)report<<gap;else report<<"null";report<<",\"passing\":"<<(ok?"true":"false")<<",\"work\":"<<work_json(w)<<"}";
            require(!ok||k==completed,"continued after passing certificate");h.swap(next);
        }
        report<<"],\"seconds\":"<<chrono::duration<double>(Time::now()-start).count()<<"}";cout<<report.str()<<"\n";return 0;
    }catch(const exception&e){cerr<<e.what()<<"\n";return 1;}
}
