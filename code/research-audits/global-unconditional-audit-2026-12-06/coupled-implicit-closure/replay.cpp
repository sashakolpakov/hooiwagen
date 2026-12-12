// Independent complete edge streaming for a supplied monotone rank.
// No producer code, SCC routine, or stored edge list is used.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cerrno>
#include <cstdio>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

using Clock=std::chrono::steady_clock;
struct Budget:std::runtime_error{using std::runtime_error::runtime_error;};
static void need(bool b,const std::string& s){if(!b)throw std::runtime_error(s);}
static std::vector<uint8_t> bytes(const std::string& path,size_t n){
    std::ifstream f(path,std::ios::binary);need(bool(f),"open "+path);
    std::vector<uint8_t> a(n);f.read(reinterpret_cast<char*>(a.data()),n);
    need(size_t(f.gcount())==n,"short binary "+path);char c;
    need(!f.get(c),"long binary "+path);return a;
}
static uint16_t u16(const uint8_t* p){return uint16_t(p[0])|(uint16_t(p[1])<<8);}
static uint32_t u32(const uint8_t* p){return uint32_t(p[0])|(uint32_t(p[1])<<8)|(uint32_t(p[2])<<16)|(uint32_t(p[3])<<24);}
static bool bit(const std::vector<uint8_t>& a,uint32_t i){return (a[i>>3]>>(i&7))&1;}
static void setbit(std::vector<uint8_t>& a,uint32_t i){a[i>>3]|=uint8_t(1u<<(i&7));}
static int mod(int a,int q){int r=a%q;return r<0?r+q:r;}
static int floor_div(int a,int b){int q=a/b,r=a%b;return r<0?q-1:q;}
static void publish(const std::string& path,const std::string& data,bool checkpoint=false){
    std::string temp=path+".tmp."+std::to_string(getpid());
    int fd=open(temp.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);need(fd>=0,"exclusive temporary output");
    size_t done=0;
    while(done<data.size()){
        ssize_t count=write(fd,data.data()+done,data.size()-done);
        if(count<0&&errno==EINTR)continue;
        need(count>0,"output write");done+=size_t(count);
    }
    need(fsync(fd)==0,"output sync");need(close(fd)==0,"output close");
    if(checkpoint)need(rename(temp.c_str(),path.c_str())==0,"checkpoint publication");
    else{need(link(temp.c_str(),path.c_str())==0,"exclusive final publication");need(unlink(temp.c_str())==0,"temporary cleanup");}
}

struct Model{
    int n,Q,D,P,X,T;uint32_t M,N;uint64_t expected;
    std::vector<int> U,V;
    explicit Model(const std::string& path){
        std::ifstream f(path);need(bool(f),"parameters open");
        uint64_t mm;f>>n>>Q>>D>>P>>X>>mm>>T>>expected;
        need(bool(f),"parameters header");
        need(n==16&&Q==8&&D==6&&P==19&&X==9&&T==44,"fixed model");
        need(mm==262144&&mm*uint64_t(P)<std::numeric_limits<uint32_t>::max(),"state shape");
        M=uint32_t(mm);N=M*P;U.resize(D+1);V.resize(D+1);
        for(int& x:U)f>>x;for(int& x:V)f>>x;
        need(bool(f),"parameter coefficients");std::string extra;need(!(f>>extra),"extra parameters");
        need(U==std::vector<int>({1,1,1,1,1,1,1})&&V==std::vector<int>({3,2,4,2,3,0,0}),"fixed recurrence");
    }
    uint32_t negative_residue(uint32_t r)const{
        uint32_t v=0,power=1;for(int j=0;j<D;j++){v+=mod(-int(r%Q),Q)*power;r/=Q;power*=Q;}return v;
    }
    uint32_t negative(uint32_t i,const std::vector<uint32_t>& nr)const{
        return nr[i/P]*P+(P-1-i%P);
    }
    // Explicit minimization among the two nearest admissible y values.
    std::pair<uint32_t,int> step(uint32_t index,int x)const{
        uint32_t r=index/P;int p=int(index%P)-X;
        int digits[6];for(int j=0;j<D;j++){digits[j]=r%Q;r/=Q;}
        int residue=mod(V[0]*x-digits[0],Q);
        int q=floor_div(-x-2*residue,2*Q);
        int y0=residue+Q*q,y1=y0+Q;
        auto energy=[&](int y){return (x+y)*(x+y)+y*y;};
        int y=energy(y0)<=energy(y1)?y0:y1;
        need(mod(digits[0]+y-V[0]*x,Q)==0,"admissible y");
        uint32_t out=0,power=1;
        for(int j=0;j<D;j++){
            int value=(j+1<D?digits[j+1]:0)+U[j+1]*y-V[j+1]*x;
            out+=mod(value,Q)*power;power*=Q;
        }
        return {out*P+x+X,(p+x)*(p+x)+energy(y)};
    }
};

int main(int argc,char** argv){
    const auto start=Clock::now();
    try{
        need(argc==7,"usage: replay parameters anchors ranks array_directory output seconds");
        Model m(argv[1]);double cap=std::stod(argv[6]);need(cap>0,"positive time allowance");
        const auto check_time=[&](){if(std::chrono::duration<double>(Clock::now()-start).count()>=cap)throw Budget("independent stream time limit");};
        auto positive=bytes(argv[2],(m.N+7)/8);
        if(m.N%8)need((positive.back()>>(m.N%8))==0,"bitset padding");
        uint64_t positive_count=0,scalar_reads=0,gate_states=0;uint32_t example=0;
        {
            std::vector<std::vector<uint8_t>> h;
            for(int j=1;j<=4;j++)h.push_back(bytes(std::string(argv[4])+"/pass_"+std::to_string(j)+".u16",2ull*m.N));
            for(uint32_t i=0;i<m.N;i++){
                int prior=0,gap=std::numeric_limits<int>::min();
                for(int j=0;j<4;j++){int value=u16(&h[j][2ull*i]);if(j==0&&value<=m.T)gate_states++;
                    gap=std::max(gap,value-prior);prior=value;scalar_reads++;}
                bool yes=gap<=m.T;need(bit(positive,i)==yes,"anchor membership at "+std::to_string(i));
                if(yes){if(!positive_count)example=i;positive_count++;}
                if((i&65535)==0)check_time();
            }
        }
        need(positive_count==m.expected,"complete histogram count");
        publish(std::string(argv[5])+".checkpoint",std::string("{\"phase\":\"anchors_complete\",\"positive_anchors\":")+std::to_string(positive_count)+",\"scalar_reads\":"+std::to_string(scalar_reads)+"}\n",true);
        std::vector<uint32_t> neg(m.M),zero_next(m.M);std::vector<uint8_t> zero_cost(m.M);
        for(uint32_t r=0;r<m.M;r++){
            neg[r]=m.negative_residue(r);auto z=m.step(r*m.P+m.X,0);
            need(z.second>=0&&z.second<=255,"zero cost range");
            zero_next[r]=z.first/m.P;zero_cost[r]=uint8_t(z.second);
        }
        for(uint32_t r=0;r<m.M;r++){
            need(neg[neg[r]]==r,"residue negation");
            need(zero_next[neg[r]]==neg[zero_next[r]]&&zero_cost[neg[r]]==zero_cost[r],"zero sign symmetry");
        }
        auto signed_set=positive;
        for(uint32_t i=0;i<m.N;i++)if(bit(positive,i))setbit(signed_set,m.negative(i,neg));
        uint64_t nodes=0;for(uint32_t i=0;i<m.N;i++)nodes+=bit(signed_set,i);
        std::vector<uint32_t> ranks(m.N);
        {auto raw=bytes(argv[3],4ull*m.N);for(uint32_t i=0;i<m.N;i++)ranks[i]=u32(&raw[4ull*i]);}
        uint64_t survivors=0,positive_survivors=0,selfnegative=0,fibers=0;
        uint64_t matching_nodes=0,matching_positive=0,cyclic_fibers=0;
        std::vector<uint8_t> used_rank(nodes,0);
        uint32_t survivor_example=std::numeric_limits<uint32_t>::max();
        for(uint32_t i=0;i<m.N;i++){
            if(!bit(signed_set,i)){need(ranks[i]==0xffffffffu,"outside rank sentinel");continue;}
            need(ranks[i]<nodes,"rank domain");if(!used_rank[ranks[i]]){used_rank[ranks[i]]=1;fibers++;}
            uint32_t ni=m.negative(i,neg);
            need(bit(signed_set,ni),"signed domain closure");selfnegative+=(i==ni);
            if(ranks[i]==ranks[ni]){matching_nodes++;matching_positive+=bit(positive,i);}
        }
        uint64_t actions=0,prefixes=0,cut=0,full=0,omitted=0,edges=0,equal_edges=0;
        uint32_t first_u=0xffffffffu,first_v=0xffffffffu;int first_x=0,first_length=0,first_cost=0;
        const int action_bound=9;
        auto progress=[&](uint32_t next_state){
            std::ostringstream o;o<<"{\"phase\":\"edge_stream\",\"next_state\":"<<next_state
              <<",\"actions\":"<<actions<<",\"prefixes\":"<<prefixes<<",\"cut_actions\":"<<cut
              <<",\"full_actions\":"<<full<<",\"omitted_suffixes\":"<<omitted<<",\"retained_edges\":"<<edges
              <<",\"seconds\":"<<std::chrono::duration<double>(Clock::now()-start).count()<<"}\n";
            publish(std::string(argv[5])+".checkpoint",o.str(),true);
        };
        for(uint32_t u=0;u<m.N;u++){
            if(!bit(signed_set,u))continue;
            bool pos=bit(positive,u),minus=bit(positive,m.negative(u,neg));
            for(int x=-action_bound;x<=action_bound;x++){
                if(x==0||(x>0&&!pos)||(x<0&&!minus))continue;
                actions++;auto first=m.step(u,x);uint32_t v=first.first;int total=first.second;
                for(int length=1;length<=m.n;length++){
                    prefixes++;if(prefixes>400000000ull)throw Budget("prefix limit");
                    if(total>m.T){cut++;omitted+=m.n-length;break;}
                    if(bit(signed_set,v)){
                        need(ranks[u]<=ranks[v],"decreasing edge rank");edges++;equal_edges+=(ranks[u]==ranks[v]);
                        if(ranks[u]==ranks[v])used_rank[ranks[u]]|=2;
                        if(first_u==0xffffffffu){first_u=u;first_v=v;first_x=x;first_length=length;first_cost=total;}
                    }
                    if(length==m.n){full++;break;}
                    uint32_t r=v/m.P;int p=int(v%m.P)-m.X;
                    total+=p*p+zero_cost[r];v=zero_next[r]*m.P+m.X;
                }
                if((actions&65535)==0)check_time();
            }
            if((u&65535)==0){progress(u+1);check_time();}
        }
        need(actions==2*positive_count*action_bound,"complete action count");
        need(cut+full==actions&&prefixes+omitted==uint64_t(m.n)*actions,"cutoff coverage");
        for(uint8_t flags:used_rank)cyclic_fibers+=bool(flags&2);
        for(uint32_t i=0;i<m.N;i++)if(bit(signed_set,i)){
            uint32_t ni=m.negative(i,neg);
            if(ranks[i]==ranks[ni]&&(used_rank[ranks[i]]&2)){
                survivors++;positive_survivors+=bit(positive,i);
                if(survivor_example==0xffffffffu)survivor_example=i;
            }
        }
        check_time();
        std::ostringstream out;
        out<<"{\n\"status\":\"PASS\",\"complete\":true,\"positive_anchors\":"<<positive_count
           <<",\"signed_nodes\":"<<nodes<<",\"scalar_reads\":"<<scalar_reads
           <<",\"gate_states\":"<<gate_states<<",\"rank_fibers\":"<<fibers
           <<",\"cyclic_rank_fibers\":"<<cyclic_fibers
           <<",\"matching_rank_nodes\":"<<matching_nodes<<",\"matching_positive_nodes\":"<<matching_positive
           <<",\"positive_survivors\":"<<positive_survivors
           <<",\"rank_values_checked\":"<<m.N<<",\"survivors\":"<<survivors
           <<",\"self_negative_nodes\":"<<selfnegative<<",\"survivor_example\":"<<survivor_example
           <<",\"actions\":"<<actions<<",\"prefixes\":"<<prefixes<<",\"cut_actions\":"<<cut
           <<",\"full_actions\":"<<full<<",\"omitted_suffixes\":"<<omitted
           <<",\"retained_edges\":"<<edges<<",\"equal_rank_edges\":"<<equal_edges
           <<",\"anchor_example\":"<<example
           <<",\"first_edge\":["<<first_u<<","<<first_x<<","<<first_length<<","<<first_v<<","<<first_cost<<"]"
           <<",\"seconds\":"<<std::chrono::duration<double>(Clock::now()-start).count()<<"\n}\n";
        progress(m.N);publish(argv[5],out.str());
        return 0;
    }catch(const Budget& e){std::cerr<<e.what()<<"\n";return 3;}
    catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
