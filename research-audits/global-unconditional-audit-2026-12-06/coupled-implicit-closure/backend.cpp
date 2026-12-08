#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <new>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <unistd.h>
using Clock=std::chrono::steady_clock;
constexpr uint32_t INF=std::numeric_limits<uint32_t>::max();
constexpr uint64_t PREFIX_LIMIT=400000000ULL, BUFFER_LIMIT=192ULL*1024*1024;
struct Budget:std::runtime_error { using std::runtime_error::runtime_error; };
void require(bool c,const char* m){if(!c)throw std::runtime_error(m);}
bool bit(const std::vector<uint8_t>& a,uint32_t u){return (a[u>>3]>>(u&7))&1;}
void put(std::vector<uint8_t>& a,uint32_t u){a[u>>3]|=uint8_t(1u<<(u&7));}
void clear(std::vector<uint8_t>& a,uint32_t u){a[u>>3]&=uint8_t(~(1u<<(u&7)));}
void all_write(int fd,const void* value,size_t length){const char* p=static_cast<const char*>(value);
    while(length){ssize_t n=::write(fd,p,length);if(n<=0)throw std::runtime_error("file write failed");p+=n;length-=size_t(n);}}
std::string temporary(const std::string& path){return path+".tmp."+std::to_string(getpid());}
void publish(const std::string& tmp,const std::string& path,bool replace){
    if(replace)require(::rename(tmp.c_str(),path.c_str())==0,"checkpoint rename failed");
    else {require(::link(tmp.c_str(),path.c_str())==0,"exclusive publication failed");require(::unlink(tmp.c_str())==0,"temporary unlink failed");}}
void save_text(const std::string& path,const std::string& value,bool replace=false){
    std::string tmp=temporary(path);int fd=::open(tmp.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);require(fd>=0,"open output failed");
    all_write(fd,value.data(),value.size());require(::fsync(fd)==0,"fsync failed");require(::close(fd)==0,"close failed");publish(tmp,path,replace);}
void save_bits(const std::string& path,const std::vector<uint8_t>& a){
    std::string tmp=temporary(path);int fd=::open(tmp.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);require(fd>=0,"open bits failed");
    all_write(fd,a.data(),a.size());require(::fsync(fd)==0,"bits fsync failed");require(::close(fd)==0,"bits close failed");publish(tmp,path,false);}
void save_ranks(const std::string& path,const std::vector<uint32_t>& a){
    std::string tmp=temporary(path);int fd=::open(tmp.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);require(fd>=0,"open ranks failed");
    std::array<uint8_t,65536> buffer{};size_t used=0;
    for(uint32_t x:a){for(unsigned j=0;j<4;++j)buffer[used++]=uint8_t(x>>(8*j));
        if(used==buffer.size()){all_write(fd,buffer.data(),used);used=0;}}
    if(used)all_write(fd,buffer.data(),used);
    require(::fsync(fd)==0,"ranks fsync failed");require(::close(fd)==0,"ranks close failed");publish(tmp,path,false);}
std::string escaped(const std::string& value){std::string out;for(char c:value){if(c=='"'||c=='\\')out+='\\';if(c=='\n')out+="\\n";else out+=c;}return out;}
#define COUNTERS(X) X(boundary_indices) X(gate_states) X(value_reads) X(anchors) X(signed_nodes) \
 X(buffer_bytes) X(actions) X(prefix_attempts) X(prefixes) X(cut_actions) X(full_actions) \
 X(omitted_suffixes) X(retained_edges) X(visited_nodes) X(dfs_frames_max) X(tarjan_stack_max) \
 X(rank_fibers) X(cyclic_rank_fibers) X(ranked_nodes) X(matching_rank_nodes) X(matching_positive_nodes) \
 X(survivor_nodes) X(positive_survivors) X(self_negative_nodes) \
 X(zero_states_precomputed)
struct Counts {
#define DECLARE(name) uint64_t name=0;
    COUNTERS(DECLARE)
#undef DECLARE
    std::string json()const{std::ostringstream s;s<<"{";bool comma=false;
#define FIELD(name) if(comma)s<<",";comma=true;s<<"\""#name"\":"<<name;
        COUNTERS(FIELD)
#undef FIELD
        s<<"}";return s.str();}};
struct Frame {uint32_t node,action_index,length,residue;int32_t previous;uint32_t accumulated;};
static_assert(sizeof(Frame)==24,"declared frame allocation changed");
struct Engine {
    uint32_t n=0,Q=0,D=0,P=0,savedX=0,M=0,T=0,expectedA=0,N=0,X=9;
    std::array<int32_t,7> U{},V{};std::array<int32_t,6> b{};
    std::string out,stage="initialization",reason;bool complete=false;Counts c;
    Clock::time_point started=Clock::now();double limit=0,last_checkpoint=0;
    std::vector<uint8_t> positive,signed_nodes,active,rank_cyclic,zero_cost;
    std::vector<uint32_t> nodes,zero_next,index,low,rank,stack;
    std::vector<Frame> frames;uint32_t depth=0,stack_size=0;
    double seconds()const{return std::chrono::duration<double>(Clock::now()-started).count();}
    std::string report(const std::string& status="UNKNOWN")const{
        std::ostringstream s;s.precision(17);s<<"{\"status\":\""<<status<<"\",\"complete\":"<<(complete?"true":"false")
          <<",\"stage\":\""<<stage<<"\",\"reason\":\""<<escaped(reason)<<"\",\"threshold\":44,\"lower_bound\":"
          <<(complete&&c.survivor_nodes==0?45:34)<<",\"upper_bound\":45,\"seconds\":"<<seconds()
          <<",\"prefix_limit\":"<<PREFIX_LIMIT<<",\"buffer_limit\":"<<BUFFER_LIMIT<<",\"scan_block_bytes\":524288"
          <<",\"work\":"<<c.json()<<"}\n";return s.str();}
    void check(bool force=false){double now=seconds();if(now>limit)throw Budget("producer soft deadline");
        if(force||now-last_checkpoint>=1){save_text(out+"/backend_checkpoint.json",report(),true);last_checkpoint=now;}}
    void config(const std::string& path){std::ifstream in(path);require(bool(in),"parameters missing");
        in>>n>>Q>>D>>P>>savedX>>M>>T>>expectedA;for(auto& x:U)in>>x;for(auto& x:V)in>>x;
        require(bool(in),"parameter parse failed");require(n==16&&Q==8&&D==6&&P==19&&savedX==9&&M==262144&&T==44&&expectedA==1329427&&U[0]==1,"unsupported fixed parameters");
        N=M*P;for(uint32_t j=0;j<D;++j)b[j]=V[0]*U[j+1]-V[j+1];
        positive.resize((N+7)/8);signed_nodes.resize((N+7)/8);}
    uint32_t negative(uint32_t u)const{uint32_t s=u/P,z=0;for(uint32_t j=0;j<D;++j){uint32_t d=s&7;s>>=3;z|=((8-d)&7)<<(3*j);}return z*P+(P-1-u%P);}
    void scan(const std::array<std::string,4>& paths){
        stage="anchor_scan";check(true);std::array<std::ifstream,4> streams;
        for(unsigned k=0;k<4;++k){streams[k].open(paths[k],std::ios::binary);require(bool(streams[k]),"potential open failed");}
        std::array<std::array<uint8_t,131072>,4> buffers{};
        for(uint32_t offset=0;offset<N;offset+=65536){uint32_t count=std::min<uint32_t>(65536,N-offset);
            for(unsigned k=0;k<4;++k){streams[k].read(reinterpret_cast<char*>(buffers[k].data()),2*count);require(streams[k].gcount()==2*count,"short potential array");}
            auto value=[&](unsigned k,uint32_t j){return int(buffers[k][2*j])+(int(buffers[k][2*j+1])<<8);};
            for(uint32_t j=0;j<count;++j){++c.boundary_indices;++c.value_reads;int a=value(0,j);if(a>int(T))continue;
                ++c.gate_states;c.value_reads+=3;int bb=value(1,j),cc=value(2,j),dd=value(3,j);
                if(std::max({a,bb-a,cc-bb,dd-cc})<=int(T)){put(positive,offset+j);++c.anchors;}}
            check();
        }
        for(auto& stream:streams){char extra;stream.read(&extra,1);require(stream.gcount()==0,"long potential array");}
        require(c.anchors==expectedA,"anchor histogram disagreement");save_bits(out+"/anchors.bits",positive);
        stage="signed_nodes";
        for(uint32_t u=0;u<N;++u){if(bit(positive,u)){put(signed_nodes,u);put(signed_nodes,negative(u));}if((u&65535)==0)check();}
        for(uint32_t u=0;u<N;++u)if(bit(signed_nodes,u))++c.signed_nodes;
    }
    void allocate(){
        stage="graph_prepare";check(true);uint64_t bytes=(N+7)/8,vertices=c.signed_nodes;
        c.buffer_bytes=4*bytes+3*uint64_t(N)*sizeof(uint32_t)+2*vertices*sizeof(uint32_t)
                       +vertices*sizeof(Frame)+uint64_t(M)*(sizeof(uint32_t)+sizeof(uint8_t));
        if(c.buffer_bytes>BUFFER_LIMIT)throw Budget("192 MiB graph-buffer limit");
        require(vertices<=2*c.anchors&&vertices<N,"signed node size bound failed");
        active.resize(bytes);rank_cyclic.resize(bytes);index.assign(N,INF);low.resize(N);rank.assign(N,INF);
        nodes.resize(vertices);stack.resize(vertices);frames.resize(vertices);zero_next.resize(M);zero_cost.resize(M);
        uint32_t j=0;for(uint32_t u=0;u<N;++u)if(bit(signed_nodes,u))nodes[j++]=u;
        require(j==vertices,"node count mismatch");
        for(uint32_t s=0;s<M;++s){int32_t first=int32_t(s&7);uint32_t next=0;
            for(uint32_t h=0;h<D;++h){int32_t following=h+1<D?int32_t((s>>(3*(h+1)))&7):0;
                next|=(uint32_t(following-U[h+1]*first)&7)<<(3*h);}
            zero_next[s]=next;int32_t centered=first>=4?first-8:first;
            zero_cost[s]=uint8_t(2*centered*centered);++c.zero_states_precomputed;
            if((s&65535)==0)check();
        }
    }
    void visit(uint32_t u){
        require(depth<frames.size()&&stack_size<stack.size(),"bounded stack overflow");
        index[u]=low[u]=uint32_t(c.visited_nodes++);put(active,u);stack[stack_size++]=u;
        uint32_t flags=(bit(positive,u)?256u:0u)|(bit(positive,negative(u))?512u:0u);
        frames[depth++]={u,flags,0,0,0,0};c.dfs_frames_max=std::max<uint64_t>(c.dfs_frames_max,depth);
        c.tarjan_stack_max=std::max<uint64_t>(c.tarjan_stack_max,stack_size);
        if((c.visited_nodes&4095)==0)check();
    }
    bool next_edge(Frame& f,uint32_t& end){
        while(true){
            if(f.length==0){
                bool selected=false;int32_t x=0;
                while((f.action_index&255u)<2*X){uint32_t a=f.action_index&255u;++f.action_index;
                    x=a<X?int32_t(a)-int32_t(X):int32_t(a)-int32_t(X)+1;
                    if((x>0&&(f.action_index&256u))||(x<0&&(f.action_index&512u))){selected=true;break;}}
                if(!selected)return false;
                ++c.actions;++c.prefix_attempts;if(c.prefix_attempts>PREFIX_LIMIT)throw Budget("400M prefix attempt limit");
                uint32_t s=f.node/P;int32_t p=int32_t(f.node%P)-int32_t(savedX);
                int32_t d=int32_t(uint32_t((1+2*V[0])*x-2*int32_t(s&7)+8)&15)-8;
                require((x*x+d*d)%2==0,"energy parity failed");
                uint32_t next=0,z=zero_next[s];
                for(uint32_t j=0;j<D;++j)next|=(uint32_t(int32_t((z>>(3*j))&7)+b[j]*x)&7)<<(3*j);
                f.residue=next;f.previous=x;f.accumulated=uint32_t((p+x)*(p+x)+(x*x+d*d)/2);f.length=1;
            }else{
                ++c.prefix_attempts;if(c.prefix_attempts>PREFIX_LIMIT)throw Budget("400M prefix attempt limit");
                f.accumulated+=uint32_t(f.previous*f.previous)+zero_cost[f.residue];
                f.residue=zero_next[f.residue];f.previous=0;++f.length;
            }
            ++c.prefixes;uint32_t length=f.length,cost=f.accumulated;
            end=f.residue*P+uint32_t(f.previous+int32_t(savedX));
            if((c.prefixes&65535)==0)check();
            if(cost>T){++c.cut_actions;c.omitted_suffixes+=n-length;f.length=0;continue;}
            bool endpoint=bit(signed_nodes,end);
            if(length==n){++c.full_actions;f.length=0;}
            if(endpoint){++c.retained_edges;return true;}
        }
    }
    void traverse(){
        stage="tarjan";check(true);
        for(uint32_t root:nodes){
            if(index[root]!=INF)continue;
            visit(root);
            while(depth){
                uint32_t u=frames[depth-1].node,v=0;
                if(next_edge(frames[depth-1],v)){
                    require(bit(signed_nodes,v),"edge outside graph");
                    if(v==u)frames[depth-1].action_index|=1024u;
                    if(index[v]==INF){visit(v);continue;}
                    if(bit(active,v))low[u]=std::min(low[u],index[v]);
                    continue;
                }
                if(low[u]==index[u]){
                    uint32_t value=uint32_t(c.signed_nodes-1-c.rank_fibers),size=0;
                    while(true){require(stack_size>0,"empty Tarjan stack");uint32_t w=stack[--stack_size];
                        clear(active,w);rank[w]=value;++c.ranked_nodes;++size;if(w==u)break;}
                    if(size>1||(frames[depth-1].action_index&1024u)){put(rank_cyclic,value);++c.cyclic_rank_fibers;}
                    ++c.rank_fibers;
                }
                --depth;
                if(depth){uint32_t parent=frames[depth-1].node;low[parent]=std::min(low[parent],low[u]);}
            }
        }
        require(stack_size==0&&depth==0&&c.visited_nodes==c.signed_nodes&&c.ranked_nodes==c.signed_nodes,"incomplete Tarjan closure");
        require(c.actions==2*c.anchors*X,"action coverage failed");
        require(c.prefixes+c.omitted_suffixes==n*c.actions&&c.cut_actions+c.full_actions==c.actions,"cutoff coverage failed");
        require(c.prefix_attempts==c.prefixes,"prefix accounting failed");
        stage="survivors";check(true);
        for(uint32_t u:nodes){uint32_t v=negative(u);require(rank[u]<c.signed_nodes&&rank[v]<c.signed_nodes,"rank domain failed");
            if(u==v)++c.self_negative_nodes;
            if(rank[u]==rank[v]){
                ++c.matching_rank_nodes;if(bit(positive,u))++c.matching_positive_nodes;
                if(bit(rank_cyclic,rank[u])){++c.survivor_nodes;if(bit(positive,u))++c.positive_survivors;}
            }
            if((u&65535)==0)check();
        }
        check();save_ranks(out+"/ranks.u32",rank);complete=true;stage="complete";
    }
};

int main(int argc,char** argv){
    if(argc!=8){std::fprintf(stderr,"usage: backend parameters out seconds array1 array2 array3 array4\n");return 2;}
    Engine engine;engine.out=argv[2];engine.limit=std::stod(argv[3]);int code=0;std::string status="UNKNOWN";
    try{
        engine.config(argv[1]);std::array<std::string,4> paths={argv[4],argv[5],argv[6],argv[7]};
        engine.scan(paths);engine.allocate();engine.traverse();status=engine.c.survivor_nodes==0?"EXACT":"UNKNOWN";
    }catch(const Budget& e){engine.reason=e.what();engine.stage="BUDGET";}
     catch(const std::bad_alloc&){engine.reason="allocation failure";engine.stage="BUDGET";}
     catch(const std::exception& e){engine.reason=e.what();engine.stage="ERROR";status="FAIL";code=1;}
    try{save_text(engine.out+"/backend_result.json",engine.report(status));}
    catch(const std::exception& e){std::fprintf(stderr,"record error: %s\n",e.what());return 1;}
    return code;
}
