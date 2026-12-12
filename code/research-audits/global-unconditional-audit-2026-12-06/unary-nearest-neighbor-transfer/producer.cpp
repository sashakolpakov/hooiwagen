// Complete unpruned nearest-neighbor Bellman tables. No historical runtime dependency.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <cerrno>
#include <fcntl.h>
#include <unistd.h>
namespace fs=std::filesystem;
static constexpr int64_t INF=std::numeric_limits<int64_t>::max();
static constexpr uint32_t NONE=std::numeric_limits<uint32_t>::max();
static uint64_t serial_number=0;
static void need(bool b,const char* s){if(!b)throw std::runtime_error(s);}
static std::string quote(const std::string&s){std::ostringstream o;o<<'"';for(unsigned char c:s){if(c=='"'||c=='\\')o<<'\\'<<c;else if(c<32)o<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;else o<<c;}o<<'"';return o.str();}
static void atomic_bytes(const fs::path&target,const std::vector<uint8_t>&v,bool replace=false){
    fs::path temp=target.parent_path()/("."+target.filename().string()+"."+std::to_string(getpid())+"."+std::to_string(serial_number++)+".tmp");
    int fd=::open(temp.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);need(fd>=0,"temporary open");
    size_t pos=0;while(pos<v.size()){ssize_t n=::write(fd,v.data()+pos,v.size()-pos);if(n<0&&errno==EINTR)continue;if(n<=0){::close(fd);throw std::runtime_error("temporary write");}pos+=size_t(n);}
    int sync=::fsync(fd),closed=::close(fd);need(sync==0&&closed==0,"temporary flush");
    if(replace){need(::rename(temp.c_str(),target.c_str())==0,"atomic metadata rename");}
    else{need(::link(temp.c_str(),target.c_str())==0,"exclusive publication");need(::unlink(temp.c_str())==0,"temporary unlink");}
}
static void atomic_text(const fs::path&p,const std::string&s,bool replace=false){atomic_bytes(p,std::vector<uint8_t>(s.begin(),s.end()),replace);}
static void u32(std::vector<uint8_t>&v,uint32_t x){for(int k=0;k<4;k++)v.push_back(uint8_t(x>>(8*k)));}
static void u64(std::vector<uint8_t>&v,uint64_t x){for(int k=0;k<8;k++)v.push_back(uint8_t(x>>(8*k)));}
static int mod(int64_t a,int p){int r=int(a%p);return r<0?r+p:r;}
static std::string number(int64_t x){return x==INF?"null":std::to_string(x);}
template<class T>static std::string array(const std::vector<T>&v){std::ostringstream o;o<<'[';for(size_t i=0;i<v.size();i++){if(i)o<<',';o<<v[i];}o<<']';return o.str();}
struct Coset{int index=0,rep=0,target=0;std::vector<int>r;std::vector<std::vector<int>>z,t;};
struct Case{int index=0,n=0,p=0,upper=0;std::vector<int>a;std::vector<Coset>cosets;uint64_t expected=0,complete=0;int64_t best=INF;int best_context=-1;uint32_t terminal=NONE;int64_t incumbent=INF;};
struct Work{uint64_t offers=0,cells=0,payload=0,finite=0,strict=0,ties=0;};
struct Cell{int64_t cost=INF;uint32_t pred=NONE;};
static std::string work_json(const Work&w){std::ostringstream o;o<<"{\"transition_offers\":"<<w.offers<<",\"published_cells\":"<<w.cells<<",\"published_payload_bytes\":"<<w.payload<<",\"finite_cells\":"<<w.finite<<",\"strict_updates\":"<<w.strict<<",\"tie_updates\":"<<w.ties<<'}';return o.str();}
static std::string progress(int ci,int oi,int fi,int layer,int prev,int digit,uint64_t done,const Work&w){std::ostringstream o;o<<"{\"case_index\":"<<ci<<",\"coset_index\":"<<oi<<",\"first_index\":"<<fi<<",\"layer\":"<<layer<<",\"previous_state\":"<<prev<<",\"digit\":"<<digit<<",\"completed_contexts\":"<<done<<",\"work\":"<<work_json(w)<<'}';return o.str();}
static std::string filename(const char*prefix,uint64_t index,const char*suffix){std::ostringstream o;o<<prefix<<std::setw(4)<<std::setfill('0')<<index<<suffix;return o.str();}
int main(int argc,char**argv){
    auto begin=std::chrono::steady_clock::now();fs::path out;std::string sha,status="ERROR",error="null",frontier="null";Work work;uint64_t done=0,expected=0,offer_cap=0,payload_cap=0;std::vector<Case>cases;
    try{
        need(argc==4,"usage producer parameters output-directory sha256");out=argv[2];sha=argv[3];need(sha.size()==64&&sha.find_first_not_of("0123456789abcdef")==std::string::npos,"parameter digest");need(fs::is_directory(out),"output directory");
        std::ifstream in(argv[1]);need(bool(in),"parameter open");std::string magic;int nc=0;need(bool(in>>magic>>nc>>offer_cap>>payload_cap),"parameter header extraction");need(magic=="NNIT1"&&nc==4&&offer_cap==20000000&&payload_cap==33554432,"parameter limits");
        for(int ci=0;ci<nc;ci++){
            Case c;int count=0;need(bool(in>>c.index>>c.n>>c.p>>count>>c.upper),"case extraction");need(c.index==ci&&c.n==(ci==1?2:ci==3?32:4)&&c.p==(ci==0?1:ci==1?5:ci==2?17:193)&&count==ci+1&&c.upper==(ci==3?9:3),"case dimensions");c.a.resize(c.n);for(int&x:c.a){need(bool(in>>x),"syndrome extraction");need(0<=x&&x<c.p,"syndrome range");}
            for(int oi=0;oi<count;oi++){
                Coset o;need(bool(in>>o.index>>o.rep>>o.target),"coset extraction");need(o.index==oi&&0<=o.rep&&o.rep<c.p&&0<=o.target&&o.target<c.p,"coset header");o.r.resize(c.n);o.z.resize(c.n);o.t.resize(c.n);
                for(int i=0;i<c.n;i++){int size=0;need(bool(in>>o.r[i]>>size),"coordinate extraction");need(1<=size&&size<=7&&-(c.p-1)/2<=o.r[i]&&o.r[i]<=(c.p-1)/2,"coordinate header");for(int k=0;k<size;k++){int z=0,t=0;need(bool(in>>z>>t),"digit extraction");need(-3<=z&&z<=3&&-3*c.p<=t&&t<=3*c.p,"digit range");need(int64_t(t)==int64_t(o.r[i])+int64_t(c.p)*z&&(k==0||z==o.z[i].back()+1),"digit relation");o.z[i].push_back(z);o.t[i].push_back(t);}need(o.t[i].front()-c.p< -3*c.p&&o.t[i].back()+c.p>3*c.p,"complete digit interval");}
                c.expected+=o.z[0].size();c.cosets.push_back(o);
            }c.incumbent=int64_t(c.upper)*c.p*c.p;expected+=c.expected;cases.push_back(c);
        }need(bool(in),"truncated parameters");std::string extra;need(!(in>>extra),"trailing parameters");status="COMPLETE";
        for(Case&c:cases){for(const Coset&o:c.cosets){for(size_t first=0;first<o.z[0].size();first++){
            std::vector<uint64_t>offset(c.n+1,0);for(int i=0;i<c.n;i++)offset[i+1]=offset[i]+2ULL*c.p*o.z[i].size();uint64_t total=offset.back(),payload=12*total;
            frontier=progress(c.index,o.index,int(first),0,-1,-1,done,work);atomic_text(out/"active_transfer.json",frontier+"\n",true);
            if(work.payload+payload>payload_cap){status="BUDGET";goto finished;}
            std::vector<Cell>table(total);int t0=o.t[0][first];uint32_t init=uint32_t((mod(int64_t(c.a[0])*o.z[0][first],c.p)*o.z[0].size()+first)*2+(t0!=0));table[init].cost=3LL*t0*t0;
            uint64_t offers0=work.offers,strict0=work.strict,ties0=work.ties;
            for(int i=1;i<c.n;i++){
                size_t previous_count=2ULL*c.p*o.z[i-1].size();
                for(uint32_t previous=0;previous<previous_count;previous++){
                    const Cell&old=table[offset[i-1]+previous];if(old.cost==INF)continue;
                    int ep=int(previous%2),k=int(previous/2%o.z[i-1].size()),sy=int(previous/(2*o.z[i-1].size()));int previous_t=o.t[i-1][k];
                    for(size_t digit=0;digit<o.z[i].size();digit++){
                        if(work.offers==offer_cap){status="BUDGET";frontier=progress(c.index,o.index,int(first),i,int(previous),int(digit),done,work);atomic_text(out/"active_transfer.json",frontier+"\n",true);goto finished;}
                        ++work.offers;int t=o.t[i][digit];int nextsy=mod(sy+int64_t(c.a[i])*o.z[i][digit],c.p);uint32_t next=uint32_t((nextsy*o.z[i].size()+digit)*2+(ep||t!=0));
                        int64_t candidate=old.cost+3LL*t*t+2LL*t*previous_t;need(candidate>=-45LL*c.n*c.p*c.p&&candidate<=45LL*c.n*c.p*c.p,"cost bound");Cell&target=table[offset[i]+next];
                        if(candidate<target.cost){target.cost=candidate;target.pred=previous;++work.strict;}
                        else if(candidate==target.cost&&previous<target.pred){target.pred=previous;++work.ties;}
                    }
                }
            }
            {std::vector<int64_t>terminals;int64_t minimum=INF;uint32_t terminal=NONE;
            for(size_t k=0;k<o.z.back().size();k++){uint32_t state=uint32_t((o.target*o.z.back().size()+k)*2+1);int64_t cost=table[offset[c.n-1]+state].cost;if(cost!=INF){cost-=2LL*t0*o.t.back()[k];need(cost>=0&&cost<=45LL*c.n*c.p*c.p,"terminal bound");}terminals.push_back(cost);if(cost<minimum){minimum=cost;terminal=state;}}
            std::vector<uint32_t>path(c.n);std::vector<int>word(c.n);if(minimum!=INF){uint32_t state=terminal;for(int i=c.n-1;i>=0;i--){path[i]=state;word[i]=o.t[i][state/2%o.z[i].size()];state=table[offset[i]+state].pred;}need(path[0]==init&&state==NONE,"predecessor reconstruction");}
            uint64_t finite=0;for(const Cell&v:table)finite+=(v.cost!=INF);
            std::vector<uint8_t>binary;binary.reserve(size_t(136+12*c.n+payload));const std::string signature="NNTBL001";binary.insert(binary.end(),signature.begin(),signature.end());
            for(uint32_t x:{1u,uint32_t(c.index),uint32_t(o.index),uint32_t(first),uint32_t(c.n),uint32_t(c.p),3u,uint32_t(c.n),uint32_t(o.z[0][first]),0u})u32(binary,x);
            u64(binary,total);u64(binary,work.offers-offers0);binary.insert(binary.end(),sha.begin(),sha.end());for(const auto&z:o.z)u32(binary,uint32_t(z.size()));for(uint64_t x:offset)u64(binary,x);for(const Cell&v:table){u64(binary,uint64_t(v.cost));u32(binary,v.pred);}need(binary.size()==136+12*c.n+payload,"binary length");
            std::string table_name=filename("table_",done,".bin");atomic_bytes(out/table_name,binary);
            bool improve=minimum<c.incumbent;std::ostringstream record;record<<"{\"index\":"<<done<<",\"case_index\":"<<c.index<<",\"coset_index\":"<<o.index<<",\"representative\":"<<o.rep<<",\"first_index\":"<<first<<",\"first_digit\":"<<o.z[0][first]<<",\"table\":"<<quote(table_name)<<",\"payload_bytes\":"<<payload<<",\"table_bytes\":"<<binary.size()<<",\"cells\":"<<total<<",\"transition_offers\":"<<work.offers-offers0<<",\"finite_cells\":"<<finite<<",\"strict_updates\":"<<work.strict-strict0<<",\"tie_updates\":"<<work.ties-ties0<<",\"terminal_costs\":[";
            for(size_t k=0;k<terminals.size();k++){if(k)record<<',';record<<number(terminals[k]);}record<<"],\"minimum\":"<<number(minimum)<<",\"terminal_state\":"<<(terminal==NONE?"null":std::to_string(terminal))<<",\"path_states\":"<<(minimum==INF?"null":array(path))<<",\"numerator_word\":"<<(minimum==INF?"null":array(word))<<",\"improves_incumbent\":"<<(improve?"true":"false")<<"}\n";
            atomic_text(out/filename("context_",done,".json"),record.str());work.cells+=total;work.payload+=payload;work.finite+=finite;c.complete++;
            if(minimum<c.best){c.best=minimum;c.best_context=int(done);c.terminal=terminal;}if(improve)c.incumbent=minimum;++done;
            frontier=progress(c.index,o.index,int(first),c.n,-1,-1,done,work);atomic_text(out/"active_transfer.json",frontier+"\n",true);
            }
        }}}
        frontier="null";
    }catch(const std::exception&e){status="ERROR";error=quote(e.what());}
finished:
    try{
        std::ostringstream result;result<<"{\"status\":"<<quote(status)<<",\"parameters_sha256\":"<<quote(sha)<<",\"completed_contexts\":"<<done<<",\"expected_contexts\":"<<expected<<",\"work\":"<<work_json(work)<<",\"cases\":[";
        for(size_t i=0;i<cases.size();i++){const Case&c=cases[i];if(i)result<<',';result<<"{\"case_index\":"<<c.index<<",\"completed_contexts\":"<<c.complete<<",\"expected_contexts\":"<<c.expected<<",\"minimum\":"<<number(c.best)<<",\"context_index\":"<<(c.best_context<0?"null":std::to_string(c.best_context))<<",\"terminal_state\":"<<(c.terminal==NONE?"null":std::to_string(c.terminal))<<'}';}
        result<<"],\"frontier\":"<<frontier<<",\"error\":"<<error<<",\"seconds\":"<<std::setprecision(17)<<std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()<<"}\n";need(!out.empty(),"output path unavailable");atomic_text(out/"backend_result.json",result.str());
    }catch(const std::exception&e){std::cerr<<"publication failure: "<<e.what()<<'\n';return 2;}
    return status=="COMPLETE"?0:status=="BUDGET"?3:2;
}
