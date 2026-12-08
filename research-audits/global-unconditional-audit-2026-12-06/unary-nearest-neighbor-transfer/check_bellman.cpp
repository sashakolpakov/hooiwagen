// Independent certificate traversal. Source preparation only; not compiled.
// This never relaxes into a second DP table: every cost comes from the certificate.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>
#include <cstdio>
using I=std::int64_t;using U=std::uint32_t;using Z=std::uint64_t;
constexpr I INF=std::numeric_limits<I>::max();
constexpr U NONE=std::numeric_limits<U>::max();
constexpr Z OFFER_CAP=20000000, CELL_CAP=2443336, BYTE_CAP=32ULL*1024*1024;
struct Bad:std::runtime_error{using std::runtime_error::runtime_error;};
struct Limit:std::runtime_error{using std::runtime_error::runtime_error;};
void require(bool b,const char* message){if(!b)throw Bad(message);}
struct Cell{I cost;U previous;};
struct Job{
 int id,case_index,representative_index,n,p,target,first;
 std::string file,parameters_sha;std::vector<int>a,r;std::vector<std::vector<int>>digits;
};
struct Counts{
 Z jobs=0,bytes=0,headers=0,cells=0,finite=0,unreachable=0,initializations=0;
 Z transitions=0,attainments=0,ties=0,terminals=0,backtrack=0;
};
struct Result{
 Job job;std::vector<I>terminal,wrap;I minimum=INF;U terminal_index=NONE;
 std::vector<U>path;std::vector<int>numerators;std::vector<Z>layer_finite;Z transitions=0;
};
struct Reader{
 std::ifstream in;
 explicit Reader(const std::filesystem::path&p):in(p,std::ios::binary){require(bool(in),"open table");}
 Z unsigned_le(unsigned bytes){
  Z out=0;for(unsigned j=0;j<bytes;++j){int c=in.get();require(c!=EOF,"truncated cell");out|=Z(unsigned(c))<<(8*j);}return out;
 }
 Cell cell(){Z bits=unsigned_le(8);I cost=(bits>>63)?-I(1)-I(~bits):I(bits);return Cell{cost,U(unsigned_le(4))};}
 void end(){require(in.get()==EOF,"trailing binary bytes");require(!in.bad(),"binary read failure");}
};
class Checker{
 std::chrono::steady_clock::time_point start=std::chrono::steady_clock::now();double seconds;
 public:Counts count;std::vector<Result>results;
 explicit Checker(double s):seconds(s){require(s>0&&s<=60,"native deadline");}
 void guard(){if(std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>seconds)throw Limit("native soft deadline");}
 static int mod(I x,int p){int r=int(x%p);return r<0?r+p:r;}
 static Z shape(const Job&j,int layer){return Z(j.p)*j.digits[layer].size()*2;}
 static U flat(int s,int digit,int flag,int size){return U((s*size+digit)*2+flag);}
 void validate_job(const Job&j){
  require(j.case_index>=0&&j.case_index<4,"case index");
  const int ns[4]={4,2,4,32},ps[4]={1,5,17,193};
  require(j.n==ns[j.case_index]&&j.p==ps[j.case_index],"fixed dimensions");
  require(j.target>=0&&j.target<j.p,"target syndrome");
  require(j.representative_index>=0&&j.representative_index<=j.case_index,"representative index");
  require(j.a.size()==std::size_t(j.n)&&j.r.size()==std::size_t(j.n)&&j.digits.size()==std::size_t(j.n),"parameter lengths");
  require(!j.file.empty()&&j.file!="."&&j.file!="..","table basename");
  for(char c:j.file)require((c>='a'&&c<='z')||(c>='A'&&c<='Z')||(c>='0'&&c<='9')||c=='_'||c=='-'||c=='.',"unsafe table path");
  for(int i=0;i<j.n;++i){
   require(j.a[i]>=0&&j.a[i]<j.p,"syndrome coordinate");
   require(j.r[i]>=-j.p/2&&j.r[i]<=j.p/2,"centered residue");
   const auto&d=j.digits[i];require(!d.empty()&&d.size()<=7,"alphabet size");
   for(std::size_t k=0;k<d.size();++k){
    require(k==0||d[k]==d[k-1]+1,"consecutive digits");
    I physical=I(j.r[i])+I(j.p)*d[k];require(physical>=-3*j.p&&physical<=3*j.p,"physical digit");
   }
   require(I(j.r[i])+I(j.p)*(I(d.front())-1)<-3*j.p,"omitted lower digit");
   require(I(j.r[i])+I(j.p)*(I(d.back())+1)>3*j.p,"omitted upper digit");
  }
  require(j.first>=0&&j.first<int(j.digits[0].size()),"first digit index");
 }
 Result verify(const Job&j,const std::filesystem::path&dir){
  guard();validate_job(j);I bound=45*I(j.n)*j.p*j.p;Z total=0;
  for(int i=0;i<j.n;++i)total+=shape(j,i);
  require(total<=CELL_CAP&&12*total<=BYTE_CAP,"context shape bound");
  if(count.bytes+12*total>BYTE_CAP||count.cells+total>CELL_CAP)throw Limit("positive certificate volume cap");
  auto path=dir/j.file;Z header_bytes=136+12*Z(j.n);
  require(std::filesystem::file_size(path)==header_bytes+12*total,"binary byte length");
  Reader reader(path);std::string magic;for(int i=0;i<8;++i)magic+=char(reader.unsigned_le(1));
  require(magic=="NNTBL001","table magic");
  const Z words[10]={1,Z(j.case_index),Z(j.representative_index),Z(j.first),Z(j.n),Z(j.p),3,Z(j.n),U(j.digits[0][j.first]),0};
  for(Z expected:words)require(reader.unsigned_le(4)==expected,"table fixed header");
  require(reader.unsigned_le(8)==total,"header total cells");Z declared_offers=reader.unsigned_le(8);
  require(declared_offers<=OFFER_CAP,"header transition bound");
  std::string parameters_sha;for(int i=0;i<64;++i)parameters_sha+=char(reader.unsigned_le(1));
  require(parameters_sha==j.parameters_sha,"header parameter SHA");
  for(int i=0;i<j.n;++i)require(reader.unsigned_le(4)==j.digits[i].size(),"header digit counts");
  Z offset=0;require(reader.unsigned_le(8)==0,"first layer offset");
  for(int i=0;i<j.n;++i){offset+=shape(j,i);require(reader.unsigned_le(8)==offset,"layer offsets");}
  count.headers+=header_bytes;Z offers_before=count.transitions;
  std::vector<std::vector<Cell>>layers(j.n);Result out;out.job=j;
  for(int i=0;i<j.n;++i){
   guard();auto&layer=layers[i];layer.reserve(shape(j,i));Z finite=0;
   for(Z k=0;k<shape(j,i);++k){
    Cell c=reader.cell();++count.cells;
    if(c.cost==INF){require(c.previous==NONE,"unreachable predecessor");++count.unreachable;}
    else{require(c.cost>=-bound&&c.cost<=bound,"finite cost bound");++count.finite;++finite;}
    layer.push_back(c);
   }
   out.layer_finite.push_back(finite);
  }
  reader.end();count.bytes+=12*total;
  const int z0=j.digits[0][j.first];const I t0=I(j.r[0])+I(j.p)*z0;
  U initial=flat(mod(I(j.a[0])*z0,j.p),j.first,t0!=0,int(j.digits[0].size()));
  for(U q=0;q<layers[0].size();++q){
   const Cell&c=layers[0][q];require(c.previous==NONE,"initial predecessor");
   require(c.cost==(q==initial?3*t0*t0:INF),"initial cost");++count.initializations;
  }
  for(int i=1;i<j.n;++i){
   guard();const auto&previous=layers[i-1];const auto&current=layers[i];
   int before=int(j.digits[i-1].size()),now=int(j.digits[i].size());
   for(U target=0;target<current.size();++target){
    const Cell&c=current[target];if(c.cost==INF)continue;
    require(c.previous<previous.size(),"predecessor range");const Cell&pc=previous[c.previous];require(pc.cost!=INF,"finite predecessor");
    int k=int((target/2)%now),epsilon=int(target%2),syndrome=int(target/(2*now));
    int oldk=int((c.previous/2)%before),oldepsilon=int(c.previous%2),olds=int(c.previous/(2*before));
    I t=I(j.r[i])+I(j.p)*j.digits[i][k],tp=I(j.r[i-1])+I(j.p)*j.digits[i-1][oldk];
    require(syndrome==mod(I(olds)+I(j.a[i])*j.digits[i][k],j.p),"predecessor syndrome");
    require(epsilon==(oldepsilon||t!=0),"predecessor nonzero flag");
    require(c.cost==pc.cost+3*t*t+2*t*tp,"predecessor attainment");++count.attainments;
   }
   for(U q=0;q<previous.size();++q){
    const Cell&pc=previous[q];if(pc.cost==INF)continue;
    int oldk=int((q/2)%before),oldepsilon=int(q%2),olds=int(q/(2*before));
    I tp=I(j.r[i-1])+I(j.p)*j.digits[i-1][oldk];
    for(int k=0;k<now;++k){
     if(count.transitions>=OFFER_CAP)throw Limit("transition comparison cap");++count.transitions;
     I t=I(j.r[i])+I(j.p)*j.digits[i][k];
     U target=flat(mod(I(olds)+I(j.a[i])*j.digits[i][k],j.p),k,oldepsilon||t!=0,now);
     const Cell&c=current[target];I candidate=pc.cost+3*t*t+2*t*tp;
     require(c.cost!=INF&&c.cost<=candidate,"all-edge Bellman inequality");
     if(c.cost==candidate){require(c.previous<=q,"least predecessor tie");++count.ties;}
    }
   }
  }
  out.transitions=count.transitions-offers_before;require(out.transitions==declared_offers,"header offers mismatch");
  int last=j.n-1,alphabet=int(j.digits[last].size());
  for(int k=0;k<alphabet;++k){
   U terminal=flat(j.target,k,1,alphabet);I t=I(j.r[last])+I(j.p)*j.digits[last][k];
   I wrap=-2*t0*t,value=layers[last][terminal].cost;
   out.wrap.push_back(wrap);++count.terminals;
   if(value!=INF){value+=wrap;require(value>0&&value<=bound,"nonzero closed energy");}
   out.terminal.push_back(value);
   if(value<out.minimum){out.minimum=value;out.terminal_index=terminal;}
  }
  if(out.minimum!=INF){
   out.path.resize(j.n);out.numerators.resize(j.n);U q=out.terminal_index;
   for(int i=j.n-1;i>=0;--i){
    require(q<layers[i].size()&&layers[i][q].cost!=INF,"backtrack cell");
    out.path[i]=q;int k=int((q/2)%j.digits[i].size());
    out.numerators[i]=j.r[i]+j.p*j.digits[i][k];q=layers[i][q].previous;++count.backtrack;
   }
   require(q==NONE&&out.path[0]==initial,"backtrack origin");
   I energy=0;bool nonzero=false;I syndrome=0;
   for(int i=0;i<j.n;++i){
    I t=out.numerators[i];nonzero=nonzero||t!=0;energy+=3*t*t;
    if(i)energy+=2*t*out.numerators[i-1];
    int k=int((out.path[i]/2)%j.digits[i].size());syndrome+=I(j.a[i])*j.digits[i][k];
   }
   energy-=2*I(out.numerators[0])*out.numerators.back();
   require(nonzero&&mod(syndrome,j.p)==j.target&&energy==out.minimum,"whole path identity");
  }else require(out.terminal_index==NONE&&out.path.empty()&&out.numerators.empty(),"empty context witness");
  ++count.jobs;return out;
 }
};

#include <sstream>
#include <fcntl.h>
#include <unistd.h>
#include <cerrno>
#include <cstring>
std::string quoted(const std::string&s){
 std::ostringstream o;o<<'"';for(unsigned char c:s){
  if(c=='"'||c=='\\')o<<'\\'<<char(c);
  else if(c=='\n')o<<"\\n";
  else if(c=='\r')o<<"\\r";
  else if(c=='\t')o<<"\\t";
  else if(c<32)o<<'?';else o<<char(c);
 }o<<'"';return o.str();
}
template<class V>void integers(std::ostream&o,const V&v){o<<'[';bool first=true;for(auto x:v){if(!first)o<<',';first=false;o<<x;}o<<']';}
void costs(std::ostream&o,const std::vector<I>&v){o<<'[';for(std::size_t i=0;i<v.size();++i){if(i)o<<',';if(v[i]==INF)o<<"null";else o<<v[i];}o<<']';}
void atomic_publish(const std::filesystem::path&path,const std::string&text){
 auto temp=path;temp+=std::string(".tmp_")+std::to_string(::getpid());
 int fd=::open(temp.c_str(),O_CREAT|O_EXCL|O_WRONLY,0600);if(fd<0)throw Bad("open native output temp");
 const char*data=text.data();std::size_t left=text.size();
 while(left){ssize_t count=::write(fd,data,left);if(count<0&&errno==EINTR)continue;if(count<=0){::close(fd);throw Bad("write native output");}data+=count;left-=std::size_t(count);}
 if(::fsync(fd)!=0){::close(fd);throw Bad("fsync native output");}
 if(::close(fd)!=0)throw Bad("close native output");
 if(::link(temp.c_str(),path.c_str())!=0)throw Bad("exclusive native publication");
 if(::unlink(temp.c_str())!=0)throw Bad("remove published native temporary");
}
std::vector<Job>read_jobs(const std::filesystem::path&path){
 std::ifstream in(path);require(bool(in),"open independent jobs");std::string magic,parameters_sha;int count;
 require(bool(in>>magic>>count>>parameters_sha)&&magic=="NN_BELLMAN_CHECK_V1"&&count>=0&&count<=70,"independent jobs header");
 require(parameters_sha.size()==64,"parameter digest length");for(char c:parameters_sha)require((c>='0'&&c<='9')||(c>='a'&&c<='f'),"parameter digest alphabet");
 std::vector<Job>jobs;
 for(int q=0;q<count;++q){
  Job j;j.parameters_sha=parameters_sha;require(bool(in>>j.id>>j.case_index>>j.representative_index>>j.n>>j.p>>j.target>>j.first>>j.file),"job header");
  require(j.id==q&&j.n>=2&&j.n<=32,"job order/size");j.a.resize(j.n);j.r.resize(j.n);j.digits.resize(j.n);
  for(int&x:j.a)require(bool(in>>x),"syndrome input");
  for(int&x:j.r)require(bool(in>>x),"residue input");
  for(auto&row:j.digits){int size;require(bool(in>>size)&&size>=1&&size<=7,"digit input size");row.resize(size);for(int&x:row)require(bool(in>>x),"digit input");}
  jobs.push_back(j);
 }
 std::string extra;require(!(in>>extra),"trailing independent job tokens");return jobs;
}
std::string report(const Checker&checker,const std::string&status,const std::string&error,double seconds){
 std::ostringstream o;o<<"{\"status\":"<<quoted(status)<<",\"error\":"<<(error.empty()?"null":quoted(error))<<",\"contexts\":[";
 bool first=true;for(const auto&r:checker.results){
  if(!first)o<<',';first=false;
  o<<"{\"id\":"<<r.job.id<<",\"case_index\":"<<r.job.case_index<<",\"representative_index\":"<<r.job.representative_index
   <<",\"first_index\":"<<r.job.first<<",\"file\":"<<quoted(r.job.file)<<",\"minimum\":";
  if(r.minimum==INF)o<<"null";else o<<r.minimum;
  o<<",\"terminal_index\":";if(r.terminal_index==NONE)o<<"null";else o<<r.terminal_index;
  o<<",\"terminal_costs\":";costs(o,r.terminal);o<<",\"wrap_terms\":";integers(o,r.wrap);
  o<<",\"path_indices\":";integers(o,r.path);o<<",\"numerators\":";integers(o,r.numerators);
  o<<",\"layer_finite_counts\":";integers(o,r.layer_finite);o<<",\"transition_checks\":"<<r.transitions<<'}';
 }
 const auto&c=checker.count;
 o<<"],\"counts\":{\"contexts\":"<<c.jobs<<",\"table_bytes\":"<<c.bytes+c.headers<<",\"payload_bytes\":"<<c.bytes<<",\"header_bytes\":"<<c.headers<<",\"cells\":"<<c.cells
  <<",\"finite_cells\":"<<c.finite<<",\"unreachable_cells\":"<<c.unreachable<<",\"initialization_checks\":"<<c.initializations
  <<",\"transition_checks\":"<<c.transitions<<",\"predecessor_attainments\":"<<c.attainments<<",\"tie_checks\":"<<c.ties
  <<",\"terminal_checks\":"<<c.terminals<<",\"backtrack_cells\":"<<c.backtrack<<"},\"seconds\":"<<seconds<<"}\n";return o.str();
}
int main(int argc,char**argv){
 if(argc!=5){std::cerr<<"usage: check_bellman jobs.txt table_directory result.json seconds\n";return 2;}
 auto start=std::chrono::steady_clock::now();std::string status="PASS",error;double seconds=0;std::vector<Job>jobs;
 try{seconds=std::stod(argv[4]);require(seconds>0&&seconds<=60,"deadline argument");}
 catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}
 Checker checker(seconds);
 try{
  jobs=read_jobs(argv[1]);
  for(const auto&job:jobs){Result result=checker.verify(job,argv[2]);checker.results.push_back(std::move(result));}
 }catch(const Limit&e){status="PARTIAL";error=e.what();}
 catch(const std::exception&e){status="FAIL";error=e.what();}
 try{atomic_publish(argv[3],report(checker,status,error,std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()));}
 catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}
 return status=="FAIL"?1:0;
}
