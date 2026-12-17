// Bounded projected search followed by unimodular row insertion.
// Pruning and numerical projections determine proposals only.
#define main gram_fast_command
#include "gram_rect.cpp"
#undef main

#include <array>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>

struct QualifyingPhase {};

struct PhysicalObserver {
    std::uint64_t svp_cap, approx_cap;
    std::filesystem::path snapshots;
    int cycle;
    std::uint64_t phase_screened=0, phase_priced=0;

    void price_phase(const Rows &rows,int i,int tour,int window,const char *event) {
        ++phase_screened;
        const auto &row=rows[i];
        const int support=static_cast<int>(row.size());
        const auto [lo,hi]=std::minmax_element(row.begin(),row.end());
        const __int128 span=static_cast<__int128>(std::max<Z>(*hi,0))-std::min<Z>(*lo,0);
        // The extreme symbols differ by at most the diameter of a physical word at the cap.
        if (span>UINT32_MAX || span*span>static_cast<__int128>(2)*approx_cap) return;
        __int128 raw=0,total=0;
        for (Z value : row) {
            total+=value;
            raw+=static_cast<__int128>(value)*value;
        }
        if (cycle*raw-total*total>static_cast<__int128>(cycle)*approx_cap) return;
        ++phase_priced;
        std::uint64_t best=0;
        int omitted=-1;
        for (int j=0;j<cycle;++j) {
            const __int128 value=j<support?row[j]:0;
            const __int128 grade=raw-2*total*value+cycle*value*value;
            if (grade>svp_cap && grade<=approx_cap && (!best || grade<best)) {
                best=static_cast<std::uint64_t>(grade);
                omitted=j;
            }
        }
        if (omitted<0) return;
        const auto elapsed=std::chrono::steady_clock::now()-started;
        std::cerr << "phase " << tour << " " << window << " " << event << " "
                  << best << " " << static_cast<double>(std::clock())/CLOCKS_PER_SEC
                  << " " << std::chrono::duration<double>(elapsed).count() << " " << i
                  << " " << (cycle-1-omitted) << " " << phase_screened << " " << phase_priced;
        const Z base=omitted<support?row[omitted]:0;
        for (int j=0;j<cycle-1;++j) {
            const int at=(j+omitted+1)%cycle;
            std::cerr << " " << (at<support?row[at]:0)-base;
        }
        std::cerr << "\n";
        save(rows,snapshots/"best-phase-approx.basis");
        throw QualifyingPhase{};
    }

    static void save(const Rows &rows,const std::filesystem::path &path) {
        const auto temporary=path.string()+".tmp";
        std::ofstream output(temporary);
        for (const auto &row : rows) {
            for (std::size_t j=0;j<row.size();++j) output << (j?" ":"") << row[j];
            output << "\n";
        }
        output.close();
        if (!output) throw std::runtime_error("cannot save exact incumbent snapshot");
        std::filesystem::rename(temporary,path);
    }

    std::array<std::uint64_t,3> best{UINT64_MAX,UINT64_MAX,UINT64_MAX};
    std::uint64_t observations=0;
    std::chrono::steady_clock::time_point started=std::chrono::steady_clock::now();

    void grade(const Rows &rows,int i,int tour,int window,const char *event) {
        ++observations;
        if (cycle) price_phase(rows,i,tour,window,event);
        __uint128_t physical=0;
        for (const Z y : rows[i]) {
            const __int128 coefficient=y;
            physical+=static_cast<__uint128_t>(coefficient*coefficient);
            if (physical>UINT64_MAX) return;
        }
        if (!physical) return;
        const auto q=static_cast<std::uint64_t>(physical);
        const int band=q<=svp_cap?0:q<=approx_cap?1:2;
        if (q>=best[band]) return;
        best[band]=q;
        const auto elapsed=std::chrono::steady_clock::now()-started;
        std::cerr << "physical " << tour << " " << window << " " << event << " "
                  << band << " " << q << " " << static_cast<double>(std::clock())/CLOCKS_PER_SEC
                  << " " << std::chrono::duration<double>(elapsed).count() << " " << i;
        for (const Z z : rows[i]) std::cerr << " " << z;
        std::cerr << "\n";
        const char *files[]={"best-svp.basis","best-approx.basis","best-outside.basis"};
        save(rows,snapshots/files[band]);
        if (!cycle && band==1) throw QualifyingPhase{};
    }
};


struct Window {
    Reducer &basis;
    int start, stop;
    long limit;
    const F exponent;
    F radius, best;
    std::vector<Z> x, winner;
    std::vector<F> partial_caps;
    long nodes=0;
    int last_nonzero=-1;

    Window(Reducer &b,int first,int end,long bound,F power)
        : basis(b),start(first),stop(end),limit(bound),exponent(power),
          radius(b.square[first]*.985L),best(radius),x(end-first),
          partial_caps(end-first) {
        for (int i=start;i<stop;++i) {
            const double fraction=double(stop-i)/double(stop-start);
            partial_caps[i-start]=radius*std::pow(fraction,exponent);
        }
    }

    void search(int i,F used) {
        if (++nodes > limit) return;
        if (i<start) {
            if (last_nonzero<0) return;
            if (std::none_of(x.begin(),x.end(),[](Z z){return z==1 || z==-1;})) return;
            if (used<best) { best=used; winner=x; }
            return;
        }
        F delta=0;
        for (int j=i+1;j<stop;++j) delta+=x[j-start]*basis.mu[j][i];
        const F bound=std::min(best,partial_caps[i-start])-used;
        if (!(bound>0)) return;
        const F width=std::sqrt(bound/basis.square[i]);
        if (std::abs(delta)+width>0x1p20L) return;
        const Z low=static_cast<Z>(std::ceil(-delta-width));
        const Z high=static_cast<Z>(std::floor(-delta+width));
        const Z nearest=static_cast<Z>(std::floor(-delta+.5L));
        const int saved=last_nonzero;
        for (Z step=0;nodes<=limit && (nearest-step>=low || nearest+step<=high);++step) {
            for (int sign:{1,-1}) {
                if (!step && sign<0) continue;
                const Z value=nearest+sign*step;
                if (value<low || value>high || (saved<0 && value<0)) continue;
                x[i-start]=value;
                if (saved<0 && value) last_nonzero=i;
                const F displacement=value+delta;
                search(i-1,used+displacement*displacement*basis.square[i]);
                last_nonzero=saved;
            }
        }
        x[i-start]=0;
    }
};

static void insert(Reducer &r, int start, int stop, const std::vector<Z> &z) {
    // A coefficient of absolute value one permits replacing that row.
    const int pivot=static_cast<int>(std::find_if(z.begin(),z.end(),[](Z q){ return q==1 || q==-1; })-z.begin())+start;
    const Z sign=z[pivot-start];
    std::vector<Z> replacement(r.rows.front().size());
    for (std::size_t l=0;l<replacement.size();++l) {
        __int128 value=0;
        for (int j=start;j<stop;++j)
            value+=static_cast<__int128>(sign*z[j-start])*r.rows[j][l];
        if (value<std::numeric_limits<Z>::min() || value>std::numeric_limits<Z>::max())
            throw std::runtime_error("exact inserted row outside the signed coefficient range");
        replacement[l]=static_cast<Z>(value);
    }
    for (int j=pivot;j<stop-1;++j) r.swap_adjacent(j+1);
    const int tail=stop-1;
    for (int j=start;j<stop;++j) {
        if (j==pivot || !z[j-start]) continue;
        const int k=j-(j>pivot);
        const Z mult=sign*z[j-start];
        for (int l=0;l<k;++l) r.mu[tail][l]+=mult*r.mu[k][l];
        r.mu[tail][k]+=mult;
    }
    r.rows[tail].swap(replacement);
    for (int j=tail;j>start;--j) r.swap_adjacent(j);
}

static void relax(Reducer &r,int left,int right) {
    long allowance=4096;
    int i=std::max(1,left);
    while (i<right && allowance-- > 0) {
        for (int j=i-1;j>=0;--j) r.reduce_size(i,j);
        const F a=r.mu[i][i-1];
        if (i>left && r.square[i]+a*a*r.square[i-1]<r.delta*r.square[i-1]) {
            r.swap_adjacent(i);
            i=std::max(i-1,left);
        } else ++i;
    }
}

int main(int argc,char **argv) {
    try {
        int n,columns,a,b,metric,width,tours,cycle;
        long nodes;
        std::uint64_t small,large;
        if (argc!=2 || !(std::cin>>n>>columns>>a>>b>>metric>>width>>tours>>nodes>>small>>large>>cycle) || n<2 || b<=0 ||
            4LL*a<=b || a>=b || metric<0 || metric>2 || width<2 || tours<1 || nodes<1 || large>=(1ULL<<62) || small>=large || columns<n || (cycle && cycle!=columns+1) || cycle>4096)
            return 2;
        Rows rows(n,std::vector<Z>(columns));
        for (auto &row:rows) for (Z &x:row) if (!(std::cin>>x)) return 2;
        PhysicalObserver observer{small,large,argv[1],cycle};
        for (int i=0;i<n;++i) observer.grade(rows,i,0,i,"input");
        Reducer r{std::move(rows),n,metric,false,500000,0,0,F(a)/b,
                  std::vector<F>(n),std::vector<std::vector<F>>(n,std::vector<F>(n))};
        r.run();
        for (int i=0;i<n;++i) observer.grade(r.rows,i,0,i,"initial_relax");
        for (int tour=0;tour<tours;++tour) {
            int improved=0;
            long visited=0;
            for (int first=0;first<n-1;++first) {
                const int end=std::min(first+width,n);
                Window window(r,first,end,nodes,tour%2?1.15L:1.35L);
                window.search(end-1,0);
                visited+=window.nodes;
                if (window.winner.empty()) continue;
                insert(r,first,end,window.winner);
                observer.grade(r.rows,first,tour+1,first,"inserted");
                const int left=std::max(0,first-4);
                relax(r,left,end);
                for (int i=left;i<end;++i) observer.grade(r.rows,i,tour+1,first,"local_relax");
                if (++improved%24==0) r.project();
            }
            std::cerr << "tour " << tour+1 << " inserted " << improved << " nodes "<<visited<<'\n';
            r.project();
        }
        std::cerr << "physical_observations " << observer.observations << "\n";
        for (const auto &row:r.rows) {
            for (int j=0;j<columns;++j) std::cout<<(j?" ":"")<<row[j];
            std::cout<<'\n';
        }
    } catch(const QualifyingPhase &) {
        return 0;
    } catch(const std::exception &e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
