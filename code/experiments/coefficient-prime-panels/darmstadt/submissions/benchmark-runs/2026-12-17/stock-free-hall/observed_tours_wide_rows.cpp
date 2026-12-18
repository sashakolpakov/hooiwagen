// Bounded projected search followed by unimodular row insertion.
// Pruning and numerical projections determine proposals only.
#define main gram_fast_command
#include "gram_fast_wide_rows.cpp"
#undef main

#include <array>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>

static void save_frame(const Rows &rows,const std::filesystem::path &path) {
    const auto temporary=path.string()+".tmp";
    std::ofstream output(temporary);
    for (const auto &row : rows) {
        for (std::size_t j=0;j<row.size();++j) output << (j?" ":"") << row[j];
        output << "\n";
    }
    output.close();
    if (!output) throw std::runtime_error("cannot save exact frame snapshot");
    std::filesystem::rename(temporary,path);
}

struct PhysicalObserver {
    std::uint64_t svp_cap, approx_cap;
    std::filesystem::path snapshots;
    int prime_cycle;
    std::array<std::uint64_t,3> best{UINT64_MAX,UINT64_MAX,UINT64_MAX};
    std::array<std::uint64_t,2> best_phase{UINT64_MAX,UINT64_MAX};
    std::uint64_t observations=0;
    std::uint64_t phase_screened=0, phase_priced=0;
    std::chrono::steady_clock::time_point started=std::chrono::steady_clock::now();

    void grade_phases(const Rows &rows,int i,int tour,int window,const char *event) {
        ++phase_screened;
        const auto &row=rows[i];
        const int support=static_cast<int>(row.size());
        const auto [lo,hi]=std::minmax_element(row.begin(),row.end());
        // The redundant prime-conductor cycle contains at least one zero.
        if (*lo < -Z(UINT32_MAX) || *hi > Z(UINT32_MAX)) return;
        const Z span=std::max<Z>(*hi,0)-std::min<Z>(*lo,0);
        if (span*span>Z(2)*approx_cap) return;
        Z raw=0,total=0;
        for (const Z z : row) {
            raw+=z*z;
            total+=z;
        }
        if (prime_cycle*raw-total*total>Z(prime_cycle)*approx_cap) return;
        ++phase_priced;
        std::array<int,2> omitted{-1,-1};
        for (int turn=0;turn<prime_cycle;++turn) {
            const int j=prime_cycle-1-turn;
            const Z value=j<support?row[j]:0;
            const Z q=raw-2*total*value+prime_cycle*value*value;
            if (q<=0 || q>approx_cap) continue;
            const int band=q<=svp_cap?0:1;
            if (q>=best_phase[band]) continue;
            best_phase[band]=static_cast<std::uint64_t>(q);
            omitted[band]=j;
        }
        for (int band=0;band<2;++band) {
            const int j=omitted[band];
            if (j<0) continue;
            const char *files[]={"best-phase-svp.basis","best-phase-approx.basis"};
            save_frame(rows,snapshots/files[band]);
            const auto elapsed=std::chrono::steady_clock::now()-started;
            std::cerr << "phase " << tour << " " << window << " " << event << " "
                      << best_phase[band] << " " << static_cast<double>(std::clock())/CLOCKS_PER_SEC
                      << " " << std::chrono::duration<double>(elapsed).count() << " " << i
                      << " " << (prime_cycle-1-j) << " " << phase_screened << " " << phase_priced;
            const Z base=j<support?row[j]:0;
            for (int k=0;k<prime_cycle-1;++k) {
                const int at=(k+j+1)%prime_cycle;
                std::cerr << " " << (at<support?row[at]:0)-base;
            }
            std::cerr << "\n";
        }
    }

    void grade(const Rows &rows,int i,int tour,int window,const char *event) {
        ++observations;
        if (prime_cycle) grade_phases(rows,i,tour,window,event);
        __uint128_t physical=0;
        for (const Z y : rows[i]) {
            constexpr Z max_grade_coordinate=UINT32_MAX;
            if (y < -max_grade_coordinate || y > max_grade_coordinate) return;
            physical+=static_cast<UZ>(y*y);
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
        save_frame(rows,snapshots/files[band]);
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
    std::vector<Z> replacement(r.n);
    for (int l=0;l<r.n;++l) {
        Z value=0;
        for (int j=start;j<stop;++j) {
            Z term;
            if (__builtin_mul_overflow(sign*z[j-start],r.rows[j][l],&term)
                || __builtin_add_overflow(value,term,&value))
                throw std::runtime_error("exact inserted row ran out of 128-bit arithmetic");
        }
        replacement[l]=value;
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
        int n,a,b,metric,width,tours;
        long nodes;
        std::uint64_t small,large;
        const int centered_cycle=argc>=3?std::stoi(argv[2]):0;
        const int prime_cycle=argc==4?std::stoi(argv[3]):0;
        if ((argc<2 || argc>4) || !(std::cin>>n>>a>>b>>metric>>width>>tours>>nodes>>small>>large) || n<2 || b<=0 ||
            4LL*a<=b || a>=b || metric<0 || metric>2 || width<2 || tours<1 || nodes<1)
            return 2;
        if (centered_cycle && (metric==0 || centered_cycle<=n || centered_cycle>4096)) return 2;
        if (prime_cycle && (prime_cycle<=n || prime_cycle>4096 || large>=(1ULL<<62) || small>=large)) return 2;
        Rows rows(n,std::vector<Z>(n));
        for (auto &row:rows) for (Z &x:row) if (!(std::cin>>x)) return 2;
        PhysicalObserver observer{small,large,argv[1],prime_cycle};
        for (int i=0;i<n;++i) observer.grade(rows,i,0,i,"input");
        Reducer r{std::move(rows),n,metric,false,500000,0,0,F(a)/b,
                  std::vector<F>(n),std::vector<std::vector<F>>(n,std::vector<F>(n))};
        r.centered_cycle=centered_cycle;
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
            save_frame(r.rows,observer.snapshots/("tour-"+std::to_string(tour+1)+".basis"));
            std::cerr << "tour " << tour+1 << " inserted " << improved << " nodes "<<visited<<'\n';
            r.project();
        }
        std::cerr << "physical_observations " << observer.observations << "\n";
        for (const auto &row:r.rows) {
            for (int j=0;j<n;++j) std::cout<<(j?" ":"")<<row[j];
            std::cout<<'\n';
        }
    } catch(const std::exception &e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
    return 0;
}
