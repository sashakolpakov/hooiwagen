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
    int phase_size, phase_stride;
    bool phase_twice;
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
        // The redundant cycle has an omitted zero in every residue class.
        if (*lo < -Z(UINT32_MAX) || *hi > Z(UINT32_MAX)) return;
        const int degree=phase_size-phase_stride;
        const int blocks=phase_size/phase_stride;
        std::vector<Z> values(phase_size), sums(phase_stride), prices(phase_size);
        Z raw=0;
        for (int j=0;j<support;++j) {
            const Z z=phase_twice && (j/phase_stride)%2?-row[j]:row[j];
            values[j]=z;
            raw+=z*z;
            sums[j%phase_stride]+=z;
        }
        Z centered=blocks*raw;
        for (const Z total : sums) centered-=total*total;
        if (centered>Z(blocks)*approx_cap) return;
        ++phase_priced;
        for (int j=0;j<support;++j)
            prices[j]=values[j]*(blocks*values[j]-2*sums[j%phase_stride]);
        std::array<int,2> turns{-1,-1};
        int first=degree;
        Z q=raw;
        // Each turn slides the omitted block by one place around the source cycle.
        for (int turn=0;turn<phase_size;++turn) {
            if (q>0 && q<=approx_cap) {
                const int band=q<=svp_cap?0:1;
                if (q<best_phase[band]) {
                    best_phase[band]=static_cast<std::uint64_t>(q);
                    turns[band]=turn;
                }
            }
            first=first?first-1:phase_size-1;
            q+=prices[first]-prices[(first+phase_stride)%phase_size];
        }
        for (int band=0;band<2;++band) {
            const int turn=turns[band];
            if (turn<0) continue;
            const char *files[]={"best-phase-svp.basis","best-phase-approx.basis"};
            save_frame(rows,snapshots/files[band]);
            const auto elapsed=std::chrono::steady_clock::now()-started;
            std::cerr << "phase " << tour << " " << window << " " << event << " "
                      << best_phase[band] << " " << static_cast<double>(std::clock())/CLOCKS_PER_SEC
                      << " " << std::chrono::duration<double>(elapsed).count() << " " << i
                      << " " << turn << " " << phase_screened << " " << phase_priced;
            for (int k=0;k<degree;++k) {
                const int at=(k+phase_size-turn)%phase_size;
                const int omitted=(degree+k%phase_stride+phase_size-turn)%phase_size;
                const Z value=values[at]-values[omitted];
                const bool negative=phase_twice && (at/phase_stride+(k<turn))%2;
                std::cerr << " " << (negative?-value:value);
            }
            std::cerr << "\n";
        }
    }

    void grade(const Rows &rows,int i,int tour,int window,const char *event) {
        ++observations;
        if (phase_size) grade_phases(rows,i,tour,window,event);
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

static std::vector<int> window_starts(int rank,int width,bool spread,bool bitrev=false) {
    std::vector<int> starts;
    if (!spread && !bitrev) {
        for (int start=0;start<rank-1;++start) starts.push_back(start);
        return starts;
    }
    if (bitrev) {
        // Dyadic packet order: van der Corput sequence over window starts
        // (tower levels first, as in the block-profile bit-reversed order).
        int levels=1;
        while ((1<<levels)<rank) ++levels;
        std::vector<std::pair<unsigned, int>> keyed;
        for (int start=0;start<rank-1;++start) {
            unsigned rev=0;
            for (int b=0;b<levels;++b) if (start&(1<<b)) rev|=1u<<(levels-1-b);
            keyed.emplace_back(rev,start);
        }
        std::sort(keyed.begin(), keyed.end());
        for (auto &kv:keyed) starts.push_back(kv.second);
        return starts;
    }
    const int last=std::max(0,rank-width);
    starts.push_back(0);
    if (last) {
        starts.push_back(last);
        std::vector<std::pair<int,int>> gaps{{0,last}};
        for (std::size_t i=0;i<gaps.size();++i) {
            const auto [left,right]=gaps[i];
            if (right-left<2) continue;
            const int middle=left+(right-left)/2;
            starts.push_back(middle);
            gaps.emplace_back(left,middle);
            gaps.emplace_back(middle,right);
        }
    }
    for (int start=last+1;start<rank-1;++start) starts.push_back(start);
    return starts;
}

int main(int argc,char **argv) {
    try {
        int n,a,b,metric,width,tours;
        long nodes;
        std::uint64_t small,large;
        const bool spread=argc>2 && std::string(argv[argc-1])=="spread";
        const bool bitrev=argc>2 && std::string(argv[argc-1])=="bitrev";
        if (spread || bitrev) --argc;
        const int centered_cycle=argc>=3?std::stoi(argv[2]):0;
        const int signed_cycle=argc>=4?std::stoi(argv[3]):0;
        const int stride=argc==5?std::stoi(argv[4]):1;
        if ((argc<2 || argc>5) || signed_cycle < -4096 || signed_cycle > 4096 ||
            !(std::cin>>n>>a>>b>>metric>>width>>tours>>nodes>>small>>large) || n<2 || b<=0 ||
            4LL*a<=b || a>=b || metric<0 || metric>2 || width<2 || tours<1 || nodes<1)
            return 2;
        if (centered_cycle && (metric==0 || centered_cycle<=n || centered_cycle>4096)) return 2;
        const int phase_size=std::abs(signed_cycle);
        if (phase_size && (stride<=0 || stride>=phase_size || phase_size%stride ||
            phase_size-stride<n || (signed_cycle<0 && (phase_size/stride)%2==0) ||
            large>=(1ULL<<62) || small>=large))
            return 2;
        Rows rows(n,std::vector<Z>(n));
        for (auto &row:rows) for (Z &x:row) if (!(std::cin>>x)) return 2;
        PhysicalObserver observer{small,large,argv[1],phase_size,stride,signed_cycle<0};
        for (int i=0;i<n;++i) observer.grade(rows,i,0,i,"input");
        Reducer r{std::move(rows),n,metric,false,500000,0,0,F(a)/b,
                  std::vector<F>(n),std::vector<std::vector<F>>(n,std::vector<F>(n))};
        r.centered_cycle=centered_cycle;
        r.run();
        for (int i=0;i<n;++i) observer.grade(r.rows,i,0,i,"initial_relax");
        const auto starts=window_starts(n,width,spread,bitrev);
        if (bitrev) {
            std::cerr<<"window_order bitrev";
            for (int first:starts) std::cerr<<" "<<first;
            std::cerr<<'\n';
        }
        if (spread) {
            std::cerr<<"window_order spread";
            for (int first:starts) std::cerr<<" "<<first;
            std::cerr<<'\n';
        }
        for (int tour=0;tour<tours;++tour) {
            int improved=0;
            long visited=0;
            for (int first:starts) {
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
            if (improved==0) break; // frame is a local optimum for this width/order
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
