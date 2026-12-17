// Benchmark a lossless physical observation of the project's projected tours.
#include "heldout_window.hpp"
#include <array>
#include <ctime>

struct PhysicalObserver {
    std::uint64_t svp_cap, approx_cap;
    std::array<std::uint64_t,3> best{UINT64_MAX,UINT64_MAX,UINT64_MAX};
    std::uint64_t observations=0;

    void grade(const std::vector<Z> &row,int tour,int window,const char *event) {
        ++observations;
        __uint128_t physical=0;
        for (const Z y : row) {
            const __int128 coefficient=y;
            physical+=static_cast<__uint128_t>(coefficient*coefficient);
            if (physical>UINT64_MAX) return;
        }
        if (!physical) return;
        const auto q=static_cast<std::uint64_t>(physical);
        const int band=q<=svp_cap?0:q<=approx_cap?1:2;
        if (q>=best[band]) return;
        best[band]=q;
        std::cerr<<"physical "<<tour<<" "<<window<<" "<<event<<" "<<band<<" "<<q<<" "
                 <<static_cast<double>(std::clock())/CLOCKS_PER_SEC;
        for (const Z z : row) std::cerr<<" "<<z;
        std::cerr<<"\n";
    }
};

int main() {
    try {
        int n,a,b,metric,width,tours;
        long nodes;
        std::uint64_t small,large;
        if (!(std::cin>>n>>a>>b>>metric>>width>>tours>>nodes>>small>>large) || n<2 ||
            b<=0 || 4LL*a<=b || a>=b || metric<0 || metric>2 ||
            width<2 || tours<1 || nodes<1 || !small || small>=large) return 2;
        Rows rows(n,std::vector<Z>(n));
        for (auto &row : rows) for (Z &x : row) if (!(std::cin>>x)) return 2;
        PhysicalObserver observer{small,large};
        for (int i=0;i<n;++i) observer.grade(rows[i],0,i,"input");
        Reducer r{std::move(rows),n,metric,false,500000,0,0,F(a)/b,
                  std::vector<F>(n),std::vector<std::vector<F>>(n,std::vector<F>(n))};
        r.run();
        for (int i=0;i<n;++i) observer.grade(r.rows[i],0,i,"initial_relax");
        for (int tour=0;tour<tours;++tour) {
            int accepted=0;
            long visited=0;
            for (int first=0;first<n-1;++first) {
                const int end=std::min(first+width,n);
                Window window(r,first,end,nodes,tour%2?.82L:1.02L);
                window.search(end-1,0);
                visited+=window.nodes;
                if (window.winner.empty()) continue;
                insert(r,first,end,window.winner);
                observer.grade(r.rows[first],tour+1,first,"inserted");
                const int left=std::max(0,first-4);
                relax(r,left,end);
                for (int i=left;i<end;++i) observer.grade(r.rows[i],tour+1,first,"local_relax");
                if (++accepted%24==0) r.project();
            }
            std::cerr<<"tour "<<tour+1<<" inserted "<<accepted<<" nodes "<<visited<<"\n";
            r.project();
        }
        std::cerr<<"physical_observations "<<observer.observations<<"\n";
        for (const auto &row : r.rows) {
            for (int j=0;j<n;++j) std::cout<<(j?" ":"")<<row[j];
            std::cout<<"\n";
        }
    } catch (const std::exception &e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
    return 0;
}
