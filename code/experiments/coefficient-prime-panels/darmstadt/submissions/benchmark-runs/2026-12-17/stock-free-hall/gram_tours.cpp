// Bounded projected search followed by unimodular row insertion.
// Pruning and numerical projections determine proposals only.
#define main gram_fast_command
#include "gram_fast.cpp"
#undef main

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
    for (int j=pivot;j<stop-1;++j) r.swap_adjacent(j+1);
    const int tail=stop-1;
    for (int j=start;j<stop;++j) {
        if (j==pivot || !z[j-start]) continue;
        const int k=j-(j>pivot);
        const Z mult=sign*z[j-start];
        for (int l=0;l<r.n;++l) {
            const __int128 v=static_cast<__int128>(r.rows[tail][l])+
                             static_cast<__int128>(mult)*r.rows[k][l];
            if (v<std::numeric_limits<Z>::min() || v>std::numeric_limits<Z>::max())
                throw std::runtime_error("inserted coefficient overflow");
            r.rows[tail][l]=static_cast<Z>(v);
        }
        for (int l=0;l<k;++l) r.mu[tail][l]+=mult*r.mu[k][l];
        r.mu[tail][k]+=mult;
    }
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

int main() {
    try {
        int n,a,b,metric,width,tours;
        long nodes;
        if (!(std::cin>>n>>a>>b>>metric>>width>>tours>>nodes) || n<2 || b<=0 ||
            4LL*a<=b || a>=b || metric<0 || metric>2 || width<2 || tours<1 || nodes<1)
            return 2;
        Rows rows(n,std::vector<Z>(n));
        for (auto &row:rows) for (Z &x:row) if (!(std::cin>>x)) return 2;
        Reducer r{std::move(rows),n,metric,false,500000,0,0,F(a)/b,
                  std::vector<F>(n),std::vector<std::vector<F>>(n,std::vector<F>(n))};
        r.run();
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
                relax(r,std::max(0,first-4),end);
                if (++improved%24==0) r.project();
            }
            std::cerr << "tour " << tour+1 << " inserted " << improved << " nodes "<<visited<<'\n';
            r.project();
        }
        for (const auto &row:r.rows) {
            for (int j=0;j<n;++j) std::cout<<(j?" ":"")<<row[j];
            std::cout<<'\n';
        }
    } catch(const std::exception &e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
