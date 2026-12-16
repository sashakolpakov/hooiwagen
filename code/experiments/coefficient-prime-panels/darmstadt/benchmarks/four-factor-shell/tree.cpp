// Complete integer traversal of two triangular inequalities, including optional fixed high coordinates.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <iomanip>
#include <vector>

namespace {
using I = std::int64_t;
constexpr int n = 128;
I scale, ordinary, angular, limit, z[n], fixed[n], w[n], v[n], bound[n], tri[n][n];
int free_count;
struct Count {
    static constexpr std::uint64_t base = 1000000000000000000ULL;
    std::uint64_t low = 0;
    std::vector<std::uint64_t> high;
    void add() {
        if (++low < base) return;
        low=0;
        for (auto &part:high) {
            if (++part < base) return;
            part=0;
        }
        high.push_back(1);
    }
    bool reached(std::uint64_t limit) const {
        if (high.size()>1) return true;
        auto upper=high.empty()?0:high[0];
        return upper>limit/base || (upper==limit/base && low>=limit%base);
    }
    friend std::ostream& operator<<(std::ostream& o,const Count& c) {
        if (c.high.empty()) return o<<c.low;
        o<<c.high.back();
        for (auto it=c.high.rbegin()+1;it!=c.high.rend();++it)
            o<<std::setw(18)<<std::setfill('0')<<*it;
        return o<<std::setw(18)<<std::setfill('0')<<c.low;
    }
} nodes, leaves;
std::clock_t start;

void finish(int code) {
    std::cout << "END " << code << " " << nodes << " " << leaves << " "
              << double(std::clock()-start)/CLOCKS_PER_SEC << "\n";
    std::exit(code);
}

I sqrt_floor(I x) {
    I r = static_cast<I>(std::sqrt(static_cast<double>(x)));
    while ((__int128)(r+1)*(r+1) <= x) ++r;
    while ((__int128)r*r > x) --r;
    return r;
}

I floor_div(I a, I b) {
    return a/b - (a%b < 0);
}

void visit(int j, I p, I a, bool active) {
    if (limit && nodes.reached(static_cast<std::uint64_t>(limit))) finish(2);
    nodes.add();
    if (j < 0) {
        std::cout << "Z";
        for (I x : z) std::cout << " " << x;
        std::cout << "\n";
        leaves.add();
        return;
    }
    I off = 0;
    for (int i=j+1; i<n; ++i) off += tri[j][i]*z[i];
    I rr = p/w[j];
    if (v[j]) rr = std::min(rr,a/v[j]);
    I radius = sqrt_floor(rr);
    I lo = std::max(-bound[j],-floor_div(radius+off, scale));
    I hi = std::min(bound[j],floor_div(radius-off,scale));
    if (!active) lo = std::max(I(0), lo);
    if (j >= free_count) {
        lo = std::max(lo,fixed[j]);
        hi = std::min(hi,fixed[j]);
    }
    for (I x=lo; x<=hi; ++x) {
        I h = x*scale+off;
        z[j] = x;
        visit(j-1,p-h*h*w[j],a-h*h*v[j],active || x!=0);
    }
}
}

int main() {
    start=std::clock();
    std::cin >> scale >> ordinary >> angular >> free_count >> limit;
    for (I &x:fixed) std::cin >> x;
    for (I &x:w) std::cin >> x;
    for (I &x:v) std::cin >> x;
    for (I &x:bound) std::cin >> x;
    for (auto& row:tri) for (I& x:row) std::cin >> x;
    if (!std::cin || free_count<0 || free_count>n || limit<0 ||
        ordinary<=0 || ordinary>=(I(1)<<62) || angular<=0 ||
        angular>=(I(1)<<62) || scale<=0 || scale>(I(1)<<30)) return 3;
    for (int j=0; j<n; ++j) {
        if (w[j]<=0 || v[j]<0 || bound[j]<0 || bound[j]>100000) return 3;
    }
    for (int j=0; j<n; ++j) {
        if (tri[j][j]!=scale) return 3;
        __int128 height=0;
        for (int i=0; i<n; ++i) {
            I t=tri[j][i];
            if ((i<j && t) || t < -(I(1)<<30) || t > (I(1)<<30)) return 3;
            height+=(__int128)(t<0?-t:t)*bound[i];
        }
        if (height>(I(1)<<50)) return 3;
    }
    visit(n-1,ordinary,angular,false);
    finish(0);
}
