// Enumerate in a certified lower triangular metric, pinning a largest coefficient.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;
using Clock = std::chrono::steady_clock;

struct Search {
    int n, maximum, pin;
    Wide cap;
    std::vector<Int> triangle;
    std::vector<int> coefficient, active;
    std::uint64_t nodes = 0, leaves = 0;
    Clock::time_point deadline;
    bool stopped = false;

    void visit(int column, Wide budget) {
        ++nodes;
        if ((nodes & 65535) == 0 && Clock::now() >= deadline) {
            stopped = true;
            return;
        }
        if (column < 0) {
            std::cout << "v";
            for (int j : active) std::cout << ' ' << j << ' ' << coefficient[j];
            std::cout << '\n';
            ++leaves;
            return;
        }
        Wide offset = 0;
        for (int j : active) offset += Wide(coefficient[j]) * triangle[j*n+column];
        for (int c = -pin; c <= pin && !stopped; ++c) {
            Wide residual = offset + Wide(c)*triangle[column*n+column];
            Wide cost = residual*residual;
            if (cost > budget) continue;
            if (c) {
                coefficient[column] = c;
                active.push_back(column);
            }
            visit(column-1, budget-cost);
            if (c) active.pop_back();
        }
    }

    void run() {
        auto last = triangle.back();
        if (Wide(maximum+1)*last*(maximum+1)*last <= cap)
            throw std::runtime_error("coefficient bound too small");
        for (pin = 1; pin <= maximum && !stopped; ++pin) {
            Wide cost = Wide(pin)*last*pin*last;
            if (cost > cap) break;
            coefficient[n-1] = pin;
            active.push_back(n-1);
            visit(n-2, cap-cost);
            active.pop_back();
        }
    }
};

int main(int argc,char** argv) {
    if (argc != 2) return 2;
    Search s{};
    std::string decimal;
    if (!(std::cin>>s.n>>s.maximum>>decimal) || s.n<2 || s.n>1024 ||
        s.maximum<1 || s.maximum>64 || decimal.empty()) return 2;
    for (char c : decimal) {
        if (c<'0' || c>'9') return 2;
        s.cap=10*s.cap+(c-'0');
        if (s.cap>(Wide(1)<<110)) return 2;
    }
    s.triangle.resize(s.n*s.n);
    s.coefficient.resize(s.n);
    // Every residual has magnitude at most n*maximum*2^44 < 2^61.
    for (int i=0;i<s.n;i++) for (int j=0;j<=i;j++) {
        Int& value = s.triangle[i*s.n+j];
        if (!(std::cin>>value) || value<-(Int(1)<<44) || value>(Int(1)<<44) ||
            (i==j && value<=0)) return 2;
    }
    s.deadline=Clock::now()+std::chrono::seconds(std::stoi(argv[1]));
    s.run();
    std::cout<<(s.stopped?"partial":"complete")<<' '<<s.nodes<<' '<<s.leaves<<'\n';
    return s.stopped ? 3 : 0;
}
