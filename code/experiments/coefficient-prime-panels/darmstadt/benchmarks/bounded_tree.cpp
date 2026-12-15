// Enumerate both signs via one representative and reprice each leaf in the driver.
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
constexpr int MaxRank = 1024;
constexpr Int Scale = 32768;

struct Search {
    int rank = 0, seconds = 0;
    Int cap = 0, nodes = 0, leaves = 0;
    int suffix_rank = 0;
    Int suffix_cap = 0;
    std::vector<Int> weight, shift, word, histogram;
    bool timed_out = false;
    Clock::time_point start;

    void visit(int i, Int remaining, Int suffix_l1) {
        ++nodes;
        ++histogram[rank-1-i];
        if (nodes % 4096 == 0 && Clock::now() - start >= std::chrono::seconds(seconds)) {
            timed_out = true;
            return;
        }
        if (suffix_rank && i == rank - suffix_rank - 1)
            remaining += (cap - suffix_cap) * Scale * Scale;
        if (i < 0) {
            ++leaves;
            for (int j = 0; j < rank; ++j) std::cout << word[j] << (j+1 == rank ? '\n' : ' ');
            return;
        }

        Wide offset = 0;
        const Int* shifts = shift.data() + std::size_t(i) * rank;
        for (int j = i+1; j < rank; ++j) offset += Wide(shifts[j]) * word[j];
        if (offset < -(Wide(1)<<59) || offset > (Wide(1)<<59) || suffix_l1 > (Int(1)<<32))
            throw std::runtime_error("suffix exceeds the certified machine range");
        const Int numerator = -Int(offset) + Scale/2;
        const Int nearest = numerator/Scale - (numerator % Scale < 0);
        const Int center = Int(offset) + Scale*nearest;
        auto try_value = [&](Int value, Int residual) {
            // Each rounded shift has error below one; sum the suffix error in absolute value.
            const Int gap = std::max<Int>(0, std::abs(residual) - suffix_l1);
            if (gap > (Int(1)<<30)) return false;
            const Wide cost = Wide(gap) * gap * weight[i];
            if (cost > remaining) return false;
            word[i] = value;
            visit(i-1, remaining-Int(cost), suffix_l1+std::abs(value));
            return true;
        };
        if (!try_value(nearest, center) || timed_out) return;
        for (Int d=1; !timed_out && try_value(nearest+d, center+Scale*d); ++d) {}
        if (suffix_l1)
            for (Int d=1; !timed_out && try_value(nearest-d, center-Scale*d); ++d) {}
    }

    void run(int argc, char **argv) {
        if (!(std::cin >> rank >> cap >> seconds) || rank<1 || rank>MaxRank || cap<0 ||
            Wide(cap)*Scale*Scale >= (Wide(1)<<60) || seconds<=0)
            throw std::runtime_error("invalid search parameters");
        if (argc == 3) {
            suffix_rank = std::stoi(argv[1]);
            suffix_cap = std::stoll(argv[2]);
            if (suffix_rank < 1 || suffix_rank >= rank || suffix_cap < 0 || suffix_cap > cap)
                throw std::runtime_error("invalid suffix bound");
        } else if (argc != 1) {
            throw std::runtime_error("expected optional suffix dimension and squared cap");
        }
        weight.resize(rank);
        word.resize(rank);
        histogram.resize(rank+1);
        shift.resize(std::size_t(rank)*rank);
        for (int i=0; i<rank; ++i) {
            std::cin >> weight[i];
            if (weight[i]<1 || weight[i]>(Int(1)<<55)) throw std::runtime_error("weight range");
            for (int j=i+1; j<rank; ++j) {
                Int& coefficient = shift[std::size_t(i)*rank+j];
                std::cin >> coefficient;
                if (coefficient < -10'000'000'000LL || coefficient > 10'000'000'000LL)
                    throw std::runtime_error("invalid shift");
            }
        }
        if (!std::cin) throw std::runtime_error("incomplete input");
        start = Clock::now();
        visit(rank-1, (suffix_rank ? suffix_cap : cap)*Scale*Scale, 0);
        std::cerr << (timed_out ? "timeout" : "complete") << ' ' << nodes << ' ' << leaves
                  << ' ' << std::chrono::duration<double>(Clock::now()-start).count() << '\n';
        for (int j=0; j<=rank; ++j) std::cerr << histogram[j] << (j==rank ? '\n' : ' ');
    }
};

int main(int argc, char **argv) {
    try {
        Search search;
        search.run(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
