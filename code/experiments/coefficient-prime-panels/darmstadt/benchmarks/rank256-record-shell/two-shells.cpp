// Enumerate a closed lower-triangular ball, keeping a lexicographically
// maximal absolute multiplier sequence from each signed rotation orbit.
#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Integer = std::int64_t;
constexpr int MaxDimension = 256;
constexpr Integer OffsetLimit = Integer{1} << 55;
constexpr Integer EntryLimit = Integer{1} << 51;
using Lengths = std::bitset<MaxDimension + 1>;

Integer floor_div(Integer value, Integer positive_divisor) {
    return value / positive_divisor - (value % positive_divisor < 0);
}

Integer integer_sqrt(Integer value) {
    auto r = static_cast<Integer>(std::sqrt(static_cast<long double>(value)));
    while (r * r > value) --r;
    while ((r + 1) * (r + 1) <= value) ++r;
    return r;
}

class ShellWalk {
public:
    ShellWalk(int dim, Integer radius_squared, Integer max_nodes)
        : n(dim), cap(radius_squared), limit(max_nodes), lower(n), coeff(n), offset(n) {
        for (int i = 0; i < n; ++i) {
            lower[i].resize(i + 1);
            for (Integer& entry : lower[i]) {
                if (!(std::cin >> entry) || entry < -EntryLimit || entry > EntryLimit)
                    throw std::runtime_error("invalid triangle entry");
            }
            if (lower[i][i] <= 0) throw std::runtime_error("nonpositive pivot");
        }
        // Every multiplier in the chosen orientation has all entries bounded
        // by its last coefficient, itself bounded at the root of the tree.
        if (integer_sqrt(cap) / lower.back().back() >= MaxDimension)
            throw std::runtime_error("multiplier exceeds the supported alphabet");
    }

    Integer run() {
        visit(n - 1, 0);
        return nodes;
    }

private:
    int n;
    Integer cap, limit, nodes = 0;
    std::vector<std::vector<Integer>> lower;
    std::vector<Integer> coeff, offset;
    Lengths positions[MaxDimension], matching[MaxDimension + 1];

    bool accept_symbol(int length, int symbol) {
        if (!length) {
            matching[1].reset();
            return true;
        }
        // An active length is a proper suffix tied with the prefix so far.
        // A newly starting suffix has length zero. The prefix symbol it
        // must match (or stay below) is at that length.
        Lengths active = matching[length];
        active.set(0);
        for (int smaller = 0; smaller < symbol; ++smaller) {
            if ((active & positions[smaller]).any()) return false;
        }
        matching[length + 1] = (active & positions[symbol]) << 1;
        return true;
    }

    void visit(int index, Integer used) {
        if (++nodes > limit) throw std::runtime_error("node limit reached");
        if (index < 0) {
            for (Integer c : coeff) std::cout << c << ' ';
            std::cout << '\n';
            return;
        }
        const Integer width = integer_sqrt(cap - used);
        const Integer shift = offset[index], pivot = lower[index][index];
        Integer high = floor_div(width - shift, pivot);
        Integer low = -floor_div(width + shift, pivot);
        if (index == n - 1) {
            low = std::max<Integer>(low, 1);
        } else {
            low = std::max(low, -coeff.back());
            high = std::min(high, coeff.back());
        }
        const int length = n - 1 - index;
        for (Integer c = high; c >= low; --c) {
            const int symbol = static_cast<int>(c < 0 ? -c : c);
            if (!accept_symbol(length, symbol)) continue;
            positions[symbol].set(length);
            coeff[index] = c;
            if (c != 0) {
                for (int j = 0; j < index; ++j) {
                    // |c|<256, |entry|<=2^51 and |offset|<=2^55 before addition.
                    offset[j] += c * lower[index][j];
                    if (offset[j] < -OffsetLimit || offset[j] > OffsetLimit)
                        throw std::runtime_error("offset range exceeded");
                }
            }
            const Integer residual = c * pivot + shift;
            // The integer endpoints ensure |residual|^2 <= cap-used <= 2^60.
            visit(index - 1, used + residual * residual);
            if (c != 0) {
                for (int j = 0; j < index; ++j) offset[j] -= c * lower[index][j];
            }
            positions[symbol].reset(length);
        }
    }
};

int main() {
    try {
        int n;
        Integer cap, limit;
        if (!(std::cin >> n >> cap >> limit) || n < 1 || n > MaxDimension ||
            cap < 0 || cap > (Integer{1} << 60) || limit < 1 || limit > (Integer{1} << 60))
            throw std::runtime_error("invalid dimension, radius or limit");
        ShellWalk walk(n, cap, limit);
        std::cerr << walk.run() << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
