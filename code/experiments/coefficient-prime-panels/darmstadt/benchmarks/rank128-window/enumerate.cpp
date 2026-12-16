// Independent center-out enumeration of every signed half-point of an integer ellipsoid.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <string>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;
using Row = std::vector<Integer>;

static Integer floor_divide(Integer a, Integer b) {
    return a / b - (a % b < 0);
}

static Integer integer_sqrt(Integer a) {
    Integer i = std::sqrt(static_cast<double>(a));
    while ((i + 1) * (i + 1) <= a) ++i;
    while (i * i > a) --i;
    return i;
}

static Wide decimal(const std::string &s) {
    Wide out = 0;
    for (char c : s) {
        if (c < '0' || c > '9' || out >= (Wide(1) << 119)) std::abort();
        out = 10 * out + (c - '0');
    }
    return out;
}

struct HalfTree {
    int k;
    std::vector<Row> triangle;
    Row z, center, limit, short_mod, second;
    std::vector<Wide> long_mod;
    Integer cap, small, visits = 0, leaves = 0;
    Wide large;
    FILE *output;

    explicit HalfTree(int rank, FILE *out) : k(rank), triangle(k, Row(k)), z(k), center(k),
        limit(k), short_mod(k), second(k), long_mod(k), output(out) {}

    void change_row(int i, Integer c) {
        if (c != 0)
            for (int j = 0; j < i; ++j)
                center[j] += c * triangle[i][j];
    }

    void record() {
        Wide a = 0, b = 0, c = 0;
        for (int j = 0; j < k; ++j) {
            a += Wide(z[j]) * short_mod[j];
            b += Wide(z[j]) * long_mod[j];
            c += Wide(z[j]) * second[j];
        }
        a = (a % small + small) % small;
        b = (b % large + large) % large;
        c = (c % 257 + 257) % 257;
        std::array<std::uint64_t, 4> label = {std::uint64_t(a), std::uint64_t(b),
                                               std::uint64_t(b >> 64), std::uint64_t(c)};
        if (std::fwrite(label.data(), sizeof(label[0]), label.size(), output) != label.size()) std::abort();
        ++leaves;
    }

    void search(int i, Integer energy, bool zero_suffix) {
        ++visits;
        if (i < 0) {
            if (!zero_suffix) record();
            return;
        }
        const Integer d = triangle[i][i];
        const Integer o = center[i];
        const Integer radius = integer_sqrt(energy);
        Integer low = -floor_divide(o + radius, d);
        const Integer high = floor_divide(radius - o, d);
        if (zero_suffix) low = std::max<Integer>(low, 0);
        if (low > high) return;
        if (low < -limit[i] || high > limit[i]) std::abort();
        const Integer mid = std::clamp(floor_divide(-o + d/2, d), low, high);
        auto take = [&](Integer c) {
            const Integer residual = o + c*d;
            if (std::abs(residual) > radius) std::abort();
            z[i] = c;
            change_row(i, c);
            search(i-1, energy-residual*residual, zero_suffix && c == 0);
            change_row(i, -c);
        };
        take(mid);
        for (Integer step = 1; mid+step <= high || mid-step >= low; ++step) {
            if (mid+step <= high) take(mid+step);
            if (mid-step >= low) take(mid-step);
        }
    }
};

int main(int argc, char **argv) {
    int rank, depth;
    Integer budget, unused1, unused2, small;
    std::string big;
    if (argc != 2 || !(std::cin >> rank >> depth >> budget >> unused1 >> unused2 >> small >> big) ||
        rank < 2 || rank > 128 || depth != 1 || budget < 1 || budget >= (Integer(1) << 52)) return 1;
    FILE *f = std::fopen(argv[1], "wb");
    if (!f) return 2;
    HalfTree tree(rank, f);
    tree.cap = budget;
    tree.small = small;
    tree.large = decimal(big);
    Wide absolute = 0;
    for (int i = 0; i < rank; ++i) {
        if (!(std::cin >> tree.limit[i] >> tree.short_mod[i] >> big >> tree.second[i])) return 3;
        tree.long_mod[i] = decimal(big);
        if (tree.limit[i] < 0 || tree.limit[i] >= (Integer(1) << 30) ||
            tree.short_mod[i] < 0 || tree.short_mod[i] >= small || tree.second[i] < 0 ||
            tree.second[i] >= 257 || tree.long_mod[i] >= tree.large) return 3;
        absolute += tree.limit[i];
    }
    if (tree.large < small || absolute * tree.large >= (Wide(1) << 125)) return 3;
    for (int i = 0; i < rank; ++i)
        for (int j = 0; j <= i; ++j)
            if (!(std::cin >> tree.triangle[i][j])) return 4;
    for (int j = 0; j < rank; ++j) {
        Wide bound = 0;
        for (int i = j; i < rank; ++i)
            bound += Wide(tree.limit[i]) * std::abs(tree.triangle[i][j]);
        if (tree.triangle[j][j] <= 0 || tree.triangle[j][j] >= (Integer(1) << 30) ||
            bound >= (Wide(1) << 51)) return 4;
    }
    int label;
    Integer c;
    const int i = rank-1;
    const Integer last = integer_sqrt(budget) / tree.triangle[i][i];
    for (Integer first = 0; first <= last; ++first) {
        if (!(std::cin >> label >> c) || label != first || c != first || c > tree.limit[i]) return 5;
        tree.visits = tree.leaves = 0;
        tree.z[i] = c;
        tree.change_row(i, c);
        const Integer residual = c * tree.triangle[i][i];
        const auto tic = std::clock();
        tree.search(i-1, budget-residual*residual, c == 0);
        tree.change_row(i, -c);
        std::cout << first << ' ' << tree.visits << ' ' << tree.leaves << " 0 "
                  << double(std::clock()-tic)/CLOCKS_PER_SEC << std::endl;
    }
    if (std::cin >> label) return 5;
    return std::fclose(f) != 0;
}
