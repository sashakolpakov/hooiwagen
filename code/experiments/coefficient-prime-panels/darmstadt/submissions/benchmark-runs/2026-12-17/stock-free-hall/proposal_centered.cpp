// Enumerate an exact integral diagonal sum of squares on an upper-triangular basis.
// Standard input: n, scale, squared cap, node limit, weights, triangular rows.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using i64 = std::int64_t;
using i128 = __int128_t;

i64 floor_div(i64 a, i64 b) {
    i64 quotient = a / b;
    return quotient - (a % b < 0);
}

struct Found {};

struct Search {
    int n;
    i64 scale, cap, limit, nodes = 0, leaves = 0;
    std::vector<i64> x, weights, allowance;
    std::vector<std::vector<i64>> physical;
    i64 band_low, band_high, alternating;
    std::vector<std::vector<i64>> rows;

    void visit(int i, i64 remaining, bool signed_suffix) {
        if (++nodes > limit) throw std::runtime_error("node budget exhausted");
        if (i < 0) {
            ++leaves;
            i128 squares = 0, sum = 0;
            std::vector<i128> word(n+1, 0);
            for (int j = 0; j < n; ++j) {
                i128 value = 0;
                for (int k = 0; k < n; ++k)
                    value += i128(x[k]) * physical[k][j];
                // Any point through the physical band differs from its
                // omitted coefficient by at most sqrt(band_high). One
                // augmented coefficient is zero.
                if (value < -2*band_high || value > 2*band_high) return;
                if (alternating && j % 2) value = -value;
                word[j] = value;
                squares += value * value;
                sum += value;
            }
            for (int omitted = 0; omitted <= n; ++omitted) {
                const i128 a = word[omitted];
                const i128 q = squares - 2*a*sum + (n+1)*a*a;
                if (q < band_low || q > band_high) continue;
                std::cerr << nodes << " " << leaves << "\n";
                std::cout << omitted << ' ';
                for (i64 z : x) std::cout << z << ' ';
                std::cout << '\n';
                throw Found();
            }
            return;
        }
        i128 offset = 0;
        for (int j = i + 1; j < n; ++j) offset += i128(rows[i][j]) * x[j];
        if (offset > i128(1) << 60 || offset < -(i128(1) << 60))
            throw std::runtime_error("coefficient guard exceeded");
        const i64 shift = static_cast<i64>(offset);
        // Closest integral center first. Each direction now has increasing cost.
        const i64 nearest = floor_div(-shift + scale / 2, scale);
        const i64 center = static_cast<i64>(i128(scale) * nearest + shift);
        auto affordable = [&](i64 z, i64 residual) {
            const i128 cost = i128(residual) * residual * weights[i];
            const int depth = n - i - 1;
            const i64 used = cap * scale * scale - remaining;
            if (cost > remaining || used + cost > allowance[depth]) return false;
            if (signed_suffix || z >= 0) {
                x[i] = z;
                visit(i - 1, remaining - static_cast<i64>(cost), signed_suffix || z != 0);
            }
            return true;
        };
        if (!affordable(nearest, center)) return;
        for (i64 j = 1; affordable(nearest+j, center+j*scale); ++j) {}
        if (signed_suffix)
            for (i64 j = 1; affordable(nearest-j, center-j*scale); ++j) {}

    }

    void run() {
        std::cin >> n >> scale >> cap >> limit;
        if (n < 1 || n > 256 || scale <= 0 || cap <= 0 || limit <= 0)
            throw std::runtime_error("invalid descriptor");
        x.resize(n); weights.resize(n); rows.assign(n, std::vector<i64>(n));
        for (auto &d : weights) {
            std::cin >> d;
            if (d <= 0) throw std::runtime_error("invalid weight");
        }
        for (int i = 0; i < n; ++i) {
            for (int j = i; j < n; ++j) std::cin >> rows[i][j];
            if (rows[i][i] != scale) throw std::runtime_error("invalid diagonal");
        }
        if (!std::cin || i128(cap) * scale * scale > std::numeric_limits<i64>::max())
            throw std::runtime_error("invalid cap or descriptor");
        std::cin >> band_low >> band_high >> alternating;
        allowance.resize(n);
        for (auto &bound : allowance) std::cin >> bound;
        physical.assign(n, std::vector<i64>(n));
        for (auto &row : physical) for (auto &v : row) std::cin >> v;
        if (!std::cin || band_low < 1 || band_high < band_low || band_high > cap || (alternating != 0 && alternating != 1))
            throw std::runtime_error("invalid proposal bounds");
        visit(n - 1, cap * scale * scale, false);
        std::cerr << nodes << " " << leaves << "\n";
    }
};

int main() {
    try { Search().run(); }
    catch (const Found&) { return 0; }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
