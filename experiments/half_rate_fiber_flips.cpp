// Exact finite searches for half_rate_fiber_flips.py. Compile as C++17 with -O3.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int p = 40961;
constexpr int n = 4096;
constexpr int m = 512;
constexpr int e = 8;
constexpr int omega = 243;
constexpr int beta = 8091;

int power(int x, int exponent) {
    int y = 1;
    for (; exponent; exponent >>= 1, x = x*x % p) {
        if (exponent & 1) y = y*x % p;
    }
    return y;
}

std::vector<int> subgroup_representatives() {
    std::vector<bool> marked(p);
    std::vector<int> reps;
    for (int u = 1; u < p; ++u) {
        if (marked[u]) continue;
        reps.push_back(u);
        int v = u;
        do {
            marked[v] = true;
            v = v*beta % p;
        } while (v != u);
    }
    return reps;
}

void block_gap() {
    // Rotation of the m coefficient positions acts by (u,v)->(beta*u,v/beta).
    // The next m evaluations are negatives of the first m.
    const auto reps = subgroup_representatives();
    const int binv = power(beta, p-2);
    std::vector<std::array<int, m>> backward(p);
    for (int v = 0; v < p; ++v) {
        auto &row = backward[v];
        row[0] = v;
        for (int k = 1; k < m; ++k) row[k] = row[k-1]*binv % p;
    }
    std::int64_t best = INT64_MAX;
    int best_u = 0, best_v = 0, count = 0;
    auto test = [&](int u, int v, const std::array<int, m> &forward) {
        ++count;
        std::int64_t cost = 0;
        for (int k = 0; k < m; ++k) {
            int t = forward[k]+backward[v][k];
            if (t > p/2) t -= p;
            if (t > p/2) t -= p;
            cost += static_cast<std::int64_t>(t)*t;
        }
        if (cost < best) {
            best = cost;
            best_u = u;
            best_v = v;
        }
    };
    std::array<int, m> forward{};
    for (int v : reps) test(0, v, forward);
    for (int u : reps) {
        forward[0] = u;
        for (int k = 1; k < m; ++k) forward[k] = forward[k-1]*beta % p;
        for (int v = 0; v < p; ++v) test(u, v, forward);
    }
    std::cout << "GAP " << reps.size() << ' ' << count << ' ' << best << ' '
              << best_u << ' ' << best_v << '\n';
}

void short_integral_words() {
    std::array<std::array<int, 2*n>, 2*e> values{};
    std::vector<int> index(p, -1);
    for (int j = 0; j < 2*e; ++j) {
        int exponent = 1+2*m*(j % e);
        if (j >= e) exponent = 2*n-exponent;
        const int root = power(omega, exponent);
        values[j][0] = 1;
        for (int k = 1; k < 2*n; ++k) values[j][k] = values[j][k-1]*root % p;
    }
    for (int k = 0; k < 2*n; ++k) index[values[0][k]] = k;
    std::array<std::vector<bool>, 2> seen;
    for (auto &table : seen) table.resize(1 << (2*e));
    int n3 = 0, n4 = 0;
    auto register_word = [&](int a, int b, int c) {
        const int weight = c < 0 ? 3 : 4;
        int mask = 1;
        for (int j = 1; j < 2*e; ++j) {
            const auto &v = values[j];
            int z = 1+v[a]+v[b];
            if (c >= 0) z += v[c];
            if (z % p == 0) mask |= 1<<j;
        }
        if (!seen[weight-3][mask]) {
            seen[weight-3][mask] = true;
            std::cout << "WORD " << weight << ' ' << mask << ' ' << a << ' ' << b;
            if (c >= 0) std::cout << ' ' << c;
            std::cout << '\n';
        }
    };
    for (int a = 1; a < 2*n; ++a) {
        if (a == n) continue;
        const int b3 = index[p-1-values[0][a]];
        if (b3 > a && b3 != n && b3 % n != a % n) {
            ++n3;
            register_word(a,b3,-1);
        }
        for (int b = a+1; b < 2*n; ++b) {
            if (b == n || b % n == a % n) continue;
            int target = 2*p-1-values[0][a]-values[0][b];
            if (target >= p) target -= p;
            const int c = index[target];
            if (c <= b || c == n || c % n == a % n || c % n == b % n) continue;
            ++n4;
            register_word(a,b,c);
        }
    }
    std::cout << "WORDS_CHECKED " << n3 << ' ' << n4 << '\n';
}

int main() {
    block_gap();
    short_integral_words();
}
