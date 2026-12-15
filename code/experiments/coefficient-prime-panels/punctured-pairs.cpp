// Exhaust the nonzero residue branches for the closed rank-64 packet certificate.
// Integer search data are constructed from exact rational Gram-Schmidt forms
// by punctured-fibers.py, which checks integer ranges for each emitted payload.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>

using Int = std::int64_t;
using Row = std::array<Int, 64>;
constexpr Int scale = 1 << 15;
constexpr Int weight_scale = 1 << 10;
Int prime, beta, shift;

Int multiply(Int a, Int b) {
    return static_cast<Int>(static_cast<__int128>(a) * b % prime);
}

Int evaluate(const Row& x, int offset) {
    Int s = 0;
    for (int j = 15; j >= 0; --j) {
        s = (multiply(s, beta) + x[offset+j]) % prime;
        if (s < 0) s += prime;
    }
    return s;
}

Int floor_div(Int x, Int positive) {
    return x >= 0 ? x / positive : -((-x + positive - 1) / positive);
}

Int integer_sqrt(Int x) {
    Int u = static_cast<Int>(std::sqrt(static_cast<double>(x)));
    while ((u+1)*(u+1) <= x) ++u;
    while (u*u > x) --u;
    return u;
}

struct Search {
    int n;
    Row basis[64]{}, lower[64]{}, center_form[64]{};
    Row bound{}, weight{}, inv0{}, z{}, origin{}, error{}, offset{};
    Int nodes = 0, leaves = 0;
    std::function<void(const Row&, Int)> emit;

    static void read_row(std::istream& in, Row& row, int n) {
        for (int j = 0; j < n; ++j) in >> row[j];
    }

    explicit Search(std::istream& in, bool origin_only = false) {
        in >> n;
        assert(n == 16 || n == 32 || (origin_only && n == 64));
        for (int i = 0; i < n; ++i) read_row(in, basis[i], n);
        read_row(in, bound, n);
        read_row(in, weight, n);
        for (int i = 0; i < n; ++i) read_row(in, lower[i], n);
        if (!origin_only) {
            for (int i = 0; i < n; ++i) read_row(in, center_form[i], n);
            read_row(in, inv0, n);
        }
        assert(in && *std::min_element(weight.begin(), weight.begin()+n) > 0);
    }

    void center(Int residue) {
        origin.fill(0);
        origin[0] = residue;
        for (int j = 0; j < n; ++j) {
            __int128 v = static_cast<__int128>(residue) * inv0[j];
            Int nearest = static_cast<Int>(v >= 0 ? (v+prime/2)/prime : -((-v+prime/2)/prime));
            for (int h = 0; h < n; ++h) origin[h] -= nearest * basis[j][h];
        }
        if (n == 16) assert(evaluate(origin, 0) == residue);
        Int size = 0;
        for (int h = 0; h < n; ++h) size += std::abs(origin[h]);
        offset.fill(0);
        for (int i = 0; i < n; ++i) {
            // Every floored coefficient differs from the scaled exact one by < 1.
            error[i] = size;
            for (int j = i + 1; j < n; ++j) error[i] += bound[j];
            for (int h = 0; h < n; ++h) offset[i] += origin[h] * center_form[h][i];
        }
    }

    void visit(int i, Int budget, Int cap, bool positive_half = false) {
        if (nodes == INT64_MAX) throw std::overflow_error("node count exceeds int64");
        ++nodes;
        if (i < 0) {
            ++leaves;
            Row x = origin;
            for (int j = 0; j < n; ++j) {
                if (z[j] == 0) continue;
                for (int h = 0; h < n; ++h) x[h] += z[j] * basis[j][h];
            }
            Int grade = 0;
            for (int h = 0; h < n; ++h) grade += x[h]*x[h];
            if (grade <= cap) emit(x, grade);
            return;
        }
        Int partial = offset[i];
        for (int j = i+1; j < n; ++j) partial += z[j] * lower[j][i];
        Int radius = integer_sqrt(budget/weight[i]) + error[i];
        Int first = std::max(-bound[i], -floor_div(radius+partial, scale));
        Int last = std::min(bound[i], floor_div(radius-partial, scale));
        if (positive_half) first = std::max<Int>(0, first);
        for (Int v = first; v <= last; ++v) {
            z[i] = v;
            Int excess = std::max<Int>(0, std::abs(partial + scale*v) - error[i]);
            visit(i-1, budget - weight[i]*excess*excess, cap, positive_half && v == 0);
        }
    }

    void ball(Int residue, Int cap, std::function<void(const Row&, Int)> callback) {
        if (cap < 0) return;
        center(residue);
        emit = callback;
        visit(n-1, cap*scale*scale*weight_scale, cap);
    }

    Int least_through(Int residue, Int cap) {
        Int least = cap + 1;
        ball(residue, cap, [&](const Row& x, Int grade) {
            assert(evaluate(x, 0) == residue);
            least = std::min(least, grade);
        });
        return least;
    }
};

struct Pair {
    Int residue, grade;
};

int main(int argc, char** argv) {
    Int cap;
    std::cin >> prime >> beta >> shift >> cap;
    if (argc == 2 && std::string(argv[1]) == "--origin") {
        Search search(std::cin, true);
        search.center(0);
        std::cout << "{\"words\":[";
        bool first = true;
        search.emit = [&](const Row& word, Int grade) {
            if (!grade) return;
            for (Int sign : {-1, 1}) {
                std::cout << (first ? "[" : ",[");
                first = false;
                for (int j = 0; j < search.n; ++j)
                    std::cout << (j ? "," : "") << sign * word[j];
                std::cout << "]";
            }
        };
        search.visit(search.n-1, cap*scale*scale*weight_scale, cap, true);
        std::cout << "],\"nodes\":" << search.nodes << ",\"leaves\":" << search.leaves << "}\n";
        return 0;
    }
    assert(argc == 1);
    Search pairs(std::cin), child(std::cin);
    // The caller supplies the attained child grade. The scaled budget must fit.
    assert(pairs.n == 32 && child.n == 16 && cap > 0);
    assert(static_cast<__int128>(cap) * scale * scale * weight_scale <= INT64_MAX);
    std::unordered_map<Int, Pair> cheapest;
    Int nonzero = 0;
    pairs.ball(0, cap/2, [&](const Row& x, Int grade) {
        Int t = evaluate(x, 0);
        assert(evaluate(x, 16) == multiply(t, shift));
        if (t == 0) {
            assert(grade == 0);
            return;
        }
        ++nonzero;
        Int key = t, rot = t;
        for (int j = 0; j < 16; ++j) {
            key = std::min(key, std::min(rot, prime-rot));
            rot = multiply(rot, beta);
        }
        assert(rot == prime-t);
        auto it = cheapest.find(key);
        if (it == cheapest.end() || grade < it->second.grade) cheapest[key] = {t, grade};
    });

    Int second_queries = 0;
    bool mixed = false;
    for (const auto& entry : cheapest) {
        const Pair& pair = entry.second;
        Int t2 = multiply(multiply(pair.residue, shift), shift);
        // The fourth packet is nonzero and costs at least one.
        Int remainder = cap - pair.grade;
        Int third = child.least_through(t2, remainder-1);
        if (third >= remainder) continue;
        Int t3 = multiply(t2, shift);
        ++second_queries;
        if (child.least_through(t3, remainder-third) <= remainder-third) {
            mixed = true;
            break;
        }
    }
    std::cout << "{\"pair_nodes\":" << pairs.nodes
              << ",\"pair_leaves\":" << pairs.leaves
              << ",\"nonzero_pairs\":" << nonzero
              << ",\"residue_orbits\":" << cheapest.size()
              << ",\"second_queries\":" << second_queries
              << ",\"affine_nodes\":" << child.nodes
              << ",\"affine_leaves\":" << child.leaves
              << ",\"mixed_through_cap\":" << std::boolalpha << mixed << "}\n";
}
