// Enumerate an exact integral diagonal sum of squares on an upper-triangular basis.
// Standard input: n, scale, squared cap, node limit, weights, triangular rows.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using i64 = std::int64_t;
using i128 = __int128_t;

constexpr const char* order = "closed-ball-nearest-plus-minus-v1";

i64 floor_div(i64 a, i64 b) {
    i64 quotient = a / b;
    return quotient - (a % b < 0);
}

struct Search {
    int n;
    i64 scale, cap, limit, nodes = 0, leaves = 0;
    std::vector<i64> x, weights;
    std::vector<std::vector<i64>> rows;

    struct Cursor {
        bool eof = false;
        std::vector<i64> suffix;  // x[n - 1], x[n - 2], ...
    };
    struct SliceStop {
        int depth;
        bool quota;
    };
    Cursor begin, until;
    i64 resume_ancestors = 0;
    i64 budget = 0;

    void visit(int i, i64 remaining, bool signed_suffix) {
        if (++nodes > limit) throw std::runtime_error("node budget exhausted");
        if (i < 0) {
            ++leaves;
            for (auto z : x) std::cout << z << ' ';
            std::cout << '\n';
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
            if (cost > remaining) return false;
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

    void read_descriptor() {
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
        const i128 scale_square = i128(scale) * scale;
        if (!std::cin || scale_square > std::numeric_limits<i64>::max() / cap)
            throw std::runtime_error("invalid cap or descriptor");
        budget = cap * static_cast<i64>(scale_square);
    }

    void run() {
        read_descriptor();
        visit(n - 1, budget, false);
        std::cerr << nodes << " " << leaves << "\n";
    }

    Cursor read_cursor(std::istream& in) const {
        Cursor cursor;
        int depth;
        if (!(in >> depth) || depth < -1 || depth > n)
            throw std::runtime_error("invalid cursor depth");
        cursor.eof = depth == -1;
        if (!cursor.eof) {
            cursor.suffix.resize(depth);
            for (i64& z : cursor.suffix)
                if (!(in >> z)) throw std::runtime_error("invalid cursor coefficient");
        }
        return cursor;
    }

    static void write_cursor(const char* label, const Cursor& cursor) {
        std::cerr << label << ' ' << (cursor.eof ? -1 : int(cursor.suffix.size()));
        for (i64 z : cursor.suffix) std::cerr << ' ' << z;
        std::cerr << '\n';
    }

    i64 slice_shift(int i) const {
        i128 offset = 0;
        for (int j = i + 1; j < n; ++j) {
            i128 term = i128(rows[i][j]) * x[j];
            if (__builtin_add_overflow(offset, term, &offset))
                throw std::runtime_error("coefficient guard exceeded");
        }
        if (offset > (i128(1) << 60) || offset < -(i128(1) << 60))
            throw std::runtime_error("coefficient guard exceeded");
        return static_cast<i64>(offset);
    }

    bool slice_cost(i64 z, i64 shift, i64 weight, i64 squared_bound, i64& cost) const {
        const i128 residual = i128(scale) * z + shift;
        if (residual > (i128(1) << 32) || residual < -(i128(1) << 32))
            return false;
        const i128 squared = residual * residual;
        if (squared > squared_bound) return false;
        cost = static_cast<i64>(squared) * weight;
        return true;
    }

    std::vector<std::pair<int, i64>> cursor_key(const Cursor& cursor) {
        std::vector<std::pair<int, i64>> key;
        if (cursor.eof) {
            key.emplace_back(3, 0);
            return key;
        }
        i64 left = budget;
        bool signed_suffix = false;
        for (int d = 0; d < int(cursor.suffix.size()); ++d) {
            const int i = n - 1 - d;
            const i64 shift = slice_shift(i);
            const i64 z = cursor.suffix[d];
            i64 cost;
            if ((!signed_suffix && z < 0) ||
                !slice_cost(z, shift, weights[i], left / weights[i], cost))
                throw std::runtime_error("cursor outside half-tree");
            const i64 nearest = floor_div(-shift + scale / 2, scale);
            if (z < nearest) key.emplace_back(2, nearest - z);
            else if (z > nearest) key.emplace_back(1, z - nearest);
            else key.emplace_back(0, 0);
            left -= cost;
            x[i] = z;
            signed_suffix = signed_suffix || z != 0;
        }
        return key;
    }

    void visit_slice(int i, i64 left, bool signed_suffix, bool seeking, bool ending) {
        const int depth = n - i - 1;
        if (ending && depth == int(until.suffix.size())) throw SliceStop{depth, false};
        seeking = seeking && depth < int(begin.suffix.size());
        if (seeking) {
            ++resume_ancestors;
        } else {
            if (nodes == limit) throw SliceStop{depth, true};
            ++nodes;
            if (i < 0) {
                ++leaves;
                for (i64 z : x) std::cout << z << ' ';
                std::cout << '\n';
                return;
            }
        }

        const i64 shift = slice_shift(i);
        const i64 nearest = floor_div(-shift + scale / 2, scale);
        const i64 weight = weights[i];
        const i64 squared_bound = left / weight;
        auto child = [&](i64 z, bool seek = false) {
            i64 cost;
            if (!slice_cost(z, shift, weight, squared_bound, cost)) return false;
            if (signed_suffix || z >= 0) {
                x[i] = z;
                visit_slice(i - 1, left - cost, signed_suffix || z != 0, seek,
                            ending && z == until.suffix[depth]);
            }
            return true;
        };

        i64 positive = 1, negative = 1;
        bool continue_positive = true;
        if (seeking) {
            const i64 saved = begin.suffix[depth];
            if (!child(saved, true)) throw std::logic_error("validated cursor became infeasible");
            if (saved > nearest) positive = saved - nearest + 1;
            else if (saved < nearest) {
                continue_positive = false;
                negative = nearest - saved + 1;
            }
        } else if (!child(nearest)) {
            return;
        }
        if (continue_positive)
            for (i64 j = positive; child(nearest + j); ++j) {}
        if (signed_suffix)
            for (i64 j = negative; child(nearest - j); ++j) {}
    }

    static i64 cpu_ns(std::clock_t elapsed) {
        return static_cast<i64>(1.0e9L * elapsed / CLOCKS_PER_SEC);
    }

    void run_slice(const char* request) {
        const auto setup_start = std::clock();
        read_descriptor();
        std::string extra;
        if (std::cin >> extra) throw std::runtime_error("trailing descriptor data");
        std::ifstream input(request);
        begin = read_cursor(input);
        until = read_cursor(input);
        if (input >> extra) throw std::runtime_error("trailing cursor data");
        const auto validate_start = std::clock();
        const auto a = cursor_key(begin);
        const auto b = cursor_key(until);
        if (!(a < b)) throw std::runtime_error("expected a nonempty forward cursor range");

        Cursor next{true, {}};
        bool quota = false;
        const auto walk_start = std::clock();
        try {
            visit_slice(n - 1, budget, false, !begin.suffix.empty(), !until.eof);
        } catch (const SliceStop& stop) {
            quota = stop.quota;
            next.eof = false;
            for (int i = n - 1; i >= n - stop.depth; --i) next.suffix.push_back(x[i]);
        }
        if (!quota && (next.eof != until.eof || next.suffix != until.suffix))
            throw std::logic_error("a validated right boundary was missed");
        if (!std::cout.flush()) throw std::runtime_error("leaf output failed");
        const auto walk_end = std::clock();
        std::cerr << "closed-ball-slice 1\n" << "order " << order << '\n';
        write_cursor("begin", begin);
        write_cursor("requested_end", until);
        write_cursor("next", next);
        std::cerr << "status " << (quota ? "guard" : "end") << '\n'
                  << "nodes " << nodes << '\n' << "leaves " << leaves << '\n'
                  << "resume_ancestors " << resume_ancestors << '\n'
                  << "setup_cpu_ns " << cpu_ns(validate_start - setup_start) << '\n'
                  << "validation_cpu_ns " << cpu_ns(walk_start - validate_start) << '\n'
                  << "walk_cpu_ns " << cpu_ns(walk_end - walk_start) << '\n';
        if (!std::cerr) throw std::runtime_error("receipt output failed");
    }
};

int main(int argc, char** argv) {
    try {
        if (argc == 1) Search().run();
        else if (argc == 3 && std::string(argv[1]) == "--slice") Search().run_slice(argv[2]);
        else throw std::runtime_error("usage: closed_ball [--slice cursor-file]");
    }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
