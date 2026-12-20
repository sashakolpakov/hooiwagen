// Run one disjoint last-coefficient stratum of the published exact tree.
#define main original_closed_ball_command
#include "closed_ball.cpp"
#undef main

int main() {
    Search search;
    i64 suffix;
    try {
        if (!(std::cin >> search.n >> search.scale >> search.cap >> search.limit >>
              suffix) || search.n < 2 || search.n > 256 || search.scale <= 0 ||
            search.cap <= 0 || search.limit <= 0 || suffix < 0)
            throw std::runtime_error("invalid diagnostic descriptor");
        search.x.assign(search.n, 0);
        search.weights.resize(search.n);
        search.rows.assign(search.n, std::vector<i64>(search.n));
        for (auto &weight : search.weights)
            if (!(std::cin >> weight) || weight <= 0)
                throw std::runtime_error("invalid diagnostic weight");
        for (int i = 0; i < search.n; ++i) {
            for (int j = i; j < search.n; ++j)
                if (!(std::cin >> search.rows[i][j]))
                    throw std::runtime_error("invalid diagnostic triangle");
            if (search.rows[i][i] != search.scale)
                throw std::runtime_error("invalid diagnostic diagonal");
        }
        const i128 budget = i128(search.cap) * search.scale * search.scale;
        if (budget > std::numeric_limits<i64>::max() ||
            i128(suffix) * search.scale > std::numeric_limits<i64>::max())
            throw std::runtime_error("diagnostic cap out of range");
        const i64 scaled_suffix = suffix * search.scale;
        if (scaled_suffix > budget ||
            i128(scaled_suffix) * scaled_suffix > budget / search.weights.back())
            throw std::runtime_error("suffix is outside the diagnostic cap");
        const i128 spent = i128(scaled_suffix) * scaled_suffix * search.weights.back();
        search.x.back() = suffix;
        search.visit(search.n - 2, static_cast<i64>(budget - spent), suffix != 0);
        std::cerr << search.nodes << " " << search.leaves << " complete\n";
    } catch (const std::exception &error) {
        std::cerr << search.nodes << " " << search.leaves << " " << error.what() << '\n';
        return 1;
    }
}
