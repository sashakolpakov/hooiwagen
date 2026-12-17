#define main original_closed_ball_command
#include "closed_ball.cpp"
#undef main

int main() {
    Search search;
    try {
        int head;
        if (!(std::cin >> search.n >> search.scale >> search.cap >> search.limit >> head)
            || head < 1 || head >= search.n || search.n > 256
            || search.scale <= 0 || search.cap <= 0 || search.limit <= 0)
            throw std::runtime_error("invalid fixed-suffix header");
        search.x.assign(search.n, 0);
        search.weights.resize(search.n);
        search.rows.assign(search.n, std::vector<i64>(search.n));
        for (int j = head; j < search.n; ++j)
            if (!(std::cin >> search.x[j]))
                throw std::runtime_error("invalid fixed suffix");
        for (auto &w : search.weights)
            if (!(std::cin >> w) || w <= 0)
                throw std::runtime_error("invalid weights");
        for (int i = 0; i < search.n; ++i) {
            for (int j = i; j < search.n; ++j)
                if (!(std::cin >> search.rows[i][j]))
                    throw std::runtime_error("invalid triangle");
            if (search.rows[i][i] != search.scale)
                throw std::runtime_error("invalid diagonal");
        }
        i128 remaining = i128(search.cap) * search.scale * search.scale;
        if (remaining > std::numeric_limits<i64>::max())
            throw std::runtime_error("budget out of range");
        for (int i = search.n - 1; i >= head; --i) {
            i128 residual = 0;
            for (int j = i; j < search.n; ++j)
                residual += i128(search.rows[i][j]) * search.x[j];
            if (residual > i128(1) << 60 || residual < -(i128(1) << 60))
                throw std::runtime_error("suffix residual out of range");
            if (residual * residual > remaining / search.weights[i]) {
                std::cerr << "0 0 empty suffix\n";
                return 0;
            }
            remaining -= residual * residual * search.weights[i];
        }
        // The caller supplies an orientation. Both signs of each free coefficient
        // are required, even when the prescribed suffix vanishes.
        search.visit(head - 1, static_cast<i64>(remaining), true);
        std::cerr << search.nodes << ' ' << search.leaves << " complete\n";
    } catch (const std::exception &error) {
        std::cerr << search.nodes << ' ' << search.leaves << ' ' << error.what() << '\n';
        return 1;
    }
}
