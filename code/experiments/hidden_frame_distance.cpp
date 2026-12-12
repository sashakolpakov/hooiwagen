// Exact binary distance certificate for a Type II graph of length 128.
// Build with c++ -O3 -std=c++20 hidden_frame_distance.cpp -o /tmp/frame-distance.
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string_view>

using Word = std::uint64_t;
constexpr int degree = 64;
constexpr std::string_view slope =
    "2100221320203021113312331223303203103331310210102323212212101133";
static_assert(slope.size() == degree);

Word check_slope() {
    Word residue = 0;
    for (int j = 0; j < degree; ++j) {
        const int value = slope[j] - '0';
        if (value < 0 || value > 3) throw std::logic_error("invalid coefficient");
        residue |= Word(value % 2) << j;
    }
    // Coefficient k of f times its conjugate is a signed autocorrelation.
    for (int k = 0; k < degree; ++k) {
        int correlation = 0;
        for (int j = 0; j < degree; ++j) {
            const int shifted = (j + k) % degree;
            const int sign = j + k < degree ? 1 : -1;
            correlation += sign * (slope[j] - '0') * (slope[shifted] - '0');
        }
        if (k == 0 && correlation % 8 != 7) throw std::logic_error("diagonal");
        if (k != 0 && correlation % 4 != 0) throw std::logic_error("off-diagonal");
    }
    return residue;
}

struct DistanceCertificate {
    std::array<Word, degree> columns{};
    std::uint64_t inspected = 0;

    void check_inputs(int start, int remaining, int max_output_weight, Word output) {
        if (remaining == 0) {
            ++inspected;
            if (std::popcount(output) <= max_output_weight)
                throw std::logic_error("word of weight at most 16");
            return;
        }
        for (int i = start; i <= degree - remaining; ++i)
            check_inputs(i + 1, remaining - 1, max_output_weight, output ^ columns[i]);
    }
};

int main() {
    const Word residue = check_slope();
    DistanceCertificate certificate;
    for (int j = 0; j < degree; ++j) certificate.columns[j] = std::rotl(residue, j);

    // All code weights are multiples of four. The generators (e_j, X^j*residue)
    // have weight divisible by four and are pairwise orthogonal by the slope tests.
    // Swapping and reversing both tracks puts the lighter track first because the
    // residue times its conjugate is one in the binary cyclic ring.
    for (int weight = 1; weight <= 8; ++weight) {
        // Rotate the occupied bit before a largest forward gap to position zero.
        // The next occupied bit then has position at least ceil(degree/weight).
        const int gap = (degree + weight - 1) / weight;
        certificate.check_inputs(gap, weight - 1, 16 - weight, residue);
    }
    const Word witness = 0x480000022001ULL;
    Word output = 0;
    for (int j = 0; j < degree; ++j)
        if ((witness >> j) & 1) output ^= certificate.columns[j];
    if (std::popcount(witness) + std::popcount(output) != 20)
        throw std::logic_error("bad upper witness");
    std::cout << "binary distance 20, " << certificate.inspected
              << " supports checked through weight 16, witness weights "
              << std::popcount(witness) << " + " << std::popcount(output) << '\n';
}
