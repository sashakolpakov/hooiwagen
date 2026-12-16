#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <iomanip>
#include <iostream>

using U64 = std::uint64_t;
using U128 = unsigned __int128;
constexpr unsigned dimension = 256;
constexpr U64 grid = U64{1} << 40;
constexpr U64 maximum_label = U64{1} << 24;
constexpr U64 largest_cap = 1000000000;

struct Filter {
    std::array<U64, dimension> coordinate{};
    U128 budget;

    bool excludes(U64 label, U64& visits) const {
        U128 remaining = budget;
        for (U64 coefficient : coordinate) {
            ++visits;
            U128 product = U128{label} * coefficient;
            U64 phase = static_cast<U64>(product & (grid - 1));
            U64 twice_distance = 2 * std::min(phase, grid - phase);
            U64 lower = twice_distance > label ? twice_distance - label : 0;
            U128 charge = U128{lower} * lower;
            if (charge > remaining) return true;
            remaining -= charge;
        }
        return false;
    }
};

int main() {
    U64 cap, first, last;
    if (!(std::cin >> cap >> first >> last) || cap > largest_cap ||
            first > last || last > maximum_label) return 1;
    std::array<Filter, 2> filters;
    for (Filter& filter : filters) {
        U64 weight;
        if (!(std::cin >> weight) || weight == 0 || weight > largest_cap) return 2;
        filter.budget = U128{4} * grid * grid * cap / weight;
        for (U64& coordinate : filter.coordinate)
            if (!(std::cin >> coordinate) || coordinate >= grid) return 3;
    }
    U64 visits[2]{}, excluded[2]{}, kept = 0;
    auto start = std::chrono::steady_clock::now();
    auto cpu = std::clock();
    for (U64 label = first; label <= last; ++label) {
        if (filters[0].excludes(label, visits[0])) ++excluded[0];
        else if (filters[1].excludes(label, visits[1])) ++excluded[1];
        else {
            ++kept;
            std::cout << "keep " << label << '\n';
        }
    }
    std::cout << "counts " << visits[0] << ' ' << excluded[0] << ' '
              << visits[1] << ' ' << excluded[1] << ' ' << kept << '\n'
              << std::setprecision(12) << "time " << double(std::clock() - cpu) / CLOCKS_PER_SEC << ' '
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
}
