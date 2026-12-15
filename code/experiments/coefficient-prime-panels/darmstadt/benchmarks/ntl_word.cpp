// Emit exactly repriced input/incumbent vectors so a timed-out NTL run is auditable.
#include <NTL/LLL.h>
#include <NTL/version.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <string>

using namespace NTL;

static ZZ best;
static long long calls;
static std::chrono::steady_clock::time_point started;

static long long milliseconds() {
    return std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now() - started).count();
}

static long inspect(const vec_ZZ& row) {
    ++calls;
    const ZZ norm = row * row;
    if (norm > 0 && norm < best) {
        best = norm;
        std::cout << "BEST " << milliseconds() << " " << best << " " << row << std::endl;
    }
    if (calls % 5000 == 0) {
        std::cout << "PROGRESS " << milliseconds() << " " << calls << std::endl;
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    started = std::chrono::steady_clock::now();
    std::ifstream input(argv[1]);
    mat_ZZ basis;
    if (!(input >> basis) || basis.NumRows() != basis.NumCols()) return 3;
    const long block = std::stol(argv[2]);
    SetSeed(ZZ(0));
    long shortest = 0;
    best = basis[0] * basis[0];
    for (long i=1; i<basis.NumRows(); ++i) {
        const ZZ norm = basis[i] * basis[i];
        if (norm < best) { best = norm; shortest = i; }
    }
    std::cout << "INPUT " << milliseconds() << " " << best << " " << basis[shortest] << std::endl;
    std::cout << "START " << milliseconds() << " NTL " << NTL_VERSION << " block " << block << std::endl;
    const long rank = BKZ_FP(basis, 0.99, block, 0, inspect, 0);
    for (long i=0; i<basis.NumRows(); ++i) inspect(basis[i]);
    std::cout << "DONE " << milliseconds() << " rank " << rank << " inspected " << calls << std::endl;
    return rank == basis.NumRows() ? 0 : 4;
}
