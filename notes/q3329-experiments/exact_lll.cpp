// Exact LLL with rational Gram-Schmidt (GMP mpq_class).
// No floating point anywhere: every size-reduction / Lovasz decision is exact,
// so the fplll "infinite loop in babai" failure mode cannot occur.
// Usage: exact_lll <basis-file> <out-file> [delta_num delta_den]
// Input/output: plain whitespace integer rows, one vector per line.
// Prints: swaps, reductions, shortest row squared norm.
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <gmpxx.h>

using mpz_class = mpz_class;
using Rat = mpq_class;

static mpz_class round_nearest(const Rat& x) {
    Rat y = x + Rat(1, 2);
    mpz_class num = y.get_num(), den = y.get_den();
    mpz_class q = num / den; // truncates toward zero
    if (num < 0 && (num % den) != 0) q -= 1; // floor
    return q;
}

int main(int argc, char** argv) {
    if (argc < 3) { std::cerr << "usage: exact_lll in out [delta_num delta_den]\n"; return 2; }
    std::ifstream fin(argv[1]);
    if (!fin) { std::cerr << "cannot open input\n"; return 2; }
    std::vector<std::vector<mpz_class>> b;
    std::string line;
    while (std::getline(fin, line)) {
        std::istringstream ss(line);
        std::vector<mpz_class> row;
        mpz_class x;
        while (ss >> x) row.push_back(x);
        if (!row.empty()) b.push_back(row);
    }
    const int n = (int)b.size();
    const int m = (int)b[0].size();
    if (n == 0 || m == 0) return 2;
    // Optional tower-row order: permute input rows by bit-reversal index
    // (prep-path diversity, cf. runner --tower-order). Output rows follow
    // the permuted order; the lattice row set is unchanged.
    for (int a = 1; a < argc; ++a) {
        if (std::string(argv[a]) == "towerrows" && (n & (n - 1)) == 0 && n > 1) {
            int bits = 31 - __builtin_clz((unsigned)n);
            std::vector<std::vector<mpz_class>> pb(n);
            for (int i = 0; i < n; ++i) {
                int rev = 0, x = i;
                for (int t = 0; t < bits; ++t) { rev = (rev << 1) | (x & 1); x >>= 1; }
                pb[rev] = b[i];
            }
            b = pb;
            std::cerr << "towerrows permutation applied (bits=" << bits << ")\n";
        }
    }
    Rat delta(99, 100);
    if (argc >= 5) delta = Rat(mpz_class(argv[3]), mpz_class(argv[4]));

    // Gram matrix (exact integers), then LDL for mu / B.
    std::vector<std::vector<mpz_class>> G(n, std::vector<mpz_class>(n));
    for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j) {
            mpz_class s = 0;
            for (int t = 0; t < m; ++t) s += b[i][t] * b[j][t];
            G[i][j] = G[j][i] = s;
        }
    std::vector<std::vector<Rat>> mu(n, std::vector<Rat>(n));
    std::vector<Rat> B(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            Rat s(G[i][j]);
            for (int l = 0; l < j; ++l) s -= mu[i][l] * mu[j][l] * B[l];
            mu[i][j] = s / B[j];
        }
        Rat s(G[i][i]);
        for (int l = 0; l < i; ++l) s -= mu[i][l] * mu[i][l] * B[l];
        B[i] = s;
        if (B[i] <= 0) { std::cerr << "zero GSO norm at " << i << " (dependent rows?)\n"; return 3; }
    }

    long long swaps = 0, reductions = 0;
    int k = 1;
    const Rat half(1, 2);
    while (k < n) {
        for (int j = k - 1; j >= 0; --j) {
            if (mu[k][j] > half || mu[k][j] < -half) {
                mpz_class q = round_nearest(mu[k][j]);
                if (q != 0) {
                    ++reductions;
                    for (int t = 0; t < m; ++t) b[k][t] -= q * b[j][t];
                    for (int l = 0; l < j; ++l) mu[k][l] -= Rat(q) * mu[j][l];
                    mu[k][j] -= Rat(q);
                }
            }
        }
        Rat lhs = B[k];
        Rat rhs = (delta - mu[k][k - 1] * mu[k][k - 1]) * B[k - 1];
        if (lhs >= rhs) {
            ++k;
        } else {
            ++swaps;
            Rat mu_k = mu[k][k - 1];
            Rat Bnew = B[k] + mu_k * mu_k * B[k - 1];
            for (int j = 0; j < k - 1; ++j) std::swap(mu[k][j], mu[k - 1][j]);
            mu[k][k - 1] = mu_k * B[k - 1] / Bnew;
            Rat Bk_old = B[k], Bk1_old = B[k - 1];
            B[k - 1] = Bnew;
            B[k] = Bk1_old * Bk_old / Bnew;
            for (int i = k + 1; i < n; ++i) {
                Rat t = mu[i][k];
                Rat u = mu[i][k - 1];
                mu[i][k] = u - mu_k * t;
                mu[i][k - 1] = (t * Bk_old + mu_k * u * Bk1_old) / Bnew;
            }
            std::swap(b[k], b[k - 1]);
            k = std::max(1, k - 1);
        }
    }

    std::ofstream fout(argv[2]);
    mpz_class best = 0; bool first = true;
    for (int i = 0; i < n; ++i) {
        mpz_class s = 0;
        for (int t = 0; t < m; ++t) { fout << (t ? " " : "") << b[i][t]; s += b[i][t] * b[i][t]; }
        if (i + 1 < n) fout << "\n";
        if (first || s < best) { best = s; first = false; }
    }
    std::cout << "n=" << n << " swaps=" << swaps << " reductions=" << reductions
              << " shortest_sq=" << best << "\n";
    return 0;
}
