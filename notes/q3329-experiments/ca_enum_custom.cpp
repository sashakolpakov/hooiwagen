// Pruned enumeration for the planted Construction-A vector (tower-native
// thinning): Schnorr-style enumeration over the Gram-Schmidt profile of an
// exact-reduced basis, radius bound R2 (planted norm^2), node budget.
// Gram-Schmidt in long double guides the search only; every candidate is
// verified with exact GMP integer arithmetic in the original coordinates.
// Usage: ca_enum_custom BASIS_FILE R2 NODE_BUDGET OUTFILE
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <gmpxx.h>
using namespace std;

int n;
vector<vector<long long>> Bmat;      // basis rows (int64)
vector<vector<long double>> mu;      // GS coefficients mu[i][j], j<i
vector<long double> Bv;              // GS squared lengths
vector<long long> xcur, center_int;
vector<long double> sig;             // sig[j] = sum_{l>j} mu[l][j] x_l
long double R2d;
long long nodes = 0, node_budget = 0;
bool found = false;
vector<mpz_class> found_vec;

static long long llround_ld(long double v) { return (long long)floorl(v + 0.5L); }

long double prune_factor = 0;                 // 0 = plain radius pruning
long double prune_alpha = 1.0L;               // packet budget shape exponent
vector<long double> suffixB;                  // suffixB[i] = sum_{j>=i} B_j
long double totalB = 0;

void dfs(int i, long double partial) {
    if (found) return;
    if (++nodes > node_budget) return;
    if (nodes % 100000000LL == 0) std::cerr << "nodes=" << nodes << "\n";
    if (prune_factor > 0 && i + 1 < n) {
        // tower packet budget: assigned levels (j>i) get a share of R2
        // proportional to (assigned fraction)^alpha, times prune_factor.
        // alpha<1 allocates more budget to early (tail) packets, where
        // branching concentrates; alpha=1 is count-proportional.
        long double assigned = (long double)(n - 1 - i) / (long double)n;
        long double budget = R2d * powl(assigned, prune_alpha) * prune_factor;
        if (partial > budget) return;
    }
    if (i < 0) {
        // exact verification
        vector<mpz_class> v(n, mpz_class(0));
        for (int r = 0; r < n; ++r) if (xcur[r] != 0)
            for (int c = 0; c < n; ++c) v[c] += mpz_class((long)xcur[r]) * mpz_class((long)Bmat[r][c]);
        mpz_class nrm = 0;
        for (auto& e : v) nrm += e * e;
        if (nrm > 0 && nrm <= mpz_class((long)R2d)) {
            found = true;
            found_vec = v;
            cerr << "FOUND norm2=" << nrm << " nodes=" << nodes << "\n";
        }
        return;
    }
    long double rem = R2d - partial;
    if (rem < 0) return;
    long double center = -sig[i];
    long double rad = sqrtl(rem / (long double)Bv[i]);
    long long lo = (long long)ceill(center - rad);
    long long hi = (long long)floorl(center + rad);
    vector<long long> cand;
    for (long long v = lo; v <= hi; ++v) cand.push_back(v);
    sort(cand.begin(), cand.end(), [&](long long a, long long b) {
        return fabsl((long double)a - center) < fabsl((long double)b - center);
    });
    for (long long xv : cand) {
        long double add = (long double)(xv - center) * (xv - center) * Bv[i];
        if (partial + add > R2d) continue;
        xcur[i] = xv;
        for (int j = 0; j < i; ++j) sig[j] += mu[i][j] * (long double)xv;
        dfs(i - 1, partial + add);
        for (int j = 0; j < i; ++j) sig[j] -= mu[i][j] * (long double)xv;
        if (found || nodes > node_budget) return;
    }
}

int main(int argc, char** argv) {
    if (argc < 5) { cerr << "usage: ca_enum_custom BASIS R2 NODES OUTFILE\n"; return 2; }
    ifstream fin(argv[1]);
    string line;
    while (getline(fin, line)) {
        istringstream ss(line);
        vector<long long> row; long long v;
        while (ss >> v) row.push_back(v);
        if (!row.empty()) Bmat.push_back(row);
    }
    n = (int)Bmat.size();
    R2d = strtold(argv[2], nullptr);
    node_budget = strtoll(argv[3], nullptr, 10);
    // Gram-Schmidt in long double
    vector<vector<long double>> fall(n, vector<long double>(n));
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) fall[i][j] = (long double)Bmat[i][j];
    mu.assign(n, vector<long double>(n, 0));
    Bv.assign(n, 0);
    vector<vector<long double>> bs = fall;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            long double num = 0;
            for (int t = 0; t < n; ++t) num += fall[i][t] * bs[j][t];
            mu[i][j] = num / Bv[j];
            for (int t = 0; t < n; ++t) bs[i][t] -= mu[i][j] * bs[j][t];
        }
        long double s = 0;
        for (int t = 0; t < n; ++t) s += bs[i][t] * bs[i][t];
        Bv[i] = s;
    }
    cerr << "GS done: Bmin=" << *min_element(Bv.begin(), Bv.end())
         << " Bmax=" << *max_element(Bv.begin(), Bv.end()) << "\n";
    if (argc >= 6) prune_factor = strtold(argv[5], nullptr);
    if (argc >= 7) prune_alpha = strtold(argv[6], nullptr);
    suffixB.assign(n + 1, 0);
    for (int i = n - 1; i >= 0; --i) suffixB[i] = suffixB[i + 1] + Bv[i];
    totalB = suffixB[0];
    if (prune_factor > 0) cerr << "prune_factor=" << prune_factor << "\n";
    xcur.assign(n, 0); sig.assign(n, 0);
    dfs(n - 1, 0);
    cout << "nodes=" << nodes << " found=" << found << "\n";
    if (found) {
        ofstream fout(argv[4]);
        for (int i = 0; i < n; ++i) fout << (i ? " " : "") << found_vec[i];
        fout << "\n";
        mpz_class nrm = 0;
        for (auto& e : found_vec) nrm += e * e;
        cout << "norm2=" << nrm << "\n";
        return 0;
    }
    return 1;
}
