// Module reduction for cyclic Construction-A at q=3329 (exact integer ops).
// Lattice: Lambda_S = {v in Z^n : vhat_j = 0 for j in S}, n | 3328,
// module basis over R = Z[x]/(x^n-1): (g, q), g = prod_{j in S}(x - r_j) mod q.
// Jacobi-style module size reduction: mu = <b2,b1>_R / <b1,b1>_R in Q(x),
// computed by DFT division (long double) as a *proposal*; the reduction
// b2 -= round(mu) b1 is accepted only if the exact integer norm drops.
// No floating point decision ever affects correctness (no Babai loop).
// Usage: module_lll N SEED ROUNDS
#include <vector>
#include <complex>
#include <cmath>
#include <iostream>
#include <random>
#include <algorithm>
#include <numeric>
#include <gmpxx.h>
using namespace std;

const long long Q = 3329;
using Poly = vector<mpz_class>;

long long modpow(long long a, long long e) {
    long long r = 1;
    while (e) { if (e & 1) r = r * a % Q; a = a * a % Q; e >>= 1; }
    return r;
}
int prim_root_order() { // generator of F_q^*
    for (long long g = 2; g < Q; ++g) {
        long long o = Q - 1; bool ok = true;
        for (long long qq : {2LL, 13LL}) while (o % qq == 0 && modpow(g, o / qq) == 1) o /= qq;
        if (o == Q - 1) return (int)g;
    }
    return 2;
}

Poly cyclic_mul(const Poly& a, const Poly& b) {
    int n = (int)a.size();
    Poly c(n, mpz_class(0));
    for (int i = 0; i < n; ++i) if (a[i] != 0)
        for (int j = 0; j < n; ++j) if (b[j] != 0)
            c[(i + j) % n] += a[i] * b[j];
    return c;
}
// <f,h>_R[k] = sum_i f_i h_{i-k}  (cyclic autocorrelation inner product)
Poly inner_R(const Poly& f, const Poly& h) {
    int n = (int)f.size();
    Poly rev(n);
    for (int i = 0; i < n; ++i) rev[i] = h[(n - i) % n];
    return cyclic_mul(f, rev);
}
mpz_class norm2(const Poly& f) {
    mpz_class s = 0;
    for (auto& x : f) s += x * x;
    return s;
}
Poly sub_poly(const Poly& a, const Poly& b) {
    Poly c(a.size());
    for (size_t i = 0; i < a.size(); ++i) c[i] = a[i] - b[i];
    return c;
}

// DFT (radix-2, long double) for proposal mu only.
using cd = complex<long double>;
void fft(vector<cd>& a, bool invert) {
    int n = (int)a.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }
    const long double PI = acosl(-1.0L);
    for (int len = 2; len <= n; len <<= 1) {
        long double ang = 2 * PI / len * (invert ? -1 : 1);
        cd wlen(cosl(ang), sinl(ang));
        for (int i = 0; i < n; i += len) {
            cd w(1);
            for (int j = 0; j < len / 2; ++j) {
                cd u = a[i + j], v = a[i + j + len / 2] * w;
                a[i + j] = u + v; a[i + j + len / 2] = u - v; w *= wlen;
            }
        }
    }
    if (invert) for (auto& x : a) x /= n;
}
// proposal for mu = <by,bx>_R / <bx,bx>_R (cyclic), coeff-rounded to integers
Poly mu_proposal(const Poly& bx, const Poly& by) {
    int n = (int)bx.size();
    Poly A = inner_R(bx, bx), B = inner_R(by, bx);
    vector<cd> fa(n), fb(n);
    for (int i = 0; i < n; ++i) {
        fa[i] = cd((long double)A[i].get_d(), 0);
        fb[i] = cd((long double)B[i].get_d(), 0);
    }
    fft(fa, false); fft(fb, false);
    for (int i = 0; i < n; ++i) fb[i] /= fa[i];
    fft(fb, true);
    Poly mu(n);
    for (int i = 0; i < n; ++i) {
        long double v = fb[i].real();
        long long r = llround((double)v);
        mu[i] = mpz_class((long)r);
    }
    return mu;
}

// ---- poly arithmetic mod prime Q (for gcd recovery of S) ----
using Pmod = vector<long long>;
long long degmod(const Pmod& p) { long long d = (long long)p.size() - 1; while (d > 0 && p[d] == 0) --d; return d; }
Pmod modnorm(Pmod p) { for (auto& x : p) { x %= Q; if (x < 0) x += Q; } while (p.size() > 1 && p.back() == 0) p.pop_back(); return p; }
Pmod polymod_rem(Pmod a, const Pmod& b) {
    a = modnorm(a);
    long long db = degmod(b);
    long long inv_lead = modpow(b[db], Q - 2);
    while (!a.empty() && degmod(a) >= db && !(a.size() == 1 && a[0] == 0)) {
        long long d = degmod(a) - db;
        long long coef = a[degmod(a)] * inv_lead % Q;
        if ((long long)a.size() < d + (long long)b.size()) a.resize(d + b.size(), 0);
        for (size_t i = 0; i < b.size(); ++i) { a[i + d] = (a[i + d] - coef * b[i]) % Q; if (a[i + d] < 0) a[i + d] += Q; }
        a = modnorm(a);
    }
    return modnorm(a);
}
Pmod polygcd(Pmod a, Pmod b) {
    a = modnorm(a); b = modnorm(b);
    while (!(b.size() == 1 && b[0] == 0)) { Pmod r = polymod_rem(a, b); a = b; b = r; }
    return a;
}

int main(int argc, char** argv) {
    if (argc < 3) { cerr << "usage: module_lll N SEED [ROUNDS]\n"; return 2; }
    int n = atoi(argv[1]);
    unsigned long long seed = strtoull(argv[2], nullptr, 10);
    int rounds = argc > 3 ? atoi(argv[3]) : 30;
    if (n & (n - 1)) { cerr << "n must be power of two\n"; return 2; }
    int g0 = prim_root_order();
    long long r0 = modpow(g0, (Q - 1) / n);
    vector<int> roots(n);
    for (int j = 0; j < n; ++j) roots[j] = (int)modpow(r0, j);
    mt19937_64 rng(seed);
    vector<int> perm(n); iota(perm.begin(), perm.end(), 0);
    shuffle(perm.begin(), perm.end(), rng);
    vector<int> S(perm.begin(), perm.begin() + n / 2);
    sort(S.begin(), S.end());
    // g = prod (x - root) over F_q
    vector<long long> gp = {1};
    for (int j : S) {
        vector<long long> ng(gp.size() + 1, 0);
        for (size_t i = 0; i < gp.size(); ++i) {
            ng[i] = (ng[i] - gp[i] * roots[j]) % Q;
            ng[i + 1] = (ng[i + 1] + gp[i]) % Q;
        }
        gp = ng;
    }
    Poly b1(n, mpz_class(0)), b2(n, mpz_class(0));
    for (int i = 0; i < n && i < (int)gp.size(); ++i) {
        long long c = gp[i] % Q; if (c < 0) c += Q;
        b1[i] = mpz_class((long)(c <= Q / 2 ? c : c - Q));
    }
    b2[0] = mpz_class((long)Q);
    cout << "n=" << n << " seed=" << seed << " |S|=" << S.size()
         << " init norms: " << norm2(b1) << " " << norm2(b2) << "\n";
    double GH2 = n / (2 * 3.141592653589793 * 2.718281828459045) * pow((double)Q, 2.0 * (n / 2) / n);
    cout << "GH^2 ~ " << (long long)GH2 << "\n";
    for (int rd = 0; rd < rounds; ++rd) {
        bool improved = false;
        for (int dir = 0; dir < 2; ++dir) {
            Poly &bx = dir == 0 ? b1 : b2;
            Poly &by = dir == 0 ? b2 : b1;
            Poly mu = mu_proposal(bx, by);
            Poly cand = sub_poly(by, cyclic_mul(mu, bx));
            if (norm2(cand) < norm2(by)) { by = cand; improved = true; }
        }
        cout << "round " << rd << ": norms " << norm2(b1) << " " << norm2(b2)
             << (improved ? "" : " (no improvement)") << "\n" << flush;
        if (!improved) break;
    }
    // best shift combos b1 +/- x^s b2, b2 +/- x^s b1
    auto shiftp = [&](const Poly& p, int s) {
        Poly r(n);
        for (int i = 0; i < n; ++i) r[i] = p[(i - s + n) % n];
        return r;
    };
    mpz_class best = norm2(b1) < norm2(b2) ? norm2(b1) : norm2(b2);
    for (int s = 0; s < n; ++s) {
        Poly sb2 = shiftp(b2, s), sb1 = shiftp(b1, s);
        for (int sg : {1, -1}) {
            Poly c1 = b1, c2 = b2;
            for (int i = 0; i < n; ++i) { c1[i] += sg * sb2[i]; c2[i] += sg * sb1[i]; }
            mpz_class n1 = norm2(c1), n2 = norm2(c2);
            if (n1 < best) best = n1;
            if (n2 < best) best = n2;
        }
    }
    cout << "best combo norm^2 = " << best << "\n";
    // gcd recovery: d = gcd(b1, b2, x^n-1) over F_q; roots of d = recovered S
    Pmod p1(n), p2(n);
    for (int i = 0; i < n; ++i) {
        mpz_class ra = b1[i] % mpz_class((long)Q); long long a = ra.get_si(); if (a < 0) a += Q;
        mpz_class rb = b2[i] % mpz_class((long)Q); long long b = rb.get_si(); if (b < 0) b += Q;
        p1[i] = a; p2[i] = b;
    }
    Pmod xn(n + 1, 0); xn[0] = Q - 1; xn[n] = 1;
    Pmod d = polygcd(polymod_rem(p1, xn), xn);
    d = polygcd(d, polymod_rem(p2, xn));
    vector<int> Srec;
    for (int j = 0; j < n; ++j) {
        long long x = roots[j], acc = 0;
        for (int i = (int)d.size() - 1; i >= 0; --i) acc = (acc * x + d[i]) % Q;
        if (acc == 0) Srec.push_back(j);
    }
    sort(Srec.begin(), Srec.end());
    cout << "recovered |S|=" << Srec.size() << " match=" << (Srec == S) << "\n";
    return 0;
}
