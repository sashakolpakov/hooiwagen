/* Hooiwagen. See repository LICENSE for the base terms.
 * PUBLIC ATTRIBUTION CONDITION: Any person or entity using this software,
 * its copies and modifications, must ensure every public product produced
 * with it -- including benchmark results, hall-of-fame entries, publications
 * and web pages -- conspicuously states "Built upon Hooiwagen" and links to
 * this repository. Public use without it is unlicensed.
 */
/* generate_ideal_compat: clean-room reimplementation of the Ideal Lattice
 * Challenge fixture generator semantics (generate_ideal --index I --seed S)
 * WITHOUT NTL, using GMP integers.
 *
 * The determinant is the sensitive part: the organizer's find_determinant
 * seeds NTL's PRNG with (index, seed) and draws RandomLen_ZZ(10*n) bits,
 * adjusts to det = 1 (mod index), then steps det += index (testing AFTER
 * each increment, do-while style) until ProbPrime accepts. Current NTL
 * releases changed the seeded byte stream, so a modern-NTL build mints
 * different determinants than the organizer's fixtures. This tool
 * reproduces the organizer-era (NTL 5.5.2) stream exactly: MD5-based seed
 * expansion (16 compression rounds over the little-endian seed bytes plus
 * a fixed table, zero-padded blocks, no MD5 length padding), RC4 key
 * scheduling with a 256-byte key, 1024 discarded output bytes, then
 * little-endian byte assembly with truncation (RandomBits/RandomLen_ZZ
 * semantics, bit length-1 set). Validated bit-exact against the
 * determinants of the organizer ZIP fixtures in ../inputs (372/372 at
 * rank <= 20 in the Python prototype; see validate_dets.py).
 *
 * Output format mirrors the organizer binary: NTL-style matrix print,
 * then "<rank> <index> <seed>", then the cyclotomic polynomial.
 *
 * Usage: generate_ideal_compat [--index 256] [--seed 0]
 */
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <gmp.h>

namespace {

const uint32_t MD5_TAB[16] = {
    744663023UL, 1011602954UL, 3163087192UL, 3383838527UL,
    3305324122UL, 3197458079UL, 2266495600UL, 2760303563UL,
    346234297UL, 1919920720UL, 1896169861UL, 2192176675UL,
    2027150322UL, 2090160759UL, 2134858730UL, 1131796244UL};
const uint32_t MD5_IV[4] = {0x67452301UL, 0xefcdab89UL, 0x98badcfeUL, 0x10325476UL};
const uint32_t MD5_K[64] = {
    0xd76aa478,0xe8c7b756,0x242070db,0xc1bdceee,0xf57c0faf,0x4787c62a,0xa8304613,0xfd469501,
    0x698098d8,0x8b44f7af,0xffff5bb1,0x895cd7be,0x6b901122,0xfd987193,0xa679438e,0x49b40821,
    0xf61e2562,0xc040b340,0x265e5a51,0xe9b6c7aa,0xd62f105d,0x02441453,0xd8a1e681,0xe7d3fbc8,
    0x21e1cde6,0xc33707d6,0xf4d50d87,0x455a14ed,0xa9e3e905,0xfcefa3f8,0x676f02d9,0x8d2a4c8a,
    0xfffa3942,0x8771f681,0x6d9d6122,0xfde5380c,0xa4beea44,0x4bdecfa9,0xf6bb4b60,0xbebfbc70,
    0x289b7ec6,0xeaa127fa,0xd4ef3085,0x04881d05,0xd9d4d039,0xe6db99e5,0x1fa27cf8,0xc4ac5665,
    0xf4292244,0x432aff97,0xab9423a7,0xfc93a039,0x655b59c3,0x8f0ccc92,0xffeff47d,0x85845dd1,
    0x6fa87e4f,0xfe2ce6e0,0xa3014314,0x4e0811a1,0xf7537e82,0xbd3af235,0x2ad7d2bb,0xeb86d391};
const int MD5_S[4][4] = {{7,12,17,22},{5,9,14,20},{4,11,16,23},{6,10,15,21}};

inline uint32_t rol32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }

void md5_compress_block(uint32_t buf[4], const unsigned char in[64]) {
    uint32_t m[16];
    for (int i = 0; i < 16; i++)
        m[i] = in[4*i] | (in[4*i+1] << 8) | (in[4*i+2] << 16) | ((uint32_t)in[4*i+3] << 24);
    uint32_t a = buf[0], b = buf[1], c = buf[2], d = buf[3];
    for (int i = 0; i < 64; i++) {
        uint32_t f; int g;
        if (i < 16)      { f = (b & c) | (~b & d);            g = i; }
        else if (i < 32) { f = (b & d) | (c & ~d);            g = (5*i + 1) % 16; }
        else if (i < 48) { f = b ^ c ^ d;                     g = (3*i + 5) % 16; }
        else             { f = c ^ (b | ~d);                  g = (7*i) % 16; }
        uint32_t tmp = a + f + MD5_K[i] + m[g];
        a = d; d = c; c = b;
        b = b + rol32(tmp, MD5_S[i/16][i%4]);
    }
    buf[0] += a; buf[1] += b; buf[2] += c; buf[3] += d;
}

/* NTL MD5_compress1: zero-padded blocks, no length encoding. */
void md5_compress1(uint32_t buf[4], const unsigned char *in, long n) {
    long i = 0;
    while (i < n) {
        unsigned char block[64];
        long k = n - i; if (k > 64) k = 64;
        memset(block, 0, 64);
        memcpy(block, in + i, k);
        md5_compress_block(buf, block);
        i += k;
    }
}

void put_le32(unsigned char *p, uint32_t v) {
    p[0] = v & 255; p[1] = (v >> 8) & 255; p[2] = (v >> 16) & 255; p[3] = (v >> 24) & 255;
}

struct Rc4 {
    unsigned char state[256];
    int x, y;
    void prepare_key(const unsigned char *key, long keylen) {
        for (int i = 0; i < 256; i++) state[i] = (unsigned char)i;
        x = 0; y = 0;
        int index1 = 0, index2 = 0;
        for (int counter = 0; counter < 256; counter++) {
            index2 = (key[index1] + state[counter] + index2) & 255;
            unsigned char t = state[counter]; state[counter] = state[index2]; state[index2] = t;
            index1 = (index1 + 1) % keylen;
        }
    }
    void bytes(unsigned char *out, long n) {
        for (long counter = 0; counter < n; counter++) {
            x = (x + 1) & 255;
            y = (state[x] + y) & 255;
            unsigned char t = state[x]; state[x] = state[y]; state[y] = t;
            out[counter] = state[(state[x] + state[y]) & 255];
        }
    }
};

/* Organizer-era NTL SetSeed: expand seed ZZ (little-endian bytes; seed 0
 * contributes ZERO bytes) into a 256-byte RC4 key via 16 MD5 rounds. */
void ntl_set_seed(Rc4 &rc, const mpz_t seed) {
    long nb = 0;
    if (mpz_sgn(seed) > 0) nb = (long)((mpz_sizeinbase(seed, 2) + 7) / 8);
    std::vector<unsigned char> txt(nb + 68, 0);
    if (nb > 0) {
        std::vector<unsigned char> sb(nb);
        mpz_export(sb.data(), nullptr, -1, 1, 1, 0, seed); /* little-endian limbs of 1 byte */
        memcpy(txt.data() + 4, sb.data(), nb);
    }
    for (int i = 0; i < 16; i++) put_le32(txt.data() + 4 + nb + 4*i, MD5_TAB[i]);
    unsigned char seed_bytes[256];
    for (unsigned long i = 0; i < 16; i++) {
        uint32_t buf[4] = {MD5_IV[0], MD5_IV[1], MD5_IV[2], MD5_IV[3]};
        put_le32(txt.data(), (uint32_t)i);
        md5_compress1(buf, txt.data(), nb + 68);
        for (int j = 0; j < 4; j++) put_le32(seed_bytes + 16*i + 4*j, buf[j]);
    }
    rc.prepare_key(seed_bytes, 256);
    unsigned char discard[256];
    for (int i = 0; i < 4; i++) rc.bytes(discard, 256); /* discard first 1024 bytes */
}

/* RandomLen_ZZ(L): RandomBits(L-1) little-endian, truncated, top bit set. */
void random_len(Rc4 &rc, mpz_t out, long L) {
    long nb = (L - 1 + 7) / 8;
    std::vector<unsigned char> buf(nb);
    rc.bytes(buf.data(), nb);
    mpz_import(out, nb, -1, 1, 1, 0, buf.data()); /* little-endian */
    mpz_tdiv_r_2exp(out, out, L - 1);
    mpz_setbit(out, L - 1);
}

void find_determinant(mpz_t det, long index, long length, Rc4 &rc) {
    random_len(rc, det, length);
    mpz_t tmp; mpz_init(tmp);
    mpz_sub_ui(tmp, det, 1);
    mpz_fdiv_r_ui(tmp, tmp, (unsigned long)index);
    mpz_sub(det, det, tmp);
    mpz_clear(tmp);
    do {
        mpz_add_ui(det, det, (unsigned long)index);
    } while (mpz_probab_prime_p(det, 20) == 0);
}

/* --- polynomials over Z (ascending coefficients), mpz --- */
struct Mpz {
    mpz_t v;
    Mpz() { mpz_init(v); }
    Mpz(const Mpz &o) { mpz_init(v); mpz_set(v, o.v); }
    Mpz &operator=(const Mpz &o) { if (this != &o) mpz_set(v, o.v); return *this; }
    ~Mpz() { mpz_clear(v); }
};

struct Poly {
    std::vector<Mpz> c;
    Poly() {}
    Poly(int n) : c(n) {}
    int deg() const { int d = (int)c.size() - 1; while (d > 0 && mpz_sgn(c[d].v) == 0) d--; return d; }
};

Poly poly_mul(const Poly &a, const Poly &b) {
    Poly r((int)a.c.size() + (int)b.c.size() - 1);
    for (size_t i = 0; i < a.c.size(); i++) if (mpz_sgn(a.c[i].v))
        for (size_t j = 0; j < b.c.size(); j++) if (mpz_sgn(b.c[j].v))
            mpz_addmul(r.c[i+j].v, a.c[i].v, b.c[j].v);
    return r;
}

/* exact division: num = den * q (den monic in our use, but do general) */
Poly poly_div_exact(const Poly &num, const Poly &den) {
    Poly rem = num;
    Poly q((int)num.c.size() - den.deg());
    mpz_t coef, t; mpz_init(coef); mpz_init(t);
    for (int k = (int)num.c.size() - 1 - den.deg(); k >= 0; k--) {
        mpz_set(coef, rem.c[k + den.deg()].v);
        mpz_set(q.c[k].v, coef);
        for (int j = 0; j <= den.deg(); j++) {
            mpz_mul(t, coef, den.c[j].v);
            mpz_sub(rem.c[k+j].v, rem.c[k+j].v, t);
        }
    }
    mpz_clear(coef); mpz_clear(t);
    return q;
}

std::map<long, Poly> g_phi_cache;
Poly find_cyclotomic(long index) {
    auto it = g_phi_cache.find(index);
    if (it != g_phi_cache.end()) return it->second;
    Poly result;
    if (index == 1) {
        result = Poly(2);
        mpz_set_si(result.c[0].v, -1); mpz_set_si(result.c[1].v, 1);
    } else {
        Poly denom(1); mpz_set_ui(denom.c[0].v, 1);
        for (long i = 1; i <= index - 1; i++) {
            if (index % i == 0) {
                Poly p = find_cyclotomic(i);
                denom = poly_mul(denom, p);
                /* trim trailing zeros for degree computations */
                while (denom.c.size() > 1 && mpz_sgn(denom.c.back().v) == 0) { denom.c.pop_back(); }
            }
        }
        Poly numer((size_t)index + 1);
        mpz_set_si(numer.c[0].v, -1); mpz_set_ui(numer.c[index].v, 1);
        result = poly_div_exact(numer, denom);
        while (result.c.size() > 1 && mpz_sgn(result.c.back().v) == 0) { result.c.pop_back(); }
    }
    g_phi_cache[index] = result;
    return result;
}

void find_unity_root(mpz_t alpha, long index, const mpz_t det, const Poly &phi) {
    mpz_t e, gen, tmp; mpz_init(e); mpz_init(gen); mpz_init(tmp);
    mpz_sub_ui(e, det, 1); mpz_fdiv_q_ui(e, e, (unsigned long)index);
    mpz_set_ui(gen, 1);
    while (1) {
        mpz_add_ui(gen, gen, 1);
        mpz_powm(alpha, gen, e, det);
        /* eval phi(alpha) mod det (Horner) */
        mpz_set_ui(tmp, 0);
        for (int k = phi.deg(); k >= 0; k--) {
            mpz_mul(tmp, tmp, alpha);
            mpz_add(tmp, tmp, phi.c[k].v);
        }
        mpz_fdiv_r(tmp, tmp, det);
        if (mpz_sgn(tmp) == 0) break;
    }
    mpz_clear(e); mpz_clear(gen); mpz_clear(tmp);
}

} /* namespace */

int main(int argc, char **argv) {
    long index = 256;
    mpz_t seed; mpz_init_set_ui(seed, 0);
    for (int i = 1; i < argc; i++) {
        if (std::string(argv[i]) == "--index" && i + 1 < argc) index = atol(argv[++i]);
        else if (std::string(argv[i]) == "--seed" && i + 1 < argc) mpz_set_str(seed, argv[++i], 10);
        else { std::fprintf(stderr, "syntax: generate_ideal_compat [--index N] [--seed S]\n"); return 1; }
    }
    Poly phi = find_cyclotomic(index);
    long n = phi.deg();
    Rc4 rc;
    ntl_set_seed(rc, seed);
    mpz_t det, alpha; mpz_init(det); mpz_init(alpha);
    find_determinant(det, index, 10 * n, rc);
    find_unity_root(alpha, index, det, phi);

    /* matrix B: B(0,0)=det; B(i,0)=det - alpha^(i) mod det (i>=1, 0-based row);
       B(i,i)=1; else 0. NTL print format. */
    mpz_t pw, val, expi; mpz_init(pw); mpz_init(val); mpz_init(expi);
    for (long i = 0; i < n; i++) {
        std::printf(i == 0 ? "[[" : "[");
        for (long j = 0; j < n; j++) {
            if (j) std::putchar(' ');
            if (j == 0) {
                if (i == 0) {
                    mpz_out_str(stdout, 10, det);
                } else {
                    mpz_set_ui(expi, (unsigned long)i);
                    mpz_powm(pw, alpha, expi, det);
                    mpz_sub(val, det, pw);
                    mpz_out_str(stdout, 10, val);
                }
            } else if (j == i) {
                std::putchar('1');
            } else {
                std::putchar('0');
            }
        }
        std::printf("]\n");
    }
    std::printf("]\n%ld %ld ", n, index);
    mpz_out_str(stdout, 10, seed);
    std::printf("\n[");
    for (int k = 0; k <= phi.deg(); k++) {
        if (k) std::putchar(' ');
        mpz_out_str(stdout, 10, phi.c[k].v);
    }
    std::printf("]\n");
    return 0;
}
