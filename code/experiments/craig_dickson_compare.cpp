// c++ -O3 -std=c++17 craig_dickson_compare.cpp -o craig_compare
// ./craig_compare emits CSV measurements. An optional --words prints the two
// checked reference words to standard error, one digit (coefficient + 1) per site.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
using Word = std::vector<int>;

// The two fixed primes are at most 10,009. Widen products explicitly.
int mul(int x, int y, int p) {
    return static_cast<int>(static_cast<std::int64_t>(x) * y % p);
}

int sub(int x, int y, int p) {
    return x < y ? x + p - y : x - y;
}

int least_nonsquare(int p) {
    std::vector<bool> square(p);
    for (int x = 0; x < p; ++x) square[mul(x,x,p)] = true;
    return static_cast<int>(std::find(square.begin(), square.end(), false) - square.begin());
}

int recurrence(int x, int a, int s, int p) {
    int previous = 2, current = x;
    for (int j = 2; j <= s; ++j) {
        std::int64_t next_sum = static_cast<std::int64_t>(x)*current
                              + static_cast<std::int64_t>(a)*(p-previous);
        int next = static_cast<int>(next_sum % p);
        previous = current;
        current = next;
    }
    return current;
}

int doubling(int x, int a, int s, int p) {
    // Maintain D_k, D_(k+1), a^k while reading the binary digits of s.
    int lower = x, upper = sub(mul(x,x,p), (2*a)%p, p), power = a;
    int leading = 1;
    while (leading <= s/2) leading *= 2;
    for (int bit = leading/2; bit != 0; bit /= 2) {
        int odd = sub(mul(lower,upper,p), mul(x,power,p), p);
        if (s & bit) {
            upper = sub(mul(upper,upper,p), (2*mul(a,power,p))%p, p);
            lower = odd;
            power = mul(a,mul(power,power,p),p);
        } else {
            lower = sub(mul(lower,lower,p), (2*power)%p, p);
            upper = odd;
            power = mul(power,power,p);
        }
    }
    return lower;
}

struct Construction {
    Word values, labels, word;
};

Construction construct(int p, int s, int a, bool fast) {
    Construction result;
    result.values.resize(p);
    Word counts(p);
    for (int x = 0; x < p; ++x) {
        int value = fast ? doubling(x,a,s,p) : recurrence(x,a,s,p);
        result.values[x] = value;
        ++counts[value];
    }
    for (int y = 0; y < p; ++y)
        if (counts[y] == s) result.labels.push_back(y);
    if (result.labels.size() < 2) throw std::runtime_error("missing full fibers");
    for (int y : result.values)
        result.word.push_back((y == result.labels[0]) - (y == result.labels[1]));
    return result;
}

void verify(const Word& word, int p, int s) {
    int integer_sum = 0, squared_norm = 0;
    Word sites, powers;
    for (int x = 0; x < p; ++x) {
        int v = word[x];
        integer_sum += v;
        squared_norm += v*v;
        if (v) {
            sites.push_back(x);
            powers.push_back(v == 1 ? 1 : p-1);
        }
    }
    if (integer_sum != 0 || squared_norm != 2*s)
        throw std::runtime_error("incorrect integer sum or squared norm");
    for (int j = 0; j < s; ++j) {
        std::int64_t sum = 0;
        for (int v : powers) sum += v;
        if (sum % p != 0) throw std::runtime_error("nonzero field moment");
        if (j+1 < s)
            for (std::size_t i = 0; i < sites.size(); ++i)
                powers[i] = mul(powers[i], sites[i], p);
    }
}

double elapsed(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration<double>(end-start).count();
}

int main(int argc, char** argv) {
    bool print_words = argc == 2 && std::string(argv[1]) == "--words";
    if (argc > 1 && !print_words) return 2;
    std::cout << "p,s,a,round,method,fibers,first_label,second_label,squared_minimum,"
                 "construction_s,verify_s,total_s\n" << std::fixed << std::setprecision(9);
    for (int p : {1009,10009}) {
        int s = (p+1)/5, a = least_nonsquare(p);
        Construction reference;
        for (int round = 1; round <= 6; ++round) {
            for (int arm = 0; arm < 2; ++arm) {
                bool fast = ((round-1+arm)%2 == 1);
                auto start = Clock::now();
                Construction result = construct(p,s,a,fast);
                auto made = Clock::now();
                verify(result.word,p,s);
                auto checked = Clock::now();
                if (reference.values.empty()) {
                    reference = result;
                    if (print_words) {
                        for (int v : result.word) std::cerr << v+1;
                        std::cerr << '\n';
                    }
                } else if (reference.values != result.values || reference.word != result.word) {
                    throw std::runtime_error("field tables or selected words differ");
                }
                std::cout << p << ',' << s << ',' << a << ',' << round << ','
                          << (fast ? "doubling" : "recurrence") << ',' << result.labels.size()
                          << ',' << result.labels[0] << ',' << result.labels[1] << ',' << 2*s
                          << ',' << elapsed(start,made) << ',' << elapsed(made,checked)
                          << ',' << elapsed(start,checked) << '\n';
            }
        }
    }
}
