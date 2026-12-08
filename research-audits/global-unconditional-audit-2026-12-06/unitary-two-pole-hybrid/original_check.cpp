#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::int64_t;
constexpr int degree = 64;
constexpr int prime = 257;
using Word = std::array<Integer, degree>;
using Profile = std::array<Integer, degree / 2>;
using Syndrome = std::array<Integer, 2>;

void require(bool holds, const char *message) {
    if (!holds) throw std::runtime_error(message);
}

Integer residue(Integer x, Integer modulus) {
    Integer result = x % modulus;
    return result < 0 ? result + modulus : result;
}

Integer product(Integer x, Integer y, Integer modulus) {
    return static_cast<Integer>((static_cast<__int128>(residue(x, modulus)) *
                                 residue(y, modulus)) % modulus);
}

Integer power(Integer x, Integer exponent, Integer modulus) {
    Integer result = 1;
    while (exponent > 0) {
        if (exponent % 2) result = product(result, x, modulus);
        x = product(x, x, modulus);
        exponent /= 2;
    }
    return result;
}

Integer inverse(Integer x, Integer modulus) {
    Integer a = residue(x, modulus), b = modulus, v = 1, w = 0;
    while (b) {
        Integer quotient = a / b;
        Integer remainder = a - quotient * b, next = v - quotient * w;
        a = b; b = remainder; v = w; w = next;
    }
    require(a == 1, "nonunit in modular inverse");
    return residue(v, modulus);
}

Integer lift_root(Integer x, Integer modulus) {
    for (Integer precision = prime; precision < modulus; precision *= prime) {
        Integer residual = power(x, degree, precision * prime) + 1;
        require(residual % precision == 0, "bad initial root");
        Integer derivative = degree * power(x, degree - 1, prime);
        Integer digit = residue(-(residual / precision) * inverse(derivative, prime), prime);
        x += precision * digit;
    }
    require(power(x, degree, modulus) == modulus - 1, "Hensel check failed");
    return x;
}

Word powers(Integer x, Integer modulus) {
    Word result{};
    result[0] = 1;
    for (int j = 1; j < degree; ++j) result[j] = product(result[j - 1], x, modulus);
    return result;
}

// The coefficient at lag 32 vanishes, and coefficients at lags 64-j and j
// are negatives. The first 32 entries therefore determine the entire value.
Profile hermitian_value(const Word &numerator, Integer denominator_squared) {
    Profile value{};
    for (int lag = 0; lag < degree / 2; ++lag) {
        Integer sum = 0;
        for (int j = 0; j < degree; ++j) {
            int k = j + lag;
            Integer partner = k < degree ? numerator[k] : -numerator[k - degree];
            sum += numerator[j] * partner;
        }
        require(sum % denominator_squared == 0, "nonintegral Hermitian coefficient");
        value[lag] = sum / denominator_squared;
    }
    return value;
}

std::array<Word, 2> witness_words() {
    std::array<Word, 2> words{};
    words[0][0] = -1; words[0][6] = 1; words[0][21] = -1; words[0][53] = -1;
    words[1][0] = -1; words[1][7] = 1; words[1][30] = 1; words[1][40] = -1;
    return words;
}

struct Case {
    std::string name;
    Integer denominator;
    int cutoff;
    std::vector<int> positive_roots;
    std::vector<int> negative_roots;
};

struct Result {
    Integer cosets = 0, center_pass = 0, nodes = 0;
    std::array<Integer, 6> count{}, integral{};
    std::array<Integer, 2> at_profile{};
};

class Enumeration {
public:
    explicit Enumeration(Case test) : test_(test), q_(test.denominator),
            scale_(q_ * q_), cap_(scale_ * test.cutoff) {
        auto words = witness_words();
        for (unsigned i = 0; i < words.size(); ++i) profiles_[i] = hermitian_value(words[i], 1);
        require(profiles_[0] != profiles_[1], "repeated witness profile");
        for (int r : test.positive_roots)
            pos_.push_back(powers(lift_root(r, scale_), scale_));
        for (int r : test.negative_roots) {
            Integer root = lift_root(r, q_);
            roots_.push_back(root);
            neg_.push_back(powers(inverse(root, q_), q_));
        }
        if (test.name == "FE") {
            for (const Word &w : words) {
                Integer value = 0;
                for (int j = 0; j < degree; ++j) value += w[j] * pos_[0][j];
                require(residue(value, q_) == 0, "listed integer witness misses P squared");
            }
        }
    }

    Result run() {
        Integer states = 1;
        for (unsigned i = 0; i < neg_.size(); ++i) states *= q_;
        std::vector<bool> seen(states, false);
        for (Integer id = 0; id < states; ++id) {
            if (seen[id]) continue;
            Syndrome amplitudes{id % q_, id / q_};
            Integer orbit = mark_orbit(amplitudes, seen);
            result_.cosets += orbit;
            Integer cost = centered_cost(amplitudes);
            if (cost > cap_) continue;
            result_.center_pass += orbit;
            word_ = center_;
            enumerate_lifts(0, cost, initial_syndrome(), orbit, id == 0);
        }
        require(result_.cosets == states, "incomplete residue enumeration");
        return result_;
    }

private:
    Case test_;
    Integer q_, scale_, cap_;
    std::vector<Integer> roots_;
    std::vector<Word> neg_, pos_;
    std::array<Profile, 2> profiles_;
    Word center_{}, word_{};
    Result result_;

    Integer mark_orbit(Syndrome start, std::vector<bool> &seen) const {
        auto current = start;
        Integer size = 0;
        do {
            Integer id = current[0] + q_ * current[1];
            require(!seen[id], "colliding rotation orbits");
            seen[id] = true;
            ++size;
            for (unsigned i = 0; i < roots_.size(); ++i)
                current[i] = product(current[i], roots_[i], q_);
        } while (current != start);
        require(size == (start == Syndrome{} ? 1 : 2 * degree), "unexpected orbit length");
        return size;
    }

    Integer centered_cost(Syndrome amplitudes) {
        Integer cost = 0;
        for (int j = 0; j < degree; ++j) {
            Integer numerator = 0;
            for (unsigned i = 0; i < neg_.size(); ++i)
                numerator += amplitudes[i] * neg_[i][j];
            center_[j] = residue(numerator + q_ / 2, q_) - q_ / 2;
            cost += center_[j] * center_[j];
        }
        return cost;
    }

    Syndrome initial_syndrome() const {
        Syndrome result{};
        for (unsigned i = 0; i < pos_.size(); ++i) {
            Integer value = 0;
            for (int j = 0; j < degree; ++j)
                value = residue(value + product(center_[j], pos_[i][j], scale_), scale_);
            require(value % q_ == 0, "envelope residue fails integrality at positive site");
            result[i] = value / q_;
        }
        return result;
    }

    void enumerate_lifts(int start, Integer cost, Syndrome syndrome, Integer orbit,
                         bool integral) {
        ++result_.nodes;
        if (syndrome == Syndrome{}) {
            require(cost % scale_ == 0, "nonintegral energy in unitary ideal");
            int grade = static_cast<int>(cost / scale_);
            result_.count[grade] += orbit;
            if (integral) result_.integral[grade] += orbit;
            if (grade == 4 && test_.name != "R") {
                Profile value = hermitian_value(word_, scale_);
                for (unsigned i = 0; i < profiles_.size(); ++i)
                    if (value == profiles_[i]) result_.at_profile[i] += orbit;
            }
        }
        // Choose the next affected site. Increasing site order makes the
        // representation unique. The centered residue minimizes each cost.
        for (int j = start; j < degree; ++j) {
            for (int sign : {-1, 1}) {
                for (Integer k = sign; ; k += sign) {
                    Integer next_cost = cost + scale_ * k * k + 2 * q_ * k * center_[j];
                    if (next_cost > cap_) break;
                    Syndrome next = syndrome;
                    for (unsigned i = 0; i < pos_.size(); ++i)
                        next[i] = residue(syndrome[i] + k * pos_[i][j], q_);
                    word_[j] = center_[j] + q_ * k;
                    enumerate_lifts(j + 1, next_cost, next, orbit, integral);
                    word_[j] = center_[j];
                }
            }
        }
    }
};

int main() {
    require(power(9, degree, prime) == prime - 1 && inverse(9, prime) == 200,
            "invalid split quartet");
    std::cout << "degree 64, p 257, prime quartet 9 248 200 57\n";
    std::vector<Case> tests{
        {"R", 1, 4, {}, {}},
        {"F", prime, 4, {9, 248}, {200, 57}},
        {"E", prime, 5, {9, 57}, {200, 248}},
        {"FE", prime * prime, 4, {9}, {200}}
    };
    std::array<std::array<Integer, 6>, 4> expected{{
        {1, 128, 8064, 333312, 10166144, 0}, {1, 0, 0, 2048, 146304, 0},
        {1, 0, 0, 0, 0, 9344}, {1, 0, 0, 0, 256, 0}
    }};
    for (unsigned i = 0; i < tests.size(); ++i) {
        const Case &test = tests[i];
        Result r = Enumeration(test).run();
        require(r.count == expected[i], "unexpected shell census");
        std::cout << test.name << " cutoff " << test.cutoff << " denominator "
                  << test.denominator << " cosets " << r.cosets << " center_pass "
                  << r.center_pass << " DFS_nodes " << r.nodes << "\n  signed";
        for (int j = 0; j <= test.cutoff; ++j) std::cout << " " << r.count[j];
        std::cout << "\n  integral";
        for (int j = 0; j <= test.cutoff; ++j) std::cout << " " << r.integral[j];
        if (i == 0) {
            std::cout << "\n  h1,h2 both attained by displayed integral witnesses\n";
        } else {
            Integer wanted = test.name == "FE" ? 2 * degree : 0;
            require(r.at_profile == std::array<Integer, 2>{wanted, wanted}, "wrong fixed-value census");
            std::cout << "\n  h1,h2 signed " << r.at_profile[0] << " " << r.at_profile[1] << "\n";
        }
    }
}
