// Verify the saved exact matrix from signed elementary quartet operations.
#include <array>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Row = std::vector<mpz_class>;
using Matrix = std::vector<Row>;

void require(bool condition, const char *text) {
    if (!condition) throw std::runtime_error(text);
}

void shear(Row &target, const Row &source, const std::array<long, 4> &coefficients) {
    for (size_t site = 0; site < target.size(); site += 4) {
        for (int to = 0; to < 4; ++to) {
            mpz_ptr dest = target[site + to].get_mpz_t();
            for (int offset = 0; offset < 4; ++offset) {
                const long c = coefficients[offset];
                if (c == 0) continue;
                const int from = (to + 4 - offset) % 4;
                mpz_srcptr donor = source[site + from].get_mpz_t();
                if (mpz_sgn(donor) == 0) continue;
                const unsigned long magnitude = c < 0 ? 0UL - static_cast<unsigned long>(c) : static_cast<unsigned long>(c);
                const bool sign_is_negative = (c < 0) != (offset > to);
                if (sign_is_negative) mpz_addmul_ui(dest, donor, magnitude);
                else mpz_submul_ui(dest, donor, magnitude);
            }
        }
    }
}

int main(int argc, char **argv) {
    try {
        require(argc == 3, "provide operation trace and native stdout");
        std::ifstream ops(argv[1]), stdout_rows(argv[2]);
        std::string tag;
        size_t n;
        require(bool(ops >> tag >> n) && tag == "quartic-ops-v1" && n >= 1 && n <= 1024,
                "invalid operation header");
        Matrix matrix(n,Row(4*n));
        for (size_t i = 0; i < n; ++i) matrix[i][4*i]=1;
        size_t shears=0, swaps=0;
        bool foot=false;
        while (ops >> tag) {
            if (tag == "done") {
                size_t written_shears, written_swaps;
                require(bool(ops >> written_shears >> written_swaps) &&
                        written_shears==shears && written_swaps==swaps,
                        "invalid operation footer");
                foot=true;
                break;
            }
            size_t k,j;
            require(bool(ops >> k >> j) && j<k && k<n,"invalid operation row indices");
            if (tag=="p") {
                require(k==j+1,"non-adjacent swap");
                std::swap(matrix[k],matrix[j]);
                ++swaps;
            } else if (tag=="s") {
                std::array<long,4> co{};
                bool nonzero=false;
                for (long &digit : co) {
                    require(bool(ops >> digit),"invalid signed multiplier");
                    nonzero=nonzero || digit!=0;
                }
                require(nonzero,"empty shear");
                shear(matrix[k],matrix[j],co);
                ++shears;
            } else {
                throw std::runtime_error("unknown committed operation");
            }
        }
        require(foot && !(ops >> tag) && ops.eof(),"incomplete or trailing operations");

        size_t final_rows=0, word_rows=0;
        mpz_class value;
        while (stdout_rows >> tag) {
            const bool final_row=tag=="matrix";
            require(final_row ? final_rows<n : tag=="word" && final_rows==0,"unexpected native stdout record");
            for (size_t digit=0; digit<4*n; ++digit) {
                require(bool(stdout_rows >> value),"truncated native row");
                if (final_row) require(value==matrix[final_rows][digit],"exact final-matrix coefficient differs");
            }
            final_rows+=final_row;
            word_rows+=!final_row;
        }
        require(stdout_rows.eof() && final_rows==n,"incomplete final matrix");
        std::cout << "{\"shears\":" << shears << ",\"swaps\":" << swaps << ",\"final_rows\":" << final_rows
                  << ",\"exact_matrix_coefficients\":" << 4*n*n << ",\"native_word_records\":" << word_rows
                  << ",\"signed_real_determinant\":1}\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
