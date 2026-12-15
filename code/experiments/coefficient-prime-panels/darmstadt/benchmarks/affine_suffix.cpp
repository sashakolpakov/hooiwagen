// Certified necessary affine suffix searches, with contiguous Gram-Schmidt
// columns.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using I = std::int64_t;
using W = __int128_t;
constexpr int Rank = 256;
constexpr I Scale = 32768;
constexpr I MagnitudeLimit = I(1) << 31;
using Row = std::array<I, Rank>;
using Clock = std::chrono::steady_clock;

struct Suffix {
  int rank = 0, first = 0;
  I cap = 0, nodes = 0, limit = 0;
  I largest_mu = 0, initial_bound = 0;
  Row weight{}, offset{};
  std::array<Row, Rank> columns{};
  std::vector<Row> atoms;
  Clock::time_point start;
  bool stopped = false;
  double elapsed() const {
    return std::chrono::duration<double>(Clock::now() - start).count();
  }

  I floor_div(I a, I b) const { return a / b - (a % b < 0); }
  void add(int i, I coeff) {
    if (!coeff)
      return;
    // offset bounds follow from largest_mu times the guarded suffix l1 norm.
    for (int j = first; j < i; ++j)
      offset[j] += columns[i][j] * coeff;
  }

  bool survives(int i, I budget, I l1) {
    ++nodes;
    if ((nodes & 65535) == 0 && elapsed() >= limit) {
      stopped = true;
      return true;
    }
    if (i < first)
      return true;
    const I nearest = floor_div(-offset[i] + Scale / 2, Scale);
    const I center = offset[i] + Scale * nearest;
    auto try_value = [&](I coeff, I residual) {
      const I excess = std::max<I>(0, std::abs(residual) - 1 - l1);
      if (excess >= (I(1) << 30))
        return -1;
      const W cost = W(excess) * excess * weight[i];
      if (cost > budget)
        return -1;
      if (std::abs(coeff) > MagnitudeLimit - l1)
        throw std::runtime_error("suffix coefficient bound exceeded");
      add(i, coeff);
      const bool possible =
          survives(i - 1, budget - I(cost), l1 + std::abs(coeff));
      add(i, -coeff);
      return possible ? 1 : 0;
    };
    int found = try_value(nearest, center);
    if (found)
      return found > 0;
    for (int sign : {1, -1}) {
      for (I step = 1;; ++step) {
        found = try_value(nearest + sign * step, center + sign * Scale * step);
        if (found > 0)
          return true;
        if (found < 0)
          break;
      }
    }
    return false;
  }
  void run(int depth, I radius, int count, int wall) {
    int oldwall, na;
    I oldcap;
    if (!(std::cin >> rank >> oldcap >> oldwall >> na) || rank < 1 ||
        rank > Rank || depth < 1 || depth > rank || radius < 1 ||
        radius > oldcap || W(radius) * Scale * Scale >= (W(1) << 60) ||
        na < 1 || na > 10000 || wall < 1 || count < 1)
      throw std::runtime_error("invalid header or run size");
    cap = radius;
    first = rank - depth;
    limit = wall;
    for (int i = 0; i < rank; ++i) {
      if (!(std::cin >> weight[i]))
        throw std::runtime_error("missing weight");
      if (weight[i] < 1 || weight[i] > (I(1) << 55))
        throw std::runtime_error("weight range");
      for (int j = i + 1; j < rank; ++j) {
        I v;
        if (!(std::cin >> v))
          throw std::runtime_error("missing shift");
        if (v < -(I(1) << 31) || v > (I(1) << 31))
          throw std::runtime_error("mu range");
        columns[j][i] = v;
        largest_mu = std::max(largest_mu, std::abs(v));
      }
    }
    atoms.resize(na);
    for (auto &v : atoms)
      for (int i = 0; i < rank; ++i) {
        if (!(std::cin >> v[i]))
          throw std::runtime_error("missing affine reading");
        if (v[i] < -(I(1) << 56) || v[i] > (I(1) << 56))
          throw std::runtime_error("reading range");
        initial_bound = std::max(initial_bound, std::abs(v[i]));
      }
    if (W(largest_mu) * MagnitudeLimit + (2 * W(initial_bound) + 4096) / 4096 +
            Scale >=
        (W(1) << 59))
      throw std::runtime_error("column sum exceeds int64 guard");
    int nr;
    std::cin >> nr;
    if (!std::cin || nr < 1)
      throw std::runtime_error("recipe count");
    start = Clock::now();
    int checked = 0, possible = 0;
    for (int id = 0; id < std::min(nr, count); ++id) {
      int a, b, s;
      std::cin >> a >> b >> s;
      if (!std::cin || a < 0 || a >= na || b < -1 || b >= na ||
          (b < 0 ? s != 0 : (s != 1 && s != -1)))
        throw std::runtime_error("invalid recipe");
      for (int i = first; i < rank; ++i)
        offset[i] =
            floor_div(atoms[a][i] + (b < 0 ? 0 : s * atoms[b][i]) + 2048, 4096);
      const bool survives_suffix = survives(rank - 1, cap * Scale * Scale, 0);
      if (stopped)
        break;
      ++checked;
      if (survives_suffix) {
        ++possible;
        std::cout << "S " << id << "\n";
      }
      if ((checked & 8191) == 0)
        std::cerr << "progress " << checked << " " << nodes << " " << possible
                  << " " << elapsed() << std::endl;
    }
    std::cout << "END " << checked << " " << possible << " " << nodes << " "
              << elapsed() << " " << (stopped ? "timeout" : "complete") << "\n";
  }
};
int main(int argc, char **argv) {
  try {
    if (argc != 5)
      throw std::runtime_error("usage: suffix depth cap count wall-seconds");
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Suffix().run(std::stoi(argv[1]), std::stoll(argv[2]), std::stoi(argv[3]),
                 std::stoi(argv[4]));
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
