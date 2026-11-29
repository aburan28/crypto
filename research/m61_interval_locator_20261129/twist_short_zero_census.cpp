// Exact x-only 3/4-zero-sum census on the E40 quadratic twist.
// g++ -O3 -std=c++20 m61_twist_short_zero_census.cpp -o /tmp/m61_twist_short_zero_census
// /tmp/m61_twist_short_zero_census 3500
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/resource.h>

using u64 = std::uint64_t;
using u128 = unsigned __int128;
constexpr u64 P = (1ULL << 61) - 1;

u64 plusp(u64 a, u64 b) {
  u64 v = a + b;
  return v >= P ? v - P : v;
}
u64 minusp(u64 a, u64 b) { return a >= b ? a - b : a + P - b; }
u64 mulp(u64 a, u64 b) {
  u128 z = (u128)a * b;
  u64 v = (u64)(z & P) + (u64)(z >> 61);
  v = (v & P) + (v >> 61);
  return v >= P ? v - P : v;
}
u64 powp(u64 a, u64 e) {
  u64 v = 1;
  while (e) {
    if (e & 1) v = mulp(v, a);
    a = mulp(a, a);
    e >>= 1;
  }
  return v;
}

struct Point { std::uint16_t original_x; u64 twist_x, twist_y; };
struct PairRecord { u64 sum_x; std::uint16_t i, j; std::uint8_t branch; };

int main(int argc, char** argv) {
  auto started = std::chrono::steady_clock::now();
  const int bound = argc > 1 ? std::atoi(argv[1]) : 3500;
  if (bound < 3 || bound > 10000) throw std::invalid_argument("bound outside 3..10000");
  std::vector<Point> twist;
  std::vector<int> base_index(bound, -1);
  int rational = 0;
  for (int x = 0; x < bound; ++x) {
    u64 x2 = mulp(x, x), x3 = mulp(x2, x);
    u64 f = plusp(minusp(x3, mulp(3, x)), 40);
    if (f == 0 || powp(f, (P - 1) / 2) == 1) {
      ++rational;
      continue;
    }
    u64 twist_f = minusp(0, f);
    u64 z = powp(twist_f, (P + 1) / 4);
    if (mulp(z, z) != twist_f) throw std::runtime_error("bad twist square root");
    base_index[x] = (int)twist.size();
    twist.push_back(Point{(std::uint16_t)x, minusp(0, x), z});
  }
  std::vector<u64> inv(bound);
  for (int d = 1; d < bound; ++d) {
    inv[d] = powp(d, P - 2);
    if (mulp(inv[d], d) != 1) throw std::runtime_error("bad inverse");
  }
  const std::size_t n = twist.size();
  std::vector<PairRecord> records;
  records.reserve(n * (n - 1));
  u64 triple_hits = 0;
  for (std::uint16_t i = 0; i < n; ++i) {
    for (std::uint16_t j = i + 1; j < n; ++j) {
      const Point& a = twist[i];
      const Point& b = twist[j];
      int d = b.original_x - a.original_x;
      u64 invden = minusp(0, inv[d]);  // 1/(twist_x_j-twist_x_i)
      for (std::uint8_t branch = 0; branch < 2; ++branch) {
        u64 yb = branch ? minusp(0, b.twist_y) : b.twist_y;
        u64 slope = mulp(minusp(yb, a.twist_y), invden);
        u64 sum_x = minusp(minusp(mulp(slope, slope), a.twist_x), b.twist_x);
        if (sum_x == 0 || sum_x >= P - (bound - 1)) {
          int original_x = sum_x == 0 ? 0 : (int)(P - sum_x);
          int k = base_index[original_x];
          if (k >= 0 && k != i && k != j) {
            ++triple_hits;
            if (triple_hits <= 3)
              std::cout << "triple_witness_x " << a.original_x << ' '
                        << b.original_x << ' ' << original_x << '\n';
          }
        }
        records.push_back(PairRecord{sum_x, i, j, branch});
      }
    }
  }
  std::sort(records.begin(), records.end(), [](const PairRecord& a, const PairRecord& b) {
    return a.sum_x < b.sum_x;
  });
  u64 collision_groups = 0, disjoint_collisions = 0, distinct_x = 0;
  for (std::size_t begin = 0; begin < records.size();) {
    std::size_t end = begin + 1;
    while (end < records.size() && records[end].sum_x == records[begin].sum_x) ++end;
    ++distinct_x;
    if (end - begin > 1) {
      ++collision_groups;
      for (std::size_t k = begin; k < end; ++k)
        for (std::size_t l = k + 1; l < end; ++l) {
          const auto& a = records[k];
          const auto& b = records[l];
          if (a.i != b.i && a.i != b.j && a.j != b.i && a.j != b.j) {
            ++disjoint_collisions;
            if (disjoint_collisions <= 3)
              std::cout << "quadruple_witness_x " << twist[a.i].original_x << ' '
                        << twist[a.j].original_x << ' ' << twist[b.i].original_x << ' '
                        << twist[b.j].original_x << '\n';
          }
        }
    }
    begin = end;
  }
  std::cout << "p " << P << " bound " << bound << " rational_x " << rational
            << " nonliftable_x " << n << '\n';
  std::cout << "twist_pair_x_records " << records.size() << " distinct_pair_x "
            << distinct_x << " collision_groups " << collision_groups << '\n';
  std::cout << "distinct_x_triple_zero_hits " << triple_hits
            << " disjoint_x_quadruple_zero_collisions " << disjoint_collisions << '\n';
  if (argc > 2 && std::string(argv[2]) == "--bench") {
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0) throw std::runtime_error("getrusage failed");
    std::cout << "elapsed_ms "
              << std::chrono::duration_cast<std::chrono::milliseconds>(
                     std::chrono::steady_clock::now() - started).count()
              << " peak_kib " << usage.ru_maxrss << '\n';
  }
}
