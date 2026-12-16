// Exact comparison chains for the fixed 486-coordinate catalog.
// Each step uses a common denominator A^d. Read chain.csv only for
// comparison with the rounded bounds, never for updating either chain.
#include <algorithm>
#include <array>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <source_location>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
using U = unsigned long;
using Z = mpz_class;
constexpr U half = 243, last = 2 * half + 1, axes = 2 * half;
const Z A = 153056304, grid("1000000000000000000"), billion = 1000000000;
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("chain check failed at line " + std::to_string(at.line()));
}

// Include the zero vector in each closed ball. A new coordinate of
// absolute size j > 0 takes either sign and leaves radius h-j.
struct Balls {
    std::array<std::array<Z, 4>, 2 * axes + 1> counts{};
    Balls() {
        counts[0].fill(1);
        for (U d = 1; d < counts.size(); ++d) {
            for (U h = 0; h <= 3; ++h) {
                counts[d][h] = counts[d - 1][h];
                for (U j = 1; j <= h; ++j) counts[d][h] += 2 * counts[d - 1][h - j];
            }
        }
        check(counts[1][2] == 5 && counts[1][3] == 7);
        // The alphabet consists of the shells of norm one and three.
        const auto& v = counts[axes];
        check(v[1] - v[0] + v[3] - v[2] == A);
    }
    Z stall(U d) const { return std::min(A, counts.at(d)[3]); }
};
std::array<Z, 3> read_row(std::ifstream& input, U index) {
    std::string line;
    check(bool(std::getline(input, line)));
    check(std::count(line.begin(), line.end(), ',') == 3);
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream row(line);
    std::array<Z, 3> fields;
    U i;
    check(bool(row >> i >> fields[0] >> fields[1] >> fields[2]));
    check(i == index && (row >> std::ws).eof());
    return fields;
}
void conservative(const Z& numerator, const Z& scale, const Z& rounded) {
    Z gap = scale * rounded - grid * numerator;
    check(gap >= 0 && gap <= billion * scale);
}

struct Chain {
    Z cdf = 0, mean = 0, previous_grid = 0;
    U one = 0, below_half = 0;
    void advance(U d, const Z& scale, const Z& stall, const Z* loss, const Z& rounded) {
        // Accumulate survival at d before advancing the denominator.
        mean = (mean + scale - cdf) * A;
        Z increment = (scale - cdf) * stall;
        if (loss && *loss < increment) increment = *loss;
        Z next_scale = scale * A;
        cdf = cdf * A + increment;
        check(cdf >= 0 && cdf <= next_scale);
        if (d + 1 == last) cdf = next_scale;
        conservative(cdf, next_scale, rounded);
        check(previous_grid <= rounded && rounded <= grid);
        previous_grid = rounded;
        if (100 * cdf <= next_scale) one = d + 1;
        if (2 * cdf < next_scale) below_half = d + 1;
        check((100 * cdf <= next_scale) == (100 * rounded <= grid));
        check((2 * cdf < next_scale) == (2 * rounded < grid));
    }
    void emit(const std::string& name, const Z& scale) const {
        check(cdf == scale && previous_grid == grid);
        std::cout << name << ',' << mean * billion / scale << ',' << one << ','
                  << below_half << '\n';
    }
};
} // namespace

int main() {
    std::ifstream input("chain.csv");
    std::string header;
    check(bool(std::getline(input, header)));
    check(header == "tokens,span_upper_e18,split_upper_e18,loss_upper_e18");
    const Balls ball;
    std::array<Z, half + 1> mass{};
    mass[0] = 1;
    Z scale = 1;
    Chain span, split;
    for (U d = 0; d < last; ++d) {
        const auto row = read_row(input, d + 1);
        std::array<Z, half + 1> next{};
        Z loss = scale * ball.counts[d][2], total = 0;
        for (U j = 0; j <= std::min(d, half); ++j) {
            total += mass[j];
            loss += mass[j] * ball.counts[2 * (d - j)][3];
            Z stall = ball.stall(half + j);
            next[j] += mass[j] * stall;
            if (j < half) next[j + 1] += mass[j] * (A - stall);
            else check(stall == A);
        }
        check(total == scale);
        if (d == 0) check(loss == 2);
        conservative(loss, scale * A, row[2]);
        const Z a = d == 0 ? Z(0) : ball.stall(d);
        span.advance(d, scale, a, nullptr, row[0]);
        split.advance(d, scale, a, &loss, row[1]);
        check(split.cdf <= span.cdf);
        scale *= A;
        mass.swap(next);
    }
    check(input.peek() == std::char_traits<char>::eof() && !input.bad());
    std::cout << "method,mean_tokens_floor_e9,tokens_1pct,tokens_below_half\n";
    span.emit("span", scale);
    split.emit("split", scale);
    std::cout.flush();
    check(std::cout.good());
}
