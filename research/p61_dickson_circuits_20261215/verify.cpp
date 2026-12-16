// Exact integer comparison with the rounded CDFs. No point calculations.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <source_location>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Z = mpz_class;
using U = unsigned long;
constexpr U S = 1000000000000000000UL, V = 162661510119210228UL;
constexpr U D = 2305843010027268528UL, B = 243, K = 487;
using Grid = std::array<U, K + 1>;
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("CDF check failed at line " + std::to_string(at.line()));
}
using Row = std::vector<std::string>;
std::vector<Row> read(const std::string& path, U columns) {
    std::ifstream in(path);
    std::string line;
    check(bool(std::getline(in, line)));
    std::vector<Row> result;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        Row row;
        for (std::string s; std::getline(stream, s, ',');) row.push_back(s);
        check(row.size() == columns);
        result.push_back(row);
    }
    check(in.eof());
    return result;
}
Z power(U x, U e) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(), x, e);
    return z;
}
// Count by adjoining one coordinate of each possible signed magnitude.
std::array<Z, 4 * B + 1> capacity(U radius) {
    std::array<Z, 4 * B + 1> out;
    std::array<Z, 8> counts;
    counts.fill(1); // include the zero vector
    for (U d = 1; d < out.size(); ++d) {
        for (U j = radius; j > 0; --j)
            for (U k = 0; k < j; ++k) counts[j] += 2 * counts[k];
        out[d] = counts[radius] - 1 - (radius == 7 ? 2 * d : 0);
    }
    return out;
}
void verify_bounds(const Grid& base, const Grid& span, const Grid& split,
                   const std::vector<Row>& rows) {
    const auto p = capacity(7), q = capacity(6);
    std::array<Z, B + 1> mass{};
    mass[0] = 1;
    Z scale = 1, x = 0, y = 0;
    const Z v = V;
    for (U d = 0; d < K; ++d) {
        // Before this step the mass denominator is V^d. The CDFs x,y
        // have denominator S*V^d, including the original virtual grid.
        std::array<Z, B + 1> next{};
        Z loss = scale * q[d], total = 0;
        for (U j = 0; j <= std::min(B, d); ++j) {
            total += mass[j];
            loss += mass[j] * p[2 * (d - j)];
            const Z& stay = std::min(v, p[B + j]);
            next[j] += mass[j] * stay;
            if (j < B) next[j + 1] += mass[j] * (v - stay);
            else check(stay == v);
        }
        check(total == scale);
        const Z& stall = std::min(v, p[d]);
        Z ceiling = scale * base[d + 1] * V;
        Z span_step = x * V + (S * scale - x) * stall;
        Z split_step = y * V + (S * scale - y) * stall;
        Z split_add = y * V + S * loss;
        x = std::min(ceiling, span_step);
        y = std::min({ceiling, split_step, split_add});
        scale *= V;
        if (d + 1 == K) y = scale * S;
        // Require conservative rounding with absolute gap at most 10^-8.
        auto close = [&](U grid, const Z& value) {
            Z gap = grid * scale - value;
            check(gap >= 0 && gap <= scale * 10000000000UL);
        };
        close(span[d + 1], x);
        close(split[d + 1], y);
        close(std::stoul(rows[d][3]), S * loss);
        mass.swap(next);
    }
}

// Return S times the survival probability, with denominator D^n implicit.
Z survival(const Grid& grid, U n) {
    Z term = power(D - V, n), sum = 0;
    for (U i = 0; i < K && i <= n; ++i) {
        if (i != 0) {
            term *= V;
            term *= n + 1 - i;
            Z divisor = Z(D - V) * i;
            check(mpz_divisible_p(term.get_mpz_t(), divisor.get_mpz_t()));
            mpz_divexact(term.get_mpz_t(), term.get_mpz_t(), divisor.get_mpz_t());
        }
        sum += term * (S - grid[i]);
    }
    return sum;
}
} // namespace

int main() {
    std::map<std::string, Grid> grids;
    auto& base = grids["union"];
    auto& span = grids["span"];
    auto& split = grids["split"];
    auto a = read("virtual.csv", 2), b = read("bounds.csv", 4);
    check(a.size() == K + 1 && b.size() == K);
    for (U i = 0; i <= K; ++i) {
        check(std::stoul(a[i][0]) == i);
        base[i] = std::stoul(a[i][1]);
        if (i == 0) continue;
        check(std::stoul(b[i - 1][0]) == i);
        span[i] = std::stoul(b[i - 1][1]);
        split[i] = std::stoul(b[i - 1][2]);
    }
    verify_bounds(base, span, split, b);
    std::cout << "method,grid_rows,mixture_rows,tokens_1pct,draws_1pct,draws_below_half\n";
    auto mix = read("mixture.csv", 3);
    U checked = 0;
    for (const auto& [name, grid] : grids) {
        check(grid[0] == 0 && grid[K] == S && std::is_sorted(grid.begin(), grid.end()));
        U tokens = 0;
        while (grid[tokens + 1] <= S / 100) ++tokens;
        U count = 0, one = 0, half = 0;
        std::map<U, U> receipts;
        for (const auto& row : mix) if (row[0] == name) {
            U n = std::stoul(row[1]), value = std::stoul(row[2]);
            check(n <= 8000 && value <= S && receipts.emplace(n, value).second);
            Z denom = power(D, n);
            Z remainder = survival(grid, n);
            Z gap = remainder - (S - value) * denom;
            check(gap >= 0 && gap <= n * denom);
            if (100 * remainder >= 99 * denom * S) one = std::max(one, n);
            if (2 * remainder > S * denom) half = std::max(half, n);
            ++count;
        }
        check(receipts.at(one) <= S / 100 && receipts.at(one + 1) > S / 100);
        check(receipts.at(half) < S / 2 && receipts.at(half + 1) >= S / 2);
        checked += count;
        std::cout << name << ',' << K << ',' << count << ',' << tokens << ','
                  << one << ',' << half << '\n';
    }
    check(checked == mix.size());
}
