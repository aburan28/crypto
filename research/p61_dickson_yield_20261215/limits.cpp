// Exact binomial tail inversion for the fixed probability grids in PROTOCOL.md.
// No observations or sample files are inputs to this program.
#include <gmpxx.h>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = unsigned long;
using Z = mpz_class;
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("limits check failed at line " + std::to_string(at.line()));
}
Z power(Word x, unsigned n) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(), x, n);
    return z;
}
Z choose(unsigned n, unsigned k) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(), n, k);
    return z;
}

// For k>0 the coefficient of t^i in Pr_t[X>=k] is
// (-1)^(i-k) C(n,i) C(i-1,k-1), by expanding (1-t) and summing.
// Store descending coefficients after clearing denominators at t=x/grid.
struct Tail {
    unsigned k;
    Word grid;
    Z scale;
    std::vector<Z> coefficients;
    Tail(unsigned n, unsigned threshold, Word g)
        : k(threshold), grid(g), scale(power(g, n)) {
        check(k >= 1 && k <= n && grid > 0);
        Z factor = 1;
        for (unsigned i = n; i >= k; --i) {
            Z c = factor * choose(n, i) * choose(i - 1, k - 1);
            if ((i - k) % 2) c = -c;
            coefficients.push_back(c);
            factor *= grid;
        }
    }
    Z numerator(Word x) const {
        Z value = 0;
        for (const auto& c : coefficients) {
            value *= x;
            value += c;
        }
        value *= power(x, k);
        check(value >= 0 && value <= scale);
        return value;
    }
    Word cutoff(const Z& denominator) const {
        // Largest x with tail <= 1/denominator. An exact tie stays in.
        check(denominator > 1 && numerator(0) == 0 && numerator(grid) == scale);
        Word lo = 0, hi = grid;
        while (hi - lo > 1) {
            Word mid = lo + (hi - lo) / 2;
            if (denominator * numerator(mid) <= scale) lo = mid;
            else hi = mid;
        }
        return lo;
    }
};

// Direct positive probability masses certify both neighboring grid points,
// including the reflected upper bound, without the polynomial expansion.
Z direct(unsigned n, unsigned k, Word grid, Word x, bool upper) {
    check(x <= grid);
    Z value = 0;
    unsigned first = upper ? 0 : k, last = upper ? k : n;
    for (unsigned i = first; i <= last; ++i)
        value += choose(n, i) * power(x, i) * power(grid - x, n - i);
    return value;
}
struct Limits {
    Word lower, upper;
};
Limits invert(unsigned n, unsigned k, Word grid, const Z& denominator) {
    check(k <= n);
    Word lower = k == 0 ? 0 : Tail(n, k, grid).cutoff(denominator);
    // Failures are binomial with parameter 1-t.
    Word upper = k == n ? grid : grid - Tail(n, n - k, grid).cutoff(denominator);
    Z scale = power(grid, n);
    check(lower <= upper && upper <= grid);
    if (k == 0) check(lower == 0);
    else {
        check(lower < grid && direct(n, k, grid, lower, false) * denominator <= scale);
        check(direct(n, k, grid, lower + 1, false) * denominator > scale);
    }
    if (k == n) check(upper == grid);
    else {
        check(upper > 0 && direct(n, k, grid, upper, true) * denominator <= scale);
        check(direct(n, k, grid, upper - 1, true) * denominator > scale);
    }
    return {lower, upper};
}
void controls() {
    // 3 heads out of 3 at t=1/3, or none at t=2/3: tail exactly 1/27.
    check(invert(3, 3, 12, 27).lower == 4);
    check(invert(3, 0, 12, 27).upper == 8);
    check(invert(3, 2, 12, 2).lower == 6);
    check(invert(3, 1, 12, 2).upper == 6);
    for (unsigned n = 1; n <= 5; ++n)
        for (unsigned k = 0; k <= n; ++k)
            for (int d : {2, 3, 4, 8, 16, 27, 200}) {
                auto bounds = invert(n, k, 12, d);
                Word lo = 0, hi = 12;
                for (Word x = 0; x <= 12; ++x) {
                    if (d * direct(n, k, 12, x, false) <= power(12, n)) lo = x;
                    if (d * direct(n, k, 12, x, true) <= power(12, n) && x < hi) hi = x;
                }
                check(bounds.lower == lo && bounds.upper == hi);
            }
}
} // namespace

int main() {
    controls();
    constexpr unsigned n = 128;
    constexpr Word grid = 1000000000UL;
    const Z strong_denominator = power(2, 32);
    Limits previous{}, previous_strong{};
    std::cout << "k,lower,upper,strong\n";
    for (unsigned k = 0; k <= n; ++k) {
        auto usual = invert(n, k, grid, 200);
        auto strong = invert(n, k, grid, strong_denominator);
        check(previous.lower <= usual.lower && previous.upper <= usual.upper);
        check(previous_strong.lower <= strong.lower && previous_strong.upper <= strong.upper);
        check(strong.lower <= usual.lower && strong.upper >= usual.upper);
        check(usual.lower * n <= k * grid && k * grid <= usual.upper * n);
        std::cout << k << ',' << usual.lower << ',' << usual.upper << ',' << strong.lower << '\n';
        previous = usual;
        previous_strong = strong;
    }
    std::cout.flush();
    check(std::cout.good());
}
