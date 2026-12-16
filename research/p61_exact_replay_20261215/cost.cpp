// Static item counts only. Adapted from p61_seven_table_20261215/{ledger,tails}.cpp.
// Each setup attempt costs M. Each block pays all draws and one full M replay.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>

using Z = mpz_class;
using Q = mpq_class;
const Z r("2305843010027268529");
const Q blocks = Q(r) / (r - 1);

void check(bool ok) {
    if (!ok) throw std::logic_error("exact replay ledger invariant");
}
Z down(const Q &x) {
    Z z;
    mpz_fdiv_q(z.get_mpz_t(), x.get_num_mpz_t(), x.get_den_mpz_t());
    return z;
}
Z up(const Q &x) { return -down(-x); }
Z choose(unsigned long n, unsigned long k) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(), n, k);
    return z;
}
Z power(unsigned long n, unsigned long k) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(), n, k);
    return z;
}
Z capacity(int b) {
    Z m = -b, alternative = 0, oriented = 0;
    for (int j = 1; j <= 7; j += 2) {
        for (int k = 1; k <= j; ++k) {
            m += power(2, k - 1) * choose(b, k) * choose(j - 1, k - 1);
        }
    }
    const std::array<int, 8> coefficients{0, 3, 24, 88, 192, 256, 192, 64};
    for (int j = 1; j <= 7; ++j) alternative += coefficients[j] * choose(b, j);
    for (int j = 0; j <= 7; ++j) oriented += choose(b - 1, j) * choose(b + 7 - j, 7 - j);
    check(m == alternative && oriented == 2 * (m + b));
    return m;
}

struct Interval { Z lo, hi; };
Z divup(const Z &n, const Z &d) { return (n + d - 1) / d; }
Interval multiply(const Interval &a, const Interval &b, const Z &scale) {
    return {a.lo * b.lo / scale, divup(a.hi * b.hi, scale)};
}
// Enclose scale times Pr[Bin(d,x/y)<t]. All operands are nonnegative.
Interval misses(unsigned long d, const Z &x, const Z &y, unsigned t, const Z &scale) {
    check(0 < x && x < y && t > 0);
    if (d < t) return {scale, scale};
    const Z q = y - x;
    Interval base{scale * q / y, divup(scale * q, y)}, term{scale, scale};
    for (unsigned long j = d; j; j >>= 1) {
        if (j & 1) term = multiply(term, base, scale);
        base = multiply(base, base, scale);
    }
    Interval sum = term;
    for (unsigned i = 1; i < t; ++i) {
        const Z a = (d - i + 1) * x, b = i * q;
        term = {term.lo * a / b, divup(term.hi * a, b)};
        sum.lo += term.lo;
        sum.hi += term.hi;
    }
    check(sum.lo <= sum.hi && sum.lo <= scale);
    return sum;
}
void cross_check(const Z &scale) {
    unsigned cases = 0;
    for (unsigned long d = 0; d <= 64; ++d) {
        const Z denominator = power(7, d);
        for (unsigned x : {1, 3, 6}) {
            Z sum = 0;
            for (unsigned t = 1; t <= 8; ++t) {
                if (t <= d + 1) {
                    sum += choose(d, t - 1) * power(x, t - 1) * power(7 - x, d + 1 - t);
                }
                const Interval v = misses(d, x, 7, t, scale);
                check(v.lo * denominator <= sum * scale && sum * scale <= v.hi * denominator);
                ++cases;
            }
        }
    }
    check(cases == 1560);
}

// The CDF at 2M+d is bracketed by multiplier*F0(d) and F0(d).
// Abort on ANY ambiguous comparison, including at both adjacent integers.
unsigned long threshold(const Z &m, unsigned t, int percentile, const Q &multiplier,
                        const Z &scale) {
    const Q target = Q(percentile) / 100;
    check(target < multiplier && multiplier <= 1);
    const Q cutoff = scale * (1 - target / multiplier);
    auto reached = [&](unsigned long d) {
        const Interval v = misses(d, 2 * m, r, t, scale);
        if (v.hi <= cutoff) return true;
        check(v.lo > cutoff);
        return false;
    };
    unsigned long lo = 0, hi = 1UL << 36;
    check(!reached(lo) && reached(hi));
    while (hi - lo > 1) {
        const auto mid = lo + (hi - lo) / 2;
        if (reached(mid)) hi = mid;
        else lo = mid;
    }
    check(reached(hi) && !reached(hi - 1));
    return hi;
}
using Tails = std::array<Z, 6>;
Tails quantiles(const Z &m, unsigned t, const Q &accept_floor, const Z &scale) {
    Q multiplier = 1 / blocks;
    for (unsigned i = 0; i < t + 1; ++i) multiplier *= accept_floor;
    Tails result;
    unsigned j = 0;
    for (int percentile : {50, 95, 99}) {
        const auto a = threshold(m, t, percentile, 1, scale);
        const auto b = threshold(m, t, percentile, multiplier, scale);
        check(a <= b);
        result[j++] = 2 * m + a;
        result[j++] = 2 * m + b;
    }
    return result;
}

void scenario(int b) {
    const Z m = capacity(b), den = r - 2 * b + 1;
    const unsigned t = b + 1;
    check(2 * m < r && m < den);
    const Q accept_floor = 1 - Q(m) / den;
    const Q attempts = 1 / accept_floor;
    const Q ideal_draws = Q(t) * r / (2 * m);
    const Q build = attempts * m;
    const Q draws = blocks * ideal_draws * attempts;
    const Q replay = blocks * m;
    const Q lower = m + replay + blocks * ideal_draws;
    const Q upper = build + replay + draws;
    const Q rejected_build = (attempts - 1) * m;
    const Q retry_blocks = (blocks - 1) * (m + ideal_draws * attempts);
    check(upper == m + rejected_build + ideal_draws * attempts + m + retry_blocks);
    check(upper >= lower && draws >= blocks * t);
    const Tails tails = quantiles(m, t, accept_floor, power(2, 256));
    check(tails == quantiles(m, t, accept_floor, power(2, 512)));
    std::cout << b << ',' << t << ',' << m << ',' << attempts << ',' << blocks << ','
              << up(rejected_build) << ',' << up(retry_blocks) << ',' << up(build) << ','
              << up(draws) << ',' << up(draws - blocks * t) << ',' << up(draws / blocks)
              << ',' << up(replay) << ',' << down(lower) << ',' << up(upper);
    for (const auto &value : tails) std::cout << ',' << value;
    std::cout << '\n';
}

int main() {
    static_assert(sizeof(unsigned long) >= 8);
    cross_check(power(2, 256));
    cross_check(power(2, 512));
    std::cout << "b,hits_per_block,classes,mean_build_attempts_upper,mean_blocks_exact,"
                 "rejected_build_items_up,retry_block_items_up,setup_up,draws_up,misses_up,"
                 "affine_lookups_up,replay_up,items_down,items_up,"
                 "median_lower,median_upper,p95_lower,p95_upper,p99_lower,p99_upper\n";
    for (int b : {41, 42, 43}) scenario(b);
}
