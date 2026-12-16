// Exact cut widths from Appendix B (54)-(55) and EXACT.md section 1.
// Count every displayed summand, including any with zero coefficient.
#include <algorithm>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

using Z = mpz_class;
using Table = std::vector<Z>;

void check(bool ok) {
    if (!ok) throw std::logic_error("width control failed");
}

unsigned bits(const Z& states) {
    check(states > 0);
    if (states == 1) return 0;
    Z last = states - 1;
    return mpz_sizeinbase(last.get_mpz_t(), 2);
}

// Euler's generalized pentagonal recurrence, starting with p(0)=1.
void append(Table& p) {
    const unsigned n = p.size();
    Z value = 0;
    for (unsigned j = 1; ; ++j) {
        const unsigned a = j * (3 * j - 1) / 2;
        if (a > n) break;
        const unsigned b = a + j;
        if (j % 2) {
            value += p[n - a];
            if (b <= n) value += p[n - b];
        } else {
            value -= p[n - a];
            if (b <= n) value -= p[n - b];
        }
    }
    check(value >= p.back());
    p.push_back(std::move(value));
}

// Independent recurrence by allowed part size, for every required index
// through the dense sweep. No pentagonal numbers enter this calculation.
void check_restricted(const Table& p, unsigned end) {
    Table ways(end + 1);
    ways[0] = 1;
    for (unsigned part = 1; part <= end; ++part) {
        for (unsigned i = part; i <= end; ++i) {
            mpz_add(ways[i].get_mpz_t(), ways[i].get_mpz_t(), ways[i - part].get_mpz_t());
        }
    }
    check(std::equal(ways.begin(), ways.end(), p.begin()));
}

// At large milestones use n p(n) = sum_{i=1}^n sigma(i) p(n-i).
void check_milestones(const Table& p, const std::vector<unsigned>& heights) {
    std::vector<unsigned long> sigma(p.size());
    for (unsigned d = 1; d < p.size(); ++d)
        for (unsigned n = d; n < p.size(); n += d) sigma[n] += d;
    for (unsigned lambda : {61, 256, 512, 1024}) {
        const unsigned h = heights[lambda];
        for (unsigned n : {h - 1, h, 2 * h, 4 * h}) {
            Z sum = 0;
            for (unsigned i = 1; i <= n; ++i)
                mpz_addmul_ui(sum.get_mpz_t(), p[n - i].get_mpz_t(), sigma[i]);
            check(sum == n * p[n]);
        }
    }
}

// Visit every nonincreasing partition of total weight at most 48 once.
void enumerate(Table& counts, unsigned sum, unsigned max_part) {
    ++counts[sum];
    for (unsigned x = 1; x <= max_part && x + sum < counts.size(); ++x)
        enumerate(counts, sum + x, x);
}

// A_j counts length-lambda words on four letters with >=j marked letters.
// Descend from j=lambda, where the newly added layer consists of one word.
std::pair<unsigned, unsigned> binary(unsigned lambda) {
    Table a(lambda + 1);
    Z term = 1;
    a[lambda] = 1;
    for (unsigned j = lambda; j > 0; --j) {
        term *= 3 * j;
        const unsigned divisor = lambda - j + 1;
        check(mpz_divisible_ui_p(term.get_mpz_t(), divisor));
        term /= divisor;
        a[j - 1] = a[j] + term;
    }
    check(a[0] == (Z(1) << (2 * lambda)));
    if (lambda <= 8) {
        Table direct(lambda + 1);
        for (unsigned word = 0; word < (1u << (2 * lambda)); ++word) {
            unsigned marks = 0;
            for (unsigned i = 0; i < lambda; ++i)
                marks += ((word >> (2 * i)) & 3) == 3;
            for (unsigned j = 0; j <= marks; ++j) ++direct[j];
        }
        check(direct == a);
    }
    unsigned best = 0, arg = 0;
    for (unsigned j = 0; j <= lambda; ++j) {
        unsigned both = bits(a[j]) + bits(a[lambda - j]);
        if (both > best) { best = both; arg = j; }
    }
    return {best, arg};
}

void report(unsigned lambda, unsigned h, const Table& prefix, const Table& small) {
    // At s>=0 the two windows are [s,2h+s] and [0,2h-s].
    // Replacing s by -s interchanges the cuts. Retain the first maximizing s.
    unsigned best = 0, arg = 0, row = 0, col = 0, single = 0;
    for (unsigned s = 0; s <= 2 * h; ++s) {
        Z r = prefix[2 * h + s];
        if (s) r -= prefix[s - 1];
        const Z& c = prefix[2 * h - s];
        if (4 * h < small.size()) {
            for (int shift : {int(s), -int(s)}) {
                Z x = 0, y = 0;
                for (int i = 0; i <= int(2 * h); ++i) {
                    int a = shift + i, b = int(2 * h) - shift - i;
                    if (a >= 0) x += small[a];
                    if (b >= 0) y += small[b];
                }
                check(shift < 0 ? (x == c && y == r) : (x == r && y == c));
            }
        }
        unsigned rb = bits(r), cb = bits(c);
        if (rb + cb > best) { best = rb + cb; arg = s; row = rb; col = cb; }
        single = std::max({single, rb, cb});
        if (s == 2 * h) check(cb == 0 && rb == single);
    }
    const auto [other, j] = binary(lambda);
    std::cout << lambda << ',' << h << ',' << 4 * h + 1 << ',' << best << ','
              << arg << ',' << row << ',' << col << ',' << single << ','
              << other << ',' << j << ',' << (best < 4 * lambda) << ','
              << (3 * best < 11 * lambda) << ',' << (best < other) << '\n';
}

int main() {
    Table p{1};
    std::vector<unsigned> heights(1025);
    for (unsigned lambda = 1; lambda <= 1024; ++lambda) {
        const Z target = Z(1) << lambda;
        while (p.back() < target) append(p);
        unsigned h = p.size() - 1;
        check(h >= 2 && p[h - 1] < target && p[h] >= target);
        heights[lambda] = h;
    }
    while (p.size() <= 4 * heights.back()) append(p);
    check_restricted(p, 4 * heights[256]);
    check_milestones(p, heights);
    Table small(49);
    enumerate(small, 0, 48);
    check(std::equal(small.begin(), small.end(), p.begin()));
    for (unsigned i = 1; i < p.size(); ++i) p[i] += p[i - 1];
    std::cout << "lambda,h,pieces,max_combined_bits,s,row_bits,col_bits,max_single_bits,"
                 "binary_max_bits,j,below_4lambda,below_11lambda_over_3,below_binary\n";
    for (unsigned lambda = 1; lambda <= 256; ++lambda)
        report(lambda, heights[lambda], p, small);
    for (unsigned lambda : {512, 1024})
        report(lambda, heights[lambda], p, small);
}
