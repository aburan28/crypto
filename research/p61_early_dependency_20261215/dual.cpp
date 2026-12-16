// Exact projective left-null counts for iid signed integer rows, modulo q.
// Integer rows are identified only up to global sign before reduction.
#include <gmpxx.h>
#include <array>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

using Z = mpz_class;
using Count = unsigned long;
static_assert(std::numeric_limits<Count>::digits >= 64);

void check(bool ok) {
    if (!ok) throw std::logic_error("dual count invariant");
}

// n <= 47, including intermediate products bounded by 47 * 2^47.
Count choose(int n, int k) {
    Count z = 1;
    for (int j = 1; j <= k; ++j) z = z * (n - j + 1) / j;
    return z;
}

Count classes(int b) {
    Count m = 0;
    for (int d : {1, 3, 5, 7})
        for (int j = 1; j <= b && j <= d; ++j)
            m += choose(b, j) * choose(d - 1, j - 1) * (1UL << (j - 1));
    return m - b;
}

// Every degree-d directed vector has a distinct canonical sequence of
// signed units, so each DP cell is bounded by (2b)^d <= 94^7.
using Table = std::array<std::array<Count, 7>, 8>;
using Histogram = std::map<Count, Z>;

void append(Table &dp, int a, int q) {
    // Descending degrees leave all inputs unchanged for this coordinate.
    for (int d = 7; d > 0; --d) {
        for (int t = 1; t <= d; ++t) {
            const int shift = a * t % q;
            for (int r = 0; r < q; ++r)
                dp[d][r] += dp[d - t][(r + shift) % q] + dp[d - t][(r + q - shift) % q];
        }
    }
}

// Generate all counts of magnitudes 0,...,(q-1)/2 in the dual vector.
// Each successive binomial factor chooses slots among the remaining ones.
void types(int b, int q, int a, int left, int zeros, const Z &weight,
           Table dp, Histogram &hist) {
    if (a < q / 2) {
        for (int n = 0; n <= left; ++n) {
            types(b, q, a + 1, left - n, a == 0 ? n : zeros,
                  weight * choose(left, n), dp, hist);
            if (n < left) append(dp, a, q);
        }
        return;
    }
    for (int n = 0; n < left; ++n) append(dp, a, q);
    Count directed = 0;
    for (int d : {1, 3, 5, 7}) directed += dp[d][0];
    // For q=7 every pure seven vanishes, otherwise only zero slots do.
    const Count removed = 2 * (q == 7 ? b : zeros);
    check(directed >= removed && directed % 2 == 0);
    hist[(directed - removed) / 2] += weight << (b - zeros);
}

Histogram distribution(int b, int q) {
    check(2 <= b && b <= 47 && (q == 3 || q == 5 || q == 7));
    Table dp{};
    dp[0][0] = 1;
    Histogram hist;
    types(b, q, 0, b, 0, 1, dp, hist);
    check(hist.rbegin()->first == classes(b) && hist.rbegin()->second == 1);
    return hist;
}

// H(u) is the number of orthogonal classes. For each k-tuple A, the
// number of left-kernel vectors is q^(k-b) times its right-kernel size.
// Sum over tuples by first fixing u, remove the zero vector, then divide
// by q-1. Return integer totals before dividing by the number M^k of tuples.
std::vector<Z> totals(int b, int q, const Histogram &hist) {
    const Count m = classes(b);
    Z space;
    mpz_ui_pow_ui(space.get_mpz_t(), q, b);
    std::vector<Z> sums(b + 1);
    for (const auto &[h, count] : hist) {
        Z term = count;
        for (int k = 0; k <= b; ++k) {
            sums[k] += term;
            term *= q * h;
        }
    }
    check(sums[0] == space);
    const Z divisor = space * (q - 1);
    Z baseline = space;
    for (Z &sum : sums) {
        sum -= baseline;
        check(sum >= 0 && sum % divisor == 0);
        sum /= divisor;
        baseline *= m;
    }
    check(sums[0] == 0 && sums[1] == (q == 7 ? 0 : b));
    return sums;
}

// Independent small checks. Embed two-dimensional vectors with z=0.
struct Row { int x, y, z; };

int dot(Row a, Row b) {
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

Row minors(Row a, Row b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}

bool nonzero(Row a, int q) {
    return a.x % q != 0 || a.y % q != 0 || a.z % q != 0;
}

int lines(int k, int q, Row a, Row b = {}, Row c = {}) {
    const Row ab = minors(a, b);
    int rank = 0;
    if (dot(ab, c) % q != 0) rank = 3;
    else if (nonzero(ab, q) || nonzero(minors(a, c), q) || nonzero(minors(b, c), q)) rank = 2;
    else if (nonzero(a, q) || nonzero(b, q) || nonzero(c, q)) rank = 1;
    int n = 0;
    for (int j = rank; j < k; ++j) n = q * n + 1;
    return n;
}

void small(int b, int q) {
    std::vector<Row> rows;
    for (int x = 0; x <= 6; ++x)
        for (int y = -6; y <= 6; ++y)
            for (int z = -6; z <= 6; ++z) {
                if ((b == 2 && z != 0) || (x == 0 && (y < 0 || (y == 0 && z <= 0)))) continue;
                const int d = x + std::abs(y) + std::abs(z);
                if (d <= 7 && d % 2 == 1) rows.push_back({x, y, z});
            }
    check(rows.size() == classes(b));
    Histogram direct;
    for (int x = 0; x < q; ++x)
        for (int y = 0; y < q; ++y)
            for (int z = 0; z < (b == 2 ? 1 : q); ++z) {
                Count h = 0;
                for (Row r : rows) h += dot(r, {x, y, z}) % q == 0;
                ++direct[h];
            }
    const Histogram hist = distribution(b, q);
    check(direct == hist);
    const auto expected = totals(b, q, hist);
    std::array<Count, 4> observed{};
    for (Row r : rows) {
        observed[1] += lines(1, q, r);
        for (Row s : rows) {
            observed[2] += lines(2, q, r, s);
            if (b == 3)
                for (Row t : rows) observed[3] += lines(3, q, r, s, t);
        }
    }
    for (int k = 0; k <= b; ++k) check(expected[k] == observed[k]);
}

int main() {
    for (int b : {2, 3})
        for (int q : {3, 5, 7}) small(b, q);
    std::cout << "b,classes,k,q3_up12,q5_up12,q7_up12\n";
    const Z scale("1000000000000");
    for (int b : {42, 43, 47}) {
        const Count m = classes(b);
        std::vector<std::vector<Z>> counts;
        for (int q : {3, 5, 7}) counts.push_back(totals(b, q, distribution(b, q)));
        Z tuples = 1;
        for (int k = 0; k <= b; ++k) {
            std::cout << b << ',' << m << ',' << k;
            for (const auto &v : counts)
                std::cout << ',' << (scale * v[k] + tuples - 1) / tuples;
            std::cout << '\n';
            tuples *= m;
        }
    }
}
