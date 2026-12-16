// Fixed product of two cyclic groups. Test padding and weighted projection
// even when different short signed vectors have the same endpoint.
#include <array>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <set>
#include <source_location>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int r = 1009, anti = 997, degree = 7;
constexpr std::array<int, 3> steps{1, 7, 49};
using Word = std::array<int, degree>;
using Counts = std::array<std::array<int, r>, degree + 1>;
using Series = std::array<mpq_class, degree + 1>;
using Weights = std::array<int, 6>;

void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("padding check failed at line " + std::to_string(at.line()));
}
int choose(int n, int k) {
    int a = 1;
    for (int i = 1; i <= k; ++i) a = a * (n - i + 1) / i;
    return a;
}
int fact(int n) {
    int a = 1;
    for (int i = 2; i <= n; ++i) a *= i;
    return a;
}
int mod(int x, int p) { return (x % p + p) % p; }

// Exact operations in Q[z]/(z^8).
Series one() {
    Series a{};
    a[0] = 1;
    return a;
}
Series product(const Series& a, const Series& b) {
    Series c{};
    for (int i = 0; i <= degree; ++i)
        if (a[i] != 0)
            for (int j = 0; j <= degree - i; ++j)
                if (b[j] != 0) c[i + j] += a[i] * b[j];
    return c;
}
Series quotient(const Series& a, const Series& b) {
    check(b[0] == 1);
    Series q = a;
    for (int n = 1; n <= degree; ++n)
        for (int i = 1; i <= n; ++i) q[n] -= q[n - i] * b[i];
    check(product(q, b) == a);
    return q;
}
Series P(int k, int w) {
    Series f{};
    for (int i = 0; k + 2 * i <= degree; ++i) {
        mpq_class c = 1;
        for (int j = 0; j < k + 2 * i; ++j) c *= w;
        c /= fact(k + i);
        c /= fact(i);
        f[k + 2 * i] = c;
    }
    return f;
}
Series difference(int k, int w) {
    Series a = P(k, w), b = P(k + 2, w);
    for (int i = 0; i <= degree; ++i) a[i] -= b[i];
    return a;
}

struct Projection {
    Series scale = one();
    std::array<std::array<Series, degree + 1>, 6> L{};
    std::vector<Series> values = std::vector<Series>(r);

    explicit Projection(const Weights& weights) {
        for (int i = 0; i < 6; ++i) {
            int w = weights[i];
            Series d = difference(0, w);
            scale = product(scale, d);
            if (i >= 3) scale = quotient(scale, P(0, w));
            for (int k = 0; k <= degree; ++k) L[i][k] = quotient(difference(k, w), d);
            check(L[i][0] == one());
        }
    }
    void record(const std::array<int, 6>& a, const std::set<int>& endpoints) {
        Series term = one();
        for (int i = 0; i < 6; ++i)
            if (a[i] != 0) term = product(term, L[i][a[i]]);
        for (int q : endpoints)
            for (int k = 0; k <= degree; ++k) values[q][k] += term[k];
    }
};

// Enumerate each multiset once. A set removes repeated sign witnesses within
// that multiset only. The empty multiset is included to check Q = 0 as well.
struct Geometric {
    Counts U{};
    std::array<int, degree + 1> visited{};
    Projection& unit;
    Projection& weighted;
    void visit(Word& a, int m, int next) {
        ++visited[m];
        std::array<int, 6> multiplicities{};
        for (int i = 0; i < m; ++i) ++multiplicities[a[i]];
        std::set<int> endpoints;
        for (int mask = 0; mask < (1 << m); ++mask) {
            int x = 0, y = 0;
            for (int i = 0; i < m; ++i) {
                int sign = ((mask >> i) & 1) ? -1 : 1;
                int value = sign * steps[a[i] % 3];
                if (a[i] < 3) x += value;
                else y += value;
            }
            if (mod(y, anti) == 0) endpoints.insert(mod(x, r));
        }
        for (int q : endpoints) ++U[m][q];
        unit.record(multiplicities, endpoints);
        weighted.record(multiplicities, endpoints);
        if (m == degree) return;
        for (int i = next; i < 6; ++i) {
            a[m] = i;
            visit(a, m + 1, i);
        }
    }
};

Counts vectors() {
    Counts R{};
    for (int i = -degree; i <= degree; ++i)
        for (int j = -degree; j <= degree; ++j)
            for (int k = -degree; k <= degree; ++k) {
                int n = std::abs(i) + std::abs(j) + std::abs(k);
                if (n <= degree) ++R[n][mod(i + 7 * j + 49 * k, r)];
            }
    return R;
}

// Independent ordered-word DP. Each step appends a signed rational letter.
// Entries are integer masses, including all permutations and sign choices.
using Mass = std::array<std::vector<mpz_class>, degree + 1>;
Mass ordered(const Weights& weights, const Projection& geom) {
    Mass dp;
    for (auto& layer : dp) layer.resize(r);
    dp[0][0] = 1;
    mpz_class total = 1;
    for (int m = 1; m <= degree; ++m) {
        for (int x = 0; x < r; ++x)
            for (int i = 0; i < 3; ++i)
                for (int sign : {-1, 1})
                    dp[m][mod(x + sign * steps[i], r)] += dp[m - 1][x] * weights[i];
        total *= 2 * (weights[0] + weights[1] + weights[2]);
        mpz_class sum = 0;
        for (const auto& v : dp[m]) sum += v;
        check(sum == total);
    }
    for (int q = 0; q < r; ++q) {
        Series recovered = product(geom.scale, geom.values[q]);
        for (int m = 0; m <= degree; ++m)
            check(recovered[m] * fact(m) == dp[m][q]);
    }
    return dp;
}
} // namespace

int main() {
    constexpr Weights ones{1, 1, 1, 1, 1, 1}, w{1, 2, 3, 4, 5, 6};
    Projection plain(ones), weighted(w);
    Geometric g{{}, {}, plain, weighted};
    Word a{};
    g.visit(a, 0, 0);
    const auto& U = g.U;
    const auto R = vectors();
    check(U[5][0] == 0 && U[6][0] == choose(8, 3));
    // 4 = 4*1 = 7 - 3*1, and 7 = 7*1 = 49 - 6*7.
    check(R[4][4] >= 2 && R[1][7] == 1 && R[7][7] >= 2);
    check(U[7][7] >= choose(8, 3) + 2);
    const auto dp = ordered(ones, plain);
    const auto wd = ordered(w, weighted);
    std::cout << "m,multisets,identity_multisets,successful_pairs,endpoints,misses,"
                 "colliding_endpoints,excess_pairs,net_vectors,net_collisions,"
                 "ordered_mass,weighted_mass,ordered_identity,weighted_identity\n";
    for (int m = 0; m <= degree; ++m) {
        check(g.visited[m] == choose(5 + m, m));
        check(R[m][0] == (m == 0));
        int pairs = 0, hits = 0, collisions = 0, nets = 0, net_collisions = 0;
        mpz_class mass = 0, weighted_mass = 0;
        for (int q = 0; q < r; ++q) {
            int expected = 0;
            for (int t = 0; t <= m / 2; ++t)
                expected += choose(5 + t, t) * R[m - 2 * t][q];
            check(U[m][q] == expected);
            check((U[m][q] > 0) == (dp[m][q] > 0));
            check((dp[m][q] > 0) == (wd[m][q] > 0));
            if (q == 0) continue;
            pairs += U[m][q];
            hits += U[m][q] > 0;
            collisions += U[m][q] > 1;
            nets += R[m][q];
            net_collisions += R[m][q] > 1;
            mass += dp[m][q];
            weighted_mass += wd[m][q];
        }
        check(hits < r - 1 && (hits > 0) == (m > 0));
        std::cout << m << ',' << g.visited[m] << ',' << U[m][0] << ',' << pairs << ','
                  << hits << ',' << r - 1 - hits << ',' << collisions << ',' << pairs - hits
                  << ',' << nets << ',' << net_collisions << ',' << mass << ',' << weighted_mass
                  << ',' << dp[m][0] << ',' << wd[m][0] << '\n';
    }
    std::cout.flush();
    check(std::cout.good());
}
