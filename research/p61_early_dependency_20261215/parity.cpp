// Exact finite combinatorics for a uniform full catalog of signed net rows.
// No matrix sampling. The small controls enumerate all ordered tuples with ties.
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <vector>

using Z = mpz_class;
using Q = mpq_class;
const Z scale("1000000000000");

void check(bool ok) {
    if (!ok) throw std::logic_error("parity or determinant invariant");
}
Z choose(int n, int k) {
    if (k < 0 || k > n) return 0;
    Z z;
    mpz_bin_uiui(z.get_mpz_t(), n, k);
    return z;
}
Z power(const Z &base, unsigned exponent) {
    Z z;
    mpz_pow_ui(z.get_mpz_t(), base.get_mpz_t(), exponent);
    return z;
}
Z down(const Q &x) {
    check(x >= 0);
    return (x.get_num() * scale) / x.get_den();
}
Z up(const Q &x) {
    check(x >= 0);
    return (x.get_num() * scale + x.get_den() - 1) / x.get_den();
}

struct Catalog {
    int b;
    Z m = 0;
    std::array<Z, 8> odd_count{};
    std::array<Z, 38> squares{};
    std::vector<Z> fourier;

    // Positive compositions in increasing coordinate order, then signs
    // modulo global negation. Excluding the pure seven leaves max square 37.
    void compositions(int left, int used, int odd, int square) {
        if (left == 0) {
            if (square == 49) return;
            check(square <= 37 && used > 0 && odd % 2 == 1);
            const Z count = choose(b, used) * power(2, used - 1);
            m += count;
            odd_count[odd] += count;
            squares[square] += count;
            return;
        }
        if (used == b) return;
        for (int a = 1; a <= left; ++a)
            compositions(left - a, used + 1, odd + a % 2, square + a * a);
    }

    // Independent product of one-dimensional signed generating functions.
    // Sum their odd coefficients, subtract directed pure sevens, divide by two.
    Z spectrum(int h) const {
        std::array<Z, 8> poly{};
        poly[0] = 1;
        for (int i = 0; i < b; ++i) {
            for (int j = 7; j >= 1; --j) {
                for (int t = 1; t <= j; ++t) {
                    const int sign = i < h && t % 2 == 1 ? -1 : 1;
                    poly[j] += 2 * sign * poly[j - t];
                }
            }
        }
        Z z = -2 * (b - 2 * h);
        for (int j : {1, 3, 5, 7}) z += poly[j];
        check(z % 2 == 0);
        return z / 2;
    }

    explicit Catalog(int dim) : b(dim) {
        for (int j : {1, 3, 5, 7}) compositions(j, 0, 0, 0);
        check(squares[37] > 0);
        for (int h = 0; h <= b; ++h) {
            Z alternate = 0;
            for (int w = 1; w <= b && w <= 7; ++w) {
                const Z subsets = choose(b, w);
                check(odd_count[w] % subsets == 0);
                for (int j = 0; j <= w; ++j) {
                    alternate += (j % 2 ? -1 : 1) * choose(h, j) *
                                 choose(b - h, w - j) * (odd_count[w] / subsets);
                }
            }
            const Z z = spectrum(h);
            check(z == alternate && abs(z) <= m);
            fourier.push_back(z);
        }
        check(fourier.front() == m && fourier.back() == -m);
    }

    // Expected number of nonempty subsets of k independent rows summing
    // to zero mod 2. Fourier inversion includes the empty subset once.
    Q parity(int k) const {
        Z sum = 0;
        for (int h = 0; h <= b; ++h)
            sum += choose(b, h) * power(m + fourier[h], k);
        const Z den = power(2, b) * power(m, k);
        check(sum >= den);
        return Q(sum - den) / den;
    }

    Q moment(int k, int a, const Z &r) const {
        Z sum = 0;
        for (int w = 1; w <= 37; ++w)
            if (squares[w] != 0) sum += squares[w] * power(w, a);
        return Q(power(sum, k)) / (power(m, k) * power(r, 2 * a));
    }

    // The moment sequence is log-convex by Cauchy-Schwarz. Hence the first
    // nondecrease gives a global minimum, including the trivial power zero.
    std::pair<int, Q> hadamard(int k, const Z &r) const {
        if (power(37, k) < r * r) return {-1, 0};
        check(power(37, k) > r * r); // ensures eventual growth in these cases
        Q best = 1;
        for (int a = 0; ; ++a) {
            const Q next = moment(k, a + 1, r);
            if (next >= best) return {a, best};
            best = next;
        }
    }

    // Off-diagonal second moments vanish under coordinate sign flips.
    // Each squared k-minor therefore has expectation k! times tau^k.
    Q gram_mean(int k) const {
        Z total = 0;
        for (int w = 1; w <= 37; ++w) total += w * squares[w];
        const Q tau = Q(total) / (m * b);
        Q mean = 1;
        for (int j = 0; j < k; ++j) mean *= (b - j) * tau;
        return mean;
    }
};

using Row = std::array<int, 3>;
struct SmallRow { Row c; int mask, square; };
struct Minors {
    bool dependent = true;
    int gram = 0;
    void add(int det, int r) {
        if (det % r != 0) dependent = false;
        gram += det * det;
    }
};
Minors minors(const std::array<Row, 3> &rows, int k, int r) {
    const auto &[a, b, c] = rows;
    Minors result;
    if (k == 0) {
        result.add(1, r);
    } else if (k == 1) {
        for (int x : a) result.add(x, r);
    } else if (k == 2) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < i; ++j)
                result.add(a[i] * b[j] - a[j] * b[i], r);
    } else {
        const int det = a[0] * (b[1]*c[2] - b[2]*c[1])
                      - a[1] * (b[0]*c[2] - b[2]*c[0])
                      + a[2] * (b[0]*c[1] - b[1]*c[0]);
        result.add(det, r);
    }
    return result;
}

void small(int b, int r) {
    const Catalog cat(b);
    std::vector<SmallRow> rows;
    std::array<Z, 38> histogram{};
    for (int x = 0; x <= 7; ++x) {
        for (int y = -7; y <= 7; ++y) {
            for (int z = -7; z <= 7; ++z) {
                if ((b == 2 && z != 0) || (x == 0 && (y < 0 || (y == 0 && z <= 0))))
                    continue;
                const int norm = x + std::abs(y) + std::abs(z);
                const int w = x*x + y*y + z*z;
                if (norm > 7 || norm % 2 == 0 || w == 49) continue;
                const int mask = x % 2 + 2 * (std::abs(y) % 2) + 4 * (std::abs(z) % 2);
                rows.push_back({{x, y, z}, mask, w});
                ++histogram.at(w);
            }
        }
    }
    check(rows.size() == cat.m && histogram == cat.squares);
    for (int k = 0; k <= b; ++k) {
        const auto [a, bound] = cat.hadamard(k, r);
        const unsigned long total = power(cat.m, k).get_ui();
        unsigned long subsets = 0, large = 0, failures = 0, gram_sum = 0;
        for (unsigned long id = 0; id < total; ++id) {
            auto code = id;
            std::array<Row, 3> matrix{};
            std::array<int, 8> parity{};
            int product = 1;
            for (int j = 0; j < k; ++j) {
                const auto &v = rows[code % rows.size()];
                code /= rows.size();
                matrix[j] = v.c;
                product *= v.square;
                for (int t = 0; t < (1 << j); ++t)
                    parity[t + (1 << j)] = parity[t] ^ v.mask;
            }
            int zeros = 0;
            for (int t = 1; t < (1 << k); ++t) zeros += parity[t] == 0;
            subsets += zeros;
            large += product >= r * r;
            const auto witness = minors(matrix, k, r);
            gram_sum += witness.gram;
            check(witness.gram <= product);
            if (witness.dependent) {
                ++failures;
                check(zeros != 0 || witness.gram >= r * r);
            }
        }
        check(cat.gram_mean(k) * total == gram_sum);
        check(failures <= subsets + gram_sum / (r * r));
        check(cat.parity(k) * total == subsets);
        check(bound * total >= large && failures <= subsets + large);
        for (int j = 0; j <= 20; ++j) check(bound <= cat.moment(k, j, r));
        if (a < 0) check(large == 0);
    }
}

void ledger(int b) {
    const Z r("2305843010027268529");
    const Catalog cat(b);
    const Q loss = Q(cat.m) / (r - 2 * b + 1);
    Q hits = 0, previous = 1;
    Q best_hits = 0, retro_hits = 0;
    for (int k = 0; k <= b; ++k) {
        const Q parity = cat.parity(k), coupling = k * loss;
        const auto [a, tail] = cat.hadamard(k, r);
        Q survival = 1 - parity - tail - coupling;
        if (survival < 0) survival = 0;
        check(survival <= previous);
        previous = survival;
        hits += survival; // P(first dependency > k), including the k=0 term
        const Q gram = cat.gram_mean(k) / (r * r);
        const Q best_tail = gram < tail ? gram : tail;
        Q best = 1 - parity - best_tail - coupling;
        Q retro = best - coupling; // require singleton keys for hindsight choices
        if (best < 0) best = 0;
        if (retro < 0) retro = 0;
        check(best >= survival && retro <= best);
        best_hits += best;
        retro_hits += retro;
        std::cout << b << ',' << cat.m << ',' << k << ',' << up(parity) << ','
                  << a << ',' << up(tail) << ',' << up(coupling) << ','
                  << down(survival) << ',' << down(hits) << ',' << up(gram) << ','
                  << up(2 * coupling) << ',' << down(best) << ',' << down(retro) << ','
                  << down(best_hits) << ',' << down(retro_hits) << '\n';
    }
}

int main() {
    static_assert(sizeof(unsigned long) >= 8);
    small(2, 17);
    small(3, 17);
    small(3, 101);
    std::cout << "b,classes,k,parity_expectation_up12,moment,hadamard_up12,coupling_up12,"
                 "survival_down12,hits_through_k_down12,gram_markov_up12,"
                 "retrospective_coupling_up12,best_survival_down12,"
                 "best_retrospective_survival_down12,best_hits_through_k_down12,"
                 "best_retrospective_hits_through_k_down12\n";
    for (int b : {42, 43, 47}) ledger(b);
}
