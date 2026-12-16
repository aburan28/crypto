// Fixed exact checks of the adaptive cost bounds and the finite inequalities.
#include <algorithm>
#include <array>
#include <gmpxx.h>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>

namespace {
using Z = mpz_class;
using Q = mpq_class;
using U = unsigned long;
constexpr U b = 486;
const Z A = 153056304, D("2305843010027268528"), C = 1321122;
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("exact check failed at line " + std::to_string(at.line()));
}

struct Interval { Q lo, hi; };
Interval arctan_inverse(U x) {
    // An even number of terms gives a lower bound. The next term
    // supplies an upper bound by the alternating-series remainder.
    constexpr U terms = 32;
    Z power = x;
    Q sum = 0;
    for (U j = 0; j < terms; ++j) {
        Q term = Q(1) / (power * (2 * j + 1));
        if (j % 2) sum -= term;
        else sum += term;
        power *= x * x;
    }
    return {sum, sum + Q(1) / (power * (2 * terms + 1))};
}
Interval machin() {
    auto a = arctan_inverse(5), c = arctan_inverse(239);
    Interval pi{16 * a.lo - 4 * c.hi, 16 * a.hi - 4 * c.lo};
    check(3 < pi.lo && pi.lo < pi.hi && pi.hi < 4);
    return pi;
}
Z root_floor(const Z& numerator, const Z& denominator) {
    check(numerator > 0 && denominator > 0);
    Z floor = numerator / denominator, r;
    mpz_sqrt(r.get_mpz_t(), floor.get_mpz_t());
    check(r * r * denominator <= numerator);
    check((r + 1) * (r + 1) * denominator > numerator);
    return r;
}

struct Chain {
    std::array<Z, b + 1> stalls{}, powers{}, g{};
    Chain() {
        // Add a coordinate to each closed integer ball, allowing zero
        // or either sign of any magnitude in the remaining budget.
        std::array<Z, 4> ball{1, 1, 1, 1};
        powers[0] = 1;
        stalls[0] = 0;
        for (U d = 1; d <= b; ++d) {
            for (U h = 3; h != 0; --h)
                for (U j = 0; j < h; ++j) ball[h] += 2 * ball[j];
            stalls[d] = std::min(A, ball[3]);
            powers[d] = powers[d - 1] * A;
        }
        check(ball[3] - ball[2] + ball[1] - ball[0] == A);
        check(stalls[1] == 7 && stalls[b] == A);
        // Numerator g[d] initially has denominator A^(b-d).
        g[b] = 1;
        for (U i = b; i > 0; --i) {
            U d = i - 1;
            g[d] = powers[b - d] + (A - stalls[d]) * g[d + 1];
        }
        // Use one denominator A^b for the remaining comparisons.
        for (U d = 0; d <= b; ++d) g[d] *= powers[d];
        for (U d = 1; d < b; ++d) {
            check(stalls[d] * stalls[d] >= stalls[d - 1] * stalls[d + 1]);
            check(g[d - 1] - g[d] >= g[d] - g[d + 1]);
        }
        U tested = 0;
        for (U d = 0; d < b; ++d) {
            check(stalls[d] <= stalls[d + 1] && g[d] >= g[d + 1]);
            for (U k = 1; k <= b - d; ++k) {
                Z left = (A + (k - 1) * stalls[d]) * g[d];
                Z right = powers[b] * A * k + (A - stalls[d]) * g[d + k];
                check(left <= right);
                if (k == 1) check(left == right);
                ++tested;
            }
        }
        check(tested == b * (b + 1) / 2);
    }
};
} // namespace

int main() {
    const Chain chain;
    const auto pi = machin();
    const Z& scale = chain.powers[b];
    const Z& mean = chain.g[0];
    const Z floor_e9 = mean * 1000000000 / scale;
    check(floor_e9 == Z("132891847285"));
    const Z grid("1000000000000");
    std::cout << "f,mean_e9,random_floor,fixed_floor,cap_upper_e12\n";
    for (U f : {1, 2, 4, 8, 16}) {
        Z numerator = D * mean, denominator = f * A * scale;
        Z lo = root_floor(numerator * pi.lo.get_num(), denominator * pi.lo.get_den());
        Z hi = root_floor(numerator * pi.hi.get_num(), denominator * pi.hi.get_den());
        check(lo == hi);
        Z fixed = root_floor(4 * numerator, denominator);
        Z raw = grid * C * C * denominator, divisor = 4 * numerator;
        Z rounded = (raw + divisor - 1) / divisor;
        check((rounded - 1) * divisor < raw && raw <= rounded * divisor);
        std::cout << f << ',' << floor_e9 << ',' << lo << ',' << fixed << ','
                  << std::min(grid, rounded) << '\n';
    }
    std::cout.flush();
    check(std::cout.good());
}
