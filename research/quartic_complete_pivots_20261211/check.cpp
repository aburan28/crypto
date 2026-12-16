// Exact examples for the complete-pivot note. No group operations or timing.
#include <cstdint>
#include <iostream>

namespace {
constexpr std::int64_t power(std::int64_t x, int n) {
    std::int64_t y = 1;
    for (int i = 0; i < n; ++i) y *= x;
    return y;
}

// L = 243, D = 102, A < 29/10 since 102^5 < 2 * 5^14 and 4 < 5.
static_assert(5 * 243 < 12 * 102);
static_assert(power(102, 5) < 2 * power(5, 14));
static_assert(102 < 500 && 500 < power(5, 4));

constexpr bool margins(std::int64_t b, std::int64_t e, std::int64_t h,
                       std::int64_t s) {
    // Units of 1/10000 for beta and epsilon. eta = 2 epsilon, delta = epsilon/20.
    constexpr std::int64_t q = 10000;
    return 0 < e && 2 * e < b && 3 * (b + 24 * e) < q &&
           s * e > 20 * (q + b) &&
           h * (10 * q - 57 * e) > 30 * (q + b) &&
           h * (10 * q - 29 * b - 19 * e) > 10 * (q + b);
}
static_assert(margins(3000, 10, 11, 26002));
static_assert(margins(3300, 1, 32, 266002));
static_assert(!margins(3300, 1, 31, 266002));
static_assert(!margins(3300, 1, 32, 266000));
static_assert(!margins(3334, 1, 1000, 1000000));
}  // namespace

int main() {
    std::cout << "L=243: strict margins at beta=0.30 and 0.33; three negative controls passed.\n";
}
