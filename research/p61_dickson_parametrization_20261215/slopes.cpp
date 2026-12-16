#include <algorithm>
#include <cstdint>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using Values = std::vector<U>;
constexpr U p = (U{1} << 61) - 1;
void require(bool ok, std::source_location where = std::source_location::current()) {
    if (!ok) throw std::logic_error("orders check failed at line " + std::to_string(where.line()));
}
U add(U x, U y) { return x + y >= p ? x + y - p : x + y; }
U sub(U x, U y) { return x >= y ? x - y : x + p - y; }
U mul(U x, U y) { return (__uint128_t(x) * y) % p; }
U power(U x, U e) {
    U r = 1;
    for (; e; e >>= 1, x = mul(x, x))
        if (e & 1) r = mul(r, x);
    return r;
}
U inverse(U x) {
    require(x != 0);
    U y = power(x, p - 2);
    require(mul(x, y) == 1);
    return y;
}

// Match norm_one_generator() and the odd powers in #5289 p61_audit.rs.
struct Pair {
    U x, y;
    bool operator==(const Pair&) const = default;
};
Pair times(Pair a, Pair b) {
    return {sub(mul(a.x, b.x), mul(a.y, b.y)), add(mul(a.x, b.y), mul(a.y, b.x))};
}
Pair power(Pair x, U e) {
    Pair r{1, 0};
    for (; e; e >>= 1, x = times(x, x))
        if (e & 1) r = times(r, x);
    return r;
}
Pair generator() {
    for (U a = 1; a < 10000; ++a) {
        U b = inverse(a * a + 1);
        Pair z{mul(a * a - 1, b), mul(2 * a, b)};
        require(add(mul(z.x, z.x), mul(z.y, z.y)) == 1);
        if (power(z, (p + 1) / 2) != Pair{1, 0}) return z;
    }
    throw std::logic_error("no generator");
}
Values roots() {
    Pair g = power(generator(), (p + 1) / 4096);
    require(power(g, 2048) == Pair{p - 1, 0});
    Values y;
    for (int j = 0; j < 1024; ++j) {
        Pair z = power(g, 2 * j + 1);
        U x = add(z.x, z.x), d = x;
        for (int k = 0; k < 10; ++k) d = sub(mul(d, d), 2);
        require(d == 0 && x != 0);
        y.push_back(x);
    }
    Values sorted = y;
    std::sort(sorted.begin(), sorted.end());
    require(std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end());
    return y;
}

// The root arithmetic above is shared with orders.cpp. Here [x] denotes
// a residue modulo sign. The labels are the original interval 0,...,1023.
U absolute(U x) { return std::min(x, p - x); }
Values differences(const Values& x) {
    Values d;
    for (size_t i = 0; i < x.size(); ++i)
        for (size_t j = 0; j < i; ++j) {
            U a = absolute(sub(x[i], x[j]));
            require(a != 0);
            d.push_back(a);
        }
    std::sort(d.begin(), d.end());
    d.erase(std::unique(d.begin(), d.end()), d.end());
    return d;
}

// [d/k] = [e/l] iff [l*d] = [k*e]. Swapping k,l thus preserves
// the existence of a collision between distinct inputs, but the two
// cardinalities need not agree when there are collisions.
U count_ratios(const Values& d, U kmax, unsigned bits) {
    Values reciprocal;
    for (U k = 1; k <= kmax; ++k) reciprocal.push_back(inverse(k));
    const U slots = U{1} << bits;
    Values table(slots);
    U distinct = 0, visits = 0;
    // Every nonzero absolute residue is in [1,2^60). Partition by the two
    // high bits. The hash only selects an initial slot. Compare full keys.
    for (U part = 0; part < 4; ++part) {
        std::fill(table.begin(), table.end(), 0);
        U filled = 0;
        for (U r : reciprocal) for (U a : d) {
            U x = absolute(mul(a, r));
            if ((x >> 58) != part) continue;
            ++visits;
            U j = (x * 0x9e3779b97f4a7c15ULL) >> (64 - bits);
            while (table[j] != 0 && table[j] != x) j = (j + 1) & (slots - 1);
            if (table[j] == 0) {
                table[j] = x;
                ++filled;
                require(filled < slots);
            }
        }
        distinct += filled;
    }
    require(visits == kmax * d.size());
    return distinct;
}
int main() {
    require(count_ratios(differences({1, 2, 5}), 2, 4) == 6);
    require(count_ratios(differences({1, 2, 4}), 2, 4) == 5);
    require(count_ratios({1, (p - 1) / 2}, 2, 4) == 3); // opposite signs
    Values x = roots();
    Values d = differences(x);
    U kmax = x.size() - 1, pairs = d.size() * kmax;
    U distinct = count_ratios(d, kmax, 27);
    std::cout << "roots,absolute_differences,k_max,ratio_inputs,distinct_ratios,excess\n"
              << x.size() << ',' << d.size() << ',' << kmax << ',' << pairs
              << ',' << distinct << ',' << pairs - distinct << '\n';
}
