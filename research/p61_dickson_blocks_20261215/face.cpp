// Independent finite check of PLAN.md. The sums are in the prime field.
// Count four-letter multisets with a complement in the three-letter support.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <source_location>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

using U = std::uint64_t;
using List = std::vector<U>;
constexpr U p = (U{1} << 61) - 1;
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("face check failed at line " + std::to_string(at.line()));
}
U add(U a, U b) { return a + b >= p ? a + b - p : a + b; }
U sub(U a, U b) { return a >= b ? a - b : a + p - b; }
U mul(U a, U b) { return (__uint128_t(a) * b) % p; }
U power(U x, U n) {
    U r = 1;
    for (; n; n >>= 1, x = mul(x, x))
        if (n & 1) r = mul(r, x);
    return r;
}

// Odd torus powers as in the prescribed-order check of #8386.
struct Pair {
    U x, y;
    bool operator==(const Pair&) const = default;
};
Pair times(Pair a, Pair b) {
    return {sub(mul(a.x, b.x), mul(a.y, b.y)), add(mul(a.x, b.y), mul(a.y, b.x))};
}
Pair power(Pair z, U n) {
    Pair r{1, 0};
    for (; n; n >>= 1, z = times(z, z))
        if (n & 1) r = times(r, z);
    return r;
}
Pair generator() {
    for (U a = 1; a < 10000; ++a) {
        U b = power(a * a + 1, p - 2);
        Pair z{mul(a * a - 1, b), mul(2 * a, b)};
        check(add(mul(z.x, z.x), mul(z.y, z.y)) == 1);
        if (power(z, (p + 1) / 2) == Pair{p - 1, 0}) return z;
    }
    throw std::logic_error("no torus generator");
}
bool lifts(U x) {
    U rhs = add(mul(sub(mul(x, x), 3), x), 0x54aa66b458b77ec);
    return rhs == 0 || power(rhs, (p - 1) / 2) == 1;
}
List roots() {
    Pair g = power(generator(), (p + 1) / 4096);
    check(power(g, 2048) == Pair{p - 1, 0});
    List t;
    Pair z = g, step = times(g, g);
    for (int i = 0; i < 1024; ++i, z = times(z, step)) {
        U x = add(z.x, z.x), d = x;
        for (int j = 0; j < 10; ++j) d = sub(mul(d, d), 2);
        check(d == 0 && x != 0);
        t.push_back(x);
    }
    std::sort(t.begin(), t.end());
    check(std::adjacent_find(t.begin(), t.end()) == t.end());
    check(std::count_if(t.begin(), t.end(), lifts) == 486);
    for (U x : t) check(std::binary_search(t.begin(), t.end(), p - x));
    return t;
}

U triples(U n) { return n * (n + 1) * (n + 2) / 6; }
U quads(U n) { return n * (n + 1) * (n + 2) * (n + 3) / 24; }

// Each bucket holds a contiguous range of the sorted support. Its mask
// can only reject. A successful lookup always compares a whole residue.
struct Support {
    struct Bucket {
        std::uint32_t begin = 0, end = 0;
        U mask = 0;
    };
    List sums;
    unsigned shift;
    std::vector<Bucket> buckets;
    U bit(U x) const { return U{1} << ((x >> (shift - 6)) & 63); }
    explicit Support(const List& a)
        : shift(a.size() == 7 ? 57 : 34), buckets(U{1} << (61 - shift)) {
        sums.reserve(triples(a.size()));
        for (std::size_t i = 0; i < a.size(); ++i)
            for (std::size_t j = i; j < a.size(); ++j) {
                U pair = add(a[i], a[j]);
                for (std::size_t k = j; k < a.size(); ++k) sums.push_back(add(pair, a[k]));
            }
        check(sums.size() == triples(a.size()));
        std::sort(sums.begin(), sums.end());
        sums.erase(std::unique(sums.begin(), sums.end()), sums.end());
        check(sums.size() < std::numeric_limits<std::uint32_t>::max());
        for (std::uint32_t i = 0; i < sums.size(); ++i) {
            U x = sums[i];
            Bucket& b = buckets[x >> shift];
            if (!b.mask) b.begin = i;
            b.end = i + 1;
            b.mask |= bit(x);
        }
    }
    bool has(U x) const {
        const Bucket& b = buckets[x >> shift];
        return (b.mask & bit(x)) &&
               std::binary_search(sums.begin() + b.begin, sums.begin() + b.end, x);
    }
};

struct Counts {
    U visits = 0, hits = 0;
};
Counts scan(const List& a, U target, const Support& index) {
    constexpr std::size_t workers = 4;
    std::array<Counts, workers> parts{};
    std::array<std::thread, workers> pool;
    for (std::size_t w = 0; w < workers; ++w) {
        pool[w] = std::thread([&, w] {
            Counts c;
            std::array<U, 128> keys;
            std::size_t used = 0;
            auto flush = [&] {
                c.visits += used;
                for (std::size_t t = 0; t < used; ++t) c.hits += index.has(keys[t]);
                used = 0;
            };
            // The smallest index assigns each multiset to exactly one worker.
            for (std::size_t i = w; i < a.size(); i += workers)
                for (std::size_t j = i; j < a.size(); ++j) {
                    U pair = sub(sub(target, a[i]), a[j]);
                    for (std::size_t k = j; k < a.size(); ++k) {
                        U base = sub(pair, a[k]);
                        for (std::size_t l = k; l < a.size(); ++l) {
                            U x = sub(base, a[l]);
                            __builtin_prefetch(&index.buckets[x >> index.shift], 0, 0);
                            keys[used++] = x;
                            if (used == keys.size()) flush();
                        }
                    }
                }
            flush();
            parts[w] = c;
        });
    }
    Counts result;
    for (std::size_t w = 0; w < workers; ++w) {
        pool[w].join();
        result.visits += parts[w].visits;
        result.hits += parts[w].hits;
    }
    check(result.visits == quads(a.size()));
    return result;
}

U direct(const List& a, unsigned left, U target) {
    if (!left) return target == 0;
    U count = 0;
    for (U x : a) count += direct(a, left - 1, sub(target, x));
    return count;
}
void verify(const List& a, U c, U target) {
    check(std::is_sorted(a.begin(), a.end()));
    check(std::adjacent_find(a.begin(), a.end()) == a.end());
    List even, odd;
    for (std::size_t i = 0; i < a.size(); ++i) (i % 2 ? odd : even).push_back(a[i]);
    Support index(a);
    Counts e = scan(even, target, index), o = scan(odd, target, index);
    std::string ordered;
    if (c == 0) {
        U count = direct(a, 7, target);
        check((count > 0) == (e.hits + o.hits > 0));
        check(target == 7 ? count == 1 : target == 20 ? count > 1 : count == 0);
        ordered = std::to_string(count);
    }
    std::cout << (c ? "field" : "control") << ',' << (c ? std::to_string(c) : "") << ','
              << target << ',' << a.size() << ',' << triples(a.size()) << ',' << index.sums.size()
              << ',' << even.size() << ',' << odd.size() << ',' << e.visits << ',' << o.visits
              << ',' << e.hits << ',' << o.hits << ',' << ordered << std::endl;
}
int main(int argc, char** argv) {
    check(argc == 1 || (argc == 2 && std::string_view(argv[1]) == "--small"));
    std::cout << "case,c,target,letters,triples,support,even_n,odd_n,even_quads,odd_quads,"
                 "even_hits,odd_hits,ordered\n";
    for (U t : {7, 20, 50}) verify({1, 2, 3, 4, 5, 6, 7}, 0, t);
    if (argc == 2) return 0;
    List a = roots();
    auto it = std::find_if(a.begin(), a.end(), [](U x) { return lifts(x) && !lifts(p - x); });
    check(it != a.end());
    U c = *it;
    auto remove = std::lower_bound(a.begin(), a.end(), p - c);
    check(remove != a.end() && *remove == p - c);
    a.erase(remove);
    check(a.size() == 1023);
    verify(a, c, p - c);
}
