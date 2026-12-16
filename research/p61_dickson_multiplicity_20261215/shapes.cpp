// Formal integer walks only. Signs and coordinate permutations act on endpoints.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Z = mpz_class;
using Shape = std::vector<int>;
constexpr int steps = 7;

void check(bool ok) {
    if (!ok) throw std::logic_error("formal walk invariant");
}
Z choose(int n, int k) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(), n, k);
    return z;
}
int norm(const Shape &a) {
    return std::accumulate(a.begin(), a.end(), 0);
}
void canonical(Shape &a) {
    a.erase(std::remove(a.begin(), a.end(), 0), a.end());
    std::sort(a.begin(), a.end(), std::greater<int>());
}
Z orbit(int b, const Shape &a) {
    // Distinguish positions of unequal magnitudes, then orient every part.
    Z size = 1;
    int remaining = b;
    for (int j = 1; j <= steps; ++j) {
        const int n = std::count(a.begin(), a.end(), j);
        size *= choose(remaining, n);
        remaining -= n;
    }
    return size << a.size();
}

struct Counts {
    Z raw = 0, candidate = 0, legal = 0;
    void add(const Counts &c) {
        raw += c.raw;
        candidate += c.candidate;
        legal += c.legal;
    }
    Counts each(const Z &size) const {
        check(size > 0 && raw % size == 0 && candidate % size == 0 && legal % size == 0);
        return {raw / size, candidate / size, legal / size};
    }
    bool operator==(const Counts &) const = default;
};
using Layer = std::map<Shape, Counts>;

Layer extend(int b, const Layer &old) {
    Layer next;
    for (const auto &[a, c] : old) {
        auto append = [&](Shape dest, int multiplicity, bool allowed) {
            canonical(dest);
            auto &d = next[dest];
            d.raw += multiplicity * c.raw;
            // Before this addition, only the prefix has passed the test.
            d.candidate += multiplicity * c.legal;
            if (allowed) d.legal += multiplicity * c.legal;
        };
        const int used = a.size();
        if (used < b) {
            Shape dest = a;
            dest.push_back(1);
            append(dest, 2 * (b - used), true);
        }
        // Visit each occupied coordinate once, including repeated parts.
        const bool allowed = !(used == 1 && a[0] == 1);
        for (int i = 0; i < used; ++i) {
            Shape dest = a;
            ++dest[i];
            append(dest, 1, allowed);
            dest[i] -= 2;
            append(dest, 1, allowed);
        }
    }
    return next;
}

// Independent raw count for one fixed endpoint. For a magnitude v, j
// cancellations use v+2j letters. Choose their signs and interleave them.
Z unrestricted(int b, int length, const Shape &a) {
    std::array<Z, steps + 1> dp{};
    dp[0] = 1;
    for (int i = 0; i < b; ++i) {
        std::array<Z, steps + 1> next{};
        const int v = i < static_cast<int>(a.size()) ? a[i] : 0;
        for (int n = 0; n <= length; ++n) {
            if (dp[n] == 0) continue;
            for (int t = v; n + t <= length; t += 2) {
                next[n+t] += dp[n] * choose(n+t, t) * choose(t, (t-v)/2);
            }
        }
        dp.swap(next);
    }
    return dp[length];
}

// Small control on literal signed vectors. Neither the states nor the
// membership test here use the partition recurrence.
using Vector = std::array<int, steps>;
using Explicit = std::map<Vector, Counts>;
void verify_small(int b, int length, Explicit &old, const Layer &layer) {
    Explicit next;
    for (const auto &[v, c] : old) {
        for (int i = 0; i < b; ++i) {
            for (int sign : {-1, 1}) {
                Vector unit{};
                unit.at(i) = sign;
                const bool same = v == unit;
                unit.at(i) = -sign;
                const bool opposite = v == unit;
                Vector dest = v;
                dest.at(i) += sign;
                auto &d = next[dest];
                d.raw += c.raw;
                d.candidate += c.legal;
                if (length == 1 || (!same && !opposite)) d.legal += c.legal;
            }
        }
    }
    std::map<Shape, Z> observed;
    for (const auto &[v, c] : next) {
        Shape a;
        for (int x : v) if (x != 0) a.push_back(x < 0 ? -x : x);
        std::sort(a.begin(), a.end(), std::greater<int>());
        check(c == layer.at(a).each(orbit(b, a)));
        ++observed[a];
    }
    check(observed.size() == layer.size());
    for (const auto &[a, n] : observed) check(n == orbit(b, a));
    old.swap(next);
}

void calculate(int b, bool emit) {
    const Counts start{1, 1, 1};
    Layer layer{{Shape{}, start}};
    Explicit control{{Vector{}, start}};
    Z previous_legal = 1, total_words = 1;
    for (int length = 1; length <= steps; ++length) {
        Layer next = extend(b, layer);
        if (!emit) verify_small(b, length, control, next);
        total_words *= 2 * b;
        Counts total;
        Z vectors = 0;
        for (const auto &[a, c] : next) {
            const Z size = orbit(b, a);
            const Counts one = c.each(size);
            check(one.raw == unrestricted(b, length, a));
            check(one.legal <= one.candidate && one.candidate <= one.raw);
            if (a.empty()) check(one.legal == 0);
            if (length % 2 == 1) check(one.legal == one.candidate);
            // At maximal norm every predecessor deletes one occupied
            // coordinate unit. There is no extra factor for its magnitude.
            if (length == steps && norm(a) == steps) {
                Z sum = 0;
                for (std::size_t i = 0; i < a.size(); ++i) {
                    Shape before = a;
                    --before[i];
                    canonical(before);
                    sum += layer.at(before).each(orbit(b, before)).legal;
                }
                check(sum == one.candidate);
            }
            total.add(c);
            vectors += size;
        }
        Z expected_vectors = 0;
        for (int j = length; j >= 0; j -= 2) {
            if (j == 0) ++expected_vectors;
            for (int i = 1; i <= std::min(j, b); ++i)
                expected_vectors += (choose(b, i) * choose(j-1, i-1)) << i;
        }
        const auto unit = layer.find(Shape{1});
        const Z rejected = unit == layer.end() ? Z(0) : Z(2 * unit->second.legal);
        check(vectors == expected_vectors && total.raw == total_words);
        check(total.candidate == 2 * b * previous_legal);
        check(total.legal == total.candidate - rejected);
        if (emit) {
            for (const auto &[a, mass] : next) {
                const Z size = orbit(b, a);
                const Counts one = mass.each(size);
                std::string label;
                for (int x : a) label += std::to_string(x);
                std::cout << length << ',' << (a.empty() ? "0" : label) << ',' << norm(a)
                          << ',' << size << ',' << one.raw << ',' << one.candidate << ','
                          << one.legal << ',' << mass.raw << ',' << mass.candidate << ','
                          << mass.legal << ',' << vectors << ',' << total.raw << ','
                          << total.candidate << ',' << total.legal << '\n';
            }
        }
        previous_legal = total.legal;
        layer.swap(next);
    }
}

int main() {
    for (int b = 1; b <= steps; ++b) calculate(b, false);
    std::cout << "length,shape,norm,vectors,raw_each,candidate_each,legal_each,"
                 "raw_mass,candidate_mass,legal_mass,all_vectors,all_raw,all_candidates,all_legal\n";
    calculate(486, true);
}
