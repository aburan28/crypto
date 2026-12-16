// Fixed label orders only. Inputs to each interpolant are 0,...,n-1.
// The lift subsequences retain their order and receive consecutive labels.
#include <algorithm>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <openssl/evp.h>
#include <source_location>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using U = std::uint64_t;
using Poly = std::vector<U>; // low coefficient first, empty for zero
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
bool lifts(U x) {
    U rhs = add(mul(sub(mul(x, x), 3), x), 0x54aa66b458b77ec);
    return rhs == 0 || power(rhs, (p - 1) / 2) == 1;
}
Poly roots() {
    Pair g = power(generator(), (p + 1) / 4096);
    require(power(g, 2048) == Pair{p - 1, 0});
    Poly y;
    for (int j = 0; j < 1024; ++j) {
        Pair z = power(g, 2 * j + 1);
        U x = add(z.x, z.x), d = x;
        for (int k = 0; k < 10; ++k) d = sub(mul(d, d), 2);
        require(d == 0 && x != 0);
        y.push_back(x);
    }
    Poly sorted = y;
    std::sort(sorted.begin(), sorted.end());
    require(std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end());
    return y;
}

void trim(Poly& f) {
    while (!f.empty() && f.back() == 0) f.pop_back();
}
int degree(const Poly& f) { return int(f.size()) - 1; }
U eval(const Poly& f, U x) {
    U v = 0;
    for (auto i = f.rbegin(); i != f.rend(); ++i) v = add(mul(v, x), *i);
    return v;
}
void accumulate(Poly& a, const Poly& b, U k, int shift) {
    if (b.empty() || !k) return;
    a.resize(std::max(a.size(), b.size() + shift));
    for (size_t i = 0; i < b.size(); ++i) a[i + shift] = add(a[i + shift], mul(k, b[i]));
    trim(a);
}
bool fits(const Poly& y, const Poly& a, const Poly& b) {
    for (U i = 0; i < y.size(); ++i) {
        U den = eval(b, i);
        if (!den || eval(a, i) != mul(y[i], den)) return false;
    }
    return true;
}
std::pair<Poly, Poly> interpolate(const Poly& y) {
    Poly s, m{1};
    for (U i = 0; i < y.size(); ++i) {
        U c = mul(sub(y[i], eval(s, i)), inverse(eval(m, i)));
        accumulate(s, m, c, 0);
        Poly prev = m;
        m.insert(m.begin(), 0);
        accumulate(m, prev, sub(0, i), 0);
    }
    require(fits(y, s, {1}) && degree(s) < int(y.size()));
    // Independent finite-difference degree check (n < p).
    Poly delta = y;
    int top = -1;
    for (int k = 0; !delta.empty(); ++k) {
        if (delta.front()) top = k;
        for (size_t i = 1; i < delta.size(); ++i) delta[i - 1] = sub(delta[i], delta[i - 1]);
        delta.pop_back();
    }
    require(top == degree(s));
    return {s, m};
}

// Extended Euclid on the node polynomial and its interpolant proposes a
// pair A,B with A = S B modulo M. This proposal is checked independently.
std::pair<Poly, Poly> propose(Poly m, Poly s, int bound) {
    Poly u, v{1};
    while (degree(s) > bound) {
        U lead = inverse(s.back());
        while (degree(m) >= degree(s)) {
            int shift = degree(m) - degree(s);
            U c = sub(0, mul(m.back(), lead));
            accumulate(m, s, c, shift);
            accumulate(u, v, c, shift);
        }
        std::swap(m, s);
        std::swap(u, v);
    }
    require(!v.empty() && v[0] != 0);
    U c = inverse(v[0]);
    for (auto& x : s) x = mul(x, c);
    for (auto& x : v) x = mul(x, c);
    return {s, v};
}

// Direct rank in monomial coordinates, independent of Euclid. Each row is
// [1,i,...,i^(d-1), -y_i,-y_i i,...,-y_i i^(d-1)]. Full column rank
// excludes even a formal nonzero pair of maximum degree strictly below d.
int lower_rank(const Poly& y, int d) {
    const int n = int(y.size());
    std::vector<Poly> rows(n, Poly(2 * d));
    for (int i = 0; i < n; ++i) {
        U x = 1;
        for (int j = 0; j < d; ++j) {
            rows[i][j] = x;
            rows[i][d + j] = sub(0, mul(y[i], x));
            x = mul(x, i);
        }
    }
    int rank = 0;
    for (int j = 0; j < 2 * d; ++j) {
        int k = rank;
        while (k < n && !rows[k][j]) ++k;
        if (k == n) continue;
        std::swap(rows[rank], rows[k]);
        const Poly& pivot = rows[rank];
        U scale = inverse(pivot[j]);
        for (int i = rank + 1; i < n; ++i) {
            Poly& a = rows[i];
            if (!a[j]) continue;
            U f = mul(scale, a[j]);
            for (int l = j; l < 2 * d; ++l) {
                // Independent Mersenne fold of the 122-bit product.
                __uint128_t t = __uint128_t(f) * pivot[l];
                a[l] = sub(a[l], add(U(t) & p, U(t >> 61)));
            }
            require(a[j] == 0);
        }
        ++rank;
    }
    return rank;
}
std::string digest(const Poly& values) {
    std::vector<unsigned char> bytes;
    for (U x : values)
        for (int j = 7; j >= 0; --j) bytes.push_back(static_cast<unsigned char>(x >> (8 * j)));
    unsigned char out[EVP_MAX_MD_SIZE];
    unsigned n = 0;
    require(EVP_Digest(bytes.data(), bytes.size(), out, &n, EVP_sha256(), nullptr) == 1 && n == 32);
    std::ostringstream text;
    for (unsigned j = 0; j < n; ++j)
        text << std::hex << std::setfill('0') << std::setw(2) << unsigned(out[j]);
    return text.str();
}
void verify(const std::string& name, const Poly& y, int expected = -1) {
    auto [s, m] = interpolate(y);
    auto [a, b] = propose(m, s, int(y.size() / 2));
    int d = std::max(degree(a), degree(b));
    require(fits(y, a, b) && (expected < 0 || d == expected));
    int rank = lower_rank(y, d);
    require(rank == 2 * d);
    Poly coeffs = a; // A then B, no padding; B(0) = 1
    coeffs.insert(coeffs.end(), b.begin(), b.end());
    std::cout << name << ',' << y.size() << ',' << degree(s) << ',' << d << ','
              << degree(a) << ',' << degree(b) << ',' << rank << ','
              << digest(y) << ',' << digest(coeffs) << '\n';
}
int main() {
    std::cout << "order,n,polynomial_degree,rational_degree,numerator_degree,denominator_degree,"
                 "rank_below,order_sha256_u64be,coeffs_sha256_u64be\n";
    Poly cubic, fraction;
    for (U i = 0; i < 16; ++i) {
        cubic.push_back(i * i * i + 5 * i + 1);
        fraction.push_back(mul(i * i + 1, inverse(i + 2)));
    }
    verify("control_cubic", cubic, 3);
    verify("control_fraction", fraction, 2);
    require(!fits({0, 1, 1, 1}, {0, 1}, {0, 1})); // 0/0 is forbidden
    auto all = roots();
    Poly subset;
    for (U x : all) if (lifts(x)) subset.push_back(x);
    require(subset.size() == 486);
    verify("torus_all", all);
    verify("torus_lifting", subset);
    std::sort(all.begin(), all.end());
    std::sort(subset.begin(), subset.end());
    verify("sorted_all", all);
    verify("sorted_lifting", subset);
}
