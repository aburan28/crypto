// Fixed public ten-bit label tables. Use just the traces of the norm-one
// parameters in #5289, without exponentiating each label in the extension.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using U = std::uint64_t;
constexpr U p = (U{1} << 61) - 1;
constexpr unsigned n = 1024;
using Table = std::array<U, n>;

void require(bool ok, std::source_location line = std::source_location::current()) {
    if (!ok) throw std::logic_error("minors check failed at line " + std::to_string(line.line()));
}
U add(U x, U y) { return x + y >= p ? x + y - p : x + y; }
U sub(U x, U y) { return x >= y ? x - y : p + x - y; }
U mul(U x, U y) {
    const __uint128_t z = __uint128_t(x) * y;
    return add(U(z) & p, U(z >> 61));
}
U power(U x, U e) {
    U v = 1;
    for (; e; e >>= 1, x = mul(x, x))
        if (e & 1) v = mul(v, x);
    return v;
}
U inverse(U x) {
    U y = power(x, p - 2);
    require(mul(x, y) == 1);
    return y;
}
U double_trace(U x) { return sub(mul(x, x), 2); }

// For z=(a²-1+2ai)/(a²+1), norm(z)=1. Its order is 2^61 exactly
// when the trace of z^(2^60) is -2. Retain the trace of z^(2^49).
U generator_trace() {
    for (U a = 1; a < 10000; ++a) {
        U t = mul(2 * (a * a - 1), inverse(a * a + 1));
        for (int j = 0; j < 49; ++j) t = double_trace(t);
        U u = t;
        for (int j = 49; j < 60; ++j) u = double_trace(u);
        require(u == 2 || u == p - 2);
        if (u == p - 2) return t;
    }
    throw std::logic_error("no generator");
}
// Starting at traces of exponents -1,1, advance the exponent by two.
Table traces(U x) {
    Table entries{};
    U last = x, now = x, factor = double_trace(x);
    for (auto& t : entries) {
        t = now;
        U next = sub(mul(factor, now), last);
        last = now;
        now = next;
    }
    for (unsigned j = 0; j < n / 2; ++j)
        require(add(entries[j], entries[n - 1 - j]) == 0);
    return entries;
}
// Independent inverse tree checks the actual unordered set for every r.
Table root_set() {
    Table roots{};
    for (unsigned width = 1; width < n; width *= 2) {
        for (unsigned j = 0; j < width; ++j) {
            U x = add(roots[j], 2);
            U y = power(x, (p + 1) / 4);
            require(y != 0 && mul(y, y) == x);
            roots[j] = y;
            roots[j + width] = p - y;
        }
    }
    std::sort(roots.begin(), roots.end());
    require(std::adjacent_find(roots.begin(), roots.end()) == roots.end());
    return roots;
}

// In-place row echelon reduction over F_p, normalizing every pivot.
int rank(U* data, unsigned rows, unsigned cols) {
    unsigned used = 0;
    for (unsigned j = 0; j < cols && used < rows; ++j) {
        unsigned i = used;
        while (i < rows && !data[i * cols + j]) ++i;
        if (i == rows) continue;
        U* pivot = data + used * cols;
        U* from = data + i * cols;
        if (i != used) std::swap_ranges(pivot + j, pivot + cols, from + j);
        U scale = inverse(pivot[j]);
        for (unsigned k = j; k < cols; ++k) pivot[k] = mul(pivot[k], scale);
        require(pivot[j] == 1);
        for (i = used + 1; i < rows; ++i) {
            U* row = data + i * cols;
            U a = row[j];
            if (!a) continue;
            for (unsigned k = j; k < cols; ++k) row[k] = sub(row[k], mul(a, pivot[k]));
            require(row[j] == 0);
        }
        ++used;
    }
    return int(used);
}
int flatten(const Table& values, unsigned cut) {
    // Consecutive rows and columns use decreasing submasks of each side.
    // Transpose unbalanced cuts to have at most 32 rows.
    if (std::popcount(cut) > 5) cut ^= n - 1;
    const unsigned other = (n - 1) ^ cut;
    const unsigned rows = 1u << std::popcount(cut);
    Table matrix;
    unsigned pos = 0;
    for (unsigned a = cut;; a = (a - 1) & cut) {
        for (unsigned b = other;; b = (b - 1) & other) {
            matrix[pos++] = values[a | b];
            if (!b) break;
        }
        if (!a) break;
    }
    require(pos == n);
    return rank(matrix.data(), rows, n / rows);
}
void controls() {
    U invertible[] = {0, 2, 1, 3, 0, 0, 1, 1, 2};
    U deficient[] = {0, 2, 4, 8, 0, 1, 2, 4, 0, 0, 0, 3};
    require(rank(invertible, 3, 3) == 3);
    require(rank(deficient, 3, 4) == 2);
    Table eq{};
    require(flatten(eq, 1) == 0);
    for (unsigned j = 0; j < n; ++j) eq[j] = ((j & 31) == (j >> 5));
    require(flatten(eq, 31) == 32);
    require(flatten(eq, 33) == 1);
    require(flatten(eq, (n - 1) ^ 33) == 1);
    require(flatten(eq, 1) == 2);
}
int main(int argc, char** argv) {
    const bool small = argc == 2 && std::string_view(argv[1]) == "--small";
    require(small || argc == 1);
    controls();
    const Table roots = root_set();
    const Table base = traces(generator_trace());
    unsigned records = 0;
    std::cout << "r,cut,x,rhs,mask,masked\n";
    for (unsigned r = 1; r <= (small ? 1 : n - 1); r += 2) {
        const Table x = traces(base[(r - 1) / 2]);
        Table sorted = x;
        std::sort(sorted.begin(), sorted.end());
        require(sorted == roots);
        Table rhs{}, mask{}, masked{};
        unsigned count = 0;
        for (unsigned j = 0; j < n; ++j) {
            rhs[j] = add(mul(sub(mul(x[j], x[j]), 3), x[j]), 0x54aa66b458b77ec);
            require(rhs[j] != 0);
            U y = power(rhs[j], (p + 1) / 4);
            mask[j] = mul(y, y) == rhs[j];
            masked[j] = mask[j] ? x[j] : 0;
            count += mask[j];
        }
        require(count == 486);
        for (unsigned cut = 1; cut < n / 2; ++cut) {
            if (r != 1 && std::popcount(cut) != 5) continue;
            std::cout << r << ',' << cut << ',' << (r == 1 ? flatten(x, cut) : 0)
                      << ',' << (r == 1 ? flatten(rhs, cut) : 0)
                      << ',' << flatten(mask, cut) << ',' << flatten(masked, cut) << '\n';
            ++records;
        }
    }
    require(records == 511 + (small ? 0 : 511 * 126));
}
