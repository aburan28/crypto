// Exhaustive 3-by-2 left-kernel control over F_3. No sampled inputs.
// g is stored in ascending order, including the leading monic coefficient.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

namespace {
using Vec = std::array<int, 3>;
using Mat = std::array<Vec, 2>;  // columns
using Poly = std::array<int, 4>;
using Seq = std::array<int, 6>;
using Count = std::uint64_t;
constexpr int powers[] = {1, 3, 9, 27};
constexpr int trials_per_matrix = 4 * 27 * 27;

void require(bool ok, const char* why) {
    if (!ok) throw std::logic_error(why);
}

Vec decode(int v) { return {v % 3, v / 3 % 3, v / 9}; }
int encode(Vec v) { return v[0] + 3*v[1] + 9*v[2]; }
int dot(Vec u, Vec v) { return (u[0]*v[0] + u[1]*v[1] + u[2]*v[2]) % 3; }

Vec add_scaled(Vec u, int a, Vec v) {
    for (int i = 0; i < 3; ++i) u[i] = (u[i] + a*v[i]) % 3;
    return u;
}

struct Image {
    std::array<bool, 27> seen{};
    void insert(Vec v) { seen[encode(v)] = true; }
    int rank() const {
        const int size = std::count(seen.begin(), seen.end(), true);
        for (int i = 0; i <= 3; ++i)
            if (size == powers[i]) return i;
        throw std::logic_error("image cardinality");
    }
};

int degree(Poly f) {
    for (int j = 3; j >= 0; --j)
        if (f[j]) return j;
    throw std::logic_error("zero polynomial");
}

Poly bm(const Seq& s) {
    // Backward connection coefficients. In F_3 every nonzero element
    // is its own inverse. Keep the length even if c[length] vanishes.
    std::array<int, 7> c{1}, saved{1};
    int length = 0, shift = 1, previous = 1;
    for (int i = 0; i < 6; ++i) {
        int delta = s[i];
        for (int j = 1; j <= length; ++j) delta += c[j] * s[i-j];
        delta %= 3;
        if (delta == 0) { ++shift; continue; }
        const auto old = c;
        const int factor = 3 - (delta * previous % 3);
        for (int j = shift; j <= 6; ++j)
            c[j] = (c[j] + factor * saved[j-shift]) % 3;
        if (2*length <= i) {
            length = i + 1 - length;
            saved = old;
            previous = delta;
            shift = 1;
        } else {
            ++shift;
        }
    }
    require(length <= 3, "linear complexity exceeds dimension");
    Poly g{};
    for (int j = 0; j <= length; ++j) g[j] = c[length-j];
    return g;
}

// Independent oracle: enumerate all monic polynomials in degree order.
// The scalar test uses every valid forward window of the six samples.
template<class Test>
Poly least_monic(Test vanishes) {
    for (int d = 0; d <= 3; ++d) {
        for (int code = 0; code < powers[d]; ++code) {
            Poly f{};
            f[d] = 1;
            for (int j = 0; j < d; ++j) f[j] = code / powers[j] % 3;
            if (vanishes(f, d)) return f;
        }
    }
    throw std::logic_error("no annihilator");
}

Poly scalar_reference(const Seq& s) {
    return least_monic([&](Poly g, int d) {
        for (int i = 0; i + d < 6; ++i) {
            int sum = 0;
            for (int j = 0; j <= d; ++j) sum += g[j]*s[i+j];
            if (sum % 3) return false;
        }
        return true;
    });
}

bool divides(Poly g, Poly f) {
    const int d = degree(g);
    for (int i = degree(f); i >= d; --i) {
        const int a = 3 - f[i];
        for (int j = 0; j <= d; ++j)
            f[i-d+j] = (f[i-d+j] + a*g[j]) % 3;
    }
    return f == Poly{};
}

struct Stats {
    Count matrices = 0, diagonals = 0, drops = 0, nonsemisimple = 0;
    Count trials = 0, losses = 0, no_t = 0, zero = 0, outside = 0;
    Count accepted = 0, repeated_t_accepted = 0;
    Count minimum = trials_per_matrix;
};

void check_matrix(const Mat& m, std::array<Stats, 3>& stats) {
    Image image;
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            image.insert(add_scaled(add_scaled({}, a, m[0]), b, m[1]));
    const int rank = image.rank();
    auto& out = stats.at(rank);
    ++out.matrices;
    Count accepted = 0;
    int drops = 0;
    for (int diagonal = 0; diagonal < 4; ++diagonal) {
        ++out.diagonals;
        const auto apply = [&](Vec x) {
            Vec result{};
            for (int j = 0; j < 2; ++j) {
                const int d = 1 + ((diagonal >> j) & 1);
                result = add_scaled(result, d*dot(m[j], x), m[j]);
            }
            return result;
        };
        Image b, squared;
        for (int i = 0; i < 27; ++i) {
            const Vec y = apply(decode(i));
            b.insert(y);
            squared.insert(apply(y));
        }
        const int k = b.rank();
        require(k <= rank, "rank increased");
        drops += k < rank;
        out.nonsemisimple += squared.rank() < k;
        for (int v = 0; v < 27; ++v) {
            std::array<Vec, 6> u{};
            u[0] = decode(v);
            for (int i = 1; i < 6; ++i) u[i] = apply(u[i-1]);
            const Poly f = least_monic([&](Poly q, int d) {
                Vec sum{};
                for (int i = 0; i <= d; ++i) sum = add_scaled(sum, q[i], u[i]);
                return sum == Vec{};
            });
            require(b.seen[v] || f[0] == 0, "missing factor t");
            int losses = 0;
            for (int w = 0; w < 27; ++w) {
                ++out.trials;
                Seq s{};
                for (int i = 0; i < 6; ++i) s[i] = dot(decode(w), u[i]);
                const Poly g = bm(s);
                require(g == scalar_reference(s), "forward recurrence mismatch");
                require(divides(g, f), "projection divisibility");
                losses += g != f;
                if (g[0]) { ++out.no_t; continue; }
                // Horner evaluation of (g/t)(B)v, followed by direct checks.
                Vec x{};
                for (int i = degree(g); i >= 1; --i)
                    x = add_scaled(apply(x), g[i], u[0]);
                const bool kernel = !dot(m[0], x) && !dot(m[1], x);
                if (g == f) {
                    require(x != Vec{} && apply(x) == Vec{}, "vector minimality");
                    require(k != rank || kernel, "kernel transfer");
                }
                if (x == Vec{}) { ++out.zero; continue; }
                if (!kernel) { ++out.outside; continue; }
                // Independently check orthogonality to the entire image.
                for (int i = 0; i < 27; ++i)
                    if (image.seen[i]) require(!dot(decode(i), x), "invalid acceptance");
                ++accepted;
                out.repeated_t_accepted += g[1] == 0;
            }
            require(losses <= 9*degree(f), "projection loss bound");
            out.losses += losses;
        }
    }
    require(drops <= 2*rank, "diagonal loss bound");
    require(accepted > 0, "matrix with no successful trial");
    out.drops += drops;
    out.accepted += accepted;
    out.minimum = std::min(out.minimum, accepted);
}
} // namespace

int main() {
    std::array<Stats, 3> stats{};
    for (int i = 0; i < 27; ++i)
        for (int j = 0; j < 27; ++j)
            check_matrix({decode(i), decode(j)}, stats);
    constexpr Count expected[] = {1, 104, 624};
    require(stats[1].drops && stats[1].nonsemisimple && stats[1].repeated_t_accepted,
            "missing degenerate cases");
    std::cout << "rank,matrices,diagonals,rank_drops,nonsemisimple_zero,trials,"
                 "projection_losses,no_t,zero_vector,outside_kernel,accepted,"
                 "accepted_with_t_squared,min_accepted_per_matrix\n";
    for (int rank = 0; rank <= 2; ++rank) {
        const auto& x = stats[rank];
        require(x.matrices == expected[rank] && x.diagonals == 4*x.matrices &&
                x.trials == trials_per_matrix*x.matrices &&
                x.trials == x.no_t + x.zero + x.outside + x.accepted, "exhaustion totals");
        std::cout << rank << ',' << x.matrices << ',' << x.diagonals << ',' << x.drops
                  << ',' << x.nonsemisimple << ',' << x.trials << ',' << x.losses
                  << ',' << x.no_t << ',' << x.zero << ',' << x.outside << ','
                  << x.accepted << ',' << x.repeated_t_accepted << ',' << x.minimum << '\n';
    }
}
