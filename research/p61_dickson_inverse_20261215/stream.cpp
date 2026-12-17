// Exhaustive toy checks of a streaming inner-product sumcheck.
// Every challenge string is tested. This program takes no external input.
#include <array>
#include <iostream>
#include <map>
#include <source_location>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int p = 17;
using List = std::vector<int>;
using Histogram = std::map<int, int>;
int mod(int x) { return (x % p + p) % p; }
int power(int x, int n) {
    int y = 1;
    while (n-- > 0) y *= x;
    return y;
}
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("stream check failed at line " + std::to_string(at.line()));
}

// Given g(0)+g(1) the constant and quadratic coefficients determine g.
struct Message {
    int constant, quadratic;
    bool operator==(const Message&) const = default;
};

// Sparse prover. At the start of each round, a key contains the bits
// still unfixed, the low bit first. Each histogram is already specialized
// at the earlier challenges. Merging siblings also handles missing keys.
struct Sparse {
    Histogram u, v;
    explicit Sparse(const List& a, const List& b) {
        for (int x : a) ++u[x];
        for (int x : b) ++v[x];
    }
    Message send() const {
        // Each shared suffix needs two entries from each histogram.
        std::map<int, std::array<int, 4>> slots;
        for (auto [key, value] : u) slots[key >> 1][key & 1] = value;
        for (auto [key, value] : v) slots[key >> 1][2 + (key & 1)] = value;
        int constant = 0, quadratic = 0;
        for (const auto& item : slots) {
            auto [a, b, c, d] = item.second;
            constant += a * c;
            quadratic += (b - a) * (d - c);
        }
        return {mod(constant), mod(quadratic)};
    }
    void fold(int z) {
        for (auto h : {&u, &v}) {
            Histogram next;
            for (auto [x, value] : *h) {
                int& t = next[x >> 1];
                t = mod(t + value * ((x & 1) ? z : 1 - z));
            }
            h->swap(next);
        }
    }
};

// Dense reference. Evaluate on all remaining Boolean suffixes and on
// t=0,1,2 in the next coordinate, then interpolate the quadratic.
int dense_eval(const List& hist, const List& x) {
    List a = hist;
    for (int z : x) {
        for (std::size_t i = 0; i < a.size() / 2; ++i)
            a[i] = mod(a[2 * i] + z * (a[2 * i + 1] - a[2 * i]));
        a.resize(a.size() / 2);
    }
    check(a.size() == 1);
    return a[0];
}
Message dense(const List& u, const List& v, int bits, const List& prefix, int claim) {
    int left = bits - static_cast<int>(prefix.size()) - 1;
    std::array<int, 3> g{};
    for (int t = 0; t < 3; ++t) {
        for (int suffix = 0; suffix < (1 << left); ++suffix) {
            List x = prefix;
            x.push_back(t);
            for (int j = 0; j < left; ++j) x.push_back((suffix >> j) & 1);
            g[t] = mod(g[t] + dense_eval(u, x) * dense_eval(v, x));
        }
    }
    check(mod(g[0] + g[1]) == claim);
    return {g[0], mod((g[2] - 2 * g[1] + g[0]) * ((p + 1) / 2))};
}

// The verifier operates on the two original streams, without histograms.
int stream_value(const List& keys, const List& point) {
    int total = 0;
    for (int key : keys) {
        int term = 1;
        for (int z : point) {
            term = mod(term * ((key & 1) ? z : 1 - z));
            key >>= 1;
        }
        check(key == 0);
        total = mod(total + term);
    }
    return total;
}
int verifier_step(int claim, Message m, int challenge) {
    int linear = mod(claim - 2 * m.constant - m.quadratic);
    return mod(m.constant + challenge * (linear + challenge * m.quadratic));
}

void fixture(const char* name, int d, const List& a, const List& b, int expected) {
    int sentinel = (1 << d) - 1;
    check(a.size() * b.size() < p);
    List u(1 << d), v(1 << d);
    for (int x : a) ++u.at(x);
    for (int x : b) ++v.at(x);
    int join = 0;
    for (int x : a)
        for (int y : b) join += x == y;
    check(join == expected);
    int wrong = join == 0 ? 1 : 0;
    int challenges = power(p, d), messages = 0, accepted = 0, false_accepted = 0;
    for (int code = 0; code < challenges; ++code) {
        Sparse prover(a, b);
        List point;
        int honest = join, false_claim = wrong, digits = code;
        bool collision = false;
        for (int i = 0; i < d; ++i) {
            Message m = prover.send();
            check(m == dense(u, v, d, point, honest));
            ++messages;
            // Before seeing the challenge, the false prover adds delta*t*(2-t).
            // The sum at t=0,1 changes by delta. Roots at 0 and 2 deliberately
            // make a false running claim coincide with the honest one.
            int delta = mod(false_claim - honest);
            Message forged{m.constant, mod(m.quadratic - delta)};
            int z = digits % p;
            digits /= p;
            point.push_back(z);
            collision |= z == 0 || z == 2;
            honest = verifier_step(honest, m, z);
            false_claim = verifier_step(false_claim, forged, z);
            check((false_claim == honest) == collision);
            prover.fold(z);
        }
        int final = mod(stream_value(a, point) * stream_value(b, point));
        check(final == mod(dense_eval(u, point) * dense_eval(v, point)));
        check(final == mod(prover.u.at(0) * prover.v.at(0)));
        accepted += final == honest;
        false_accepted += final == false_claim;
    }
    int bound = 2 * d * power(p, d - 1);
    check(accepted == challenges && messages == challenges * d);
    check(false_accepted == challenges - power(p - 2, d));
    check(false_accepted > 0 && false_accepted <= bound && bound < challenges);
    std::cout << name << ',' << p << ',' << d << ',' << a.size() << ',' << b.size()
              << ',' << u[sentinel] * v[sentinel] << ',' << join << ',' << wrong << ','
              << 1 + 2 * d << ',' << challenges << ',' << messages << ',' << accepted
              << ',' << false_accepted << ',' << bound << '\n';
}
} // namespace

int main() {
    std::cout << "case,p,bits,left,right,sentinel_pairs,join,false_claim,prover_words,"
                 "challenges,messages_compared,honest_accepts,false_accepts,false_bound\n";
    fixture("one_bit", 1, {0, 1}, {0}, 1);
    fixture("sentinel", 2, {3, 3, 3, 3}, {3, 3, 3, 3}, 16);
    fixture("miss", 3, {0, 1, 3, 7}, {2, 2, 4, 6}, 0);
    fixture("repeat", 3, {1, 1, 7, 4}, {7, 7, 1, 1}, 6);
    fixture("crossed", 3, {3, 3, 0, 2}, {0, 1, 4, 2}, 2);
    std::cout.flush();
    check(std::cout.good());
}
