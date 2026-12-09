// Sampler operation ledger for the elliptic-surface Ulmer lane.
//
// Prices the lane's two ways of producing an auxiliary point of the
// complementary order-r line on the frozen panel:
//
//   Ulmer arm  - draw a marking parameter, build the section point, test
//                the Frobenius relation, project with [2*n2/r];
//   direct arm - draw a uniform point of E(F_(p^4)), apply (1 - pi^2),
//                project with [n2/r].
//
// The sequence of random draws is the one the merged `compare` replay
// uses (marking seed 20261208, direct seed 20261209, four samples per
// fiber, nonresidue search before the samples), so the identity outcomes
// here must agree with `compare.expected` column for column. Only the
// sampler work is counted: verification of every produced point runs with
// the counters switched off, and so does all per-fiber setup.
//
// Counted unit: multiplications in F_(p^4). Every other operation in the
// arithmetic header is built from `Field::mul` (pow, inv, the Frobenius
// map and the group law), so one counter covers all of them. Group
// additions and Frobenius applications are reported beside it.

#include "ulmer_arithmetic.hpp"

#include <cassert>
#include <iostream>
#include <random>
#include <vector>

// Verbatim copy of the direct sampler in `ulmer_trace.cpp`, which lives in
// that translation unit. It is duplicated rather than moved so that the
// merged replay keeps its own source and its checksum unchanged.
static Point sample_point(const Curve& curve, const F nonresidue,
                          std::mt19937_64& rng, U& trials) {
    const Field& field = curve.f;
    std::uniform_int_distribution<U> sample(0, 2 * field.q);
    for (;;) {
        ++trials;
        const U index = sample(rng);
        if (index == 2 * field.q) return {};
        const F x = field.idx(index / 2);
        const F rhs = field.mul(x, field.add(field.mul(x, field.add(x, curve.a2)), curve.a4));
        if (rhs == field.of(0)) {
            if (index % 2) continue;
            return {x, field.of(0), false};
        }
        if (field.pow(rhs, (field.q - 1) / 2) != field.of(1)) continue;
        const F root = square_root(field, rhs, nonresidue, field.q);
        return {x, index % 2 ? field.neg(root) : root, false};
    }
}

int main() {
    std::mt19937_64 rng(20261208), direct_rng(20261209);
    U panel_ulmer_trials = 0, panel_direct_trials = 0, panel_setup_trials = 0;
    U panel_ulmer_success = 0, panel_direct_success = 0, panel_samples = 0;
    U panel_ulmer_fmul = 0, panel_direct_fmul = 0, panel_setup_fmul = 0;
    U panel_ulmer_gadd = 0, panel_direct_gadd = 0;
    U panel_ulmer_frob = 0, panel_direct_frob = 0;
    int fibers = 0;

    int p, u, t, r, n;
    while (std::cin >> p >> u >> t >> r >> n) {
        const int d = p * p + 1;
        assert(t == u * u % p && n % r == 0 && d % r == 0);
        const Field f = make_field(p);
        const Curve E{f, f.of(1 + t), f.of(t)};
        const Point T{f.of(0), f.of(0), false}, O;
        std::vector<std::vector<int>> roots(p);
        for (int y = 0; y < p; y++) roots[y * y % p].push_back(y);
        std::vector<Point> group{O};
        for (int x = 0; x < p; x++)
            for (const int y : roots[((x * (x + 1)) % p) * (x + t) % p])
                group.push_back({f.of(x), f.of(y), false});
        assert(static_cast<int>(group.size()) == n);
        Point G;
        for (const auto& b : group) { G = E.mul(b, n / r); if (!(G == O)) break; }
        assert(!(G == O) && E.mul(G, r) == O);
        std::uniform_int_distribution<U> sample(1, f.q - 1);

        const int tr = p + 1 - n;
        const int n2 = (p - 1) * (p - 1) + tr * tr;
        assert(n2 % r == 0 && p * p % r == r - 1 && p % r != 1);

        // One-time per-fiber setup of the direct arm: a quartic nonresidue.
        counters.reset();
        counters.on = true;
        U setup_trials = 0;
        F nonresidue{};
        do {
            ++setup_trials;
            nonresidue = f.idx(sample(direct_rng));
        } while (f.pow(nonresidue, (f.q - 1) / 2) != f.of(-1));
        counters.on = false;
        const U setup_fmul = counters.field_mul;

        U ulmer_trials = 0, ulmer_success = 0, ulmer_fmul = 0, ulmer_gadd = 0, ulmer_frob = 0;
        for (int attempt = 0; attempt < 4; ++attempt) {
            counters.reset();
            counters.on = true;
            Point A;
            U draws = 0;
            for (;;) {
                ++draws;
                const F Z = f.pow(f.idx(sample(rng)), p * p - 1);
                A = ulmer(f, u, d, Z);
                const Point signed_mark = E.neg(A);
                if (E.fr(E.fr(A)) == E.add(signed_mark, T)) break;
            }
            const Point B = E.mul(A, 2 * n2 / r);
            counters.on = false;
            ulmer_trials += draws;
            ulmer_fmul += counters.field_mul;
            ulmer_gadd += counters.group_add;
            ulmer_frob += counters.frobenius;
            // Verification, uncounted.
            assert(E.mul(B, r) == O);
            assert(E.fr(B) == E.mul(B, p % r));
            assert(E.fr(E.fr(B)) == E.neg(B));
            if (!(B == O)) assert(!(E.fr(B) == B));
            assert(E.mul(E.add(B, G), r) == O);
            ulmer_success += !(B == O);
        }

        U direct_trials = 0, direct_success = 0, direct_fmul = 0, direct_gadd = 0, direct_frob = 0;
        for (int attempt = 0; attempt < 4; ++attempt) {
            counters.reset();
            counters.on = true;
            U proposals = 0;
            const Point sampled = sample_point(E, nonresidue, direct_rng, proposals);
            const Point anti = E.add(sampled, E.neg(E.fr(E.fr(sampled))));
            const Point direct = E.mul(anti, n2 / r);
            counters.on = false;
            direct_trials += proposals;
            direct_fmul += counters.field_mul;
            direct_gadd += counters.group_add;
            direct_frob += counters.frobenius;
            // Verification, uncounted.
            assert(E.on(sampled));
            assert(E.mul(direct, r) == O && E.fr(direct) == E.mul(direct, p % r));
            assert(E.fr(E.fr(direct)) == E.neg(direct));
            direct_success += !(direct == O);
        }

        std::cout << p << ' ' << t << ' ' << r << ' ' << n
                  << ' ' << ulmer_trials << ' ' << ulmer_success << ' ' << ulmer_fmul
                  << ' ' << ulmer_gadd << ' ' << ulmer_frob
                  << ' ' << direct_trials << ' ' << direct_success << ' ' << direct_fmul
                  << ' ' << direct_gadd << ' ' << direct_frob
                  << ' ' << setup_trials << ' ' << setup_fmul << '\n';

        panel_ulmer_trials += ulmer_trials;
        panel_direct_trials += direct_trials;
        panel_setup_trials += setup_trials;
        panel_ulmer_success += ulmer_success;
        panel_direct_success += direct_success;
        panel_ulmer_fmul += ulmer_fmul;
        panel_direct_fmul += direct_fmul;
        panel_setup_fmul += setup_fmul;
        panel_ulmer_gadd += ulmer_gadd;
        panel_direct_gadd += direct_gadd;
        panel_ulmer_frob += ulmer_frob;
        panel_direct_frob += direct_frob;
        panel_samples += 4;
        ++fibers;
    }

    std::cerr << fibers << " fibers, " << panel_samples << " paired samples; "
              << "nonidentity Ulmer/direct " << panel_ulmer_success << '/' << panel_direct_success
              << "; trials Ulmer/direct/nonresidue " << panel_ulmer_trials << '/'
              << panel_direct_trials << '/' << panel_setup_trials << '\n'
              << "F_(p^4) multiplications Ulmer/direct/setup " << panel_ulmer_fmul << '/'
              << panel_direct_fmul << '/' << panel_setup_fmul << '\n'
              << "group additions Ulmer/direct " << panel_ulmer_gadd << '/' << panel_direct_gadd
              << "; Frobenius applications Ulmer/direct " << panel_ulmer_frob << '/'
              << panel_direct_frob << '\n';
    if (panel_ulmer_success && panel_direct_success) {
        std::cerr << "per nonidentity point, F_(p^4) multiplications Ulmer/direct "
                  << panel_ulmer_fmul / panel_ulmer_success << '/'
                  << panel_direct_fmul / panel_direct_success << '\n';
    }
    return 0;
}
