// Pricing the elliptic-surface lane's own reference: the MOV / Frey-Rück
// transfer of the order-r discrete logarithm into mu_r ⊂ F_(p^4)*.
//
// For every row of the frozen panel this program
//
//   1. checks the embedding-degree classification independently, by
//      finding the smallest k with p^k ≡ 1 (mod r) rather than assuming it;
//   2. produces an auxiliary point B of the complementary order-r line with
//      the direct (1 - pi^2) sampler, the cheaper of the two the sampler
//      ledger measured;
//   3. runs the transfer end to end on a planted scalar: the pairing value
//      of the generator, the pairing value of the target, the discrete
//      logarithm in mu_r, and the check [d]G = T on the curve;
//   4. runs the matched baby-step giant-step baseline on the same subgroup
//      and the same target, on an F_p-only group law.
//
// Both arms are counted in exact F_p multiplications. The F_(p^4) side is
// counted at the F_(p^2) multiplication inside the shared header, which
// performs five F_p multiplications; the baseline runs on an F_p-only
// implementation in this file, so it is not charged for extension-field
// arithmetic it does not need. Reductions are counted separately and are
// reported beside the multiplications, not folded into them.
//
// The planted scalar makes this a route check, not a coordinate-input
// evaluator: the program is handed the target as a point and never uses the
// scalar except to verify the recovered value.

#include "ulmer_arithmetic.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <map>
#include <random>
#include <string_view>
#include <vector>

// ---------------------------------------------------------------- F_p side

struct Fp {
    int p;
    int m(std::int64_t x) const {
        if (counters.on) ++counters.fp_reduce;
        x %= p;
        return x < 0 ? x + p : x;
    }
    int mul(int a, int b) const {
        if (counters.on) ++counters.fp_mul;
        return m(static_cast<std::int64_t>(a) * b);
    }
    int add(int a, int b) const { return m(static_cast<std::int64_t>(a) + b); }
    int sub(int a, int b) const { return m(static_cast<std::int64_t>(a) - b); }
    int neg(int a) const { return m(-static_cast<std::int64_t>(a)); }
    int pow(int a, U n) const {
        int r = 1;
        while (n) { if (n & 1) r = mul(r, a); a = mul(a, a); n >>= 1; }
        return r;
    }
    int inv(int a) const { return pow(a, static_cast<U>(p) - 2); }
};

struct FpPoint {
    int x = 0, y = 0;
    bool inf = true;
    bool operator==(const FpPoint& o) const {
        return inf == o.inf && (inf || (x == o.x && y == o.y));
    }
    bool operator<(const FpPoint& o) const {
        if (inf != o.inf) return inf < o.inf;
        if (inf) return false;
        return x == o.x ? y < o.y : x < o.x;
    }
};

// The same short Weierstrass group law as `Curve`, over F_p. It mirrors
// that implementation operation for operation so the two are comparable.
struct FpCurve {
    Fp f;
    int a2, a4;
    FpPoint neg(FpPoint a) const { if (!a.inf) a.y = f.neg(a.y); return a; }
    int slope(FpPoint a, FpPoint b) const {
        int top, bot;
        if (a.x == b.x) {
            top = f.add(f.add(f.mul(3, f.mul(a.x, a.x)), f.mul(2, f.mul(a2, a.x))), a4);
            bot = f.mul(2, a.y);
        } else {
            top = f.sub(b.y, a.y);
            bot = f.sub(b.x, a.x);
        }
        return f.mul(top, f.inv(bot));
    }
    FpPoint add(FpPoint a, FpPoint b) const {
        if (counters.on) ++counters.group_add;
        if (a.inf) return b;
        if (b.inf) return a;
        if (a.x == b.x && f.add(a.y, b.y) == 0) return {};
        const int s = slope(a, b);
        const int x = f.sub(f.sub(f.sub(f.mul(s, s), a2), a.x), b.x);
        return {x, f.sub(f.mul(s, f.sub(a.x, x)), a.y), false};
    }
    FpPoint mul(FpPoint a, int n) const {
        FpPoint r;
        while (n) { if (n & 1) r = add(r, a); n >>= 1; if (n) a = add(a, a); }
        return r;
    }
};

// Baby-step giant-step on the order-r subgroup, over F_p.
static int bsgs_fp(const FpCurve& C, const FpPoint& G, const FpPoint& T, int r) {
    const int m = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(r))));
    std::map<FpPoint, int> baby;
    FpPoint cur;
    for (int j = 0; j < m; ++j) { baby[cur] = j; cur = C.add(cur, G); }
    const FpPoint step = C.neg(C.mul(G, m));
    FpPoint giant = T;
    for (int i = 0; i <= m; ++i) {
        const auto it = baby.find(giant);
        if (it != baby.end()) return (i * m + it->second) % r;
        giant = C.add(giant, step);
    }
    return -1;
}

// ------------------------------------------------------------- F_(p^4) side

// Verbatim copy of the direct sampler in `ulmer_trace.cpp`; it lives in
// that translation unit and is duplicated here for the same reason as in
// `sampler_cost.cpp`.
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

// l_{left,right}(at) / v_{sum}(at), with sum = left + right.
static F line_quotient(const Curve& curve, const Point& left, const Point& right,
                       const Point& sum, const Point& at) {
    const Field& field = curve.f;
    if (left.infinity || right.infinity) return field.of(1);
    const F offset = field.sub(at.x, left.x);
    if (sum.infinity) return offset;
    const F line = field.sub(field.sub(at.y, left.y),
                             field.mul(curve.slope(left, right), offset));
    return field.mul(line, field.inv(field.sub(at.x, sum.x)));
}

// Miller's f_{order,P}(at), divisor order[P] - order[O].
static F miller(const Curve& curve, const Point& P, int order, const Point& at) {
    const Field& field = curve.f;
    F value = field.of(1);
    Point accumulated;
    int bit = 1;
    while (bit <= order / 2) bit *= 2;
    for (; bit != 0; bit /= 2) {
        const Point doubled = curve.add(accumulated, accumulated);
        value = field.mul(field.mul(value, value),
                          line_quotient(curve, accumulated, accumulated, doubled, at));
        accumulated = doubled;
        if (order & bit) {
            const Point sum = curve.add(accumulated, P);
            value = field.mul(value, line_quotient(curve, accumulated, P, sum, at));
            accumulated = sum;
        }
    }
    assert(accumulated.infinity);
    return value;
}

// Reduced Tate value, one Miller loop.
static F tate(const Curve& curve, const Point& P, const Point& Q, int r) {
    const Field& field = curve.f;
    return field.pow(miller(curve, P, r, Q), (field.q - 1) / r);
}

// Weil value, two Miller loops. Non-degenerate for independent P, Q in E[r].
static F weil(const Curve& curve, const Point& P, const Point& Q, int r) {
    const Field& field = curve.f;
    return field.mul(miller(curve, P, r, Q), field.inv(miller(curve, Q, r, P)));
}

// Discrete logarithm in mu_r: beta = alpha^d.
static int dlog_mu(const Field& field, const F& alpha, const F& beta, int r) {
    const int m = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(r))));
    std::map<F, int> baby;
    F cur = field.of(1);
    for (int j = 0; j < m; ++j) { baby[cur] = j; cur = field.mul(cur, alpha); }
    const F step = field.inv(field.pow(alpha, static_cast<U>(m)));
    F giant = beta;
    for (int i = 0; i <= m; ++i) {
        const auto it = baby.find(giant);
        if (it != baby.end()) return (i * m + it->second) % r;
        giant = field.mul(giant, step);
    }
    return -1;
}

// Smallest k >= 1 with p^k ≡ 1 (mod r), searched up to `cap`.
static int embedding_degree(int p, int r, int cap) {
    U power = 1;
    for (int k = 1; k <= cap; ++k) {
        power = (power * static_cast<U>(p)) % static_cast<U>(r);
        if (power == 1) return k;
    }
    return 0;
}

struct Arm {
    U fp_mul = 0, fp_reduce = 0, group_add = 0;
    void take() {
        fp_mul = counters.fp_mul;
        fp_reduce = counters.fp_reduce;
        group_add = counters.group_add;
    }
};

static void torus_control(const Curve& curve, const Point& G, const Point& B,
                          const Point& target, int r) {
    const Field& f = curve.f;
    const Point O, T{f.of(0),f.of(0),false};
    const std::array<Point,2> sources{G,B};
    const std::array<Point,2> offsets{T,curve.add(T,G)};
    const U d = U(f.p)*f.p+1;
    const U reduction = (f.q-1)/r;
    for (std::size_t arm = 0; arm < sources.size(); ++arm) {
        std::array<Point,4> conjugates{sources[arm]};
        for (std::size_t i = 1; i < conjugates.size(); ++i)
            conjugates[i] = curve.fr(conjugates[i-1]);
        const Point difference = curve.add(conjugates[3],curve.neg(conjugates[1]));
        const Point negative_norm = curve.add(conjugates[0],curve.neg(conjugates[2]));
        const Point divisor_class = curve.add(curve.mul(difference,f.p%r),negative_norm);
        assert(divisor_class == (arm == 0 ? O : curve.mul(B,4)));
        const F comparison = tate(curve,divisor_class,target,r);
        assert((comparison == f.of(1)) == (arm == 0));

        auto readout = [&](const Point& at) {
            std::array<F,4> values;
            for (std::size_t i = 0; i < values.size(); ++i) {
                values[i] = miller(curve,conjugates[i],r,at);
                assert(values[i] != f.of(0));
                if (i != 0) assert(values[i] == f.pow(values[i-1],f.p));
            }
            const F u0 = f.mul(values[2],f.inv(values[0]));
            const F u1 = f.mul(values[3],f.inv(values[1]));
            assert(f.pow(u0,d) == f.of(1));
            const F v = f.mul(f.pow(u1,f.p),f.inv(u0));
            assert(v == f.inv(f.pow(u0,2)));
            const F label = f.pow(u0,d/r);
            assert(label == f.pow(values[0],reduction));
            const F reduced = f.pow(v,reduction);
            assert(reduced == f.pow(label,4));
            assert(reduced == tate(curve,divisor_class,at,r));
            return label;
        };
        for (const Point& offset : offsets) {
            const F origin = readout(offset);
            const F shifted = readout(curve.add(offset,target));
            const F ratio = f.mul(shifted,f.inv(origin));
            assert(f.pow(ratio,4) == comparison);
        }
        std::cout << f.p << ' ' << curve.a4[0] << ' ' << r << ' ' << arm
                  << ' ' << divisor_class.infinity << ' ' << 2;
        for (int coordinate : comparison) std::cout << ' ' << coordinate;
        std::cout << '\n';
    }
}

int main(int argc, char** argv) {
    const bool readout = argc == 2 && std::string_view(argv[1]) == "torus-control";
    std::mt19937_64 direct_rng(20261209), scalar_rng(20261210);
    U panel_transfer_mul = 0, panel_transfer_reduce = 0, panel_transfer_add = 0;
    U panel_base_mul = 0, panel_base_reduce = 0, panel_base_add = 0;
    int fibers = 0, tate_routes = 0, weil_routes = 0, auxiliary_attempts = 0;
    int degrees_seen = 0;

    int p, u, t, r, n;
    while (std::cin >> p >> u >> t >> r >> n) {
        const int d = p * p + 1;
        assert(t == u * u % p && n % r == 0 && d % r == 0);
        const Field f = make_field(p);
        const Curve E{f, f.of(1 + t), f.of(t)};
        const Point O;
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
        assert(n2 % r == 0);

        // 1. Independent embedding-degree check.
        const int k = embedding_degree(p, r, 16);
        assert(k == 4);
        assert((p * p) % r == r - 1 && p % r != 1 && p % r != r - 1);
        ++degrees_seen;

        // Planted target, drawn from a seed the transfer never reads back.
        const int planted = 1 + static_cast<int>(scalar_rng() % static_cast<U>(r - 1));
        const Point target = E.mul(G, planted);

        // One-time per-fiber setup of the direct sampler.
        counters.reset();
        F nonresidue{};
        do { nonresidue = f.idx(sample(direct_rng)); }
        while (f.pow(nonresidue, (f.q - 1) / 2) != f.of(-1));

        // 2. Auxiliary point of the complementary order-r line.
        Arm aux;
        Point B;
        U proposals = 0;
        int attempts = 0;
        counters.reset();
        counters.on = true;
        do {
            ++attempts;
            const Point sampled = sample_point(E, nonresidue, direct_rng, proposals);
            const Point anti = E.add(sampled, E.neg(E.fr(E.fr(sampled))));
            B = E.mul(anti, n2 / r);
        } while (B == O);
        counters.on = false;
        aux.take();
        auxiliary_attempts += attempts;
        assert(E.mul(B, r) == O);
        assert(E.fr(B) == E.mul(B, p % r));
        assert(E.fr(E.fr(B)) == E.neg(B));

        if (readout) {
            torus_control(E,G,B,target,r);
            continue;
        }

        // 3. Transfer: prefer the one-Miller-loop Tate value, fall back to Weil.
        bool use_tate = false;
        Arm alpha_arm, beta_arm, dlog_arm;
        F alpha, beta;
        counters.reset();
        counters.on = true;
        alpha = tate(E, G, B, r);
        counters.on = false;
        alpha_arm.take();
        if (alpha != f.of(1)) use_tate = true;

        if (use_tate) {
            ++tate_routes;
            counters.reset();
            counters.on = true;
            beta = tate(E, target, B, r);
            counters.on = false;
            beta_arm.take();
        } else {
            ++weil_routes;
            counters.reset();
            counters.on = true;
            alpha = weil(E, G, B, r);
            counters.on = false;
            alpha_arm.take();
            counters.reset();
            counters.on = true;
            beta = weil(E, target, B, r);
            counters.on = false;
            beta_arm.take();
        }
        assert(alpha != f.of(1));
        assert(f.pow(alpha, static_cast<U>(r)) == f.of(1));

        counters.reset();
        counters.on = true;
        const int recovered = dlog_mu(f, alpha, beta, r);
        counters.on = false;
        dlog_arm.take();

        assert(recovered == planted);
        assert(E.mul(G, recovered) == target);

        const U transfer_mul = aux.fp_mul + alpha_arm.fp_mul + beta_arm.fp_mul + dlog_arm.fp_mul;
        const U transfer_reduce =
            aux.fp_reduce + alpha_arm.fp_reduce + beta_arm.fp_reduce + dlog_arm.fp_reduce;
        const U transfer_add = aux.group_add + alpha_arm.group_add + beta_arm.group_add;

        // 4. Matched baseline on the same subgroup and the same target.
        const Fp fp{p};
        const FpCurve C{fp, (1 + t) % p, t % p};
        const FpPoint Gp{G.x[0], G.y[0], false};
        const FpPoint Tp{target.x[0], target.y[0], false};
        // The F_p law must agree with the shared F_(p^4) law on rational points.
        assert(C.mul(Gp, r).inf);
        assert(C.mul(Gp, planted) == Tp);
        Arm base;
        counters.reset();
        counters.on = true;
        const int base_recovered = bsgs_fp(C, Gp, Tp, r);
        counters.on = false;
        base.take();
        assert(base_recovered == planted);

        std::cout << p << ' ' << t << ' ' << r << ' ' << n
                  << ' ' << k << ' ' << (use_tate ? 1 : 0) << ' ' << attempts
                  << ' ' << aux.fp_mul << ' ' << alpha_arm.fp_mul
                  << ' ' << beta_arm.fp_mul << ' ' << dlog_arm.fp_mul
                  << ' ' << transfer_mul << ' ' << transfer_reduce << ' ' << transfer_add
                  << ' ' << base.fp_mul << ' ' << base.fp_reduce << ' ' << base.group_add
                  << '\n';

        panel_transfer_mul += transfer_mul;
        panel_transfer_reduce += transfer_reduce;
        panel_transfer_add += transfer_add;
        panel_base_mul += base.fp_mul;
        panel_base_reduce += base.fp_reduce;
        panel_base_add += base.group_add;
        ++fibers;
    }

    if (readout) return 0;
    std::cerr << fibers << " fibers, embedding degree 4 on all " << degrees_seen
              << "; Tate route " << tate_routes << ", Weil route " << weil_routes
              << "; auxiliary attempts " << auxiliary_attempts << '\n'
              << "F_p multiplications transfer/baseline " << panel_transfer_mul << '/'
              << panel_base_mul << "; reductions " << panel_transfer_reduce << '/'
              << panel_base_reduce << "; group additions " << panel_transfer_add << '/'
              << panel_base_add << '\n';
    if (panel_base_mul) {
        const double base = static_cast<double>(panel_base_mul);
        const double red = static_cast<double>(panel_base_reduce);
        std::cerr << "transfer/baseline on multiplications alone "
                  << static_cast<double>(panel_transfer_mul) / base << '\n'
                  << "with reductions priced at 0.1 multiplication "
                  << (static_cast<double>(panel_transfer_mul) +
                      0.1 * static_cast<double>(panel_transfer_reduce)) /
                         (base + 0.1 * red)
                  << '\n'
                  << "with reductions priced at 1 multiplication "
                  << (static_cast<double>(panel_transfer_mul) +
                      static_cast<double>(panel_transfer_reduce)) /
                         (base + red)
                  << '\n';
    }
    return 0;
}
