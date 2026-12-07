#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using u64 = std::uint64_t;
using u128 = __uint128_t;

constexpr u64 MASTER_SEED = 0x6a09e667f3bcc909ULL;

struct Point {
    bool inf = true;
    u64 x = 0;
    u64 y = 0;
    static Point infinity() { return {}; }
    static Point affine(u64 x, u64 y) { return {false, x, y}; }
    bool operator==(const Point& o) const {
        return inf == o.inf && (inf || (x == o.x && y == o.y));
    }
};

struct PointHash {
    std::size_t operator()(const Point& p) const {
        if (p.inf) return 0x9e3779b97f4a7c15ULL;
        u64 z = p.x + 0x9e3779b97f4a7c15ULL + (p.y << 6) + (p.y >> 2);
        z ^= z >> 30;
        z *= 0xbf58476d1ce4e5b9ULL;
        z ^= z >> 27;
        return static_cast<std::size_t>(z ^ (z >> 31));
    }
};

struct Field {
    u64 p;
    mutable u64 muls = 0;
    mutable u64 invs = 0;

    u64 add(u64 a, u64 b) const { return static_cast<u64>((u128(a) + b) % p); }
    u64 sub(u64 a, u64 b) const { return a >= b ? a - b : p - (b - a); }
    u64 mul(u64 a, u64 b) const {
        ++muls;
        return static_cast<u64>((u128(a) * b) % p);
    }
    u64 pow(u64 a, u64 e) const {
        u64 out = 1;
        while (e) {
            if (e & 1) out = mul(out, a);
            e >>= 1;
            if (e) a = mul(a, a);
        }
        return out;
    }
    u64 inv(u64 a) const {
        assert(a != 0);
        ++invs;
        return pow(a, p - 2);
    }
    u64 legendre(u64 a) const { return a == 0 ? 0 : pow(a, (p - 1) / 2); }
    std::optional<u64> sqrt(u64 n) const {
        if (n == 0) return 0;
        if (legendre(n) != 1) return std::nullopt;
        if (p % 4 == 3) return pow(n, (p + 1) / 4);
        u64 q = p - 1;
        unsigned s = 0;
        while ((q & 1) == 0) { q >>= 1; ++s; }
        u64 z = 2;
        while (legendre(z) != p - 1) ++z;
        u64 c = pow(z, q);
        u64 x = pow(n, (q + 1) / 2);
        u64 t = pow(n, q);
        unsigned m = s;
        while (t != 1) {
            unsigned i = 1;
            u64 t2i = mul(t, t);
            while (i < m && t2i != 1) { t2i = mul(t2i, t2i); ++i; }
            assert(i < m);
            u64 b = pow(c, u64(1) << (m - i - 1));
            x = mul(x, b);
            u64 b2 = mul(b, b);
            t = mul(t, b2);
            c = b2;
            m = i;
        }
        return x;
    }
};

struct Curve {
    const Field& f;
    u64 a;
    u64 b;
    mutable u64 point_adds = 0;

    u64 rhs(u64 x) const {
        u64 x2 = f.mul(x, x);
        return f.add(f.add(f.mul(x2, x), f.mul(a, x)), b);
    }
    Point neg(const Point& p) const {
        if (p.inf) return p;
        return Point::affine(p.x, p.y == 0 ? 0 : f.p - p.y);
    }
    Point add(const Point& p, const Point& q) const {
        ++point_adds;
        if (p.inf) return q;
        if (q.inf) return p;
        if (p.x == q.x && f.add(p.y, q.y) == 0) return Point::infinity();
        u64 lambda;
        if (p == q) {
            u64 num = f.add(f.mul(3, f.mul(p.x, p.x)), a);
            lambda = f.mul(num, f.inv(f.mul(2, p.y)));
        } else {
            lambda = f.mul(f.sub(q.y, p.y), f.inv(f.sub(q.x, p.x)));
        }
        u64 x3 = f.sub(f.sub(f.mul(lambda, lambda), p.x), q.x);
        u64 y3 = f.sub(f.mul(lambda, f.sub(p.x, x3)), p.y);
        return Point::affine(x3, y3);
    }
    Point sum(const std::vector<Point>& points) const {
        Point out = Point::infinity();
        for (const auto& p : points) out = add(out, p);
        return out;
    }
    Point sum4(const std::array<Point, 4>& points) const {
        Point out = Point::infinity();
        for (const auto& p : points) out = add(out, p);
        return out;
    }
    std::optional<Point> canonical_point(u64 x) const {
        auto root = f.sqrt(rhs(x));
        if (!root) return std::nullopt;
        u64 other = *root == 0 ? 0 : f.p - *root;
        return Point::affine(x, std::min(*root, other));
    }
};

struct SplitMix64 {
    u64 state;
    explicit SplitMix64(u64 seed) : state(seed) {}
    u64 next() {
        state += 0x9e3779b97f4a7c15ULL;
        u64 z = state;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
};

template <class T>
void shuffle_vec(std::vector<T>& v, SplitMix64& rng) {
    for (std::size_t i = v.size(); i > 1; --i) {
        std::size_t j = rng.next() % i;
        std::swap(v[i - 1], v[j]);
    }
}

std::vector<u64> prime_factors(u64 n) {
    std::vector<u64> out;
    for (u64 q = 2; q * q <= n; q += q == 2 ? 1 : 2) {
        if (n % q == 0) {
            out.push_back(q);
            while (n % q == 0) n /= q;
        }
    }
    if (n > 1) out.push_back(n);
    return out;
}

u64 primitive_root(const Field& f) {
    auto factors = prime_factors(f.p - 1);
    for (u64 g = 2; g < f.p; ++g) {
        bool ok = true;
        for (u64 q : factors) if (f.pow(g, (f.p - 1) / q) == 1) ok = false;
        if (ok) return g;
    }
    assert(false);
    return 0;
}

std::size_t matrix_rank(const Field& f, const std::vector<u64>& input,
                        std::size_t n, bool reverse) {
    auto a = input;
    std::size_t rank = 0;
    for (std::size_t step = 0; step < n; ++step) {
        std::size_t col = reverse ? n - 1 - step : step;
        std::optional<std::size_t> pivot;
        if (reverse) {
            for (std::size_t r = n; r-- > rank;) if (a[r * n + col]) { pivot = r; break; }
        } else {
            for (std::size_t r = rank; r < n; ++r) if (a[r * n + col]) { pivot = r; break; }
        }
        if (!pivot) continue;
        if (*pivot != rank) {
            for (std::size_t c = 0; c < n; ++c)
                std::swap(a[rank * n + c], a[*pivot * n + c]);
        }
        u64 scale = f.inv(a[rank * n + col]);
        for (std::size_t c = 0; c < n; ++c) a[rank * n + c] = f.mul(a[rank * n + c], scale);
        for (std::size_t r = rank + 1; r < n; ++r) {
            u64 coeff = a[r * n + col];
            if (!coeff) continue;
            for (std::size_t c = 0; c < n; ++c)
                a[r * n + c] = f.sub(a[r * n + c], f.mul(coeff, a[rank * n + c]));
        }
        if (++rank == n) break;
    }
    return rank;
}

std::vector<u64> displacement(const Field& f, const std::vector<u64>& m,
                              std::size_t n, bool hankel) {
    std::vector<u64> out(n * n);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) {
        std::size_t ii = (i + n - 1) % n;
        std::size_t jj = hankel ? (j + 1) % n : (j + n - 1) % n;
        out[i * n + j] = f.sub(m[i * n + j], m[ii * n + jj]);
    }
    return out;
}

void ntt(const Field& f, std::vector<u64>& a, u64 root, bool inverse) {
    std::size_t n = a.size();
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    u64 base = inverse ? f.inv(root) : root;
    for (std::size_t len = 2; len <= n; len <<= 1) {
        u64 wlen = f.pow(base, n / len);
        for (std::size_t start = 0; start < n; start += len) {
            u64 w = 1;
            for (std::size_t k = 0; k < len / 2; ++k) {
                u64 u = a[start + k];
                u64 v = f.mul(a[start + k + len / 2], w);
                a[start + k] = f.add(u, v);
                a[start + k + len / 2] = f.sub(u, v);
                w = f.mul(w, wlen);
            }
        }
    }
    if (inverse) {
        u64 scale = f.inv(n);
        for (auto& x : a) x = f.mul(x, scale);
    }
}

std::vector<u64> ntt2(const Field& f, const std::vector<u64>& input,
                      std::size_t n, u64 root, bool inverse) {
    auto out = input;
    std::vector<u64> row(n), col(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::copy_n(out.begin() + i * n, n, row.begin());
        ntt(f, row, root, inverse);
        std::copy(row.begin(), row.end(), out.begin() + i * n);
    }
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) col[i] = out[i * n + j];
        ntt(f, col, root, inverse);
        for (std::size_t i = 0; i < n; ++i) out[i * n + j] = col[i];
    }
    return out;
}

struct Metrics {
    std::size_t rank, disp_h, disp_t, fourier_support;
    bool roundtrip, rank_repeat;
};

Metrics metrics(const Field& f, const std::vector<u64>& m, std::size_t n, u64 root) {
    std::size_t rank = matrix_rank(f, m, n, false);
    std::size_t rank2 = matrix_rank(f, m, n, true);
    auto dh = displacement(f, m, n, true);
    auto dt = displacement(f, m, n, false);
    std::size_t rh = matrix_rank(f, dh, n, false);
    std::size_t rh2 = matrix_rank(f, dh, n, true);
    std::size_t rt = matrix_rank(f, dt, n, false);
    std::size_t rt2 = matrix_rank(f, dt, n, true);
    auto freq = ntt2(f, m, n, root, false);
    std::size_t support = std::count_if(freq.begin(), freq.end(), [](u64 x) { return x != 0; });
    auto recovered = ntt2(f, freq, n, root, true);
    return {rank, rh, rt, support, recovered == m, rank == rank2 && rh == rh2 && rt == rt2};
}

std::vector<u64> shuffled_control(const std::vector<u64>& m, u64 seed) {
    auto out = m;
    SplitMix64 rng(seed);
    shuffle_vec(out, rng);
    return out;
}

std::vector<u64> hankel_control(const std::vector<u64>& m, std::size_t n, u64 seed) {
    std::size_t zeros = std::count(m.begin(), m.end(), u64(0));
    std::size_t kzero = std::min(n, (zeros * n + n * n / 2) / (n * n));
    std::vector<u64> nonzero;
    for (u64 x : m) if (x) nonzero.push_back(x);
    std::vector<u64> h(n);
    for (std::size_t i = 0; i < n; ++i)
        h[i] = i < kzero || nonzero.empty() ? 0 : nonzero[(i - kzero) % nonzero.size()];
    SplitMix64 rng(seed);
    shuffle_vec(h, rng);
    std::vector<u64> out(n * n);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j)
        out[i * n + j] = h[(i + j) % n];
    return out;
}

Point signed_point(const Curve& curve, const Point& p, int sign) {
    return sign == 1 ? p : curve.neg(p);
}

struct FactorBase {
    u64 g, zeta, proposals;
    std::vector<std::optional<Point>> roots;
    std::vector<Point> signed_points;
};

FactorBase build_factor_base(const Curve& curve, u64 primitive, std::size_t d, u64 seed) {
    u64 zeta = curve.f.pow(primitive, (curve.f.p - 1) / d);
    assert(curve.f.pow(zeta, d) == 1);
    if (d > 1) assert(curve.f.pow(zeta, d / 2) != 1);
    std::size_t need = (d + 2) / 3;
    SplitMix64 rng(seed);
    for (u64 proposal = 1;; ++proposal) {
        u64 g = rng.next() % (curve.f.p - 1) + 1;
        std::vector<std::optional<Point>> roots;
        u64 x = g;
        for (std::size_t i = 0; i < d; ++i) {
            roots.push_back(curve.canonical_point(x));
            x = curve.f.mul(x, zeta);
        }
        std::size_t lifts = std::count_if(roots.begin(), roots.end(), [](const auto& p) { return bool(p); });
        if (lifts < need) continue;
        std::vector<Point> points;
        for (const auto& p : roots) if (p) {
            points.push_back(*p);
            Point q = curve.neg(*p);
            if (!(q == *p)) points.push_back(q);
        }
        return {g, zeta, proposal, std::move(roots), std::move(points)};
    }
}

using PairMap = std::unordered_map<Point, std::pair<Point, Point>, PointHash>;
struct PairSupport { PairMap points; std::vector<u64> xs; bool has_inf = false; };

PairSupport build_pair_support(const Curve& curve, const std::vector<Point>& base) {
    PairSupport out;
    std::unordered_set<u64> xs;
    for (const auto& p : base) for (const auto& q : base) {
        Point s = curve.add(p, q);
        out.points.emplace(s, std::make_pair(p, q));
        if (s.inf) out.has_inf = true; else xs.insert(s.x);
    }
    out.xs.assign(xs.begin(), xs.end());
    std::sort(out.xs.begin(), out.xs.end());
    return out;
}

Point hash_to_curve(const Curve& curve, u64 seed) {
    SplitMix64 rng(seed);
    u64 x = rng.next() % curve.f.p;
    for (;;) {
        if (auto p = curve.canonical_point(x)) return *p;
        if (++x == curve.f.p) x = 0;
    }
}

std::pair<Point, std::array<Point, 4>> planted_target(const Curve& curve,
                                                       const std::vector<Point>& base,
                                                       u64 seed) {
    assert(base.size() >= 4);
    std::vector<std::size_t> order(base.size());
    std::iota(order.begin(), order.end(), 0);
    SplitMix64 rng(seed);
    shuffle_vec(order, rng);
    for (std::size_t shift = 0; shift < base.size(); ++shift) {
        std::array<Point, 4> chosen = {
            base[order[shift % base.size()]], base[order[(shift + 1) % base.size()]],
            base[order[(shift + 2) % base.size()]], base[order[(shift + 3) % base.size()]],
        };
        std::unordered_set<Point, PointHash> distinct(chosen.begin(), chosen.end());
        Point target = curve.sum4(chosen);
        if (distinct.size() == 4 && !target.inf) return {target, chosen};
    }
    assert(false);
    return {};
}

struct MatrixResult {
    std::vector<u64> matrix;
    std::size_t zeros = 0, baseline_hits = 0, mismatches = 0, replay_failures = 0;
    std::vector<std::array<Point, 4>> witnesses;
    u64 polynomial_factors = 0, table_probes = 0;
};

MatrixResult build_matrix(const Curve& curve, const FactorBase& fb, const PairSupport& pairs,
                          const Point& target, int sign1, int sign2) {
    std::size_t n = fb.roots.size();
    MatrixResult out;
    out.matrix.assign(n * n, 1);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) {
        if (!fb.roots[i] || !fb.roots[j]) continue;
        Point pi = signed_point(curve, *fb.roots[i], sign1);
        Point pj = signed_point(curve, *fb.roots[j], sign2);
        Point residual = curve.add(target, curve.neg(curve.add(pi, pj)));
        ++out.table_probes;
        auto hit_it = pairs.points.find(residual);
        bool hit = hit_it != pairs.points.end();
        if (hit) ++out.baseline_hits;
        u64 value = 1;
        if (residual.inf) value = pairs.has_inf ? 0 : 1;
        else {
            for (u64 root : pairs.xs) {
                value = curve.f.mul(value, curve.f.sub(residual.x, root));
                ++out.polynomial_factors;
            }
        }
        out.matrix[i * n + j] = value;
        bool zero = value == 0;
        if (zero) ++out.zeros;
        if (zero != hit) ++out.mismatches;
        if (zero) {
            if (hit) {
                std::array<Point, 4> witness = {pi, pj, hit_it->second.first, hit_it->second.second};
                if (!(curve.sum4(witness) == target)) ++out.replay_failures;
                out.witnesses.push_back(witness);
            } else ++out.replay_failures;
        }
    }
    return out;
}

std::string point_json(const Point& p) {
    if (p.inf) return "null";
    return "[" + std::to_string(p.x) + "," + std::to_string(p.y) + "]";
}

std::string metrics_json(const Metrics& m) {
    std::ostringstream s;
    s << "\"rank\":" << m.rank << ",\"disp_h\":" << m.disp_h
      << ",\"disp_t\":" << m.disp_t << ",\"fourier_support\":" << m.fourier_support
      << ",\"roundtrip\":" << (m.roundtrip ? "true" : "false")
      << ",\"rank_repeat\":" << (m.rank_repeat ? "true" : "false");
    return s.str();
}

int main() {
    struct Panel { const char* id; u64 p, a, b; };
    const std::array<Panel, 3> panels = {{{"F0", 65537, 5, 7}, {"F1", 786433, 11, 19},
                                          {"F2", 2013265921, 2, 7}}};
    const std::array<std::size_t, 4> ds = {8, 16, 32, 64};
    for (const auto& panel : panels) {
        Field f{panel.p};
        Curve curve{f, panel.a, panel.b};
        u64 disc = f.add(f.mul(4, f.mul(panel.a, f.mul(panel.a, panel.a))),
                         f.mul(27, f.mul(panel.b, panel.b)));
        assert(disc != 0);
        u64 primitive = primitive_root(f);
        for (std::size_t d : ds) {
            assert((panel.p - 1) % d == 0);
            u64 seed = MASTER_SEED ^ std::rotl(panel.p, 7) ^ std::rotl(u64(d), 29);
            u64 sm0 = f.muls, si0 = f.invs, sa0 = curve.point_adds;
            FactorBase fb = build_factor_base(curve, primitive, d, seed);
            PairSupport pairs = build_pair_support(curve, fb.signed_points);
            u64 setup_muls = f.muls - sm0, setup_invs = f.invs - si0, setup_adds = curve.point_adds - sa0;
            Point fresh = hash_to_curve(curve, seed ^ 0x46524553485f5447ULL);
            auto [planted, planted_source] = planted_target(curve, fb.signed_points,
                                                            seed ^ 0x504c414e54454454ULL);
            const std::array<std::pair<const char*, Point>, 2> targets = {{{"fresh", fresh},
                                                                           {"planted", planted}}};
            for (const auto& [target_name, target] : targets) for (int sign1 : {1, -1}) for (int sign2 : {1, -1}) {
                u64 cm0 = f.muls, ci0 = f.invs, ca0 = curve.point_adds;
                MatrixResult result = build_matrix(curve, fb, pairs, target, sign1, sign2);
                u64 construct_muls = f.muls - cm0, construct_invs = f.invs - ci0;
                u64 construct_adds = curve.point_adds - ca0;
                Metrics geo = metrics(f, result.matrix, d, fb.zeta);
                u64 control_seed = seed ^ (u64(target_name[0]) << 11)
                                   ^ (u64(std::int64_t(sign1)) << 1)
                                   ^ (u64(std::int64_t(sign2)) << 9);
                auto shuffled = shuffled_control(result.matrix, control_seed);
                Metrics shuffled_metrics = metrics(f, shuffled, d, fb.zeta);
                auto hankel = hankel_control(result.matrix, d, control_seed ^ 0x48414e4b454cULL);
                Metrics hankel_metrics = metrics(f, hankel, d, fb.zeta);
                assert(hankel_metrics.disp_h == 0);
                std::ostringstream witnesses;
                witnesses << '[';
                for (std::size_t w = 0; w < result.witnesses.size(); ++w) {
                    if (w) witnesses << ',';
                    witnesses << '[';
                    for (std::size_t k = 0; k < 4; ++k) {
                        if (k) witnesses << ',';
                        witnesses << point_json(result.witnesses[w][k]);
                    }
                    witnesses << ']';
                }
                witnesses << ']';
                assert(!target.inf);
                std::cout << "{\"type\":\"matrix\",\"field\":\"" << panel.id
                          << "\",\"p\":" << panel.p << ",\"a\":" << panel.a << ",\"b\":" << panel.b
                          << ",\"d\":" << d << ",\"target\":\"" << target_name
                          << "\",\"target_x\":" << target.x << ",\"target_y\":" << target.y
                          << ",\"sign1\":" << sign1 << ",\"sign2\":" << sign2
                          << ",\"control\":\"geometry\"," << metrics_json(geo)
                          << ",\"zeros\":" << result.zeros << ",\"baseline_hits\":" << result.baseline_hits
                          << ",\"mismatches\":" << result.mismatches
                          << ",\"replay_failures\":" << result.replay_failures
                          << ",\"witness_count\":" << result.witnesses.size()
                          << ",\"polynomial_factors\":" << result.polynomial_factors
                          << ",\"table_probes\":" << result.table_probes
                          << ",\"construct_muls\":" << construct_muls
                          << ",\"construct_invs\":" << construct_invs
                          << ",\"construct_adds\":" << construct_adds
                          << ",\"witnesses\":" << witnesses.str() << "}\n";
                for (const auto& [name, met] : std::array<std::pair<const char*, Metrics>, 2>{
                         {{"shuffled", shuffled_metrics}, {"hankel", hankel_metrics}}}) {
                    std::cout << "{\"type\":\"matrix\",\"field\":\"" << panel.id
                              << "\",\"p\":" << panel.p << ",\"a\":" << panel.a << ",\"b\":" << panel.b
                              << ",\"d\":" << d << ",\"target\":\"" << target_name
                              << "\",\"target_x\":" << target.x << ",\"target_y\":" << target.y
                              << ",\"sign1\":" << sign1 << ",\"sign2\":" << sign2
                              << ",\"control\":\"" << name << "\"," << metrics_json(met) << "}\n";
                }
            }
            std::ostringstream roots;
            roots << '[';
            std::size_t lift_count = 0;
            for (std::size_t i = 0; i < fb.roots.size(); ++i) {
                if (i) roots << ',';
                if (fb.roots[i]) { roots << point_json(*fb.roots[i]); ++lift_count; }
                else roots << "null";
            }
            roots << ']';
            std::ostringstream planted_json;
            planted_json << '[';
            for (std::size_t i = 0; i < 4; ++i) {
                if (i) planted_json << ',';
                planted_json << point_json(planted_source[i]);
            }
            planted_json << ']';
            std::cout << "{\"type\":\"meta\",\"field\":\"" << panel.id
                      << "\",\"p\":" << panel.p << ",\"a\":" << panel.a << ",\"b\":" << panel.b
                      << ",\"discriminant\":" << disc << ",\"primitive\":" << primitive
                      << ",\"d\":" << d << ",\"g\":" << fb.g << ",\"zeta\":" << fb.zeta
                      << ",\"proposals\":" << fb.proposals << ",\"lift_count\":" << lift_count
                      << ",\"factor_base_size\":" << fb.signed_points.size()
                      << ",\"pair_point_size\":" << pairs.points.size()
                      << ",\"pair_x_size\":" << pairs.xs.size()
                      << ",\"pair_inf\":" << (pairs.has_inf ? "true" : "false")
                      << ",\"setup_muls\":" << setup_muls << ",\"setup_invs\":" << setup_invs
                      << ",\"setup_adds\":" << setup_adds << ",\"roots\":" << roots.str()
                      << ",\"planted_source\":" << planted_json.str() << "}\n";
        }
    }
}
