#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main protocol1_embedded_main
#include "../cyclic_zero_test.cpp"
#undef main
#pragma GCC diagnostic pop

#include <bit>
#include <iomanip>

constexpr u64 NORM_MASTER_SEED = 0xbb67ae8584caa73bULL;

using Poly = std::vector<u64>; // low coefficient first

Poly poly_add(const Field& f, const Poly& x, const Poly& y) {
    Poly z(std::max(x.size(), y.size()));
    for (std::size_t i = 0; i < z.size(); ++i)
        z[i] = f.add(i < x.size() ? x[i] : 0, i < y.size() ? y[i] : 0);
    return z;
}

Poly poly_sub(const Field& f, const Poly& x, const Poly& y) {
    Poly z(std::max(x.size(), y.size()));
    for (std::size_t i = 0; i < z.size(); ++i)
        z[i] = f.sub(i < x.size() ? x[i] : 0, i < y.size() ? y[i] : 0);
    return z;
}

Poly poly_scale(const Field& f, const Poly& x, u64 c) {
    Poly z(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) z[i] = f.mul(x[i], c);
    return z;
}

Poly poly_mul(const Field& f, const Poly& x, const Poly& y) {
    Poly z(x.size() + y.size() - 1);
    for (std::size_t i = 0; i < x.size(); ++i)
        for (std::size_t j = 0; j < y.size(); ++j)
            z[i + j] = f.add(z[i + j], f.mul(x[i], y[j]));
    return z;
}

void poly_trim(Poly& x) {
    while (x.size() > 1 && x.back() == 0) x.pop_back();
}

struct Quadratic { u64 c2, c1, c0; };

Quadratic s3_pair(const Field& f, u64 curve_a, u64 curve_b, u64 s, u64 p) {
    u64 c2 = f.sub(f.mul(s, s), f.mul(4, p));
    u64 c1 = f.sub(0, f.mul(2, f.add(f.mul(s, f.add(p, curve_a)), f.mul(2, curve_b))));
    u64 c0 = f.sub(f.mul(f.sub(p, curve_a), f.sub(p, curve_a)), f.mul(4, f.mul(curve_b, s)));
    return {c2, c1, c0};
}

std::array<Poly, 3> s3_wr_coefficients(const Field& f, u64 curve_a, u64 curve_b,
                                        u64 r) {
    u64 r2 = f.mul(r, r);
    Poly g2 = {r2, f.sub(0, f.mul(2, r)), 1};
    Poly g1 = {f.sub(0, f.add(f.mul(2, f.mul(curve_a, r)), f.mul(4, curve_b))),
               f.sub(0, f.mul(2, f.add(r2, curve_a))), f.sub(0, f.mul(2, r))};
    Poly g0 = {f.sub(f.mul(curve_a, curve_a), f.mul(4, f.mul(curve_b, r))),
               f.sub(0, f.add(f.mul(2, f.mul(curve_a, r)), f.mul(4, curve_b))), r2};
    return {g2, g1, g0};
}

Poly s4_pair_target(const Field& f, u64 curve_a, u64 curve_b, u64 s, u64 p,
                    u64 r) {
    Quadratic q = s3_pair(f, curve_a, curve_b, s, p);
    auto [g2, g1, g0] = s3_wr_coefficients(f, curve_a, curve_b, r);
    if (q.c2 != 0) {
        u64 inv_lead = f.inv(q.c2);
        u64 alpha = f.mul(q.c1, inv_lead);
        u64 beta = f.mul(q.c0, inv_lead);
        Poly u = poly_sub(f, g1, poly_scale(f, g2, alpha));
        Poly v = poly_sub(f, g0, poly_scale(f, g2, beta));
        Poly h = poly_add(f,
                          poly_sub(f, poly_mul(f, v, v),
                                   poly_scale(f, poly_mul(f, u, v), alpha)),
                          poly_scale(f, poly_mul(f, u, u), beta));
        h = poly_scale(f, h, f.mul(q.c2, q.c2));
        poly_trim(h);
        return h;
    }
    assert(q.c1 != 0);
    u64 root = f.mul(f.sub(0, q.c0), f.inv(q.c1));
    Poly value = poly_add(f, poly_add(f, poly_scale(f, g2, f.mul(root, root)),
                                      poly_scale(f, g1, root)), g0);
    value = poly_scale(f, value, f.mul(q.c1, q.c1));
    poly_trim(value);
    return value;
}

u64 phi_from_s4(const Field& f, const Quadratic& q, const Poly& h) {
    assert(q.c2 != 0);
    u64 inv_lead = f.inv(q.c2);
    u64 alpha = f.mul(q.c1, inv_lead);
    u64 beta = f.mul(q.c0, inv_lead);
    u64 u = 0, v = 0;
    for (std::size_t k = h.size(); k-- > 0;) {
        u64 next_u = f.sub(v, f.mul(alpha, u));
        u64 next_v = f.add(h[k], f.sub(0, f.mul(beta, u)));
        u = next_u;
        v = next_v;
    }
    u64 norm = f.add(f.sub(f.mul(v, v), f.mul(alpha, f.mul(u, v))),
                     f.mul(beta, f.mul(u, u)));
    return f.mul(f.pow(q.c2, h.size() - 1), norm);
}

std::pair<u64, u64> invariants(const Field& f, u64 x, u64 y) {
    return {f.add(x, y), f.mul(x, y)};
}

u64 dickson_power_two(const Field& f, u64 x, std::size_t n) {
    assert(std::has_single_bit(n));
    for (std::size_t d = 1; d < n; d <<= 1) x = f.sub(f.mul(x, x), 2);
    return x;
}

bool remainder_pair_check(const Field& f, u64 s, u64 p, std::size_t n) {
    u64 u = 1, v = 0;
    for (std::size_t d = 1; d < n; d <<= 1) {
        u64 u2 = f.mul(u, u);
        u64 next_u = f.add(f.mul(u2, s), f.mul(2, f.mul(u, v)));
        u64 next_v = f.sub(f.sub(f.mul(v, v), f.mul(u2, p)), 2);
        u = next_u;
        v = next_v;
    }
    return u == 0 && v == 0;
}

struct PairIndex { std::size_t i, j; u64 s, p; Quadratic q; };

std::vector<PairIndex> distinct_pairs(const Field& f, u64 curve_a, u64 curve_b,
                                      const std::vector<u64>& roots) {
    std::vector<PairIndex> out;
    for (std::size_t i = 0; i < roots.size(); ++i)
        for (std::size_t j = i + 1; j < roots.size(); ++j) {
            auto [s, p] = invariants(f, roots[i], roots[j]);
            Quadratic q = s3_pair(f, curve_a, curve_b, s, p);
            assert(q.c2 != 0);
            assert(remainder_pair_check(f, s, p, roots.size()));
            out.push_back({i, j, s, p, q});
        }
    return out;
}

struct Target {
    std::string name;
    Point point;
    std::array<std::size_t, 4> root_indices{};
    std::array<Point, 4> source{};
    bool planted = false;
    u64 setup_muls = 0;
    u64 setup_invs = 0;
    u64 setup_adds = 0;
};

Target planted_dickson_target(const Curve& curve, const std::vector<u64>& roots) {
    std::vector<std::optional<Point>> lifts;
    for (u64 x : roots) lifts.push_back(curve.canonical_point(x));
    for (std::size_t i = 0; i < roots.size(); ++i) if (lifts[i])
        for (std::size_t j = i + 1; j < roots.size(); ++j) if (lifts[j])
            for (std::size_t k = j + 1; k < roots.size(); ++k) if (lifts[k])
                for (std::size_t l = k + 1; l < roots.size(); ++l) if (lifts[l])
                    for (unsigned mask = 0; mask < 16; ++mask) {
                        std::array<Point, 4> source = {*lifts[i], *lifts[j], *lifts[k], *lifts[l]};
                        for (unsigned bit = 0; bit < 4; ++bit)
                            if ((mask >> bit) & 1U) source[bit] = curve.neg(source[bit]);
                        Point target = curve.sum4(source);
                        if (!target.inf) return {"planted", target, {i, j, k, l}, source, true};
                    }
    assert(false);
    return {};
}

struct NormResult {
    std::vector<u64> matrix;
    std::size_t distinct_zeros = 0;
    std::size_t diagonal_zeros = 0;
    std::size_t zero_mismatches = 0;
    u64 phi_evals = 0;
};

NormResult build_norm_matrix(const Curve& curve, const std::vector<u64>& roots,
                             const std::vector<PairIndex>& first_pairs, const Point& target) {
    const Field& f = curve.f;
    const std::size_t n = roots.size();
    NormResult out;
    out.matrix.assign(n * n, 0);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = i; j < n; ++j) {
        auto [s, p] = invariants(f, roots[i], roots[j]);
        Poly h = s4_pair_target(f, curve.a, curve.b, s, p, target.x);
        u64 product = 1;
        bool any_zero = false;
        for (const auto& pair : first_pairs) {
            u64 value = phi_from_s4(f, pair.q, h);
            product = f.mul(product, value);
            any_zero = any_zero || value == 0;
            ++out.phi_evals;
        }
        out.matrix[i * n + j] = product;
        out.matrix[j * n + i] = product;
        if (product == 0) {
            if (i == j) ++out.diagonal_zeros;
            else ++out.distinct_zeros;
        }
        if ((product == 0) != any_zero) ++out.zero_mismatches;
    }
    return out;
}

std::vector<u64> character_control(const Field& f, std::size_t n, u64 omega) {
    std::vector<u64> out(n * n);
    std::vector<u64> powers(n, 1);
    for (std::size_t i = 1; i < n; ++i) powers[i] = f.mul(powers[i - 1], omega);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) out[i * n + j] = f.mul(powers[i], powers[j]);
    return out;
}

std::string u64_array_json(const std::vector<u64>& values) {
    std::ostringstream out;
    out << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out << ',';
        out << values[i];
    }
    out << ']';
    return out.str();
}

std::string index_array_json(const std::array<std::size_t, 4>& values) {
    std::ostringstream out;
    out << '[' << values[0] << ',' << values[1] << ',' << values[2] << ',' << values[3] << ']';
    return out.str();
}

std::string point_array_json(const std::array<Point, 4>& values) {
    std::ostringstream out;
    out << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out << ',';
        out << point_json(values[i]);
    }
    out << ']';
    return out.str();
}

int main() {
    struct Panel { const char* id; u64 p; };
    const std::array<Panel, 3> panels = {{{"F0", 65537}, {"F1", 786433},
                                          {"F2", 2013265921}}};
    const std::array<std::size_t, 4> sizes = {8, 16, 32, 64};
    for (const auto& panel : panels) {
        Field f{panel.p};
        Curve curve{f, 1, 1};
        assert(f.add(f.mul(4, 1), f.mul(27, 1)) != 0);
        u64 primitive = primitive_root(f);
        for (std::size_t n : sizes) {
            u64 root_muls0 = f.muls, root_invs0 = f.invs;
            assert((f.p - 1) % (4 * n) == 0);
            u64 eta = f.pow(primitive, (f.p - 1) / (4 * n));
            assert(f.pow(eta, 4 * n) == 1 && f.pow(eta, 2 * n) == f.p - 1);
            u64 omega = f.pow(eta, 4);
            std::vector<u64> roots;
            for (std::size_t i = 0; i < n; ++i) {
                u64 z = f.pow(eta, 2 * i + 1);
                u64 x = f.add(z, f.inv(z));
                assert(dickson_power_two(f, x, n) == 0);
                roots.push_back(x);
            }
            auto sorted_roots = roots;
            std::sort(sorted_roots.begin(), sorted_roots.end());
            assert(std::adjacent_find(sorted_roots.begin(), sorted_roots.end()) == sorted_roots.end());
            auto pairs = distinct_pairs(f, curve.a, curve.b, roots);
            assert(pairs.size() == n * (n - 1) / 2);
            u64 root_setup_muls = f.muls - root_muls0;
            u64 root_setup_invs = f.invs - root_invs0;

            u64 seed = NORM_MASTER_SEED ^ panel.p ^ n;
            u64 target_muls0 = f.muls, target_invs0 = f.invs;
            u64 target_adds0 = curve.point_adds;
            Target fresh{"fresh", hash_to_curve(curve, seed)};
            fresh.setup_muls = f.muls - target_muls0;
            fresh.setup_invs = f.invs - target_invs0;
            fresh.setup_adds = curve.point_adds - target_adds0;
            target_muls0 = f.muls;
            target_invs0 = f.invs;
            target_adds0 = curve.point_adds;
            Target planted = planted_dickson_target(curve, roots);
            planted.setup_muls = f.muls - target_muls0;
            planted.setup_invs = f.invs - target_invs0;
            planted.setup_adds = curve.point_adds - target_adds0;
            const std::array<Target, 2> targets = {fresh, planted};
            for (const auto& target : targets) {
                u64 mul0 = f.muls, inv0 = f.invs;
                NormResult result = build_norm_matrix(curve, roots, pairs, target.point);
                u64 norm_muls = f.muls - mul0, norm_invs = f.invs - inv0;
                assert(result.zero_mismatches == 0);
                Metrics geometry = metrics(f, result.matrix, n, omega);
                auto shuffled_matrix = shuffled_control(result.matrix, seed ^ u64(target.name[0])
                                                         ^ 0x4e4f524d53485546ULL);
                Metrics shuffled = metrics(f, shuffled_matrix, n, omega);
                auto character_matrix = character_control(f, n, omega);
                Metrics character = metrics(f, character_matrix, n, omega);
                assert(geometry.roundtrip && geometry.rank_repeat);
                assert(shuffled.roundtrip && shuffled.rank_repeat);
                assert(character.roundtrip && character.rank_repeat);
                assert(character.rank == 1 && character.fourier_support == 1);

                bool planted_phi_zero = true, planted_replay = true;
                if (target.planted) {
                    auto [as, ap] = invariants(f, roots[target.root_indices[0]],
                                               roots[target.root_indices[1]]);
                    auto [bs, bp] = invariants(f, roots[target.root_indices[2]],
                                               roots[target.root_indices[3]]);
                    Quadratic aq = s3_pair(f, curve.a, curve.b, as, ap);
                    Poly bh = s4_pair_target(f, curve.a, curve.b, bs, bp, target.point.x);
                    planted_phi_zero = phi_from_s4(f, aq, bh) == 0;
                    planted_replay = curve.sum4(target.source) == target.point;
                    assert(planted_phi_zero && planted_replay);
                }

                std::cout << "{\"type\":\"norm\",\"field\":\"" << panel.id
                          << "\",\"p\":" << panel.p << ",\"a\":1,\"b\":1,\"n\":" << n
                          << ",\"pair_count\":" << pairs.size() << ",\"primitive\":" << primitive
                          << ",\"eta\":" << eta << ",\"omega\":" << omega
                          << ",\"seed\":" << seed << ",\"target\":\"" << target.name
                          << "\",\"target_point\":" << point_json(target.point)
                          << ",\"roots\":" << u64_array_json(roots)
                          << ",\"matrix\":" << u64_array_json(result.matrix)
                          << ",\"distinct_zeros\":" << result.distinct_zeros
                          << ",\"diagonal_zeros\":" << result.diagonal_zeros
                          << ",\"zero_mismatches\":" << result.zero_mismatches
                          << ",\"phi_evals\":" << result.phi_evals
                          << ",\"root_setup_muls\":" << root_setup_muls
                          << ",\"root_setup_invs\":" << root_setup_invs
                          << ",\"target_setup_muls\":" << target.setup_muls
                          << ",\"target_setup_invs\":" << target.setup_invs
                          << ",\"target_setup_adds\":" << target.setup_adds
                          << ",\"norm_muls\":" << norm_muls << ",\"norm_invs\":" << norm_invs
                          << ",\"geometry\":{" << metrics_json(geometry) << "}"
                          << ",\"shuffled\":{" << metrics_json(shuffled) << "}"
                          << ",\"character\":{" << metrics_json(character) << "}"
                          << ",\"planted\":" << (target.planted ? "true" : "false")
                          << ",\"planted_indices\":" << index_array_json(target.root_indices)
                          << ",\"planted_source\":" << point_array_json(target.source)
                          << ",\"planted_phi_zero\":" << (planted_phi_zero ? "true" : "false")
                          << ",\"planted_replay\":" << (planted_replay ? "true" : "false")
                          << "}\n";
            }
        }
    }
    return 0;
}
