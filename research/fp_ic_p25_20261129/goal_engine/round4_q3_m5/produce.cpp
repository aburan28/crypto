#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

constexpr std::uint64_t PRIME = 100000007ULL;
constexpr std::uint64_t INF_KEY = std::numeric_limits<std::uint64_t>::max();
constexpr std::array<int, 4> X_BOUNDS{128, 192, 288, 432};
constexpr std::array<int, 3> MODULI{32, 128, 512};
constexpr std::array<double, 5> HEIGHTS{0.25, 0.30, 0.35, 0.40, 0.45};

struct Point {
    std::uint32_t x = 0;
    std::uint32_t y = 0;
    bool inf = true;

    bool operator==(const Point& other) const {
        return inf == other.inf && (inf || (x == other.x && y == other.y));
    }
};

struct Curve {
    std::string name;
    std::uint64_t a;
    std::uint64_t b;
};

struct Config {
    std::array<Point, 16> random_residuals;
    std::array<Point, 16> minimal_residuals;
    std::array<std::uint64_t, 8> random_label_seeds{};
};

struct TripleRecord {
    std::uint64_t key;
    std::uint32_t packed;
    bool operator<(const TripleRecord& other) const {
        return key < other.key || (key == other.key && packed < other.packed);
    }
};

struct PairRecord {
    std::uint16_t i;
    std::uint16_t j;
    Point sum;
    std::array<std::int64_t, 4> labels;
    double height;
};

std::uint64_t mod_norm(std::int64_t value) {
    std::int64_t r = value % static_cast<std::int64_t>(PRIME);
    if (r < 0) r += static_cast<std::int64_t>(PRIME);
    return static_cast<std::uint64_t>(r);
}

std::uint64_t mul_mod(std::uint64_t a, std::uint64_t b) {
    return (a * b) % PRIME;
}

std::uint64_t pow_mod(std::uint64_t a, std::uint64_t e) {
    std::uint64_t out = 1;
    while (e) {
        if (e & 1) out = mul_mod(out, a);
        a = mul_mod(a, a);
        e >>= 1;
    }
    return out;
}

std::uint64_t inv_mod(std::uint64_t a) {
    std::int64_t t = 0, new_t = 1;
    std::int64_t r = static_cast<std::int64_t>(PRIME);
    std::int64_t new_r = static_cast<std::int64_t>(a);
    while (new_r != 0) {
        std::int64_t q = r / new_r;
        std::tie(t, new_t) = std::make_tuple(new_t, t - q * new_t);
        std::tie(r, new_r) = std::make_tuple(new_r, r - q * new_r);
    }
    if (r != 1) throw std::runtime_error("inverse of zero");
    if (t < 0) t += static_cast<std::int64_t>(PRIME);
    return static_cast<std::uint64_t>(t);
}

Point negate(Point p) {
    if (!p.inf && p.y != 0) p.y = static_cast<std::uint32_t>(PRIME - p.y);
    return p;
}

Point add(Point p, Point q, const Curve& curve) {
    if (p.inf) return q;
    if (q.inf) return p;
    if (p.x == q.x && (static_cast<std::uint64_t>(p.y) + q.y) % PRIME == 0) return {};
    std::uint64_t slope;
    if (p.x == q.x) {
        std::uint64_t num = (3 * mul_mod(p.x, p.x) + curve.a) % PRIME;
        std::uint64_t den = (2 * static_cast<std::uint64_t>(p.y)) % PRIME;
        slope = mul_mod(num, inv_mod(den));
    } else {
        std::uint64_t num = (static_cast<std::uint64_t>(q.y) + PRIME - p.y) % PRIME;
        std::uint64_t den = (static_cast<std::uint64_t>(q.x) + PRIME - p.x) % PRIME;
        slope = mul_mod(num, inv_mod(den));
    }
    std::uint64_t x3 = (mul_mod(slope, slope) + 2 * PRIME - p.x - q.x) % PRIME;
    std::uint64_t y3 = (mul_mod(slope, (static_cast<std::uint64_t>(p.x) + PRIME - x3) % PRIME)
                        + PRIME - p.y) % PRIME;
    return {static_cast<std::uint32_t>(x3), static_cast<std::uint32_t>(y3), false};
}

bool on_curve(Point p, const Curve& curve) {
    if (p.inf) return true;
    std::uint64_t lhs = mul_mod(p.y, p.y);
    std::uint64_t rhs = (mul_mod(mul_mod(p.x, p.x), p.x) + mul_mod(curve.a, p.x) + curve.b) % PRIME;
    return lhs == rhs;
}

std::uint64_t point_key(Point p) {
    if (p.inf) return INF_KEY;
    return (static_cast<std::uint64_t>(p.x) << 27) | p.y;
}

std::uint64_t splitmix64(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

std::pair<std::int64_t, std::int64_t> normalize_vector(std::int64_t n, std::int64_t d) {
    if (d < 0 || (d == 0 && n < 0)) {
        n = -n;
        d = -d;
    }
    return {n, d};
}

std::pair<std::int64_t, std::int64_t> shortest_vector(std::uint64_t z) {
    std::pair<std::int64_t, std::int64_t> u{static_cast<std::int64_t>(PRIME), 0};
    std::pair<std::int64_t, std::int64_t> v{static_cast<std::int64_t>(z), 1};
    auto norm2 = [](auto w) -> std::int64_t { return w.first * w.first + w.second * w.second; };
    while (true) {
        if (norm2(u) < norm2(v)) std::swap(u, v);
        std::int64_t dot = u.first * v.first + u.second * v.second;
        std::int64_t nv = norm2(v);
        std::int64_t q;
        if (dot >= 0) q = (2 * dot + nv) / (2 * nv);
        else q = -((2 * (-dot) + nv) / (2 * nv));
        if (q == 0) break;
        u.first -= q * v.first;
        u.second -= q * v.second;
    }
    auto un = normalize_vector(u.first, u.second);
    auto vn = normalize_vector(v.first, v.second);
    auto nu = norm2(un), nv = norm2(vn);
    if (nu < nv || (nu == nv && un < vn)) return un;
    return vn;
}

std::array<std::int64_t, 4> integer_labels(Point p) {
    if (p.inf) return {0, 0, 0, 0};
    auto [n, d] = shortest_vector(p.x);
    return {static_cast<std::int64_t>(p.x), n, d, n + d};
}

double point_height(Point p) {
    if (p.inf) return 1.0;
    auto [n, d] = shortest_vector(p.x);
    long double square = static_cast<long double>(n) * n + static_cast<long double>(d) * d;
    return 0.5 * std::log(square) / std::log(static_cast<long double>(PRIME));
}

std::vector<Point> factor_base(const Curve& curve, int bound) {
    std::vector<Point> points;
    for (int x = 1; x <= bound; ++x) {
        std::uint64_t rhs = (mul_mod(mul_mod(x, x), x) + mul_mod(curve.a, x) + curve.b) % PRIME;
        if (rhs == 0 || pow_mod(rhs, (PRIME - 1) / 2) != 1) continue;
        std::uint64_t y = pow_mod(rhs, (PRIME + 1) / 4);
        std::uint64_t lo = std::min(y, PRIME - y);
        std::uint64_t hi = PRIME - lo;
        points.push_back({static_cast<std::uint32_t>(x), static_cast<std::uint32_t>(lo), false});
        points.push_back({static_cast<std::uint32_t>(x), static_cast<std::uint32_t>(hi), false});
    }
    return points;
}

Config read_config(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open config");
    Config cfg;
    std::string tag;
    while (in >> tag) {
        if (tag == "RES") {
            int i;
            std::uint32_t rx, ry, mx, my;
            in >> i >> rx >> ry >> mx >> my;
            cfg.random_residuals.at(i) = {rx, ry, false};
            cfg.minimal_residuals.at(i) = {mx, my, false};
        } else if (tag == "SEED") {
            int i;
            std::uint64_t seed;
            in >> i >> seed;
            cfg.random_label_seeds.at(i) = seed;
        } else {
            throw std::runtime_error("unknown config tag");
        }
    }
    return cfg;
}

std::uint32_t pack_three(int a, int b, int c) {
    return static_cast<std::uint32_t>(a | (b << 10) | (c << 20));
}

std::array<int, 3> unpack_three(std::uint32_t x) {
    return {static_cast<int>(x & 1023U), static_cast<int>((x >> 10) & 1023U), static_cast<int>((x >> 20) & 1023U)};
}

std::uint64_t pack_five(std::array<int, 5> ids) {
    std::sort(ids.begin(), ids.end());
    std::uint64_t out = 0;
    for (int k = 0; k < 5; ++k) out |= static_cast<std::uint64_t>(ids[k]) << (10 * k);
    return out;
}

std::array<int, 5> unpack_five(std::uint64_t x) {
    std::array<int, 5> out{};
    for (int k = 0; k < 5; ++k) out[k] = static_cast<int>((x >> (10 * k)) & 1023ULL);
    return out;
}

void run_cell(std::ofstream& out, const Curve& curve, int bound,
              const std::array<Point, 16>& residuals,
              const std::array<std::uint64_t, 8>& random_seeds) {
    auto started = std::chrono::steady_clock::now();
    std::vector<Point> points = factor_base(curve, bound);
    for (Point p : points) if (!on_curve(p, curve)) throw std::runtime_error("bad factor-base point");

    std::vector<PairRecord> pairs;
    pairs.reserve(points.size() * points.size() / 2);
    for (int i = 0; i < static_cast<int>(points.size()); ++i) {
        for (int j = i + 1; j < static_cast<int>(points.size()); ++j) {
            if (points[i].x == points[j].x) continue;
            Point w = add(points[i], points[j], curve);
            pairs.push_back({static_cast<std::uint16_t>(i), static_cast<std::uint16_t>(j),
                             w, integer_labels(w), point_height(w)});
        }
    }

    std::vector<TripleRecord> triples;
    std::uint64_t upper = static_cast<std::uint64_t>(points.size()) * (points.size() - 1) * (points.size() - 2) / 6;
    triples.reserve(static_cast<std::size_t>(upper));
    std::uint64_t triple_pair_adds = 0;
    for (int i = 0; i < static_cast<int>(points.size()); ++i) {
        for (int j = i + 1; j < static_cast<int>(points.size()); ++j) {
            if (points[i].x == points[j].x) continue;
            Point ij = add(points[i], points[j], curve);
            ++triple_pair_adds;
            for (int k = j + 1; k < static_cast<int>(points.size()); ++k) {
                if (points[i].x == points[k].x || points[j].x == points[k].x) continue;
                Point s = add(ij, points[k], curve);
                triples.push_back({point_key(s), pack_three(i, j, k)});
            }
        }
    }
    std::sort(triples.begin(), triples.end());

    out << "CELL\t" << curve.name << '\t' << bound << '\t' << points.size() << '\t'
        << pairs.size() << '\t' << triples.size() << '\t'
        << triple_pair_adds + triples.size() << '\t'
        << triples.capacity() * sizeof(TripleRecord) << '\n';

    std::array<std::uint64_t, 5> below{};
    for (const auto& pair : pairs) {
        for (int h = 0; h < 5; ++h) if (pair.height <= HEIGHTS[h]) ++below[h];
    }
    out << "HEIGHT\t" << curve.name << '\t' << bound << '\t' << pairs.size();
    for (auto v : below) out << '\t' << v;
    out << '\n';

    static const std::array<std::string, 12> label_names{
        "x", "num", "den", "num_plus_den", "random0", "random1", "random2", "random3",
        "random4", "random5", "random6", "random7"};

    for (int rid = 0; rid < 16; ++rid) {
        Point residual = residuals[rid];
        if (!on_curve(residual, curve)) throw std::runtime_error("bad residual");
        std::array<std::array<std::vector<std::uint64_t>, 3>, 12> hist;
        for (int l = 0; l < 12; ++l) for (int mi = 0; mi < 3; ++mi) hist[l][mi].assign(MODULI[mi], 0);

        auto residual_integer = integer_labels(residual);
        std::uint64_t residual_key = point_key(residual);
        std::vector<std::uint64_t> relation_keys;
        relation_keys.reserve(4096);
        std::uint64_t candidate_matches = 0, overlap_rejects = 0, replay_rejects = 0;

        for (const auto& pair : pairs) {
            Point target = add(residual, negate(pair.sum), curve);
            auto target_integer = integer_labels(target);
            std::uint64_t target_key = point_key(target);
            for (int mi = 0; mi < 3; ++mi) {
                int m = MODULI[mi];
                for (int l = 0; l < 4; ++l) {
                    std::int64_t d = pair.labels[l] + target_integer[l] - residual_integer[l];
                    int bin = static_cast<int>(d % m);
                    if (bin < 0) bin += m;
                    ++hist[l][mi][bin];
                }
                for (int s = 0; s < 8; ++s) {
                    std::uint64_t hw = splitmix64(point_key(pair.sum) ^ random_seeds[s]) % m;
                    std::uint64_t ht = splitmix64(target_key ^ random_seeds[s]) % m;
                    std::uint64_t hr = splitmix64(residual_key ^ random_seeds[s]) % m;
                    int bin = static_cast<int>((hw + ht + m - hr) % m);
                    ++hist[4 + s][mi][bin];
                }
            }

            auto lo = std::lower_bound(triples.begin(), triples.end(), TripleRecord{target_key, 0});
            auto hi = std::upper_bound(triples.begin(), triples.end(),
                                       TripleRecord{target_key, std::numeric_limits<std::uint32_t>::max()});
            for (auto it = lo; it != hi; ++it) {
                ++candidate_matches;
                auto ids3 = unpack_three(it->packed);
                std::array<int, 5> ids{static_cast<int>(pair.i), static_cast<int>(pair.j),
                                       ids3[0], ids3[1], ids3[2]};
                bool overlap = false;
                for (int a = 0; a < 5; ++a) for (int b = a + 1; b < 5; ++b) {
                    if (points[ids[a]].x == points[ids[b]].x) overlap = true;
                }
                if (overlap) {
                    ++overlap_rejects;
                    continue;
                }
                Point replay{};
                for (int id : ids) replay = add(replay, points[id], curve);
                if (!(replay == residual)) {
                    ++replay_rejects;
                    continue;
                }
                relation_keys.push_back(pack_five(ids));
            }
        }

        std::sort(relation_keys.begin(), relation_keys.end());
        relation_keys.erase(std::unique(relation_keys.begin(), relation_keys.end()), relation_keys.end());
        out << "QUERY\t" << curve.name << '\t' << bound << '\t' << rid << '\t'
            << pairs.size() << '\t' << candidate_matches << '\t' << overlap_rejects << '\t'
            << replay_rejects << '\t' << relation_keys.size() << '\n';
        for (int l = 0; l < 12; ++l) for (int mi = 0; mi < 3; ++mi) {
            out << "HIST\t" << curve.name << '\t' << bound << '\t' << rid << '\t'
                << label_names[l] << '\t' << MODULI[mi] << '\t';
            for (int b = 0; b < MODULI[mi]; ++b) {
                if (b) out << ',';
                out << hist[l][mi][b];
            }
            out << '\n';
        }
        for (auto packed : relation_keys) {
            auto ids = unpack_five(packed);
            out << "REL\t" << curve.name << '\t' << bound << '\t' << rid;
            for (int id : ids) out << '\t' << id;
            out << '\n';
        }
    }
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::cerr << std::setprecision(9) << "cell " << curve.name << ' ' << bound
              << " seconds " << seconds << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 3) {
            std::cerr << "usage: produce CONFIG OUT\n";
            return 2;
        }
        Config cfg = read_config(argv[1]);
        Curve random{"random", 58331705, 12739402};
        Curve minimal{"minimal", mod_norm(-500), mod_norm(-35622)};
        std::ofstream out(argv[2]);
        if (!out) throw std::runtime_error("cannot open output");
        out << "Q3_M5_RAW_V1\n";
        for (int i = 0; i < 16; ++i) {
            out << "RES\t" << i << '\t' << cfg.random_residuals[i].x << '\t'
                << cfg.random_residuals[i].y << '\t' << cfg.minimal_residuals[i].x << '\t'
                << cfg.minimal_residuals[i].y << '\n';
        }
        for (int i = 0; i < 8; ++i) out << "SEED\t" << i << '\t' << cfg.random_label_seeds[i] << '\n';
        for (const Curve* curve : {&random, &minimal}) {
            const auto& residuals = curve->name == "random" ? cfg.random_residuals : cfg.minimal_residuals;
            for (int bound : X_BOUNDS) run_cell(out, *curve, bound, residuals, cfg.random_label_seeds);
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "produce: " << e.what() << '\n';
        return 1;
    }
}
