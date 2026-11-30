#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

constexpr std::uint64_t P = 100000007ULL;
constexpr std::uint64_t INF = std::numeric_limits<std::uint64_t>::max();
constexpr std::array<int, 4> BOUNDS{128, 192, 288, 432};
constexpr std::array<int, 3> MODS{32, 128, 512};
constexpr std::array<double, 5> CUTS{0.25, 0.30, 0.35, 0.40, 0.45};
const std::array<std::string, 12> NAMES{"x", "num", "den", "num_plus_den", "random0", "random1",
                                         "random2", "random3", "random4", "random5", "random6", "random7"};

struct Pt {
    std::uint32_t x = 0, y = 0;
    bool infinity = true;
};

struct Ec {
    std::string name;
    std::uint64_t a, b;
};

struct Trec {
    std::uint64_t key;
    std::uint32_t ids;
    bool operator<(const Trec& rhs) const {
        return std::tie(key, ids) < std::tie(rhs.key, rhs.ids);
    }
};

using CellKey = std::pair<std::string, int>;
using QueryKey = std::tuple<std::string, int, int>;
using HistKey = std::tuple<std::string, int, int, std::string, int>;

struct CellExpected {
    std::uint64_t n, pairs, triples, adds, bytes;
    std::uint64_t height_total;
    std::array<std::uint64_t, 5> height_below{};
};

struct QueryExpected {
    std::uint64_t probes, matches, overlaps, replay_rejects, relations;
};

struct Raw {
    std::array<Pt, 16> random_res{};
    std::array<Pt, 16> minimal_res{};
    std::array<std::uint64_t, 8> seeds{};
    std::map<CellKey, CellExpected> cells;
    std::map<QueryKey, QueryExpected> queries;
    std::map<HistKey, std::vector<std::uint64_t>> hist;
    std::map<QueryKey, std::vector<std::array<int, 5>>> relations;
};

std::vector<std::string> split(const std::string& line, char sep) {
    std::vector<std::string> out;
    std::stringstream stream(line);
    std::string piece;
    while (std::getline(stream, piece, sep)) out.push_back(piece);
    return out;
}

Raw parse(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("raw open failed");
    std::string line;
    std::getline(in, line);
    if (line != "Q3_M5_RAW_V1") throw std::runtime_error("raw header mismatch");
    Raw raw;
    while (std::getline(in, line)) {
        auto f = split(line, '\t');
        if (f[0] == "RES") {
            int i = std::stoi(f[1]);
            raw.random_res[i] = {static_cast<std::uint32_t>(std::stoul(f[2])),
                                 static_cast<std::uint32_t>(std::stoul(f[3])), false};
            raw.minimal_res[i] = {static_cast<std::uint32_t>(std::stoul(f[4])),
                                  static_cast<std::uint32_t>(std::stoul(f[5])), false};
        } else if (f[0] == "SEED") {
            raw.seeds[std::stoi(f[1])] = std::stoull(f[2]);
        } else if (f[0] == "CELL") {
            CellKey key{f[1], std::stoi(f[2])};
            raw.cells[key] = {std::stoull(f[3]), std::stoull(f[4]), std::stoull(f[5]),
                              std::stoull(f[6]), std::stoull(f[7]), 0, {}};
        } else if (f[0] == "HEIGHT") {
            auto& cell = raw.cells[{f[1], std::stoi(f[2])}];
            cell.height_total = std::stoull(f[3]);
            for (int i = 0; i < 5; ++i) cell.height_below[i] = std::stoull(f[4 + i]);
        } else if (f[0] == "QUERY") {
            QueryKey key{f[1], std::stoi(f[2]), std::stoi(f[3])};
            raw.queries[key] = {std::stoull(f[4]), std::stoull(f[5]), std::stoull(f[6]),
                                std::stoull(f[7]), std::stoull(f[8])};
        } else if (f[0] == "HIST") {
            HistKey key{f[1], std::stoi(f[2]), std::stoi(f[3]), f[4], std::stoi(f[5])};
            for (const auto& value : split(f[6], ',')) raw.hist[key].push_back(std::stoull(value));
        } else if (f[0] == "REL") {
            QueryKey key{f[1], std::stoi(f[2]), std::stoi(f[3])};
            std::array<int, 5> ids{};
            for (int i = 0; i < 5; ++i) ids[i] = std::stoi(f[4 + i]);
            raw.relations[key].push_back(ids);
        } else {
            throw std::runtime_error("unknown raw record");
        }
    }
    return raw;
}

std::uint64_t mul(std::uint64_t x, std::uint64_t y) { return x * y % P; }

std::uint64_t power(std::uint64_t x, std::uint64_t exponent) {
    std::uint64_t result = 1;
    for (; exponent; exponent >>= 1, x = mul(x, x)) if (exponent & 1) result = mul(result, x);
    return result;
}

Pt negative(Pt point) {
    if (!point.infinity && point.y) point.y = static_cast<std::uint32_t>(P - point.y);
    return point;
}

bool equal(Pt x, Pt y) {
    return x.infinity == y.infinity && (x.infinity || (x.x == y.x && x.y == y.y));
}

Pt plus(Pt x, Pt y, const Ec& ec) {
    if (x.infinity) return y;
    if (y.infinity) return x;
    if (x.x == y.x && (static_cast<std::uint64_t>(x.y) + y.y) % P == 0) return {};
    std::uint64_t numerator, denominator;
    if (x.x == y.x) {
        numerator = (3 * mul(x.x, x.x) + ec.a) % P;
        denominator = 2 * static_cast<std::uint64_t>(x.y) % P;
    } else {
        numerator = (static_cast<std::uint64_t>(y.y) + P - x.y) % P;
        denominator = (static_cast<std::uint64_t>(y.x) + P - x.x) % P;
    }
    std::uint64_t slope = mul(numerator, power(denominator, P - 2));
    std::uint64_t x3 = (mul(slope, slope) + 2 * P - x.x - y.x) % P;
    std::uint64_t y3 = (mul(slope, (static_cast<std::uint64_t>(x.x) + P - x3) % P) + P - x.y) % P;
    return {static_cast<std::uint32_t>(x3), static_cast<std::uint32_t>(y3), false};
}

std::uint64_t key_of(Pt point) {
    return point.infinity ? INF : (static_cast<std::uint64_t>(point.x) << 27) | point.y;
}

std::uint64_t mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

std::pair<std::int64_t, std::int64_t> canonical(std::pair<std::int64_t, std::int64_t> v) {
    if (v.second < 0 || (v.second == 0 && v.first < 0)) {
        v.first = -v.first;
        v.second = -v.second;
    }
    return v;
}

std::pair<std::int64_t, std::int64_t> shortest(std::uint64_t z) {
    std::pair<std::int64_t, std::int64_t> a{static_cast<std::int64_t>(P), 0}, b{static_cast<std::int64_t>(z), 1};
    auto n2 = [](auto v) { return v.first * v.first + v.second * v.second; };
    for (;;) {
        if (n2(a) < n2(b)) std::swap(a, b);
        auto dot = a.first * b.first + a.second * b.second;
        auto nb = n2(b);
        auto q = dot >= 0 ? (2 * dot + nb) / (2 * nb) : -((2 * (-dot) + nb) / (2 * nb));
        if (!q) break;
        a = {a.first - q * b.first, a.second - q * b.second};
    }
    a = canonical(a);
    b = canonical(b);
    return std::min(a, b, [&](auto x, auto y) {
        return std::make_tuple(n2(x), x) < std::make_tuple(n2(y), y);
    });
}

std::array<std::int64_t, 4> labels(Pt point) {
    if (point.infinity) return {0, 0, 0, 0};
    auto [n, d] = shortest(point.x);
    return {point.x, n, d, n + d};
}

double hgt(Pt point) {
    if (point.infinity) return 1.0;
    auto [n, d] = shortest(point.x);
    return 0.5 * std::log(static_cast<long double>(n) * n + static_cast<long double>(d) * d) /
           std::log(static_cast<long double>(P));
}

std::vector<Pt> base(const Ec& ec, int bound) {
    std::vector<Pt> result;
    for (int x = 1; x <= bound; ++x) {
        auto rhs = (mul(mul(x, x), x) + mul(ec.a, x) + ec.b) % P;
        if (!rhs || power(rhs, (P - 1) / 2) != 1) continue;
        auto y = power(rhs, (P + 1) / 4);
        auto lo = std::min(y, P - y);
        result.push_back({static_cast<std::uint32_t>(x), static_cast<std::uint32_t>(lo), false});
        result.push_back({static_cast<std::uint32_t>(x), static_cast<std::uint32_t>(P - lo), false});
    }
    return result;
}

std::uint32_t pack3(int i, int j, int k) { return i | (j << 10) | (k << 20); }
std::array<int, 3> unpack3(std::uint32_t x) { return {static_cast<int>(x & 1023), static_cast<int>((x >> 10) & 1023), static_cast<int>((x >> 20) & 1023)}; }

std::array<int, 5> canonical5(std::array<int, 5> ids) {
    std::sort(ids.begin(), ids.end());
    return ids;
}

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void check_cell(const Raw& raw, const Ec& ec, int bound, const std::array<Pt, 16>& residuals,
                std::uint64_t& relation_total, std::uint64_t& histogram_total) {
    auto points = base(ec, bound);
    struct Pair { int i, j; Pt sum; std::array<std::int64_t, 4> label; double height; };
    std::vector<Pair> pairs;
    for (int i = 0; i < static_cast<int>(points.size()); ++i) for (int j = i + 1; j < static_cast<int>(points.size()); ++j) {
        if (points[i].x == points[j].x) continue;
        Pt sum = plus(points[i], points[j], ec);
        pairs.push_back({i, j, sum, labels(sum), hgt(sum)});
    }
    std::vector<Trec> triples;
    std::uint64_t reserve = static_cast<std::uint64_t>(points.size()) * (points.size() - 1) * (points.size() - 2) / 6;
    triples.reserve(reserve);
    std::uint64_t pair_adds = 0;
    for (int k = static_cast<int>(points.size()) - 1; k >= 0; --k) {
        for (int j = k - 1; j >= 0; --j) {
            if (points[j].x == points[k].x) continue;
            Pt jk = plus(points[j], points[k], ec);
            ++pair_adds;
            for (int i = j - 1; i >= 0; --i) {
                if (points[i].x == points[j].x || points[i].x == points[k].x) continue;
                triples.push_back({key_of(plus(points[i], jk, ec)), pack3(i, j, k)});
            }
        }
    }
    std::stable_sort(triples.begin(), triples.end());
    const auto& expected_cell = raw.cells.at({ec.name, bound});
    require(expected_cell.n == points.size(), "base size mismatch");
    require(expected_cell.pairs == pairs.size(), "pair count mismatch");
    require(expected_cell.triples == triples.size(), "triple count mismatch");
    require(expected_cell.adds == pair_adds + triples.size(), "triple additions mismatch");
    require(expected_cell.bytes == triples.capacity() * sizeof(Trec), "triple bytes mismatch");
    std::array<std::uint64_t, 5> below{};
    for (const auto& pair : pairs) for (int i = 0; i < 5; ++i) if (pair.height <= CUTS[i]) ++below[i];
    require(expected_cell.height_total == pairs.size() && expected_cell.height_below == below, "height count mismatch");

    for (int rid = 0; rid < 16; ++rid) {
        Pt residual = residuals[rid];
        auto residual_labels = labels(residual);
        std::array<std::array<std::vector<std::uint64_t>, 3>, 12> got_hist;
        for (int l = 0; l < 12; ++l) for (int m = 0; m < 3; ++m) got_hist[l][m].assign(MODS[m], 0);
        std::vector<std::array<int, 5>> got_relations;
        std::uint64_t matches = 0, overlaps = 0, rejects = 0;
        for (const auto& pair : pairs) {
            Pt target = plus(residual, negative(pair.sum), ec);
            auto target_labels = labels(target);
            for (int mi = 0; mi < 3; ++mi) {
                int modulus = MODS[mi];
                for (int l = 0; l < 4; ++l) {
                    auto value = (pair.label[l] + target_labels[l] - residual_labels[l]) % modulus;
                    if (value < 0) value += modulus;
                    ++got_hist[l][mi][value];
                }
                for (int s = 0; s < 8; ++s) {
                    auto hw = mix(key_of(pair.sum) ^ raw.seeds[s]) % modulus;
                    auto ht = mix(key_of(target) ^ raw.seeds[s]) % modulus;
                    auto hr = mix(key_of(residual) ^ raw.seeds[s]) % modulus;
                    auto value = (hw + ht + modulus - hr) % modulus;
                    ++got_hist[4 + s][mi][value];
                }
            }
            Trec low{key_of(target), 0}, high{key_of(target), std::numeric_limits<std::uint32_t>::max()};
            auto first = std::lower_bound(triples.begin(), triples.end(), low);
            auto last = std::upper_bound(triples.begin(), triples.end(), high);
            for (auto it = first; it != last; ++it) {
                ++matches;
                auto t = unpack3(it->ids);
                std::array<int, 5> ids{pair.i, pair.j, t[0], t[1], t[2]};
                bool overlap = false;
                for (int x = 0; x < 5; ++x) for (int y = x + 1; y < 5; ++y) overlap |= points[ids[x]].x == points[ids[y]].x;
                if (overlap) { ++overlaps; continue; }
                Pt sum{};
                for (int id : ids) sum = plus(sum, points[id], ec);
                if (!equal(sum, residual)) { ++rejects; continue; }
                got_relations.push_back(canonical5(ids));
            }
        }
        std::sort(got_relations.begin(), got_relations.end());
        got_relations.erase(std::unique(got_relations.begin(), got_relations.end()), got_relations.end());
        QueryKey query_key{ec.name, bound, rid};
        const auto& expected_query = raw.queries.at(query_key);
        require(expected_query.probes == pairs.size(), "probe count mismatch");
        require(expected_query.matches == matches, "candidate match mismatch");
        require(expected_query.overlaps == overlaps, "overlap mismatch");
        require(expected_query.replay_rejects == rejects, "replay reject mismatch");
        require(expected_query.relations == got_relations.size(), "relation count mismatch");
        std::vector<std::array<int, 5>> expected_relations;
        if (auto found = raw.relations.find(query_key); found != raw.relations.end()) {
            expected_relations = found->second;
        }
        std::sort(expected_relations.begin(), expected_relations.end());
        require(expected_relations == got_relations, "relation set mismatch");
        relation_total += got_relations.size();
        for (int l = 0; l < 12; ++l) for (int mi = 0; mi < 3; ++mi) {
            require(raw.hist.at({ec.name, bound, rid, NAMES[l], MODS[mi]}) == got_hist[l][mi], "histogram mismatch");
            histogram_total += got_hist[l][mi].size();
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) {
            std::cerr << "usage: check RAW\n";
            return 2;
        }
        Raw raw = parse(argv[1]);
        Ec random{"random", 58331705, 12739402};
        Ec minimal{"minimal", P - 500, P - 35622};
        std::uint64_t relations = 0, histogram_bins = 0;
        for (const Ec* ec : {&random, &minimal}) {
            const auto& residuals = ec->name == "random" ? raw.random_res : raw.minimal_res;
            for (int bound : BOUNDS) check_cell(raw, *ec, bound, residuals, relations, histogram_bins);
        }
        std::cout << "CHECK_OK relations=" << relations << " histogram_bins=" << histogram_bins << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "check: " << e.what() << '\n';
        return 1;
    }
}
