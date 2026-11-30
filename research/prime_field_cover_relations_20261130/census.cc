#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using Point = std::pair<int, int>;
using Pair = std::pair<int, int>;
using Row = std::vector<std::pair<int, int>>;
constexpr Point identity{-1, -1};
constexpr uint64_t stream_stride = 0x9e3779b97f4a7c15ULL;

int mod(int64_t value, int p) {
    const int reduced = static_cast<int>(value % p);
    return reduced < 0 ? reduced + p : reduced;
}

int power(int base, int exponent, int p) {
    int result = 1;
    while (exponent > 0) {
        if (exponent & 1) result = mod(int64_t(result) * base, p);
        exponent >>= 1;
        base = mod(int64_t(base) * base, p);
    }
    return result;
}

int inverse(int value, int p) {
    assert(mod(value, p) != 0);
    return power(mod(value, p), p - 2, p);
}

struct Curve {
    int p, a, b;
    uint64_t additions = 0;

    int rhs(int u) const {
        return mod((int64_t(u + a) * u + b) * u + 1, p);
    }

    Point neg(Point point) const {
        if (point == identity) return identity;
        return {point.first, mod(-point.second, p)};
    }

    Point add(Point left, Point right, bool verify = false) {
        ++additions;
        if (left == identity) return right;
        if (right == identity) return left;
        const auto [x, y] = left;
        const auto [u, v] = right;
        if (x == u && mod(y + v, p) == 0) return identity;
        const int n = x == u ? mod(3LL * x * x + 2LL * a * x + b, p) : mod(v - y, p);
        const int d = x == u ? mod(2 * y, p) : mod(u - x, p);
        int reciprocal;
        if (verify) {
            reciprocal = inverse(d, p);
        } else {
            int r0 = p, r1 = d, t0 = 0, t1 = 1;
            while (r1 != 0) {
                const int quotient = r0 / r1;
                const int next_r = r0 - quotient * r1, next_t = t0 - quotient * t1;
                r0 = r1;
                r1 = next_r;
                t0 = t1;
                t1 = next_t;
            }
            assert(r0 == 1);
            reciprocal = mod(t0, p);
        }
        const int m = mod(int64_t(n) * reciprocal, p);
        const int s = mod(int64_t(m) * m - a - x - u, p);
        const int t = mod(int64_t(m) * (x - s) - y, p);
        assert(mod(int64_t(t) * t, p) == rhs(s));
        return {s, t};
    }

    Point mul(int scalar, Point point) {
        Point out = identity;
        while (scalar > 0) {
            if (scalar & 1) out = add(out, point);
            scalar >>= 1;
            if (scalar > 0) point = add(point, point);
        }
        return out;
    }
};

struct Rng {
    uint64_t state;

    uint64_t next() {
        uint64_t z = (state += stream_stride);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    size_t bounded(size_t bound) {
        assert(bound > 0);
        const uint64_t threshold = (uint64_t(0) - bound) % bound;
        uint64_t draw;
        do { draw = next(); } while (draw < threshold);
        return draw % bound;
    }
};

struct Fixture {
    int p, a, b, model, base, r, h, size;
    uint64_t seed;
};

struct Base {
    std::vector<Point> source;
    std::vector<std::vector<Point>> auxiliaries;
    std::vector<Point> single;
};

Base select_base(Fixture f, Curve& source, Curve& other) {
    std::vector<std::vector<int>> roots(f.p);
    for (int x = 0; x < f.p; ++x) roots[mod(int64_t(x) * x, f.p)].push_back(x);
    std::map<Point, Point> projected;
    std::map<Point, std::set<Point>> candidates;
    for (int x = 0; x < f.p; ++x) {
        const int u = mod(int64_t(x) * x, f.p);
        for (int y : roots[source.rhs(u)]) {
            const Point image{u, y};
            auto entry = projected.find(image);
            if (entry == projected.end()) entry = projected.emplace(image, source.mul(f.h, image)).first;
            const Point label = entry->second;
            if (label == identity) continue;
            Point auxiliary = identity;
            if (x) {
                const int inv = inverse(x, f.p), inv2 = mod(int64_t(inv) * inv, f.p);
                auxiliary = {inv2, mod(int64_t(y) * inv2 * inv, f.p)};
                assert(mod(int64_t(auxiliary.second) * auxiliary.second, f.p) == other.rhs(inv2));
            }
            candidates[label].insert(auxiliary);
        }
    }
    std::vector<Point> keys;
    for (const auto& entry : candidates) keys.push_back(entry.first);
    assert(f.size <= static_cast<int>(keys.size()));
    Base base;
    Rng rng{f.seed};
    for (int i = 0; i < f.size; ++i) {
        std::swap(keys[i], keys[i + rng.bounded(keys.size() - i)]);
        const Point label = keys[i];
        assert(source.mul(f.r, label) == identity);
        const auto& bucket = candidates.at(label);
        base.source.push_back(label);
        base.auxiliaries.emplace_back(bucket.begin(), bucket.end());
        const auto& values = base.auxiliaries.back();
        base.single.push_back(values[rng.bounded(values.size())]);
    }
    return base;
}

struct Candidate {
    std::set<Pair> pairs;
    uint64_t lookups = 0;
    uint64_t witnesses = 0;
    uint64_t auxiliary_adds = 0;
};

Candidate auxiliary_pairs(const Base& base, Curve& other, int multiplier,
                          bool use_all, bool translated) {
    const auto start_adds = other.additions;
    std::vector<std::set<Point>> labels;
    std::map<Point, std::vector<int>> index;
    for (int i = 0; i < static_cast<int>(base.source.size()); ++i) {
        labels.emplace_back();
        if (use_all) {
            for (Point point : base.auxiliaries[i]) labels.back().insert(other.mul(multiplier, point));
        } else {
            labels.back().insert(other.mul(multiplier, base.single[i]));
        }
        for (Point point : labels.back()) index[point].push_back(i);
    }
    std::set<Point> offsets{identity};
    if (translated) {
        for (int i = 0; i < 2; ++i) {
            const Point value = other.mul(multiplier, base.single[i]);
            offsets.insert(value);
            offsets.insert(other.neg(value));
        }
    }
    Candidate result;
    for (int i = 0; i < static_cast<int>(labels.size()); ++i) {
        for (Point point : labels[i]) {
            for (Point offset : offsets) {
                const Point needed = offset == identity ? other.neg(point)
                    : other.add(offset, other.neg(point));
                ++result.lookups;
                const auto found = index.find(needed);
                if (found == index.end()) continue;
                for (int j : found->second) {
                    if (j < i) continue;
                    ++result.witnesses;
                    result.pairs.emplace(i, j);
                }
            }
        }
    }
    result.auxiliary_adds = other.additions - start_adds;
    return result;
}

// A bounded cross-check evaluates the auxiliary predicate without a bucket index.
std::set<Pair> brute_auxiliary_pairs(const Base& base, Curve other, int multiplier,
                                    bool use_all, bool translated) {
    std::set<Point> offsets{identity};
    if (translated) {
        for (int i = 0; i < 2; ++i) {
            const Point value = other.mul(multiplier, base.single[i]);
            offsets.insert(value);
            offsets.insert(other.neg(value));
        }
    }
    std::set<Pair> result;
    const int size = static_cast<int>(base.source.size());
    for (int i = 0; i < size; ++i) {
        const auto left = use_all ? base.auxiliaries[i] : std::vector{base.single[i]};
        for (int j = i; j < size; ++j) {
            const auto right = use_all ? base.auxiliaries[j] : std::vector{base.single[j]};
            for (Point a : left) {
                for (Point b : right) {
                    if (offsets.count(other.mul(multiplier, other.add(a, b, true)))) {
                        result.emplace(i, j);
                    }
                }
            }
        }
    }
    return result;
}

std::set<Pair> direct_pairs(int size, size_t count, uint64_t seed) {
    Rng rng{seed};
    std::unordered_map<size_t, size_t> positions;
    std::vector<size_t> starts;
    for (int i = 0; i <= size; ++i) starts.push_back(size_t(i) * (2 * size - i + 1) / 2);
    const size_t domain = starts.back();
    assert(count <= domain);
    std::set<Pair> result;
    for (size_t i = 0; i < count; ++i) {
        const size_t chosen = i + rng.bounded(domain - i);
        const size_t value = positions.count(chosen) ? positions.at(chosen) : chosen;
        positions[chosen] = positions.count(i) ? positions.at(i) : i;
        const auto row = std::upper_bound(starts.begin(), starts.end(), value) - starts.begin() - 1;
        result.emplace(static_cast<int>(row), static_cast<int>(row + value - starts[row]));
    }
    assert(result.size() == count);
    return result;
}

Row row_for(Pair pair, int i, int j = -1) {
    std::map<int, int> coefficients;
    ++coefficients[pair.first];
    ++coefficients[pair.second];
    --coefficients[i];
    if (j >= 0) --coefficients[j];
    Row row;
    for (const auto& item : coefficients) {
        if (item.second) row.push_back(item);
    }
    return row;
}

struct Result {
    size_t proposals = 0, zero = 0, unique_rows = 0, rank = 0;
    uint64_t source_adds = 0, verify_adds = 0, pivots_used = 0;
};

Result collect(Curve& source, const Base& base, const std::set<Pair>& pairs, int r) {
    std::map<Point, int> singletons;
    for (int i = 0; i < static_cast<int>(base.source.size()); ++i) singletons[base.source[i]] = i;
    std::map<Point, Pair> first;
    std::set<Row> rows;
    Result result;
    const uint64_t start = source.additions;
    auto propose = [&](Row row) {
        ++result.proposals;
        if (row.empty()) ++result.zero;
        else rows.insert(std::move(row));
    };
    for (Pair pair : pairs) {
        const Point sum = source.add(base.source[pair.first], base.source[pair.second]);
        const auto [previous, inserted] = first.emplace(sum, pair);
        if (!inserted) propose(row_for(pair, previous->second.first, previous->second.second));
        const auto singleton = singletons.find(sum);
        if (singleton != singletons.end()) propose(row_for(pair, singleton->second));
    }
    result.source_adds = source.additions - start;
    result.unique_rows = rows.size();
    const uint64_t before_verify = source.additions;
    std::vector<std::vector<int>> pivots(base.source.size());
    for (const Row& row : rows) {
        Point sum = identity;
        for (const auto& [i, w] : row) {
            const Point point = w > 0 ? base.source[i] : source.neg(base.source[i]);
            for (int j = 0; j < std::abs(w); ++j) sum = source.add(sum, point, true);
        }
        assert(sum == identity);
        if (result.rank == base.source.size() - 1) continue;
        std::vector<int> vector(base.source.size());
        for (const auto& [i, w] : row) vector[i] = mod(w, r);
        for (size_t k = 0; k < vector.size(); ++k) {
            const int coefficient = vector[k];
            if (!coefficient) continue;
            if (pivots[k].empty()) {
                const int factor = inverse(coefficient, r);
                for (auto& value : vector) value = mod(int64_t(value) * factor, r);
                pivots[k] = std::move(vector);
                ++result.rank;
                break;
            }
            ++result.pivots_used;
            for (size_t j = k; j < vector.size(); ++j) {
                vector[j] = mod(vector[j] - int64_t(coefficient) * pivots[k][j], r);
            }
        }
    }
    result.verify_adds = source.additions - before_verify;
    return result;
}

void emit(Fixture f, const std::string& arm, int stream, uint64_t setup,
          const Candidate& candidate, const Result& result) {
    std::cout << f.p << ',' << f.model << ',' << f.base << ',' << f.r << ',' << f.size << ','
              << arm << ',' << stream << ',' << setup << ',' << result.source_adds << ','
              << candidate.auxiliary_adds << ',' << candidate.lookups << ','
              << candidate.witnesses << ',' << result.proposals << ',' << result.zero << ','
              << result.unique_rows << ',' << result.verify_adds << ',' << result.rank << ','
              << result.pivots_used << '\n';
}

std::set<Pair> diagonal_and_inverse(const Base& base, const Curve& source) {
    std::map<Point, int> index;
    const int size = static_cast<int>(base.source.size());
    for (int i = 0; i < size; ++i) index[base.source[i]] = i;
    std::set<Pair> pairs;
    for (int i = 0; i < size; ++i) {
        pairs.emplace(i, i);
        const auto other = index.find(source.neg(base.source[i]));
        if (other != index.end() && i < other->second) pairs.emplace(i, other->second);
    }
    return pairs;
}

int main(int argc, char** argv) {
    const bool zero_control = argc == 3 && std::string(argv[2]) == "--zero-control";
    const bool base_records = argc == 3 && std::string(argv[2]) == "--base-records";
    if (argc != 2 && !zero_control && !base_records) {
        std::cerr << "usage: census fixtures.tsv [--zero-control|--base-records]\n";
        return 2;
    }
    std::ifstream input(argv[1]);
    if (!input) return 2;
    if (base_records) {
        std::cout << "p,model,base,r,h,a,b,index,x,y\n";
    } else if (zero_control) {
        std::cout << "p,model,base,B,single_zero_pairs,all_zero_pairs,source_only_pairs,source_rank\n";
    } else {
        std::cout << "p,model,base,r,B,arm,stream,shared_setup_adds,source_adds,aux_adds,"
                 "lookups,lift_witnesses,row_proposals,zero_rows,unique_rows,verify_adds,rank,pivot_updates\n";
    }
    Fixture f{};
    size_t cells = 0;
    while (input >> f.p >> f.a >> f.b >> f.model >> f.base >> f.r >> f.h >> f.size >> f.seed) {
        Curve source{f.p, f.a, f.b}, other{f.p, f.b, f.a};
        const Base base = select_base(f, source, other);
        if (base_records) {
            for (size_t i = 0; i < base.source.size(); ++i) {
                const auto [x, y] = base.source[i];
                std::cout << f.p << ',' << f.model << ',' << f.base << ',' << f.r << ','
                          << f.h << ',' << f.a << ',' << f.b << ',' << i << ',' << x << ',' << y << '\n';
            }
            ++cells;
            continue;
        }
        if (zero_control) {
            const auto direct = diagonal_and_inverse(base, source);
            const auto all = auxiliary_pairs(base, other, 1, true, false);
            const auto single = auxiliary_pairs(base, other, 1, false, false);
            assert(all.pairs == direct);
            assert(std::includes(direct.begin(), direct.end(), single.pairs.begin(), single.pairs.end()));
            const auto rank = collect(source, base, direct, f.r).rank;
            std::cout << f.p << ',' << f.model << ',' << f.base << ',' << f.size << ','
                      << single.pairs.size() << ',' << all.pairs.size() << ',' << direct.size()
                      << ',' << rank << '\n';
            ++cells;
            continue;
        }
        const uint64_t setup = source.additions;
        const size_t domain = size_t(f.size) * (f.size + 1) / 2;
        const Result full = collect(source, base, direct_pairs(f.size, domain, f.seed), f.r);
        assert(full.rank == size_t(f.size - 1));
        emit(f, "direct-full", -1, setup, {}, full);
        std::set<Pair> previous;
        for (const auto& [arm, k, all, shift] : {
            std::tuple{"single-zero", 1, false, false},
            std::tuple{"all-zero", 1, true, false},
            std::tuple{"all-2", 2, true, false},
            std::tuple{"all-4", 4, true, false},
            std::tuple{"all-8", 8, true, false},
            std::tuple{"all-2-offsets", 2, true, true},
        }) {
            const Candidate candidate = auxiliary_pairs(base, other, k, all, shift);
            if (f.p == 101) {
                assert(brute_auxiliary_pairs(base, other, k, all, shift) == candidate.pairs);
            }
            if (!shift) {
                assert(std::includes(candidate.pairs.begin(), candidate.pairs.end(),
                                     previous.begin(), previous.end()));
                previous = candidate.pairs;
            }
            const Result selected = collect(source, base, candidate.pairs, f.r);
            emit(f, arm, 0, setup, candidate, selected);
            for (int repeat = 1; repeat <= 8; ++repeat) {
                const auto sample = direct_pairs(f.size, candidate.pairs.size(),
                                                 f.seed ^ (stream_stride * repeat));
                const Result control = collect(source, base, sample, f.r);
                assert(control.source_adds == selected.source_adds);
                emit(f, arm, repeat, setup, {}, control);
            }
        }
        ++cells;
    }
    assert(input.eof() && cells > 0);
}
