#include "census_support.hh"

struct Counts {
    uint64_t add = 0, mul = 0, inv = 0, probes = 0, hits = 0, batch = 0;
};

struct Work {
    int p;
    Counts count{};

    int add(int left, int right) {
        ++count.add;
        return mod(left + right, p);
    }

    int sub(int left, int right) {
        ++count.add;
        return mod(left - right, p);
    }

    int mul(int left, int right) {
        ++count.mul;
        return mod(int64_t(left) * right, p);
    }

    int invert(int value) {
        ++count.inv;
        return inverse(value, p);
    }
};

Point folded(Point point, const Curve& curve) {
    return std::min(point, curve.neg(point));
}

int double_slope(Point a, const Curve& curve, Work& work) {
    const int top = work.add(work.add(work.mul(3, work.mul(a.first, a.first)),
                                     work.mul(mod(2 * curve.a, curve.p), a.first)), curve.b);
    return work.mul(top, work.invert(work.add(a.second, a.second)));
}

Point full_add(Point a, Point b, const Curve& curve, Work& work) {
    if (a == identity) return b;
    if (b == identity) return a;
    if (a.first == b.first && a == curve.neg(b)) return identity;
    const int slope = a.first == b.first
        ? double_slope(a, curve, work)
        : work.mul(work.sub(b.second, a.second), work.invert(work.sub(b.first, a.first)));
    const int x = work.sub(work.sub(work.sub(work.mul(slope, slope), curve.a), a.first), b.first);
    return {x, work.sub(work.mul(slope, work.sub(a.first, x)), a.second)};
}

std::vector<int> batch_inverse(const std::vector<int>& input, Work& work) {
    if (input.empty()) return {};
    work.count.batch = std::max<uint64_t>(work.count.batch, input.size());
    std::vector<int> output(input.size());
    output[0] = input[0];
    for (size_t i = 1; i < input.size(); ++i) output[i] = work.mul(output[i - 1], input[i]);
    int current = work.invert(output.back());
    for (size_t i = input.size() - 1; i > 0; --i) {
        output[i] = work.mul(current, output[i - 1]);
        current = work.mul(current, input[i]);
    }
    output[0] = current;
    return output;
}

template <typename Key>
using Index = std::map<Key, std::vector<int>>;

template <typename Key>
void probe(std::set<Pair>& pairs, const Index<Key>& index, int i, Key key, Work& work) {
    ++work.count.probes;
    const auto found = index.find(key);
    if (found == index.end()) return;
    for (int j : found->second) {
        if (j < i) continue;
        ++work.count.hits;
        pairs.emplace(i, j);
    }
}

struct Doubled {
    std::vector<std::set<Point>> values;
    std::set<Point> zero{identity};
    std::set<Point> translated{identity};
    Counts setup;
};

Doubled prepare(const Base& base, const Curve& other) {
    Work work{other.p};
    Doubled result;
    std::map<Point, Point> cached;
    auto twice = [&](Point point) {
        point = folded(point, other);
        const auto found = cached.find(point);
        if (found != cached.end()) return found->second;
        return cached.emplace(point, folded(full_add(point, point, other, work), other)).first->second;
    };
    for (const auto& lift_set : base.auxiliaries) {
        auto& out = result.values.emplace_back();
        for (const auto& point : lift_set) out.insert(twice(point));
    }
    for (int i = 0; i < 2; ++i) result.translated.insert(twice(base.single[i]));
    result.setup = work.count;
    return result;
}

std::set<Pair> signed_pairs(const Doubled& doubled, const std::set<Point>& shifts,
                            const Curve& other, Work& work) {
    Index<Point> index;
    for (int i = 0; i < int(doubled.values.size()); ++i) {
        for (Point point : doubled.values[i]) index[point].push_back(i);
    }
    std::set<Pair> pairs;
    for (int i = 0; i < int(doubled.values.size()); ++i) {
        for (Point a : doubled.values[i]) {
            for (Point shift : shifts) {
                const Point first = folded(full_add(shift, other.neg(a), other, work), other);
                probe(pairs, index, i, first, work);
                if (a != identity && shift != identity && a.second && shift.second) {
                    const Point second = folded(full_add(shift, a, other, work), other);
                    if (second != first) probe(pairs, index, i, second, work);
                }
            }
        }
    }
    return pairs;
}

std::set<int> exceptional_neighbors(Point a, Point shift, const Curve& other, Work& work) {
    if (shift == identity) return {a.first};
    if (a == identity) return {shift.first};
    assert(a.first == shift.first);
    if (!a.second) return {identity.first};
    const int s = double_slope(a, other, work);
    return {identity.first, work.sub(work.sub(work.mul(s, s), other.a), work.add(a.first, a.first))};
}

std::set<int> regular_neighbors(Point a, Point shift, int reciprocal, const Curve& other, Work& work) {
    const int base = work.sub(work.sub(-other.a, a.first), shift.first);
    const int d = work.mul(work.sub(shift.second, a.second), reciprocal);
    std::set<int> result{work.add(base, work.mul(d, d))};
    if (a.second && shift.second) {
        const int s = work.mul(work.add(shift.second, a.second), reciprocal);
        result.insert(work.add(base, work.mul(s, s)));
    }
    return result;
}

std::set<Pair> coordinate_pairs(const Doubled& doubled, const std::set<Point>& shifts,
                                const Curve& other, bool batched, Work& work) {
    Index<int> index;
    for (int i = 0; i < int(doubled.values.size()); ++i) {
        for (Point point : doubled.values[i]) index[point.first].push_back(i);
    }
    struct Query { int i; Point a, shift; };
    std::vector<Query> queries;
    std::vector<int> denominators;
    std::set<Pair> pairs;
    auto regular = [&](int i, Point a, Point shift, int reciprocal) {
        for (int key : regular_neighbors(a, shift, reciprocal, other, work)) {
            probe(pairs, index, i, key, work);
        }
    };
    for (int i = 0; i < int(doubled.values.size()); ++i) {
        for (Point a : doubled.values[i]) {
            for (Point shift : shifts) {
                if (a == identity || shift == identity || a.first == shift.first) {
                    for (int key : exceptional_neighbors(a, shift, other, work)) {
                        probe(pairs, index, i, key, work);
                    }
                } else {
                    const int d = work.sub(shift.first, a.first);
                    if (batched) {
                        queries.push_back({i, a, shift});
                        denominators.push_back(d);
                    } else {
                        regular(i, a, shift, work.invert(d));
                    }
                }
            }
        }
    }
    const auto reciprocals = batch_inverse(denominators, work);
    for (size_t j = 0; j < queries.size(); ++j) {
        const auto& query = queries[j];
        regular(query.i, query.a, query.shift, reciprocals[j]);
    }
    return pairs;
}

struct Root {
    int t, k;
};

std::vector<Root> roots(const Curve& curve, Work& work) {
    std::vector<Root> result;
    for (int t = 0; t < curve.p; ++t) {
        const int value = work.add(work.mul(work.add(work.mul(work.add(t, curve.a), t), curve.b), t), 1);
        if (value) continue;
        const int k = work.add(work.add(work.mul(2, work.mul(t, t)),
                                       work.mul(mod(2 * curve.a, curve.p), t)), curve.b);
        result.push_back({t, k});
    }
    return result;
}

std::pair<int, int> mobius_fraction(int u, Root root, Work& work) {
    if (u < 0) return {mod(-root.t, work.p), root.k};
    return {work.sub(1, work.mul(root.t, u)), work.add(root.t, work.mul(root.k, u))};
}

std::set<Pair> mobius_pairs(const Base& base, const std::vector<Root>& torsion,
                            Work& setup, Work& online) {
    std::set<int> all_nonzero;
    for (const auto& lift_set : base.auxiliaries) {
        for (Point a : lift_set) {
            if (a == identity) continue;
            assert(a.first != 0);
            all_nonzero.insert(a.first);
        }
    }
    const auto reciprocals = batch_inverse({all_nonzero.begin(), all_nonzero.end()}, setup);
    std::map<int, int> raw{{identity.first, 0}};
    size_t pos = 0;
    for (int value : all_nonzero) raw[value] = reciprocals[pos++];
    Index<int> index;
    std::vector<std::set<int>> values;
    for (int i = 0; i < int(base.auxiliaries.size()); ++i) {
        auto& row = values.emplace_back();
        for (Point a : base.auxiliaries[i]) row.insert(raw.at(a.first));
        for (int u : row) index[u].push_back(i);
    }
    struct Query { int i, numerator; };
    std::vector<Query> queries;
    std::vector<int> denominators;
    std::set<Pair> pairs;
    for (int i = 0; i < int(values.size()); ++i) {
        for (int u : values[i]) {
            probe(pairs, index, i, u, online);
            for (Root root : torsion) {
                const auto [n, d] = mobius_fraction(u, root, online);
                if (!d) { assert(n); continue; }
                queries.push_back({i, n});
                denominators.push_back(d);
            }
        }
    }
    const auto inverses = batch_inverse(denominators, online);
    for (size_t j = 0; j < queries.size(); ++j) {
        probe(pairs, index, queries[j].i, online.mul(queries[j].numerator, inverses[j]), online);
    }
    return pairs;
}

int raw_coordinate(Point point, int p) {
    if (point == identity) return 0;
    if (!point.first) return -1;
    return inverse(point.first, p);
}

void exhaustive(Curve other, const std::vector<Root>& torsion) {
    Work work{other.p};
    std::vector<Point> points{identity};
    for (int x = 0; x < other.p; ++x) {
        for (int y = 0; y < other.p; ++y) {
            if (mod(y * y, other.p) == other.rhs(x)) points.emplace_back(x, y);
        }
    }
    for (Point a : points) {
        for (Root root : torsion) {
            const auto [n, d] = mobius_fraction(raw_coordinate(a, other.p), root, work);
            const int observed = d ? work.mul(n, work.invert(d)) : -1;
            const int expected = raw_coordinate(other.add(a, {root.t, 0}, true), other.p);
            assert(observed == expected);
        }
        for (Point shift : points) {
            const auto observed = a == identity || shift == identity || a.first == shift.first
                ? exceptional_neighbors(a, shift, other, work)
                : regular_neighbors(a, shift, work.invert(work.sub(shift.first, a.first)), other, work);
            const std::set<int> expected{other.add(shift, a, true).first,
                                         other.add(shift, other.neg(a), true).first};
            assert(observed == expected);
        }
    }
    std::cerr << "p=" << other.p << " auxiliary=" << other.a << ',' << other.b
              << " pair_identities=" << points.size() * points.size()
              << " torsion_identities=" << points.size() * torsion.size() << '\n';
}

void emit(Fixture f, const char* arm, const char* method, const Result& relation,
          uint64_t shared, Counts setup, Counts online, Counts root_work, size_t roots_found) {
    std::cout << f.p << ',' << f.model << ',' << f.base << ',' << arm << ',' << method << ','
              << relation.source_adds << ',' << relation.unique_rows << ',' << relation.rank << ','
              << shared << ',' << setup.inv << ',' << setup.mul << ',' << setup.add << ','
              << online.inv << ',' << online.mul << ',' << online.add << ','
              << online.probes << ',' << online.hits << ',' << online.batch << ','
              << setup.batch << ',' << root_work.mul << ',' << root_work.add << ',' << roots_found << '\n';
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    if (!input) return 2;
    std::cout << "p,model,base,arm,method,pairs,rows,rank,shared_source_adds,setup_inv,setup_mul,"
                 "setup_add,online_inv,online_mul,online_add,probes,witnesses,online_batch,"
                 "setup_batch,root_mul,root_add,nonidentity_torsion\n";
    Fixture f{};
    size_t cells = 0;
    while (input >> f.p >> f.a >> f.b >> f.model >> f.base >> f.r >> f.h >> f.size >> f.seed) {
        Curve source{f.p, f.a, f.b}, other{f.p, f.b, f.a};
        const Base base = select_base(f, source, other);
        const uint64_t shared = source.additions;
        const Doubled doubled = prepare(base, other);
        Work root_work{f.p};
        const auto torsion = roots(other, root_work);
        if (f.p == 101 && f.base == 0) exhaustive(other, torsion);
        for (bool translated : {false, true}) {
            const char* arm = translated ? "offsets" : "torsion";
            const auto& shifts = translated ? doubled.translated : doubled.zero;
            const auto legacy = auxiliary_pairs(base, other, 2, true, translated).pairs;
            Work signed_work{f.p};
            const auto signed_set = signed_pairs(doubled, shifts, other, signed_work);
            assert(signed_set == legacy);
            const Result result = collect(source, base, legacy, f.r);
            emit(f, arm, "signed", result, shared, doubled.setup, signed_work.count, {}, 0);
            for (bool batched : {false, true}) {
                Work coord_work{f.p};
                const auto coords = coordinate_pairs(doubled, shifts, other, batched, coord_work);
                assert(coords == legacy);
                emit(f, arm, batched ? "kummer-batch" : "kummer", result, shared,
                     doubled.setup, coord_work.count, {}, 0);
            }
            if (!translated) {
                Work setup{f.p}, online{f.p};
                const auto mobius = mobius_pairs(base, torsion, setup, online);
                assert(mobius == legacy);
                emit(f, arm, "mobius", result, shared, setup.count, online.count,
                     root_work.count, torsion.size());
            }
        }
        ++cells;
    }
    assert(input.eof() && cells == 32);
}
