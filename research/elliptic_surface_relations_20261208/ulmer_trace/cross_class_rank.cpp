#include "ulmer_arithmetic.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <utility>
#include <vector>

using Triple = std::array<int,3>;
using RowsByTarget = std::vector<std::vector<Triple>>;

class RowSpace {
public:
    RowSpace(int modulus, int columns)
        : modulus_(modulus), pivots_(columns), inverses_(modulus) {
        inverses_[1] = 1;
        for (int i = 2; i < modulus_; ++i) {
            inverses_[i] = mod(-1LL*(modulus_/i)*inverses_[modulus_%i]);
        }
    }

    void add(std::vector<int> row) {
        reduce(row);
        const int column = first_nonzero(row);
        if (column == int(pivots_.size())) {
            assert(row.back() == 0);
            return;
        }
        const int scale = inverses_[row[column]];
        for (int& entry : row) entry = mod(1LL*entry*scale);
        pivots_[column] = std::move(row);
        ++rank_;
    }

    void reduce(std::vector<int>& row) const {
        for (int i = 0; i < int(pivots_.size()); ++i) {
            if (row[i] == 0 || pivots_[i].empty()) continue;
            const int scale = row[i];
            for (int j = i; j < int(row.size()); ++j) {
                row[j] = mod(row[j] - 1LL*scale*pivots_[i][j]);
            }
        }
    }

    int first_nonzero(const std::vector<int>& row) const {
        const auto found = std::find_if(row.begin(), row.end()-1, [](int value){return value != 0;});
        return static_cast<int>(found-row.begin());
    }

    int mod(std::int64_t value) const {
        value %= modulus_;
        return static_cast<int>(value < 0 ? value + modulus_ : value);
    }

    int rank() const { return rank_; }

private:
    int modulus_, rank_ = 0;
    std::vector<std::vector<int>> pivots_;
    std::vector<int> inverses_;
};

struct RelationRanks {
    int auxiliary_rank = 0;
    int identified = 0;
    int independently_identified = 0;
};

int stratum(const Triple& triple, int anchor) {
    int anchored = 0, unknown_distinct = 0, previous = -1;
    for (int index : triple) {
        anchored += index <= anchor;
        unknown_distinct += index > anchor && index != previous;
        previous = index;
    }
    return 4*anchored + unknown_distinct;
}

RelationRanks evaluate(const Curve& curve, const Point& generator,
                       const std::vector<Point>& points, const RowsByTarget& equations,
                       int anchor, bool check_isolated) {
    const int order = points.size();
    const int unknowns = order - anchor - 1;
    auto row_for = [&](const Triple& triple) {
        std::vector<int> row(unknowns + 1);
        for (int i : triple) {
            if (i <= anchor) row.back() += i;
            else ++row[i - anchor - 1];
        }
        return row;
    };
    auto add_differences = [&](RowSpace& space, const std::vector<Triple>& rows) {
        const auto reference = row_for(rows.front());
        for (std::size_t j = 1; j < rows.size(); ++j) {
            auto delta = row_for(rows[j]);
            for (int i = 0; i < unknowns; ++i) delta[i] = space.mod(delta[i] - reference[i]);
            delta.back() = space.mod(reference.back() - delta.back());
            space.add(std::move(delta));
        }
    };
    auto solve_target = [&](const RowSpace& space, const Triple& reference) -> std::optional<int> {
        auto row = row_for(reference);
        const int anchor_sum = row.back();
        row.back() = 0;
        space.reduce(row);
        if (space.first_nonzero(row) != unknowns) return std::nullopt;
        return space.mod(anchor_sum - row.back());
    };

    RowSpace shared(order,unknowns);
    for (const auto& rows : equations) if (!rows.empty()) add_differences(shared,rows);
    RelationRanks result{shared.rank(), 0, 0};
    for (int i = anchor + 1; i < order; ++i) {
        if (equations[i].empty()) continue;
        const auto scalar = solve_target(shared,equations[i].front());
        if (scalar) {
            assert(curve.mul(generator,*scalar) == points[i]);
            ++result.identified;
        }
        if (check_isolated) {
            RowSpace isolated(order,unknowns);
            add_differences(isolated,equations[i]);
            const auto local = solve_target(isolated,equations[i].front());
            if (local) {
                assert(scalar && *local == *scalar);
                ++result.independently_identified;
            }
        }
    }
    return result;
}

int main() {
    std::mt19937_64 marking_rng(20261208), control_rng(20261211);
    constexpr int controls = 20;
    int p,u,t,r,n;
    while (std::cin >> p >> u >> t >> r >> n) {
        const Field f = make_field(p);
        const Curve curve{f,f.of(1+t),f.of(t)};
        const int d = p*p + 1;
        assert(t == u*u%p && t != 0 && t != 1 && n % r == 0 && d % r == 0);
        const Point O, T{f.of(0),f.of(0),false};
        std::vector<std::vector<int>> roots(p);
        for (int y = 0; y < p; ++y) roots[y*y%p].push_back(y);
        int counted = 1;
        Point generator;
        for (int x = 0; x < p; ++x) {
            for (const int y : roots[(x*(x+1)%p)*(x+t)%p]) {
                ++counted;
                if (generator == O) generator = curve.mul({f.of(x),f.of(y),false},n/r);
            }
        }
        assert(counted == n && !(generator == O) && curve.mul(generator,r) == O);
        int anchor = 0;
        while ((anchor+1)*(anchor+1) <= r) ++anchor;
        std::vector<Point> points{O};
        std::map<Point,int> index{{O,0}};
        for (int i = 1; i < r; ++i) {
            points.push_back(curve.add(points.back(), generator));
            index.emplace(points.back(),i);
        }
        assert(int(index.size()) == r && curve.add(points.back(),generator) == O);
        std::vector<std::vector<int>> sum_index(r,std::vector<int>(r));
        for (int i = 0; i < r; ++i) {
            for (int j = i; j < r; ++j) {
                const int sum = index.at(curve.add(points[i],points[j]));
                sum_index[i][j] = sum_index[j][i] = sum;
            }
        }

        using Strata = std::array<std::vector<Triple>,16>;
        std::vector<Strata> unrestricted(r);
        int eligible = 0;
        for (int i = 0; i < r; ++i) {
            for (int j = i; j < r; ++j) {
                for (int k = j; k < r; ++k) {
                    const int target = sum_index[sum_index[i][j]][k];
                    if (target <= anchor) continue;
                    const Triple triple{i,j,k};
                    unrestricted[target][stratum(triple,anchor)].push_back(triple);
                    ++eligible;
                }
            }
        }
        std::uniform_int_distribution<U> sample(1,f.q-1);
        for (int calibration = 0; calibration < 4; ++calibration) {
            Point A;
            do {
                A = ulmer(f,u,d,f.pow(f.idx(sample(marking_rng)),p*p-1));
            } while (!(curve.fr(curve.fr(A)) == curve.add(A,T)));
            std::vector<F> labels;
            const F inverse_x = f.inv(A.x);
            for (const auto& point : points) {
                labels.push_back(f.mul(curve.add(A,point).x,inverse_x));
            }
            RowsByTarget matched(r);
            std::vector<std::array<int,16>> row_counts(r);
            int collision_classes = 0, relation_rows = 0, target_count = 0;
            for (int target = anchor + 1; target < r; ++target) {
                std::map<F,std::vector<Triple>> products;
                for (const auto& stratum_rows : unrestricted[target]) {
                    for (const auto& triple : stratum_rows) {
                        const F product = f.mul(f.mul(labels[triple[0]],labels[triple[1]]),labels[triple[2]]);
                        products[product].push_back(triple);
                    }
                }
                for (const auto& [key,rows] : products) {
                    if (rows.size() < 2) continue;
                    ++collision_classes;
                    for (const auto& row : rows) {
                        matched[target].push_back(row);
                        ++row_counts[target][stratum(row,anchor)];
                        ++relation_rows;
                    }
                }
                target_count += !matched[target].empty();
            }
            const auto observed = evaluate(curve,generator,points,matched,anchor,true);
            int control_rank = 0, control_identified = 0, control_min = r, control_max = 0;
            for (int trial = 0; trial < controls; ++trial) {
                RowsByTarget sampled(r);
                for (int target = anchor + 1; target < r; ++target) {
                    for (int bin = 0; bin < 16; ++bin) {
                        const int count = row_counts[target][bin];
                        if (count == 0) continue;
                        auto& rows = unrestricted[target][bin];
                        std::shuffle(rows.begin(),rows.end(),control_rng);
                        sampled[target].insert(sampled[target].end(),rows.begin(),rows.begin() + count);
                    }
                }
                const auto baseline = evaluate(curve,generator,points,sampled,anchor,false);
                control_rank += baseline.auxiliary_rank;
                control_identified += baseline.identified;
                control_min = std::min(control_min,baseline.identified);
                control_max = std::max(control_max,baseline.identified);
            }
            std::cout << p << ' ' << t << ' ' << r << ' ' << calibration << ' ' << eligible << ' '
                      << collision_classes << ' ' << relation_rows << ' ' << target_count << ' '
                      << observed.auxiliary_rank << ' ' << observed.identified << ' '
                      << observed.independently_identified << ' ' << control_rank << ' '
                      << control_identified << ' ' << control_min << ' ' << control_max << '\n';
        }
    }
}
