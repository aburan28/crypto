// Deterministic finite checks for the geometric collision bound in PROOF_NOTE.md.
// Only the small fixtures below. No timing, scalar input, or target search.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <string_view>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Count = std::uint64_t;
using Row = std::array<int, 4>;
using Point = std::pair<int, int>;
constexpr Point O{-1, -1};

void require(bool ok, const char* why) {
    if (!ok) throw std::logic_error(why);
}
Count choose(int n, int k) {
    Count v = 1;
    for (int i = 1; i <= k; ++i) v = v * (n - i + 1) / i;
    return v;
}
Count power(Count a, int n) {
    Count v = 1;
    for (int i = 0; i < n; ++i) v *= a;
    return v;
}

struct Curve {
    int p, a, b;
    std::vector<Point> points{O};
    std::vector<std::vector<int>> lifts, sum;
    int mod(int x) const { return (x % p + p) % p; }
    int inverse(int x) const {
        for (int y = 1; y < p; ++y)
            if (mod(x * y) == 1) return y;
        throw std::logic_error("inversion of zero");
    }
    Point add(Point u, Point v) const {
        if (u == O) return v;
        if (v == O) return u;
        const auto [x, y] = u;
        const auto [z, w] = v;
        if (x == z && mod(y + w) == 0) return O;
        const int slope = x == z ? mod((3*x*x + a)*inverse(2*y))
                                 : mod((w-y)*inverse(z-x));
        const int t = mod(slope*slope - x - z);
        return {t, mod(slope*(x-t) - y)};
    }
    Curve(int prime, int linear, int constant)
        : p(prime), a(linear), b(constant), lifts(p) {
        require(mod(4*a*a*a + 27*b*b) != 0, "singular fixture");
        std::map<Point, int> index{{O, 0}};
        for (int x = 0; x < p; ++x)
            for (int y = 0; y < p; ++y)
                if (mod(y*y - x*x*x - a*x - b) == 0) {
                    lifts[x].push_back(points.size());
                    index[{x, y}] = points.size();
                    points.emplace_back(x, y);
                }
        for (Point u : points) {
            sum.emplace_back();
            for (Point v : points) sum.back().push_back(index.at(add(u, v)));
        }
    }
    std::vector<int> roots() const {
        std::vector<int> t;
        for (int x = 0; x < p; ++x)
            if (mod((x*x-2)*(x*x-2)-2) == 0) t.push_back(x);
        require(t.size() == 4 && t.front() != 0, "expected a split D4 fibre");
        return t;
    }
};

// A label multiset stands for all permutations of its 2m positions.
// The sign enumeration below retains multiplicities within each label.
struct Multiset {
    Row count;
    Count permutations;
    Count exceptional = 0;
};
std::vector<Multiset> multisets(int n) {
    std::vector<Multiset> result;
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= n-i; ++j)
            for (int k = 0; k <= n-i-j; ++k)
                result.push_back({{i, j, k, n-i-j-k},
                                  choose(n,i)*choose(n-i,j)*choose(n-i-j,k)});
    return result;
}

struct Counts { Count pairable = 0, other = 0; };
Counts sign_count(const Curve& e, const Row& x, const Row& copies) {
    Counts z;
    const auto visit = [&](auto&& recur, int i, Point acc, Count weight, bool paired) -> void {
        if (i == 4) {
            if (acc == O) (paired ? z.pairable : z.other) += weight;
            return;
        }
        const int k = copies[i];
        const auto& fibre = e.lifts[x[i]];
        if (k == 0) return recur(recur, i+1, acc, weight, paired);
        if (fibre.empty()) return;
        // y=0 gives one actual leaf. Two copies can pair with each other.
        if (fibre.size() == 1) {
            if (k % 2) acc = e.add(acc, e.points[fibre[0]]);
            return recur(recur, i+1, acc, weight, paired && k%2 == 0);
        }
        for (int j = 0; j <= k; ++j) {
            Point next = acc;
            for (int h = 0; h < k; ++h)
                next = e.add(next, e.points[fibre[h < j]]);
            recur(recur, i+1, next, weight*choose(k,j), paired && 2*j == k);
        }
    };
    visit(visit, 0, O, 1, true);
    return z;
}

void check_rows(int m) {
    std::set<Row> rows;
    const auto visit = [&](auto&& recur, int left, int lo, Row row) -> void {
        if (left == 0) { rows.insert(row); return; }
        for (int j = lo; j < 8; ++j) {
            Row next = row;
            next[j/2] += j%2 ? -1 : 1;
            recur(recur, left-1, j, next);
        }
    };
    visit(visit, m, 0, Row{});
    Count total = 0;
    for (int w = m%2; w <= m; w += 2) {
        Count predicted = w == 0;
        for (int j = 1; j <= std::min(w,4); ++j)
            predicted += power(2,j)*choose(4,j)*choose(w-1,j-1);
        const Count actual = std::count_if(rows.begin(), rows.end(), [w](Row z) {
            int norm = 0;
            for (int a : z) norm += std::abs(a);
            return norm == w;
        });
        require(predicted == actual, "coefficient shell");
        total += predicted;
    }
    require(total == rows.size(), "coefficient union");
}

void control(const Curve& e, bool shift, int m) {
    const auto labels = e.a && e.b ? e.roots() : std::vector<int>{0,1,2,3};
    const int n = 2*m;
    auto cells = multisets(n);
    const Count degree = m * power(4,m);
    Count pair_bound = power(8,m);
    for (int j = 1; j < n; j += 2) pair_bound *= j;
    const int params = shift ? e.p : e.p-1;
    Count energy_total = 0, branch = 0, other_total = 0, support_total = 0;
    Count empty = 0, variance_sum = 0;
    for (int v = shift ? 0 : 1; v < e.p; ++v) {
        const int s = shift ? 0 : e.inverse(v*v);
        Row x;
        std::vector<int> base;
        for (int i = 0; i < 4; ++i) {
            x[i] = e.mod(shift ? v+labels[i] : s*labels[i]);
            const auto& lifts = e.lifts[x[i]];
            branch += lifts.size() == 1;
            base.insert(base.end(), lifts.begin(), lifts.end());
        }
        const int f = static_cast<int>(base.size());
        variance_sum += (f-4)*(f-4);
        Count paired = 0, other = 0;
        for (auto& cell : cells) {
            const auto c = sign_count(e, x, cell.count);
            paired += c.pairable * cell.permutations;
            other += c.other * cell.permutations;
            cell.exceptional += c.other;
        }
        require(paired <= pair_bound, "pairing bound");
        std::vector<Count> all(e.points.size()), generic(all);
        all[0] = generic[0] = 1;
        for (int k = 0; k < m; ++k) {
            std::vector<Count> next(all.size()), chord(all.size());
            for (std::size_t i = 0; i < all.size(); ++i)
                for (int leaf : base) {
                    const int j = e.sum[i][leaf];
                    next[j] += all[i];
                    if (!k || (i && e.points[i].first != e.points[leaf].first))
                        chord[j] += generic[i];
                }
            all.swap(next);
            generic.swap(chord);
        }
        const Count energy = std::inner_product(all.begin(),all.end(),all.begin(),Count{});
        require(energy == paired + other, "ordered energy mismatch");
        require(std::accumulate(all.begin(), all.end(), Count{}) == power(f,m), "mass");
        const Count mass = std::accumulate(generic.begin(),generic.end(),Count{});
        const Count support = std::count_if(generic.begin(),generic.end(),
                                             [](Count a){ return a != 0; });
        require(!generic[0] && mass >= f*power(std::max(f-2,0),m-1), "generic mass");
        require(mass*mass <= energy*support, "generic support");
        energy_total += energy;
        other_total += other;
        support_total += support;
        empty += support == 0;
    }
    Count max_other = 0;
    for (const auto& cell : cells) max_other = std::max(max_other,cell.exceptional);
    const Count bound = (shift ? 1 : 2)*degree;
    require(max_other <= bound, "per-tuple degree exceeded");
    require(energy_total <= params*pair_bound + power(4,n)*bound, "mean energy");
    int root = 1;
    while (root*root < e.p) ++root;
    require(variance_sum <= Count(4*params + 12*(shift ? 5*root : 11*root+5)), "variance");
    std::cout << e.p << ',' << e.a << ',' << e.b << ',' << (shift ? "shift" : "scale")
              << ',' << m << ',' << params << ',' << cells.size() << ',' << branch
              << ',' << max_other << ',' << bound << ',' << other_total << ',' << energy_total
              << ',' << support_total << ',' << empty << ',' << variance_sum << '\n';
}

// Compare all words with chord-only words directly in cyclic groups.
// Neither recurrence assumes the ordering lemma or replaces a word.
struct OrderCounts {
    Count bases = 0, represented = 0, chord = 0, pure_only = 0;
    void check(int r, Row labels) {
        std::vector<int> leaves;
        std::vector<Count> pure(r), all(r), generic(r), next(r), legal(r);
        for (int a : labels) {
            require(a > 0 && 2*a < r, "invalid representative");
            for (int x : {a,r-a}) {
                leaves.push_back(x);
                ++pure[7*x%r];
            }
        }
        all[0] = generic[0] = 1;
        for (int k = 0; k < 7; ++k) {
            std::fill(next.begin(), next.end(), 0);
            std::fill(legal.begin(), legal.end(), 0);
            for (int i = 0; i < r; ++i) {
                if (all[i] == 0) continue;
                for (int x : leaves) {
                    const int j = (i+x)%r;
                    next[j] += all[i];
                    if (k == 0 || (i != 0 && i != x && j != 0))
                        legal[j] += generic[i];
                }
            }
            all.swap(next);
            generic.swap(legal);
        }
        require(std::accumulate(all.begin(),all.end(),Count{}) == power(8,7), "word mass");
        require(generic[0] == 0, "identity in chord support");
        ++bases;
        for (int i = 1; i < r; ++i) {
            require(all[i] >= pure[i] && all[i] >= generic[i], "word count");
            if (!all[i]) continue;
            ++represented;
            if (generic[i]) ++chord;
            if (all[i] == pure[i]) ++pure_only;
            require((generic[i] > 0) == (all[i] > pure[i]), "ordering counterexample");
        }
    }
    void print(int r) const {
        std::cout << r << ',' << bases << ',' << represented << ',' << chord
                  << ',' << pure_only << '\n';
    }
};

void ordering() {
    std::cout << "prime_order,bases,represented_nonzero,chord_nonzero,pure_only_nonzero\n";
    OrderCounts small, sparse, large;
    for (int i = 1; i <= 27; ++i)
        for (int j = i+1; j <= 28; ++j)
            for (int k = j+1; k <= 29; ++k)
                for (int l = k+1; l <= 30; ++l)
                    small.check(61, {i,j,k,l});
    require(small.bases == choose(30,4), "incomplete sweep");
    sparse.check(257, {1,2,3,4});
    sparse.check(257, {1,4,16,64});
    large.check(1009, {1,7,49,343});
    require(sparse.pure_only + large.pure_only > 0, "missing exception control");
    small.print(61);
    sparse.print(257);
    large.print(1009);
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--ordering") {
        ordering();
        return 0;
    }
    require(argc == 1, "expected no argument or --ordering");
    std::cout << "p,A,B,family,m,parameters,multisets,branch_fibres,max_nonpaired_per_tuple,"
                 "degree_budget,nonpaired_ordered,total_energy,total_generic_support,"
                 "empty_parameters,sum_size_deviation_squared\n";
    for (int m : {2,3,7}) {
        check_rows(m);
        for (const Curve& e : {Curve(31,-3,5),Curve(47,-3,5),Curve(17,0,1),Curve(13,1,0)}) {
            if (e.a && e.b) control(e, false, m);
            control(e, true, m);
        }
    }
}
