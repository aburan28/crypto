// Independent public finite-field check. No files, inputs or external libraries.
// Each pivot is a leading monomial of a polynomial in the moment ideal.
// Covering an entire homogeneous degree certifies the absence of nonzero zeros.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using U = std::uint64_t;
using Row = std::vector<U>;
constexpr U p = (U(1) << 61) - 1;
constexpr int variables = 5, limit = 18;

void check(bool ok, std::source_location loc = std::source_location::current()) {
    if (!ok) throw std::logic_error("moment check at line " + std::to_string(loc.line()));
}
U add(U x, U y) { return x+y < p ? x+y : x+y-p; }
U sub(U x, U y) { return x >= y ? x-y : x+p-y; }
U mul(U x, U y) {
    const __uint128_t z = __uint128_t(x)*y;
    return add(U(z) & p, U(z >> 61));
}
U power(U x, U n) {
    U y = 1;
    for (; n; n >>= 1, x = mul(x,x)) if (n & 1) y = mul(y,x);
    return y;
}
U inv(U x) {
    const U y = power(x, p-2);
    check(mul(x,y) == 1);
    return y;
}

// One preimage under ten squaring maps determines the odd traces by a
// second-order recurrence, with the first two traces at indices -1 and 1.
std::pair<Row,Row> fixtures() {
    U first = 0;
    for (int j = 0; j < 10; ++j) first = power(add(first,2), (p+1)/4);
    const U step = sub(mul(first,first),2);
    Row roots, lifts;
    U prev = first, x = first;
    for (int i = 0; i < 1024; ++i) {
        U y = x;
        for (int j = 0; j < 10; ++j) y = sub(mul(y,y),2);
        check(y == 0);
        roots.push_back(x);
        const U rhs = add(mul(x,sub(mul(x,x),3)), 0x54aa66b458b77ecULL);
        check(rhs != 0);
        if (power(rhs,(p-1)/2) == 1) lifts.push_back(x);
        U next = sub(mul(step,x),prev);
        prev = x;
        x = next;
    }
    std::sort(roots.begin(),roots.end());
    check(std::adjacent_find(roots.begin(),roots.end()) == roots.end());
    check(lifts.size() == 486);
    return {roots,lifts};
}

// Five radix-32 digits encode exponent vectors. Numeric order is lexicographic
// within each degree. Products below are formed only at degree <= limit.
using Key = unsigned;
constexpr Key unit(int i) { return 1U << (5*i); }
int exponent(Key m, int i) { return (m >> (5*i)) & 31U; }
int parity(Key m) { return (m ^ (m >> 10) ^ (m >> 20)) & 1; }
bool divides(Key q, Key m) {
    for (int i = 0; i < variables; ++i)
        if (exponent(q,i) > exponent(m,i)) return false;
    return true;
}
Key support(Key m) {
    Key mask = 0;
    for (int i = 0; i < variables; ++i) if (exponent(m,i)) mask |= 1U << i;
    return mask;
}
struct Index {
    std::array<std::vector<Key>,limit+1> mon;
    std::unordered_map<Key,std::size_t> pos;
    void enumerate(int d, int i, int left, Key m) {
        if (i == 0) {
            m += left;
            check(pos.emplace(m,mon[d].size()).second);
            mon[d].push_back(m);
            return;
        }
        for (int k = 0; k <= left; ++k) enumerate(d,i-1,left-k,m+k*unit(i));
    }
    Index() {
        for (int d = 0; d <= limit; ++d) {
            enumerate(d,variables-1,d,0);
            check(mon[d].size() == std::size_t((d+1)*(d+2)*(d+3)*(d+4)/24));
        }
    }
    Row product(const Row& f, int a, const Row& g, int b) const {
        check(a+b <= limit && f.size() == mon[a].size() && g.size() == mon[b].size());
        Row out(mon[a+b].size());
        for (std::size_t i = 0; i < f.size(); ++i) if (f[i])
            for (std::size_t j = 0; j < g.size(); ++j) if (g[j]) {
                U& c = out[pos.at(mon[a][i]+mon[b][j])];
                c = add(c,mul(f[i],g[j]));
            }
        return out;
    }
};
using Powers = std::array<Row,limit+1>;

// Compute all coefficients by summing the centered monomials pointwise,
// followed by the multinomial factor. Parity is checked on the result.
Powers moments(const Index& ix, U n) {
    const U scale = inv(n);
    std::array<Row,variables> basis;
    for (U t = 0; t < n; ++t) {
        U x = sub(t,mul(n-1,inv(2))), y = 1;
        for (Row& column : basis) {
            y = mul(y,x);
            column.push_back(y);
        }
    }
    for (Row& column : basis) {
        U sum = 0;
        for (U v : column) sum = add(sum,v);
        for (U& v : column) v = sub(v,mul(scale,sum));
    }
    Row fac(limit+1,1), rec(limit+1,1);
    for (int i = 1; i <= limit; ++i) {
        fac[i] = mul(fac[i-1],i);
        rec[i] = inv(fac[i]);
    }
    Powers out;
    std::vector<Row> previous(1,Row(n,1));
    for (int d = 1; d <= limit; ++d) {
        std::vector<Row> current;
        current.reserve(ix.mon[d].size());
        for (Key m : ix.mon[d]) {
            int v = 0;
            while (!exponent(m,v)) ++v;
            const Row& old = previous[ix.pos.at(m-unit(v))];
            Row& value = current.emplace_back(n);
            U sum = 0;
            for (std::size_t t = 0; t < n; ++t) {
                value[t] = mul(old[t],basis[v][t]);
                sum = add(sum,value[t]);
            }
            check(!parity(m) || sum == 0);
            U coeff = mul(scale,fac[d]);
            for (int j = 0; j < variables; ++j) coeff = mul(coeff,rec[exponent(m,j)]);
            out[d].push_back(mul(sum,coeff));
        }
        previous.swap(current);
    }
    return out;
}
Row centered(const Row& set) {
    U sum = 0;
    for (U x : set) sum = add(sum,x);
    const U scale = inv(set.size()), mean = mul(scale,sum);
    Row y(limit+1);
    for (U x : set) {
        U z = scale;
        for (U& moment : y) {
            moment = add(moment,z);
            z = mul(z,sub(x,mean));
        }
    }
    check(y[0] == 1 && y[1] == 0 && y[2] != 0);
    return y;
}
using Forms = std::array<std::vector<Row>,limit+1>;
Forms equations(const Index& ix, const Powers& m, const Row& y) {
    auto diff = [](U a, Row f, U b, const Row& g) {
        check(f.size() == g.size());
        for (std::size_t i = 0; i < f.size(); ++i) f[i] = sub(mul(a,f[i]),mul(b,g[i]));
        return f;
    };
    Powers even;
    even[0] = {1};
    for (int d = 2; d <= limit; d += 2)
        even[d] = ix.product(even[d-2],d-2,m[2],2);
    Forms forms;
    for (int d = 4; d <= limit; d += 2)
        forms[d].push_back(diff(power(y[2],d/2),m[d],y[d],even[d]));
    if (y[3] == 0) {
        for (int d = 3; d <= limit; d += 2) {
            check(y[d] == 0);
            forms[d].push_back(m[d]);
        }
    } else {
        forms[6].push_back(diff(power(y[2],3),ix.product(m[3],3,m[3],3),
                                power(y[3],2),even[6]));
        for (int d = 5; d <= limit; d += 2)
            forms[d].push_back(diff(mul(y[3],power(y[2],(d-3)/2)),m[d],y[d],
                                    ix.product(m[3],3,even[d-3],d-3)));
    }
    return forms;
}

// Rules encode lead = tail, always decreasing in lexicographic order. A
// candidate normal form may be computed with any applicable rule. Differences
// between candidates are critical pairs and also belong to the ideal.
struct Rule {
    Key lead;
    std::vector<std::pair<Key,U>> tail;
};
struct Block {
    std::vector<Key> columns;
    std::vector<Row> pivots;
    std::size_t count = 0;
    void insert(Row row) {
        for (std::size_t j = row.size(); j-- > 0;) {
            U k = row[j];
            if (!k) continue;
            Row& pivot = pivots[j];
            if (pivot.empty()) {
                row.resize(j+1);
                U s = inv(k);
                for (U& x : row) x = mul(x,s);
                pivot = std::move(row);
                ++count;
                return;
            }
            for (std::size_t i = 0; i < j; ++i) row[i] = sub(row[i],mul(k,pivot[i]));
        }
    }
    void extend(std::vector<Rule>& rules) const {
        for (std::size_t j = 0; j < pivots.size(); ++j) if (!pivots[j].empty()) {
            Rule rule{columns[j],{}};
            for (std::size_t i = 0; i < j; ++i)
                if (pivots[j][i]) rule.tail.emplace_back(columns[i],p-pivots[j][i]);
            rules.push_back(std::move(rule));
        }
    }
};
struct Reduction {
    int column = -1;
    std::vector<const Rule*> choices;
    Row result;
    void accumulate(Row& out, U scale) const {
        if (column >= 0) out[column] = add(out[column],scale);
        else {
            check(result.size() == out.size());
            for (std::size_t j = 0; j < result.size(); ++j)
                out[j] = add(out[j],mul(scale,result[j]));
        }
    }
};
struct Evidence {
    std::size_t inherited = 0, pairs = 0, added = 0;
};
Evidence degree(const Index& ix, int d, const std::vector<Row>& forms,
                std::vector<Rule>& rules) {
    Evidence ev;
    std::array<Block,2> blocks;
    const auto& mon = ix.mon[d];
    std::vector<Reduction> red(mon.size());
    // Multiples sharing a variable in their multipliers differ by a multiple
    // of a lower-degree relation. One representative per connected component
    // suffices. Greedy coverage can retain extra representatives.
    for (std::size_t i = 0; i < mon.size(); ++i) {
        const Key m = mon[i];
        Key covered = 0;
        for (const Rule& g : rules) if (divides(g.lead,m)) {
            const Key bits = support(m-g.lead);
            check(bits != 0);
            if (!(bits & covered)) red[i].choices.push_back(&g);
            covered |= bits;
        }
        if (red[i].choices.empty()) {
            auto& cols = blocks[parity(m)].columns;
            red[i].column = int(cols.size());
            cols.push_back(m);
        } else ++ev.inherited;
    }
    for (auto& block : blocks) block.pivots.resize(block.columns.size());
    for (std::size_t i = 0; i < mon.size(); ++i) {
        const Key m = mon[i];
        Block& block = blocks[parity(m)];
        bool first = true;
        for (const Rule* g : red[i].choices) {
            Row row(block.columns.size());
            const Key shift = m-g->lead;
            for (auto [key,c] : g->tail) {
                const Key term = key+shift;
                check(term < m && parity(term) == parity(m));
                red[ix.pos.at(term)].accumulate(row,c);
            }
            if (first) {
                red[i].result = std::move(row);
                first = false;
            } else {
                for (std::size_t j = 0; j < row.size(); ++j)
                    row[j] = sub(row[j],red[i].result[j]);
                block.insert(std::move(row));
                ++ev.pairs;
            }
        }
    }
    for (const Row& f : forms) {
        check(f.size() == mon.size());
        Row row(blocks[0].columns.size());
        for (std::size_t i = 0; i < mon.size(); ++i) if (f[i]) {
            check(parity(mon[i]) == 0);
            red[i].accumulate(row,f[i]);
        }
        blocks[0].insert(std::move(row));
    }
    for (const auto& block : blocks) {
        ev.added += block.count;
        block.extend(rules);
    }
    return ev;
}
U evaluate(Key key, U n) {
    // At t^2+t the centered coefficient vector is (n,1,0,0,0).
    return key >= unit(2) ? 0 : power(n,exponent(key,0));
}
void verify(const Index& ix, const std::string& name, const Row& set, bool positive) {
    Row y = centered(set);
    check((y[3] == 0) == (name == "full"));
    Forms forms = equations(ix,moments(ix,set.size()),y);
    std::vector<Rule> rules;
    for (int d = 3; d <= limit; ++d) {
        const auto& mon = ix.mon[d];
        if (positive) for (const Row& f : forms[d]) {
            U value = 0;
            for (std::size_t i = 0; i < mon.size(); ++i)
                value = add(value,mul(f[i],evaluate(mon[i],set.size())));
            check(value == 0);
        }
        const auto ev = degree(ix,d,forms[d],rules);
        const auto rank = ev.inherited+ev.added;
        check(rank <= mon.size());
        if (positive) for (const Rule& g : rules) {
            U val = 0;
            for (auto [m,c] : g.tail) val = add(val,mul(c,evaluate(m,set.size())));
            check(val == evaluate(g.lead,set.size()));
        }
        std::cout << name << ',' << set.size() << ',' << y[2] << ',' << y[3] << ','
                  << d << ',' << mon.size() << ',' << ev.inherited << ',' << ev.pairs
                  << ',' << forms[d].size() << ',' << ev.added << ',' << rank << ','
                  << mon.size()-rank << '\n';
        if (rank == mon.size()) {
            check(!positive);
            return;
        }
    }
    check(positive);
}
} // namespace

int main() {
    const auto [roots,lifts] = fixtures();
    const Index ix;
    std::cout << std::unitbuf
              << "set,n,y2,y3,degree,columns,inherited,pairs,forms,new_pivots,rank_lower,defect_upper\n";
    verify(ix,"full",roots,false);
    verify(ix,"lifting",lifts,false);
    Row positive;
    for (U t = 0; t < 23; ++t) positive.push_back(t*t+t);
    verify(ix,"quadratic_control",positive,true);
}
