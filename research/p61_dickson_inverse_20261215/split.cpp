// Fixed finite controls only. Compare products across a 3+4 split with
// direct extension-group sign sums. The reciprocal matrices keep the
// actual scale of every product, not its per-entry monic normalization.
#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <source_location>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using std::array;
using std::string;
using std::vector;
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("split check failed at line " + std::to_string(at.line()));
}
int p, b;
vector<int> inv, root;
int mod(int v) {
    v %= p;
    return v < 0 ? v + p : v;
}
int rhs(int x) { return mod((x * x % p - 3) * x + b); }
bool prime(int x) {
    for (int i = 2; i*i <= x; ++i) if (x % i == 0) return false;
    return true;
}
void prepare() {
    inv.assign(p, 0);
    root.assign(p, -1);
    root[0] = 0;
    for (int i = 1; i < p; ++i) {
        inv[i] = i == 1 ? 1 : p - (p / i) * inv[p % i] % p;
        check(i * inv[i] % p == 1);
        root[i * i % p] = i;
    }
    check(root[p - 1] == -1);
}
struct F {
    int a, c; // a+c*i, i^2=-1
    F(int x = 0, int y = 0): a(mod(x)), c(mod(y)) {}
    bool operator==(const F&) const = default;
    F operator-() const { return {-a, -c}; }
    F operator+(F x) const { return {a+x.a, c+x.c}; }
    F operator-(F x) const { return {a-x.a, c-x.c}; }
    F operator*(F x) const { return {a*x.a-c*x.c, a*x.c+c*x.a}; }
    F inverse() const {
        int n = mod(a*a + c*c);
        check(n);
        return {a * inv[n], -c * inv[n]};
    }
};
struct Point {
    F x, y;
    bool infinity = true;
    Point negative() const { return {x, -y, infinity}; }
    array<int,4> key() const {
        return {infinity ? -1 : x.a, x.c, y.a, y.c};
    }
};
Point plus(Point a, Point u) {
    if (a.infinity) return u;
    if (u.infinity) return a;
    if (a.x == u.x && a.y == -u.y) return {};
    F slope;
    if (a.x == u.x) {
        check(a.y == u.y);
        slope = (F(3)*a.x*a.x - F(3)) * (a.y+a.y).inverse();
    } else {
        slope = (a.y-u.y) * (a.x-u.x).inverse();
    }
    F x = slope*slope - a.x - u.x;
    F y = slope*(a.x-x)-a.y;
    check(y*y == x*x*x - F(3)*x + F(b));
    return {x, y, false};
}
using Points = vector<Point>;
Points sign_classes(const Points& base, const string& word) {
    // Fix the first sign, so a pair of opposite sign strings has one
    // representative even when its point is the identity.
    Points sums{base[word[0]-'0']};
    for (size_t j = 1; j < word.size(); ++j) {
        const auto& x = base[word[j]-'0'];
        Points next;
        for (const Point& v : sums) {
            next.push_back(plus(v, x));
            next.push_back(plus(v, x.negative()));
        }
        sums.swap(next);
    }
    check(sums.size() == (1u << (word.size()-1)));
    return sums;
}
using Frequency = std::map<array<int,4>, int>;
Frequency frequencies(const Points& sums) {
    Frequency f;
    for (const Point& v : sums) {
        ++f[v.key()];
        ++f[v.negative().key()];
    }
    return f;
}
int dot(const Frequency& x, const Frequency& y) {
    int total = 0;
    for (auto& [v,n] : x) {
        auto it = y.find(v);
        if (it != y.end()) total += n * it->second;
    }
    return total;
}

// Affine chart Z=1. Keep all slots through formal degree 64, including
// trailing zeros from roots at infinity.
using Poly = array<F,65>;
void extend(Poly& a, int degree, const array<F,3>& q, int step) {
    check(degree + step <= 64);
    for (int j = degree + step; j >= 0; --j) {
        F c;
        for (int i = 0; i <= step && i <= j; ++i)
            if (j-i <= degree) c = c + a[j-i] * q[i];
        a[j] = c;
    }
}
array<F,3> quadratic(Point s, Point u) {
    // Homogeneous Semaev quadratic at (x:1) or (1:0).
    if (s.infinity && u.infinity) return {1,0,0};
    if (s.infinity || u.infinity) {
        F x = s.infinity ? u.x : s.x;
        return {x*x, F(-2)*x, 1};
    }
    F sum = s.x+u.x, diff = s.x-u.x, prod = s.x*u.x;
    F c = prod+F(3);
    return {c*c-F(4)*F(b)*sum, F(-2)*(sum*(prod-F(3))+F(2*b)), diff*diff};
}
Poly resultant(const Points& left, const Points& right) {
    check(left.size()==4 && right.size()==8);
    Poly g{};
    g[0] = 1;
    int deg = 0;
    for (Point s : left) for (Point u : right) {
        extend(g, deg, quadratic(s,u), 2);
        deg += 2;
    }
    check(deg == 64);
    return g;
}
int order(const Poly& g, int x) {
    // Repeated synthetic division works even with multiplicity >= p.
    array<int,65> a{};
    for (int j=0; j<=64; ++j) {
        check(g[j].c == 0);
        a[j] = g[j].a;
    }
    for (int k = 0; k < 64; ++k) {
        int rem = a[64-k];
        for (int j = 63-k; j >= 0; --j) {
            int t = (a[j] + x * rem) % p;
            a[j] = rem;
            rem = t;
        }
        if (rem) return k;
    }
    check(a[0] != 0);
    return 64;
}
struct Seven {
    Poly form{};
    int degree = 0, ways = 5040;
    vector<int> by_x;
    Seven(const string& word, const Points& base): by_x(p) {
        form[0] = 1;
        int inf = 0;
        for (Point v : sign_classes(base, word)) {
            if (v.infinity) {
                ++inf;
                continue;
            }
            if (v.x.c == 0) ++by_x[v.x.a];
            extend(form, degree++, {-v.x,1,0}, 1);
        }
        check(inf+degree == 64 && form[degree] == 1);
        for (F t : form) check(t.c == 0);
        array<int,4> counts{};
        for (char c : word) ways /= ++counts[c-'0'];
        if (word.front()==word.back()) ways=0; // omit constants from global hits
        for (int x = 0; x < p; ++x)
            if (by_x[x]) check(order(form,x) == by_x[x]);
    }
    int eval(int x) const {
        int value = 0;
        for (int j=degree; j>=0; --j) value = (value*x+form[j].a) % p;
        check((value==0) == (by_x[x]!=0));
        return value;
    }
};
vector<string> words(int n) {
    vector<string> all{""};
    for (int l=0; l<n; ++l) {
        vector<string> next;
        for (const auto& t : all)
            for (char c=t.empty()?'0':t.back(); c<='3'; ++c) next.push_back(t+c);
        all.swap(next);
    }
    return all;
}
string sorted(string s) {
    std::sort(s.begin(), s.end());
    return s;
}
struct Entry {
    size_t index;
    int inverse_scale;
};
using Matrix = array<array<int,19>,19>;
template<size_t rows, size_t cols>
int rank(array<array<int,cols>,rows> m) {
    size_t pivots = 0;
    for (size_t col=0; col<cols && pivots<rows; ++col) {
        size_t i = pivots;
        while (i<rows && !m[i][col]) ++i;
        if (i==rows) continue;
        std::swap(m[pivots],m[i]);
        int scale = inv[m[pivots][col]];
        for (size_t j=col; j<cols; ++j) m[pivots][j] = m[pivots][j]*scale % p;
        for (i=pivots+1; i<rows; ++i) {
            int v = m[i][col];
            for (size_t j=col; j<cols; ++j) m[i][j] = mod(m[i][j] - v*m[pivots][j]);
        }
        ++pivots;
    }
    return pivots;
}

void fixture(const vector<int>& xs, int lifts, std::ostream& grams,
             std::ostream& ranks, std::ostream& wide) {
    Points base;
    for (int x : xs) {
        int f = rhs(x);
        F y = root[f] >= 0 ? F(root[f]) : F(0,root[p-f]);
        check(y*y == F(f) && f != 0);
        base.push_back({x,y,false});
    }
    const auto triples = words(3), quads = words(4);
    check(triples.size()==20 && quads.size()==35);
    std::map<string,Points> sums;
    for (const auto& t : triples) sums[t] = sign_classes(base,t);
    for (const auto& t : quads) sums[t] = sign_classes(base,t);
    std::map<string,Frequency> freq;
    for (const auto& t : quads) freq[t] = frequencies(sums.at(t));
    std::map<string,size_t> id;
    vector<Seven> all;
    int mass = 0;
    for (const auto& t : words(7)) {
        id[t] = all.size();
        all.emplace_back(t,base);
        mass += all.back().ways;
    }
    check(all.size()==120 && mass==(1<<14)-4);
    // Each of the 700 products is checked coefficient by coefficient
    // against the unsplit seven-letter form, up to a nonzero scale.
    std::map<string,Entry> entries;
    std::map<string,Poly> raw;
    for (const string& i : triples) for (const string& u : quads) {
        const size_t k = id.at(sorted(i+u));
        const Seven& m = all[k];
        Poly g = resultant(sums.at(i), sums.at(u));
        F c = g[m.degree];
        check(c.c == 0 && c.a != 0);
        for (int j=0; j<=64; ++j) check(g[j] == c*m.form[j]);
        entries[i+u] = {k, inv[c.a]};
        raw[i+u] = g;
    }
    using Grid = array<array<Entry,19>,19>;
    array<Grid,4> grids{};
    for (int d=0; d<4; ++d) {
        char tag = char('0'+d);
        vector<string> labels;
        for (const auto& i : triples) if (i != string(3,tag)) labels.push_back(i);
        check(labels.size()==19);
        Matrix mult{}, dots{};
        for (int i=0; i<19; ++i) for (int j=0; j<19; ++j) {
            string a = sorted(labels[i]+tag), u = sorted(labels[j]+tag);
            string key = labels[i]+u;
            grids[d][i][j] = entries.at(key);
            mult[i][j] = order(raw.at(key),xs[d]);
            dots[i][j] = dot(freq.at(a),freq.at(u));
            check(2*mult[i][j] == dots[i][j]);
        }
        for (int i=0; i<19; ++i) for (int j=0; j<19; ++j) {
            bool strict = 2*mult[i][j] < mult[i][i]+mult[j][j];
            check(strict == (freq.at(sorted(labels[i]+tag)) != freq.at(sorted(labels[j]+tag))));
            grams<<p<<','<<b<<','<<lifts<<','<<d<<','<<i<<','<<j<<','
                 <<mult[i][j]<<','<<dots[i][j]<<','<<int(strict)<<'\n';
        }
    }
    // Retain all triple rows. Exclude only the four constant quadruple
    // columns, so all 620 cells are nonconstant seven-letter inputs.
    array<array<Entry,31>,20> rectangle{};
    for (size_t i=0; i<triples.size(); ++i) {
        size_t j = 0;
        for (const auto& u : quads)
            if (u.front()!=u.back()) rectangle[i].at(j++) = entries.at(triples[i]+u);
        check(j==31);
    }
    for (int x=0; x<p; ++x) if (root[rhs(x)] >= 0) {
        vector<int> values;
        int hits = 0;
        for (const auto& m : all) {
            int z = m.eval(x);
            values.push_back(inv[z]);
            if (!z) hits += m.ways;
        }
        auto reciprocal = [&](Entry e) {
            check(all[e.index].ways && values[e.index]);
            return e.inverse_scale * values[e.index] % p;
        };
        ranks<<p<<','<<b<<','<<lifts<<','<<x<<','<<hits;
        for (const auto& grid : grids) {
            int r = -1;
            if (!hits) {
                Matrix m{};
                for (int i=0; i<19; ++i) for (int j=0; j<19; ++j)
                    m[i][j] = reciprocal(grid[i][j]);
                r = rank(m);
            }
            ranks<<','<<r;
        }
        ranks<<'\n';
        if (!hits) {
            array<array<int,31>,20> m{};
            for (int i=0; i<20; ++i) for (int j=0; j<31; ++j)
                m[i][j] = reciprocal(rectangle[i][j]);
            wide<<p<<','<<b<<','<<lifts<<','<<x<<','<<rank(m)<<'\n';
        }
    }
}
} // namespace

int main() {
    std::ofstream grams("grams.csv"), ranks("ranks.csv"), wide("wide.csv");
    check(grams && ranks && wide);
    grams<<"p,b,lifts,d,i,j,multiplicity,dot,strict\n";
    ranks<<"p,b,lifts,z,hits,r0,r1,r2,r3\n";
    wide<<"p,b,lifts,z,rank\n";
    int curves = 0;
    for (p=31; p<=1023; p+=16) if (prime(p)) {
        prepare();
        vector<int> xs;
        for (int x=0; x<p; ++x) if (mod(mod(x*x-2)*mod(x*x-2)-2)==0) xs.push_back(x);
        check(xs.size()==4);
        for (int lifts : {2,4}) {
            for (b=1; b<p; ++b) {
                if (b==2 || b==p-2) continue;
                bool bad = false;
                for (int x=0; x<p; ++x) if (rhs(x)==0) { bad=true; break; }
                if (bad) continue;
                int count=0;
                for (int x : xs) count += root[rhs(x)] >= 0;
                if (count!=lifts) continue;
                fixture(xs,lifts,grams,ranks,wide);
                ++curves;
                break;
            }
        }
    }
    grams.flush();
    ranks.flush();
    wide.flush();
    check(curves && grams && ranks && wide);
}
