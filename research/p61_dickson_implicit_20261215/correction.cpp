// Exact small-curve check of the marked rational coordinate correction.
// Input: the complete fixed tuple ledger, one row per abscissa multiset.
// Positive integer weights only. Even the total weighted mass at length
// seven is at most (2*(1+2+3+4))^7 = 1,280,000,000.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <source_location>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Z = std::int64_t;
using Counts = std::vector<Z>;
using Series = std::array<Z, 8>;
using Ledger = std::array<Counts, 8>;
constexpr Series fact{1, 1, 2, 6, 24, 120, 720, 5040};
Z choose(int n, int k) { return fact[n] / (fact[k] * fact[n - k]); }
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("correction check failed at line " + std::to_string(at.line()));
}

struct Point {
    int x, y;
    bool operator==(const Point&) const = default;
};
struct Group {
    int p, b;
    std::vector<Point> points{{-1, 0}}; // identity first
    std::vector<int> squares, nonsquares;
    bool two_torsion = false;
    int mod(int x) const { return (x % p + p) % p; }
    Group(int prime, int constant): p(prime), b(constant) {
        for (int x = 0; x < p; ++x) {
            int f = mod(x * x * x - 3 * x + b);
            two_torsion |= f == 0;
            int count = 0;
            for (int y = 0; y < p; ++y) {
                if (mod(y * y) != f) continue;
                points.push_back({x, y});
                ++count;
            }
            (count ? squares : nonsquares).push_back(x);
        }
    }
    int order() const { return int(points.size()); }
    int index(Point q) const {
        auto it = std::find(points.begin(), points.end(), q);
        check(it != points.end());
        return int(it - points.begin());
    }
    int opposite(int i) const {
        Point a = points[i];
        return index({a.x, mod(-a.y)});
    }
    int sum(int i, int j) const {
        if (!i || !j) return i + j;
        Point a = points[i], c = points[j];
        bool tangent = a.x == c.x;
        if (tangent && mod(a.y + c.y) == 0) return 0;
        int num = tangent ? 3 * a.x * a.x - 3 : c.y - a.y;
        int den = tangent ? 2 * a.y : c.x - a.x;
        check(mod(den) != 0);
        int slope = 0;
        while (slope < p && mod(slope * den - num) != 0) ++slope;
        check(slope < p);
        int x = mod(slope * slope - a.x - c.x);
        return index({x, mod(slope * (a.x - x) - a.y)});
    }
};
struct Letter { int point; Z weight; };
using Alphabet = std::vector<Letter>;
Alphabet select(const Group& g, int x0, int x1, int offset, bool weighted) {
    Alphabet letters;
    for (int axis = 0; axis < 2; ++axis) {
        for (int i = 1; i < g.order(); ++i)
            if (g.points[i].x == (axis ? x1 : x0))
                letters.push_back({i, weighted ? offset + axis + 1 : 1});
        check(int(letters.size()) == 2 * (axis + 1));
    }
    return letters;
}
Ledger empty(int n) {
    Ledger t;
    for (auto& row : t) row.resize(n);
    t[0][0] = 1;
    return t;
}
// Independent direct walk, on the rational group or on its twist.
Ledger walk(const Group& g, const Alphabet& letters) {
    Ledger a = empty(g.order());
    for (int j = 1; j <= 7; ++j)
        for (int i = 0; i < g.order(); ++i)
            for (auto [u, w] : letters)
                a[j][g.sum(i, u)] += w * a[j - 1][i];
    return a;
}
// A formal zero has equally many occurrences of both signs on each axis.
// Any additional return has a nonzero signed vector in the kernel.
int first_relation(const Ledger& t) {
    for (int m = 1; m <= 7; ++m) {
        Z formal = 0;
        if (m % 2 == 0) {
            for (int i = 0; i <= m / 2; ++i) {
                Z den = fact[i] * fact[m / 2 - i];
                formal += fact[m] / (den * den);
            }
        }
        check(t[m][0] >= formal);
        if (t[m][0] != formal) return m;
    }
    return 0;
}

struct Input {
    std::array<Ledger, 2> geometric;
    int tuples = 0;
    explicit Input(const Group& g) : geometric{empty(g.order()), empty(g.order())} {
        std::string digits;
        for (int m = 1; m <= 7; ++m) {
            int before = tuples;
            visit(g, m, digits, '0');
            check(tuples - before == (m + 1) * (m + 2) * (m + 3) / 6);
        }
    }
    void visit(const Group& g, int m, std::string& digits, char low) {
        if (int(digits.size()) < m) {
            for (char c = low; c <= '3'; ++c) {
                digits.push_back(c);
                visit(g, m, digits, c);
                digits.pop_back();
            }
            return;
        }
        ++tuples;
        std::string line;
        check(bool(std::getline(std::cin, line)));
        check(std::count(line.begin(), line.end(), ',') == g.p + 4);
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        int p, b, length, infinity;
        std::string tuple;
        check(bool(row >> p >> b >> length >> tuple >> infinity));
        check(p == g.p && b == g.b && length == m && tuple == digits);
        const int signs = 1 << m;
        check(0 <= infinity && infinity <= signs && infinity % 2 == 0);
        std::vector<int> by_x(p);
        int mass = infinity;
        for (int& n : by_x) {
            check(bool(row >> n) && 0 <= n && n <= signs && n % 2 == 0);
            mass += n;
        }
        // Mixed sums can have abscissae outside F_p.
        check(mass <= signs && (row >> std::ws).eof());
        std::array<int, 4> count{};
        Z weight = 1, ways = fact[m];
        for (char c : digits) {
            ++count[c - '0'];
            weight *= c - '0' + 1;
        }
        for (int n : count) ways /= fact[n];
        for (int i = 0; i < g.order(); ++i) {
            Z hits = i == 0 ? infinity : by_x[g.points[i].x] / 2;
            geometric[0][m][i] += ways * hits;
            geometric[1][m][i] += ways * weight * hits;
        }
    }
};

struct Summary {
    int cells = 0, empty_cells = 0, naive_errors = 0, false_hits = 0;
    int identity_errors = 0, later_errors = 0, reached = 0, absent = 0;
    int rational_relation = 0, anti_relation = 0;
};
void verify(const Group& g, const Group& twist, const Ledger& geo,
            bool weighted, Summary& totals) {
    auto real = select(g, g.squares[0], g.squares[1], 0, weighted);
    // An imaginary lift (x,iy) corresponds to (-x,y) on the -B twist.
    auto anti = select(twist, g.mod(-g.nonsquares[0]), g.mod(-g.nonsquares[1]), 2, weighted);
    Series a{}, b{};
    a[0] = b[0] = 1;
    for (int j = 1; j <= 7; ++j) {
        // H_j marks a rational first letter. In EGF notation H=A'_O B.
        Z h = 0;
        for (auto [u, w] : real) h += w * geo[j - 1][g.opposite(u)];
        a[j] = h;
        for (int l = 1; l < j; ++l)
            a[j] -= choose(j - 1, l - 1) * a[l] * b[j - l];
        b[j] = geo[j][0];
        for (int l = 1; l <= j; ++l)
            b[j] -= choose(j, l) * a[l] * b[j - l];
        check(a[j] >= 0 && b[j] >= 0);
    }
    Ledger recovered = empty(g.order());
    for (int j = 1; j <= 7; ++j)
        for (int i = 0; i < g.order(); ++i) {
            Z value = geo[j][i];
            for (int l = 0; l < j; ++l)
                value -= choose(j, l) * recovered[l][i] * b[j - l];
            recovered[j][i] = value;
        }

    // Only the independent reference below uses direct dynamic programming.
    const auto direct = walk(g, real);
    const auto other = walk(twist, anti);
    if (!weighted) {
        totals.rational_relation = first_relation(direct);
        totals.anti_relation = first_relation(other);
    }
    for (int j = 0; j <= 7; ++j) {
        check(a[j] == direct[j][0] && b[j] == other[j][0]);
        check(recovered[j] == direct[j]);
    }
    for (int i = 0; i < g.order(); ++i) {
        int first_a = 0, first_g = 0;
        for (int j = 1; j <= 7; ++j) {
            Z expected = direct[j][i], observed = geo[j][i];
            check(observed >= expected);
            ++totals.cells;
            totals.empty_cells += expected == 0;
            if (observed != expected) {
                ++totals.naive_errors;
                totals.false_hits += expected == 0;
                if (i == 0) ++totals.identity_errors;
                else {
                    check(first_a != 0);
                    ++totals.later_errors;
                }
            }
            if (!first_a && expected) first_a = j;
            if (!first_g && observed) first_g = j;
        }
        if (i == 0) continue;
        check(first_a == first_g);
        if (first_a) ++totals.reached;
        else ++totals.absent;
    }
}
} // namespace

int main() {
    std::string header;
    check(bool(std::getline(std::cin, header)) && header == "p,b,m,tuple,infinity,by_x");
    std::cout << "p,b,rational_order,twist_order,tuples,first_rational_relation,first_anti_relation,"
                 "cells,empty_cells,naive_errors,naive_false_hits,naive_identity_errors,"
                 "naive_later_affine_errors,first_reached,first_absent\n";
    int curves = 0, real_short = 0, anti_short = 0, later = 0;
    for (int p : {11, 19}) for (int b = 1; b < p; ++b) {
        if (b == 2 || b == p - 2) continue;
        Group g(p, b);
        if (g.two_torsion || g.squares.size() < 2 || g.nonsquares.size() < 2) continue;
        Group twist(p, p - b);
        check(!twist.two_torsion && g.order() + twist.order() == 2 * (p + 1));
        Input input(g);
        Summary t;
        for (bool weighted : {false, true}) verify(g, twist, input.geometric[weighted], weighted, t);
        check(t.cells == 14 * g.order() && t.reached + t.absent == 2 * (g.order() - 1));
        check(t.naive_errors == t.identity_errors + t.later_errors);
        std::cout << p << ',' << b << ',' << g.order() << ',' << twist.order() << ','
                  << input.tuples << ',' << t.rational_relation << ',' << t.anti_relation << ','
                  << t.cells << ',' << t.empty_cells << ',' << t.naive_errors << ',' << t.false_hits
                  << ',' << t.identity_errors << ',' << t.later_errors << ',' << t.reached
                  << ',' << t.absent << '\n';
        ++curves;
        real_short += t.rational_relation > 0 && t.rational_relation <= 6;
        anti_short += t.anti_relation > 0 && t.anti_relation <= 6;
        later += t.later_errors;
    }
    check(std::cin.peek() == std::char_traits<char>::eof() && !std::cin.bad());
    check(curves && real_short && anti_short && later);
    std::cout.flush();
    check(std::cout.good());
}
