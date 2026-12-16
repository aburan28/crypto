#include "active_center_count.hpp"

namespace {
bool prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d*d <= n; ++d)
        if (n%d == 0) return false;
    return true;
}

std::vector<Point> rational_points(const Curve& curve) {
    const Field& f = curve.f;
    std::vector<int> root(f.p,-1);
    for (int y = 0; y <= f.p/2; ++y) root[f.pm(y,y)] = y;
    std::vector<Point> points{Point{}};
    for (int x = 0; x < f.p; ++x) {
        const int y = root[f.m(1LL*x*(x+1)*(x+curve.a4[0]))];
        if (y < 0) continue;
        points.push_back({f.of(x),f.of(y),false});
        if (y) points.push_back({f.of(x),f.of(-y),false});
    }
    return points;
}

std::set<Line> exceptional_lines(const Curve& curve) {
    const auto& f = curve.f;
    const int a = curve.a2[0], t = curve.a4[0];
    assert(f.m(1LL*a*a+12LL*t) == 0);
    std::set<Line> lines{rational_projective(f,{f.of(2*t),f.of(a),f.of(0)})};
    for (int m = 0; m < f.p; ++m)
        if (f.m(1LL*m*m+2LL*a) == 0)
            lines.insert(rational_projective(f,{f.of(2*t),f.of(-a),f.of(m)}));
    assert(lines.size() == 1 || lines.size() == 3);
    return lines;
}

struct Totals {
    int primes = 0, fibers = 0, lines = 0, flexes = 0, regular = 0, controls = 0;
    U exceptional_tests = 0, regular_tests = 0, regular_hits = 0;
};

void test_fiber(const Curve& curve, Totals& totals) {
    ++totals.fibers;
    const Field& f = curve.f;
    const auto rational = rational_points(curve);
    const auto lines = exceptional_lines(curve);
    const int order = int(rational.size());
    ActiveCenterCount counter(curve,order);
    for (const auto& line : lines) {
        ++totals.lines;
        const int hits = counter.verify_line(line,totals.exceptional_tests);
        assert(hits == 0);
    }

    int coprime = order;
    for (int prime_factor : {2,3})
        while (coprime%prime_factor == 0) coprime /= prime_factor;
    int flexes = 0;
    Point control;
    for (const auto& point : rational) {
        const auto coords = coordinates(f,point);
        int incidences = 0;
        for (const auto& line : lines)
            incidences += incident(f,line,{coords[0][0],coords[1][0],coords[2][0]});
        const bool flex = curve.mul(point,3).infinity;
        assert(incidences == int(flex));
        flexes += flex;
        if (control.infinity && coprime > 1)
            control = curve.mul(point,order/coprime);
    }
    totals.flexes += flexes;

    std::set<Line> regular;
    if (coprime > 1) {
        ++totals.controls;
        assert(!control.infinity && curve.mul(control,coprime).infinity);
        regular.insert(rational_projective(f,tangent_at(curve,control)));
        for (const Point& other : {Point{},curve.add(control,control)})
            regular.insert(rational_projective(f,cross(f,coordinates(f,control),coordinates(f,other))));
    }
    U admitted = 0;
    for (const auto& line : regular) {
        assert(!lines.count(line));
        const int hits = counter.verify_line(line,totals.regular_tests);
        const auto error = 4LL*hits-order;
        assert(error*error <= 256LL*f.p);
        if (f.p >= 331) assert(hits > 0);
        ++totals.regular;
        admitted += hits;
    }
    totals.regular_hits += admitted;
    std::cout << f.p << ' ' << curve.a4[0] << ' ' << order << ' ' << lines.size()
              << ' ' << flexes << ' ' << coprime << ' ' << regular.size() << ' ' << admitted << '\n';
}
} // namespace

int main() {
    Totals totals;
    for (int p = 5; p <= 2000; ++p) {
        if (!prime(p)) continue;
        ++totals.primes;
        std::set<int> parameters;
        for (int u = 2; u <= p/2; ++u) {
            const int t = u*u%p;
            if (((1+t)*(1+t)+12*t)%p == 0) parameters.insert(t);
        }
        if (parameters.empty()) continue;
        assert(p%12 == 1);
        Field f = make_field(p);
        f.use_tower_arithmetic();
        for (int t : parameters) test_fiber({f,f.of(1+t),f.of(t)},totals);
    }
    std::cout << "total " << totals.primes << ' ' << totals.fibers << ' ' << totals.lines
              << ' ' << totals.exceptional_tests << ' ' << totals.flexes << ' ' << totals.controls
              << ' ' << totals.regular << ' ' << totals.regular_tests << ' ' << totals.regular_hits << '\n';
}
