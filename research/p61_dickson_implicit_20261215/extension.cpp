// Fixed tiny controls. Add points directly in the two quadratic extensions.
#include <array>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void check(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok) throw std::logic_error("extension check failed at line " + std::to_string(at.line()));
}

template<int p>
struct Fixture {
    static_assert(p == 11 || p == 19);
    static_assert(p % 4 == 3);
    // a + b i, i^2 = -1. All intermediate products fit in int here.
    struct Field {
        int a, b;
        static int mod(int n) { return (n % p + p) % p; }
        Field(int x = 0, int y = 0) : a(mod(x)), b(mod(y)) {}
        bool operator==(const Field&) const = default;
        Field operator-() const { return {-a, -b}; }
        Field operator+(Field z) const { return {a + z.a, b + z.b}; }
        Field operator-(Field z) const { return *this + (-z); }
        Field operator*(Field z) const { return {a * z.a - b * z.b, a * z.b + b * z.a}; }
        Field inverse() const {
            int norm = mod(a * a + b * b);
            check(norm != 0);
            for (int n = 1; n < p; ++n) {
                if (mod(n * norm) != 1) continue;
                Field result(a * n, -b * n);
                check(*this * result == Field(1));
                return result;
            }
            throw std::logic_error("noninvertible norm");
        }
    };
    struct Point {
        Field x{}, y{};
        bool infinity = true;
        Point negative() const { return {x, -y, infinity}; }
        bool operator==(const Point&) const = default;
    };

    int b;
    Field rhs(Field x) const { return x * x * x - Field(3) * x + Field(b); }
    bool on_curve(Point u) const { return u.infinity || u.y * u.y == rhs(u.x); }
    Point add(Point u, Point v) const {
        if (u.infinity) return v;
        if (v.infinity) return u;
        Field slope;
        if (u.x == v.x) {
            if (u.y == -v.y) return {};
            check(u == v);
            slope = (Field(3) * u.x * u.x - Field(3)) * (u.y + u.y).inverse();
        } else {
            slope = (v.y - u.y) * (v.x - u.x).inverse();
        }
        Field x = slope * slope - u.x - v.x;
        return {x, slope * (u.x - x) - u.y, false};
    }

    void emit(const std::array<Point, 4>& points, const std::string& tuple) const {
        int m = static_cast<int>(tuple.size());
        int words = 1 << m;
        std::array<Point, 128> sums{};
        std::array<int, p> by_x{};
        int infinity = 0, outside = 0;
        for (int signs = 0; signs < words; ++signs) {
            Point sum;
            for (int j = 0; j < m; ++j) {
                Point u = points[tuple[j] - '0'];
                sum = add(sum, ((signs >> j) & 1) ? u.negative() : u);
                check(on_curve(sum));
            }
            sums[signs] = sum;
            if (sum.infinity) ++infinity;
            else if (sum.x.b != 0) ++outside;
            else {
                // No rational root of the cubic. Either type of y is counted.
                check((sum.y.a == 0) != (sum.y.b == 0));
                ++by_x[sum.x.a];
            }
        }
        for (int s = 0; s < words / 2; ++s)
            check(sums[s].negative() == sums[words - 1 - s]);
        check(infinity % 2 == 0 && outside % 2 == 0);
        int accounted = infinity + outside;
        for (int n : by_x) {
            check(n % 2 == 0);
            accounted += n;
        }
        check(accounted == words);
        std::cout << p << ',' << b << ',' << m << ',' << tuple << ',' << infinity;
        for (int n : by_x) std::cout << ',' << n;
        std::cout << '\n';
    }

    int visit(const std::array<Point, 4>& points, int left, char start, std::string& tuple) const {
        if (left == 0) {
            emit(points, tuple);
            return 1;
        }
        int rows = 0;
        for (char i = start; i <= '3'; ++i) {
            tuple.push_back(i);
            rows += visit(points, left - 1, i, tuple);
            tuple.pop_back();
        }
        return rows;
    }

    void run() const {
        if (b == 2 || b == p - 2) return;
        std::vector<Point> real, imaginary;
        for (int x = 0; x < p; ++x) {
            Field f = rhs(Field(x));
            if (f == Field(0)) return;
            // Find a square root on one of the two coordinate axes.
            for (int y = 1; y <= (p - 1) / 2; ++y) {
                if (Field(y * y) == f) real.push_back({Field(x), Field(y), false});
                if (Field(-y * y) == f) imaginary.push_back({Field(x), Field(0, y), false});
            }
            check(real.size() + imaginary.size() == static_cast<unsigned>(x + 1));
        }
        if (real.size() < 2 || imaginary.size() < 2) return;
        std::array<Point, 4> points{real[0], real[1], imaginary[0], imaginary[1]};
        for (Point u : points) check(on_curve(u) && on_curve(u.negative()));
        std::string tuple;
        for (int m = 1; m <= 7; ++m) {
            int rows = visit(points, m, '0', tuple);
            check(tuple.empty() && rows == (m + 1) * (m + 2) * (m + 3) / 6);
        }
    }
};
} // namespace

int main() {
    std::cout << "p,b,m,tuple,infinity,by_x\n";
    for (int b = 1; b < 11; ++b) Fixture<11>{b}.run();
    for (int b = 1; b < 19; ++b) Fixture<19>{b}.run();
    std::cout.flush();
    check(std::cout.good());
}
