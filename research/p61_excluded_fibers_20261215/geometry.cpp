// Geometric degrees on two fixed four-label fixtures over algebraic closures.
// All checks are polynomial identities or coprimality tests, without root finding.
#include <array>
#include <iostream>
#include <source_location>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
int p = 7;

void check(bool ok, std::source_location l = std::source_location::current()) {
    if (!ok) throw std::logic_error("check failed at line " + std::to_string(l.line()));
}

int mod(int x) { return (x % p + p) % p; }
int inv(int x) {
    for (int y = 1; y < p; ++y) if (mod(y * mod(x)) == 1) return y;
    throw std::logic_error("zero denominator");
}

struct Poly {
    std::array<int,17> c{};
    Poly(int x = 0) { c[0] = mod(x); }
    int deg() const {
        for (int i = 16; i >= 0; --i) if (c[i]) return i;
        return -1;
    }
    bool operator==(const Poly&) const = default;
};

Poly operator+(Poly a, const Poly& b) {
    for (int i = 0; i <= 16; ++i) a.c[i] = mod(a.c[i]+b.c[i]);
    return a;
}
Poly operator*(const Poly& a, const Poly& b) {
    Poly r;
    const int da = a.deg(), db = b.deg();
    check(da+db <= 16);
    for (int i = 0; i <= da; ++i)
        for (int j = 0; j <= db; ++j)
            r.c[i+j] = mod(r.c[i+j]+a.c[i]*b.c[j]);
    return r;
}
Poly operator-(const Poly& a, const Poly& b) { return a + (-1)*b; }
Poly square(const Poly& a) { return a*a; }
Poly deriv(const Poly& a) {
    Poly r;
    for (int i = 1; i <= 16; ++i) r.c[i-1] = mod(i*a.c[i]);
    return r;
}
bool coprime(Poly a, Poly b) {
    while (b.deg() >= 0) {
        const int d = b.deg(), u = inv(b.c[d]);
        while (a.deg() >= d) {
            const int i = a.deg(), v = mod(a.c[i]*u);
            for (int j = 0; j <= d; ++j)
                a.c[i-d+j] = mod(a.c[i-d+j]-v*b.c[j]);
        }
        std::swap(a,b);
    }
    return a.deg() == 0;
}
Poly strip(Poly a, int k) {
    Poly r;
    for (int i = 0; i < k; ++i) check(a.c[i] == 0);
    for (int i = k; i <= 16; ++i) r.c[i-k] = a.c[i];
    check(r.c[0] != 0);
    return r;
}

Poly F(const Poly& x) { return x*x*x+x+1; }
Poly N(const Poly& x) { return square(x*x-1)-8*x; } // x([2]P) = N(x)/(4F(x))
Poly torsion(const Poly& x) {
    const Poly a = N(x), b = 4*F(x);
    return a*a*a+a*b*b+b*b*b;
}

// Product of eight linear signed sums of four square roots, taking
// one global sign representative. The inputs are their squares.
Poly norm4(const std::array<Poly,4>& z) {
    const Poly a = z[0]*z[1], b = z[2]*z[3];
    return square(square(z[0]+z[1]-z[2]-z[3])-4*(a+b))-64*a*b;
}

void mixed(const Poly& s) {
    p = 7;
    // Two equal-label pairs give maps O, [2]P, [2]Q and [2](P+Q).
    const Poly branches = F(s)*F(2*s);
    check(F(2*s)-8*F(s) == s);
    check(branches.deg() == 6 && branches.c[0] != 0 && coprime(branches,deriv(branches)));
    check(torsion(0) != 0); // [4](0,1) is not O.
    // For s != 0 away from the branch roots, equal doubled abscissae
    // give two sign choices for [2]P = -[2]Q unless a double is 2-torsion.
    const Poly ext = strip(N(s)*F(2*s)-N(2*s)*F(s),1);
    check(ext.deg() == 6 && coprime(ext,deriv(ext)) && coprime(ext,branches));
    check(coprime(ext,torsion(s)) && coprime(ext,torsion(2*s)));
    // Each branch gives two distinct tuples on one moving component,
    // also present on the constant component. Count them only once here.
    const int paired = 2*branches.deg(), ordinary = 2*ext.deg();
    const int constants = 4, inf = 8-constants/2, zero = 6-constants;
    check(paired+ordinary == 32-inf-zero && paired+ordinary > 32-8-6);
    std::cout << "mixed," << p << ',' << constants << ',' << inf << ',' << zero
              << ",0," << paired << ',' << ordinary << ',' << paired+ordinary << '\n';
}

void distinct(const Poly& s) {
    p = 101;
    constexpr std::array<int,4> t{1,4,2,3};
    Poly branches = 1;
    std::array<Poly,4> z, infinity;
    for (int i = 0; i < 4; ++i) {
        int c = 1;
        for (int j = 0; j < 4; ++j) if (i != j) c = mod(c*inv(t[i]-t[j]));
        Poly f = F(t[i]*s);
        branches = branches*f;
        z[i] = mod(c*c)*f;
        infinity[i] = inv(t[i]);
    }
    check(branches.deg() == 12 && coprime(branches,deriv(branches)));
    check(norm4(infinity) != 0 && torsion(0) != 0);
    // At zero the differential of the sum is proportional to
    // sum eps_i*t_i*(1 - t_i*s/2 + ...). Test the linear correction.
    int balanced = 0, extra = 0;
    for (int mask = 0; mask < 16; ++mask) {
        int net = 0, first = 0, second = 0;
        for (int i = 0; i < 4; ++i) {
            const int e = (mask >> i & 1) ? -1 : 1;
            net += e;
            first += e*t[i];
            second += e*t[i]*t[i];
        }
        if (net == 0) {
            ++balanced;
            if (!mod(first)) {
                check(mod(second) != 0);
                ++extra;
            }
        }
    }
    check(balanced == 6 && extra == 2);
    // On distinct abscissae the four ordinates must interpolate a
    // quadratic. The interpolation norm has a fourth-order zero at s=0.
    const Poly ext = strip(norm4(z),4);
    check(ext.deg() == 8 && coprime(ext,deriv(ext)) && coprime(ext,branches));
    const int ordinary = 2*ext.deg();
    check(ordinary == 32-8-balanced-extra);
    std::cout << "distinct," << p << ",0,8," << balanced << ',' << extra
              << ",0," << ordinary << ',' << ordinary << '\n';
}
} // namespace

int main() {
    Poly s;
    s.c[1] = 1;
    std::cout << "case,p,constant_sheets,moving_infinity,moving_zero,tangent_extra,"
                 "paired_exterior,unpaired_exterior,moving_exterior\n";
    mixed(s);
    distinct(s);
    return std::cout.flush().good() ? 0 : 1;
}
