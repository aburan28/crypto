#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_fixed_base_producer_main
#include "../p192_quartic_fixed_base_20261129/fixed_base_producer.cpp"
#undef main
#pragma GCC diagnostic pop

#include <openssl/evp.h>

#include <array>
#include <fstream>
#include <iomanip>
#include <set>

// The coefficient order is x^2, xy, y^2, x, y, 1.  This file deliberately
// keeps the contact geometry separate from the independent checker.
struct QCConic {
    std::array<Z, 6> c{};
};

struct QCPlace {
    Poly<Z> u;
    Poly<Z> v;
    std::string key;
    int fiber_index = -1;
};

struct QCPencil {
    std::array<QCConic, 2> basis{};
};

struct QCIntersection {
    Poly<Z> resultant;
    Poly<Z> residual_u;
    Poly<Z> residual_v;
    std::vector<QCPlace> factors;
    std::string pattern;
};

Z qc_coefficient(const Poly<Z>& polynomial, int index) {
    return index <= polynomial.degree() ? polynomial.at(index) : Z(0);
}

// Avoid construction tricks in the main code: this is the canonical shift
// helper used by the derivative and toy controls.
Poly<Z> qc_monomial(const Z& coefficient, int degree) {
    std::vector<Z> values(size_t(degree + 1));
    values[size_t(degree)] = coefficient;
    return Poly<Z>(values);
}

Poly<Z> qc_diff(const Poly<Z>& polynomial) {
    Poly<Z> out;
    for (int i = 1; i <= polynomial.degree(); ++i) {
        out = out + qc_monomial(Z(i) * polynomial.at(i), i - 1);
    }
    return out;
}

std::string qc_poly_text(const Poly<Z>& polynomial) {
    std::string out;
    for (int i = 0; i <= polynomial.degree(); ++i) {
        out += (i ? "," : "") + polynomial.at(i).x.get_str();
    }
    return out;
}

void qc_emit_poly(std::ostream& out, const Poly<Z>& polynomial) {
    out << '[';
    for (int i = 0; i <= polynomial.degree(); ++i) {
        out << (i ? "," : "") << '"' << polynomial.at(i).x << '"';
    }
    out << ']';
}

Z qc_conic_value(const QCConic& conic, const Z& x, const Z& y) {
    return conic.c[0] * x * x + conic.c[1] * x * y + conic.c[2] * y * y +
           conic.c[3] * x + conic.c[4] * y + conic.c[5];
}

Poly<Z> qc_conic_value(const QCConic& conic, const Poly<Z>& x,
                       const Poly<Z>& y, const Poly<Z>& modulus_u) {
    return (poly_power(x, 2).scale(conic.c[0]) +
            (x * y).scale(conic.c[1]) + poly_power(y, 2).scale(conic.c[2]) +
            x.scale(conic.c[3]) + y.scale(conic.c[4]) +
            Poly<Z>{conic.c[5]}) % modulus_u;
}

Z qc_conic_determinant(const QCConic& conic) {
    const auto& a = conic.c[0];
    const auto& b = conic.c[1];
    const auto& c = conic.c[2];
    const auto& d = conic.c[3];
    const auto& e = conic.c[4];
    const auto& f = conic.c[5];
    return Z(2) * a * (Z(4) * c * f - e * e) -
           b * (Z(2) * b * f - e * d) + d * (b * e - Z(2) * c * d);
}

std::string qc_conic_text(const QCConic& conic) {
    std::string out;
    for (size_t i = 0; i < conic.c.size(); ++i) {
        out += (i ? "," : "") + conic.c[i].x.get_str();
    }
    return out;
}

QCConic qc_normalize(std::vector<Z> coefficients) {
    require(coefficients.size() == 6, "contact conic coefficient width");
    size_t first = 0;
    while (first < coefficients.size() && coefficients[first] == Z(0)) {
        ++first;
    }
    require(first < coefficients.size(), "contact conic nonzero");
    Z inverse = coefficients[first].inv();
    QCConic out;
    for (size_t i = 0; i < coefficients.size(); ++i) {
        out.c[i] = coefficients[i] * inverse;
    }
    return out;
}

std::array<Poly<Z>, 6> qc_monomials(const Poly<Z>& u,
                                    const Poly<Z>& v) {
    Poly<Z> x{Z(0), Z(1)};
    return {poly_power(x, 2) % u, (x * v) % u, poly_power(v, 2) % u,
            x % u, v % u, Poly<Z>{Z(1)}};
}

std::array<Poly<Z>, 2> qc_curve_partials(
    const std::map<std::array<int, 3>, Z>& terms, const Poly<Z>& u,
    const Poly<Z>& v) {
    Poly<Z> x{Z(0), Z(1)}, fx, fy;
    for (const auto& [exponent, coefficient] : terms) {
        if (exponent[0]) {
            fx = fx + (poly_power(x, exponent[0] - 1) *
                       poly_power(v, exponent[1]))
                          .scale(coefficient * Z(exponent[0]));
        }
        if (exponent[1]) {
            fy = fy + (poly_power(x, exponent[0]) *
                       poly_power(v, exponent[1] - 1))
                          .scale(coefficient * Z(exponent[1]));
        }
    }
    return {fx % u, fy % u};
}

void qc_append_coeff_rows(Space& rows,
                          const std::array<Poly<Z>, 6>& values,
                          int degree) {
    for (int coefficient = 0; coefficient < degree; ++coefficient) {
        Vector row;
        for (const auto& value : values) {
            row.push_back(qc_coefficient(value, coefficient));
        }
        rows.push_back(std::move(row));
    }
}

Space qc_incidence_rows(const QCPlace& place) {
    require(place.u.degree() == 2 && place.u.c.back() == Z(1),
            "quadratic place modulus");
    Space rows;
    qc_append_coeff_rows(rows, qc_monomials(place.u, place.v), 2);
    return rows;
}

Space qc_contact_rows(const std::map<std::array<int, 3>, Z>& terms,
                      const QCPlace& place) {
    Space rows = qc_incidence_rows(place);
    Poly<Z> x{Z(0), Z(1)};
    const auto [fx, fy] = qc_curve_partials(terms, place.u, place.v);
    std::array<Poly<Z>, 6> sx{
        x.scale(Z(2)) % place.u, place.v % place.u, Poly<Z>{},
        Poly<Z>{Z(1)},       Poly<Z>{},          Poly<Z>{}};
    std::array<Poly<Z>, 6> sy{
        Poly<Z>{}, x % place.u, place.v.scale(Z(2)) % place.u,
        Poly<Z>{}, Poly<Z>{Z(1)}, Poly<Z>{}};
    std::array<Poly<Z>, 6> tangent{};
    for (size_t i = 0; i < tangent.size(); ++i) {
        tangent[i] = (fy * sx[i] - fx * sy[i]) % place.u;
    }
    qc_append_coeff_rows(rows, tangent, 2);
    require(rows.size() == 4, "quadratic contact row count");
    return rows;
}

QCPencil qc_pencil(Space rows) {
    require(row_basis(rows, 6).size() == 4,
            "quadratic contact constraint rank four");
    auto kernel = nullspace(rows, 6);
    require(kernel.size() == 2, "quadratic contact pencil dimension two");
    QCPencil pencil;
    for (size_t i = 0; i < 2; ++i) {
        pencil.basis[i] = qc_normalize(kernel[i]);
    }
    return pencil;
}

QCConic qc_member(const QCPencil& pencil, const Z& lambda,
                  bool infinity_member) {
    std::vector<Z> coefficients(6);
    for (size_t i = 0; i < coefficients.size(); ++i) {
        coefficients[i] = infinity_member
                              ? pencil.basis[1].c[i]
                              : pencil.basis[0].c[i] +
                                    lambda * pencil.basis[1].c[i];
    }
    return qc_normalize(std::move(coefficients));
}

Poly<Z> qc_curve_value(const std::map<std::array<int, 3>, Z>& terms,
                       const Poly<Z>& u, const Poly<Z>& v) {
    Poly<Z> x{Z(0), Z(1)}, out;
    for (const auto& [exponent, coefficient] : terms) {
        out = out + (poly_power(x, exponent[0]) *
                     poly_power(v, exponent[1]))
                        .scale(coefficient);
    }
    return out % u;
}

void qc_equal_degree(Poly<Z> polynomial, int degree,
                     std::vector<Poly<Z>>& out) {
    if (polynomial.degree() == degree) {
        out.push_back(polynomial.monic());
        return;
    }
    require(polynomial.degree() > degree && polynomial.degree() % degree == 0,
            "contact equal-degree factor block");
    mpz_class field_size;
    mpz_pow_ui(field_size.get_mpz_t(), prime.get_mpz_t(), unsigned(degree));
    Poly<Z> x{Z(0), Z(1)};
    for (int shift = 0; shift < 1024; ++shift) {
        auto factor = std::get<0>(xgcd(
            polynomial,
            powmod(x + Poly<Z>{Z(shift)}, (field_size - 1) / 2, polynomial) -
                Poly<Z>{Z(1)}));
        if (factor.degree() > 0 && factor.degree() < polynomial.degree()) {
            qc_equal_degree(factor.monic(), degree, out);
            qc_equal_degree(polynomial.exact(factor).monic(), degree, out);
            return;
        }
    }
    throw std::runtime_error("contact equal-degree split cap exhausted");
}

std::vector<Poly<Z>> qc_factor_squarefree(Poly<Z> polynomial) {
    polynomial = polynomial.monic();
    require(polynomial.degree() == 4, "contact residual degree four");
    require(std::get<0>(xgcd(polynomial, qc_diff(polynomial))).degree() == 0,
            "contact residual squarefree");
    Poly<Z> x{Z(0), Z(1)}, remaining = polynomial, frobenius = x;
    std::vector<Poly<Z>> factors;
    for (int degree = 1; degree <= 2 && remaining.degree() > 0; ++degree) {
        frobenius = powmod(frobenius, prime, remaining);
        auto block = std::get<0>(xgcd(remaining, frobenius - x));
        if (block.degree() > 0) {
            qc_equal_degree(block.monic(), degree, factors);
            remaining = remaining.exact(block).monic();
            if (remaining.degree() > 0) {
                frobenius = x % remaining;
                for (int i = 0; i < degree; ++i) {
                    frobenius = powmod(frobenius, prime, remaining);
                }
            }
        }
    }
    if (remaining.degree() > 0) {
        factors.push_back(remaining.monic());
    }
    std::sort(factors.begin(), factors.end(), [](const auto& left,
                                                  const auto& right) {
        if (left.degree() != right.degree()) {
            return left.degree() < right.degree();
        }
        for (int i = left.degree(); i >= 0; --i) {
            if (left.at(i).x != right.at(i).x) {
                return left.at(i).x < right.at(i).x;
            }
        }
        return false;
    });
    Poly<Z> replay{Z(1)};
    for (const auto& factor : factors) {
        replay = replay * factor;
    }
    require(replay == polynomial, "contact residual factor replay");
    return factors;
}

std::array<Poly<Z>, 5> qc_y_coefficients(
    const std::map<std::array<int, 3>, Z>& terms) {
    std::array<Poly<Z>, 5> out{};
    for (const auto& [exponent, coefficient] : terms) {
        require(exponent[1] >= 0 && exponent[1] <= 4,
                "contact affine y degree");
        out[size_t(exponent[1])] =
            out[size_t(exponent[1])] +
            qc_monomial(coefficient, exponent[0]);
    }
    return out;
}

QCIntersection qc_intersection(
    const std::map<std::array<int, 3>, Z>& terms, const QCConic& conic,
    const Poly<Z>& known_x_factor) {
    require(conic.c[2] != Z(0), "contact conic y-leading chart");
    Poly<Z> x{Z(0), Z(1)};
    Poly<Z> b{conic.c[4], conic.c[1]};
    Poly<Z> c{conic.c[5], conic.c[3], conic.c[0]};
    Poly<Z> n, l, p0{Z(1)}, p1;
    auto by_y = qc_y_coefficients(terms);
    for (int degree = 0; degree <= 4; ++degree) {
        n = n + by_y[size_t(degree)] * p0;
        l = l + by_y[size_t(degree)] * p1;
        Poly<Z> next0 = (c * p1).scale(-conic.c[2].inv());
        Poly<Z> next1 = p0 - (b * p1).scale(conic.c[2].inv());
        p0 = std::move(next0);
        p1 = std::move(next1);
    }
    QCIntersection out;
    out.resultant =
        (n * n).scale(conic.c[2]) - b * l * n + c * l * l;
    out.residual_u = out.resultant.exact(known_x_factor).monic();
    require(out.residual_u.degree() == 4,
            "contact exact residual quartic");
    auto [gcd, inverse_l, ignored] = xgcd(l, out.residual_u);
    (void)ignored;
    require(gcd.degree() == 0, "contact residual y recovery unit");
    out.residual_v = ((-n) * inverse_l) % out.residual_u;
    require(qc_curve_value(terms, out.residual_u, out.residual_v).degree() < 0,
            "contact residual quartic incidence");
    require(qc_conic_value(conic, x, out.residual_v, out.residual_u).degree() <
                0,
            "contact residual conic incidence");
    auto factors = qc_factor_squarefree(out.residual_u);
    Poly<Z> replay{Z(1)};
    for (const auto& factor : factors) {
        QCPlace place{factor, out.residual_v % factor, "", -1};
        place.key = qc_poly_text(place.u) + "|" + qc_poly_text(place.v);
        require(qc_curve_value(terms, place.u, place.v).degree() < 0,
                "contact factor quartic incidence");
        if (!out.pattern.empty()) {
            out.pattern += '+';
        }
        out.pattern += std::to_string(factor.degree());
        replay = replay * factor;
        out.factors.push_back(std::move(place));
    }
    require(replay == out.residual_u, "contact residual support product");
    return out;
}

Z qc_hash_lambda(const std::string& domain, const std::string& key,
                 size_t local_ordinal) {
    std::string message = domain + "\n" + key + "\n" +
                          std::to_string(local_ordinal);
    std::array<unsigned char, 32> digest{};
    unsigned length = 0;
    require(EVP_Digest(message.data(), message.size(), digest.data(), &length,
                       EVP_sha256(), nullptr) == 1 &&
                length == digest.size(),
            "contact hash-to-field");
    mpz_class integer;
    mpz_import(integer.get_mpz_t(), digest.size(), 1, 1, 1, 0,
               digest.data());
    mpz_mod(integer.get_mpz_t(), integer.get_mpz_t(), prime.get_mpz_t());
    return Z(integer);
}

std::map<std::array<int, 3>, Z> qc_read_terms(const Json& model) {
    std::map<std::array<int, 3>, Z> terms;
    for (const auto& term : model.at("terms").arr) {
        std::array<int, 3> exponent{};
        for (int i = 0; i < 3; ++i) {
            exponent[size_t(i)] =
                term.at("exponents").arr[size_t(i)].integer();
        }
        terms.emplace(exponent,
                      Z(mpz_class(term.at("coefficient").scalar)));
    }
    return terms;
}

F qc_extension_power(F value, int exponent) {
    F out(1);
    for (int i = 0; i < exponent; ++i) {
        out = out * value;
    }
    return out;
}

constexpr int qc_series_precision = 112;

struct QCSeries {
    std::array<F, qc_series_precision> c{};
    QCSeries() = default;
    explicit QCSeries(const F& value) { c[0] = value; }
    QCSeries scale(const F& value) const {
        QCSeries out;
        for (size_t i = 0; i < c.size(); ++i) {
            out.c[i] = c[i] * value;
        }
        return out;
    }
    QCSeries operator+(const QCSeries& other) const {
        QCSeries out;
        for (size_t i = 0; i < c.size(); ++i) {
            out.c[i] = c[i] + other.c[i];
        }
        return out;
    }
    QCSeries operator-() const { return scale(F(-1)); }
    QCSeries operator-(const QCSeries& other) const { return *this + (-other); }
    QCSeries operator*(const QCSeries& other) const {
        QCSeries out;
        for (size_t i = 0; i < c.size(); ++i) {
            for (size_t j = 0; i + j < c.size(); ++j) {
                out.c[i + j] = out.c[i + j] + c[i] * other.c[j];
            }
        }
        return out;
    }
    QCSeries inverse() const {
        require(c[0] != F(0), "contact extension series unit");
        QCSeries out;
        out.c[0] = c[0].inv();
        for (size_t n = 1; n < c.size(); ++n) {
            F sum;
            for (size_t i = 1; i <= n; ++i) {
                sum = sum + c[i] * out.c[n - i];
            }
            out.c[n] = -sum * out.c[0];
        }
        return out;
    }
    QCSeries operator/(const QCSeries& other) const {
        return *this * other.inverse();
    }
    int order() const {
        int index = 0;
        while (index < qc_series_precision && c[size_t(index)] == F(0)) {
            ++index;
        }
        require(index < qc_series_precision,
                "contact extension series precision");
        return index;
    }
};

struct QCMapPolynomial {
    std::map<std::array<int, 2>, Z> terms;
    QCMapPolynomial partial(int axis) const {
        QCMapPolynomial out;
        for (const auto& [exponent, coefficient] : terms) {
            if (!exponent[size_t(axis)]) {
                continue;
            }
            auto reduced = exponent;
            --reduced[size_t(axis)];
            out.terms.emplace(
                reduced, coefficient * Z(exponent[size_t(axis)]));
        }
        return out;
    }
    F eval(const F& x, const F& y) const {
        F out;
        for (const auto& [exponent, coefficient] : terms) {
            out = out + F(Poly<Z>{coefficient}) *
                            qc_extension_power(x, exponent[0]) *
                            qc_extension_power(y, exponent[1]);
        }
        return out;
    }
    QCSeries eval(const QCSeries& x, const QCSeries& y) const {
        std::array<QCSeries, 33> xp{}, yp{};
        xp[0] = QCSeries(F(1));
        yp[0] = QCSeries(F(1));
        for (size_t i = 1; i < xp.size(); ++i) {
            xp[i] = xp[i - 1] * x;
            yp[i] = yp[i - 1] * y;
        }
        QCSeries out;
        for (const auto& [exponent, coefficient] : terms) {
            require(exponent[0] >= 0 && exponent[1] >= 0 &&
                        exponent[0] < 33 && exponent[1] < 33,
                    "contact extension map exponent");
            out = out + (xp[size_t(exponent[0])] *
                         yp[size_t(exponent[1])])
                            .scale(F(Poly<Z>{coefficient}));
        }
        return out;
    }
};

QCMapPolynomial qc_read_map_polynomial(const Json& value) {
    QCMapPolynomial out;
    for (const auto& term : value.arr) {
        const auto& encoded = term.at("exponents").arr;
        require(encoded.size() == 2, "contact extension map dimension");
        std::array<int, 2> exponent{encoded[0].integer(),
                                    encoded[1].integer()};
        require(out.terms
                    .emplace(exponent,
                             Z(mpz_class(term.at("coefficient").scalar)))
                    .second,
                "contact extension duplicate monomial");
    }
    return out;
}

struct QCMapImage {
    EC point;
    bool local = false;
    std::array<int, 4> orders{};
};

struct QCExtensionMap {
    QCMapPolynomial curve, fx, fy, a, b, v, m;
    QCExtensionMap(const Json& model, const Json& map) {
        for (const auto& term : model.at("terms").arr) {
            const auto& encoded = term.at("exponents").arr;
            curve.terms.emplace(
                std::array<int, 2>{encoded[0].integer(),
                                   encoded[1].integer()},
                Z(mpz_class(term.at("coefficient").scalar)));
        }
        fx = curve.partial(0);
        fy = curve.partial(1);
        a = qc_read_map_polynomial(map.at("X_numerator"));
        b = qc_read_map_polynomial(map.at("X_denominator"));
        v = qc_read_map_polynomial(map.at("Y_numerator"));
        m = qc_read_map_polynomial(map.at("Y_denominator"));
        require(map.at("curve_map_degree").integer() == 6,
                "contact extension map degree");
    }
    QCMapImage image(const F& x0, const F& y0) const {
        require(curve.eval(x0, y0) == F(0),
                "contact extension quartic incidence");
        F av = a.eval(x0, y0), bv = b.eval(x0, y0);
        F vv = v.eval(x0, y0), mv = m.eval(x0, y0);
        QCMapImage out;
        if (bv != F(0) && mv != F(0)) {
            out.point = EC(av / bv, vv / mv);
            return out;
        }
        out.local = true;
        QCSeries x(x0), y(y0);
        if (fy.eval(x0, y0) != F(0)) {
            x.c[1] = F(1);
            for (int n = 1; n < qc_series_precision; n *= 2) {
                y = y - curve.eval(x, y) / fy.eval(x, y);
            }
        } else {
            require(fx.eval(x0, y0) != F(0),
                    "contact extension smooth local chart");
            y.c[1] = F(1);
            for (int n = 1; n < qc_series_precision; n *= 2) {
                x = x - curve.eval(x, y) / fx.eval(x, y);
            }
        }
        for (const auto& coefficient : curve.eval(x, y).c) {
            require(coefficient == F(0),
                    "contact extension exact local lift");
        }
        auto aa = a.eval(x, y), bb = b.eval(x, y);
        auto vy = v.eval(x, y), mm = m.eval(x, y);
        out.orders = {aa.order(), bb.order(), vy.order(), mm.order()};
        int ox = out.orders[0] - out.orders[1];
        int oy = out.orders[2] - out.orders[3];
        if (ox < 0 || oy < 0) {
            require(ox < 0 && oy < 0 && 3 * ox == 2 * oy,
                    "contact extension elliptic infinity valuations");
            return out;
        }
        F xx = ox ? F(0)
                  : aa.c[size_t(out.orders[0])] /
                        bb.c[size_t(out.orders[1])];
        F yy = oy ? F(0)
                  : vy.c[size_t(out.orders[2])] /
                        mm.c[size_t(out.orders[3])];
        out.point = EC(xx, yy);
        return out;
    }
};

struct QCTrace {
    EC point;
    bool local = false;
    int infinity_conjugates = 0;
};

QCTrace qc_trace(const QCExtensionMap& map, const QCPlace& place,
                 const mpz_class& order) {
    require(place.u.degree() == 2 && place.u.c.back() == Z(1),
            "contact trace quadratic place");
    auto saved_modulus = modulus;
    QCTrace out;
    Z trace_x, trace_y;
    bool trace_zero = true;
    {
        modulus = place.u;
        F x(Poly<Z>{Z(0), Z(1)}), y(place.v);
        auto first = map.image(x, y);
        auto second = map.image(x.power(prime), y.power(prime));
        EC expected = first.point.zero
                          ? EC{}
                          : EC(first.point.x.power(prime),
                               first.point.y.power(prime));
        require(second.point == expected,
                "contact trace map commutes with Frobenius");
        require(first.local == second.local &&
                    first.orders == second.orders,
                "contact trace conjugate chart agreement");
        EC trace = first.point.add(second.point);
        EC trace_frobenius =
            trace.zero
                ? EC{}
                : EC(trace.x.power(prime), trace.y.power(prime));
        require(trace == trace_frobenius,
                "contact trace descends to base field");
        out.local = first.local;
        out.infinity_conjugates = int(first.point.zero) + int(second.point.zero);
        trace_zero = trace.zero;
        if (!trace.zero) {
            trace_x = scalar(trace.x);
            trace_y = scalar(trace.y);
        }
    }
    modulus = saved_modulus;
    out.point = trace_zero ? EC{}
                           : EC(F(Poly<Z>{trace_x}), F(Poly<Z>{trace_y}));
    require(times(out.point, order).zero,
            "contact descended trace in P192 subgroup");
    return out;
}

bool qc_place_contains(const QCPlace& place, const Z& x, const Z& y) {
    return place.u.eval(x) == Z(0) && place.v.eval(x) == y;
}

void qc_append_place_constraints(
    Space& constraints, const QuarticKM& km, const QCPlace& place,
    bool contact, const std::map<std::array<int, 3>, Z>& terms) {
    Poly<Z> x{Z(0), Z(1)};
    std::vector<Poly<Z>> values;
    for (const auto& monomial : km.mons) {
        values.push_back((poly_power(x, monomial[0]) *
                          poly_power(place.v, monomial[1])) %
                         place.u);
    }
    for (int coefficient = 0; coefficient < place.u.degree(); ++coefficient) {
        Vector row;
        for (const auto& value : values) {
            row.push_back(qc_coefficient(value, coefficient));
        }
        constraints.push_back(std::move(row));
    }
    if (!contact) {
        return;
    }
    const auto [fx, fy] = qc_curve_partials(terms, place.u, place.v);
    for (int coefficient = 0; coefficient < place.u.degree(); ++coefficient) {
        Vector row;
        for (const auto& monomial : km.mons) {
            Poly<Z> sx, sy;
            if (monomial[0]) {
                sx = (poly_power(x, monomial[0] - 1) *
                      poly_power(place.v, monomial[1]))
                         .scale(Z(monomial[0]));
            }
            if (monomial[1]) {
                sy = (poly_power(x, monomial[0]) *
                      poly_power(place.v, monomial[1] - 1))
                         .scale(Z(monomial[1]));
            }
            auto tangent = (fy * sx - fx * sy) % place.u;
            row.push_back(qc_coefficient(tangent, coefficient));
        }
        constraints.push_back(std::move(row));
    }
}

Class qc_effective_divisor(
    QuarticKM& km, const std::vector<std::pair<QCPlace, bool>>& anchors,
    const std::vector<QCPlace>& residual,
    const std::map<std::array<int, 3>, Z>& terms) {
    const Fiber* auxiliary = nullptr;
    for (const auto& fiber : km.fibers) {
        bool disjoint = true;
        for (int index : fiber.support) {
            Z x(km.points[size_t(index)].x);
            Z y = km.points[size_t(index)].y;
            for (const auto& [place, contact] : anchors) {
                (void)contact;
                disjoint = disjoint && !qc_place_contains(place, x, y);
            }
            for (const auto& place : residual) {
                disjoint = disjoint && !qc_place_contains(place, x, y);
            }
        }
        if (disjoint) {
            auxiliary = &fiber;
            break;
        }
    }
    require(auxiliary != nullptr, "contact disjoint KM auxiliary");
    Space constraints;
    for (const auto& [place, contact] : anchors) {
        qc_append_place_constraints(constraints, km, place, contact, terms);
    }
    for (const auto& place : residual) {
        qc_append_place_constraints(constraints, km, place, false, terms);
    }
    for (int index : auxiliary->support) {
        const auto& point = km.points[size_t(index)];
        Vector row;
        for (const auto& monomial : km.mons) {
            row.push_back(zpow(Z(point.x), monomial[0]) *
                          zpow(point.y, monomial[1]));
        }
        constraints.push_back(std::move(row));
    }
    require(constraints.size() == 12,
            "contact effective divisor degree twelve");
    auto coefficients = nullspace(constraints, int(km.mons.size()));
    require(coefficients.size() == 22,
            "contact effective divisor RR dimension");
    Space values;
    for (const auto& row : coefficients) {
        values.push_back(linear_combination(row, km.v3));
    }
    return {row_basis(values, evaluation_count)};
}

EC qc_scaled(EC point, mpz_class scalar_value) {
    if (scalar_value < 0) {
        point = point.neg();
        scalar_value = -scalar_value;
    }
    return times(point, scalar_value);
}

std::string qc_image_key(const EC& point) {
    require(!point.zero, "contact finite image key");
    return scalar(point.x).x.get_str() + ":" + scalar(point.y).x.get_str();
}

struct QCRelation {
    size_t ordinal = 0;
    size_t pencil = 0;
    std::vector<size_t> anchors;
    QCConic conic;
    QCIntersection intersection;
    std::vector<EC> residual_traces;
    SparseRow place_row;
    SparseRow target_row;
};

struct QCCore {
    size_t vertices = 0;
    size_t edges = 0;
    size_t rounds = 0;
};

QCCore qc_two_core(const std::vector<SparseRow>& rows, size_t vertices) {
    std::vector<bool> active_edge(rows.size(), true), active_vertex(vertices, true);
    size_t rounds = 0;
    while (true) {
        std::vector<size_t> degree(vertices);
        for (size_t edge = 0; edge < rows.size(); ++edge) {
            if (!active_edge[edge]) {
                continue;
            }
            for (const auto& [vertex, coefficient] : rows[edge]) {
                (void)coefficient;
                if (active_vertex[size_t(vertex)]) {
                    ++degree[size_t(vertex)];
                }
            }
        }
        std::vector<bool> remove(vertices);
        bool changed = false;
        for (size_t vertex = 0; vertex < vertices; ++vertex) {
            if (active_vertex[vertex] && degree[vertex] <= 1) {
                remove[vertex] = true;
                changed = true;
            }
        }
        if (!changed) {
            break;
        }
        ++rounds;
        for (size_t edge = 0; edge < rows.size(); ++edge) {
            if (!active_edge[edge]) {
                continue;
            }
            for (const auto& [vertex, coefficient] : rows[edge]) {
                (void)coefficient;
                if (remove[size_t(vertex)]) {
                    active_edge[edge] = false;
                    break;
                }
            }
        }
        for (size_t vertex = 0; vertex < vertices; ++vertex) {
            if (remove[vertex]) {
                active_vertex[vertex] = false;
            }
        }
    }
    QCCore out;
    for (bool active : active_vertex) {
        out.vertices += active;
    }
    for (bool active : active_edge) {
        out.edges += active;
    }
    out.rounds = rounds;
    return out;
}

struct QCArm {
    std::string name;
    size_t raw = 0;
    size_t rank_drop = 0;
    size_t y_chart = 0;
    size_t singular = 0;
    size_t elimination_failure = 0;
    size_t rejected_pattern = 0;
    size_t km_checks = 0;
    size_t p192_checks = 0;
    size_t rational_places = 0;
    size_t quadratic_places = 0;
    size_t local_images = 0;
    size_t infinity_images = 0;
    std::map<std::string, size_t> patterns;
    std::map<std::string, int> place_index;
    std::vector<QCRelation> relations;
    std::vector<SparseRow> place_rows;
    std::vector<SparseRow> target_rows;
    std::vector<SparseRow> place_differences;
    std::vector<SparseRow> target_differences;
    Elimination place_elimination;
    Elimination target_elimination;
    Elimination difference_elimination;
    Elimination target_difference_elimination;
    Elimination combined_elimination;
    QCCore core;
    size_t private_places = 0;
    size_t repeated_places = 0;
};

void qc_emit_point(std::ostream& out, const EC& point) {
    out << "{\"infinity\":" << (point.zero ? "true" : "false");
    if (!point.zero) {
        out << ",\"x\":\"" << scalar(point.x).x << "\",\"y\":\""
            << scalar(point.y).x << '"';
    }
    out << '}';
}

QCPlace qc_read_place(const Json& value) {
    QCPlace place;
    for (const auto& coefficient : value.at("factor").arr) {
        place.u.c.emplace_back(Z(mpz_class(coefficient.scalar)));
    }
    for (const auto& coefficient : value.at("Y").arr) {
        place.v.c.emplace_back(Z(mpz_class(coefficient.scalar)));
    }
    place.key = value.at("place_key").scalar;
    place.fiber_index = value.at("fiber_index").integer();
    require(place.u.degree() == 2 && place.u.c.back() == Z(1),
            "contact census quadratic place");
    require(place.key == qc_poly_text(place.u) + "|" + qc_poly_text(place.v),
            "contact census place key");
    return place;
}

void qc_self_test() {
    prime = mpz_class(19);
    modulus = Poly<Z>{Z(0), Z(1)};
    // F = y^2 - x^2 + (x^2+1)(x^2+2), with Z=(x^2+1,y-x).
    std::map<std::array<int, 3>, Z> terms;
    terms[{4, 0, 0}] = Z(1);
    terms[{2, 0, 2}] = Z(2);
    terms[{0, 0, 4}] = Z(2);
    terms[{0, 2, 2}] = Z(1);
    QCPlace place{Poly<Z>{Z(1), Z(0), Z(1)},
                  Poly<Z>{Z(0), Z(1)}, "1,0,1|0,1", 0};
    require(qc_curve_value(terms, place.u, place.v).degree() < 0,
            "contact toy place incidence");
    auto rows = qc_contact_rows(terms, place);
    auto pencil = qc_pencil(rows);
    size_t proper = 0;
    for (int lambda = 0; lambda < 19; ++lambda) {
        auto member = qc_member(pencil, Z(lambda), false);
        if (member.c[2] == Z(0) || qc_conic_determinant(member) == Z(0)) {
            continue;
        }
        require(qc_conic_value(member, Poly<Z>{Z(0), Z(1)}, place.v,
                               place.u)
                    .degree() < 0,
                "contact toy member incidence");
        ++proper;
    }
    require(proper > 0, "contact toy proper pencil member");
    auto lambda = qc_hash_lambda("contact-self-test", place.key, 7);
    require(lambda.x >= 0 && lambda.x < prime,
            "contact toy hash-to-field range");
    Poly<Z> split{Z(4), Z(0), Z(-5), Z(0), Z(1)};
    auto factors = qc_factor_squarefree(split);
    require(factors.size() == 4,
            "contact toy four-linear residual classification");
    auto mutated = place.v + Poly<Z>{Z(1)};
    reject_control([&] {
        require(qc_curve_value(terms, place.u, mutated).degree() < 0,
                "contact changed place incidence");
    });
    std::cout
        << "{\"scope\":\"quadratic-contact-producer-nonscientific-controls\","
           "\"contact_rank_four\":true,\"proper_member\":true,"
           "\"factor_fixture\":true,\"hash_to_field\":true,"
           "\"mutation_rejected\":true,\"scientific_sources_read\":0,"
           "\"signed_independent_verdict\":false}\n";
}

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--self-test") {
            qc_self_test();
            return 0;
        }
        require(argc == 6,
                "usage: contact_producer model.json backmap.json accepted.json "
                "census.json output.json");
        auto model = read_json(argv[1]);
        auto backmap = read_json(argv[2]);
        auto accepted = read_json(argv[3]);
        auto census = read_json(argv[4]);
        Timer timer;
        prime = mpz_class(model.at("p").scalar);
        modulus = Poly<Z>{Z(0), Z(1)};
        const mpz_class order(
            "6277101735386680763835789423176059013767194773182842284081");
        require(prime == mpz_class(
                             "6277101735386680763835789423207666416083908700390324961279"),
                "contact frozen P192 field");
        require(accepted.at("factor_base_points").integer() == 9978 &&
                    accepted.at("projected_base_size").integer() == 9977 &&
                    accepted.at("rank_mod_r").integer() == 428,
                "contact accepted predecessor dimensions");
        require(census.at("complete_fibers").integer() == 225 &&
                    census.at("target_columns").integer() == 225,
                "contact complete census dimensions");
        auto terms = qc_read_terms(model);
        std::vector<QCPlace> places;
        std::vector<EC> place_sources;
        BRMap base_map(model, backmap);
        QCExtensionMap extension_map(model, backmap);
        QuarticKM km(model, accepted.at("pool"));
        const auto& encoded_places = census.at("degree2").arr;
        for (const auto& value : encoded_places) {
            auto place = qc_read_place(value);
            require(qc_curve_value(terms, place.u, place.v).degree() < 0,
                    "contact census place incidence");
            require(place.fiber_index >= 0 && place.fiber_index < 225,
                    "contact census fiber index");
            EC source = pc_read_point(
                census.at("fibers").arr[size_t(place.fiber_index)].at("source"));
            EC saved_trace = pc_read_point(value.at("trace"));
            require(times(source, 2) == saved_trace,
                    "contact census saved trace is twice source");
            auto replayed_trace = qc_trace(extension_map, place, order);
            require(replayed_trace.point == saved_trace,
                    "contact census extension trace replay");
            require(times(source, order).zero,
                    "contact census source P192 subgroup");
            place_sources.push_back(source);
            places.push_back(std::move(place));
        }
        require(!places.empty(),
                "contact census has no degree-two place; family inapplicable");
        require(places.size() > 1,
                "contact noncontact control requires two census places");

        std::vector<EC> columns;
        std::map<std::string, int> column_index;
        for (const auto& value : accepted.at("projected_base").arr) {
            EC point = pc_read_point(value);
            require(!point.zero, "contact finite predecessor column");
            require(column_index.emplace(qc_image_key(point), int(columns.size()))
                        .second,
                    "contact distinct predecessor column");
            columns.push_back(point);
        }
        auto label_image = [&](EC point) -> std::array<int, 2> {
            if (point.zero) {
                return {-1, 0};
            }
            Z y = scalar(point.y), negative = -y;
            int sign = 1;
            if (negative.x < y.x) {
                point = point.neg();
                sign = -1;
            }
            auto key = qc_image_key(point);
            auto found = column_index.find(key);
            if (found != column_index.end()) {
                return {found->second, sign};
            }
            int index = int(columns.size());
            column_index.emplace(std::move(key), index);
            columns.push_back(point);
            return {index, sign};
        };
        std::vector<std::array<int, 2>> old_projection;
        for (const auto& value : accepted.at("images").arr) {
            old_projection.push_back({value.at("projected_index").integer(),
                                      value.at("sign").integer()});
        }
        std::vector<int> reference;
        for (const auto& value :
             accepted.at("pool").at("split_fibers").arr[0].at("point_indices").arr) {
            reference.push_back(value.integer());
        }
        require(reference.size() == 4, "contact reference hyperplane support");
        timer.mark("inputs_census_extension_map_and_KM_setup");

        constexpr size_t raw_per_arm = 4096;
        auto collect = [&](bool contact) {
            QCArm arm;
            arm.name = contact ? "quadratic-contact" : "two-place-control";
            std::vector<QCPencil> pencils(places.size());
            std::vector<bool> valid_pencil(places.size());
            for (size_t i = 0; i < places.size(); ++i) {
                try {
                    Space rows = contact ? qc_contact_rows(terms, places[i])
                                         : qc_incidence_rows(places[i]);
                    if (!contact) {
                        auto second = qc_incidence_rows(
                            places[(i + 1) % places.size()]);
                        rows.insert(rows.end(), second.begin(), second.end());
                    }
                    pencils[i] = qc_pencil(std::move(rows));
                    valid_pencil[i] = true;
                } catch (const std::exception&) {
                    valid_pencil[i] = false;
                }
            }
            for (size_t ordinal = 0; ordinal < raw_per_arm; ++ordinal) {
                ++arm.raw;
                size_t first = ordinal % places.size();
                size_t second = (first + 1) % places.size();
                size_t local = ordinal / places.size();
                if (!valid_pencil[first]) {
                    ++arm.rank_drop;
                    continue;
                }
                std::string pencil_key = places[first].key;
                if (!contact) {
                    pencil_key += "||" + places[second].key;
                }
                bool infinity_member = local == 0;
                Z lambda = infinity_member
                               ? Z(0)
                               : qc_hash_lambda(
                                     contact
                                         ? "p192-quartic-quadratic-contact-v1"
                                         : "p192-quartic-two-place-control-v1",
                                     pencil_key, local);
                QCConic conic =
                    qc_member(pencils[first], lambda, infinity_member);
                if (conic.c[2] == Z(0)) {
                    ++arm.y_chart;
                    continue;
                }
                if (qc_conic_determinant(conic) == Z(0)) {
                    ++arm.singular;
                    continue;
                }
                Poly<Z> known = contact
                                    ? poly_power(places[first].u, 2)
                                    : places[first].u * places[second].u;
                QCIntersection intersection;
                try {
                    intersection = qc_intersection(terms, conic, known);
                } catch (const std::exception&) {
                    ++arm.elimination_failure;
                    continue;
                }
                ++arm.patterns[intersection.pattern];
                if (intersection.pattern != "1+1+1+1" &&
                    intersection.pattern != "1+1+2" &&
                    intersection.pattern != "2+2") {
                    ++arm.rejected_pattern;
                    continue;
                }
                std::vector<std::pair<QCPlace, bool>> anchors;
                anchors.push_back({places[first], contact});
                if (!contact) {
                    anchors.push_back({places[second], false});
                }
                require(km.zero(qc_effective_divisor(
                            km, anchors, intersection.factors, terms)),
                        "contact actual KM conic relation");
                ++arm.km_checks;

                QCRelation relation;
                relation.ordinal = ordinal;
                relation.pencil = first;
                relation.anchors.push_back(first);
                if (!contact) {
                    relation.anchors.push_back(second);
                }
                relation.conic = conic;
                relation.intersection = std::move(intersection);
                auto add_target = [&](const EC& point, int coefficient_value) {
                    auto label = label_image(point);
                    if (label[0] >= 0) {
                        relation.target_row[label[0]] +=
                            coefficient_value * label[1];
                    }
                };
                add_target(place_sources[first], contact ? 4 : 2);
                if (!contact) {
                    add_target(place_sources[second], 2);
                }
                for (int index : reference) {
                    auto label = old_projection[size_t(index)];
                    if (label[0] >= 0) {
                        relation.target_row[label[0]] -= 2 * label[1];
                    }
                }
                for (const auto& factor : relation.intersection.factors) {
                    auto [place_at, created] = arm.place_index.emplace(
                        factor.key, int(arm.place_index.size()));
                    (void)created;
                    relation.place_row[place_at->second] += 1;
                    EC trace;
                    if (factor.u.degree() == 1) {
                        ++arm.rational_places;
                        Z x = -factor.u.at(0);
                        Z y = factor.v.eval(x);
                        auto image = base_map.image(x, y);
                        arm.local_images += image.local;
                        arm.infinity_images += image.point.zero;
                        trace = image.point;
                    } else {
                        require(factor.u.degree() == 2,
                                "contact admitted factor degree");
                        ++arm.quadratic_places;
                        auto image = qc_trace(extension_map, factor, order);
                        arm.local_images += image.local;
                        arm.infinity_images += size_t(image.infinity_conjugates);
                        trace = image.point;
                    }
                    require(times(trace, order).zero,
                            "contact residual trace P192 subgroup");
                    relation.residual_traces.push_back(trace);
                    add_target(trace, 1);
                }
                row_clean(relation.place_row, order);
                row_clean(relation.target_row, order);
                EC sum;
                for (const auto& [column, coefficient_value] :
                     relation.target_row) {
                    sum = sum.add(qc_scaled(columns.at(size_t(column)),
                                            coefficient_value));
                }
                require(sum.zero, "contact transported P192 relation");
                ++arm.p192_checks;
                arm.place_rows.push_back(relation.place_row);
                arm.target_rows.push_back(relation.target_row);
                arm.relations.push_back(std::move(relation));
            }
            std::map<size_t, size_t> reference_relation;
            std::vector<size_t> frequencies(arm.place_index.size());
            for (size_t index = 0; index < arm.relations.size(); ++index) {
                for (const auto& [place, coefficient_value] :
                     arm.place_rows[index]) {
                    (void)coefficient_value;
                    ++frequencies[size_t(place)];
                }
                auto [at, inserted] = reference_relation.emplace(
                    arm.relations[index].pencil, index);
                if (inserted) {
                    continue;
                }
                SparseRow place_difference = arm.place_rows[index];
                row_add(place_difference, arm.place_rows[at->second], -1,
                        order);
                SparseRow target_difference = arm.target_rows[index];
                row_add(target_difference, arm.target_rows[at->second], -1,
                        order);
                EC sum;
                for (const auto& [column, coefficient_value] :
                     target_difference) {
                    sum = sum.add(qc_scaled(columns.at(size_t(column)),
                                            coefficient_value));
                }
                require(sum.zero,
                        "contact reference-difference P192 relation");
                arm.place_differences.push_back(std::move(place_difference));
                arm.target_differences.push_back(std::move(target_difference));
            }
            for (size_t frequency : frequencies) {
                arm.private_places += frequency == 1;
                arm.repeated_places += frequency > 1;
            }
            arm.place_elimination = eliminate(arm.place_rows, order);
            arm.target_elimination = eliminate(arm.target_rows, order);
            arm.difference_elimination =
                eliminate(arm.place_differences, order);
            arm.target_difference_elimination =
                eliminate(arm.target_differences, order);
            arm.core = qc_two_core(arm.place_rows, arm.place_index.size());
            return arm;
        };

        QCArm contact_arm = collect(true);
        timer.mark("contact_arm_geometry_KM_map_and_rows");
        QCArm control_arm = collect(false);
        timer.mark("two_place_control_geometry_KM_map_and_rows");
        auto finalize_combined = [&](QCArm& arm) {
            std::vector<SparseRow> combined;
            for (const auto& value : accepted.at("rows").arr) {
                combined.push_back(read_sparse(value, int(columns.size())));
            }
            combined.insert(combined.end(), arm.target_rows.begin(),
                            arm.target_rows.end());
            arm.combined_elimination = eliminate(combined, order);
        };
        finalize_combined(contact_arm);
        finalize_combined(control_arm);
        std::vector<SparseRow> pooled;
        for (const auto& value : accepted.at("rows").arr) {
            pooled.push_back(read_sparse(value, int(columns.size())));
        }
        pooled.insert(pooled.end(), contact_arm.target_rows.begin(),
                      contact_arm.target_rows.end());
        pooled.insert(pooled.end(), control_arm.target_rows.begin(),
                      control_arm.target_rows.end());
        auto pooled_elimination = eliminate(pooled, order);
        timer.mark("coefficient_aware_elimination_and_cores");

        int controls = 0;
        {
            std::vector<SparseRow> duplicate{{{0, 1}}, {{0, 1}}};
            auto result = eliminate(duplicate, order);
            require(result.rank == 1 && result.dependencies.size() == 1,
                    "contact dependency control");
            ++controls;
        }
        if (!contact_arm.target_rows.empty()) {
            auto changed = contact_arm.target_rows[0];
            ++changed.begin()->second;
            reject_control([&] {
                EC sum;
                for (const auto& [column, coefficient_value] : changed) {
                    sum = sum.add(qc_scaled(columns.at(size_t(column)),
                                            coefficient_value));
                }
                require(sum.zero, "contact changed target coefficient");
            });
            ++controls;
        }
        timer.mark("mutation_controls");

        std::cerr << "STAGES {\"stages\":[";
        for (size_t i = 0; i < timer.stages.size(); ++i) {
            if (i) {
                std::cerr << ',';
            }
            const auto& stage = timer.stages[i];
            std::cerr << "{\"name\":\"" << stage.name
                      << "\",\"wall_us\":" << stage.wall_us
                      << ",\"cpu_us\":" << stage.cpu_us << '}';
        }
        std::cerr << "]}\n";

        std::ofstream out(argv[5], std::ios::out | std::ios::trunc);
        require(bool(out), "contact output create");
        auto emit_arm = [&](const QCArm& arm) {
            out << "{\"name\":\"" << arm.name << "\",\"raw\":"
                << arm.raw << ",\"rank_drop\":" << arm.rank_drop
                << ",\"y_chart_rejections\":" << arm.y_chart
                << ",\"singular\":" << arm.singular
                << ",\"elimination_failures\":" << arm.elimination_failure
                << ",\"rejected_patterns\":" << arm.rejected_pattern
                << ",\"admitted\":" << arm.relations.size()
                << ",\"km_checks\":" << arm.km_checks
                << ",\"p192_checks\":" << arm.p192_checks
                << ",\"rational_place_occurrences\":" << arm.rational_places
                << ",\"quadratic_place_occurrences\":"
                << arm.quadratic_places << ",\"distinct_places\":"
                << arm.place_index.size() << ",\"private_places\":"
                << arm.private_places << ",\"repeated_places\":"
                << arm.repeated_places << ",\"local_images\":"
                << arm.local_images << ",\"infinity_images\":"
                << arm.infinity_images << ",\"place_rank\":"
                << arm.place_elimination.rank << ",\"place_nullity\":"
                << arm.place_elimination.dependencies.size()
                << ",\"target_rank\":" << arm.target_elimination.rank
                << ",\"target_nullity\":"
                << arm.target_elimination.dependencies.size()
                << ",\"difference_rows\":" << arm.place_differences.size()
                << ",\"difference_rank\":"
                << arm.difference_elimination.rank
                << ",\"difference_nullity\":"
                << arm.difference_elimination.dependencies.size()
                << ",\"target_difference_rank\":"
                << arm.target_difference_elimination.rank
                << ",\"target_difference_nullity\":"
                << arm.target_difference_elimination.dependencies.size()
                << ",\"combined_rank\":" << arm.combined_elimination.rank
                << ",\"combined_nullity\":"
                << arm.combined_elimination.dependencies.size()
                << ",\"core_vertices\":" << arm.core.vertices
                << ",\"core_edges\":" << arm.core.edges
                << ",\"peel_rounds\":" << arm.core.rounds
                << ",\"patterns\":[";
            bool comma = false;
            for (const auto& [pattern, count] : arm.patterns) {
                if (comma) {
                    out << ',';
                }
                comma = true;
                out << "{\"pattern\":\"" << pattern
                    << "\",\"count\":" << count << '}';
            }
            out << "],\"relations\":[";
            for (size_t i = 0; i < arm.relations.size(); ++i) {
                if (i) {
                    out << ',';
                }
                const auto& relation = arm.relations[i];
                out << "{\"ordinal\":" << relation.ordinal
                    << ",\"pencil\":" << relation.pencil
                    << ",\"anchors\":[";
                for (size_t j = 0; j < relation.anchors.size(); ++j) {
                    out << (j ? "," : "") << relation.anchors[j];
                }
                out << "],\"conic\":[";
                for (size_t j = 0; j < relation.conic.c.size(); ++j) {
                    out << (j ? "," : "") << '"'
                        << relation.conic.c[j].x << '"';
                }
                out << "],\"resultant\":";
                qc_emit_poly(out, relation.intersection.resultant);
                out << ",\"residual_u\":";
                qc_emit_poly(out, relation.intersection.residual_u);
                out << ",\"residual_v\":";
                qc_emit_poly(out, relation.intersection.residual_v);
                out << ",\"pattern\":\"" << relation.intersection.pattern
                    << "\",\"factors\":[";
                for (size_t j = 0;
                     j < relation.intersection.factors.size(); ++j) {
                    if (j) {
                        out << ',';
                    }
                    const auto& factor = relation.intersection.factors[j];
                    out << "{\"u\":";
                    qc_emit_poly(out, factor.u);
                    out << ",\"v\":";
                    qc_emit_poly(out, factor.v);
                    out << ",\"key\":\"" << factor.key
                        << "\",\"trace\":";
                    qc_emit_point(out, relation.residual_traces[j]);
                    out << '}';
                }
                out << "],\"place_row\":";
                emit_sparse(out, relation.place_row);
                out << ",\"target_row\":";
                emit_sparse(out, relation.target_row);
                out << '}';
            }
            out << "]}";
        };
        out << "{\"standing\":\"producer-unverified\","
               "\"scope\":\"P192 quadratic-contact and two-place conic "
               "relations\",\"census_places\":"
            << places.size() << ",\"raw_per_arm\":" << raw_per_arm
            << ",\"baseline_rows\":428,\"baseline_columns\":9977,"
               "\"total_columns\":"
            << columns.size() << ",\"pooled_rows\":" << pooled.size()
            << ",\"pooled_rank\":" << pooled_elimination.rank
            << ",\"pooled_nullity\":"
            << pooled_elimination.dependencies.size()
            << ",\"controls\":" << controls << ",\"arms\":[";
        emit_arm(contact_arm);
        out << ',';
        emit_arm(control_arm);
        out << "],\"new_columns\":[";
        for (size_t i = 9977; i < columns.size(); ++i) {
            if (i != 9977) {
                out << ',';
            }
            qc_emit_point(out, columns[i]);
        }
        out << "],\"stage_count\":" << timer.stages.size()
            << ",\"cost_scope\":\"one CPU paired 4096-member arms; "
               "predecessor and census costs charged separately\"}\n";
        require(bool(out), "contact output write");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "REJECT " << error.what() << '\n';
        return 1;
    }
}
