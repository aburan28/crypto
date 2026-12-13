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

// Complete affine degree-at-most-three basis:
// 1,x,y,x^2,xy,y^2,x^3,x^2y,xy^2,y^3.  This file deliberately keeps the
// section geometry separate from the independently written checker.
constexpr std::array<std::array<int, 2>, 10> cb_exponents{{
    {0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1},
    {0, 2}, {3, 0}, {2, 1}, {1, 2}, {0, 3},
}};

struct CBCubic {
    std::array<Z, 10> c{};
};

struct CBPlace {
    Poly<Z> u;
    Poly<Z> v;
    std::string key;
    int fiber_index = -1;
};

struct CBPencil {
    std::array<CBCubic, 2> basis{};
};

struct CBIntersection {
    Poly<Z> resultant;
    Poly<Z> residual_u;
    Poly<Z> residual_v;
    std::vector<CBPlace> factors;
    std::string pattern;
};

Z cb_coefficient(const Poly<Z>& polynomial, int index) {
    return index <= polynomial.degree() ? polynomial.at(index) : Z(0);
}

// Avoid construction tricks in the main code: this is the canonical shift
// helper used by the derivative and toy controls.
Poly<Z> cb_monomial(const Z& coefficient, int degree) {
    std::vector<Z> values(size_t(degree + 1));
    values[size_t(degree)] = coefficient;
    return Poly<Z>(values);
}

Poly<Z> cb_diff(const Poly<Z>& polynomial) {
    Poly<Z> out;
    for (int i = 1; i <= polynomial.degree(); ++i) {
        out = out + cb_monomial(Z(i) * polynomial.at(i), i - 1);
    }
    return out;
}

std::string cb_poly_text(const Poly<Z>& polynomial) {
    std::string out;
    for (int i = 0; i <= polynomial.degree(); ++i) {
        out += (i ? "," : "") + polynomial.at(i).x.get_str();
    }
    return out;
}

void cb_emit_poly(std::ostream& out, const Poly<Z>& polynomial) {
    out << '[';
    for (int i = 0; i <= polynomial.degree(); ++i) {
        out << (i ? "," : "") << '"' << polynomial.at(i).x << '"';
    }
    out << ']';
}

Z cb_cubic_value(const CBCubic& cubic, const Z& x, const Z& y) {
    Z out;
    for (size_t i = 0; i < cubic.c.size(); ++i) {
        out = out + cubic.c[i] * zpow(x, cb_exponents[i][0]) *
                        zpow(y, cb_exponents[i][1]);
    }
    return out;
}

Poly<Z> cb_cubic_value(const CBCubic& cubic, const Poly<Z>& x,
                       const Poly<Z>& y, const Poly<Z>& modulus_u) {
    Poly<Z> out;
    for (size_t i = 0; i < cubic.c.size(); ++i) {
        out = out + (poly_power(x, cb_exponents[i][0]) *
                     poly_power(y, cb_exponents[i][1]))
                        .scale(cubic.c[i]);
    }
    return out % modulus_u;
}

std::string cb_cubic_text(const CBCubic& cubic) {
    std::string out;
    for (size_t i = 0; i < cubic.c.size(); ++i) {
        out += (i ? "," : "") + cubic.c[i].x.get_str();
    }
    return out;
}

CBCubic cb_normalize(std::vector<Z> coefficients) {
    require(coefficients.size() == 10, "cubic coefficient width");
    size_t first = 0;
    while (first < coefficients.size() && coefficients[first] == Z(0)) {
        ++first;
    }
    require(first < coefficients.size(), "cubic nonzero");
    Z inverse = coefficients[first].inv();
    CBCubic out;
    for (size_t i = 0; i < coefficients.size(); ++i) {
        out.c[i] = coefficients[i] * inverse;
    }
    return out;
}

std::array<Poly<Z>, 10> cb_monomials(const Poly<Z>& u,
                                     const Poly<Z>& v) {
    Poly<Z> x{Z(0), Z(1)};
    std::array<Poly<Z>, 10> out;
    for (size_t i = 0; i < out.size(); ++i) {
        out[i] = (poly_power(x, cb_exponents[i][0]) *
                  poly_power(v, cb_exponents[i][1])) %
                 u;
    }
    return out;
}

std::array<Poly<Z>, 2> cb_curve_partials(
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

void cb_append_coeff_rows(Space& rows,
                          const std::array<Poly<Z>, 10>& values,
                          int degree) {
    for (int coefficient = 0; coefficient < degree; ++coefficient) {
        Vector row;
        for (const auto& value : values) {
            row.push_back(cb_coefficient(value, coefficient));
        }
        rows.push_back(std::move(row));
    }
}

Space cb_incidence_rows(const CBPlace& place) {
    require(place.u.degree() == 2 && place.u.c.back() == Z(1),
            "quadratic place modulus");
    Space rows;
    cb_append_coeff_rows(rows, cb_monomials(place.u, place.v), 2);
    return rows;
}

Space cb_contact_rows(const std::map<std::array<int, 3>, Z>& terms,
                      const CBPlace& place) {
    Space rows = cb_incidence_rows(place);
    Poly<Z> x{Z(0), Z(1)};
    const auto [fx, fy] = cb_curve_partials(terms, place.u, place.v);
    std::array<Poly<Z>, 10> sx{}, sy{};
    for (size_t i = 0; i < sx.size(); ++i) {
        if (cb_exponents[i][0]) {
            sx[i] = (poly_power(x, cb_exponents[i][0] - 1) *
                     poly_power(place.v, cb_exponents[i][1]))
                        .scale(Z(cb_exponents[i][0])) %
                    place.u;
        }
        if (cb_exponents[i][1]) {
            sy[i] = (poly_power(x, cb_exponents[i][0]) *
                     poly_power(place.v, cb_exponents[i][1] - 1))
                        .scale(Z(cb_exponents[i][1])) %
                    place.u;
        }
    }
    std::array<Poly<Z>, 10> tangent{};
    for (size_t i = 0; i < tangent.size(); ++i) {
        tangent[i] = (fy * sx[i] - fx * sy[i]) % place.u;
    }
    cb_append_coeff_rows(rows, tangent, 2);
    require(rows.size() == 4, "quadratic contact row count");
    return rows;
}

CBPencil cb_pencil(Space rows) {
    require(row_basis(rows, 10).size() == 8,
            "cubic constraint rank eight");
    auto kernel = nullspace(rows, 10);
    require(kernel.size() == 2, "cubic pencil dimension two");
    CBPencil pencil;
    for (size_t i = 0; i < 2; ++i) {
        pencil.basis[i] = cb_normalize(kernel[i]);
    }
    return pencil;
}

CBCubic cb_member(const CBPencil& pencil, const Z& lambda,
                  bool infinity_member) {
    std::vector<Z> coefficients(10);
    for (size_t i = 0; i < coefficients.size(); ++i) {
        coefficients[i] = infinity_member
                              ? pencil.basis[1].c[i]
                              : pencil.basis[0].c[i] +
                                    lambda * pencil.basis[1].c[i];
    }
    return cb_normalize(std::move(coefficients));
}

struct CBBivariate {
    std::map<std::array<int, 2>, Z> terms;
};

void cb_bivariate_clean(CBBivariate& polynomial) {
    for (auto at = polynomial.terms.begin(); at != polynomial.terms.end();) {
        if (at->second == Z(0)) {
            at = polynomial.terms.erase(at);
        } else {
            ++at;
        }
    }
}

CBBivariate cb_bivariate_shift(const CBBivariate& polynomial,
                                std::array<int, 2> shift, const Z& scale) {
    CBBivariate out;
    for (const auto& [exponent, coefficient] : polynomial.terms) {
        out.terms[{exponent[0] + shift[0], exponent[1] + shift[1]}] =
            coefficient * scale;
    }
    cb_bivariate_clean(out);
    return out;
}

CBBivariate cb_bivariate_add(CBBivariate left, const CBBivariate& right,
                              const Z& scale = Z(1)) {
    for (const auto& [exponent, coefficient] : right.terms) {
        left.terms[exponent] = left.terms[exponent] + scale * coefficient;
    }
    cb_bivariate_clean(left);
    return left;
}

std::pair<std::array<int, 2>, Z> cb_bivariate_lead(
    const CBBivariate& polynomial) {
    require(!polynomial.terms.empty(), "cubic Groebner nonzero lead");
    auto at = polynomial.terms.end();
    --at;
    return *at;
}

CBBivariate cb_bivariate_reduce(CBBivariate polynomial,
                                 const std::vector<CBBivariate>& basis) {
    CBBivariate remainder;
    while (!polynomial.terms.empty()) {
        auto [exponent, coefficient] = cb_bivariate_lead(polynomial);
        bool reduced = false;
        for (const auto& divisor : basis) {
            auto [divisor_exponent, divisor_coefficient] =
                cb_bivariate_lead(divisor);
            if (divisor_exponent[0] <= exponent[0] &&
                divisor_exponent[1] <= exponent[1]) {
                auto shifted = cb_bivariate_shift(
                    divisor,
                    {exponent[0] - divisor_exponent[0],
                     exponent[1] - divisor_exponent[1]},
                    coefficient * divisor_coefficient.inv());
                polynomial = cb_bivariate_add(std::move(polynomial), shifted,
                                               Z(-1));
                reduced = true;
                break;
            }
        }
        if (!reduced) {
            remainder.terms[exponent] = coefficient;
            polynomial.terms.erase(exponent);
        }
    }
    return remainder;
}

// Return true exactly when the three affine gradient polynomials have a
// common zero over the algebraic closure.  Buchberger over F_p is tiny here:
// three quadrics in two variables.
bool cb_affine_gradient_has_zero(std::vector<CBBivariate> basis) {
    for (auto& polynomial : basis) {
        cb_bivariate_clean(polynomial);
    }
    basis.erase(std::remove_if(basis.begin(), basis.end(),
                               [](const auto& value) {
                                   return value.terms.empty();
                               }),
                basis.end());
    for (auto& polynomial : basis) {
        auto [exponent, coefficient] = cb_bivariate_lead(polynomial);
        if (exponent == std::array<int, 2>{0, 0}) {
            return false;
        }
        polynomial = cb_bivariate_shift(polynomial, {0, 0},
                                         coefficient.inv());
    }
    std::vector<std::pair<size_t, size_t>> pairs;
    for (size_t i = 0; i < basis.size(); ++i) {
        for (size_t j = i + 1; j < basis.size(); ++j) {
            pairs.push_back({i, j});
        }
    }
    for (size_t cursor = 0; cursor < pairs.size(); ++cursor) {
        const auto [i, j] = pairs[cursor];
        auto [ei, ci] = cb_bivariate_lead(basis[i]);
        auto [ej, cj] = cb_bivariate_lead(basis[j]);
        std::array<int, 2> lcm{std::max(ei[0], ej[0]),
                               std::max(ei[1], ej[1])};
        auto s = cb_bivariate_add(
            cb_bivariate_shift(basis[i], {lcm[0] - ei[0], lcm[1] - ei[1]},
                                 cj),
            cb_bivariate_shift(basis[j], {lcm[0] - ej[0], lcm[1] - ej[1]},
                                 ci),
            Z(-1));
        s = cb_bivariate_reduce(std::move(s), basis);
        if (s.terms.empty()) {
            continue;
        }
        auto [exponent, coefficient] = cb_bivariate_lead(s);
        if (exponent == std::array<int, 2>{0, 0}) {
            return false;
        }
        s = cb_bivariate_shift(s, {0, 0}, coefficient.inv());
        size_t added = basis.size();
        basis.push_back(std::move(s));
        for (size_t k = 0; k < added; ++k) {
            pairs.push_back({k, added});
        }
        require(basis.size() < 64, "cubic Groebner basis cap");
    }
    return true;
}

bool cb_cubic_singular(const CBCubic& cubic) {
    std::array<CBBivariate, 3> derivatives;
    for (size_t i = 0; i < cubic.c.size(); ++i) {
        int x = cb_exponents[i][0], y = cb_exponents[i][1];
        int z = 3 - x - y;
        if (x) {
            derivatives[0].terms[{x - 1, y}] =
                derivatives[0].terms[{x - 1, y}] + cubic.c[i] * Z(x);
        }
        if (y) {
            derivatives[1].terms[{x, y - 1}] =
                derivatives[1].terms[{x, y - 1}] + cubic.c[i] * Z(y);
        }
        if (z) {
            derivatives[2].terms[{x, y}] =
                derivatives[2].terms[{x, y}] + cubic.c[i] * Z(z);
        }
    }
    if (cb_affine_gradient_has_zero(
            {derivatives[0], derivatives[1], derivatives[2]})) {
        return true;
    }
    // Infinity chart X=1,Z=0.  The omitted point [0:1:0] is checked below.
    std::array<Poly<Z>, 3> infinity;
    for (size_t i = 0; i < cubic.c.size(); ++i) {
        int x = cb_exponents[i][0], y = cb_exponents[i][1];
        int z = 3 - x - y;
        if (x && z == 0) {
            infinity[0] = infinity[0] + cb_monomial(cubic.c[i] * Z(x), y);
        }
        if (y && z == 0) {
            infinity[1] = infinity[1] +
                          cb_monomial(cubic.c[i] * Z(y), y - 1);
        }
        if (z == 1) {
            infinity[2] = infinity[2] + cb_monomial(cubic.c[i], y);
        }
    }
    Poly<Z> common;
    bool initialized = false;
    for (const auto& derivative : infinity) {
        if (derivative.degree() < 0) {
            continue;
        }
        common = initialized ? std::get<0>(xgcd(common, derivative)).monic()
                             : derivative.monic();
        initialized = true;
    }
    if (!initialized || common.degree() > 0) {
        return true;
    }
    return cubic.c[8] == Z(0) && Z(3) * cubic.c[9] == Z(0) &&
           cubic.c[5] == Z(0);
}

Poly<Z> cb_curve_value(const std::map<std::array<int, 3>, Z>& terms,
                       const Poly<Z>& u, const Poly<Z>& v) {
    Poly<Z> x{Z(0), Z(1)}, out;
    for (const auto& [exponent, coefficient] : terms) {
        out = out + (poly_power(x, exponent[0]) *
                     poly_power(v, exponent[1]))
                        .scale(coefficient);
    }
    return out % u;
}

void cb_equal_degree(Poly<Z> polynomial, int degree,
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
            cb_equal_degree(factor.monic(), degree, out);
            cb_equal_degree(polynomial.exact(factor).monic(), degree, out);
            return;
        }
    }
    throw std::runtime_error("contact equal-degree split cap exhausted");
}

std::vector<Poly<Z>> cb_factor_squarefree(Poly<Z> polynomial) {
    polynomial = polynomial.monic();
    require(polynomial.degree() == 4, "contact residual degree four");
    require(std::get<0>(xgcd(polynomial, cb_diff(polynomial))).degree() == 0,
            "contact residual squarefree");
    Poly<Z> x{Z(0), Z(1)}, remaining = polynomial, frobenius = x;
    std::vector<Poly<Z>> factors;
    for (int degree = 1; degree <= 2 && remaining.degree() > 0; ++degree) {
        frobenius = powmod(frobenius, prime, remaining);
        auto block = std::get<0>(xgcd(remaining, frobenius - x));
        if (block.degree() > 0) {
            cb_equal_degree(block.monic(), degree, factors);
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

std::array<Poly<Z>, 5> cb_y_coefficients(
    const std::map<std::array<int, 3>, Z>& terms) {
    std::array<Poly<Z>, 5> out{};
    for (const auto& [exponent, coefficient] : terms) {
        require(exponent[1] >= 0 && exponent[1] <= 4,
                "contact affine y degree");
        out[size_t(exponent[1])] =
            out[size_t(exponent[1])] +
            cb_monomial(coefficient, exponent[0]);
    }
    return out;
}

Poly<Z> cb_resultant_cubic_quadratic(
    const std::array<Poly<Z>, 4>& cubic,
    const std::array<Poly<Z>, 3>& quadratic) {
    std::array<std::array<Poly<Z>, 5>, 5> matrix{};
    for (int row = 0; row < 2; ++row) {
        for (int j = 0; j < 4; ++j) {
            matrix[size_t(row)][size_t(row + j)] = cubic[size_t(3 - j)];
        }
    }
    for (int row = 0; row < 3; ++row) {
        for (int j = 0; j < 3; ++j) {
            matrix[size_t(row + 2)][size_t(row + j)] =
                quadratic[size_t(2 - j)];
        }
    }
    std::array<Poly<Z>, 32> dynamic{};
    dynamic[0] = Poly<Z>{Z(1)};
    for (int mask = 0; mask < 32; ++mask) {
        int row = __builtin_popcount(unsigned(mask));
        if (row >= 5 || dynamic[size_t(mask)].degree() < 0) {
            continue;
        }
        for (int column = 0; column < 5; ++column) {
            if ((mask & (1 << column)) ||
                matrix[size_t(row)][size_t(column)].degree() < 0) {
                continue;
            }
            int greater = __builtin_popcount(
                unsigned(mask & ~((1 << (column + 1)) - 1)));
            auto term = dynamic[size_t(mask)] *
                        matrix[size_t(row)][size_t(column)];
            dynamic[size_t(mask | (1 << column))] =
                dynamic[size_t(mask | (1 << column))] +
                term.scale(greater % 2 ? Z(-1) : Z(1));
        }
    }
    return dynamic[31];
}

CBIntersection cb_intersection(
    const std::map<std::array<int, 3>, Z>& terms, CBCubic cubic,
    const Poly<Z>& known_x_factor) {
    require(cubic.c[9] != Z(0), "cubic y-leading chart");
    Z leading_inverse = cubic.c[9].inv();
    for (auto& coefficient : cubic.c) {
        coefficient = coefficient * leading_inverse;
    }
    Poly<Z> x{Z(0), Z(1)};
    std::array<Poly<Z>, 4> section{};
    for (size_t i = 0; i < cubic.c.size(); ++i) {
        section[size_t(cb_exponents[i][1])] =
            section[size_t(cb_exponents[i][1])] +
            cb_monomial(cubic.c[i], cb_exponents[i][0]);
    }
    require(section[3] == Poly<Z>{Z(1)}, "monic cubic y chart");
    std::array<std::array<Poly<Z>, 3>, 5> powers{};
    powers[0][0] = Poly<Z>{Z(1)};
    powers[1][1] = Poly<Z>{Z(1)};
    powers[2][2] = Poly<Z>{Z(1)};
    powers[3] = {(-section[0]), (-section[1]), (-section[2])};
    powers[4] = {section[2] * section[0],
                 (-section[0]) + section[2] * section[1],
                 (-section[1]) + section[2] * section[2]};
    std::array<Poly<Z>, 3> remainder{};
    auto by_y = cb_y_coefficients(terms);
    for (size_t degree = 0; degree < powers.size(); ++degree) {
        for (size_t coefficient = 0; coefficient < remainder.size();
             ++coefficient) {
            remainder[coefficient] = remainder[coefficient] +
                                     by_y[degree] * powers[degree][coefficient];
        }
    }
    CBIntersection out;
    out.resultant = cb_resultant_cubic_quadratic(section, remainder);
    require(out.resultant.degree() == 12,
            "proper quartic cubic intersection degree twelve");
    out.residual_u = out.resultant.exact(known_x_factor).monic();
    require(out.residual_u.degree() == 4,
            "cubic exact residual quartic");
    Poly<Z> l2 = remainder[1] - remainder[2] * section[2];
    Poly<Z> l1 = remainder[0] - remainder[2] * section[1];
    Poly<Z> l0 = (-remainder[2]) * section[0];
    Poly<Z> m1 = l2 * remainder[1] - remainder[2] * l1;
    Poly<Z> m0 = l2 * remainder[0] - remainder[2] * l0;
    auto [gcd, inverse_m1, ignored] = xgcd(m1, out.residual_u);
    (void)ignored;
    require(gcd.degree() == 0, "cubic residual y recovery unit");
    out.residual_v = ((-m0) * inverse_m1) % out.residual_u;
    require(cb_curve_value(terms, out.residual_u, out.residual_v).degree() < 0,
            "cubic residual quartic incidence");
    require(cb_cubic_value(cubic, x, out.residual_v, out.residual_u).degree() <
                0,
            "cubic residual section incidence");
    auto factors = cb_factor_squarefree(out.residual_u);
    Poly<Z> replay{Z(1)};
    for (const auto& factor : factors) {
        CBPlace place{factor, out.residual_v % factor, "", -1};
        place.key = cb_poly_text(place.u) + "|" + cb_poly_text(place.v);
        require(cb_curve_value(terms, place.u, place.v).degree() < 0,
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

Z cb_hash_lambda(const std::string& domain, const std::string& key,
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

std::map<std::array<int, 3>, Z> cb_read_terms(const Json& model) {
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

F cb_extension_power(F value, int exponent) {
    F out(1);
    for (int i = 0; i < exponent; ++i) {
        out = out * value;
    }
    return out;
}

constexpr int cb_series_precision = 112;

struct CBSeries {
    std::array<F, cb_series_precision> c{};
    CBSeries() = default;
    explicit CBSeries(const F& value) { c[0] = value; }
    CBSeries scale(const F& value) const {
        CBSeries out;
        for (size_t i = 0; i < c.size(); ++i) {
            out.c[i] = c[i] * value;
        }
        return out;
    }
    CBSeries operator+(const CBSeries& other) const {
        CBSeries out;
        for (size_t i = 0; i < c.size(); ++i) {
            out.c[i] = c[i] + other.c[i];
        }
        return out;
    }
    CBSeries operator-() const { return scale(F(-1)); }
    CBSeries operator-(const CBSeries& other) const { return *this + (-other); }
    CBSeries operator*(const CBSeries& other) const {
        CBSeries out;
        for (size_t i = 0; i < c.size(); ++i) {
            for (size_t j = 0; i + j < c.size(); ++j) {
                out.c[i + j] = out.c[i + j] + c[i] * other.c[j];
            }
        }
        return out;
    }
    CBSeries inverse() const {
        require(c[0] != F(0), "contact extension series unit");
        CBSeries out;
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
    CBSeries operator/(const CBSeries& other) const {
        return *this * other.inverse();
    }
    int order() const {
        int index = 0;
        while (index < cb_series_precision && c[size_t(index)] == F(0)) {
            ++index;
        }
        require(index < cb_series_precision,
                "contact extension series precision");
        return index;
    }
};

struct CBMapPolynomial {
    std::map<std::array<int, 2>, Z> terms;
    CBMapPolynomial partial(int axis) const {
        CBMapPolynomial out;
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
                            cb_extension_power(x, exponent[0]) *
                            cb_extension_power(y, exponent[1]);
        }
        return out;
    }
    CBSeries eval(const CBSeries& x, const CBSeries& y) const {
        std::array<CBSeries, 33> xp{}, yp{};
        xp[0] = CBSeries(F(1));
        yp[0] = CBSeries(F(1));
        for (size_t i = 1; i < xp.size(); ++i) {
            xp[i] = xp[i - 1] * x;
            yp[i] = yp[i - 1] * y;
        }
        CBSeries out;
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

CBMapPolynomial cb_read_map_polynomial(const Json& value) {
    CBMapPolynomial out;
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

struct CBMapImage {
    EC point;
    bool local = false;
    std::array<int, 4> orders{};
};

struct CBExtensionMap {
    CBMapPolynomial curve, fx, fy, a, b, v, m;
    CBExtensionMap(const Json& model, const Json& map) {
        for (const auto& term : model.at("terms").arr) {
            const auto& encoded = term.at("exponents").arr;
            curve.terms.emplace(
                std::array<int, 2>{encoded[0].integer(),
                                   encoded[1].integer()},
                Z(mpz_class(term.at("coefficient").scalar)));
        }
        fx = curve.partial(0);
        fy = curve.partial(1);
        a = cb_read_map_polynomial(map.at("X_numerator"));
        b = cb_read_map_polynomial(map.at("X_denominator"));
        v = cb_read_map_polynomial(map.at("Y_numerator"));
        m = cb_read_map_polynomial(map.at("Y_denominator"));
        require(map.at("curve_map_degree").integer() == 6,
                "contact extension map degree");
    }
    CBMapImage image(const F& x0, const F& y0) const {
        require(curve.eval(x0, y0) == F(0),
                "contact extension quartic incidence");
        F av = a.eval(x0, y0), bv = b.eval(x0, y0);
        F vv = v.eval(x0, y0), mv = m.eval(x0, y0);
        CBMapImage out;
        if (bv != F(0) && mv != F(0)) {
            out.point = EC(av / bv, vv / mv);
            return out;
        }
        out.local = true;
        CBSeries x(x0), y(y0);
        if (fy.eval(x0, y0) != F(0)) {
            x.c[1] = F(1);
            for (int n = 1; n < cb_series_precision; n *= 2) {
                y = y - curve.eval(x, y) / fy.eval(x, y);
            }
        } else {
            require(fx.eval(x0, y0) != F(0),
                    "contact extension smooth local chart");
            y.c[1] = F(1);
            for (int n = 1; n < cb_series_precision; n *= 2) {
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

struct CBTrace {
    EC point;
    bool local = false;
    int infinity_conjugates = 0;
};

CBTrace cb_trace(const CBExtensionMap& map, const CBPlace& place,
                 const mpz_class& order) {
    require(place.u.degree() == 2 && place.u.c.back() == Z(1),
            "contact trace quadratic place");
    auto saved_modulus = modulus;
    CBTrace out;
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

bool cb_place_contains(const CBPlace& place, const Z& x, const Z& y) {
    return place.u.eval(x) == Z(0) && place.v.eval(x) == y;
}

void cb_append_place_constraints(
    Space& constraints, const QuarticKM& km, const CBPlace& place,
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
            row.push_back(cb_coefficient(value, coefficient));
        }
        constraints.push_back(std::move(row));
    }
    if (!contact) {
        return;
    }
    const auto [fx, fy] = cb_curve_partials(terms, place.u, place.v);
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
            row.push_back(cb_coefficient(tangent, coefficient));
        }
        constraints.push_back(std::move(row));
    }
}

Class cb_effective_divisor(
    QuarticKM& km, const std::vector<std::pair<CBPlace, bool>>& anchors,
    const std::vector<CBPlace>& residual,
    const std::map<std::array<int, 3>, Z>& terms) {
    Space constraints;
    for (const auto& [place, contact] : anchors) {
        cb_append_place_constraints(constraints, km, place, contact, terms);
    }
    for (const auto& place : residual) {
        cb_append_place_constraints(constraints, km, place, false, terms);
    }
    require(constraints.size() == 12,
            "cubic effective divisor degree twelve");
    auto coefficients = nullspace(constraints, int(km.mons.size()));
    require(coefficients.size() == 22,
            "contact effective divisor RR dimension");
    Space values;
    for (const auto& row : coefficients) {
        values.push_back(linear_combination(row, km.v3));
    }
    return {row_basis(values, evaluation_count)};
}

EC cb_scaled(EC point, mpz_class scalar_value) {
    if (scalar_value < 0) {
        point = point.neg();
        scalar_value = -scalar_value;
    }
    return times(point, scalar_value);
}

std::string cb_image_key(const EC& point) {
    require(!point.zero, "contact finite image key");
    return scalar(point.x).x.get_str() + ":" + scalar(point.y).x.get_str();
}

struct CBRelation {
    size_t ordinal = 0;
    size_t pencil = 0;
    std::vector<size_t> anchors;
    CBCubic cubic;
    CBIntersection intersection;
    std::vector<EC> residual_traces;
    SparseRow place_row;
    SparseRow target_row;
};

struct CBCore {
    size_t vertices = 0;
    size_t edges = 0;
    size_t rounds = 0;
};

CBCore cb_two_core(const std::vector<SparseRow>& rows, size_t vertices) {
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
    CBCore out;
    for (bool active : active_vertex) {
        out.vertices += active;
    }
    for (bool active : active_edge) {
        out.edges += active;
    }
    out.rounds = rounds;
    return out;
}

struct CBArm {
    std::string name;
    size_t raw = 0;
    size_t rank_drop = 0;
    size_t duplicate_parameters = 0;
    size_t y_chart = 0;
    size_t singular = 0;
    size_t elimination_failure = 0;
    size_t nonproper_intersection = 0;
    size_t wrong_contact_multiplicity = 0;
    size_t y_recovery_failure = 0;
    size_t nonsquarefree_residual = 0;
    size_t incidence_failure = 0;
    size_t other_elimination_failure = 0;
    size_t rejected_pattern = 0;
    size_t km_checks = 0;
    size_t p192_checks = 0;
    size_t rational_places = 0;
    size_t quadratic_places = 0;
    size_t local_images = 0;
    size_t infinity_images = 0;
    std::map<std::string, size_t> patterns;
    std::map<std::string, int> place_index;
    std::vector<CBRelation> relations;
    std::vector<SparseRow> place_rows;
    std::vector<SparseRow> target_rows;
    std::vector<SparseRow> place_differences;
    std::vector<SparseRow> target_differences;
    Elimination place_elimination;
    Elimination target_elimination;
    Elimination difference_elimination;
    Elimination target_difference_elimination;
    Elimination combined_elimination;
    CBCore core;
    size_t private_places = 0;
    size_t repeated_places = 0;
};

void cb_emit_point(std::ostream& out, const EC& point) {
    out << "{\"infinity\":" << (point.zero ? "true" : "false");
    if (!point.zero) {
        out << ",\"x\":\"" << scalar(point.x).x << "\",\"y\":\""
            << scalar(point.y).x << '"';
    }
    out << '}';
}

CBPlace cb_read_place(const Json& value) {
    CBPlace place;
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
    require(place.key == cb_poly_text(place.u) + "|" + cb_poly_text(place.v),
            "contact census place key");
    return place;
}

void cb_self_test() {
    prime = mpz_class(101);
    modulus = Poly<Z>{Z(0), Z(1)};
    std::map<std::array<int, 3>, Z> terms;
    terms[{4, 0, 0}] = Z(1);
    terms[{0, 4, 0}] = Z(1);
    terms[{0, 0, 4}] = Z(1);
    std::array<CBPlace, 4> places{{
        {Poly<Z>{Z(1), Z(1), Z(1)}, Poly<Z>{Z(100), Z(100)}, "", 0},
        {Poly<Z>{Z(1), Z(4), Z(1)}, Poly<Z>{Z(17), Z(84)}, "", 1},
        {Poly<Z>{Z(1), Z(4), Z(1)}, Poly<Z>{Z(32), Z(69)}, "", 2},
        {Poly<Z>{Z(1), Z(4), Z(1)}, Poly<Z>{Z(69), Z(32)}, "", 3},
    }};
    for (auto& place : places) {
        place.key = cb_poly_text(place.u) + "|" + cb_poly_text(place.v);
        require(cb_curve_value(terms, place.u, place.v).degree() < 0,
                "cubic toy place incidence");
    }
    Space contact = cb_contact_rows(terms, places[0]);
    auto second_contact = cb_contact_rows(terms, places[1]);
    contact.insert(contact.end(), second_contact.begin(), second_contact.end());
    Space control;
    for (const auto& place : places) {
        auto rows = cb_incidence_rows(place);
        control.insert(control.end(), rows.begin(), rows.end());
    }
    auto contact_pencil = cb_pencil(contact);
    auto control_pencil = cb_pencil(control);
    CBCubic smooth;
    smooth.c[0] = smooth.c[6] = smooth.c[9] = Z(1);
    require(!cb_cubic_singular(smooth), "smooth Fermat cubic control");
    CBCubic singular;
    singular.c[6] = Z(1);
    require(cb_cubic_singular(singular), "singular cubic control");
    std::array<Poly<Z>, 4> resultant_cubic{
        Poly<Z>{Z(0), Z(0), Z(0), Z(-1)}, Poly<Z>{}, Poly<Z>{},
        Poly<Z>{Z(1)}};
    std::array<Poly<Z>, 3> resultant_quadratic{
        Poly<Z>{Z(-1)}, Poly<Z>{}, Poly<Z>{Z(1)}};
    require(cb_resultant_cubic_quadratic(resultant_cubic,
                                         resultant_quadratic) ==
                Poly<Z>{Z(-1), Z(0), Z(0), Z(0), Z(0), Z(0), Z(1)},
            "cubic-quadratic resultant fixture");
    size_t proper = 0;
    for (int lambda = 0; lambda < 101; ++lambda) {
        auto member = cb_member(contact_pencil, Z(lambda), false);
        if (member.c[9] == Z(0)) {
            continue;
        }
        for (size_t i = 0; i < 2; ++i) {
            require(cb_cubic_value(member, Poly<Z>{Z(0), Z(1)}, places[i].v,
                                   places[i].u)
                        .degree() < 0,
                    "cubic toy member incidence");
        }
        ++proper;
    }
    auto control_member = cb_member(control_pencil, Z(7), false);
    for (const auto& place : places) {
        require(cb_cubic_value(control_member, Poly<Z>{Z(0), Z(1)}, place.v,
                               place.u)
                    .degree() < 0,
                "cubic control member incidence");
    }
    require(proper > 0, "cubic toy proper pencil member");
    auto lambda = cb_hash_lambda("cubic-self-test", places[0].key, 7);
    require(lambda.x >= 0 && lambda.x < prime,
            "cubic toy hash-to-field range");
    Poly<Z> split{Z(4), Z(0), Z(-5), Z(0), Z(1)};
    auto factors = cb_factor_squarefree(split);
    require(factors.size() == 4,
            "contact toy four-linear residual classification");
    auto mutated = places[0].v + Poly<Z>{Z(1)};
    reject_control([&] {
        require(cb_curve_value(terms, places[0].u, mutated).degree() < 0,
                "cubic changed place incidence");
    });
    std::cout
        << "{\"scope\":\"cubic-bicontact-producer-nonscientific-controls\","
           "\"contact_rank_eight\":true,\"control_rank_eight\":true,"
           "\"proper_member\":true,"
           "\"factor_fixture\":true,\"resultant_fixture\":true,"
           "\"singular_fixture\":true,\"hash_to_field\":true,"
           "\"mutation_rejected\":true,\"scientific_sources_read\":0,"
           "\"signed_independent_verdict\":false}\n";
}

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--self-test") {
            cb_self_test();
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
        auto terms = cb_read_terms(model);
        std::vector<CBPlace> places;
        std::vector<EC> place_sources;
        BRMap base_map(model, backmap);
        CBExtensionMap extension_map(model, backmap);
        QuarticKM km(model, accepted.at("pool"));
        const auto& encoded_places = census.at("degree2").arr;
        for (const auto& value : encoded_places) {
            auto place = cb_read_place(value);
            require(cb_curve_value(terms, place.u, place.v).degree() < 0,
                    "contact census place incidence");
            require(place.fiber_index >= 0 && place.fiber_index < 225,
                    "contact census fiber index");
            EC source = pc_read_point(
                census.at("fibers").arr[size_t(place.fiber_index)].at("source"));
            EC saved_trace = pc_read_point(value.at("trace"));
            require(times(source, 2) == saved_trace,
                    "contact census saved trace is twice source");
            auto replayed_trace = cb_trace(extension_map, place, order);
            require(replayed_trace.point == saved_trace,
                    "contact census extension trace replay");
            require(times(source, order).zero,
                    "contact census source P192 subgroup");
            place_sources.push_back(source);
            places.push_back(std::move(place));
        }
        require(places.size() >= 4,
                "cubic paired arms require four census places");

        std::vector<EC> columns;
        std::map<std::string, int> column_index;
        for (const auto& value : accepted.at("projected_base").arr) {
            EC point = pc_read_point(value);
            require(!point.zero, "contact finite predecessor column");
            require(column_index.emplace(cb_image_key(point), int(columns.size()))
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
            auto key = cb_image_key(point);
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
            CBArm arm;
            arm.name = contact ? "cubic-bicontact" : "four-place-control";
            std::vector<CBPencil> pencils(places.size());
            std::vector<bool> valid_pencil(places.size());
            std::vector<std::set<mpz_class>> parameters(places.size());
            for (size_t i = 0; i < places.size(); ++i) {
                try {
                    Space rows;
                    size_t fixed_count = contact ? 2 : 4;
                    for (size_t offset = 0; offset < fixed_count; ++offset) {
                        const auto& place =
                            places[(i + offset) % places.size()];
                        auto next = contact ? cb_contact_rows(terms, place)
                                            : cb_incidence_rows(place);
                        rows.insert(rows.end(), next.begin(), next.end());
                    }
                    pencils[i] = cb_pencil(std::move(rows));
                    valid_pencil[i] = true;
                } catch (const std::exception&) {
                    valid_pencil[i] = false;
                }
            }
            for (size_t ordinal = 0; ordinal < raw_per_arm; ++ordinal) {
                ++arm.raw;
                size_t first = ordinal % places.size();
                size_t local = ordinal / places.size();
                if (!valid_pencil[first]) {
                    ++arm.rank_drop;
                    continue;
                }
                size_t fixed_count = contact ? 2 : 4;
                std::string pencil_key = arm.name;
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    pencil_key += "||" +
                                  places[(first + offset) % places.size()].key;
                }
                bool infinity_member = local == 0;
                Z lambda = infinity_member
                               ? Z(0)
                               : cb_hash_lambda(
                                     "p192-quartic-cubic-bicontact-v1",
                                     pencil_key, local);
                if (!infinity_member &&
                    !parameters[first].insert(lambda.x).second) {
                    ++arm.duplicate_parameters;
                    continue;
                }
                CBCubic cubic =
                    cb_member(pencils[first], lambda, infinity_member);
                if (cubic.c[9] == Z(0)) {
                    ++arm.y_chart;
                    continue;
                }
                if (cb_cubic_singular(cubic)) {
                    ++arm.singular;
                    continue;
                }
                Poly<Z> known{Z(1)};
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    const auto& place =
                        places[(first + offset) % places.size()];
                    known = known * (contact ? poly_power(place.u, 2)
                                             : place.u);
                }
                CBIntersection intersection;
                try {
                    intersection = cb_intersection(terms, cubic, known);
                } catch (const std::exception& error) {
                    ++arm.elimination_failure;
                    std::string message = error.what();
                    if (message.find("degree twelve") != std::string::npos) {
                        ++arm.nonproper_intersection;
                    } else if (message.find("nonexact polynomial division") !=
                                   std::string::npos ||
                               message.find("exact residual quartic") !=
                                   std::string::npos) {
                        ++arm.wrong_contact_multiplicity;
                    } else if (message.find("y recovery unit") !=
                               std::string::npos) {
                        ++arm.y_recovery_failure;
                    } else if (message.find("squarefree") !=
                               std::string::npos) {
                        ++arm.nonsquarefree_residual;
                    } else if (message.find("incidence") != std::string::npos ||
                               message.find("support product") !=
                                   std::string::npos ||
                               message.find("factor replay") !=
                                   std::string::npos) {
                        ++arm.incidence_failure;
                    } else {
                        ++arm.other_elimination_failure;
                    }
                    continue;
                }
                ++arm.patterns[intersection.pattern];
                if (intersection.pattern != "1+1+1+1" &&
                    intersection.pattern != "1+1+2" &&
                    intersection.pattern != "2+2") {
                    ++arm.rejected_pattern;
                    continue;
                }
                std::vector<std::pair<CBPlace, bool>> anchors;
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    anchors.push_back(
                        {places[(first + offset) % places.size()], contact});
                }
                require(km.zero(cb_effective_divisor(
                            km, anchors, intersection.factors, terms)),
                        "cubic actual KM section relation");
                ++arm.km_checks;

                CBRelation relation;
                relation.ordinal = ordinal;
                relation.pencil = first;
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    relation.anchors.push_back(
                        (first + offset) % places.size());
                }
                relation.cubic = cubic;
                relation.intersection = std::move(intersection);
                auto add_target = [&](const EC& point, int coefficient_value) {
                    auto label = label_image(point);
                    if (label[0] >= 0) {
                        relation.target_row[label[0]] +=
                            coefficient_value * label[1];
                    }
                };
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    add_target(place_sources[(first + offset) % places.size()],
                               contact ? 4 : 2);
                }
                for (int index : reference) {
                    auto label = old_projection[size_t(index)];
                    if (label[0] >= 0) {
                        relation.target_row[label[0]] -= 3 * label[1];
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
                        auto image = cb_trace(extension_map, factor, order);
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
                    sum = sum.add(cb_scaled(columns.at(size_t(column)),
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
                    sum = sum.add(cb_scaled(columns.at(size_t(column)),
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
            arm.core = cb_two_core(arm.place_rows, arm.place_index.size());
            return arm;
        };

        CBArm contact_arm = collect(true);
        timer.mark("cubic_bicontact_arm_geometry_KM_map_and_rows");
        CBArm control_arm = collect(false);
        timer.mark("four_place_control_geometry_KM_map_and_rows");
        auto finalize_combined = [&](CBArm& arm) {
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
                    sum = sum.add(cb_scaled(columns.at(size_t(column)),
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
        auto emit_arm = [&](const CBArm& arm) {
            require(arm.elimination_failure ==
                        arm.nonproper_intersection +
                            arm.wrong_contact_multiplicity +
                            arm.y_recovery_failure +
                            arm.nonsquarefree_residual +
                            arm.incidence_failure +
                            arm.other_elimination_failure,
                    "cubic rejection partition");
            out << "{\"name\":\"" << arm.name << "\",\"raw\":"
                << arm.raw << ",\"rank_drop\":" << arm.rank_drop
                << ",\"duplicate_parameters\":"
                << arm.duplicate_parameters
                << ",\"y_chart_rejections\":" << arm.y_chart
                << ",\"singular\":" << arm.singular
                << ",\"elimination_failures\":" << arm.elimination_failure
                << ",\"nonproper_intersections\":"
                << arm.nonproper_intersection
                << ",\"wrong_contact_multiplicities\":"
                << arm.wrong_contact_multiplicity
                << ",\"y_recovery_failures\":" << arm.y_recovery_failure
                << ",\"nonsquarefree_residuals\":"
                << arm.nonsquarefree_residual
                << ",\"incidence_failures\":" << arm.incidence_failure
                << ",\"other_elimination_failures\":"
                << arm.other_elimination_failure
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
                out << "],\"cubic\":[";
                for (size_t j = 0; j < relation.cubic.c.size(); ++j) {
                    out << (j ? "," : "") << '"'
                        << relation.cubic.c[j].x << '"';
                }
                out << "],\"resultant\":";
                cb_emit_poly(out, relation.intersection.resultant);
                out << ",\"residual_u\":";
                cb_emit_poly(out, relation.intersection.residual_u);
                out << ",\"residual_v\":";
                cb_emit_poly(out, relation.intersection.residual_v);
                out << ",\"pattern\":\"" << relation.intersection.pattern
                    << "\",\"factors\":[";
                for (size_t j = 0;
                     j < relation.intersection.factors.size(); ++j) {
                    if (j) {
                        out << ',';
                    }
                    const auto& factor = relation.intersection.factors[j];
                    out << "{\"u\":";
                    cb_emit_poly(out, factor.u);
                    out << ",\"v\":";
                    cb_emit_poly(out, factor.v);
                    out << ",\"key\":\"" << factor.key
                        << "\",\"trace\":";
                    cb_emit_point(out, relation.residual_traces[j]);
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
               "\"scope\":\"P192 cubic-bicontact and four-place cubic "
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
            cb_emit_point(out, columns[i]);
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
