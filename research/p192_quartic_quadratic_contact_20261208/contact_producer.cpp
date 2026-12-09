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
        auto accepted = read_json(argv[3]);
        auto census = read_json(argv[4]);
        prime = mpz_class(model.at("p").scalar);
        modulus = Poly<Z>{Z(0), Z(1)};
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
        for (const auto& value : census.at("degree2").arr) {
            auto place = qc_read_place(value);
            require(qc_curve_value(terms, place.u, place.v).degree() < 0,
                    "contact census place incidence");
            places.push_back(std::move(place));
        }
        require(!places.empty(),
                "contact census has no degree-two place; family inapplicable");
        size_t contact_rank_four = 0;
        for (const auto& place : places) {
            (void)qc_pencil(qc_contact_rows(terms, place));
            ++contact_rank_four;
        }
        // The scientific collector is fail-closed until the paired checker and
        // KM/transport emission path are present in the same source checkpoint.
        // Reaching this point proves only that a future admitted census binds to
        // rank-four contact pencils; it deliberately creates no result file.
        (void)argv[2];
        (void)argv[5];
        require(contact_rank_four == 0,
                "contact scientific emission not yet checkpoint-complete");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "REJECT " << error.what() << '\n';
        return 1;
    }
}
