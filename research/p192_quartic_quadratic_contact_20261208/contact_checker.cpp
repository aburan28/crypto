#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_relation_openssl_check_main
#include "../nist_cover_three_tests_20261116/relation_openssl_check.cpp"
#undef main
#pragma GCC diagnostic pop

#include <array>
#include <map>

// This checker intentionally does not include producer field, polynomial, or
// elimination code.  Its first checkpoint independently verifies the census
// places and four contact constraints before scientific relation replay is
// allowed to exist.
namespace contact_check {

mpz_class field_prime;

mpz_class mod(mpz_class value) {
    mpz_mod(value.get_mpz_t(), value.get_mpz_t(), field_prime.get_mpz_t());
    return value;
}

mpz_class field_inverse(const mpz_class& value) {
    mpz_class out;
    require(mpz_invert(out.get_mpz_t(), mod(value).get_mpz_t(),
                       field_prime.get_mpz_t()) != 0,
            "contact checker inverse");
    return out;
}

using Poly = std::vector<mpz_class>;
using Row = std::vector<mpz_class>;

void trim(Poly& polynomial) {
    for (auto& coefficient : polynomial) {
        coefficient = mod(coefficient);
    }
    while (!polynomial.empty() && polynomial.back() == 0) {
        polynomial.pop_back();
    }
}

Poly add(Poly left, const Poly& right, int sign = 1) {
    if (left.size() < right.size()) {
        left.resize(right.size());
    }
    for (size_t i = 0; i < right.size(); ++i) {
        left[i] = mod(left[i] + sign * right[i]);
    }
    trim(left);
    return left;
}

Poly scale(Poly polynomial, const mpz_class& scalar) {
    for (auto& coefficient : polynomial) {
        coefficient = mod(coefficient * scalar);
    }
    trim(polynomial);
    return polynomial;
}

Poly multiply(const Poly& left, const Poly& right) {
    if (left.empty() || right.empty()) {
        return {};
    }
    Poly out(left.size() + right.size() - 1);
    for (size_t i = 0; i < left.size(); ++i) {
        for (size_t j = 0; j < right.size(); ++j) {
            out[i + j] = mod(out[i + j] + left[i] * right[j]);
        }
    }
    trim(out);
    return out;
}

std::pair<Poly, Poly> divide(Poly dividend, const Poly& divisor) {
    require(!divisor.empty(), "contact checker polynomial divisor");
    Poly quotient(dividend.size() >= divisor.size()
                      ? dividend.size() - divisor.size() + 1
                      : 0);
    auto leading_inverse = field_inverse(divisor.back());
    while (!dividend.empty() && dividend.size() >= divisor.size()) {
        size_t shift = dividend.size() - divisor.size();
        auto coefficient = mod(dividend.back() * leading_inverse);
        quotient[shift] = coefficient;
        for (size_t i = 0; i < divisor.size(); ++i) {
            dividend[i + shift] =
                mod(dividend[i + shift] - coefficient * divisor[i]);
        }
        trim(dividend);
    }
    trim(quotient);
    return {quotient, dividend};
}

Poly remainder(Poly dividend, const Poly& divisor) {
    return divide(std::move(dividend), divisor).second;
}

Poly power(Poly value, int exponent, const Poly& modulus = {}) {
    Poly out{1};
    for (int i = 0; i < exponent; ++i) {
        out = multiply(out, value);
        if (!modulus.empty()) {
            out = remainder(std::move(out), modulus);
        }
    }
    return out;
}

mpz_class coefficient(const Poly& polynomial, size_t index) {
    return index < polynomial.size() ? polynomial[index] : mpz_class(0);
}

std::string text(const Poly& polynomial) {
    std::string out;
    for (size_t i = 0; i < polynomial.size(); ++i) {
        out += (i ? "," : "") + mod(polynomial[i]).get_str();
    }
    return out;
}

struct Place {
    Poly u;
    Poly v;
    std::string key;
};

using Terms = std::map<std::array<int, 3>, mpz_class>;

std::array<Poly, 6> monomials(const Place& place) {
    Poly x{0, 1};
    return {remainder(power(x, 2), place.u),
            remainder(multiply(x, place.v), place.u),
            remainder(power(place.v, 2), place.u),
            remainder(x, place.u), remainder(place.v, place.u), Poly{1}};
}

std::array<Poly, 2> partials(const Terms& terms, const Place& place) {
    Poly x{0, 1}, fx, fy;
    for (const auto& [exponent, value] : terms) {
        if (exponent[0]) {
            auto term = multiply(power(x, exponent[0] - 1),
                                 power(place.v, exponent[1]));
            fx = add(fx, scale(std::move(term), value * exponent[0]));
        }
        if (exponent[1]) {
            auto term = multiply(power(x, exponent[0]),
                                 power(place.v, exponent[1] - 1));
            fy = add(fy, scale(std::move(term), value * exponent[1]));
        }
    }
    return {remainder(std::move(fx), place.u),
            remainder(std::move(fy), place.u)};
}

void append_rows(std::vector<Row>& rows, const std::array<Poly, 6>& values) {
    for (size_t k = 0; k < 2; ++k) {
        Row row;
        for (const auto& value : values) {
            row.push_back(coefficient(value, k));
        }
        rows.push_back(std::move(row));
    }
}

std::vector<Row> contact_rows(const Terms& terms, const Place& place) {
    require(place.u.size() == 3 && mod(place.u.back()) == 1,
            "contact checker quadratic place");
    std::vector<Row> rows;
    append_rows(rows, monomials(place));
    auto [fx, fy] = partials(terms, place);
    Poly x{0, 1};
    std::array<Poly, 6> sx{scale(x, 2), place.v, Poly{}, Poly{1},
                           Poly{}, Poly{}};
    std::array<Poly, 6> sy{Poly{}, x, scale(place.v, 2), Poly{},
                           Poly{1}, Poly{}};
    std::array<Poly, 6> tangent{};
    for (size_t i = 0; i < tangent.size(); ++i) {
        tangent[i] = remainder(
            add(multiply(fy, sx[i]), multiply(fx, sy[i]), -1), place.u);
    }
    append_rows(rows, tangent);
    require(rows.size() == 4, "contact checker row count");
    return rows;
}

int rank(std::vector<Row> rows) {
    size_t pivot_row = 0;
    for (size_t column = 0; column < 6 && pivot_row < rows.size(); ++column) {
        size_t pivot = pivot_row;
        while (pivot < rows.size() && mod(rows[pivot][column]) == 0) {
            ++pivot;
        }
        if (pivot == rows.size()) {
            continue;
        }
        std::swap(rows[pivot], rows[pivot_row]);
        auto inv = field_inverse(rows[pivot_row][column]);
        for (auto& value : rows[pivot_row]) {
            value = mod(value * inv);
        }
        for (size_t row = 0; row < rows.size(); ++row) {
            if (row == pivot_row) {
                continue;
            }
            auto factor = mod(rows[row][column]);
            for (size_t j = 0; j < rows[row].size(); ++j) {
                rows[row][j] =
                    mod(rows[row][j] - factor * rows[pivot_row][j]);
            }
        }
        ++pivot_row;
    }
    return int(pivot_row);
}

Poly curve_value(const Terms& terms, const Place& place) {
    Poly x{0, 1}, out;
    for (const auto& [exponent, value] : terms) {
        auto term = multiply(power(x, exponent[0]),
                             power(place.v, exponent[1]));
        out = add(out, scale(std::move(term), value));
    }
    return remainder(std::move(out), place.u);
}

Terms read_terms(const Json& model) {
    Terms terms;
    for (const auto& term : model.at("terms").arr) {
        std::array<int, 3> exponent{};
        for (size_t i = 0; i < exponent.size(); ++i) {
            exponent[i] = term.at("exponents").arr[i].integer();
        }
        terms.emplace(exponent, mpz_class(term.at("coefficient").scalar));
    }
    return terms;
}

Poly read_poly(const Json& value) {
    Poly polynomial;
    for (const auto& coefficient_value : value.arr) {
        polynomial.emplace_back(coefficient_value.scalar);
    }
    trim(polynomial);
    return polynomial;
}

Place read_place(const Json& value) {
    Place place{read_poly(value.at("factor")), read_poly(value.at("Y")),
                value.at("place_key").scalar};
    require(place.key == text(place.u) + "|" + text(place.v),
            "contact checker place key");
    return place;
}

void self_test() {
    field_prime = 19;
    Terms terms;
    terms[{4, 0, 0}] = 1;
    terms[{2, 0, 2}] = 2;
    terms[{0, 0, 4}] = 2;
    terms[{0, 2, 2}] = 1;
    Place place{{1, 0, 1}, {0, 1}, "1,0,1|0,1"};
    require(curve_value(terms, place).empty(),
            "contact checker toy place incidence");
    require(rank(contact_rows(terms, place)) == 4,
            "contact checker toy rank four");
    auto changed = place;
    changed.v = add(changed.v, Poly{1});
    must_reject([&] {
        require(curve_value(terms, changed).empty(),
                "contact checker changed place incidence");
    });
    std::cout
        << "{\"scope\":\"quadratic-contact-checker-nonscientific-controls\","
           "\"contact_rank_four\":true,\"pair_field_rows\":true,"
           "\"mutation_rejected\":true,\"scientific_sources_read\":0,"
           "\"signed_independent_verdict\":false}\n";
}

}  // namespace contact_check

int main(int argc, char** argv) {
    try {
        using namespace contact_check;
        if (argc == 2 && std::string(argv[1]) == "--self-test") {
            self_test();
            return 0;
        }
        require(argc == 6,
                "usage: contact_checker model.json backmap.json accepted.json "
                "census.json producer.json");
        auto model = read_json(argv[1]);
        auto accepted = read_json(argv[3]);
        auto census = read_json(argv[4]);
        field_prime = mpz_class(model.at("p").scalar);
        require(field_prime == mpz_class(
                                   "6277101735386680763835789423207666416083908700390324961279"),
                "contact checker frozen P192 field");
        require(accepted.at("factor_base_points").integer() == 9978 &&
                    accepted.at("projected_base_size").integer() == 9977 &&
                    accepted.at("rank_mod_r").integer() == 428,
                "contact checker predecessor dimensions");
        require(census.at("complete_fibers").integer() == 225,
                "contact checker complete census");
        auto terms = read_terms(model);
        size_t rank_four = 0;
        for (const auto& value : census.at("degree2").arr) {
            auto place = read_place(value);
            require(curve_value(terms, place).empty(),
                    "contact checker census place incidence");
            require(rank(contact_rows(terms, place)) == 4,
                    "contact checker census contact rank");
            ++rank_four;
        }
        require(rank_four > 0,
                "contact checker census has no quadratic place");
        (void)argv[2];
        (void)argv[5];
        require(rank_four == 0,
                "contact checker scientific replay not checkpoint-complete");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "REJECT " << error.what() << '\n';
        return 1;
    }
}
