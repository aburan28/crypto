#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main retained_relation_openssl_check_main
#include "../nist_cover_three_tests_20261116/relation_openssl_check.cpp"
#undef main
#pragma GCC diagnostic pop

#include <array>
#include <iomanip>
#include <map>
#include <set>
#include <openssl/evp.h>

// This checker intentionally does not include producer field, polynomial, or
// elimination code.  Its first checkpoint independently verifies the census
// places and eight contact constraints before scientific relation replay is
// allowed to exist.
namespace cubic_check {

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

Poly powmod(Poly value, mpz_class exponent, const Poly& modulus) {
    Poly out{1};
    while (exponent > 0) {
        if (mpz_odd_p(exponent.get_mpz_t())) {
            out = remainder(multiply(out, value), modulus);
        }
        exponent >>= 1;
        if (exponent > 0) {
            value = remainder(multiply(value, value), modulus);
        }
    }
    return out;
}

Poly monic(Poly polynomial) {
    trim(polynomial);
    require(!polynomial.empty(), "contact checker monic zero");
    return scale(std::move(polynomial), field_inverse(polynomial.back()));
}

Poly gcd(Poly left, Poly right) {
    trim(left);
    trim(right);
    while (!right.empty()) {
        auto next = remainder(left, right);
        left = std::move(right);
        right = std::move(next);
    }
    return monic(std::move(left));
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

constexpr std::array<std::array<int, 2>, 10> cubic_exponents{{
    {0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1},
    {0, 2}, {3, 0}, {2, 1}, {1, 2}, {0, 3},
}};

std::array<Poly, 10> monomials(const Place& place) {
    Poly x{0, 1};
    std::array<Poly, 10> out;
    for (size_t i = 0; i < out.size(); ++i) {
        out[i] = remainder(multiply(power(x, cubic_exponents[i][0]),
                                    power(place.v, cubic_exponents[i][1])),
                           place.u);
    }
    return out;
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

void append_rows(std::vector<Row>& rows, const std::array<Poly, 10>& values) {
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
    std::array<Poly, 10> sx{}, sy{};
    for (size_t i = 0; i < sx.size(); ++i) {
        if (cubic_exponents[i][0]) {
            sx[i] = remainder(
                scale(multiply(power(x, cubic_exponents[i][0] - 1),
                               power(place.v, cubic_exponents[i][1])),
                      cubic_exponents[i][0]),
                place.u);
        }
        if (cubic_exponents[i][1]) {
            sy[i] = remainder(
                scale(multiply(power(x, cubic_exponents[i][0]),
                               power(place.v, cubic_exponents[i][1] - 1)),
                      cubic_exponents[i][1]),
                place.u);
        }
    }
    std::array<Poly, 10> tangent{};
    for (size_t i = 0; i < tangent.size(); ++i) {
        tangent[i] = remainder(
            add(multiply(fy, sx[i]), multiply(fx, sy[i]), -1), place.u);
    }
    append_rows(rows, tangent);
    require(rows.size() == 4, "contact checker row count");
    return rows;
}

std::vector<Row> incidence_rows(const Place& place) {
    std::vector<Row> rows;
    append_rows(rows, monomials(place));
    return rows;
}

int rank(std::vector<Row> rows) {
    size_t pivot_row = 0;
    for (size_t column = 0; column < 10 && pivot_row < rows.size(); ++column) {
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

std::vector<Row> row_basis(std::vector<Row> rows) {
    std::map<size_t, Row> pivots;
    for (auto row : rows) {
        require(row.size() == 10, "cubic checker linear-space width");
        for (const auto& [column, pivot] : pivots) {
            auto value = mod(row[column]);
            if (value != 0) {
                for (size_t j = column; j < row.size(); ++j) {
                    row[j] = mod(row[j] - value * pivot[j]);
                }
            }
        }
        size_t column = 0;
        while (column < row.size() && mod(row[column]) == 0) {
            ++column;
        }
        if (column < row.size()) {
            auto inv = field_inverse(row[column]);
            for (size_t j = column; j < row.size(); ++j) {
                row[j] = mod(row[j] * inv);
            }
            pivots.emplace(column, std::move(row));
        }
    }
    for (auto reverse = pivots.rbegin(); reverse != pivots.rend(); ++reverse) {
        for (auto forward = pivots.begin(); forward->first < reverse->first;
             ++forward) {
            auto value = mod(forward->second[reverse->first]);
            if (value != 0) {
            for (size_t j = reverse->first; j < 10; ++j) {
                    forward->second[j] =
                        mod(forward->second[j] - value * reverse->second[j]);
                }
            }
        }
    }
    std::vector<Row> out;
    for (auto& [column, row] : pivots) {
        (void)column;
        out.push_back(std::move(row));
    }
    return out;
}

std::array<Row, 2> pencil_basis(const std::vector<Row>& constraints) {
    auto basis = row_basis(constraints);
    require(basis.size() == 8, "cubic checker pencil rank eight");
    std::vector<size_t> pivots;
    for (const auto& row : basis) {
        size_t column = 0;
        while (column < row.size() && row[column] == 0) {
            ++column;
        }
        require(column < row.size(), "contact checker nonzero pivot row");
        pivots.push_back(column);
    }
    std::array<Row, 2> out{};
    size_t at = 0;
    for (size_t free = 0; free < 10; ++free) {
        if (std::find(pivots.begin(), pivots.end(), free) != pivots.end()) {
            continue;
        }
        require(at < out.size(), "contact checker pencil nullity");
        out[at].assign(10, 0);
        out[at][free] = 1;
        for (size_t i = 0; i < pivots.size(); ++i) {
            out[at][pivots[i]] = mod(-basis[i][free]);
        }
        size_t first = 0;
        while (first < 10 && out[at][first] == 0) {
            ++first;
        }
        auto inv = field_inverse(out[at][first]);
        for (auto& value : out[at]) {
            value = mod(value * inv);
        }
        ++at;
    }
    require(at == 2, "contact checker pencil dimension two");
    return out;
}

Row cubic_member(const std::array<Row, 2>& basis, const mpz_class& lambda,
                 bool infinity_member) {
    Row out(10);
    for (size_t i = 0; i < out.size(); ++i) {
        out[i] = infinity_member ? basis[1][i]
                                 : mod(basis[0][i] + lambda * basis[1][i]);
    }
    size_t first = 0;
    while (first < out.size() && out[first] == 0) {
        ++first;
    }
    require(first < out.size(), "cubic checker nonzero section");
    auto inv = field_inverse(out[first]);
    for (auto& value : out) {
        value = mod(value * inv);
    }
    return out;
}

mpz_class hash_lambda(const std::string& domain, const std::string& key,
                      size_t local) {
    std::string message = domain + "\n" + key + "\n" + std::to_string(local);
    std::array<unsigned char, 32> digest{};
    unsigned length = 0;
    require(EVP_Digest(message.data(), message.size(), digest.data(), &length,
                       EVP_sha256(), nullptr) == 1 &&
                length == digest.size(),
            "contact checker hash-to-field");
    mpz_class integer;
    mpz_import(integer.get_mpz_t(), digest.size(), 1, 1, 1, 0,
               digest.data());
    return mod(integer);
}

Poly monomial(const mpz_class& value, size_t degree) {
    Poly out(degree + 1);
    out[degree] = mod(value);
    trim(out);
    return out;
}

std::array<Poly, 5> y_coefficients(const Terms& terms) {
    std::array<Poly, 5> out{};
    for (const auto& [exponent, value] : terms) {
        require(exponent[1] >= 0 && exponent[1] <= 4,
                "contact checker affine y degree");
        out[size_t(exponent[1])] =
            add(out[size_t(exponent[1])], monomial(value, exponent[0]));
    }
    return out;
}

struct Intersection {
    Poly resultant;
    Poly u;
    Poly v;
};

Poly cubic_quadratic_resultant(const std::array<Poly, 4>& cubic,
                               const std::array<Poly, 3>& quadratic) {
    std::array<std::array<Poly, 5>, 5> matrix{};
    for (size_t row = 0; row < 2; ++row) {
        for (size_t j = 0; j < 4; ++j) {
            matrix[row][row + j] = cubic[3 - j];
        }
    }
    for (size_t row = 0; row < 3; ++row) {
        for (size_t j = 0; j < 3; ++j) {
            matrix[row + 2][row + j] = quadratic[2 - j];
        }
    }
    std::array<Poly, 32> dynamic{};
    dynamic[0] = Poly{1};
    for (int mask = 0; mask < 32; ++mask) {
        int row = __builtin_popcount(unsigned(mask));
        if (row >= 5 || dynamic[size_t(mask)].empty()) {
            continue;
        }
        for (int column = 0; column < 5; ++column) {
            if ((mask & (1 << column)) ||
                matrix[size_t(row)][size_t(column)].empty()) {
                continue;
            }
            int greater = __builtin_popcount(
                unsigned(mask & ~((1 << (column + 1)) - 1)));
            auto term = multiply(dynamic[size_t(mask)],
                                 matrix[size_t(row)][size_t(column)]);
            dynamic[size_t(mask | (1 << column))] =
                add(dynamic[size_t(mask | (1 << column))], term,
                    greater % 2 ? -1 : 1);
        }
    }
    return dynamic[31];
}

Intersection intersection(const Terms& terms, Row cubic,
                          const Poly& known) {
    require(cubic.size() == 10 && cubic[9] != 0,
            "cubic checker y chart");
    auto leading_inverse = field_inverse(cubic[9]);
    for (auto& value : cubic) {
        value = mod(value * leading_inverse);
    }
    std::array<Poly, 4> section{};
    for (size_t i = 0; i < cubic.size(); ++i) {
        section[size_t(cubic_exponents[i][1])] =
            add(section[size_t(cubic_exponents[i][1])],
                monomial(cubic[i], size_t(cubic_exponents[i][0])));
    }
    require(section[3] == Poly{1}, "cubic checker monic y chart");
    std::array<std::array<Poly, 3>, 5> powers{};
    powers[0][0] = Poly{1};
    powers[1][1] = Poly{1};
    powers[2][2] = Poly{1};
    powers[3] = {scale(section[0], -1), scale(section[1], -1),
                 scale(section[2], -1)};
    powers[4] = {multiply(section[2], section[0]),
                 add(scale(section[0], -1),
                     multiply(section[2], section[1])),
                 add(scale(section[1], -1),
                     multiply(section[2], section[2]))};
    std::array<Poly, 3> reduced{};
    auto by_y = y_coefficients(terms);
    for (size_t degree = 0; degree < powers.size(); ++degree) {
        for (size_t coefficient_index = 0;
             coefficient_index < reduced.size(); ++coefficient_index) {
            reduced[coefficient_index] =
                add(reduced[coefficient_index],
                    multiply(by_y[degree], powers[degree][coefficient_index]));
        }
    }
    Intersection out;
    out.resultant = cubic_quadratic_resultant(section, reduced);
    require(out.resultant.size() == 13,
            "cubic checker complete degree twelve intersection");
    auto divided = divide(out.resultant, known);
    require(divided.second.empty(), "cubic checker exact known factor");
    out.u = monic(std::move(divided.first));
    require(out.u.size() == 5, "cubic checker residual quartic");
    auto extended = [](Poly left, Poly right) {
        Poly old_s{1}, s, old_t, t{1};
        while (!right.empty()) {
            auto [quotient, remainder_value] = divide(left, right);
            left = std::move(right);
            right = std::move(remainder_value);
            auto next_s = add(old_s, multiply(quotient, s), -1);
            old_s = std::move(s);
            s = std::move(next_s);
            auto next_t = add(old_t, multiply(quotient, t), -1);
            old_t = std::move(t);
            t = std::move(next_t);
        }
        auto inv = field_inverse(left.back());
        return std::array<Poly, 3>{scale(left, inv), scale(old_s, inv),
                                   scale(old_t, inv)};
    };
    Poly l2 = add(reduced[1], multiply(reduced[2], section[2]), -1);
    Poly l1 = add(reduced[0], multiply(reduced[2], section[1]), -1);
    Poly l0 = scale(multiply(reduced[2], section[0]), -1);
    Poly m1 = add(multiply(l2, reduced[1]), multiply(reduced[2], l1), -1);
    Poly m0 = add(multiply(l2, reduced[0]), multiply(reduced[2], l0), -1);
    auto bezout = extended(m1, out.u);
    require(bezout[0].size() == 1, "cubic checker residual y unit");
    out.v = remainder(scale(multiply(m0, bezout[1]), -1), out.u);
    return out;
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

using Sparse = std::map<int, mpz_class>;

void sparse_clean(Sparse& row) {
    for (auto iterator = row.begin(); iterator != row.end();) {
        iterator->second = reduce(iterator->second, order_r);
        if (iterator->second == 0) {
            iterator = row.erase(iterator);
        } else {
            ++iterator;
        }
    }
}

void sparse_add(Sparse& out, const Sparse& row, const mpz_class& scalar) {
    for (const auto& [column, value] : row) {
        out[column] = reduce(out[column] + scalar * value, order_r);
    }
    sparse_clean(out);
}

Sparse read_sparse(const Json& value, int width) {
    Sparse out;
    for (const auto& entry : value.arr) {
        require(entry.arr.size() == 2, "contact checker sparse shape");
        int column = entry.arr[0].integer();
        mpz_class coefficient_value(entry.arr[1].scalar);
        require(column >= 0 && column < width && coefficient_value != 0 &&
                    out.emplace(column, coefficient_value).second,
                "contact checker canonical sparse row");
    }
    return out;
}

struct Elimination {
    int rank = 0;
    std::vector<Sparse> dependencies;
};

Elimination eliminate(const std::vector<Sparse>& input) {
    std::map<int, std::pair<Sparse, Sparse>> pivots;
    Elimination out;
    for (size_t i = 0; i < input.size(); ++i) {
        Sparse row = input[i], witness{{int(i), 1}};
        sparse_clean(row);
        bool inserted = false;
        while (!row.empty()) {
            int column = row.rbegin()->first;
            auto found = pivots.find(column);
            if (found == pivots.end()) {
                mpz_class inv;
                require(mpz_invert(inv.get_mpz_t(), row[column].get_mpz_t(),
                                   order_r.get_mpz_t()) != 0,
                        "contact checker sparse pivot");
                for (auto& [j, value] : row) {
                    (void)j;
                    value = reduce(value * inv, order_r);
                }
                for (auto& [j, value] : witness) {
                    (void)j;
                    value = reduce(value * inv, order_r);
                }
                pivots.emplace(column,
                               std::make_pair(std::move(row),
                                              std::move(witness)));
                inserted = true;
                break;
            }
            auto scalar = -row[column];
            sparse_add(row, found->second.first, scalar);
            sparse_add(witness, found->second.second, scalar);
        }
        if (!inserted) {
            out.dependencies.push_back(std::move(witness));
        }
    }
    out.rank = int(pivots.size());
    for (const auto& witness : out.dependencies) {
        Sparse product;
        for (const auto& [index, scalar] : witness) {
            sparse_add(product, input.at(size_t(index)), scalar);
        }
        require(product.empty(), "contact checker dependency product");
    }
    return out;
}

struct Core {
    size_t vertices = 0;
    size_t edges = 0;
    size_t rounds = 0;
};

Core two_core(const std::vector<Sparse>& rows, size_t vertices) {
    std::vector<bool> active_edge(rows.size(), true), active_vertex(vertices, true);
    Core out;
    while (true) {
        std::vector<size_t> degree(vertices);
        for (size_t edge = 0; edge < rows.size(); ++edge) {
            if (!active_edge[edge]) {
                continue;
            }
            for (const auto& [vertex, value] : rows[edge]) {
                (void)value;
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
        ++out.rounds;
        for (size_t edge = 0; edge < rows.size(); ++edge) {
            if (!active_edge[edge]) {
                continue;
            }
            for (const auto& [vertex, value] : rows[edge]) {
                (void)value;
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
    for (bool active : active_vertex) {
        out.vertices += active;
    }
    for (bool active : active_edge) {
        out.edges += active;
    }
    return out;
}

Row read_cubic(const Json& value) {
    Row out;
    for (const auto& coefficient_value : value.arr) {
        out.emplace_back(coefficient_value.scalar);
    }
    require(out.size() == 10, "cubic checker section width");
    for (auto& coefficient_value : out) {
        coefficient_value = mod(coefficient_value);
    }
    return out;
}

Poly cubic_value(const Row& cubic, const Place& place) {
    auto values = monomials(place);
    Poly out;
    for (size_t i = 0; i < cubic.size(); ++i) {
        out = add(out, scale(values[i], cubic[i]));
    }
    return remainder(std::move(out), place.u);
}

using Bivariate = std::map<std::array<int, 2>, mpz_class>;

void bivariate_clean(Bivariate& polynomial) {
    for (auto at = polynomial.begin(); at != polynomial.end();) {
        at->second = mod(at->second);
        if (at->second == 0) {
            at = polynomial.erase(at);
        } else {
            ++at;
        }
    }
}

Bivariate bivariate_shift(const Bivariate& polynomial,
                           std::array<int, 2> shift,
                           const mpz_class& scalar) {
    Bivariate out;
    for (const auto& [exponent, value] : polynomial) {
        out[{exponent[0] + shift[0], exponent[1] + shift[1]}] =
            mod(value * scalar);
    }
    bivariate_clean(out);
    return out;
}

Bivariate bivariate_add(Bivariate left, const Bivariate& right,
                         const mpz_class& scalar = 1) {
    for (const auto& [exponent, value] : right) {
        left[exponent] = mod(left[exponent] + scalar * value);
    }
    bivariate_clean(left);
    return left;
}

std::pair<std::array<int, 2>, mpz_class> bivariate_lead(
    const Bivariate& polynomial) {
    require(!polynomial.empty(), "cubic checker Groebner nonzero lead");
    auto at = polynomial.end();
    --at;
    return *at;
}

Bivariate bivariate_reduce(Bivariate polynomial,
                            const std::vector<Bivariate>& basis) {
    Bivariate result;
    while (!polynomial.empty()) {
        auto [exponent, value] = bivariate_lead(polynomial);
        bool reduced = false;
        for (const auto& divisor : basis) {
            auto [divisor_exponent, divisor_value] = bivariate_lead(divisor);
            if (divisor_exponent[0] <= exponent[0] &&
                divisor_exponent[1] <= exponent[1]) {
                auto shifted = bivariate_shift(
                    divisor,
                    {exponent[0] - divisor_exponent[0],
                     exponent[1] - divisor_exponent[1]},
                    value * field_inverse(divisor_value));
                polynomial = bivariate_add(std::move(polynomial), shifted, -1);
                reduced = true;
                break;
            }
        }
        if (!reduced) {
            result[exponent] = value;
            polynomial.erase(exponent);
        }
    }
    return result;
}

bool affine_gradient_has_zero(std::vector<Bivariate> basis) {
    for (auto& polynomial : basis) {
        bivariate_clean(polynomial);
    }
    basis.erase(std::remove_if(basis.begin(), basis.end(),
                               [](const auto& value) {
                                   return value.empty();
                               }),
                basis.end());
    for (auto& polynomial : basis) {
        auto [exponent, value] = bivariate_lead(polynomial);
        if (exponent == std::array<int, 2>{0, 0}) {
            return false;
        }
        polynomial = bivariate_shift(polynomial, {0, 0},
                                      field_inverse(value));
    }
    std::vector<std::pair<size_t, size_t>> pairs;
    for (size_t i = 0; i < basis.size(); ++i) {
        for (size_t j = i + 1; j < basis.size(); ++j) {
            pairs.push_back({i, j});
        }
    }
    for (size_t cursor = 0; cursor < pairs.size(); ++cursor) {
        const auto [i, j] = pairs[cursor];
        auto [ei, ci] = bivariate_lead(basis[i]);
        auto [ej, cj] = bivariate_lead(basis[j]);
        std::array<int, 2> lcm{std::max(ei[0], ej[0]),
                               std::max(ei[1], ej[1])};
        auto s = bivariate_add(
            bivariate_shift(basis[i], {lcm[0] - ei[0], lcm[1] - ei[1]}, cj),
            bivariate_shift(basis[j], {lcm[0] - ej[0], lcm[1] - ej[1]}, ci),
            -1);
        s = bivariate_reduce(std::move(s), basis);
        if (s.empty()) {
            continue;
        }
        auto [exponent, value] = bivariate_lead(s);
        if (exponent == std::array<int, 2>{0, 0}) {
            return false;
        }
        s = bivariate_shift(s, {0, 0}, field_inverse(value));
        size_t added = basis.size();
        basis.push_back(std::move(s));
        for (size_t k = 0; k < added; ++k) {
            pairs.push_back({k, added});
        }
        require(basis.size() < 64, "cubic checker Groebner basis cap");
    }
    return true;
}

bool cubic_singular(const Row& cubic) {
    require(cubic.size() == 10, "cubic checker singularity width");
    std::array<Bivariate, 3> derivatives;
    for (size_t i = 0; i < cubic.size(); ++i) {
        int x = cubic_exponents[i][0], y = cubic_exponents[i][1];
        int z = 3 - x - y;
        if (x) {
            derivatives[0][{x - 1, y}] =
                mod(derivatives[0][{x - 1, y}] + cubic[i] * x);
        }
        if (y) {
            derivatives[1][{x, y - 1}] =
                mod(derivatives[1][{x, y - 1}] + cubic[i] * y);
        }
        if (z) {
            derivatives[2][{x, y}] =
                mod(derivatives[2][{x, y}] + cubic[i] * z);
        }
    }
    if (affine_gradient_has_zero(
            {derivatives[0], derivatives[1], derivatives[2]})) {
        return true;
    }
    std::array<Poly, 3> infinity;
    for (size_t i = 0; i < cubic.size(); ++i) {
        int x = cubic_exponents[i][0], y = cubic_exponents[i][1];
        int z = 3 - x - y;
        if (x && z == 0) {
            infinity[0] = add(infinity[0], monomial(cubic[i] * x, y));
        }
        if (y && z == 0) {
            infinity[1] = add(infinity[1], monomial(cubic[i] * y, y - 1));
        }
        if (z == 1) {
            infinity[2] = add(infinity[2], monomial(cubic[i], y));
        }
    }
    Poly common;
    bool initialized = false;
    for (const auto& derivative : infinity) {
        if (derivative.empty()) {
            continue;
        }
        common = initialized ? gcd(common, derivative) : monic(derivative);
        initialized = true;
    }
    if (!initialized || common.size() > 1) {
        return true;
    }
    return mod(cubic[8]) == 0 && mod(3 * cubic[9]) == 0 &&
           mod(cubic[5]) == 0;
}

void check_factor_irreducible(const Poly& factor) {
    require(factor.size() == 2 || factor.size() == 3,
            "contact checker admitted factor degree");
    require(factor.back() == 1, "contact checker monic factor");
    if (factor.size() == 2) {
        return;
    }
    Poly x{0, 1};
    auto first = powmod(x, field_prime, factor);
    require(first != x, "contact checker quadratic nonsplit");
    require(powmod(first, field_prime, factor) == x,
            "contact checker quadratic Frobenius closure");
}

Poly polynomial_derivative(const Poly& polynomial) {
    Poly out;
    for (size_t i = 1; i < polynomial.size(); ++i) {
        out = add(out, monomial(mpz_class(i) * polynomial[i], i - 1));
    }
    return out;
}

std::string factor_pattern(Poly polynomial) {
    polynomial = monic(std::move(polynomial));
    require(gcd(polynomial, polynomial_derivative(polynomial)).size() == 1,
            "contact checker squarefree residual");
    Poly remaining = polynomial, x{0, 1}, frobenius = x;
    std::vector<int> degrees;
    for (int degree = 1; degree <= 2 && remaining.size() > 1; ++degree) {
        frobenius = powmod(frobenius, field_prime, remaining);
        auto block = gcd(remaining, add(frobenius, x, -1));
        int block_degree = int(block.size()) - 1;
        require(block_degree % degree == 0,
                "contact checker distinct-degree block");
        for (int i = 0; i < block_degree / degree; ++i) {
            degrees.push_back(degree);
        }
        if (block_degree > 0) {
            auto divided = divide(remaining, block);
            require(divided.second.empty(),
                    "contact checker distinct-degree division");
            remaining = monic(std::move(divided.first));
            if (remaining.size() > 1) {
                frobenius = remainder(x, remaining);
                for (int i = 0; i < degree; ++i) {
                    frobenius = powmod(frobenius, field_prime, remaining);
                }
            }
        }
    }
    if (remaining.size() > 1) {
        degrees.push_back(int(remaining.size()) - 1);
    }
    std::sort(degrees.begin(), degrees.end());
    std::string out;
    for (int degree : degrees) {
        if (!out.empty()) {
            out += '+';
        }
        out += std::to_string(degree);
    }
    return out;
}

struct Q2 {
    mpz_class c = 0, d = 0;
    inline static mpz_class qa = 0, qb = 0;
    Q2() = default;
    Q2(long value) : c(reduce(value)) {}
    Q2(mpz_class constant, mpz_class linear = 0)
        : c(reduce(constant)), d(reduce(linear)) {}
    bool operator==(const Q2& other) const {
        return c == other.c && d == other.d;
    }
    bool operator!=(const Q2& other) const { return !(*this == other); }
    Q2 operator+(const Q2& other) const {
        return {reduce(c + other.c), reduce(d + other.d)};
    }
    Q2 operator-() const { return {reduce(-c), reduce(-d)}; }
    Q2 operator-(const Q2& other) const { return *this + (-other); }
    Q2 operator*(const Q2& other) const {
        mpz_class product = d * other.d;
        return {reduce(c * other.c - product * qb),
                reduce(c * other.d + d * other.c - product * qa)};
    }
    Q2 conjugate() const { return {reduce(c - d * qa), reduce(-d)}; }
    Q2 inverse() const {
        auto conjugated = conjugate();
        auto norm = reduce(c * conjugated.c - d * conjugated.d * qb);
        require(norm != 0, "contact checker extension inverse");
        auto inv = ::inverse(norm);
        return {reduce(conjugated.c * inv), reduce(conjugated.d * inv)};
    }
    Q2 operator/(const Q2& other) const { return *this * other.inverse(); }
};

Q2 qpower(Q2 value, int exponent) {
    Q2 out(1);
    for (int i = 0; i < exponent; ++i) {
        out = out * value;
    }
    return out;
}

Q2 qeval(const Polynomial& polynomial, const Q2& x, const Q2& y) {
    Q2 out;
    for (const auto& term : polynomial) {
        out = out + Q2(term.c) * qpower(x, term.x) * qpower(y, term.y);
    }
    return out;
}

constexpr size_t qprecision = 112;
using QSeries = std::array<Q2, qprecision>;

QSeries qmultiply(const QSeries& left, const QSeries& right) {
    QSeries out{};
    for (size_t i = 0; i < qprecision; ++i) {
        for (size_t j = 0; i + j < qprecision; ++j) {
            out[i + j] = out[i + j] + left[i] * right[j];
        }
    }
    return out;
}

QSeries qadd(QSeries left, const QSeries& right, int sign = 1) {
    for (size_t i = 0; i < qprecision; ++i) {
        left[i] = sign > 0 ? left[i] + right[i] : left[i] - right[i];
    }
    return left;
}

QSeries qscale(QSeries value, const Q2& scalar) {
    for (auto& coefficient_value : value) {
        coefficient_value = coefficient_value * scalar;
    }
    return value;
}

QSeries qinverse(const QSeries& value) {
    require(value[0] != Q2(0), "contact checker extension series unit");
    QSeries out{};
    out[0] = value[0].inverse();
    for (size_t n = 1; n < qprecision; ++n) {
        Q2 sum;
        for (size_t i = 1; i <= n; ++i) {
            sum = sum + value[i] * out[n - i];
        }
        out[n] = -sum * out[0];
    }
    return out;
}

QSeries qdivide(const QSeries& left, const QSeries& right) {
    return qmultiply(left, qinverse(right));
}

QSeries qseries_eval(const Polynomial& polynomial, const QSeries& x,
                     const QSeries& y) {
    int nx = 0, ny = 0;
    for (const auto& term : polynomial) {
        nx = std::max(nx, term.x);
        ny = std::max(ny, term.y);
    }
    std::vector<QSeries> xp(size_t(nx + 1)), yp(size_t(ny + 1));
    xp[0][0] = Q2(1);
    yp[0][0] = Q2(1);
    for (int i = 1; i <= nx; ++i) {
        xp[size_t(i)] = qmultiply(xp[size_t(i - 1)], x);
    }
    for (int i = 1; i <= ny; ++i) {
        yp[size_t(i)] = qmultiply(yp[size_t(i - 1)], y);
    }
    QSeries out{};
    for (const auto& term : polynomial) {
        out = qadd(out,
                   qscale(qmultiply(xp[size_t(term.x)], yp[size_t(term.y)]),
                          Q2(term.c)));
    }
    return out;
}

int qorder(const QSeries& series) {
    size_t index = 0;
    while (index < qprecision && series[index] == Q2(0)) {
        ++index;
    }
    require(index < qprecision,
            "contact checker extension series precision");
    return int(index);
}

struct QE {
    Q2 x, y;
    bool zero = true;
};

QE qeadd(const QE& left, const QE& right) {
    if (left.zero) {
        return right;
    }
    if (right.zero) {
        return left;
    }
    if (left.x == right.x && left.y == -right.y) {
        return {};
    }
    Q2 slope;
    if (left.x == right.x) {
        require(left.y != Q2(0),
                "contact checker extension tangent denominator");
        slope = (Q2(3) * left.x * left.x - Q2(3)) /
                (Q2(2) * left.y);
    } else {
        slope = (right.y - left.y) / (right.x - left.x);
    }
    Q2 x = slope * slope - left.x - right.x;
    return {x, slope * (left.x - x) - left.y, false};
}

struct QMapImage {
    QE point;
    bool local = false;
    std::array<int, 4> orders{};
};

QMapImage qmap_image(const SeparateMap& map, const Q2& x0, const Q2& y0) {
    require(qeval(map.curve, x0, y0) == Q2(0),
            "contact checker extension quartic incidence");
    Q2 av = qeval(map.a, x0, y0), bv = qeval(map.b, x0, y0);
    Q2 vv = qeval(map.v, x0, y0), mv = qeval(map.m, x0, y0);
    QMapImage out;
    if (bv != Q2(0) && mv != Q2(0)) {
        out.point = {av / bv, vv / mv, false};
        return out;
    }
    out.local = true;
    auto fx = derivative(map.curve, 0), fy = derivative(map.curve, 1);
    bool free_x = qeval(fy, x0, y0) != Q2(0);
    require(qeval(free_x ? fy : fx, x0, y0) != Q2(0),
            "contact checker extension smooth local chart");
    QSeries x{}, y{};
    x[0] = x0;
    y[0] = y0;
    (free_x ? x : y)[1] = Q2(1);
    for (size_t n = 1; n < qprecision; n *= 2) {
        auto error = qseries_eval(map.curve, x, y);
        auto derivative_value =
            qseries_eval(free_x ? fy : fx, x, y);
        auto correction = qdivide(error, derivative_value);
        if (free_x) {
            y = qadd(y, correction, -1);
        } else {
            x = qadd(x, correction, -1);
        }
    }
    for (const auto& coefficient_value : qseries_eval(map.curve, x, y)) {
        require(coefficient_value == Q2(0),
                "contact checker extension exact local lift");
    }
    auto aa = qseries_eval(map.a, x, y);
    auto bb = qseries_eval(map.b, x, y);
    auto vy = qseries_eval(map.v, x, y);
    auto mm = qseries_eval(map.m, x, y);
    out.orders = {qorder(aa), qorder(bb), qorder(vy), qorder(mm)};
    int ox = out.orders[0] - out.orders[1];
    int oy = out.orders[2] - out.orders[3];
    if (ox < 0 || oy < 0) {
        require(ox < 0 && oy < 0 && 3 * ox == 2 * oy,
                "contact checker extension infinity valuations");
        return out;
    }
    out.point = {ox ? Q2(0)
                    : aa[size_t(out.orders[0])] / bb[size_t(out.orders[1])],
                 oy ? Q2(0)
                    : vy[size_t(out.orders[2])] / mm[size_t(out.orders[3])],
                 false};
    return out;
}

Affine quadratic_trace(const SeparateMap& map, const Place& place) {
    require(place.u.size() == 3 && place.v.size() <= 2,
            "contact checker quadratic trace shape");
    Q2::qb = place.u[0];
    Q2::qa = place.u[1];
    Q2 x(0, 1), y(coefficient(place.v, 0), coefficient(place.v, 1));
    auto first = qmap_image(map, x, y);
    auto second = qmap_image(map, x.conjugate(), y.conjugate());
    QE expected = first.point.zero
                      ? QE{}
                      : QE{first.point.x.conjugate(),
                           first.point.y.conjugate(), false};
    require(second.point.zero == expected.zero &&
                (second.point.zero ||
                 (second.point.x == expected.x && second.point.y == expected.y)),
            "contact checker extension Frobenius map");
    require(first.local == second.local && first.orders == second.orders,
            "contact checker extension chart agreement");
    auto trace = qeadd(first.point, second.point);
    if (trace.zero) {
        return {};
    }
    require(trace.x.d == 0 && trace.y.d == 0,
            "contact checker quadratic trace descent");
    return {false, trace.x.c, trace.y.c};
}

void self_test() {
    field_prime = 101;
    Terms terms;
    terms[{4, 0, 0}] = 1;
    terms[{0, 4, 0}] = 1;
    terms[{0, 0, 4}] = 1;
    std::array<Place, 4> places{{
        {{1, 1, 1}, {100, 100}, "1,1,1|100,100"},
        {{1, 4, 1}, {17, 84}, "1,4,1|17,84"},
        {{1, 4, 1}, {32, 69}, "1,4,1|32,69"},
        {{1, 4, 1}, {69, 32}, "1,4,1|69,32"},
    }};
    for (const auto& place : places) {
        require(curve_value(terms, place).empty(),
                "cubic checker toy place incidence");
    }
    auto contact = contact_rows(terms, places[0]);
    auto second = contact_rows(terms, places[1]);
    contact.insert(contact.end(), second.begin(), second.end());
    std::vector<Row> control;
    for (const auto& place : places) {
        auto rows = incidence_rows(place);
        control.insert(control.end(), rows.begin(), rows.end());
    }
    auto contact_pencil = pencil_basis(contact);
    auto control_pencil = pencil_basis(control);
    Row smooth(10);
    smooth[0] = smooth[6] = smooth[9] = 1;
    require(!cubic_singular(smooth), "cubic checker smooth control");
    Row singular(10);
    singular[6] = 1;
    require(cubic_singular(singular), "cubic checker singular control");
    std::array<Poly, 4> resultant_cubic{
        Poly{0, 0, 0, -1}, Poly{}, Poly{}, Poly{1}};
    std::array<Poly, 3> resultant_quadratic{Poly{-1}, Poly{}, Poly{1}};
    require(cubic_quadratic_resultant(resultant_cubic,
                                      resultant_quadratic) ==
                Poly({100, 0, 0, 0, 0, 0, 1}),
            "cubic checker resultant fixture");
    size_t proper = 0;
    for (int lambda = 0; lambda < 101; ++lambda) {
        auto cubic = cubic_member(contact_pencil, lambda, false);
        proper += cubic[9] != 0;
    }
    auto control_member = cubic_member(control_pencil, 7, false);
    for (const auto& place : places) {
        require(cubic_value(control_member, place).empty(),
                "cubic checker control member incidence");
    }
    require(proper > 0, "cubic checker toy proper pencil member");
    require(factor_pattern(Poly{4, 0, -5, 0, 1}) == "1+1+1+1",
            "contact checker toy factor pattern");
    Q2::qa = 0;
    Q2::qb = 1;
    Q2 extension_generator(0, 1), extension_value(7, 11);
    require(extension_generator * extension_generator == Q2(-1) &&
                extension_value * extension_value.inverse() == Q2(1),
            "contact checker pair-field fixture");
    auto changed = places[0];
    changed.v = add(changed.v, Poly{1});
    must_reject([&] {
        require(curve_value(terms, changed).empty(),
                "contact checker changed place incidence");
    });
    std::cout
        << "{\"scope\":\"cubic-bicontact-checker-nonscientific-controls\","
           "\"contact_rank_eight\":true,\"control_rank_eight\":true,"
           "\"proper_member\":true,"
           "\"factor_fixture\":true,\"resultant_fixture\":true,"
           "\"singular_fixture\":true,\"pair_field_rows\":true,"
           "\"mutation_rejected\":true,\"scientific_sources_read\":0,"
           "\"signed_independent_verdict\":false}\n";
}

}  // namespace cubic_check

int main(int argc, char** argv) {
    try {
        using namespace cubic_check;
        if (argc == 2 && std::string(argv[1]) == "--self-test") {
            self_test();
            return 0;
        }
        require(argc == 6,
                "usage: contact_checker model.json backmap.json accepted.json "
                "census.json producer.json");
        auto model = read_json(argv[1]);
        auto backmap = read_json(argv[2]);
        auto accepted = read_json(argv[3]);
        auto census = read_json(argv[4]);
        auto claimed = read_json(argv[5]);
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
        require(claimed.at("raw_per_arm").integer() == 4096 &&
                    claimed.at("baseline_rows").integer() == 428 &&
                    claimed.at("baseline_columns").integer() == 9977,
                "contact checker producer dimensions");
        auto terms = read_terms(model);
        std::vector<Place> places;
        std::vector<Affine> place_sources;
        for (const auto& value : census.at("degree2").arr) {
            auto place = read_place(value);
            require(curve_value(terms, place).empty(),
                    "contact checker census place incidence");
            require(rank(contact_rows(terms, place)) == 4,
                    "cubic checker single-place contact rank");
            int fiber_index = value.at("fiber_index").integer();
            require(fiber_index >= 0 && fiber_index < 225,
                    "contact checker census fiber index");
            place_sources.push_back(read_point(
                census.at("fibers").arr[size_t(fiber_index)].at("source")));
            places.push_back(std::move(place));
        }
        require(places.size() >= 4,
                "cubic checker requires four quadratic places");

        SeparateMap map(model, backmap);
        OpenSSLGroup ec;
        size_t old_map_checks = 0, old_local_checks = 0, old_infinity_checks = 0;
        const auto& old_points = accepted.at("pool").at("points").arr;
        require(old_points.size() == accepted.at("images").arr.size(),
                "contact checker retained image count");
        for (size_t i = 0; i < old_points.size(); ++i) {
            mpz_class x(old_points[i].at("x").scalar);
            mpz_class y(old_points[i].at("y").scalar);
            auto actual = map.image(x, y);
            auto saved = read_point(accepted.at("images").arr[i].at("point"));
            require(same(actual, saved),
                    "contact checker retained map image");
            old_local_checks += evaluate(map.b, x, y) == 0 ||
                                evaluate(map.m, x, y) == 0;
            old_infinity_checks += saved.infinity;
            auto point = ec.point(saved), multiple = ec.empty();
            ec.add(multiple, point, order_r);
            require(ec.zero(multiple),
                    "contact checker retained image subgroup");
            ++old_map_checks;
        }
        require(old_local_checks ==
                    size_t(accepted.at("local_map_points").integer()) &&
                    old_infinity_checks ==
                        size_t(accepted.at("infinity_images").integer()),
                "contact checker retained exceptional counts");
        const auto& companions =
            accepted.at("public_composition_companions").arr;
        require(companions.size() == 4,
                "contact checker public composition companions");
        for (const auto& companion : companions) {
            ec.composition(ec.point(read_point(companion.at("point"))),
                           ec.point(read_point(companion.at("norm"))));
        }
        std::vector<Affine> columns;
        std::map<std::pair<mpz_class, mpz_class>, int> column_index;
        auto append_column = [&](const Json& value) {
            auto point = read_point(value);
            require(!point.infinity && point.y <= modulus_p - point.y,
                    "contact checker canonical column");
            require(column_index
                        .emplace(std::make_pair(point.x, point.y),
                                 int(columns.size()))
                        .second,
                    "contact checker distinct column");
            columns.push_back(point);
        };
        for (const auto& value : accepted.at("projected_base").arr) {
            append_column(value);
        }
        for (const auto& value : claimed.at("new_columns").arr) {
            append_column(value);
        }
        require(columns.size() ==
                    size_t(claimed.at("total_columns").integer()),
                "contact checker total columns");
        auto label = [&](Affine point) -> std::array<int, 2> {
            if (point.infinity) {
                return {-1, 0};
            }
            int sign = 1;
            if (modulus_p - point.y < point.y) {
                point.y = modulus_p - point.y;
                sign = -1;
            }
            auto found = column_index.find({point.x, point.y});
            require(found != column_index.end(),
                    "contact checker missing target column");
            return {found->second, sign};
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
        require(reference.size() == 4,
                "contact checker reference hyperplane support");

        size_t geometry_checks = 0, rational_map_checks = 0;
        size_t quadratic_map_checks = 0, openssl_rows = 0;
        std::vector<Sparse> pooled;
        for (const auto& value : accepted.at("rows").arr) {
            pooled.push_back(read_sparse(value, int(columns.size())));
        }
        require(claimed.at("arms").arr.size() == 2,
                "contact checker paired arms");
        for (size_t arm_index = 0; arm_index < 2; ++arm_index) {
            bool contact = arm_index == 0;
            const auto& arm = claimed.at("arms").arr[arm_index];
            require(arm.at("name").scalar ==
                        (contact ? "cubic-bicontact" : "four-place-control"),
                    "contact checker arm order");
            const auto& records = arm.at("relations").arr;
            require(records.size() == size_t(arm.at("admitted").integer()) &&
                        arm.at("km_checks").integer() == int(records.size()) &&
                        arm.at("p192_checks").integer() == int(records.size()),
                    "contact checker producer outcome bindings");
            std::vector<std::array<Row, 2>> pencils(places.size());
            std::vector<bool> valid_pencil(places.size());
            for (size_t i = 0; i < places.size(); ++i) {
                try {
                    std::vector<Row> constraints;
                    size_t fixed_count = contact ? 2 : 4;
                    for (size_t offset = 0; offset < fixed_count; ++offset) {
                        const auto& place =
                            places[(i + offset) % places.size()];
                        auto next = contact ? contact_rows(terms, place)
                                            : incidence_rows(place);
                        constraints.insert(constraints.end(), next.begin(),
                                           next.end());
                    }
                    pencils[i] = pencil_basis(constraints);
                    valid_pencil[i] = true;
                } catch (const std::exception&) {
                    valid_pencil[i] = false;
                }
            }
            require(arm.at("raw").integer() == 4096,
                    "cubic checker frozen raw count");
            size_t y_chart = 0, singular = 0, elimination_failures = 0;
            size_t nonproper_intersections = 0;
            size_t wrong_contact_multiplicities = 0;
            size_t y_recovery_failures = 0;
            size_t nonsquarefree_residuals = 0;
            size_t incidence_failures = 0;
            size_t other_elimination_failures = 0;
            size_t rank_drop = 0, duplicate_parameters = 0;
            size_t rejected_patterns = 0;
            std::vector<std::set<mpz_class>> parameters(places.size());
            std::map<std::string, size_t> pattern_counts;
            std::vector<size_t> expected_admitted;
            for (size_t ordinal = 0; ordinal < 4096; ++ordinal) {
                size_t pencil = ordinal % places.size();
                size_t local = ordinal / places.size();
                if (!valid_pencil[pencil]) {
                    ++rank_drop;
                    continue;
                }
                size_t fixed_count = contact ? 2 : 4;
                std::string pencil_key =
                    contact ? "cubic-bicontact" : "four-place-control";
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    pencil_key += "||" +
                                  places[(pencil + offset) % places.size()].key;
                }
                bool infinity_member = local == 0;
                auto lambda =
                    infinity_member
                        ? mpz_class(0)
                        : hash_lambda("p192-quartic-cubic-bicontact-v1",
                                      pencil_key, local);
                if (!infinity_member &&
                    !parameters[pencil].insert(lambda).second) {
                    ++duplicate_parameters;
                    continue;
                }
                auto cubic = cubic_member(pencils[pencil], lambda,
                                          infinity_member);
                if (cubic[9] == 0) {
                    ++y_chart;
                    continue;
                }
                if (cubic_singular(cubic)) {
                    ++singular;
                    continue;
                }
                Poly known{1};
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    const auto& factor =
                        places[(pencil + offset) % places.size()].u;
                    known = multiply(
                        known, contact ? multiply(factor, factor) : factor);
                }
                std::string pattern;
                try {
                    pattern = factor_pattern(
                        intersection(terms, cubic, known).u);
                } catch (const std::exception& error) {
                    ++elimination_failures;
                    std::string message = error.what();
                    if (message.find("degree twelve") != std::string::npos) {
                        ++nonproper_intersections;
                    } else if (message.find("exact known factor") !=
                                   std::string::npos ||
                               message.find("residual quartic") !=
                                   std::string::npos) {
                        ++wrong_contact_multiplicities;
                    } else if (message.find("residual y unit") !=
                               std::string::npos) {
                        ++y_recovery_failures;
                    } else if (message.find("squarefree") !=
                               std::string::npos) {
                        ++nonsquarefree_residuals;
                    } else if (message.find("incidence") != std::string::npos ||
                               message.find("support product") !=
                                   std::string::npos) {
                        ++incidence_failures;
                    } else {
                        ++other_elimination_failures;
                    }
                    continue;
                }
                ++pattern_counts[pattern];
                if (pattern != "1+1+1+1" && pattern != "1+1+2" &&
                    pattern != "2+2") {
                    ++rejected_patterns;
                    continue;
                }
                expected_admitted.push_back(ordinal);
            }
            std::map<std::string, size_t> claimed_patterns;
            for (const auto& value : arm.at("patterns").arr) {
                require(claimed_patterns
                            .emplace(value.at("pattern").scalar,
                                     size_t(value.at("count").integer()))
                            .second,
                        "contact checker unique pattern claim");
            }
            require(rank_drop == size_t(arm.at("rank_drop").integer()) &&
                        duplicate_parameters ==
                            size_t(arm.at("duplicate_parameters").integer()) &&
                        y_chart ==
                            size_t(arm.at("y_chart_rejections").integer()) &&
                        singular == size_t(arm.at("singular").integer()) &&
                        elimination_failures ==
                            size_t(arm.at("elimination_failures").integer()) &&
                        nonproper_intersections ==
                            size_t(arm.at("nonproper_intersections").integer()) &&
                        wrong_contact_multiplicities ==
                            size_t(arm.at("wrong_contact_multiplicities").integer()) &&
                        y_recovery_failures ==
                            size_t(arm.at("y_recovery_failures").integer()) &&
                        nonsquarefree_residuals ==
                            size_t(arm.at("nonsquarefree_residuals").integer()) &&
                        incidence_failures ==
                            size_t(arm.at("incidence_failures").integer()) &&
                        other_elimination_failures ==
                            size_t(arm.at("other_elimination_failures").integer()) &&
                        elimination_failures ==
                            nonproper_intersections +
                                wrong_contact_multiplicities +
                                y_recovery_failures +
                                nonsquarefree_residuals + incidence_failures +
                                other_elimination_failures &&
                        rejected_patterns ==
                            size_t(arm.at("rejected_patterns").integer()) &&
                        pattern_counts == claimed_patterns &&
                        expected_admitted.size() == records.size(),
                    "contact checker complete candidate census");
            std::map<std::string, int> place_index;
            std::vector<Sparse> place_rows, target_rows, differences,
                target_differences;
            std::map<size_t, size_t> first_relation;
            size_t previous_ordinal = 0;
            bool first_record = true;
            std::vector<size_t> frequencies;
            for (size_t record_index = 0; record_index < records.size();
                 ++record_index) {
                const auto& record = records[record_index];
                size_t ordinal = size_t(record.at("ordinal").integer());
                require(ordinal < 4096 &&
                            (first_record || ordinal > previous_ordinal),
                        "contact checker admitted ordinal order");
                require(ordinal == expected_admitted[record_index],
                        "contact checker admitted ordinal completeness");
                first_record = false;
                previous_ordinal = ordinal;
                size_t pencil = ordinal % places.size();
                size_t local = ordinal / places.size();
                require(record.at("pencil").integer() == int(pencil),
                        "contact checker pencil ordinal");
                const auto& anchor_values = record.at("anchors").arr;
                size_t fixed_count = contact ? 2 : 4;
                require(anchor_values.size() == fixed_count,
                        "cubic checker anchor count");
                std::string pencil_key =
                    contact ? "cubic-bicontact" : "four-place-control";
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    size_t expected = (pencil + offset) % places.size();
                    require(anchor_values[offset].integer() == int(expected),
                            "cubic checker anchor schedule");
                    pencil_key += "||" + places[expected].key;
                }
                bool infinity_member = local == 0;
                mpz_class lambda =
                    infinity_member
                        ? mpz_class(0)
                        : hash_lambda("p192-quartic-cubic-bicontact-v1",
                                      pencil_key, local);
                Row cubic = cubic_member(pencils[pencil], lambda,
                                         infinity_member);
                require(cubic == read_cubic(record.at("cubic")),
                        "cubic checker member bytes");
                Poly known{1};
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    const auto& factor =
                        places[(pencil + offset) % places.size()].u;
                    known = multiply(
                        known, contact ? multiply(factor, factor) : factor);
                }
                auto actual = intersection(terms, cubic, known);
                require(actual.resultant == read_poly(record.at("resultant")) &&
                            actual.u == read_poly(record.at("residual_u")) &&
                            actual.v == read_poly(record.at("residual_v")),
                        "contact checker complete intersection bytes");
                Poly factor_product{1};
                Sparse expected_place_row, expected_target_row;
                auto add_target = [&](const Affine& point,
                                      int coefficient_value) {
                    auto projected = label(point);
                    if (projected[0] >= 0) {
                        expected_target_row[projected[0]] +=
                            coefficient_value * projected[1];
                    }
                };
                for (size_t offset = 0; offset < fixed_count; ++offset) {
                    add_target(place_sources[(pencil + offset) % places.size()],
                               contact ? 4 : 2);
                }
                for (int index : reference) {
                    auto projected = old_projection[size_t(index)];
                    if (projected[0] >= 0) {
                        expected_target_row[projected[0]] -=
                            3 * projected[1];
                    }
                }
                std::string pattern;
                for (const auto& factor_value : record.at("factors").arr) {
                    Place factor{read_poly(factor_value.at("u")),
                                 read_poly(factor_value.at("v")),
                                 factor_value.at("key").scalar};
                    require(factor.key == text(factor.u) + "|" + text(factor.v),
                            "contact checker residual place key");
                    check_factor_irreducible(factor.u);
                    require(curve_value(terms, factor).empty() &&
                                cubic_value(cubic, factor).empty(),
                            "contact checker factor incidences");
                    if (!pattern.empty()) {
                        pattern += '+';
                    }
                    pattern += std::to_string(factor.u.size() - 1);
                    factor_product = multiply(factor_product, factor.u);
                    auto [at, created] = place_index.emplace(
                        factor.key, int(place_index.size()));
                    if (created) {
                        frequencies.push_back(0);
                    }
                    ++frequencies[size_t(at->second)];
                    expected_place_row[at->second] += 1;
                    Affine trace = read_point(factor_value.at("trace"));
                    if (factor.u.size() == 2) {
                        mpz_class x = mod(-factor.u[0]);
                        mpz_class y = 0;
                        for (auto iterator = factor.v.rbegin();
                             iterator != factor.v.rend(); ++iterator) {
                            y = mod(y * x + *iterator);
                        }
                        require(same(map.image(x, y), trace),
                                "contact checker rational residual map");
                        ++rational_map_checks;
                    } else {
                        require(same(quadratic_trace(map, factor), trace),
                                "contact checker quadratic residual trace");
                        ++quadratic_map_checks;
                    }
                    auto trace_point = ec.point(trace);
                    auto subgroup = ec.empty();
                    ec.add(subgroup, trace_point, order_r);
                    require(ec.zero(subgroup),
                            "contact checker residual trace subgroup");
                    add_target(trace, 1);
                }
                require(factor_product == actual.u &&
                            pattern == record.at("pattern").scalar,
                        "contact checker residual factor product and pattern");
                sparse_clean(expected_place_row);
                sparse_clean(expected_target_row);
                auto saved_place =
                    read_sparse(record.at("place_row"), int(place_index.size()));
                auto saved_target =
                    read_sparse(record.at("target_row"), int(columns.size()));
                require(expected_place_row == saved_place &&
                            expected_target_row == saved_target,
                        "contact checker sparse row bytes");
                auto sum = ec.empty();
                for (const auto& [column, coefficient_value] : saved_target) {
                    ec.add(sum, ec.point(columns[size_t(column)]),
                           coefficient_value);
                }
                require(ec.zero(sum), "contact checker OpenSSL relation sum");
                ++openssl_rows;
                ++geometry_checks;
                auto [reference_at, inserted] =
                    first_relation.emplace(pencil, target_rows.size());
                if (!inserted) {
                    Sparse difference = saved_place;
                    sparse_add(difference, place_rows[reference_at->second], -1);
                    differences.push_back(std::move(difference));
                    Sparse target_difference = saved_target;
                    sparse_add(target_difference,
                               target_rows[reference_at->second], -1);
                    auto difference_sum = ec.empty();
                    for (const auto& [column, coefficient_value] :
                         target_difference) {
                        ec.add(difference_sum,
                               ec.point(columns[size_t(column)]),
                               coefficient_value);
                    }
                    require(ec.zero(difference_sum),
                            "contact checker target difference sum");
                    target_differences.push_back(std::move(target_difference));
                }
                place_rows.push_back(std::move(saved_place));
                target_rows.push_back(std::move(saved_target));
            }
            size_t private_places = 0, repeated_places = 0;
            for (size_t frequency : frequencies) {
                private_places += frequency == 1;
                repeated_places += frequency > 1;
            }
            auto place_elimination = eliminate(place_rows);
            auto target_elimination = eliminate(target_rows);
            auto difference_elimination = eliminate(differences);
            auto target_difference_elimination = eliminate(target_differences);
            auto core = two_core(place_rows, place_index.size());
            std::vector<Sparse> combined;
            for (const auto& value : accepted.at("rows").arr) {
                combined.push_back(read_sparse(value, int(columns.size())));
            }
            combined.insert(combined.end(), target_rows.begin(), target_rows.end());
            auto combined_elimination = eliminate(combined);
            require(place_index.size() ==
                        size_t(arm.at("distinct_places").integer()) &&
                        private_places ==
                            size_t(arm.at("private_places").integer()) &&
                        repeated_places ==
                            size_t(arm.at("repeated_places").integer()) &&
                        place_elimination.rank == arm.at("place_rank").integer() &&
                        place_elimination.dependencies.size() ==
                            size_t(arm.at("place_nullity").integer()) &&
                        target_elimination.rank ==
                            arm.at("target_rank").integer() &&
                        target_elimination.dependencies.size() ==
                            size_t(arm.at("target_nullity").integer()) &&
                        differences.size() ==
                            size_t(arm.at("difference_rows").integer()) &&
                        difference_elimination.rank ==
                            arm.at("difference_rank").integer() &&
                        difference_elimination.dependencies.size() ==
                            size_t(arm.at("difference_nullity").integer()) &&
                        target_difference_elimination.rank ==
                            arm.at("target_difference_rank").integer() &&
                        target_difference_elimination.dependencies.size() ==
                            size_t(arm.at("target_difference_nullity").integer()) &&
                        combined_elimination.rank ==
                            arm.at("combined_rank").integer() &&
                        combined_elimination.dependencies.size() ==
                            size_t(arm.at("combined_nullity").integer()) &&
                        core.vertices ==
                            size_t(arm.at("core_vertices").integer()) &&
                        core.edges == size_t(arm.at("core_edges").integer()) &&
                        core.rounds == size_t(arm.at("peel_rounds").integer()),
                    "contact checker aggregate ranks and core");
            pooled.insert(pooled.end(), target_rows.begin(), target_rows.end());
        }
        auto pooled_elimination = eliminate(pooled);
        require(pooled.size() == size_t(claimed.at("pooled_rows").integer()) &&
                    pooled_elimination.rank ==
                        claimed.at("pooled_rank").integer() &&
                    pooled_elimination.dependencies.size() ==
                        size_t(claimed.at("pooled_nullity").integer()),
                "contact checker pooled elimination");
        int controls = 0;
        must_reject([&] {
            auto changed = read_cubic(claimed.at("arms").arr[0]
                                          .at("relations")
                                          .arr[0]
                                          .at("cubic"));
            changed[0] = mod(changed[0] + 1);
            require(changed == read_cubic(claimed.at("arms").arr[0]
                                              .at("relations")
                                              .arr[0]
                                              .at("cubic")),
                    "cubic checker changed section");
        });
        ++controls;
        std::cout
            << "{\"standing\":\"producer-unverified independent "
               "geometry/pair-field/OpenSSL replay\",\"geometry_checks\":"
            << geometry_checks << ",\"rational_map_checks\":"
            << rational_map_checks << ",\"quadratic_map_checks\":"
            << quadratic_map_checks << ",\"openssl_relation_checks\":"
            << openssl_rows << ",\"pooled_rank\":"
            << pooled_elimination.rank << ",\"corruption_controls\":"
            << controls << ",\"retained_map_checks\":" << old_map_checks
            << ",\"retained_local_checks\":" << old_local_checks
            << ",\"retained_infinity_checks\":" << old_infinity_checks
            << ",\"public_BF_equals_6_checks\":" << companions.size()
            << ",\"signed_independent_verdict\":false}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "REJECT " << error.what() << '\n';
        return 1;
    }
}
