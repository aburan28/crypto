#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

constexpr int prime = 101;
constexpr int nonsquare = 2;

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

int reduce(long long value) {
    value %= prime;
    if (value < 0) {
        value += prime;
    }
    return static_cast<int>(value);
}

int power(int value, int exponent) {
    int out = 1;
    while (exponent > 0) {
        if ((exponent & 1) != 0) {
            out = reduce(static_cast<long long>(out) * value);
        }
        value = reduce(static_cast<long long>(value) * value);
        exponent >>= 1;
    }
    return out;
}

struct F2 {
    int a = 0;
    int b = 0;

    F2() = default;
    explicit F2(int constant) : a(reduce(constant)) {}
    F2(int constant, int radical) : a(reduce(constant)), b(reduce(radical)) {}

    F2 conjugate() const { return F2(a, -b); }
    bool rational() const { return b == 0; }
};

bool operator==(const F2& left, const F2& right) {
    return left.a == right.a && left.b == right.b;
}

bool operator!=(const F2& left, const F2& right) { return !(left == right); }

F2 operator+(const F2& left, const F2& right) {
    return F2(left.a + right.a, left.b + right.b);
}

F2 operator-(const F2& left, const F2& right) {
    return F2(left.a - right.a, left.b - right.b);
}

F2 operator-(const F2& value) { return F2(-value.a, -value.b); }

F2 operator*(const F2& left, const F2& right) {
    return F2(left.a * right.a + nonsquare * left.b * right.b,
              left.a * right.b + left.b * right.a);
}

F2 operator*(int scalar, const F2& value) {
    return F2(scalar * value.a, scalar * value.b);
}

F2 fp2_power(F2 value, int exponent) {
    F2 out(1);
    while (exponent > 0) {
        if ((exponent & 1) != 0) {
            out = out * value;
        }
        value = value * value;
        exponent >>= 1;
    }
    return out;
}

using Key = std::tuple<int, int, int, int>;

Key key(const F2& x, const F2& y) { return {x.a, x.b, y.a, y.b}; }

struct Place {
    F2 x;
    F2 y;
};

F2 fermat(const F2& x, const F2& y) {
    return fp2_power(x, 4) + fp2_power(y, 4) + F2(1);
}

std::vector<Place> degree_two_places() {
    std::map<std::pair<int, int>, std::vector<F2>> fourth_roots;
    for (int a = 0; a < prime; ++a) {
        for (int b = 0; b < prime; ++b) {
            F2 y(a, b);
            auto value = fp2_power(y, 4);
            fourth_roots[{value.a, value.b}].push_back(y);
        }
    }
    std::set<Key> seen;
    std::vector<Place> out;
    for (int a = 0; a < prime; ++a) {
        for (int b = 0; b < prime; ++b) {
            F2 x(a, b);
            F2 target = -F2(1) - fp2_power(x, 4);
            auto found = fourth_roots.find({target.a, target.b});
            if (found == fourth_roots.end()) {
                continue;
            }
            for (const auto& y : found->second) {
                if (x.rational() && y.rational()) {
                    continue;
                }
                Key direct = key(x, y);
                Key conjugate = key(x.conjugate(), y.conjugate());
                Key canonical = std::min(direct, conjugate);
                if (seen.insert(canonical).second) {
                    Place place{direct <= conjugate ? x : x.conjugate(),
                                direct <= conjugate ? y : y.conjugate()};
                    require(fermat(place.x, place.y) == F2(0),
                            "degree-two Fermat incidence");
                    require(key(place.x, place.y) !=
                                key(place.x.conjugate(), place.y.conjugate()),
                            "nonrational Frobenius orbit");
                    out.push_back(place);
                }
            }
        }
    }
    std::sort(out.begin(), out.end(), [](const Place& left, const Place& right) {
        return key(left.x, left.y) < key(right.x, right.y);
    });
    return out;
}

constexpr std::array<std::pair<int, int>, 10> monomials{{
    {0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1},
    {0, 2}, {3, 0}, {2, 1}, {1, 2}, {0, 3},
}};

F2 monomial(const Place& place, int x_degree, int y_degree) {
    return fp2_power(place.x, x_degree) * fp2_power(place.y, y_degree);
}

struct Term {
    int coefficient;
    int x_degree;
    int y_degree;
};

std::vector<Term> tangent_derivative(int x_degree, int y_degree) {
    std::vector<Term> out;
    if (x_degree > 0) {
        out.push_back({4 * x_degree, x_degree - 1, y_degree + 3});
    }
    if (y_degree > 0) {
        out.push_back({-4 * y_degree, x_degree + 3, y_degree - 1});
    }
    return out;
}

std::vector<Term> second_tangent_derivative(int x_degree, int y_degree) {
    std::vector<Term> out;
    for (const auto& term : tangent_derivative(x_degree, y_degree)) {
        for (const auto& next :
             tangent_derivative(term.x_degree, term.y_degree)) {
            out.push_back({reduce(term.coefficient * next.coefficient),
                           next.x_degree, next.y_degree});
        }
    }
    return out;
}

F2 evaluate_terms(const Place& place, const std::vector<Term>& terms) {
    F2 out;
    for (const auto& term : terms) {
        out = out + term.coefficient *
                        monomial(place, term.x_degree, term.y_degree);
    }
    return out;
}

using Vector = std::vector<int>;
using Matrix = std::vector<Vector>;

void append_fp2_row(Matrix& rows, const std::array<F2, 10>& values) {
    Vector constant, radical;
    for (const auto& value : values) {
        constant.push_back(value.a);
        radical.push_back(value.b);
    }
    rows.push_back(std::move(constant));
    rows.push_back(std::move(radical));
}

std::array<F2, 10> values(const Place& place) {
    std::array<F2, 10> out;
    for (size_t i = 0; i < monomials.size(); ++i) {
        out[i] = monomial(place, monomials[i].first, monomials[i].second);
    }
    return out;
}

std::array<F2, 10> tangent_values(const Place& place, bool second) {
    std::array<F2, 10> out;
    for (size_t i = 0; i < monomials.size(); ++i) {
        const auto [x_degree, y_degree] = monomials[i];
        out[i] = evaluate_terms(
            place, second ? second_tangent_derivative(x_degree, y_degree)
                          : tangent_derivative(x_degree, y_degree));
    }
    return out;
}

Matrix contact_constraints(const Place& first, const Place& second) {
    Matrix out;
    for (const Place* place : {&first, &second}) {
        append_fp2_row(out, values(*place));
        append_fp2_row(out, tangent_values(*place, false));
    }
    return out;
}

Matrix incidence_constraints(const std::array<Place, 4>& places) {
    Matrix out;
    for (const auto& place : places) {
        append_fp2_row(out, values(place));
    }
    return out;
}

struct Reduction {
    Matrix rows;
    std::vector<int> pivots;
};

Reduction reduce_matrix(Matrix rows, int columns) {
    int next_row = 0;
    std::vector<int> pivots;
    for (int column = 0; column < columns && next_row < int(rows.size());
         ++column) {
        int pivot = next_row;
        while (pivot < int(rows.size()) && rows[size_t(pivot)][size_t(column)] == 0) {
            ++pivot;
        }
        if (pivot == int(rows.size())) {
            continue;
        }
        std::swap(rows[size_t(next_row)], rows[size_t(pivot)]);
        int inverse = power(rows[size_t(next_row)][size_t(column)], prime - 2);
        for (int j = column; j < columns; ++j) {
            rows[size_t(next_row)][size_t(j)] =
                reduce(rows[size_t(next_row)][size_t(j)] * inverse);
        }
        for (int i = 0; i < int(rows.size()); ++i) {
            if (i == next_row) {
                continue;
            }
            int scalar = rows[size_t(i)][size_t(column)];
            if (scalar == 0) {
                continue;
            }
            for (int j = column; j < columns; ++j) {
                rows[size_t(i)][size_t(j)] = reduce(
                    rows[size_t(i)][size_t(j)] -
                    scalar * rows[size_t(next_row)][size_t(j)]);
            }
        }
        pivots.push_back(column);
        ++next_row;
    }
    rows.resize(size_t(next_row));
    return {std::move(rows), std::move(pivots)};
}

int rank(const Matrix& rows) { return int(reduce_matrix(rows, 10).pivots.size()); }

std::vector<Vector> nullspace(const Matrix& rows) {
    auto reduced = reduce_matrix(rows, 10);
    std::set<int> pivots(reduced.pivots.begin(), reduced.pivots.end());
    std::vector<Vector> out;
    for (int free_column = 0; free_column < 10; ++free_column) {
        if (pivots.count(free_column) != 0) {
            continue;
        }
        Vector vector(10);
        vector[size_t(free_column)] = 1;
        for (size_t row = 0; row < reduced.pivots.size(); ++row) {
            vector[size_t(reduced.pivots[row])] =
                reduce(-reduced.rows[row][size_t(free_column)]);
        }
        out.push_back(std::move(vector));
    }
    return out;
}

bool satisfies(const Matrix& matrix, const Vector& vector) {
    for (const auto& row : matrix) {
        int sum = 0;
        for (size_t i = 0; i < vector.size(); ++i) {
            sum = reduce(sum + row[i] * vector[i]);
        }
        if (sum != 0) {
            return false;
        }
    }
    return true;
}

F2 evaluate_linear(const std::array<F2, 10>& entries, const Vector& vector) {
    F2 out;
    for (size_t i = 0; i < entries.size(); ++i) {
        out = out + vector[i] * entries[i];
    }
    return out;
}

Vector member(const std::vector<Vector>& basis, int parameter) {
    require(basis.size() == 2, "projective pencil basis");
    Vector out(10);
    for (size_t i = 0; i < out.size(); ++i) {
        out[i] = reduce(basis[0][i] + parameter * basis[1][i]);
    }
    return out;
}

Vector select_exact_contact_member(const std::vector<Vector>& basis,
                                   const Place& first,
                                   const Place& second) {
    for (int parameter = 0; parameter < prime; ++parameter) {
        Vector candidate = member(basis, parameter);
        bool good = true;
        for (const Place* place : {&first, &second}) {
            good = good && evaluate_linear(values(*place), candidate) == F2(0) &&
                   evaluate_linear(tangent_values(*place, false), candidate) ==
                       F2(0) &&
                   evaluate_linear(tangent_values(*place, true), candidate) !=
                       F2(0);
        }
        if (good) {
            return candidate;
        }
    }
    throw std::runtime_error("no exact-order-two contact member");
}

Vector select_transverse_member(const std::vector<Vector>& basis,
                                const std::array<Place, 4>& places) {
    for (int parameter = 0; parameter < prime; ++parameter) {
        Vector candidate = member(basis, parameter);
        bool good = true;
        for (const auto& place : places) {
            good = good && evaluate_linear(values(place), candidate) == F2(0) &&
                   evaluate_linear(tangent_values(place, false), candidate) !=
                       F2(0);
        }
        if (good) {
            return candidate;
        }
    }
    throw std::runtime_error("no transverse four-place member");
}

void self_test() {
    require(power(nonsquare, (prime - 1) / 2) == prime - 1,
            "quadratic extension nonsquare");
    require(reduce(4) != 0,
            "Fermat quartic partials have no common projective zero");
    auto places = degree_two_places();
    require(places.size() >= 4, "at least four degree-two Fermat places");

    size_t selected = places.size();
    Matrix contact, control;
    std::array<Place, 4> quartet;
    for (size_t start = 0; start + 3 < places.size(); ++start) {
        Matrix candidate_contact =
            contact_constraints(places[start], places[start + 1]);
        std::array<Place, 4> candidate_quartet{
            places[start], places[start + 1], places[start + 2],
            places[start + 3]};
        Matrix candidate_control = incidence_constraints(candidate_quartet);
        if (rank(candidate_contact) == 8 && rank(candidate_control) == 8) {
            selected = start;
            contact = std::move(candidate_contact);
            control = std::move(candidate_control);
            quartet = std::move(candidate_quartet);
            break;
        }
    }
    require(selected < places.size(), "rank-eight matched cubic pencils");
    auto contact_kernel = nullspace(contact);
    auto control_kernel = nullspace(control);
    require(contact_kernel.size() == 2 && control_kernel.size() == 2,
            "two-dimensional cubic kernels");
    Vector contact_member = select_exact_contact_member(
        contact_kernel, places[selected], places[selected + 1]);
    Vector control_member = select_transverse_member(control_kernel, quartet);
    require(satisfies(contact, contact_member) &&
                satisfies(control, control_member),
            "selected cubic members satisfy frozen constraints");

    Vector changed_contact = contact_member;
    Vector changed_control = control_member;
    changed_contact[0] = reduce(changed_contact[0] + 1);
    changed_control[0] = reduce(changed_control[0] + 1);
    require(!satisfies(contact, changed_contact) &&
                !satisfies(control, changed_control),
            "coefficient mutations rejected");

    std::cout
        << "{\"scope\":\"p192-cubic-bicontact-nonscientific-control\""
        << ",\"field\":" << prime
        << ",\"smooth_fermat_quartic\":true"
        << ",\"degree2_places\":" << places.size()
        << ",\"selected_start\":" << selected
        << ",\"contact_constraint_rank\":8"
        << ",\"contact_kernel_dimension\":2"
        << ",\"contact_exact_geometric_points\":4"
        << ",\"contact_fixed_geometric_degree\":8"
        << ",\"contact_residual_degree\":4"
        << ",\"control_constraint_rank\":8"
        << ",\"control_kernel_dimension\":2"
        << ",\"control_transverse_geometric_points\":8"
        << ",\"control_fixed_geometric_degree\":8"
        << ",\"control_residual_degree\":4"
        << ",\"mutation_rejected\":true"
        << ",\"scientific_sources_read\":0"
        << ",\"signed_independent_verdict\":false}\n";
}

}  // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 2 && std::string(argv[1]) == "--self-test",
                "usage: cubic_bicontact_control --self-test");
        self_test();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "REJECT " << error.what() << '\n';
        return 1;
    }
}
