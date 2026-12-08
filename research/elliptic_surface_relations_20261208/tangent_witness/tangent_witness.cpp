#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Integer = std::int64_t;
using Row = std::vector<int>;
using Matrix = std::vector<Row>;
using Point = std::array<int, 2>;
using Marks = std::array<Point, 8>;
using Multiplicities = std::array<int, 9>;

struct Counts {
    Integer input_cells = 0;
    Integer fixed_updates = 0;
    Integer projection_updates = 0;
    Integer online_updates = 0;
    int cases = 0;
    int zeros = 0;
    int min_width = 0;
    int max_width = 0;
};

class Field {
public:
    explicit Field(int characteristic) : p(characteristic), inverses(p) {
        inverses[1] = 1;
        for (int n = 2; n < p; ++n) {
            inverses[n] = mod(-Integer(p / n) * inverses[p % n]);
        }
    }

    int mod(Integer value) const {
        value %= p;
        return static_cast<int>(value < 0 ? value + p : value);
    }

    int inverse(int value) const {
        if (value == 0) {
            throw std::runtime_error("zero pivot");
        }
        return inverses[value];
    }

private:
    int p;
    Row inverses;
};

struct Fixture {
    int prime;
    int degree;
    Multiplicities multiplicity;
    Marks marks;
    int expected_zero;
};

bool read_fixture(Fixture& fixture) {
    if (!(std::cin >> fixture.prime)) {
        if (std::cin.eof()) {
            return false;
        }
        throw std::runtime_error("invalid fixture prime");
    }

    std::cin >> fixture.degree;
    for (auto& m : fixture.multiplicity) {
        std::cin >> m;
    }
    for (auto& mark : fixture.marks) {
        std::cin >> mark[0] >> mark[1];
    }
    std::cin >> fixture.expected_zero;
    if (!std::cin || fixture.degree < 1 || fixture.degree > 20 ||
        (fixture.expected_zero != 0 && fixture.expected_zero != 1)) {
        throw std::runtime_error("invalid fixture row");
    }
    constexpr std::array<int, 4> fixture_primes{1021, 2039, 4093, 8191};
    if (std::find(fixture_primes.begin(), fixture_primes.end(), fixture.prime) ==
        fixture_primes.end()) {
        throw std::runtime_error("unsupported fixture prime");
    }
    for (const int m : fixture.multiplicity) {
        if (m < 0 || m > fixture.degree) {
            throw std::runtime_error("invalid multiplicity");
        }
    }
    for (const auto& mark : fixture.marks) {
        if (mark[0] < 0 || mark[0] >= fixture.prime ||
            mark[1] < 0 || mark[1] >= fixture.prime) {
            throw std::runtime_error("invalid affine point");
        }
    }
    return true;
}

Matrix nullspace(
    Matrix rows, int width, const Field& field, Integer& updates
) {
    const int height = static_cast<int>(rows.size());
    Row pivots;
    for (int col = 0; col < width && static_cast<int>(pivots.size()) < height; ++col) {
        const int pivot = static_cast<int>(pivots.size());
        int next = pivot;
        while (next < height && rows[next][col] == 0) {
            ++next;
        }
        if (next == height) {
            continue;
        }

        std::swap(rows[pivot], rows[next]);
        const int inverse = field.inverse(rows[pivot][col]);
        for (int j = col; j < width; ++j) {
            rows[pivot][j] = field.mod(Integer(rows[pivot][j]) * inverse);
        }
        for (int i = 0; i < height; ++i) {
            if (i == pivot || rows[i][col] == 0) {
                continue;
            }
            const int factor = rows[i][col];
            for (int j = col; j < width; ++j) {
                rows[i][j] = field.mod(rows[i][j] - Integer(factor) * rows[pivot][j]);
                ++updates;
            }
        }
        pivots.push_back(col);
    }

    if (static_cast<int>(pivots.size()) != height) {
        throw std::runtime_error("dependent interpolation constraints");
    }
    Matrix basis;
    for (int col = 0; col < width; ++col) {
        if (std::find(pivots.begin(), pivots.end(), col) != pivots.end()) {
            continue;
        }
        Row vector(width);
        vector[col] = 1;
        for (int i = 0; i < height; ++i) {
            vector[pivots[i]] = field.mod(-rows[i][col]);
        }
        basis.push_back(std::move(vector));
    }
    return basis;
}

std::vector<Point> monomials(int degree, int origin_multiplicity) {
    std::vector<Point> result;
    // Store exponents of X and Y. The Z exponent follows from total degree.
    // At [0:1:0], terms of local degree less than m_O must vanish.
    for (int x = 0; x <= degree; ++x) {
        for (int y = 0; y <= degree - x && y <= degree - origin_multiplicity; ++y) {
            result.push_back({x, y});
        }
    }
    return result;
}

Matrix taylor_rows(
    const Fixture& fixture, const std::vector<Point>& terms,
    int first, int last, const Field& field, Counts& counts
) {
    const int d = fixture.degree;
    Matrix binomial(d + 1, Row(d + 1));
    for (int n = 0; n <= d; ++n) {
        binomial[n][0] = 1;
        for (int k = 1; k <= n; ++k) {
            binomial[n][k] = field.mod(binomial[n - 1][k - 1] + binomial[n - 1][k]);
        }
    }

    Matrix rows;
    for (int i = first; i < last; ++i) {
        const auto [x, y] = fixture.marks[i];
        Row xp(d + 1, 1), yp(d + 1, 1);
        for (int j = 1; j <= d; ++j) {
            xp[j] = field.mod(Integer(xp[j - 1]) * x);
            yp[j] = field.mod(Integer(yp[j - 1]) * y);
        }

        const int m = fixture.multiplicity[i];
        for (int a = 0; a < m; ++a) {
            for (int b = 0; a + b < m; ++b) {
                Row row;
                for (const auto [u, v] : terms) {
                    if (u < a || v < b) {
                        row.push_back(0);
                        continue;
                    }
                    const int cx = field.mod(Integer(binomial[u][a]) * xp[u - a]);
                    const int cy = field.mod(Integer(binomial[v][b]) * yp[v - b]);
                    row.push_back(field.mod(Integer(cx) * cy));
                }
                rows.push_back(std::move(row));
            }
        }
    }
    counts.input_cells += Integer(rows.size()) * static_cast<int>(terms.size());
    return rows;
}

Row fixed_key(const Fixture& fixture) {
    Row key{fixture.prime, fixture.degree, fixture.multiplicity[8]};
    for (int i = 0; i < 6; ++i) {
        key.push_back(fixture.multiplicity[i]);
        key.push_back(fixture.marks[i][0]);
        key.push_back(fixture.marks[i][1]);
    }
    return key;
}

int dot(const Row& left, const Row& right, const Field& field, Counts& counts) {
    int value = 0;
    for (std::size_t i = 0; i < left.size(); ++i) {
        if (left[i] != 0 && right[i] != 0) {
            value = field.mod(value + Integer(left[i]) * right[i]);
            ++counts.projection_updates;
        }
    }
    return value;
}

Row equation(
    const Fixture& fixture, const std::vector<Point>& terms, const Field& field,
    bool use_cache, std::map<Row, Matrix>& cache, Counts& counts
) {
    const int width = static_cast<int>(terms.size());
    Matrix coefficients;
    if (!use_cache) {
        coefficients = nullspace(
            taylor_rows(fixture, terms, 0, 8, field, counts),
            width, field, counts.online_updates
        );
    } else {
        const Row key = fixed_key(fixture);
        auto cached = cache.find(key);
        if (cached == cache.end()) {
            cached = cache.emplace(key, nullspace(
                taylor_rows(fixture, terms, 0, 6, field, counts),
                width, field, counts.fixed_updates
            )).first;
        }
        const auto& fixed_basis = cached->second;
        const int reduced_width = static_cast<int>(fixed_basis.size());
        Matrix projected;
        for (const auto& row : taylor_rows(fixture, terms, 6, 8, field, counts)) {
            Row values;
            for (const auto& vector : fixed_basis) {
                values.push_back(dot(row, vector, field, counts));
            }
            projected.push_back(std::move(values));
        }
        const auto reduced = nullspace(projected, reduced_width, field, counts.online_updates);
        if (reduced.size() != 1) {
            throw std::runtime_error("expected dimension one after projection");
        }

        Row expanded;
        for (int j = 0; j < width; ++j) {
            Row column;
            for (const auto& vector : fixed_basis) {
                column.push_back(vector[j]);
            }
            expanded.push_back(dot(column, reduced.front(), field, counts));
        }
        coefficients.push_back(std::move(expanded));
        counts.min_width = counts.min_width == 0 ? reduced_width :
            std::min(counts.min_width, reduced_width);
        counts.max_width = std::max(counts.max_width, reduced_width);
    }
    if (coefficients.size() != 1) {
        throw std::runtime_error("expected a unique section equation up to scale");
    }
    return std::move(coefficients.front());
}

struct ConstrainedBasis {
    Matrix basis;
    bool identically_zero;
};

bool determinant_zero(Matrix rows, const Field& field, Integer& updates) {
    const int width = static_cast<int>(rows.size());
    for (int j = 0; j < width; ++j) {
        int pivot = j;
        while (pivot < width && rows[pivot][j] == 0) {
            ++pivot;
        }
        if (pivot == width) {
            return true;
        }
        std::swap(rows[j], rows[pivot]);
        const int inverse = field.inverse(rows[j][j]);
        for (int i = j + 1; i < width; ++i) {
            if (rows[i][j] == 0) {
                continue;
            }
            const int factor = field.mod(Integer(rows[i][j]) * inverse);
            for (int k = j + 1; k < width; ++k) {
                rows[i][k] = field.mod(rows[i][k] - Integer(factor) * rows[j][k]);
                ++updates;
            }
        }
    }
    return false;
}

bool vanishes_by_determinant(
    const Fixture& fixture, const std::vector<Point>& terms, const Field& field,
    std::map<Row, ConstrainedBasis>& cache, Counts& counts
) {
    const int width = static_cast<int>(terms.size());
    const int m = fixture.multiplicity[8];
    const Point leading{m, fixture.degree - m};
    const auto head = std::find(terms.begin(), terms.end(), leading);
    if (head == terms.end()) {
        throw std::runtime_error("missing tangent coefficient");
    }
    const auto column = static_cast<std::size_t>(head - terms.begin());
    const Row key = fixed_key(fixture);
    auto cached = cache.find(key);
    if (cached == cache.end()) {
        Matrix fixed_basis = nullspace(
            taylor_rows(fixture, terms, 0, 6, field, counts),
            width, field, counts.fixed_updates
        );
        const auto pivot = std::find_if(fixed_basis.begin(), fixed_basis.end(),
            [column](const Row& row) { return row[column] != 0; });
        const bool zero = pivot == fixed_basis.end();
        if (!zero) {
            const int inverse = field.inverse((*pivot)[column]);
            for (auto it = fixed_basis.begin(); it != fixed_basis.end(); ++it) {
                if (it == pivot || (*it)[column] == 0) {
                    continue;
                }
                const int factor = field.mod(Integer((*it)[column]) * inverse);
                for (int j = 0; j < width; ++j) {
                    (*it)[j] = field.mod((*it)[j] - Integer(factor) * (*pivot)[j]);
                    ++counts.fixed_updates;
                }
            }
            fixed_basis.erase(pivot);
        }
        cached = cache.emplace(key, ConstrainedBasis{std::move(fixed_basis), zero}).first;
    }
    const auto& constrained = cached->second;
    if (constrained.identically_zero) {
        return true;
    }
    const int reduced_width = static_cast<int>(constrained.basis.size());
    counts.min_width = counts.min_width == 0 ? reduced_width :
        std::min(counts.min_width, reduced_width);
    counts.max_width = std::max(counts.max_width, reduced_width);
    Matrix reduced;
    for (const auto& row : taylor_rows(fixture, terms, 6, 8, field, counts)) {
        Row values;
        for (const auto& vector : constrained.basis) {
            values.push_back(dot(row, vector, field, counts));
        }
        reduced.push_back(std::move(values));
    }
    if (static_cast<int>(reduced.size()) != reduced_width) {
        throw std::runtime_error("determinant requires a square moving block");
    }
    return determinant_zero(std::move(reduced), field, counts.online_updates);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2 || (std::string(argv[1]) != "full" && std::string(argv[1]) != "cached" &&
        std::string(argv[1]) != "determinant")) {
        std::cerr << "usage: tangent_witness full|cached|determinant < fixtures.tsv\n";
        return 2;
    }

    try {
        const bool use_cache = std::string(argv[1]) == "cached";
        const bool determinant = std::string(argv[1]) == "determinant";
        Counts counts;
        std::map<int, Field> fields;
        std::map<Row, Matrix> cache;
        std::map<Row, ConstrainedBasis> constrained_cache;
        Fixture fixture{};
        while (read_fixture(fixture)) {
            const auto& field = fields.try_emplace(fixture.prime, fixture.prime).first->second;
            const int m = fixture.multiplicity[8];
            const auto terms = monomials(fixture.degree, m);
            bool vanishes;
            if (determinant) {
                vanishes = vanishes_by_determinant(
                    fixture, terms, field, constrained_cache, counts
                );
            } else {
                const auto coefficients = equation(fixture, terms, field, use_cache, cache, counts);
                Row cone(m + 1);
                for (std::size_t i = 0; i < terms.size(); ++i) {
                    const auto [x, y] = terms[i];
                    if (fixture.degree - y == m) {
                        cone[x] = coefficients[i];
                    }
                }
                if (std::none_of(cone.begin(), cone.end(), [](int x) { return x != 0; })) {
                    throw std::runtime_error("zero tangent cone");
                }
                vanishes = cone.back() == 0;
            }
            if (vanishes != static_cast<bool>(fixture.expected_zero)) {
                throw std::runtime_error("predicate mismatch at case " +
                    std::to_string(counts.cases + 1));
            }
            ++counts.cases;
            counts.zeros += vanishes;
        }
        if (counts.cases == 0) {
            throw std::runtime_error("empty fixture");
        }
        std::cout << "cases " << counts.cases << "\n"
                  << "vanishing " << counts.zeros << "\n"
                  << "fixed_systems " << cache.size() + constrained_cache.size() << "\n"
                  << "target_width " << counts.min_width << ' ' << counts.max_width << "\n"
                  << "taylor_cells " << counts.input_cells << "\n"
                  << "fixed_updates " << counts.fixed_updates << "\n"
                  << "projection_updates " << counts.projection_updates << "\n"
                  << "online_updates " << counts.online_updates << "\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
        return 1;
    }
}
