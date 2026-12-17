// Exact combinatorial replay of the excluded-fiber ledger.
// Build: c++ -std=c++20 -O3 -Wall -Wextra -Werror controls.cpp -lgmpxx -lgmp -o /tmp/p61-fiber-controls
// Run with no arguments from a directory containing fibers.csv.
// No field, curve, point, or discrete-logarithm operations occur here.
#include <gmpxx.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Z = mpz_class;

static void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

static Z factorial(int n) {
    Z value = 1;
    for (int i = 2; i <= n; ++i) value *= i;
    return value;
}

static unsigned long choose(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    unsigned long result = 1;
    for (int i = 1; i <= k; ++i)
        result = result * static_cast<unsigned long>(n - k + i) /
                 static_cast<unsigned long>(i);
    return result;
}

static Z ceil_div(const Z& numerator, const Z& denominator) {
    require(denominator > 0, "nonpositive ceiling denominator");
    Z result;
    mpz_cdiv_q(result.get_mpz_t(), numerator.get_mpz_t(), denominator.get_mpz_t());
    return result;
}

struct Counts {
    Z F = 0, G = 0, C = 0, B = 0, E = 0;
    std::map<int, Z> T;
};

// Restricted-growth block names enumerate each set partition exactly once.
// Positions 0 and 1 must start distinct blocks. Sorting block sizes yields
// the profile; labels are assigned only after counting these patterns.
static std::map<std::vector<int>, Z> set_partition_patterns(int m) {
    std::map<std::vector<int>, Z> patterns;
    std::vector<int> sizes{1};
    const std::function<void(int)> extend = [&](int position) {
        if (position == m) {
            std::vector<int> profile = sizes;
            std::sort(profile.begin(), profile.end(), std::greater<int>());
            ++patterns[profile];
            return;
        }
        const int new_block = static_cast<int>(sizes.size());
        for (int block = 0; block <= new_block; ++block) {
            if (position == 1 && block == 0) continue;
            if (block == new_block) {
                sizes.push_back(1);
                extend(position + 1);
                sizes.pop_back();
            } else {
                ++sizes[static_cast<size_t>(block)];
                extend(position + 1);
                --sizes[static_cast<size_t>(block)];
            }
        }
    };
    extend(1);
    return patterns;
}

// Independent profile calculation: a signed multiplicity vector with parts
// c_1,...,c_s has A equal to the number of set-partition patterns of those
// block sizes times the permutations among equal-sized blocks. For each part
// size, split its multiplicity between signs and assign the signed types
// injectively to distinct labels. The closed A formula is checked separately.
static Counts by_profiles(int h, int m) {
    Counts result;
    const auto patterns = set_partition_patterns(m);
    std::vector<int> parts;
    const std::function<void(int, int)> visit = [&](int remaining, int maximum) {
        if (remaining != 0) {
            for (int part = std::min(remaining, maximum); part >= 1; --part) {
                parts.push_back(part);
                visit(remaining - part, part);
                parts.pop_back();
            }
            return;
        }
        const int occupied = static_cast<int>(parts.size());
        if (occupied > h) return;
        Z denominator = 1;
        Z repeated_pairs = 0;
        Z g = 0;
        std::map<int, int> multiplicities;
        for (int part : parts) {
            denominator *= factorial(part);
            repeated_pairs += part * (part - 1);
            g += part * part;
            ++multiplicities[part];
        }
        const Z numerator = factorial(m) - factorial(m - 2) * repeated_pairs;
        require(numerator >= 0 && mpz_divisible_p(numerator.get_mpz_t(),
                                                  denominator.get_mpz_t()) != 0,
                "profile string multiplicity is not integral");
        Z A = 0;
        if (const auto found = patterns.find(parts); found != patterns.end())
            A = found->second;
        for (const auto& [part, count] : multiplicities) {
            (void)part;
            A *= factorial(count);
        }
        require(A == numerator / denominator,
                "set-partition and closed profile multiplicities disagree");
        Z falling = 1;
        for (int i = 0; i < occupied; ++i) falling *= h - i;
        std::vector<std::pair<int, int>> groups(multiplicities.begin(), multiplicities.end());
        const std::function<void(size_t, int, Z)> signs =
            [&](size_t group, int k, Z divisor) {
                if (group == groups.size()) {
                    require(mpz_divisible_p(falling.get_mpz_t(), divisor.get_mpz_t()) != 0,
                            "signed profile assignment is not integral");
                    const Z assignments = falling / divisor;
                    result.F += assignments * A;
                    result.G += assignments * A * g;
                    result.C += assignments * A * A;
                    result.T[k] += assignments * A;
                    return;
                }
                const auto [part, count] = groups[group];
                for (int plus = 0; plus <= count; ++plus)
                    signs(group + 1, k + part * (2 * plus - count),
                          divisor * factorial(plus) * factorial(count - plus));
            };
        signs(0, 0, 1);
    };
    visit(m, m);
    for (const auto& [k, total] : result.T) {
        (void)k;
        result.B += total * total;
    }
    return result;
}

struct Grid {
    int length;
    int max_label;
    size_t span;
    std::vector<Z> values;

    Grid(int j, int h)
        : length(j), max_label(h), span(static_cast<size_t>(2 * j * h + 1)),
          values(static_cast<size_t>(j + 1) * span) {}

    Z& at(int q, int d) {
        require(q >= 0 && q <= length && d >= -length * max_label &&
                    d <= length * max_label,
                "histogram index out of range");
        return values[static_cast<size_t>(q) * span +
                      static_cast<size_t>(d + length * max_label)];
    }
};

static void addmul(Z& destination, const Z& source, unsigned long coefficient) {
    if (coefficient != 0 && source != 0)
        mpz_addmul_ui(destination.get_mpz_t(), source.get_mpz_t(), coefficient);
}

// Different from a direct first-two-distinct recurrence: U counts all
// opposite-free words; H sums U(v)*sum_i c_i(c_i-1). Thus the first-two-equal
// count at fixed (k,d) is H/[m(m-1)], and T(k,d)=U-H/[m(m-1)].
// Descending lengths let each new label update the histograms in place.
static Counts by_moment_dp(int h, int m) {
    std::vector<Grid> U;
    std::vector<Grid> H;
    U.reserve(static_cast<size_t>(m + 1));
    H.reserve(static_cast<size_t>(m + 1));
    for (int j = 0; j <= m; ++j) {
        U.emplace_back(j, h);
        H.emplace_back(j, h);
    }
    U[0].at(0, 0) = 1;
    for (int label = 1; label <= h; ++label) {
        for (int j = m; j >= 1; --j) {
            for (int copies = 1; copies <= j; ++copies) {
                const int previous = j - copies;
                const unsigned long placement = choose(j, copies);
                const unsigned long new_pairs = placement *
                    static_cast<unsigned long>(copies * (copies - 1));
                const int max_d = previous * (label - 1);
                for (int q = 0; q <= previous; ++q) {
                    for (int d = -max_d; d <= max_d; ++d) {
                        const Z& u = U[previous].at(q, d);
                        const Z& repeated = H[previous].at(q, d);
                        if (u == 0 && repeated == 0) continue;
                        // The new label appears with either sign, consistently
                        // in all its copies. q encodes k=-j+2q.
                        for (int sign : {-1, 1}) {
                            const int destination_q = q + (sign > 0 ? copies : 0);
                            const int destination_d = d + sign * copies * label;
                            addmul(U[j].at(destination_q, destination_d), u,
                                   placement);
                            addmul(H[j].at(destination_q, destination_d), repeated,
                                   placement);
                            addmul(H[j].at(destination_q, destination_d), u,
                                   new_pairs);
                        }
                    }
                }
            }
        }
    }
    Counts result;
    const Z pair_denominator = m * (m - 1);
    for (int q = 0; q <= m; ++q) {
        const int k = -m + 2 * q;
        for (int d = -m * h; d <= m * h; ++d) {
            const Z& total = U[m].at(q, d);
            const Z& equal_weight = H[m].at(q, d);
            if (total == 0 && equal_weight == 0) continue;
            require(mpz_divisible_p(equal_weight.get_mpz_t(),
                                    pair_denominator.get_mpz_t()) != 0,
                    "first-two-equal histogram is not integral");
            const Z admissible = total - equal_weight / pair_denominator;
            require(admissible >= 0, "negative admissible histogram cell");
            result.F += admissible;
            result.T[k] += admissible;
            result.E += admissible * admissible;
        }
    }
    for (const auto& [k, total] : result.T) {
        (void)k;
        result.B += total * total;
    }
    return result;
}

// Literal signed-string enumeration is used only for h<=5. Its A(v) table
// directly computes every requested sum, independently of either formula.
static Counts by_strings(int h, int m) {
    require(h <= 5 && m <= 7, "direct enumeration requested outside small range");
    const int base = 2 * m + 1;
    std::vector<int64_t> powers(static_cast<size_t>(h));
    int64_t entries = 1;
    int64_t origin = 0;
    for (int label = 0; label < h; ++label) {
        powers[static_cast<size_t>(label)] = entries;
        origin += static_cast<int64_t>(m) * entries;
        entries *= base;
    }
    std::vector<uint32_t> A(static_cast<size_t>(entries));
    std::vector<int> label_sign(static_cast<size_t>(h));
    const std::function<void(int, int, int64_t)> enumerate =
        [&](int position, int first_label, int64_t code) {
            if (position == m) {
                require(code >= 0 && code < entries, "direct code out of range");
                ++A[static_cast<size_t>(code)];
                return;
            }
            for (int label = 0; label < h; ++label) {
                if (position == 1 && label == first_label) continue;
                const int prior = label_sign[static_cast<size_t>(label)];
                if (prior != 0) {
                    enumerate(position + 1, first_label,
                              code + prior * powers[static_cast<size_t>(label)]);
                } else {
                    for (int sign : {-1, 1}) {
                        label_sign[static_cast<size_t>(label)] = sign;
                        enumerate(position + 1,
                                  position == 0 ? label : first_label,
                                  code + sign * powers[static_cast<size_t>(label)]);
                    }
                    label_sign[static_cast<size_t>(label)] = 0;
                }
            }
        };
    enumerate(0, -1, origin);
    Counts result;
    std::map<std::pair<int, int>, Z> histogram;
    for (int64_t code = 0; code < entries; ++code) {
        const uint32_t count = A[static_cast<size_t>(code)];
        if (count == 0) continue;
        int64_t digits = code;
        int k = 0, d = 0, g = 0;
        for (int label = 1; label <= h; ++label) {
            const int v = static_cast<int>(digits % base) - m;
            digits /= base;
            k += v;
            d += label * v;
            g += v * v;
        }
        const Z value = count;
        result.F += value;
        result.G += value * g;
        result.C += value * value;
        result.T[k] += value;
        histogram[{k, d}] += value;
    }
    for (const auto& [k, total] : result.T) {
        (void)k;
        result.B += total * total;
    }
    for (const auto& [key, total] : histogram) {
        (void)key;
        result.E += total * total;
    }
    return result;
}

struct Row {
    int h, m;
    Z F, G, C, B, E, raw, inf, zero, tangent, remaining;
};

static std::vector<Row> read_rows() {
    std::ifstream input("fibers.csv");
    require(input.good(), "cannot read fibers.csv in current directory");
    std::string line;
    require(static_cast<bool>(std::getline(input, line)) &&
                line == "h,m,F,G,C,B,E,raw,inf,zero,tangent,remaining",
            "unexpected fibers.csv header");
    std::vector<Row> rows;
    std::set<std::pair<int, int>> seen;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        std::istringstream stream(line);
        std::vector<std::string> fields;
        std::string field;
        while (std::getline(stream, field, ',')) fields.push_back(field);
        require(fields.size() == 12, "malformed fibers.csv row");
        Row row{};
        row.h = std::stoi(fields[0]);
        row.m = std::stoi(fields[1]);
        Z* numbers[] = {&row.F, &row.G, &row.C, &row.B, &row.E, &row.raw,
                        &row.inf, &row.zero, &row.tangent, &row.remaining};
        for (size_t i = 0; i < 10; ++i)
            require(numbers[i]->set_str(fields[i + 2], 10) == 0,
                    "invalid integer in fibers.csv");
        require(seen.emplace(row.h, row.m).second, "duplicate fibers.csv row");
        rows.push_back(std::move(row));
    }
    std::set<std::pair<int, int>> expected;
    for (int h = 2; h <= 5; ++h)
        for (int m = 2; m <= 4; ++m) expected.emplace(h, m);
    for (int h = 3; h <= 5; ++h) expected.emplace(h, 7);
    expected.emplace(420, 7);
    require(seen == expected, "unexpected or missing fibers.csv row set");
    return rows;
}

int main(int argc, char** argv) {
    (void)argv;
    if (argc != 1) {
        std::cerr << "usage: controls (from directory containing fibers.csv)\n";
        return 2;
    }
    try {
        const auto rows = read_rows();
        std::vector<std::string> output;
        for (const Row& row : rows) {
            const std::string tag = "h=" + std::to_string(row.h) +
                                    ",m=" + std::to_string(row.m);
            const Counts profile = by_profiles(row.h, row.m);
            require(profile.F == row.F && profile.G == row.G &&
                        profile.C == row.C && profile.B == row.B,
                    "profile mismatch at " + tag);
            const Counts dp = by_moment_dp(row.h, row.m);
            require(dp.F == row.F && dp.B == row.B && dp.E == row.E,
                    "independent moment DP mismatch at " + tag);
            require(dp.T == profile.T, "signed-total histogram mismatch at " + tag);
            if (row.h <= 5) {
                const Counts direct = by_strings(row.h, row.m);
                require(direct.F == row.F && direct.G == row.G &&
                            direct.C == row.C && direct.B == row.B &&
                            direct.E == row.E && direct.T == profile.T,
                        "direct-string mismatch at " + tag);
            }
            require(row.raw == row.F * row.G, "raw identity failed at " + tag);
            const Z distinct = row.F * row.F - row.C;
            require(distinct >= 0 && mpz_even_p(distinct.get_mpz_t()) != 0 &&
                        row.inf == distinct / 2,
                    "infinity identity failed at " + tag);
            require(row.zero == row.B - row.C, "zero identity failed at " + tag);
            require(row.tangent == row.E - row.C,
                    "tangent identity failed at " + tag);
            require(row.remaining == row.raw - row.inf - row.zero - row.tangent,
                    "remaining identity failed at " + tag);
            require(row.remaining >= 0, "negative remainder at " + tag);
            // For fixed k, P=(m+k)/2 positive and N=(m-k)/2 negative
            // occurrences place d in [P-Nh,Ph-N]. This interval has at most
            // m(h-1)+1 integer values. Cauchy gives this independent E floor.
            const Z support_width = row.m * (row.h - 1) + 1;
            Z cauchy_lower = 0;
            for (const auto& [k, total] : profile.T) {
                (void)k;
                cauchy_lower += ceil_div(total * total, support_width);
            }
            require(row.E >= cauchy_lower,
                    "Cauchy lower bound fails at " + tag);
            std::ostringstream line;
            line << row.h << ',' << row.m << ',' << row.F << ',' << row.G << ','
                 << row.C << ',' << row.B << ',' << row.E << ','
                 << cauchy_lower << ',' << row.remaining << ','
                 << (row.h <= 5 ? "yes" : "no");
            output.push_back(line.str());
        }
        std::cout << "h,m,F,G,C,B,E,E_cauchy_lower,remaining,direct_strings\n";
        for (const auto& line : output) std::cout << line << '\n';
        std::cerr << "checked " << rows.size()
                  << " rows by profiles and independent moment DP; "
                     "15 small rows by direct strings\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "controls: " << error.what() << '\n';
        return 1;
    }
}
