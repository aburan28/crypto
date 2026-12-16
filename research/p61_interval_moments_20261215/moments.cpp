// Exact finite moment certificate for the P-61 interval weight.
// Build: c++ -std=c++20 -O3 -Wall -Wextra -Werror moments.cpp -lgmpxx -lgmp -o /tmp/p61-moments
// Run from this directory with no arguments. Standard output is metric,value CSV.
// This checks an abstract law on the even lift support; it does not enumerate
// actual curve models or implement any elliptic-curve operation.
#include <gmpxx.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Z = mpz_class;
using Q = mpq_class;

static void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

static Z power(Z base, unsigned exponent) {
    Z result = 1;
    while (exponent != 0) {
        if ((exponent & 1U) != 0) result *= base;
        base *= base;
        exponent >>= 1U;
    }
    return result;
}

static Q rational(const Z& numerator, const Z& denominator) {
    require(denominator != 0, "zero rational denominator");
    Q value(numerator, denominator);
    value.canonicalize();
    return value;
}

static Z ceiling(const Q& value) {
    Z result;
    mpz_cdiv_q(result.get_mpz_t(), value.get_num_mpz_t(), value.get_den_mpz_t());
    return result;
}

static std::map<std::string, Q> read_charges() {
    std::ifstream input("../p61_interval_expectation_20261215/charges.csv");
    require(input.good(), "cannot read pinned charges.csv from study directory");
    std::string line;
    require(static_cast<bool>(std::getline(input, line)) &&
                line == "phase,quantity,exact,unit,check",
            "unexpected charges.csv header");
    std::map<std::string, Q> charges;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        std::istringstream row(line);
        std::vector<std::string> fields;
        std::string field;
        while (std::getline(row, field, ',')) fields.push_back(field);
        require(fields.size() == 5, "malformed charges.csv row");
        Q value;
        require(value.set_str(fields[2], 10) == 0, "invalid pinned rational");
        value.canonicalize();
        require(charges.emplace(fields[1], value).second, "duplicate pinned quantity");
    }
    return charges;
}

static void check_pinned(const std::map<std::string, Q>& charges,
                         const std::string& key, const Q& value) {
    require(charges.at(key) == value, "pinned mismatch: " + key);
}

struct Output {
    std::set<std::string> keys;
    std::vector<std::pair<std::string, std::string>> rows;
    void emit(const std::string& key, const Q& value) {
        require(keys.insert(key).second, "duplicate output metric: " + key);
        rows.emplace_back(key, value.get_str());
    }
    void emit(const std::string& key, const Z& value) { emit(key, Q(value)); }
    void flush() const {
        std::cout << "metric,value\n";
        for (const auto& [metric, value] : rows)
            std::cout << metric << ',' << value << '\n';
    }
};

int main(int argc, char** argv) {
    (void)argv;
    if (argc != 1) {
        std::cerr << "usage: moments (from research/p61_interval_moments_20261215)\n";
        return 2;
    }
    try {
        const auto charges = read_charges();
        const Z p = (Z(1) << 61) - 1;
        const Z r("2305843010027268529");
        const Z B("54aa66b458b77ec", 16);
        constexpr int h = 420;
        constexpr int z = 1;
        Z c;
        mpz_sqrt(c.get_mpz_t(), p.get_mpz_t());
        if (c * c < p) ++c;
        require(c == Z(1518500250), "unexpected ceil square root");
        const auto J = [](int f) -> Z {
            if (f <= 8) return 0;
            Z result = Z(f) * Z(f - 2);
            for (int i = 2; i <= 6; ++i) result *= Z(f - 2 - i);
            return result;
        };
        const auto W = [&](int f) -> Q {
            return rational(2 * power(J(f), 2), Z(f + 2 * z + 2));
        };
        const Q Wh = W(h);
        require(Wh > 0, "nonpositive normalization");
        const auto g = [&](int x) -> Q {
            require(x >= -h && x <= h, "lift deviation outside support");
            return W(std::min(h + x, h)) / Wh;
        };

        // The old Jensen and second-moment controls are independently replayed.
        const Q e = rational(Z(h) * (5 * c + 1), p - 1);
        const Q V = Q(h) + rational(Z(h) * Z(h - 1) * (11 * c + 5), p - 1);
        const Q old_alpha = W(409) / Wh;
        check_pinned(charges, "mean_error_upper", e);
        check_pinned(charges, "second_moment_upper", V);
        check_pinned(charges, "acceptance_lower", old_alpha);
        const Q old_margin = Q(2 * (h - 409)) - e;
        require(old_margin > 0 && old_margin * old_margin > V,
                "old Jensen premise failed");

        int L = 0;
        for (int t = 1; t <= h; ++t) {
            const Z input = t;
            L += mpz_legendre(input.get_mpz_t(), p.get_mpz_t());
        }
        const int chiB = mpz_legendre(B.get_mpz_t(), p.get_mpz_t());
        require(chiB == -1 || chiB == 1, "B is zero modulo p");
        const Q m_error = -e;
        const Q m_trace = rational(Z(h) * (Z(813574577) - Z(chiB)) - Z(L)
                                   - Z(3037000499) * Z(L < 0 ? -L : L), p - 1);
        require(m_trace >= m_error && m_trace <= e,
                "trace lower mean outside original error control");

        // On even x, q is a global minorant of the clipped weight g.
        // The contact at -16 fixes a; contacts 26 and 28 lie on the plateau.
        const Q a = (Q(1) - g(-16)) / Q(1848);
        require(a > 0, "nonpositive quadratic coefficient");
        const auto q = [&](int x) -> Q {
            return Q(1) - a * Q(Z(x - 26) * Z(x - 28));
        };
        int support_checked = 0;
        int contacts_checked = 0;
        Q minimum_noncontact_gap;
        int minimum_gap_at = 0;
        bool have_minimum = false;
        for (int x = -h; x <= h; x += 2) {
            const Q gap = g(x) - q(x);
            require(gap >= 0, "quadratic minorant fails at even x=" + std::to_string(x));
            ++support_checked;
            if (gap == 0) {
                require(x == -16 || x == 26 || x == 28,
                        "unexpected contact at x=" + std::to_string(x));
                ++contacts_checked;
            } else if (!have_minimum || gap < minimum_noncontact_gap) {
                minimum_noncontact_gap = gap;
                minimum_gap_at = x;
                have_minimum = true;
            }
        }
        require(support_checked == 421 && contacts_checked == 3 && have_minimum,
                "support or contact count mismatch");
        require(q(-16) == g(-16) && q(26) == g(26) && q(28) == g(28),
                "missing requested contact");
        // x=27 is not a possible signed-lift deviation: the inequality fails there.
        const Q odd_gap = q(27) - g(27);
        require(odd_gap == a && odd_gap > 0, "negative parity control failed");

        // An abstract law with these three weights attains the bound for each
        // requested lower mean m and second moment V. It need not be the law of
        // the actual curve models.
        const auto extremal = [&](const Q& m, const std::string& suffix,
                                  Output& output) -> Q {
            const Q w_minus16 = (V - 54 * m + 728) / 1848;
            const Q w_26 = (448 + 12 * m - V) / 84;
            const Q w_28 = (V - 10 * m - 416) / 88;
            require(w_minus16 >= 0 && w_26 >= 0 && w_28 >= 0,
                    "infeasible extremal contact law: " + suffix);
            require(w_minus16 + w_26 + w_28 == 1,
                    "extremal law fails normalization: " + suffix);
            require(-16 * w_minus16 + 26 * w_26 + 28 * w_28 == m,
                    "extremal law fails mean: " + suffix);
            require(256 * w_minus16 + 676 * w_26 + 784 * w_28 == V,
                    "extremal law fails second moment: " + suffix);
            const Q alpha = Q(1) - a * (V - 54 * m + 728);
            require(w_minus16 * g(-16) + w_26 * g(26) + w_28 * g(28) == alpha,
                    "extremal law fails sharpness: " + suffix);
            require(alpha > 0 && alpha <= 1, "invalid acceptance lower bound");
            output.emit("extremal_" + suffix + "_weight_minus16", w_minus16);
            output.emit("extremal_" + suffix + "_weight_26", w_26);
            output.emit("extremal_" + suffix + "_weight_28", w_28);
            return alpha;
        };

        Output output;
        const Q alpha_error = extremal(m_error, "error", output);
        const Q alpha_trace = extremal(m_trace, "trace", output);
        require(alpha_trace >= alpha_error && alpha_error > old_alpha,
                "refined acceptance does not improve original bound");
        const Q alpha = alpha_trace;

        // Dropping parity admits a three-atom law with the same two
        // moments that violates the sharp even-lattice expectation bound.
        const Q u = (V - 53*m_trace + 702)/1806;
        const Q v = (432 + 11*m_trace - V)/42;
        const Q w = (V - 10*m_trace - 416)/43;
        require(u > 0 && v > 0 && w > 0 && u+v+w == 1, "invalid odd law");
        require(-16*u + 26*v + 27*w == m_trace && 256*u + 676*v + 729*w == V,
                "wrong moments for odd law");
        const Q odd_alpha = u*g(-16) + v*g(26) + w*g(27);
        require(odd_alpha == alpha - w*a && odd_alpha < alpha,
                "odd law fails to refute the even-support bound");
        output.emit("odd_law_weight_minus16",u);
        output.emit("odd_law_weight_26",v);
        output.emit("odd_law_weight_27",w);
        output.emit("odd_law_acceptance",odd_alpha);
        output.emit("odd_law_shortfall",alpha-odd_alpha);

        const Q retry = rational(r, r - 1);
        const Q affine = rational(r - 1, r);
        check_pinned(charges, "zero_denominator_block_multiplier", retry);
        const Q R = rational(14 * power(Z(4), 7) * power(Z(h), 14), p - 1);
        const Q energy = 5040 * power(Z(h), 7) + R;
        check_pinned(charges, "moving_energy_allowance", R);
        check_pinned(charges, "opposite_free_energy_upper", energy);
        const Q rows = Q(225) * retry;
        check_pinned(charges, "rows_all_retries_upper", rows);

        const Q old_lift = 1 + Q(h) / old_alpha;
        const Q old_one = Q(r) * energy / (Wh * old_alpha);
        const Q old_all = old_one * retry;
        const Q old_prefix = affine * old_all + 70 * rows;
        check_pinned(charges, "lift_tests_upper", old_lift);
        check_pinned(charges, "weighted_draws_one_block_upper", old_one);
        check_pinned(charges, "weighted_draws_all_retries_upper", old_all);
        check_pinned(charges, "prefix_all_retries_upper", old_prefix);

        const Q lift = 1 + Q(h) / alpha;
        const Q one = Q(r) * energy / (Wh * alpha);
        const Q all = one * retry;
        const Q prefix = affine * all + 70 * rows;
        require(lift < old_lift && one < old_one && all < old_all && prefix < old_prefix,
                "improved acceptance did not lower all derived upper bounds");

        output.emit("even_support_points_checked", Z(support_checked));
        output.emit("contact_points_checked", Z(contacts_checked));
        output.emit("minimum_noncontact_gap", minimum_noncontact_gap);
        output.emit("minimum_noncontact_gap_at_x", Z(minimum_gap_at));
        output.emit("odd_x27_violation_q_minus_g", odd_gap);
        output.emit("legendre_B", Z(chiB));
        output.emit("legendre_sum_1_to_420", Z(L));
        output.emit("mean_error_upper", e);
        output.emit("mean_lower_from_error", m_error);
        output.emit("mean_lower_from_trace", m_trace);
        output.emit("second_moment_upper", V);
        output.emit("quadratic_coefficient", a);
        output.emit("acceptance_lower_old", old_alpha);
        output.emit("acceptance_lower_error", alpha_error);
        output.emit("acceptance_lower_trace", alpha_trace);
        output.emit("acceptance_lower_refined", alpha);
        output.emit("acceptance_improvement_factor", alpha / old_alpha);
        output.emit("energy_upper_pinned", energy);
        output.emit("retry_multiplier_pinned", retry);
        output.emit("rows_all_retries_upper_pinned", rows);
        output.emit("lift_tests_upper_old", old_lift);
        output.emit("lift_tests_upper_old_ceiling", ceiling(old_lift));
        output.emit("lift_tests_upper_refined", lift);
        output.emit("lift_tests_upper_refined_ceiling", ceiling(lift));
        output.emit("weighted_draws_one_block_upper_old", old_one);
        output.emit("weighted_draws_one_block_upper_refined", one);
        output.emit("weighted_draws_all_retries_upper_old", old_all);
        output.emit("weighted_draws_all_retries_upper_old_ceiling", ceiling(old_all));
        output.emit("weighted_draws_all_retries_upper_refined", all);
        output.emit("weighted_draws_all_retries_upper_refined_ceiling", ceiling(all));
        output.emit("prefix_all_retries_upper_old", old_prefix);
        output.emit("prefix_all_retries_upper_old_ceiling", ceiling(old_prefix));
        output.emit("prefix_all_retries_upper_refined", prefix);
        output.emit("prefix_all_retries_upper_refined_ceiling", ceiling(prefix));
        output.flush();
        std::cerr << "checked 421 even support values, two feasible sharp contact laws, "
                     "odd parity control, and pinned cost formulas\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "moments: " << error.what() << '\n';
        return 1;
    }
}
